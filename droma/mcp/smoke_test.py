"""End-to-end smoke test for the droma MCP adapter.

Requires a running plumber API (set DROMA_API_URL) and the fastmcp client.

    DROMA_API_URL=http://127.0.0.1:8787 .venv/bin/python smoke_test.py
"""

from __future__ import annotations

import asyncio
import base64
import json
import os
import re

import httpx
from fastmcp import Client

os.environ.setdefault("DROMA_API_URL", "http://127.0.0.1:8787")

from server import mcp  # noqa: E402


def _json_block(result) -> dict:
    for block in result.content:
        if getattr(block, "type", None) == "text":
            return json.loads(block.text)
    raise AssertionError("no text block in tool result")


def _count_images(result) -> int:
    return sum(1 for b in result.content if getattr(b, "type", None) == "image")


def _check_figures(result, format: str = "png") -> None:
    summary = _json_block(result)
    figures = summary["figures"]
    assert figures, summary
    for figure in figures:
        block = result.content[figure["content_index"]]
        assert figure["format"] == format
        if format == "png":
            assert block.type == "image"
            assert base64.b64decode(block.data).startswith(b"\x89PNG")
        else:
            assert block.type == "resource"
            resource = block.resource.model_dump(by_alias=True)
            assert resource["mimeType"] == {"svg": "image/svg+xml", "pdf": "application/pdf"}[format]
            raw = base64.b64decode(resource["blob"])
            assert (b"<svg" in raw) if format == "svg" else raw.startswith(b"%PDF-")


async def main() -> None:
    async with Client(mcp) as client:
        tools = {tool.name for tool in await client.list_tools()}
        expected = {
            "list_projects",
            "list_metrics",
            "list_tumor_types",
            "list_clinical_options",
            "list_features",
            "database_coverage",
            "drug_catalog",
            "drug_response_profile",
            "library_overview",
            "search_annotations",
            "drug_omic_pair",
            "cross_dataset_pair",
            "batch_screen",
            "batch_screen_advanced",
            "clinical_validate",
            "list_gene_sets",
            "gene_set_genes",
            "save_gene_set",
            "enrich",
        }
        assert expected == tools, tools

        coverage = _json_block(await client.call_tool("database_coverage", {}))
        assert coverage["n_datasets"] >= 20
        assert coverage["n_samples"] > 0
        assert coverage["n_drugs"] > 0
        assert coverage["n_response_samples"] <= coverage["n_samples"]

        metrics = _json_block(await client.call_tool("list_metrics",
                                                     {"project": "CCLE"}))
        assert {m["name"] for m in metrics["metrics"]} == {"auc", "log10_ic50"}
        assert all("lower" in m["direction"].lower() for m in metrics["metrics"])

        projects = _json_block(await client.call_tool("list_projects", {}))
        assert projects["n"] >= 20
        names = {p["project"] for p in projects["projects"]}
        assert {"cmp_broad", "cmp_sanger", "cmp_pdo"} <= names
        cmp_row = next(p for p in projects["projects"] if p["project"] == "cmp_sanger")
        assert not cmp_row["analyzable"]
        # the label a reader knows the dataset by; the id is what a call takes
        assert cmp_row["label"] == "CMP (Sanger)"
        broad = next(p for p in projects["projects"] if p["project"] == "cmp_broad")
        assert broad["label"] == "CMP (Broad)"
        pdo = next(p for p in projects["projects"] if p["project"] == "cmp_pdo")
        assert pdo["label"] == "CMP (PDO)"
        ccle_row = next(p for p in projects["projects"] if p["project"] == "CCLE")
        assert ccle_row["label"] == "CCLE"
        # the stored scale of each omics, so an AI client can tell a z-score
        # table (LICOB) from a log2(TPM+1) one before pooling anything
        licob = next(p for p in projects["projects"] if p["project"] == "LICOB")
        assert licob["feature_scales"]["mRNA"] == "z-score"
        ccle = next(p for p in projects["projects"] if p["project"] == "CCLE")
        assert ccle["feature_scales"]["mRNA"] == "log2(TPM+1)"
        ctrdb = next(p for p in projects["projects"] if p["project"] == "CTRDB")
        assert ctrdb["feature_scales"] == {"mRNA": "log2"}
        assert ctrdb["ctrdb_scales"]["unusable"] == ["GSE59515"]
        # the cohorts travel with the project listing: per cohort its scale,
        # treatment and response split, so nothing needs a second call
        assert len(ctrdb["cohorts"]) == 46
        assert sum(c["usable"] for c in ctrdb["cohorts"]) == 45
        gse = next(c for c in ctrdb["cohorts"] if c["cohort"] == "GSE9782")
        assert gse["scale"] == "log2(max(MAS5,1))"
        assert gse["labelled"] == 478
        assert gse["drugs"] == "Bortezomib, Dexamethasone"

        tumors = _json_block(await client.call_tool("list_tumor_types",
                                                    {"project": "CCLE"}))
        assert any(t["tumor_type"] == "breast cancer" for t in tumors["tumor_types"])

        clinical_opts = _json_block(await client.call_tool("list_clinical_options", {}))
        assert any(d["value"] == "Paclitaxel" for d in clinical_opts["drugs"])
        assert any(t["value"] == "breast cancer" for t in clinical_opts["tumor_types"])

        cmp_features = _json_block(await client.call_tool(
            "list_features",
            {"project": "cmp_sanger", "query": "TP53", "limit": 5},
        ))
        assert cmp_features["table"] == "cmp_sanger_mRNA"

        # the label the listing shows works as input too
        cmp_labelled = _json_block(await client.call_tool(
            "list_features",
            {"project": "CMP (Sanger)", "query": "TP53", "limit": 5},
        ))
        assert cmp_labelled["table"] == "cmp_sanger_mRNA"

        catalog = _json_block(await client.call_tool(
            "drug_catalog", {"query": "paclitaxel", "limit": 5},
        ))
        assert catalog["total"] >= 1
        assert any("aclitaxel" in d["drug"].lower() for d in catalog["drugs"])

        profile = await client.call_tool(
            "drug_response_profile", {"drug": "Paclitaxel"},
        )
        profile_data = _json_block(profile)
        assert profile_data["n_datasets"] >= 1
        assert all("n_measured" in d for d in profile_data["datasets"])
        assert _count_images(profile) == 1
        _check_figures(profile)

        # A project filter narrows the summary and the figure together; the
        # figure request carries the same filters as the table request.
        filtered = await client.call_tool(
            "drug_response_profile", {"drug": "Paclitaxel", "project": "CCLE"},
        )
        filtered_data = _json_block(filtered)
        assert filtered_data["n_datasets"] == 1
        assert filtered_data["datasets"][0]["project"] == "CCLE"
        assert _count_images(filtered) == 1

        genesets = _json_block(await client.call_tool("list_gene_sets", {}))
        assert genesets["collections"], genesets
        default = genesets["default"]
        sets = _json_block(await client.call_tool(
            "list_gene_sets", {"collection": default, "limit": 5}))
        assert sets["n_total"] >= 1
        first_set = sets["sets"][0]["set"]
        members = _json_block(await client.call_tool(
            "gene_set_genes", {"collection": default, "set": first_set}))
        assert len(members["genes"]) >= 1

        # list-sourced ORA needs no screen: the ranking-free subset of enrich
        enrich_res = await client.call_tool("enrich", {
            "collection": default,
            "method": "ora",
            "genes": members["genes"][:20],
            "format": "svg",
            "include_plot_data": True,
        })
        enrich_data = _json_block(enrich_res)
        assert enrich_data["method"] == "ora"
        assert enrich_data["source_kind"] == "list"
        _check_figures(enrich_res, "svg")
        assert enrich_data["plot_data"]["ora"]

        # A pasted ranking splits ORA by effect sign; "positive" keeps only
        # the up half and stamps the direction on every row.
        split_genes = members["genes"][:20]
        if len(split_genes) >= 6:
            half = max(3, len(split_genes) // 2)
            ranking = [
                {"feature_id": gene,
                 "effect_size": 0.5 if index < half else -0.5,
                 "p_value": 1e-4}
                for index, gene in enumerate(split_genes)
            ]
            split = _json_block(await client.call_tool("enrich", {
                "collection": default,
                "method": "ora",
                "ora_direction": "positive",
                "ranking": ranking,
            }))
            assert split["meta"]["ora"]["direction"] == "positive"
            assert split["meta"]["ora"]["n_genes_positive"] == half
            assert all(row["direction"] == "positive"
                       for row in split["ora"])

        overview = await client.call_tool(
            "library_overview", {"view": "moa", "format": "pdf", "include_plot_data": True},
        )
        _check_figures(overview, "pdf")
        assert _json_block(overview)["plot_data"]["moa"]

        anno = _json_block(await client.call_tool(
            "search_annotations",
            {"kind": "drugs", "query": "paclitaxel", "limit": 5},
        ))
        assert anno["total"] >= 1

        pair = await client.call_tool(
            "drug_omic_pair",
            {"project": "CCLE", "drug": "Paclitaxel", "feature": "CACNA1H",
             "min_samples": 10},
        )
        pair_data = _json_block(pair)
        assert pair_data["metric"] == "auc"
        assert abs(pair_data["datasets"][0]["effect"] - 0.1063) < 0.01
        assert pair_data["datasets"][0]["ci_lower"] < pair_data["datasets"][0]["effect"]
        assert "sample_data" not in pair_data
        assert _count_images(pair) >= 1
        _check_figures(pair)

        sample_result = await client.call_tool(
            "drug_omic_pair",
            {"project": ["CCLE"], "drug": "Paclitaxel", "feature": "CACNA1H",
             "include_samples": True, "format": "svg", "include_plot_data": True},
        )
        _check_figures(sample_result, "svg")
        with_samples = _json_block(sample_result)
        assert with_samples["plot_data"]["scatter"]
        sample_rows = with_samples["sample_data"]["CCLE"]
        assert len(sample_rows) == with_samples["datasets"][0]["n"]
        assert any(row["sample"] == "22RV1" and row["tumor_type"] == "prostate cancer"
                   for row in sample_rows)

        event_pair = _json_block(await client.call_tool(
            "drug_omic_pair",
            {"project": "GDSC2", "drug": "Dabrafenib", "feature": "BRAF",
             "feature_type": "mutation_gene", "include_samples": True},
        ))
        event_row = event_pair["datasets"][0]
        event_samples = event_pair["sample_data"]["GDSC2"]
        assert len(event_samples) == event_row["n_event"] + event_row["n_no_event"]
        assert sum(row["event_status"] == "Recorded" for row in event_samples) == event_row["n_event"]
        assert event_pair["sample_counts"]["GDSC2"]["n_excluded"] == event_row["n_excluded"]

        for feature_type, drug, feature, drug_project, omic_project in [
            ("mRNA", "Paclitaxel", "CACNA1H", "CCLE", "CCLE"),
            ("mutation_gene", "Dabrafenib", "BRAF", "GDSC2", "GDSC"),
        ]:
            cross = await client.call_tool("cross_dataset_pair", {
                "drug_projects": [drug_project], "omic_projects": [omic_project],
                "drug": drug, "feature": feature, "feature_type": feature_type,
                "include_plot_data": True, "format": "svg",
            })
            _check_figures(cross, "svg")
            grid = _json_block(cross)["plot_data"]["grid"]
            assert len(grid) > 0
            if feature_type == "mRNA":
                assert set(grid[0]) == {"dataset", "sample", "feature", "drug"}
            else:
                assert {row["group"] for row in grid} == {"No record", "Event"}

        batch = await client.call_tool(
            "batch_screen",
            {
                "project": "CCLE",
                "drug": "Paclitaxel",
                "max_features": 300,
                "min_samples": 10,
                "top_n": 5,
                "label_top": 2,
                "format": "svg",
                "include_plot_data": True,
            },
        )
        batch_data = _json_block(batch)
        assert batch_data["omics_project"] == "CCLE"
        assert batch_data["n_features"] <= 300
        # two per direction is the cap the caller asked for
        assert 0 <= batch_data["n_labelled"] <= 4
        assert batch_data["labels_unmatched"] == []
        _check_figures(batch, "svg")
        assert batch_data["n_returned"] == len(batch_data["top_hits"]) == 5
        assert batch_data["truncated"]
        assert batch_data["plot_data"]["volcano"]

        drugs = await client.call_tool(
            "batch_screen",
            {
                "project": "GDSC2",
                "omics_project": "GDSC",
                "direction": "drugs",
                "feature": "TP53",
                "max_features": 100,
                "top_n": 5,
                "format": "pdf",
                "include_plot_data": True,
            },
        )
        drugs_data = _json_block(drugs)
        assert drugs_data["direction"] == "drugs"
        assert drugs_data["feature"] == "TP53"
        assert drugs_data["n_features"] <= 100
        _check_figures(drugs, "pdf")

        advanced = await client.call_tool(
            "batch_screen_advanced",
            {
                "drug_projects": ["CCLE", "GDSC2"],
                "omic_projects": ["CCLE", "GDSC"],
                "drug": "Paclitaxel",
                "max_features": 50,
                "min_samples": 10,
                "top_n": 5,
                "format": "pdf",
                "include_plot_data": True,
            },
        )
        advanced_data = _json_block(advanced)
        assert advanced_data["n_combinations"] >= 2
        # the limit is on shared items, so it caps the pooled rows
        assert advanced_data["n_features"] <= 50
        assert 0 <= advanced_data["n_significant"] <= advanced_data["n_features"]
        # one pooled row per item, not one per dataset combination
        rows = advanced_data["top_hits"]
        assert rows and all("n_datasets" in row and "n_total" in row for row in rows)
        assert all("omics_project" not in row and "drug_project" not in row
                   for row in rows)
        assert all(row["method"] == "fisher_z_reml_hk" for row in rows)
        _check_figures(advanced, "pdf")
        assert advanced_data["plot_data"]["volcano"]

        clinical = await client.call_tool(
            "clinical_validate",
            {
                "drug": "Paclitaxel",
                "feature": "CACNA1H",
                "tumor_type": "breast cancer",
                "include_plot_data": True,
            },
        )
        clinical_data = _json_block(clinical)
        # Headline number is the meta-pooled per-cohort AUC; the raw pooled
        # AUC is reported next to it (both are in the engine's own tests).
        # These match test-clinical.R / test-api.R in the R package; the
        # numbers moved when the CTRDB cohort set was rebuilt.
        assert abs(clinical_data["roc_auc"] - 0.627) < 0.02
        assert abs(clinical_data["merged_roc_auc"] - 0.682) < 0.01
        assert _count_images(clinical) == 3
        _check_figures(clinical)
        assert set(clinical_data["plot_data"]) == {"forest", "cohorts", "roc"}

        compact = await client.call_tool("batch_screen", {
            "project": "CCLE", "drug": "Paclitaxel",
            "features": ["ABCB1", "CACNA1H", "TP53"],
            "top_n": 0, "include_plots": False, "include_plot_data": True,
        })
        compact_data = _json_block(compact)
        assert len(compact.content) == 1
        assert compact_data["figures"] == []
        assert not compact_data["truncated"]
        assert compact_data["plot_data"]["volcano"]

        # Figures can be rendered for a dark background: the web front page
        # needs it and an MCP client may show them in a dark UI.
        dark = await client.call_tool(
            "drug_omic_pair",
            {
                "project": "CCLE", "drug": "Paclitaxel",
                "feature": "CACNA1H", "surface": "dark",
            },
        )
        assert _count_images(dark) >= 1

        # The web page stamps its assets with content hashes, so a reload
        # never runs an old script against a new page (see
        # droma_stamp_asset_versions).
        web = httpx.get(f"{os.environ['DROMA_API_URL'].rstrip('/')}/",
                        timeout=10).text
        assets = re.findall(r'(?:src|href)="([^"]+\.(?:js|css))\?v=([^"&]*)"', web)
        assert len(assets) >= 3, assets
        assert all(re.fullmatch(r"[0-9a-f]{12}", token) for _, token in assets), assets
    print("MCP smoke test passed: 19 tools, discovery + browse + pair/batch/advanced/clinical + gene sets/enrichment")


if __name__ == "__main__":
    asyncio.run(main())
