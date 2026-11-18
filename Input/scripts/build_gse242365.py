#!/usr/bin/env python3
"""Build processed/geo/GSE242365/ -- the NPC T4-A cohort (NPC-0501).

This is the ONLY nasopharyngeal cohort anywhere that satisfies the T4-A
definition (survival + drug attribution): a randomized 3-regimen trial
(arm 1: adjuvant PF; arm 2: induction PF; arm 3: induction PX -- all
concurrent cisplatin RT), 99 FFPE samples on GPL570, gene expression
deposited at GEO, survival + randomized arm from the authors' clinical
CSV (JCO Precision Oncology 2026; see raw/npc0501_gse242365/README.md).

Why a dedicated script instead of build_geo_dataset.py: the clinical
labels do NOT come from the GEO series matrix (GEO carries only
age/gender) -- they come from the author CSV joined by STUDYNO, and the
expression matrix lives in raw/npc0501_gse242365/ rather than raw/GEO/.
Everything else (probe->gene collapse, scale check, axis coverage,
output layout) reuses build_geo_dataset.py so the two stay in lockstep.

Exposure semantics (must be reported, not silently normalized):
  assigned_arm is the ITT randomized regimen. Actual administration is
  unverified (exposure_evidence in the join table). Arms 1 and 2 contain
  5-FU (PF = cisplatin + 5-FU), arm 3 contains capecitabine (PX) --
  which is a 5-FU prodrug systemically, so ALL 99 patients are
  fluoropyrimidine-exposed and there is NO untreated comparator. The
  analysis shape is single-arm Cox within arms 1+2 (n=62), not the
  treated-vs-untreated interaction GSE106584 uses. Cisplatin is in every
  arm (no contrast) and is not in the UMPDO3 vocabulary anyway.

Output follows the processed/geo convention:
  expression.feather  genes x samples, 'gene' first column, log2 array
  phenotype.feather   one row per sample with os/pfs/arm fields

Run:
  .venv/bin/python Input/scripts/build_gse242365.py
"""

import importlib.util
import json
from pathlib import Path

import numpy as np
import pandas as pd

INPUT = Path(__file__).resolve().parent.parent
PKG = INPUT / "raw" / "npc0501_gse242365"
OUT = INPUT / "processed" / "geo"
GSE = "GSE242365"

# reuse the shared pipeline (collapse / scale / axis) without a package
_spec = importlib.util.spec_from_file_location(
    "bgd", INPUT / "scripts" / "build_geo_dataset.py")
bgd = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(bgd)


def load_matrix() -> pd.DataFrame:
    """54,675 probes x 99 samples from the GEO series matrix (already log2)."""
    import gzip
    rows, header, in_tab = [], None, False
    with gzip.open(PKG / f"{GSE}_series_matrix.txt.gz", "rt",
                   errors="replace") as fh:
        for line in fh:
            if line.startswith("!series_matrix_table_begin"):
                in_tab = True
                continue
            if line.startswith("!series_matrix_table_end"):
                break
            if not in_tab:
                continue
            parts = line.rstrip("\n").split("\t")
            if header is None:
                header = [p.strip('"') for p in parts]
                continue
            rows.append([p.strip('"') for p in parts])
    df = pd.DataFrame(rows, columns=header).set_index("ID_REF")
    df = df.apply(pd.to_numeric, errors="coerce")
    df = df.loc[df.notna().any(axis=1)]          # drop all-NaN control rows
    df.index.name = "feature"
    return df


def load_clinical() -> pd.DataFrame:
    """Author clinical join table, keyed by geo_accession (99/99 verified)."""
    ph = pd.read_csv(PKG / "NPC0501_GEO_clinical_join_assigned_only.tsv",
                     sep="\t")
    ph = ph.rename(columns={"geo_accession": "sample"})
    ph["sample"] = ph["sample"].str.strip()
    ph["arm_code"] = ph["assigned_arm"].str.strip()
    ph["arm_5fu"] = ph["arm_code"].str[0].map({"1": 1, "2": 1, "3": 0})
    ph["arm_px"] = ph["arm_code"].str[0].map({"1": 0, "2": 0, "3": 1})
    ph["os_years"] = pd.to_numeric(ph["os_5y_time_years"], errors="coerce")
    ph["os_event"] = pd.to_numeric(ph["os_5y_event"], errors="coerce")
    ph["pfs_years"] = pd.to_numeric(ph["pfs_3y_time_years"], errors="coerce")
    ph["pfs_event"] = pd.to_numeric(ph["pfs_3y_event"], errors="coerce")
    keep = ["sample", "STUDYNO", "arm_code", "arm_5fu", "arm_px",
            "assigned_chemotherapy", "os_years", "os_event",
            "pfs_years", "pfs_event", "exposure_evidence"]
    return ph[keep]


def main() -> None:
    expr = load_matrix()
    print(f"matrix: {expr.shape[0]} probes x {expr.shape[1]} samples")

    # scale: GEO-processed Affymetrix -- verify log2 operating region
    med = float(np.nanmedian(expr.values))
    assert 4 < med < 9, f"unexpected scale: median {med}"
    print(f"scale: median {med:.2f} -> log2 array intensity (kept as-is)")

    # probe -> gene collapse (GPL570 annot, mean of multi-probe genes)
    f2g = bgd.feature_to_gene("GPL570")
    g, nprobes = bgd.collapse_to_genes(expr, f2g)
    print(f"collapse: {expr.shape[0]} probes -> {g.shape[0]} genes "
          f"(multi-probe genes: {int((nprobes.n_probes >= 2).sum())})")

    # clinical join by GSM
    ph = load_clinical()
    common = [s for s in ph["sample"] if s in g.columns]
    assert len(common) == len(ph) == 99, f"join broken: {len(common)}/99"
    g = g.loc[:, common]
    ph = ph.set_index("sample").loc[common].reset_index()

    # axis coverage
    axis = bgd.model_axis()
    info = {
        "gse": GSE, "platform": "GPL570",
        "in_use": True, "excluded_reason": None,
        "n_samples": int(g.shape[1]), "n_genes": int(g.shape[0]),
        "genes_with_1probe": int((nprobes.n_probes == 1).sum()),
        "genes_with_ge2probe": int((nprobes.n_probes >= 2).sum()),
        "max_probes_per_gene": int(nprobes.n_probes.max()),
        "note": "GEO-processed log2 Affymetrix (RMA-style); kept as-is",
        "dropped_samples_no_phenotype": [],
        "unmapped": False, "symbol_indexed": False,
        "clinical_source": "author CSV (JCO PO 2026), joined 99/99 by STUDYNO",
        "survival": {
            "os_5y_events": int(ph.os_event.sum()),
            "pfs_3y_events": int(ph.pfs_event.sum()),
        },
        "arms": ph.arm_code.value_counts().sort_index().to_dict(),
        "arm_5fu": {"arms_1_2": int(ph.arm_5fu.sum()),
                    "os_events": int(ph.loc[ph.arm_5fu == 1, "os_event"].sum()),
                    "pfs_events": int(ph.loc[ph.arm_5fu == 1, "pfs_event"].sum())},
        "exposure_semantics": "ITT randomized arm; actual administration "
                              "unverified; arm 3 capecitabine is a 5-FU "
                              "prodrug -> all 99 fluoropyrimidine-exposed, "
                              "no untreated comparator",
    }
    if axis is not None:
        cov = len(set(g.index) & axis)
        info["axis_size"] = len(axis)
        info["axis_coverage"] = cov
        info["axis_coverage_frac"] = round(cov / len(axis), 4)

    odir = OUT / GSE
    odir.mkdir(parents=True, exist_ok=True)
    g.reset_index().to_feather(odir / "expression.feather")
    ph.to_feather(odir / "phenotype.feather")

    summary_path = OUT / "summary.json"
    summary = {}
    if summary_path.exists():
        summary = json.loads(summary_path.read_text())
    summary[GSE] = info
    summary_path.write_text(json.dumps(summary, indent=2, ensure_ascii=False))
    print(f"-> {odir}")
    print(json.dumps({k: v for k, v in info.items()
                      if k in ("n_samples", "n_genes", "axis_coverage_frac",
                               "survival", "arms", "arm_5fu")},
                     indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
