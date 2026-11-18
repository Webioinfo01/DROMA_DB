#!/usr/bin/env python3
"""Build raw GEO TSV pairs for the two NPC cohorts from their downloaded files.

Produces, for each cohort, the two files ``build_geo_dataset.py`` consumes:

  <GSE>_expression.tsv   feature x sample, first column 'feature'
  <GSE>_phenotype.tsv    one row per GSM, GEO-style column names

Why a separate step: the standard path in build_geo_dataset.py reads TSVs that
were previously produced by an ad-hoc downloader that no longer exists. These
two cohorts have different shapes (a probe-level array supplement and an
RNA-seq gene matrix), so the reshape is explicit here rather than guessed.

Sample-ID reconciliation is the one non-obvious part of each cohort:

  GSE132112  the supplement columns are ``LA-NPC_1 .. LA-NPC_95`` while the
             series matrix titles are ``LA-NPC_R1 .. LA-NPC_R95``; the numeric
             suffix is the join key. Order in both files is identical, but the
             numeric key is used anyway so a reordered supplement cannot
             silently mismatch labels.

  GSE102349  the supplement columns are ``NPC0001PT00264T00264`` while the
             series matrix titles are ``Patient 264``; the 5-digit zero-padded
             patient number embedded in the column name is the join key.

Labels:
  GSE132112  response: complete / partial response -> 1; stable disease -> 0
             (the paper's CR+PR vs SD split; no PD patients in this set).
             Drug regimen is TPF = docetaxel + cisplatin + 5-fluorouracil.
  GSE102349  PFS: time to event (months) + event (Disease progression = 1,
             Last follow-up = 0). No drug record in this cohort.

Run:
  python3 scripts/build_npc_cohorts.py
"""

import gzip
import re
from pathlib import Path

import numpy as np
import pandas as pd

INPUT = Path(__file__).resolve().parent.parent
GEO = INPUT / "raw" / "GEO"

COHORTS = {
    "GSE132112": dict(
        expression="GSE132112_probelevel.txt.gz",
        id_col="ID_REF",
        platform="GPL17585"),
    "GSE102349": dict(
        expression="GSE102349_processed.txt.gz",
        id_col="Gene Symbol",
        platform="GPL11154"),
}


def _open_maybe_gz(path: Path):
    if path.suffix == ".gz":
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return open(path, "rt", encoding="utf-8", errors="replace")


def series_meta(gse: str) -> pd.DataFrame:
    """Sample metadata from the series matrix: one row per GSM."""
    path = GEO / f"{gse}_series_matrix.txt.gz"
    rows: dict[str, list[str]] = {}
    order: list[str] = []
    with _open_maybe_gz(path) as fh:
        for line in fh:
            if not line.startswith("!Sample_"):
                continue
            parts = [p.strip().strip('"') for p in line.rstrip("\n").split("\t")]
            key = parts[0].replace("!Sample_", "")
            if key not in rows:
                rows[key] = parts[1:]
                order.append(key)
    n = len(rows[order[0]])
    df = pd.DataFrame({k: (v + [""] * n)[:n] for k, v in rows.items()})
    return df


def _char_field(df: pd.DataFrame, name: str) -> pd.Series:
    """Pull one 'name: value' field out of the characteristics_ch1 columns."""
    cols = [c for c in df.columns if c.startswith("characteristics_ch1")]
    out = pd.Series([""] * len(df), index=df.index)
    for c in cols:
        vals = df[c].astype(str)
        hit = vals.str.startswith(f"{name}:")
        out = out.where(~hit, vals.str.replace(f"{name}:", "", regex=False).str.strip())
    return out


RESPONSE_MAP = {"complete response": 1, "partial response": 1,
                "stable disease": 0}


def _npc_source_field(meta: pd.DataFrame) -> pd.DataFrame:
    """Parse GSE132112's ``source_name_ch1`` = ``LA-NPC_<n>-<Response>``.

    This one field carries BOTH the join key and the label, which is why it --
    not ``title`` and not ``characteristics_ch1`` -- is the authoritative
    source for this cohort:

    * ``title`` uses two numbering series (``LA-NPC_R1..R71`` for responders,
      ``LA-NPC_NR1..NR24`` for non-responders), so its trailing integer is NOT
      the supplement's sample index and a title-keyed join silently loses the
      24 non-responders.
    * ``characteristics_ch1`` holds only ``tissue``; there is no ``response``
      field there, so a ``_char_field(meta, "response")`` lookup returns all
      NaN and every label is lost.
    """
    src = meta["source_name_ch1"].astype(str)
    parsed = src.str.extract(r"LA-NPC_(\d+)-(.+)$")
    out = pd.DataFrame(index=meta.index)
    out["key"] = parsed[0]
    out["response_raw"] = parsed[1].str.strip().str.lower()
    if out["key"].isna().any():
        bad = src[out["key"].isna()].head(3).tolist()
        raise SystemExit(f"GSE132112: source_name_ch1 not parseable: {bad}")
    return out


def build_gse132112() -> None:
    meta = series_meta("GSE132112")
    expr = pd.read_csv(GEO / "GSE132112_probelevel.txt.gz", sep="\t",
                       index_col=0, low_memory=False)
    expr.index.name = "feature"

    src = _npc_source_field(meta)
    # supplement columns are LA-NPC_<n>; the numeric index is the join key.
    def key(col: str) -> str | None:
        m = re.search(r"LA-NPC_(\d+)$", str(col))
        return m.group(1) if m else None

    gsm_by_key = dict(zip(src["key"], meta["geo_accession"]))
    rename, missing = {}, []
    for c in expr.columns:
        k = key(c)
        if k and k in gsm_by_key:
            rename[c] = gsm_by_key[k]
        else:
            missing.append(c)
    if missing:
        raise SystemExit(f"GSE132112: {len(missing)} columns unmatched: {missing[:5]}")

    expr = expr.rename(columns=rename)
    ph = meta.copy()
    ph["sample_id"] = ph["geo_accession"]
    ph["response_raw"] = src["response_raw"]
    ph["response"] = ph["response_raw"].map(RESPONSE_MAP)
    unknown = ph.loc[ph.response.isna() & ph.response_raw.notna(), "response_raw"]
    if len(unknown):
        raise SystemExit(f"GSE132112: unmapped response values: "
                         f"{sorted(unknown.unique())}")
    ph["tissue"] = _char_field(meta, "tissue")
    ph["regimen"] = "TPF (docetaxel + cisplatin + 5-fluorouracil)"
    ph["platform_note"] = ("HTA-2.0 (GPL17585), FFPE + NuGEN Ovation/Encore "
                           "amplification; values are normalised log2 intensity, "
                           "NOT TPM -- bridge track applies")

    keep = ph["geo_accession"].isin(expr.columns)
    ph = ph.loc[keep].reset_index(drop=True)
    expr = expr.loc[:, ph["geo_accession"].tolist()]

    expr.to_csv(GEO / "GSE132112_expression.tsv", sep="\t")
    ph.to_csv(GEO / "GSE132112_phenotype.tsv", sep="\t", index=False)
    n1 = int((ph.response == 1).sum())
    n0 = int((ph.response == 0).sum())
    print(f"GSE132112: {expr.shape[1]} samples x {expr.shape[0]} probes | "
          f"response {n1} R / {n0} NR / {int(ph.response.isna().sum())} NA")


def build_gse102349() -> None:
    meta = series_meta("GSE102349")
    expr = pd.read_csv(GEO / "GSE102349_processed.txt.gz", sep="\t",
                       index_col=0, low_memory=False)
    expr.index.name = "feature"

    # supplement columns NPC0001PT00264T00264  <->  title Patient 264
    def key(col: str) -> str | None:
        m = re.search(r"PT(\d{5})", str(col))
        if m:
            return str(int(m.group(1)))
        m = re.search(r"(\d+)$", str(col))
        return str(int(m.group(1))) if m else None

    col_key = {c: key(c) for c in expr.columns}
    title_key = {t: key(t) for t in meta["title"]}
    by_key = {k: t for t, k in title_key.items() if k}
    rename, missing = {}, []
    for c, k in col_key.items():
        if k and k in by_key:
            rename[c] = meta.loc[meta["title"] == by_key[k], "geo_accession"].iloc[0]
        else:
            missing.append(c)
    if missing:
        raise SystemExit(f"GSE102349: {len(missing)} columns unmatched: {missing[:5]}")

    expr = expr.rename(columns=rename)
    ph = meta.copy()
    ph["sample_id"] = ph["geo_accession"]
    ph["source_name_ch1"] = "NPC tumor"
    ph["subtype"] = _char_field(meta, "expression-based subtype")

    # NO OUTCOME LABEL. The GSE102349 series matrix carries only
    # `characteristics_ch1 = expression-based subtype` -- grep for
    # survival/pfs/progression/follow-up over the whole file returns 0 hits,
    # and the supplement is an FPKM matrix with no clinical columns. The
    # cohort's publication (Chen et al. 2019, PMID 28851814) reports PFS, but
    # it was never deposited in GEO. So this cohort cannot feed T4-A
    # (no time-to-event) or T4-B (no response): it is an EXPRESSION-ONLY
    # panel usable for T2 domain-alignment diagnostics, nothing more.
    ph["has_outcome"] = False
    ph["platform_note"] = ("RNA-seq (GPL11154, Illumina HiSeq 2000) FPKM "
                           "matrix, gene symbols mixed with accessions; "
                           "LINEAR FPKM, needs log2(x+1) before the bridge. "
                           "NO response/survival label in GEO -- expression "
                           "only, not a T4 cohort")

    keep = ph["geo_accession"].isin(expr.columns)
    ph = ph.loc[keep].reset_index(drop=True)
    expr = expr.loc[:, ph["geo_accession"].tolist()]

    expr.to_csv(GEO / "GSE102349_expression.tsv", sep="\t")
    ph.to_csv(GEO / "GSE102349_phenotype.tsv", sep="\t", index=False)
    print(f"GSE102349: {expr.shape[1]} samples x {expr.shape[0]} features | "
          f"NO outcome label (expression-only panel; subtypes: "
          f"{sorted(ph.subtype.dropna().unique())})")


def main() -> None:
    build_gse132112()
    build_gse102349()


if __name__ == "__main__":
    main()
