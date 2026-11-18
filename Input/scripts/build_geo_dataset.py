"""Build processed/geo/<GSE>/{expression.feather, phenotype.feather} from raw/GEO/ files.

Mirrors processed/tcga/ layout so downstream code can treat both the same way:
  expression.feather : genes (rows) x samples (columns), first column = 'gene', raw TPM-like scale
  phenotype.feather  : one row per sample, parsed annotations (response / survival / clinical)

Platform annotations (probe -> gene symbol) are downloaded once into raw/GEO/annot/ and cached;
see download_geo_annot.py. Feature-level values are collapsed to gene level by mean.

Per-cohort scale handling (these are microarray, NOT TPM -- see summary.json):
  GSE3964   already log2 ratio vs Universal Reference; reference-channel samples dropped
  GSE19860  MIXED: first ~11 samples raw Affy intensity, rest log2 -> raw columns log2'd here
  GSE104645 already log2
  GSE106584 already log2 (HTA-2.0)
"""

import argparse
import gzip
import json
import re
from pathlib import Path

import numpy as np
import pandas as pd

INPUT = Path(__file__).resolve().parent.parent
GEO = INPUT / "raw" / "GEO"
ANNOT = GEO / "annot"
OUT = INPUT / "processed" / "geo"

PLATFORMS = {
    "GSE3964": "GPL3282",
    "GSE19860": "GPL570",
    "GSE104645": "GPL6480",
    "GSE106584": "GPL17586",
    # NPC cohorts (2026-10-26): UMPDO3 (nasopharyngeal PDO) has no TCGA
    # counterpart -- NPC is not in TCGA/ICGC -- so these two GEO cohorts are
    # the only clinical side UMPDO3 can ever have.
    "GSE132112": "GPL17585",   # T4-B: real RECIST response (71 R / 24 SD)
    "GSE102349": "GPL11154",   # expression-only: no outcome label in GEO
}

# Cohorts whose matrix is LINEAR (not already log2). fix_scale() applies
# log2(x+1) to these; the rest arrive log2 or log2-ratio.
LINEAR_SCALE = {
    # GSE102349's supplement is documented as "a gene level matrix of FPKM
    # values" -- linear. Feeding linear FPKM into the bridge (which expects
    # the log2(TPM+1) operating region of the training domain) would compress
    # every gene near zero and destroy the dynamic range.
    "GSE102349",
}

# 2026-10-15: GSE3964 平台只覆盖模型轴 31.6%（cDNA 阵列，仅 9,160 非冗余克隆），
# 68% 输入基因需补值，预测不可信；去掉后三队列并集仍覆盖轴 99.99%，代价仅 1 个基因。
# 数据与脚本保留，供「低覆盖性能衰减」对照实验将来启用。
EXCLUDED = {"GSE3964": "axis coverage 31.6% (<50% 阈值)；cDNA 阵列基因天花板 9,160；暂不使用"}

# cohorts whose platform annotation we could not obtain gene symbols for yet
UNMAPPED = set()


# ---------------------------------------------------------------- annotations
def _open_maybe_gz(path: Path):
    if path.suffix == ".gz":
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return open(path, "rt", encoding="utf-8", errors="replace")


def load_platform_table(platform: str) -> pd.DataFrame:
    """Read the GEO platform data table (feature id -> gene symbol) from the cached file.

    Accepts either the .annot.gz layout (header right after !platform_table_begin) or a
    SOFT record fetched via acc.cgi (same table, wrapped in ^PLATFORM ... !platform_table_begin).
    """
    candidates = [ANNOT / f"{platform}.annot.gz", ANNOT / f"{platform}.annotate.gz",
                  ANNOT / f"{platform}.soft.txt", ANNOT / f"{platform}.txt"]
    path = next((c for c in candidates if c.exists()), None)
    if path is None:
        raise FileNotFoundError(f"no annotation cached for {platform} in {ANNOT}")

    lines, header, rows, in_table = [], None, [], False
    with _open_maybe_gz(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith("!platform_table_begin"):
                in_table = True
                continue
            if line.startswith("!platform_table_end"):
                break
            if not in_table:
                continue
            if header is None:
                header = line.split("\t")
                continue
            rows.append(line.split("\t", len(header) - 1))
    if header is None:
        raise ValueError(f"no platform table found in {path}")
    return pd.DataFrame(rows, columns=header)


def _gene_symbols_from_soft_assignment(text: str) -> list[str]:
    """HTA-2.0 gene_assignment: 'ACC // SYMBOL // desc // loc // entrez /// ACC // SYMBOL // ...'"""
    out = []
    for chunk in str(text).split("///"):
        parts = [p.strip() for p in chunk.split("//")]
        if len(parts) >= 2 and parts[1] and parts[1] not in ("NULL", "---", "--- ///"):
            sym = parts[1].split()[0]
            if re.fullmatch(r"[A-Za-z0-9_.\-]+", sym):
                out.append(sym)
    return out


def feature_to_gene(platform: str) -> pd.Series:
    """feature id -> gene symbol (NaN when unmappable)."""
    tab = load_platform_table(platform)
    if "gene_assignment" in tab.columns:  # HTA-2.0 SOFT layout: multi-gene, take the first
        syms = tab["gene_assignment"].map(
            lambda t: (lambda lst: lst[0] if lst else np.nan)(_gene_symbols_from_soft_assignment(t)))
    else:
        col = next((c for c in ("Gene symbol", "Gene Symbol", "GENE_SYMBOL", "SYMBOL",
                                "Symbol", "gene_symbol", "gene_symbols",
                                "Gene_Symbol") if c in tab.columns), None)
        if col is None:
            raise ValueError(f"{platform}: no gene symbol column in {list(tab.columns)[:12]}")
        syms = tab[col].astype(str).str.strip()
        # multi-symbol cells ('A /// B') -> keep the first
        syms = syms.map(lambda s: s.split("///")[0].strip() if isinstance(s, str) else s)
    syms = syms.replace(list(["", "---", "NULL", "nan", "None"]), np.nan)
    return pd.Series(syms.values, index=tab["ID"].astype(str).str.strip())


# ---------------------------------------------------------------- expression
def load_expression(gse: str) -> pd.DataFrame:
    e = pd.read_csv(GEO / f"{gse}_expression.tsv", sep="\t", index_col=0)
    if "feature" in e.columns:  # duplicated id column written by the GEO downloader
        e = e.drop(columns=["feature"])
    e.index = e.index.astype(str).str.strip()
    e.columns = e.columns.astype(str).str.strip()
    return e.apply(pd.to_numeric, errors="coerce")


def collapse_to_genes(e: pd.DataFrame, f2g: pd.Series) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Map features -> gene symbol, average duplicates. Returns (genes x samples, n_probes x genes)."""
    mapped = e.index.to_series().map(f2g)
    keep = mapped.notna()
    e, mapped = e.loc[keep.values], mapped[keep]
    counts = mapped.value_counts()
    g = e.groupby(mapped.values).mean()
    g.index.name = "gene"
    return g, counts.reindex(g.index).fillna(0).astype(int).to_frame("n_probes")


def fix_scale(gse: str, e: pd.DataFrame) -> tuple[pd.DataFrame, dict]:
    """Per-cohort scale harmonisation. These are microarrays, NOT TPM.

    GSE19860 is the only mixed-scale cohort: 11 columns are raw MAS5 intensity
    (median 18-41, max ~1.7e4) and 29 are already log2 (median ~0). Log2-ing the raw
    block alone would leave a ~4.4 location offset between the two blocks, so after
    log2 the whole matrix is robustly z-scored per column (median / IQR) to put all
    40 samples on one scale. Other cohorts are single-scale and are left untouched.

    GSE102349 arrives as LINEAR FPKM (see LINEAR_SCALE): log2(x+1) puts it in the
    same units as the TCGA path (log2(TPM+1)), which is the operating region the
    pretraining scalers assume. No z-scoring here -- the bridge track does that
    downstream, and z-scoring twice would be idempotent-but-confusing.
    """
    info = {}
    if gse in LINEAR_SCALE:
        n_neg = int((e.values < 0).sum())
        if n_neg:
            raise ValueError(f"{gse}: {n_neg} negative values in a matrix "
                             f"declared linear -- check LINEAR_SCALE")
        e = np.log2(e.clip(lower=0) + 1)
        info = {"log2_applied_to_all_columns": True,
                "note": "linear FPKM -> log2(FPKM+1), matching the TCGA "
                        "log2(TPM+1) operating region"}
        return e, info
    if gse != "GSE19860":
        return e, info
    raw = [c for c in e.columns if np.nanmax(e[c].values) > 100]
    for c in raw:
        e[c] = np.log2(e[c].clip(lower=0) + 1)
    med = e.median(axis=0)
    iqr = e.quantile(0.75, axis=0) - e.quantile(0.25, axis=0)
    e = e.sub(med, axis=1).div(iqr.replace(0, 1), axis=1)
    info = {"log2_applied_to_columns": raw,
            "robust_zscore_per_column": True,
            "note": "11 raw MAS5 columns log2'd then all columns median/IQR z-scored "
                    "(mixed-scale batch offset ~4.4 in log2 space)"}
    return e, info


# ---------------------------------------------------------------- phenotypes
def _clean(s: pd.Series) -> pd.Series:
    """Strip whitespace/trailing ';' while preserving NaN (astype(str) would make 'nan')."""
    s = s.astype("object").where(s.notna())
    return s.map(lambda v: str(v).strip().rstrip(";").strip() if v is not None and v == v else np.nan)


def parse_phenotype(gse: str, samples: list[str]) -> pd.DataFrame:
    p = pd.read_csv(GEO / f"{gse}_phenotype.tsv", sep="\t")
    p["sample"] = p["geo_accession"].astype(str).str.strip()
    p = p.set_index("sample").reindex(samples)
    out = pd.DataFrame(index=samples)
    out.index.name = "sample"

    if gse == "GSE3964":
        out["patient"] = _clean(p["Patient.ch1"]).str.replace("P", "", regex=False)
        out["tissue"] = _clean(p["Tissue.ch1"])
        out["sex"] = _clean(p["Gender.ch1"]).str.lower()
        out["stage"] = _clean(p["Tumor.stage.ch1"])
        out["disease"] = _clean(p["Disease.ch1"])
        raw = _clean(p["Response.status.of.the.patient.ch1"])
        out["response_raw"] = raw
        out["response"] = raw.map({"Sensitive (S)": 1, "Resistant (R)": 0, "Resistant(R)": 0})
        out["platform_note"] = "two-colour Agilent 11K, values are log2 ratio vs Universal Reference"
    elif gse == "GSE19860":
        raw = _clean(p["treatment.response.ch1"])
        out["response_raw"] = raw
        fl = raw.str.extract(r"FL_(Non_)?responder", expand=False)
        out["response"] = np.where(raw.str.contains("FL_Responder"), 1,
                                  np.where(raw.str.contains("FL_Non_responder"), 0, np.nan))
        out["bv_response"] = np.where(raw.str.contains("BV_Responder"), 1,
                                      np.where(raw.str.contains("BV_Non_reponder"), 0, np.nan))
        out["tissue"] = _clean(p["tissue.ch1"])
    elif gse == "GSE104645":
        out["regimen"] = _clean(p["X1st.line.chemotherapy.regimens.ch1"])
        raw = _clean(p["best.response.of.1st.line.chemotherapy.ch1"])
        out["response_raw"] = raw
        out["response"] = raw.map({"Complete response": 1, "Partial response": 1,
                                   "Stable disease": 0, "Progressive disease": 0,
                                   "Not evaluated": np.nan})
        out["primary_site"] = _clean(p["primary.site.ch1"])
        out["sex"] = _clean(p["gender.ch1"]).str.lower()
        out["tissue"] = _clean(p["tissue.ch1"])
    elif gse == "GSE106584":
        adj = _clean(p["adjuvan_therapy.ch1"]).replace(
            {"nan": np.nan, "N/A": np.nan, "": np.nan})
        out["adjuvant_therapy"] = adj
        # free-text field is messy (29 distinct strings); derive a 5-FU-exposure flag
        fu = adj.fillna("").str.contains(r"5[- ]?FU|FOLFOX|FOLFIRI|Xeloda|Capecitabine|CAPOX|levamisole",
                                         case=False, regex=True)
        out["any_5fu"] = fu.astype(int).where(adj.notna())
        out["stage"] = _clean(p["clinical.stage.ch1"])
        out["recurrence"] = pd.to_numeric(p["recurrence.ch1"], errors="coerce")
        out["os_event"] = pd.to_numeric(p["death.ch1"], errors="coerce")
        out["os_days"] = pd.to_numeric(p["overall.survival..days..ch1"], errors="coerce")
        out["dfs_event"] = out["recurrence"]
        out["dfs_days"] = pd.to_numeric(p["disease.free.survival..days..ch1"], errors="coerce")
        out["os_months"] = out["os_days"] / 30.4375
        out["disease_status"] = _clean(p["disease.status.ch1"])
        out["subject_status"] = _clean(p["subject.status.ch1"])
        out["platform_note"] = "HTA-2.0 (transcript/gene level array); NO drug response label"
    elif gse == "GSE132112":
        # build_npc_cohorts.py already resolved the response label from
        # source_name_ch1 (the only field carrying it) and wrote it as a
        # 0/1 `response` column; read it back rather than re-deriving.
        out["response_raw"] = _clean(p["response_raw"])
        out["response"] = pd.to_numeric(p["response"], errors="coerce")
        out["tissue"] = _clean(p["tissue"])
        out["regimen"] = _clean(p["regimen"])
        out["platform_note"] = _clean(p["platform_note"])
    elif gse == "GSE102349":
        # No outcome label exists in GEO for this cohort (see
        # build_npc_cohorts.build_gse102349). Only the expression subtype is
        # available, so nothing here can feed T4-A/T4-B.
        out["subtype"] = _clean(p["subtype"])
        out["has_outcome"] = False
        out["platform_note"] = _clean(p["platform_note"])
    return out.reset_index()


# ---------------------------------------------------------------- main
def model_axis() -> set[str] | None:
    """The frozen gene axis the DROMA model will use: GDSC ∩ finetune cohorts ∩ TCGA."""
    import sqlite3
    db = INPUT / "droma.sqlite"
    tcga = INPUT / "processed" / "tcga" / "colon" / "expression.feather"
    if not (db.exists() and tcga.exists()):
        return None
    con = sqlite3.connect(f"file:{db}?mode=ro", uri=True)
    con.text_factory = lambda b: b.decode("utf-8", "replace")

    def mat(t):
        return pd.read_sql(f'SELECT * FROM "{t}"', con=con).set_index("feature_id")

    axis = set(mat("GDSC_mRNA").index)
    for t in ("UMPDO1", "UMPDO2", "UMPDO3", "GSE280749", "Xeva"):
        axis &= set(mat(f"{t}_mRNA").index)
    axis &= set(pd.read_feather(tcga)["gene"])
    return axis


def build(gse: str, axis: set[str] | None = None) -> dict:
    platform = PLATFORMS[gse]
    e = load_expression(gse)
    e, scale_info = fix_scale(gse, e)
    try:
        f2g = feature_to_gene(platform)
    except (FileNotFoundError, ValueError) as exc:
        UNMAPPED.add(gse)
        print(f"  !! {gse}: {exc}")
        f2g = pd.Series(dtype=object)

    if len(f2g):
        g, nprobes = collapse_to_genes(e, f2g)
        symbol_indexed = False
    else:  # keep feature level so the cohort is still usable downstream
        g = e.copy()
        g.index.name = "gene"
        nprobes = pd.DataFrame({"n_probes": 1}, index=g.index)
        # A missing platform annotation is only a defect when the matrix
        # index is a probe/feature id. Supplements that already ship gene
        # symbols (GSE102349) need no annotation at all -- flagging those
        # as "unmapped" would send the next reader hunting for a SOFT file
        # that could never change anything.
        symbol_indexed = bool(axis is not None
                              and len(set(g.index) & axis) > 0.5 * len(g.index))

    ph = parse_phenotype(gse, list(g.columns))
    # drop samples with no phenotype at all (GSE3964 reference-channel hybridisations);
    # ignore constant columns (e.g. platform_note) when deciding
    anno_cols = [c for c in ph.columns if c != "sample" and ph[c].nunique(dropna=True) > 1]
    keep = ph[anno_cols].notna().any(axis=1).values
    dropped = [s for s, k in zip(ph["sample"], keep) if not k]
    g = g.loc[:, keep]
    ph = ph.loc[keep]

    odir = OUT / gse
    odir.mkdir(parents=True, exist_ok=True)
    g.reset_index().to_feather(odir / "expression.feather")  # genes x samples, 'gene' first column
    ph.to_feather(odir / "phenotype.feather")

    info = {
        "gse": gse, "platform": platform,
        "in_use": gse not in EXCLUDED,
        "excluded_reason": EXCLUDED.get(gse),
        "n_samples": int(g.shape[1]), "n_genes": int(g.shape[0]),
        "genes_with_1probe": int((nprobes.n_probes == 1).sum()),
        "genes_with_ge2probe": int((nprobes.n_probes >= 2).sum()),
        "max_probes_per_gene": int(nprobes.n_probes.max()),
        **scale_info,
        "dropped_samples_no_phenotype": dropped,
        "unmapped": (gse in UNMAPPED) and not symbol_indexed,
        "symbol_indexed": symbol_indexed,
    }
    if axis is not None:
        cov = len(set(g.index) & axis)
        info["axis_size"] = len(axis)
        info["axis_coverage"] = cov
        info["axis_coverage_frac"] = round(cov / len(axis), 4)
    if "response" in ph.columns:
        info["n_response"] = {
            "responder": int((ph.response == 1).sum()),
            "non_responder": int((ph.response == 0).sum()),
            "na": int(ph.response.isna().sum()),
        }
    return info


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--gse", nargs="*", default=list(PLATFORMS))
    ap.add_argument("--no-axis", action="store_true",
                    help="skip the model-axis coverage check (needs droma.sqlite + processed/tcga)")
    args = ap.parse_args()
    axis = None if args.no_axis else model_axis()
    if axis is not None:
        print(f"model gene axis: {len(axis)} genes\n")
    summary = {}
    for gse in args.gse:
        print(f"=== {gse} ({PLATFORMS[gse]}) ===")
        summary[gse] = build(gse, axis)
        for k, v in summary[gse].items():
            if k == "dropped_samples_no_phenotype":
                v = f"{len(v)} samples"
            print(f"  {k}: {v}")
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "summary.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False))
    print(f"\nsummary -> {OUT / 'summary.json'}")


if __name__ == "__main__":
    main()
