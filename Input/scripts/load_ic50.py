"""Apply the censoring rule to the per-curve fits, then load the pair tables.

The rule (applied per curve, in this order):

1. **degenerate fit** -- ``ic50_fit`` is not finite, or sits more than 10x above
   the highest tested dose (the closed form diverges when the fitted E_inf
   approaches 50%). If the observed points did cross 50% inside the range we
   fall back to log-linear interpolation (``interp``); otherwise the curve is
   ``right``-censored and pinned at ``dmax``.
2. **left-censored** -- ``ic50_fit < dmin``: the assay's lowest dose already
   killed >50%, so the value is an upper bound. Pinned at ``dmin``.
3. **extrapolated_high** -- ``dmax < ic50_fit <= 10*dmax``: kept as fitted,
   flagged, because the observed points crossed 50% inside the range and the
   fit simply places the crossing a little above the last dose.
4. otherwise ``none``: the fitted value inside the tested range.

Pairs are then aggregated: measurable curves (``none`` / ``extrapolated_high``
/ ``interp``) win, geometric mean over them; all-censored pairs inherit the
majority bound.  A pair whose replicates are censored on both sides with no
measurable curve is labelled ``conflict`` and gets the median of its bounds.

What lands in the library
-------------------------
``<proj>_drug_ic50_log10`` holds **log10 of the micromolar IC50**; the raw
micromolar table is not stored, because ``10 ** log10_table`` recovers it and
keeping both invites mixing the scales.  ``<proj>_drug_ic50_censor`` holds the
per-pair censoring record; ``dmin``/``dmax`` there stay in micromolar because
they are assay limits rather than measurements.
"""
import os
import sqlite3
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
DB = Path(os.environ.get("DROMA_DB", HERE.parent / "droma.sqlite"))
#: Where ``gen_ic50.R`` writes the per-curve fits.  They are intermediates,
#: not part of the database, so they live outside ``Input/``.
IC50_DIR = Path(os.environ.get("IC50_DIR", HERE.parent.parent / "scratch" / "pilot_ic50"))
PROJECTS = ["CCLE", "CTRP2", "GDSC1", "GDSC2", "Prism", "gCSI"]
MEASURABLE = ("none", "extrapolated_high", "interp")
EXTRAP_CAP = 10.0          # x dmax


def classify(d: pd.DataFrame) -> pd.DataFrame:
    f = d.ic50_fit.to_numpy(dtype=float)
    dm = d.dmax.to_numpy(dtype=float)
    dn = d.dmin.to_numpy(dtype=float)
    vm = d.vmin.to_numpy(dtype=float)
    lin = d.ic50_lin.to_numpy(dtype=float)

    bad = ~np.isfinite(f) | (f > EXTRAP_CAP * dm) | (vm > 50)
    use_int = bad & (vm <= 50) & np.isfinite(lin)
    use_r = bad & ~use_int
    left = ~bad & (f < dn)
    extrap = ~bad & (f > dm)
    clean = ~bad & ~left & ~extrap

    ic50 = np.full(len(d), np.nan)
    censor = np.empty(len(d), dtype=object)
    ic50[use_int] = lin[use_int];  censor[use_int] = "interp"
    ic50[use_r] = dm[use_r];       censor[use_r] = "right"
    ic50[left] = dn[left];         censor[left] = "left"
    ic50[extrap] = f[extrap];      censor[extrap] = "extrapolated_high"
    ic50[clean] = f[clean];        censor[clean] = "none"
    d = d.copy()
    d["ic50"], d["censor"] = ic50, censor
    return d


def aggregate(long: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for (drug, cell), g in long.groupby(["drug", "cell"], sort=False):
        meas = g[g.censor.isin(MEASURABLE)]
        n_right = int((g.censor == "right").sum())
        n_left = int((g.censor == "left").sum())
        n_extrap = int((g.censor == "extrapolated_high").sum())
        n_interp = int((g.censor == "interp").sum())
        base = dict(drug=drug, cell=cell, n_rep=len(g), n_meas=len(meas),
                    n_right=n_right, n_left=n_left, n_extrap=n_extrap,
                    n_interp=n_interp,
                    dmin=float(g.dmin.min()), dmax=float(g.dmax.max()),
                    r2_median=float(np.nanmedian(g.r2.to_numpy(dtype=float)))
                    if g.r2.notna().any() else np.nan)
        if len(meas):
            vals = meas.ic50.to_numpy(dtype=float)
            base["ic50"] = float(10 ** np.mean(np.log10(np.clip(vals, 1e-9, None))))
            if n_interp == len(meas):
                base["censor"] = "interp"
            elif n_extrap == len(meas):
                base["censor"] = "extrapolated_high"
            else:
                base["censor"] = "none"
        elif n_right and n_left:
            bounds = np.concatenate([g.loc[g.censor == "right", "dmax"].to_numpy(float),
                                     g.loc[g.censor == "left", "dmin"].to_numpy(float)])
            base["ic50"] = float(np.median(bounds))
            base["censor"] = ("right" if n_right > n_left else
                              "left" if n_left > n_right else "conflict")
        elif n_right:
            base["ic50"] = float(g.loc[g.censor == "right", "dmax"].median())
            base["censor"] = "right"
        else:
            base["ic50"] = float(g.loc[g.censor == "left", "dmin"].median())
            base["censor"] = "left"
        rows.append(base)
    return pd.DataFrame(rows)


def main() -> int:
    only = sys.argv[1:] or PROJECTS
    con = sqlite3.connect(DB)
    con.text_factory = lambda b: b.decode("utf-8", "replace")

    for pj in only:
        src = IC50_DIR / f"ic50_{pj}.csv"
        if not src.exists():
            print(f"[skip] {pj}: {src.name} missing")
            continue
        long = classify(pd.read_csv(src))
        long.to_csv(src, index=False)                     # 保持磁盘上的副本与库一致
        pair = aggregate(long)

        wide = pair.pivot(index="drug", columns="cell", values="ic50")
        wide = wide.reindex(sorted(wide.columns), axis=1).sort_index()
        n_drugs, n_cells = wide.shape
        # The library stores IC50 as log10 of the micromolar value.  The raw
        # micromolar table is not kept: it is fully recoverable by raising the
        # log10 table to the 10th power, and keeping both invites mixing the
        # two scales.  Censoring is unaffected -- the bounds in dmin/dmax stay
        # in micromolar, because they are assay limits, not measurements.
        wide_log10 = np.log10(wide.clip(lower=1e-9))
        wide_log10.insert(n_cells, "feature_id", wide.index)
        wide_log10 = wide_log10.reset_index(drop=True)

        side = pair.sort_values(["drug", "cell"])[
            ["drug", "cell", "censor", "n_rep", "n_meas", "n_right", "n_left",
             "n_extrap", "n_interp", "dmin", "dmax", "r2_median"]].reset_index(drop=True)

        for table in (f"{pj}_drug_ic50_log10", f"{pj}_drug_ic50_censor"):
            con.execute(f'DROP TABLE IF EXISTS "{table}"')
        wide_log10.to_sql(f"{pj}_drug_ic50_log10", con, index=False)
        side.to_sql(f"{pj}_drug_ic50_censor", con, index=False)
        con.execute(f'CREATE INDEX IF NOT EXISTS "idx_{pj}_drug_ic50_log10_feature_id" '
                    f'ON "{pj}_drug_ic50_log10"(feature_id)')
        dt = con.execute("SELECT data_types FROM projects WHERE project_name=?",
                         (pj,)).fetchone()[0]
        toks = [t.strip() for t in dt.split(",")]
        if "drug_ic50_log10" not in toks:
            toks.insert(toks.index("drug_auc") + 1 if "drug_auc" in toks else 0,
                        "drug_ic50_log10")
            con.execute("UPDATE projects SET data_types=? WHERE project_name=?",
                        (",".join(toks), pj))
        con.commit()

        v = pair["ic50"].to_numpy(dtype=float)
        assert np.isfinite(v).all(), pj
        print(f"{pj:6s} {len(long):>7,} 曲线 -> {len(pair):>7,} 对 | "
              f"{n_drugs:>5} 药 x {n_cells:>4} 细胞 | "
              f"log10(IC50) {np.log10(v.min()):.3g}~{np.log10(v.max()):.3g} "
              f"(IC50 {v.min():.3g}-{v.max():.3g} uM) | "
              f"right {np.mean(pair.censor=='right')*100:5.1f}% "
              f"left {np.mean(pair.censor=='left')*100:4.1f}% "
              f"extrap {np.mean(pair.censor=='extrapolated_high')*100:4.1f}% "
              f"interp {np.mean(pair.censor=='interp')*100:4.1f}%")

    con.close()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
