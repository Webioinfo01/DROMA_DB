# DROMA data files

The SQLite databases are distributed separately through Zenodo:

- **Record:** <https://zenodo.org/records/24709485>
- **DOI:** <https://doi.org/10.5281/zenodo.24709485>

Download the following three files into this directory. They are designed to be kept together and are not tracked by Git.

| File | Size | SHA-256 |
|---|---:|---|
| [`droma.sqlite`](https://zenodo.org/records/24709485/files/droma.sqlite?download=1) | 2.63 GB | `534e924ce4529e9f97f30cd34bbd72b69a0950b8fc6a267b31cefe31bb524366` |
| [`ctrdb.sqlite`](https://zenodo.org/records/24709485/files/ctrdb.sqlite?download=1) | 466 MB | `80a59a43d80079ffd32c1679fb324f6427869365220df5825531a8ba33c9e7e8` |
| [`pathway.sqlite`](https://zenodo.org/records/24709485/files/pathway.sqlite?download=1) | 573 MB | `e3bdb5b279a12bbf401577561ecd99162074569f2265c4efab92a4452c76ded3` |

## Download

From the repository root:

```bash
cd Input

curl -L --fail --retry 3 \
  -o droma.sqlite \
  "https://zenodo.org/records/24709485/files/droma.sqlite?download=1"

curl -L --fail --retry 3 \
  -o ctrdb.sqlite \
  "https://zenodo.org/records/24709485/files/ctrdb.sqlite?download=1"

curl -L --fail --retry 3 \
  -o pathway.sqlite \
  "https://zenodo.org/records/24709485/files/pathway.sqlite?download=1"
```

## Verify

Run this in `Input/` after downloading the files:

```bash
shasum -a 256 -c - <<'EOF'
534e924ce4529e9f97f30cd34bbd72b69a0950b8fc6a267b31cefe31bb524366  droma.sqlite
80a59a43d80079ffd32c1679fb324f6427869365220df5825531a8ba33c9e7e8  ctrdb.sqlite
e3bdb5b279a12bbf401577561ecd99162074569f2265c4efab92a4452c76ded3  pathway.sqlite
EOF
```

## What each file contains

- **`droma.sqlite`** — harmonized pharmacogenomic measurements, drug and sample annotations, response labels, and 25 registered resources.
- **`ctrdb.sqlite`** — treatment-annotated clinical expression matrices for 46 cohorts. Response annotations are stored in `droma.sqlite`.
- **`pathway.sqlite`** — precomputed GSVA scores for 12 expression projects across six MSigDB 2026.1 collections. `pathway_meta` records the settings and provenance for each table.

The Zenodo package also includes `MANIFEST.json`, `SCHEMA.json`, `SHA256SUMS`, and two supplementary inventory tables.

## Metric scales

- `*_drug_auc` is normalized viability AUC on a 0–1 scale. **Lower values mean greater sensitivity.**
- `*_drug_ic50_log10` is `log10(IC50 / µM)`. **Lower values also mean greater sensitivity.**
- AUC and log10 IC50 have different units and must not be mixed.
- Expression scales vary by source. Z-score matrices are labelled in their table names and cannot be converted back to absolute expression.
- GSVA scores are dimensionless.

Check the source records before comparing studies.

## Built-in gene sets

The SQLite files do not include the GMT files used for gene-set discovery, enrichment and on-demand pathway scoring. From the repository root, install `msigdbr` and generate the collections:

```bash
Rscript -e 'install.packages("msigdbr", repos = "https://cloud.r-project.org")'
Rscript droma/scripts/make-msigdb-gmt.R
```

By default this writes to `Input/others/gene/msigdb/`. To write elsewhere, pass an output directory to the script and set `DROMA_MSIGDB_DIR` to the same directory when running DROMA. The script uses the MSigDB release provided by your installed `msigdbr`; the archived pathway scores use MSigDB 2026.1.

## Licensing

The code is MIT-licensed. Reused datasets and gene sets retain their source-specific terms; see the Zenodo record and the upstream providers before redistributing derived data.
