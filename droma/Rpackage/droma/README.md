# droma

DROMA (Drug Response Omics association MAp). R package behind the droma web
page and MCP server. It contains the only implementation of the drug–omic
statistics and figures; the HTTP layers are thin adapters.

## Install

From the repository root:

```bash
Rscript -e 'install.packages("remotes", repos = "https://cloud.r-project.org"); remotes::install_deps("droma/Rpackage/droma", dependencies = NA, repos = "https://cloud.r-project.org")'
bash droma/scripts/install-r-package.sh
```

See the [project quick start](../../../README.md#run-locally) for web/API
dependencies and the [data guide](../../../Input/README.md) for the databases.

## Connect

```r
library(droma)

con <- droma_connect("Input/droma.sqlite")
ctrdb <- droma_connect("Input/ctrdb.sqlite")

droma_project_info(con)
droma_available_metrics(con, "CCLE")     # "auc" "log10_ic50"
droma_metric_info("log10_ic50")
```

Connections are opened with `immutable=1`, `SQLITE_RO` and `PRAGMA
query_only`, so a running service can never write to the database.

## Load

```r
# only the requested rows/columns are read
m <- droma_load_matrix(con, "CCLE_mRNA",
                        features = c("TP53", "BRCA1"),
                        samples = c("A549", "MCF7"))

x <- droma_load_drug(con, "CCLE", "Paclitaxel", metric = "auc")
y <- droma_load_drug(con, "CCLE", "Paclitaxel", metric = "log10_ic50")
attr(y, "censor")[1:3]                    # none/right/left/interp/...
```

`metric` is `"auc"` (default) or `"log10_ic50"`. Both are **lower = more
sensitive**. IC50 is stored as log10(µM); the loader does not transform again.

## Analyse

```r
# E: one drug x one feature, pooled across projects
res <- analyzeDrugOmicPair(con, c("CCLE", "GDSC2"), "CACNA1H", "Paclitaxel",
                           metric = "auc")
res$data          # per-dataset rho / p / n
res$meta          # pooled effect, p, n_datasets, tau2, I2
plotCorrelation(res$pairs$CCLE)
createForestPlot(res)

# F: genome-wide screen (about 5 s for 18.9k genes on CCLE)
screen <- batchFindSignificantFeatures(con, "CCLE", "Paclitaxel")
nrow(screen$significant)
plotMetaVolcano(screen)

# G: clinical validation in CTRDB
clin <- analyzeClinicalDrugResponse(con, ctrdb, "Paclitaxel", "CACNA1H",
                                    tumor_type = "breast cancer")
clin$meta
clin$roc_auc
plotClinicalAucForest(clin)
plotClinicalCohorts(clin)
plotClinicalDrugResponseRoc(clin)
```

Clinical figures match the web's Effect sizes / Cohorts / ROC views. The
response distributions use the manuscript's violin, box and sample marks.
ROC curves are calculated within each cohort; their Hanley-McNeil logit-scale
95% CIs match the AUROC forest. The panels report the score direction chosen
from each cohort's response-group medians.

## Serve

```r
# API + static web page
plumber::pr_run(plumber::pr("inst/api/plumber.R"), port = 8000)
```

or use the pure handlers directly (`droma_api_pair()`,
`droma_api_batch()`, `droma_api_clinical()`), which is how the tests
exercise the service without HTTP.

## Test

```r
devtools::test()
```

Tests use `Input/droma.sqlite` (via `DROMA_TEST_DB`) and
`Input/ctrdb.sqlite`. Cache-isolation tests create temporary databases and do
not require the archived paper snapshot in
`Input/snapshots/droma_v1.0.0.sqlite`. Golden anchors are listed in
[`../../README.md`](../../README.md#golden-anchors).
