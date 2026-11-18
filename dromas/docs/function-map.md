# Function map: DROMA.Set / DROMA.R → DROMAS

Reference packages live in `dromas/ref/` and are read-only. This table records
what was kept, folded into another function, or dropped.

## Data layer (`DROMA.Set`)

| Reference function | DROMAS | Note |
|---|---|---|
| `connectDROMADatabase` / `closeDROMADatabase` | `dromas_connect` / `dromas_disconnect` | `immutable=1` + `SQLITE_RO` + `query_only`; no global connection state |
| `DromaSet`, `MultiDromaSet`, `createDromaSetFromDatabase` | — | replaced by a connection handle; no per-request object construction |
| `loadMolecularProfiles` | `dromas_load_matrix` + `dromas_matrix_table` | column projection instead of `SELECT *` (10 s → ~10 ms for 66 samples) |
| `loadTreatmentResponse` | `dromas_load_drug` | fixed table naming (`_drug_auc` / `_drug_ic50_log10`) and added `metric` |
| `loadMultiProjectMolecularProfiles` / `loadMultiProjectTreatmentResponse` | — | callers loop over projects; each call is already fast |
| `getFeatureFromDatabase` | `dromas_load_matrix` | features are passed directly |
| `listDROMAProjects` / `availableProjects` | `dromas_project_info` / `dromas_api_projects` | |
| `availableMolecularProfiles` / `availableTreatmentResponses` | `dromas_available_metrics` + `.dromas_available_feature_types` | |
| `getDROMAAnnotation` | inline queries against `sample_anno` | no global annotation cache |
| `getOverlappingSamples` | `dromas_match_samples` / `dromas_resolve_samples` | name-first, then `sample_anno` alias matching |
| — | `dromas_cmp_subsets`, `dromas_table_project`, `dromas_metric_info`, `dromas_default_projects`, `dromas_sample_aliases`, `dromas_load_drug_censor`, `dromas_resolve_omics_table` | new helpers for table resolution, metric metadata, Overlay filtering and cross-project expression fallback |
| `getPatientExpressionData` | `dromas_load_patient_expression` | same auto-log rule; reads a single feature row |
| `zscoreNormalize` | inline in `pair.R` | per-feature z-score |
| `updateDROMADatabase`, `storeMatricesInDatabase`, `updateDROMAProjects`, `updateDROMAAnnotation` | — | write/manage operations, out of scope |

## Analysis layer (`DROMA.R`)

| Reference function | DROMAS | Note |
|---|---|---|
| `analyzeDrugOmicPair` | `analyzeDrugOmicPair` | added `con`, `metric`, `censor_filter`; returns `data` / `pairs` / `meta` / `merged` instead of ggplot objects |
| `pairContinuousFeatures` | folded into `pair.R` | uses `dromas_match_samples` instead of a raw name intersection |
| `metaCalcConCon` | `dromas_meta_concon` | same Fisher-z + `meta::metagen`; returns a tidy one-row data.frame |
| `metaCalcConDis` | `dromas_meta_condis` | same Cliff's delta inverse-variance pooling |
| `metaCalcDisDis` | — | not used by E/F/G v1 |
| `batchFindSignificantFeatures` | `batchFindSignificantFeatures` | vectorised `cor()` + t-derived p-values; one project per call |
| `getSignificantFeatures` | `getSignificantFeatures` | added `use_q`, `n_samples_min` |
| `getIntersectSignificantFeatures` | `getIntersectSignificantFeatures` | direction-concordant or any-shared |
| `analyzeClinicalDrugResponse` | `analyzeClinicalDrugResponse` | CTRDB connections passed in; returns data + ROC coordinates instead of plots |
| `batchFindClinicalSigResponse` | `batchFindClinicalSigResponse` | preloads each cohort matrix once |
| `analyzeClinicalMeta` | `dromas_meta_condis` | same pooling |
| `.computeClinicalResponseRoc` (internal) | `dromas_roc` | exported for testing |
| `plotCorrelation`, `plotMultipleCorrelations`, `createForestPlot`, `plotMetaVolcano`, `plotClinicalDrugResponseRoc`, `plotGroupComparison` | same names | ggpubr-free; every function returns a ggplot |
| — | `dromas_to_png_base64` | PNG rendering for the API/MCP responses |
| `calculateGSVAScores`, `analyzeGSVAAssociation`, `batchAnalyzePathwaysWithFeature`, `batchAnalyzePathwayAcrossFeatures`, `runGO`, `runKEGG`, gene-set helpers | — | v2 |
| `getInVitroCandidateFeatures`, `prioritizeIntegratedCandidates`, `buildPriorityTable`, `extractPathwayGeneSupport` | — | v2 (priority funnel) |
| remaining plotting helpers (`generateStatisticalPlots`, `generateTumorTypePlot`, `plotDrugPathwayEffectHeatmap`, ...) | — | v2 / handled by the web layer |

## Intentional behaviour changes

1. **Drug tables are metric-specific.** `loadTreatmentResponse` assumed
   `<project>_drug`; the database now stores `<project>_drug_auc` and
   `<project>_drug_ic50_log10`. `metric` is a first-class parameter from the
   loader to the API and MCP tool.
2. **IC50 is never re-transformed.** Values are read from
   `*_drug_ic50_log10` as-is; `dromas_metric_info()$transform` is
   `"identity"` for both metrics.
3. **Sample matching is not a bare column intersection.** Name matches are
   tried first, then `sample_anno` aliases; each column is used at most once,
   and an ambiguous harmonized id is skipped rather than guessed.
4. **Censoring is visible.** `log10_ic50` results carry a `censor` attribute
   aligned to the returned samples.
5. **No global state.** Every function takes a connection; there is no
   `.GlobalEnv` connection or annotation cache.
