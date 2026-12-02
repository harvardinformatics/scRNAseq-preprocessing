# Tests

These tests are intended to run from the repository root in any environment where `snakemake` and `pytest` are available on `PATH`. How that environment is created or activated is site-specific; for example, an HPC may require loading a module before `conda activate` is available.

Example:

```bash
conda env create -f environment.yml
conda activate scrnaseq-preprocessing-tests
pytest tests
```

`python -m pytest tests` is also fine when `python` resolves to the same environment that provides `pytest` and `snakemake`. If it does not, the active shell is likely resolving commands from different environments. Confirm with:

```bash
which python
which pytest
which snakemake
```

The dry-run DAG test uses the small CellRanger-style input data in `testdata/` and the test-specific sample sheet `testdata/samplesheet_test.tsv`. The tests override `sampleTable` on the Snakemake command line, so they do not use the normal workflow `samplesheet.tsv`. They do not require `--conda-prefix`, a cluster profile, or any site-specific paths. Sample-sheet validation tests cover malformed headers, duplicate sample IDs, missing or incomplete 10x data paths, absolute `tenx_datadir` values, and multi-sample DAG expansion. Config validation tests cover required keys, allowed method values, threshold types/ranges, invalid-config failures, and dry-run DAG variants driven by method-list config changes. The default suite also runs `snakemake --lint` against the test-data configuration, which catches workflow-structure problems such as missing `log:` directives, helper functions embedded in rule files, long `run:` blocks that should live in scripts, path-composition warnings, missing rule-level conda/container declarations, and shell commands that directly interpolate global workflow variables instead of passing values through `params`.

GitHub Actions runs the default test suite via `.github/workflows/tests.yml`, using the same top-level `environment.yml` test runner environment and caching Snakemake-created rule environments under `.snakemake/conda`.

The default suite also includes the downsampling fixture/reference checks and a dry-run of `workflow_mode=downsample_only`. Optional downsampling execution tests can be run with `pytest tests/downsampling --run-downsample-rule -q` or `pytest tests/downsampling --run-downsample-workflow -q`, and both are available as manual GitHub Actions dispatch jobs.

The default test suite also includes a focused local rule-execution smoke test. It runs the real `tenx2seuratrds`, `find_markers`, and `combine_markers` rule chain against `testdata/`, using Snakemake's `--use-conda` support and writing outputs under pytest's temporary directory. This catches broken R package imports, script argument drift, invalid Seurat object creation, and marker CSV schema changes without submitting to SLURM.

`tests/test_r_env_pin.py` checks that this R environment holds exactly the packages `workflow/envs/scrnaseq_r.linux-64.pin.txt` lists. It builds the environment as the rules would, or reuses it, and compares the package files conda recorded with the pin file's. When `conda create --file` on the pin file fails, Snakemake logs a warning and builds the environment from `scrnaseq_r.yml` instead, with the newest build of every package that file leaves open. The full workflow test would then fail only with small numeric differences from the reference, and pytest would hide the warning, because it captures Snakemake's output. This test fails on its own instead, listing the packages that differ and the error conda gave.

The default suite also covers the optional mitochondrial-gene lists and regression (the sample sheet's `mt_genes` column and the config's `vars_to_regress`; see the main README). Config and sample-sheet validation tests cover the type, allowed values and duplicates of `vars_to_regress`; `mt_genes` files that do not exist, list no gene ID or name none of the sample's features; relative `mt_genes` paths; a sample without mitochondrial features when `percent.mt` is regressed out; and, from dry runs, that every script that calls `SCTransform` receives `--vars-to-regress` (empty by default) and every script that builds an object from the sample's features receives its `--mt-genes`. `tests/test_vars_to_regress.py` runs the R scripts on `testdata/` with `testdata/mt_genes_test.txt`, which lists five nuclear-encoded respiratory-chain genes in place of the mitochondrial genes the test data lack, and on a copy of the test matrix that renames the same genes `mt-...` or `MT-...` for the `"(?i)^mt-"` pattern to find. It runs the `tenx2seuratrds` rule with the list and `vars_to_regress: [percent.mt]`; `scdblfinder.R` and `doubletfinder.R`, each with the pattern and with the list, with and without regression, from inputs that default to their SCT assay (the `doubletfinder.R` cases need an Rscript with DoubletFinder first on PATH: the R environment Snakemake creates lacks it until the workflow's `install_doubletfinder` rule installs it from GitHub, and without one they are skipped); `posthocfilter_threshold.R` from an upstream object whose `percent.mt` was computed on its SCT assay, as the doublet-removal steps used to compute it; `posthocfilter_mad.R` from a `scdblfinder.R` output whose SCT counts are set to zero in three cells, which must keep exactly the cells that are not low outliers in their RNA counts (its outlier criteria measure the RNA counts, which those cells keep, not the SCT counts) and compute `percent.mt` on the RNA counts; and `posthocfilter_threshold.R` and `downsample_clusters.R` regressing `percent.mt`. `tests/check_percent_mt.R` recomputes `percent.mt` from the matrix files, checks the mitochondrial features each object records, checks that every step stores `percent.mt` computed on the RNA counts (failing if the SCT assay would give the same values, which would leave the check unable to tell them apart), and checks that the regression leaves every `SCTransform` residual uncorrelated with `percent.mt`; `tests/check_mt_gene_mapping.R` checks that listed IDs map to the row names Seurat gives duplicated names and names containing `_` or `|`. Regressing `percent.mt` without a mitochondrial feature, a list naming no feature, and an unknown variable must each fail with a message naming the sample. A static test checks that no script under `workflow/scripts` calls `PercentageFeatureSet()` or stores a `percent.mt` column except `add_percent_mt()` in `regression_utils.R`, and that its calls pass `assay = "RNA"`. Another checks that every `as.SingleCellExperiment()` call there (scDblFinder's input, the MAD filter's QC metrics) passes `assay = "RNA"` and every `FindMarkers()` call `assay = "SCT"`: every saved object defaults to its SCT assay, which `as.SingleCellExperiment()` otherwise makes the main experiment.

The R output validator also checks that the Seurat object has at least 100 features and 100 cells; metadata rows match the cell count; barcode row names are present, unique, and nonempty; `orig.ident`, `nCount_RNA`, `nFeature_RNA`, `percent.mt`, and `seurat_clusters` metadata columns exist; RNA count and feature-count metadata values are finite and positive; mitochondrial percentages are finite and within `[0, 100]`; at least two clusters are present; PCA and UMAP reductions exist; the marker table is nonempty and has the expected columns; marker gene symbols are present and nonempty; marker numeric columns are finite; marker p-value and percent columns are within `[0, 1]`; marker clusters are present in the Seurat metadata; markers are reported for at least two clusters; and the marker `workflow` column matches the expected test workflow label. The test runner environment is defined in the repository-level `environment.yml`; the shared R environment used by every R rule is still created by Snakemake from `workflow/envs/scrnaseq_r.yml`, using `workflow/envs/scrnaseq_r.linux-64.pin.txt` on Linux to recreate the locked package set. A separate lightweight checkpoint-expansion test uses a fake `Rscript` to materialize the `marker_manifest` checkpoint, verify that dynamic `find_markers` jobs are generated for each cluster id, and confirm that `combine_markers` receives the expected marker chunks.


## Optional conda and container validation

The default suite validates that workflow conda environment files are well formed, that rule-level conda references resolve to existing files, that every conda rule uses the shared R environment `scrnaseq_r.yml`, that `install_doubletfinder` installs a fixed DoubletFinder commit, and that container declarations are recognizable. Expensive network-dependent validation is opt-in:

```bash
pytest tests --run-conda-validation
pytest tests --run-container-validation
pytest tests --run-doubletfinder-install
```

`--run-conda-validation` creates each `workflow/envs/*.yml` environment (now the single shared R environment, `scrnaseq_r.yml`) in a pytest temporary directory and checks that every R package the workflow scripts load imports; on Linux it creates the environment from the matching `*.linux-64.pin.txt` file so validation exercises the locked package specs used by Snakemake. To validate one environment, pass `--conda-env-name ENV_FILE`, for example `--conda-env-name scrnaseq_r.yml`; GitHub Actions uses this selector to run conda validation as one matrix job per env. `--run-container-validation` pulls the pinned CellBender container digest with Docker, Apptainer, or Singularity. `--run-doubletfinder-install` runs the networked Snakemake `install_doubletfinder` rule and confirms that `DoubletFinder` can be imported from the created rule environment.


## Optional full workflow run

The default tests build and inspect the DAG and run a focused local R-rule smoke test. To submit the full test-data workflow and verify all declared outputs against the reference snapshot, opt in explicitly:

```bash
pytest tests --run-workflow
```

The full-run test calls `tests/run_test_workflow.sh`, which uses `testdata/samplesheet_test.tsv` and overrides the workflow output directories with `resultsDir=testdata/results` and `downsampleResultsDir=testdata/results/downsampling`. The manifest in `tests/test_sample_rule_output_files.txt` is therefore written with paths under `testdata/results/`.

For testing, omit `--snakemake-conda-prefix` so Snakemake uses its default `.snakemake/conda` location under the repository root. Snakemake includes the `*.linux-64.pin.txt` contents in environment hashes, so changing a lock file creates a new rule environment. The runner assumes that the current environment already provides `snakemake` on `PATH`.

The GitHub-hosted full workflow action uses `tests/bin/cellbender` as a test shim for the CellBender rule because hosted runners do not provide the GPU-enabled CellBender container runtime used on the cluster. The shim copies the reference CellBender H5 outputs into the expected rule outputs, while the rest of the workflow runs normally and is still compared against the reference snapshot. Cluster/HPC runs of `pytest tests --run-workflow` do not use this shim unless `tests/bin` is explicitly added to `PATH`.

The action runs in a `rockylinux:8.10` container, the cluster's OS, with `LANG=en_US.UTF-8`, so that R computes with the cluster's C math library (glibc 2.28), as when the reference outputs were made. Outside it, on the runner's own Ubuntu, `SCTransform` estimates the dispersion of a few nearly Poisson genes slightly differently. Under Ubuntu 26.04, which `ubuntu-latest` became in November 2026, that changed a few rounded SCT counts in two of the reference objects and moved two cells to another cluster. The action caches its Snakemake environments under their own key, because Snakemake hashes each environment's path into its directory name, and the container's checkout path differs from the runner's.

When that action fails, it uploads `testdata/results`, Snakemake's logs and the package list of each rule environment as the `full-workflow-outputs` artifact, kept for 14 days. On GitHub Actions, failing tests also print their report as an error annotation, which the run's summary page shows.


## Reference outputs

The full workflow test compares regenerated files in `testdata/results/` against reference files under `tests/reference_outputs/`. The compared file list is in `tests/test_reference_output_files.txt`. Seurat `.rds` files are compared at the metadata-table level, marker CSVs are compared by columns and `(cluster, genesymbol)` rows with numeric tolerance, emptyDrops matrix files are compared after gzip decompression, CellBender H5 outputs are compared with `h5diff`, and remaining durable outputs are compared byte-for-byte. Seurat metadata numeric columns use a strict default tolerance, except `neighborhood_purity`, which allows an absolute tolerance of `0.05`. It is a derived nearest-neighbor metric, `bluster::neighborPurity()` with `k = 50` and `weighted = TRUE`: the share of a cell's neighbours that are in its own cluster, where its neighbours are the cells within the median, over all cells, of the distance to the 50th-nearest neighbour (so about 50 of them), each counted in inverse proportion to its cluster's size. One neighbour more or fewer at a cluster's edge therefore moves a cell's purity by up to about 1/50 = 0.02, or more when that neighbour's cluster is small or the cell has fewer neighbours, and small numerical differences across R/Bioconductor builds and machines can make such a change even when barcode order and `seurat_clusters` match. OpenBLAS, for one, picks its kernels by CPU: with the Haswell kernel, which it picks on GitHub's AMD runners, one cell of a test object differs by 0.029 from the references made on the FASRC cluster, and cells of other objects by up to 0.014. Override that tolerance with `SEURAT_METADATA_NEIGHBORHOOD_PURITY_TOLERANCE` if needed.

Every comparison runs to the end, so one run reports every difference instead of stopping at the first. For each Seurat object, the report lists each differing metadata column with the number of cells that differ and the largest difference. For each marker table, it lists the missing and extra `(cluster, genesymbol)` rows and each differing column. It also lists every other file that differs.

To refresh the reference snapshot after intentionally changing workflow behavior, first run the full test workflow so `testdata/results/` contains the desired outputs, then run:

```bash
python tests/update_reference_outputs.py
```
