# Atlas expression exploration

Request arbitrary gene symbols from an annotated single-cell atlas. The server reads the requested genes in one pass through a cell-oriented count matrix. Full-transcriptome library sizes determine normalization, and every cell contributes to the expression summaries. The server uses the atlas embedding for UMAP figures. No precomputed expression index or fixed panel is required.

## Request figures

Call `submit_query` with the following arguments, then pass the returned `query_id` to `query_status` until its state is `COMPLETED`. The completed status contains `files` with the PNG paths and `skipped` with reasons for any omitted dot plots.

```json
{"genes":"RHO,LRAT,CRALBP","figures_only":true}
```

This mode produces class and cell-type dot plots where the grouping is informative, a violin plot and a UMAP image. A single resolved marker produces aligned class and expression maps when class labels exist. A new panel on a row-oriented atlas triggers another count scan. An identical completed request reuses its outputs. Set `rerun` to `true` to recompute it. Figure-only requests have their own query IDs and outputs.

For a per-cell `query.h5ad`, donor-aware tables, PDF exports or a report, omit `figures_only` or set it to `false`. The Markdown report includes a quick marker table with the leading group or groups, detection, pooled CP10k and eligible donors. Undetected genes have their own entry. A full query supports the following tools.

| Tool | Arguments | Result |
| --- | --- | --- |
| `resolve_genes` | `genes`, optional `atlas` | `resolution` with atlas matches and unresolved names |
| `submit_query` | `genes`, optional `atlas`, `rerun`, `figures_only` | `query_id`, `state`, `job_id`, `resolution` for submitted jobs. An entirely unresolved panel returns `UNRESOLVED` and the resolution records. |
| `query_status` | `query_id` | Job state and available timing or error details. Completed figure-only jobs also return PNG paths. |
| `get_summary` | `query_id`, optional `level`, `gene`, `top` | Table path and top rows ranked by pseudobulk CP10k. Levels are `majorclass` (default), `celltype` and `region_class`. |
| `plot_dotplot` | `query_id` | PNG and PDF paths plus any skipped grouping |
| `plot_violin` | `query_id`, optional `groupby` | PNG and PDF paths. Defaults to class, or cell type when the atlas has no class column. |
| `plot_featureplot` | `query_id`, optional `gene` | PNG and PDF paths. Omit `gene` for the query panel, or choose one resolved atlas symbol for a single-marker view. |
| `write_report` | `query_id` | `file` and `markdown` with donor support and available figures |
| `list_queries` | none | Query IDs, genes and job states |

## Read the figures

- Dot area represents the percentage of cells with positive expression. Color represents mean log-normalized expression across all cells in that group, including zeroes.
- Violin frequencies and zero counts use all cells. The displayed density uses a binned Gaussian estimate with Scott bandwidth, 512 positive-expression bins by default, and the observed expression range. Narrow peaks in the same bin can merge.
- UMAPs use each finite coordinate. The expression color is the highest value in the pixel, with a separate cap at each gene’s positive 99th percentile. The default overview pools a 440 × 440 raster into 220 × 220 pixels by maximum. The paired view shows the most frequent major class at each location. A minority-class cell can supply the expression maximum in a pixel labeled with another class. Use the dot plot or summary for prevalence.
- The full query computes pseudobulk and donor statistics from full counts. Use the number of contributing donors alongside a descriptive detection rate or mean.

## Configure the server

Author H5ADs use raw counts in `X`, gene identifiers in the `var` index, annotations in `obs` and coordinates in `obsm["X_umap"]`. For a CELLxGENE RNA H5AD with the official single-cell-curation schema reference, the server reads `raw/X` and its matching `raw/var` when present, or `X` and `var` otherwise. It uses `feature_name` for display. Stable IDs select individual features. A duplicated symbol such as MATR3 returns the candidate IDs. Full-query metadata and the completed figures-only response record the matrix path. The reader handles dense, CSR and CSC matrices. For supported gzip-compressed CSR layouts it can build an accelerated reader using a C compiler and libdeflate from the Python environment. Other layouts use the streamed reader. The container includes the native dependencies.

| Variable | Meaning | Default |
| --- | --- | --- |
| `ATLAS_H5AD` | Atlas path when a call omits `atlas` | Set a path or pass `atlas` to the tool |
| `ATLAS_HGNC` | HGNC complete set, downloaded when needed for resolution | `$AISCI_DATA_DIR/atlas-expression-exploration/hgnc_complete_set.txt` |
| `ATLAS_OBS_COLS` | Class, cell type, region, donor, then optional extras. Leave class or region empty when absent. | `auto` uses the mapping below. |
| `ATLAS_CLASS_ORDER` | Display order of major classes | `Rod,Cone,HC,BC,AC,RGC,MG,Astrocyte,Microglia,RPE` |
| `ATLAS_TARGET_SUM`, `ATLAS_MIN_CELLS_DONOR` | Normalization target and minimum cells per donor/group | `10000`, `10` |
| `ATLAS_WORKERS`, `ATLAS_BLOCK_NNZ` | Parallel CSR readers and target stored entries per block | Up to 8 available CPUs within affinity and Slurm allocation, `4000000` entries |
| `ATLAS_GRID_SIZE`, `ATLAS_EXPRESSION_BINS` | Native square UMAP grid side and positive-expression bins. Higher values increase memory and display detail. | `440`, `512` |
| `AISCI_SLURM` | Slurm submission options | `--cpus-per-task=8 --mem=16G --time=04:00:00` |

With `ATLAS_OBS_COLS=auto`, author files use `majorclass,celltype,tissue,donor,sampleid`. For CELLxGENE files, the server uses `majorclass` when present, `author_cell_type` (otherwise `cell_type`), `Region` (otherwise `tissue` if present), and `donor_id`. A file with no major class uses cell type for its violin and an expression-only UMAP. Set explicit columns to use a published subclass annotation. In the Human Eye Cell Atlas mirror, choose one catalog dataset ID and version per request. Several subsets, assay collections and releases overlap.

`AISCI_EXECUTOR=local` and `slurm` submit a background job. With `inline`, the submit call waits for job completion. See the [shared execution settings](../../README.md).

## Retina performance

The reference dataset has 3,177,310 nuclei and 36,601 genes. The 47-marker benchmark uses a new output directory and no precomputed expression index.

The **standalone reference implementation** took 25.69 s and 0.91 GiB peak process-tree PSS to write four PNGs with eight readers and a cold local atlas file. Its full workflow took 37.34 s and 1.45 GiB. These are launch-to-exit measurements of the standalone program and exclude MCP transport and scheduling.

**MCP stdio measurements for version 0.1.0.** Each request launched a fresh client and server, used the local executor within a Slurm allocation, and read the shared atlas in place with eight CSR readers. Each run used a fresh query directory and Matplotlib font cache. The shared filesystem page cache was unmanaged. Wall time includes client and server startup, submission, status polling, rendering, file output and shutdown. Peak PSS was sampled across the entire process tree about every 0.35 s.

| Request | Launch to exit | Peak tree PSS |
| --- | ---: | ---: |
| 47 markers, four PNGs | 36.17 s | 1.77 GiB |
| RHO, four PNGs including paired class and expression maps | 27.45 s | 1.63 GiB |
| 47 markers, full query, summary retrieval, four PDF and PNG exports, report | 43.13 s | 1.78 GiB |

All fields in the full-query donor tables matched the validated standalone TSVs at their printed precision after aligning 470 major-class, 5,781 cell-type and 1,410 region-by-class rows. The figures-only and full runs both used all cells. These are single-run measurements. Network storage, CPU allocation, input encoding and panel size affect latency.

Compared with the archived per-cell output, all 3,177,310 cell IDs, class/type/region/donor labels, UMAP coordinates, full-library totals and all 19,551,697 nonzero marker counts matched. The maximum absolute difference in normalized expression was 4.77 × 10⁻⁷.

The 28-file Human Eye Cell Atlas study measures fresh requests across five eye regions, checks every selected count and compares reader and figure settings. [Human Eye Cell Atlas benchmark](benchmarks/human-eye-atlas.md)
