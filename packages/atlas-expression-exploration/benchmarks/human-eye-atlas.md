# Human Eye Cell Atlas benchmark

A 47-gene panel ran on each of 28 versioned CELLxGENE H5ADs across retina, optic nerve, ocular surface, RPE–choroid, and trabecular meshwork–ciliary body. The files range from 20,587 to 3,177,310 cells or nuclei. Collection-wide files overlap with assay releases and cell-type subsets. The per-file table identifies each source by dataset UUID, versioned H5AD URL, catalog SHA-256 and collection. [Results and source versions](human-eye-atlas.tsv)

## Fresh web requests

| MCP request | Minimum | Median | Maximum | Median peak PSS | Maximum peak PSS |
| --- | ---: | ---: | ---: | ---: | ---: |
| 47 markers, PNG figures | 15.0 s | 24.6 s | 134.7 s | 0.74 GiB | 1.71 GiB |
| Full query, exports and report | 14.3 s | 20.3 s | 78.0 s | 0.72 GiB | 1.82 GiB |

Each run started a fresh stdio server in an eight-CPU, 16 GiB Slurm allocation with an empty query cache. Wall time starts at client connection and ends at the last response. Peak proportional set size (PSS) covers the server and its workers, sampled every 0.5 s. Up to eight atlas jobs shared the filesystem concurrently. Page-cache state was uncontrolled. Figures ran first in each task. The later full request could benefit from already-read data and imports. Two tasks were rerun after transient NumPy or pandas import failures on shared storage. The table uses their successful fresh runs.

The figure request produced PNGs for the informative dot-plot groupings, violin and UMAP. The full request independently extracted the raw and normalized marker values, retrieved the RHO summary, generated the PDF and PNG exports, selected RHO alone for a second UMAP and wrote the report. The 47-marker PNGs from the two flows matched byte for byte for each file.

An independent h5py/SciPy reader compared all 584,674,125 marker-by-cell values, barcodes, full-library totals, grouping annotations and stored UMAP coordinates with the source. Raw counts matched exactly. The maximum absolute difference in log1p(counts per 10,000) was 0. Direct calculations verified RHO detection, expression and donor statistics across 1,311 observed groups. The only code difference between the timed snapshot and the linked package revision was in gene resolution. A separate pass with that revision produced the same 1,316 exact marker resolutions. [Tested package revision](https://github.com/lijinbio/aiscientist-mcp/tree/731f825c5173a87978d65e8c1d607a58c5dea726/packages/atlas-expression-exploration)

The timings precede the later change to the report’s one-row-per-marker table. The biological marker checks use dataset-specific cell types and human primary studies. The results include published expectations and observed expression by group. [Literature marker validation](eye-markers.md)

## Reader and display settings

**Count reader.** Five files, one from each region, had ten standalone reader trials apiece. Each trial scanned the source matrix for the same 47 genes, computed every library total and assembled the sparse output. Two trials per configuration used fresh processes in randomized order on shared storage. With eight readers and four-million-entry blocks, within-file median read times ranged from 0.28 to 31.24 s. On the 3.18-million-cell retina file, one, four and eight readers took 226.9, 53.7 and 31.2 s at that block size. With eight readers, peak tree PSS for one-, four- and eight-million-entry blocks reached 0.58, 0.82 and 1.08 GiB. The two one-million-entry trials took 184.8 and 29.4 s. This spread limits conclusions about small timing differences. All configurations returned identical counts and library totals. [Individual reader trials](human-eye-reader-trials.csv)

**Violins.** Production histograms include every cell. Against an unbinned Scott-bandwidth Gaussian density, 512 bins gave within-atlas median relative area errors of 0.13%–0.18% in a seeded check of up to 768 cells per selected group. The largest sampled contour error was 3.01%. A second test used every cell in each atlas’s smallest, middle-ranked and largest group for six markers, with up to 1,066,056 cells per group. Across 87 variable shapes, the within-atlas median errors were 0.204%–0.516% with 128 bins, 0.042%–0.093% with 512 bins, and 0.021%–0.049% with 1,024 bins. The largest single error was 0.46% for RLBP1 in the optic-nerve dendritic-cell group, where one of 65 cells expressed the gene. This error measures the integrated absolute difference between unit-peak violin outlines divided by the reference area.

**UMAP.** Across 220², 440², 660² and 880² grids, independent reductions recovered the same APOE maximum in every occupied pixel. At 440², 99.24%–99.97% of cells shared their pixel’s modal annotation across the five files. Doubling the side to 880 gained at most 0.25 percentage points in agreement and quadrupled the raster area. A positive cell can color an entire pixel even when another class is more frequent there. The default 47-marker overview pools to 220² per gene. A paired single-marker figure uses 440² and requires major-class labels.

## Reproduce the calls

From the repository root, run `uv sync --frozen --package aiscientist-mcp-atlas-expression-exploration`. Download a versioned H5AD from the per-atlas TSV and verify the catalog SHA-256. Save the example as `eye_benchmark.py` and run `.venv/bin/python eye_benchmark.py your-atlas.h5ad` on an eight-CPU allocation. Each flow prints its output directory and query ID.

```python
import asyncio
import os
import sys
import tempfile
from pathlib import Path

from mcp import Client, StdioServerParameters

genes = "GNAT1 PDE6A RHO ARR3 PDE6C GNAT2 PAX6 GAD1 GAD2 SLC6A9 TFAP2B VSX1 VSX2 NETO1 GRIK1 GRM6 TRPM1 SNCG NEFM RBPMS SLC17A6 ONECUT1 ONECUT2 SEPTIN4 PTN ISL1 LHX1 RLBP1 SLN VIM APOE HES1 GLUL GFAP AQP4 SLC1A3 BCAM ESAM GJA4 LRAT RPE RPE65 C1QA C1QB CD74 BEST1 TRPM3"


async def measure(figures_only):
    out = tempfile.mkdtemp(prefix="eye-benchmark-")
    env = dict(
        os.environ,
        ATLAS_H5AD=str(Path(sys.argv[1]).resolve()),
        AISCI_DATA_DIR=out,
        AISCI_EXECUTOR="inline",
        ATLAS_OBS_COLS="auto",
        ATLAS_WORKERS="8",
        ATLAS_BLOCK_NNZ="4000000",
        ATLAS_EXPRESSION_BINS="512",
        ATLAS_GRID_SIZE="440",
    )
    server = StdioServerParameters(
        command=sys.executable, env=env, args=["-m", "aiscientist_mcp.atlas_expression_exploration.server"]
    )
    async with Client(server, raise_exceptions=True, read_timeout_seconds=3600) as client:

        async def call(tool, **args):
            reply = await client.call_tool(tool, args)
            assert not reply.is_error, reply.content
            return reply.structured_content

        query = await call("submit_query", genes=",".join(genes.split()), figures_only=figures_only)
        assert [r["atlas_gene"] for r in query["resolution"]] == genes.split()
        qid = query["query_id"]
        state = await call("query_status", query_id=qid)
        assert state["state"] == "COMPLETED", state
        if not figures_only:
            await call("get_summary", query_id=qid, level="celltype", gene="RHO", top=3)
            for tool in ("plot_dotplot", "plot_violin", "plot_featureplot"):
                await call(tool, query_id=qid)
            await call("plot_featureplot", query_id=qid, gene="RHO")
            await call("write_report", query_id=qid)
        print(out, qid)


for figures_only in (True, False):
    asyncio.run(measure(figures_only))
```
