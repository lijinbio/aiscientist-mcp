"""MCP server atlas-expression-exploration (stdio).

Flow: resolve_genes -> submit_query -> query_status (poll until COMPLETED) -> get_summary,
plot_dotplot, plot_violin, plot_featureplot -> write_report.
"""

import fcntl
import hashlib
import json
import re
import sys
import tempfile
import urllib.request
from contextlib import contextmanager
from pathlib import Path
from typing import Any, Literal

from aiscientist_mcp.common import jobs
from aiscientist_mcp.common.paths import child_dir
from aiscientist_mcp.common.server import make_server, quiet, run_stdio, tool

from . import SERVER_NAME
from .settings import Settings

HGNC_URL = "https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt"
LEVELS = ("majorclass", "celltype", "region_class")
GENE_RE = re.compile(r"^[A-Za-z0-9._:-]{1,40}$")

server = make_server(
    SERVER_NAME,
    "Gene expression across the annotated cell types of a single-cell atlas. Flow: resolve_genes -> "
    "submit_query -> query_status. Use figures_only for fresh full-cell PNGs. For donor tables use "
    "get_summary, plot_dotplot, plot_violin, plot_featureplot -> write_report. Percentages and means are "
    "descriptive; report donor support (n_donors, frac_donors_detected) with any claim.",
)


def _core():
    from . import core  # scanpy and pandas load here, not at server start

    return core


def _genes(genes):
    names = [g.strip() for g in re.split(r"[,\s]+", genes) if g.strip()]
    bad = [g for g in names if not GENE_RE.match(g)]
    if bad or not names:
        raise ValueError(f"invalid gene names: {bad or genes!r}")
    return names


def _atlas(cfg, atlas):
    a = atlas or cfg.atlas
    if not a or not a.endswith(".h5ad") or not Path(a).is_file():
        raise ValueError(f"atlas not found or not .h5ad: {a!r} (set ATLAS_H5AD or pass atlas)")
    return str(Path(a).resolve())


def _hgnc(cfg):
    p = cfg.hgnc
    if not p.exists() or p.stat().st_size == 0:
        p.parent.mkdir(parents=True, exist_ok=True)
        with tempfile.NamedTemporaryFile(dir=p.parent, delete=False) as f:
            tmp = Path(f.name)
        try:
            urllib.request.urlretrieve(HGNC_URL, tmp)
            tmp.replace(p)
        finally:
            tmp.unlink(missing_ok=True)
    return p


def _resolve(cfg, atlas, genes):
    core = _core()
    names = _genes(genes)
    symbols = core.read_var_names(atlas)
    hgnc = None if all(g in symbols for g in names) else core.load_hgnc(_hgnc(cfg))
    return core.resolve(names, symbols, hgnc)


def _qdir(cfg, query_id):
    return child_dir(cfg.data_dir, query_id, "query_id", must_exist="state.json")


def _completed(cfg, query_id):
    d = _qdir(cfg, query_id)
    if jobs.status(_job_cfg(), d).get("state") != "COMPLETED":
        raise ValueError(f"query {query_id} is not COMPLETED yet; poll query_status")
    if jobs.read_state(d).get("figures_only"):
        from mcp.server.mcpserver.exceptions import ToolError

        raise ToolError(
            "This is a figures-only request. query_status returns its PNGs. Submit a full query for tables or additional exports."
        )
    return d


@contextmanager
def _submit_lock(directory):
    with jobs.managed_file(directory, ".submit.lock").open("a") as stream:
        fcntl.flock(stream, fcntl.LOCK_EX)
        yield


def _job_cfg():
    return jobs.JobSettings.from_env("--cpus-per-task=8 --mem=16G --time=04:00:00")


@tool(server)
def resolve_genes(genes: str, atlas: str = "") -> dict[str, Any]:
    """Resolve gene names (comma- or space-separated; any case; HGNC aliases, previous symbols, HGNC
    or Ensembl IDs) against the atlas genes. Reads only the gene list, so it takes seconds."""
    cfg = Settings.from_env()
    with quiet():
        res = _resolve(cfg, _atlas(cfg, atlas), genes)
    return {"resolution": res.to_dict(orient="records")}


@tool(server)
def submit_query(genes: str, atlas: str = "", rerun: bool = False, figures_only: bool = False) -> dict[str, Any]:
    """Submit full-cell atlas markers. With figures_only=True, poll query_status for fresh PNGs.
    Otherwise the job writes per-cell expression and donor tables for the plot and report tools.
    Local and Slurm jobs return immediately. Inline jobs finish within the call. A completed
    query can be recomputed with rerun=True."""
    cfg, jc = Settings.from_env(), _job_cfg()
    with quiet():
        atlas = _atlas(cfg, atlas)
        res = _resolve(cfg, atlas, genes)
        hits = list(dict.fromkeys(g for g in res["atlas_gene"] if g))
        if not hits:
            return {"state": "UNRESOLVED", "resolution": res.to_dict(orient="records")}
        # Keep distinct panels and atlas versions separate even when a long gene list shares a prefix.
        from .settings import display_settings

        stamp = Path(atlas).stat()
        key = [
            atlas,
            stamp.st_mtime_ns,
            stamp.st_size,
            hits,
            cfg.obs_cols,
            cfg.class_order,
            cfg.target_sum,
            cfg.min_cells_donor,
            figures_only,
        ]
        if figures_only:
            key.extend(display_settings())
        digest = hashlib.sha256(json.dumps(key).encode()).hexdigest()[:20]
        slug = re.sub(r"[^a-zA-Z0-9_-]+", "_", f"{Path(atlas).stem}__{'_'.join(hits)}")[:90]
        qid = f"{slug}__{digest}"
        qdir = child_dir(cfg.data_dir, qid, "query_id")
        qdir.mkdir(parents=True, exist_ok=True)
        with _submit_lock(qdir):
            state = jobs.status(jc, qdir) if (qdir / "state.json").exists() else {}
            if state.get("state") not in (
                "PENDING",
                "RUNNING",
                "CONFIGURING",
                "COMPLETING",
                "SUSPENDED",
                "UNKNOWN",
            ) and (rerun or state.get("state") != "COMPLETED"):
                res.to_csv(qdir / "gene_resolution.tsv", sep="\t", index=False)
                jobs.write_state(qdir, {"query_id": qid, "atlas": atlas, "genes": hits, "figures_only": figures_only})
                cmd = [sys.executable, "-m", "aiscientist_mcp.atlas_expression_exploration.extract", "--h5ad", atlas,
                       "--genes", ",".join(hits), "--outdir", str(qdir), "--obs-cols", cfg.obs_cols,
                       "--class-order", cfg.class_order, "--target-sum", str(cfg.target_sum),
                       "--min-cells-donor", str(cfg.min_cells_donor)]  # fmt: skip
                if figures_only:
                    cmd.append("--figures-only")
                jobs.submit(jc, cmd, qdir, f"{SERVER_NAME}_{qid}")
        state = jobs.status(jc, qdir)
    return {"query_id": qid, "state": state.get("state"), "job_id": state.get("job_id", ""),
            "resolution": res.to_dict(orient="records")}  # fmt: skip


@tool(server)
def query_status(query_id: str) -> dict[str, Any]:
    """State of a query's full-atlas step (PENDING, RUNNING, COMPLETED, FAILED, ...). A preempted
    Slurm job is resubmitted automatically with AISCI_SLURM_FALLBACK."""
    cfg = Settings.from_env()
    with quiet():
        st = jobs.status(_job_cfg(), _qdir(cfg, query_id))
    keep = ("query_id", "state", "job_id", "slurm_opts", "note", "error", "elapsed_s")
    result = {k: st[k] for k in keep if k in st}
    if st.get("figures_only") and st.get("state") == "COMPLETED":
        result.update(json.loads((_qdir(cfg, query_id) / "figures.json").read_text()))
    return result


@tool(server)
def get_summary(
    query_id: str,
    level: Literal["majorclass", "celltype", "region_class"] = "majorclass",
    gene: str = "",
    top: int = 10,
) -> dict[str, Any]:
    """Summary rows ranked by pseudobulk CP10k. level: majorclass, celltype or region_class. Fields:
    n_cells, n_expressing, pct_expressing, mean_lognorm, pseudobulk_cp10k, n_donors, donor_median_cp10k,
    donor_q25_cp10k, donor_q75_cp10k, frac_donors_detected, rank_pseudobulk. An atlas without a class
    column has no majorclass or region_class table: majorclass then gives the celltype rows, with a note."""
    cfg = Settings.from_env()
    if level not in LEVELS:
        raise ValueError(f"level must be one of {LEVELS}")
    d = _completed(cfg, query_id)
    import pandas as pd

    note = ""
    if not (d / f"summary_{level}.tsv").is_file():
        from mcp.server.mcpserver.exceptions import ToolError  # its message reaches the caller

        from .core import NEEDS

        if level != "majorclass":
            raise ToolError(f"this query has no {level} table: the atlas has no {NEEDS[level]} column")
        level, note = "celltype", "The atlas has no class column, so these rows are by cell type."
    t = pd.read_csv(d / f"summary_{level}.tsv", sep="\t")
    if gene:
        t = t[t.gene.str.upper() == gene.upper()]
    t = t.sort_values(["gene", "rank_pseudobulk"]).groupby("gene", sort=False).head(max(1, int(top)))
    out = {"table": str(d / f"summary_{level}.tsv"), "rows": t.round(6).to_dict(orient="records")}
    return out | ({"level": level, "note": note} if note else {})


@tool(server)
def plot_dotplot(query_id: str) -> dict[str, Any]:
    """Full-cell dot plots by major class and by cell type (PDF with editable text, plus PNG).
    A plot the atlas has no column for, or whose column has one value, is not drawn: see `skipped`."""
    with quiet():
        files, skipped = _core().dotplot(_completed(Settings.from_env(), query_id))
    return {"files": files} | ({"skipped": skipped} if skipped else {})


@tool(server)
def plot_violin(query_id: str, groupby: str = "") -> dict[str, Any]:
    """Binned Scott-bandwidth violin of per-cell log1p(CP10k), all cells; groupby defaults to the class column.
    An atlas without a class column defaults to the cell-type column."""
    with quiet():
        return {"files": _core().violin(_completed(Settings.from_env(), query_id), groupby or None)}


@tool(server)
def plot_featureplot(query_id: str, gene: str = "") -> dict[str, Any]:
    """UMAP pixel maxima with positive q99 color caps. Select one resolved gene for the paired major-class and expression maps when class labels exist."""
    with quiet():
        return {"files": _core().featureplot(_completed(Settings.from_env(), query_id), genes=[gene] if gene else None)}


@tool(server)
def write_report(query_id: str) -> dict[str, Any]:
    """Short Markdown report: resolution, top groups with donor support, figures present, caveats."""
    with quiet():
        path, text = _core().report(_completed(Settings.from_env(), query_id))
    return {"file": path, "markdown": text}


@tool(server)
def list_queries() -> dict[str, Any]:
    """Queries in this server's data directory, with their state."""
    cfg = Settings.from_env()
    out = []
    for p in sorted(cfg.data_dir.glob("*/state.json")):
        st = jobs.read_state(p.parent)
        out.append({"query_id": p.parent.name, "state": st.get("state"), "genes": st.get("genes")})
    return {"data_dir": str(cfg.data_dir), "queries": out}


def main():
    run_stdio(server)


if __name__ == "__main__":
    main()
