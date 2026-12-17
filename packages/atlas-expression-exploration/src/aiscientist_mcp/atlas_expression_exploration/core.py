"""Gene-expression query functions (scanpy). Each is also exposed as an MCP tool by server.py.

extract() streams the full atlas and writes <outdir>/query.h5ad (all cells x query genes) plus
summary tables; the plot and report functions read only that file.
"""

import difflib
import hashlib
import json
import logging
import re
from pathlib import Path

import anndata as ad
import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp

from .sources import count_source, feature_axis, obs_columns

LEVELS = ("majorclass", "celltype", "region_class")
# What a level groups by needs: majorclass the class column, region_class the region and class columns.
NEEDS = {"majorclass": "class", "celltype": "cell type", "region_class": "class and region"}
CHUNK_ROWS = 2048
CHUNK_NNZ = 1_000_000
log = logging.getLogger(__name__)


def read_var_names(h5ad):
    """Gene names from `var` only, without loading the matrix."""
    with h5py.File(h5ad, "r") as f:
        _, var_path, mirror = count_source(f)
        return feature_axis(f[var_path], mirror)[2]


def resolve_request(names, h5ad, load_reference):
    """Look up feature IDs and duplicated display symbols on the count matrix's axis."""
    with h5py.File(h5ad, "r") as f:
        _, var_path, mirror = count_source(f)
        ids, symbols, keys = feature_axis(f[var_path], mirror)
    return resolve(names, keys, load_reference, feature_ids=ids if mirror else None, symbols=symbols)


def load_hgnc(path):
    return pd.read_csv(path, sep="\t", dtype=str, low_memory=False).fillna("")


def resolve(names, atlas, hgnc, *, feature_ids=None, symbols=None):
    """Resolve exact features, case-insensitive names and HGNC aliases to unambiguous count columns."""
    upper = {}
    for key, symbol in zip(atlas, atlas if symbols is None else symbols, strict=True):
        upper.setdefault(str(symbol).upper(), []).append(key)
    ids = {} if feature_ids is None else {i.upper(): g for i, g in zip(feature_ids, atlas, strict=True)}
    rows = []
    for q in names:
        hit, how, cand = "", "unresolved", ""
        matches = upper.get(q.upper(), [])
        if q.upper() in ids:
            hit = ids[q.upper()]
            how = "exact" if hit == q else "feature_id"
        elif q in matches:
            hit, how = q, "exact"
        elif len(matches) == 1:
            hit, how = matches[0], "case_insensitive"
        elif matches:
            how, cand = "ambiguous", ",".join(sorted(matches))
        else:
            if callable(hgnc):
                hgnc = hgnc()
            for method, col in [("hgnc_symbol", "symbol"), ("hgnc_previous", "prev_symbol"),
                                ("hgnc_alias", "alias_symbol"), ("hgnc_id", "hgnc_id"),
                                ("ensembl_id", "ensembl_gene_id")]:  # fmt: skip
                m = hgnc[col].str.upper().str.split("|").apply(lambda v, q=q: q.upper() in v)
                if not m.any():
                    continue
                found = set()
                for _, r in hgnc[m].iterrows():  # approved symbol, else a previous symbol the atlas uses
                    syms = [r.symbol] if r.symbol.upper() in upper else r.prev_symbol.split("|")
                    found.update(key for sym in syms for key in upper.get(sym.upper(), []))
                if len(found) == 1:
                    hit, how = found.pop(), method
                elif found:
                    how, cand = "ambiguous", ",".join(sorted(found))
                else:
                    how, cand = "not_in_atlas", ",".join(sorted(hgnc.loc[m, "symbol"]))
                break
            else:
                close = difflib.get_close_matches(q.upper(), list(upper), n=5, cutoff=0.75)
                cand = ",".join(upper[c][0] for c in close)
        rows.append({"query": q, "atlas_gene": hit, "method": how, "candidates": cand})
    return pd.DataFrame(rows)


def natural(s):
    return [int(t) if t.isdigit() else t.lower() for t in re.split(r"(\d+)", str(s))]


def obs_roles(obs_cols):
    """The class, cell-type, region and donor columns of ATLAS_OBS_COLS, then the extra ones.

    An atlas may have no class column or no region column: an empty position (",celltype,,donor")
    leaves that grouping out. The cell-type and donor columns are required: every table groups cells
    by cell type or a coarser label, and donor support is counted with every group.
    """
    cols = [c.strip() for c in obs_cols.split(",")]
    cols += [""] * (4 - len(cols))
    cls, typ, reg, donor = cols[:4]
    if not typ or not donor:
        raise ValueError(
            "ATLAS_OBS_COLS needs a cell-type column (2nd) and a donor column (4th); the class (1st) and "
            f"region (3rd) columns may be left empty: got {obs_cols!r}"
        )
    return cls, typ, reg, donor, [c for c in cols[4:] if c]


def level_keys(cls, typ, reg):
    """The summary levels this atlas's columns allow, with their grouping columns."""
    keys = {"majorclass": [cls], "celltype": [typ], "region_class": [reg, cls]}
    return {name: k for name, k in keys.items() if all(k)}


def summarize(q, keys, donor, min_cells):
    """Aggregate sparse gene columns by observed groups and eligible donor/group pairs."""
    grouped = q.obs.groupby(keys, observed=True, sort=True)
    sizes = grouped.size()
    labels = sizes.index.to_frame(index=False)
    group = grouped.ngroup().to_numpy(dtype=np.intp)
    n = sizes.to_numpy()
    totals = q.obs["total_counts"].to_numpy()
    group_totals = np.bincount(group, weights=totals, minlength=len(n))

    donor_codes, donors = pd.factorize(q.obs[donor])
    pair_keys, pair = np.unique(group * len(donors) + donor_codes, return_inverse=True)
    eligible = np.bincount(pair) >= min_cells
    donor_groups = (pair_keys // len(donors))[eligible]
    donor_totals = np.bincount(pair, weights=totals)[eligible]
    n_donors = np.bincount(donor_groups, minlength=len(n))

    counts = q.layers["counts"].tocsc()
    normalized = q.X.tocsc()
    rows = []
    for j, gene in enumerate(q.var_names):
        start, stop = counts.indptr[j : j + 2]
        cell = counts.indices[start:stop]
        raw = counts.data[start:stop]
        groups = group[cell]
        detected = np.bincount(groups[raw > 0], minlength=len(n))
        bulk = np.bincount(groups, weights=raw, minlength=len(n))
        donor_bulk = np.bincount(pair[cell], weights=raw, minlength=len(pair_keys))[eligible]
        start, stop = normalized.indptr[j : j + 2]
        log_sum = np.bincount(
            group[normalized.indices[start:stop]], weights=normalized.data[start:stop], minlength=len(n)
        )

        t = labels.copy()
        t["gene"] = gene
        t["n_cells"] = n
        t["n_expressing"] = detected
        t["pct_expressing"] = 100 * detected / n
        t["mean_lognorm"] = log_sum / n
        t["pseudobulk_cp10k"] = np.divide(bulk, group_totals, out=np.full(len(n), np.nan), where=group_totals > 0) * 1e4
        t["n_donors"] = n_donors
        donor_cp10k = (
            np.divide(donor_bulk, donor_totals, out=np.full(len(donor_bulk), np.nan), where=donor_totals > 0) * 1e4
        )
        dg = pd.Series(donor_cp10k).groupby(donor_groups)
        for name, quantile in (("median", 0.5), ("q25", 0.25), ("q75", 0.75)):
            t[f"donor_{name}_cp10k"] = dg.quantile(quantile).reindex(range(len(n))).to_numpy()
        with_detection = np.bincount(donor_groups[donor_bulk > 0], minlength=len(n))
        t["frac_donors_detected"] = np.divide(with_detection, n_donors, out=np.full(len(n), np.nan), where=n_donors > 0)
        t["rank_pseudobulk"] = t["pseudobulk_cp10k"].rank(ascending=False, method="min").astype("Int64")
        rows.append(t)
    return pd.concat(rows, ignore_index=True)


def _csc_query_counts(encoded, indices, n_obs):
    """Scan CSC nonzeros once; row slicing a backed CSC first loads every column.

    Library totals need every gene, but only query-column overlaps are retained.
    Copies of overlaps keep small queries from retaining the complete read blocks.
    Memory is bounded by one NNZ block, row totals and the requested output matrix.
    """
    indptr = np.asarray(encoded["indptr"])
    intervals = [(int(indptr[index]), int(indptr[index + 1])) for index in indices]
    values, rows = [[] for _ in indices], [[] for _ in indices]
    totals = np.zeros(n_obs, dtype=np.float64)
    for start in range(0, len(encoded["data"]), CHUNK_NNZ):
        stop = min(start + CHUNK_NNZ, len(encoded["data"]))
        data = encoded["data"][start:stop]
        row = encoded["indices"][start:stop]
        # add.at handles repeated row indices across columns (and duplicate
        # entries within a sparse column) without dropping any contribution.
        np.add.at(totals, row, data)
        for pos, (left, right) in enumerate(intervals):
            lo, hi = max(left, start) - start, min(right, stop) - start
            if lo < hi:
                values[pos].append(data[lo:hi].copy())
                rows[pos].append(row[lo:hi].copy())
    pointers = np.cumsum([0, *(sum(len(part) for part in column) for column in values)], dtype=np.int64)
    values = [part for column in values for part in column]
    rows = [part for column in rows for part in column]
    selected = sp.csc_matrix(
        (
            np.concatenate(values) if values else np.empty(0, dtype=encoded["data"].dtype),
            np.concatenate(rows) if rows else np.empty(0, dtype=encoded["indices"].dtype),
            pointers,
        ),
        shape=(n_obs, len(indices)),
    )
    return selected.tocsr(), totals


def extract(h5ad, genes, outdir, obs_cols, class_order, target_sum=1e4, min_cells_donor=10, figures_only=False):
    """Keep query genes while summing full-library counts in bounded matrix chunks."""
    out = Path(outdir)
    out.mkdir(parents=True, exist_ok=True)
    # Reading only named HDF5 elements also excludes unrelated raw/layers, which
    # an AnnData backed reader may still materialize before the matrix is sliced.
    with h5py.File(h5ad, "r") as handle:
        matrix_path, var_path, mirror = count_source(handle)
        cls, typ, reg, donor, extra = obs_roles(obs_columns(handle, obs_cols, mirror))
        cols = list(dict.fromkeys(c for c in (cls, typ, reg, donor, *extra) if c))
        if figures_only:
            cols = list(dict.fromkeys(c for c in (cls, typ) if c))
        frame = handle["obs"]
        var = ad.io.read_elem(handle[var_path])
        if mirror:
            ids, _, var_keys = feature_axis(handle[var_path], True)
            var["feature_id"] = ids
            var.index = var_keys
        missing = sorted(set(cols) - set(frame))
        if missing:
            raise ValueError(f"atlas is missing observation columns {missing}; configure ATLAS_OBS_COLS")
        if "obsm/X_umap" not in handle:
            raise ValueError("atlas must provide obsm['X_umap']")
        indices = var.index.get_indexer(genes)
        if (indices < 0).any():
            raise ValueError("query genes must be resolved against the atlas first")
        index_key = frame.attrs["_index"]
        obs = pd.DataFrame({col: ad.io.read_elem(frame[col]) for col in cols}, index=None)
        obs.index = pd.Index(ad.io.read_elem(frame[index_key]), name=None if index_key == "_index" else index_key)
        encoded = handle[matrix_path]
        kind = encoded.attrs.get("encoding-type", "array")
        coords = ad.io.read_elem(handle["obsm/X_umap"])
        if kind == "csc_matrix":
            selected, totals = _csc_query_counts(encoded, indices, len(obs))
        elif kind != "csr_matrix":
            totals = np.empty(len(obs), dtype=np.float64)
            chunks = []
            for start in range(0, len(obs), CHUNK_ROWS):
                stop = min(start + CHUNK_ROWS, len(obs))
                chunk = encoded[start:stop, :]
                totals[start:stop] = np.ravel(chunk.sum(axis=1, dtype=np.float64))
                chunks.append(sp.csr_matrix(chunk[:, indices]))
            selected = sp.vstack(chunks, format="csr")
    if kind == "csr_matrix":
        from .reader import read_csr
        from .settings import reader_settings

        selected, totals = read_csr(h5ad, indices, *reader_settings(), path=matrix_path)
    selected.sum_duplicates()
    selected.eliminate_zeros()
    obs["total_counts"] = totals
    q = ad.AnnData(
        selected.astype(np.float32, copy=not figures_only),
        obs=obs,
        var=var.iloc[indices].copy(),
        obsm={"X_umap": coords},
    )
    log.info("extracted %s without loading the full atlas matrix", q)
    if not figures_only:
        q.layers["counts"] = selected
    scale = np.divide(target_sum, totals, out=np.zeros_like(totals), where=totals > 0)
    for row in range(0, q.n_obs, 65536):
        ptr = q.X.indptr[row : row + min(65536, q.n_obs - row) + 1]
        data = q.X.data[ptr[0] : ptr[-1]]
        data[:] = data * np.repeat(scale[row : row + len(ptr) - 1], np.diff(ptr))
        np.log1p(data, out=data)
    q.uns["log1p"] = {"base": None}
    for col in cols:
        cat = pd.Categorical(q.obs[col]).remove_unused_categories()
        cat = cat.rename_categories(cat.categories.astype(str))
        if (cat.codes < 0).any():
            if "NA" not in cat.categories:
                cat = cat.add_categories(["NA"])
            cat = cat.fillna("NA")
        q.obs[col] = cat
    major = None
    if cls:  # cell types in class order, each under the class most of its cells have
        observed = list(q.obs[cls].cat.categories)
        pref = [c for c in class_order.split(",") if c in observed]
        classes = pref + sorted(set(observed) - set(pref), key=natural)
        major = q.obs.groupby(typ, observed=True)[cls].agg(lambda s: s.value_counts().index[0])
        types = sorted(major.index, key=lambda t: (classes.index(major[t]), natural(t)))
        q.obs[cls] = pd.Categorical(q.obs[cls], classes, ordered=True)
    else:
        types = sorted(q.obs[typ].cat.categories, key=natural)
    q.obs[typ] = pd.Categorical(q.obs[typ], types, ordered=True)
    q.uns["query"] = {"genes": list(genes), "class_col": cls, "type_col": typ, "region_col": reg,
                      "donor_col": donor, "target_sum": target_sum,
                      "min_cells_donor": min_cells_donor, "source": str(h5ad), "counts_path": matrix_path}  # fmt: skip
    if figures_only:
        from aiscientist_mcp.common.jobs import write_json

        from .plots import plot_query

        files, skipped = plot_query(q, out, ("dotplot", "violin", "featureplot"), formats=("png",))
        write_json(
            out,
            "figures.json",
            {"files": files, "skipped": skipped, "counts_path": matrix_path, "class_col": cls, "type_col": typ},
        )
        return
    q.write_h5ad(out / "query.h5ad")
    q.X = q.X.tocsc()
    q.layers["counts"] = q.layers["counts"].tocsc()

    for name, keys in level_keys(cls, typ, reg).items():
        tab = summarize(q, keys, donor, min_cells_donor)
        if name == "celltype" and major is not None:
            tab.insert(1, cls, tab[typ].map(major))
        tab.to_csv(out / f"summary_{name}.tsv", sep="\t", index=False, float_format="%.6g")


def _plot(qdir, kind, groupby=None, genes=None, vmax_quantile=0.99):
    from .plots import plot_query

    with h5py.File(Path(qdir) / "query.h5ad") as f:
        meta = ad.io.read_elem(f["uns/query"])
        cols = {c for c in (meta.get("class_col"), meta["type_col"], groupby) if c}
        if not cols.issubset(f["obs"].keys()):
            raise ValueError("unknown grouping column")
        obs = pd.DataFrame({col: ad.io.read_elem(f["obs"][col]) for col in cols})
        q = ad.AnnData(ad.io.read_elem(f["X"]), obs=obs, var=ad.io.read_elem(f["var"]))
        q.uns["query"] = meta
        if kind == "featureplot" and "obsm/X_umap" in f:
            q.obsm["X_umap"] = f["obsm/X_umap"][:]
    out = Path(qdir)
    if kind == "featureplot" and genes is not None:
        genes = list(dict.fromkeys(genes))
        if genes != list(q.var_names):
            # Atlas symbols can contain path separators. Keep each selection in
            # its own directory and reserve the query root for the overview.
            digest = hashlib.sha256(json.dumps(genes).encode()).hexdigest()[:20]
            out = out / "selected_markers" / digest
    return plot_query(q, out, (kind,), groupby=groupby, genes=genes, vmax_quantile=vmax_quantile)


def dotplot(qdir):
    return _plot(qdir, "dotplot")


def violin(qdir, groupby=None):
    return _plot(qdir, "violin", groupby=groupby)[0]


def featureplot(qdir, vmax_quantile=0.99, genes=None):
    return _plot(qdir, "featureplot", genes=genes, vmax_quantile=vmax_quantile)[0]


def md_table(df):
    rows = [list(map(str, r)) for r in df.itertuples(index=False)]
    return "\n".join(["| " + " | ".join(df.columns) + " |", "|" + "---|" * len(df.columns)]
                     + ["| " + " | ".join(r) + " |" for r in rows])  # fmt: skip


def marker_overview(table, group):
    """One row per marker; include all tied groups and keep each group's statistics aligned."""
    rows = []
    for gene, values in table.groupby("gene", sort=False):
        if not values["n_expressing"].any():
            rows.append([gene, "No detection", "0", "0", "—"])
            continue
        top = values[values["rank_pseudobulk"] == 1]
        rows.append(
            [
                gene,
                ", ".join(top[group].astype(str)),
                ", ".join(f"{v:.1f}" for v in top["pct_expressing"]),
                ", ".join(f"{v:.3g}" for v in top["pseudobulk_cp10k"]),
                ", ".join(str(int(v)) for v in top["n_donors"]),
            ]
        )
    return md_table(
        pd.DataFrame(
            rows, columns=["Marker", f"Leading group ({group})", "Detected (%)", "Pseudobulk CP10k", "Eligible donors"]
        )
    )


def report(qdir, min_donors=5, max_rows=20):
    """Short Markdown report from the tables and any figures present. Returns (path, text).

    By class, with the top cell types under each gene; by cell type when the atlas has no class column
    or its class column has one value. The report says which groupings the atlas did not allow."""
    d = Path(qdir)
    res = pd.read_csv(d / "gene_resolution.tsv", sep="\t", keep_default_na=False)
    ct = pd.read_csv(d / "summary_celltype.tsv", sep="\t")
    typ = ct.columns[0]
    maj = pd.read_csv(d / "summary_majorclass.tsv", sep="\t") if (d / "summary_majorclass.tsv").is_file() else None
    by_class = maj is not None and maj.iloc[:, 0].nunique() > 1
    main, grp = (maj, maj.columns[0]) if by_class else (ct, typ)
    lines = [f"# Expression of {', '.join(main.gene.unique())}", "", "## Gene name resolution", "",
             md_table(res), ""]  # fmt: skip
    if maj is None:
        lines += [f"The atlas has no class column, so the results are by cell type ({typ}): there is no class "
                  "table, region-by-class table or dot plot by class.", ""]  # fmt: skip
    elif not by_class:
        lines += [f"The class column ({maj.columns[0]}) has one value, {maj.iloc[0, 0]}, so the results are by "
                  f"cell type ({typ}).", ""]  # fmt: skip
    elif not (d / "summary_region_class.tsv").is_file():
        lines += ["The atlas has no region column, so there is no region-by-class table.", ""]
    lines += [
        "## Marker summary",
        "",
        "Groups are ranked by pooled CP10k. Tied groups and their statistics appear in the same order.",
        "",
        marker_overview(main, grp),
        "",
    ]
    for g, t in main.groupby("gene", sort=False):
        t = t.sort_values("rank_pseudobulk")
        top = t.iloc[0]
        if not t["n_expressing"].any():
            lines += [f"## {g}", "", "No cells had a positive raw count for this marker.", ""]
            continue
        said = (f"Highest in {top[grp]}: {top.pseudobulk_cp10k:.3g} pseudobulk CP10k, {top.pct_expressing:.1f}% of "
                f"{top.n_cells:,} cells, detected in {top.frac_donors_detected:.0%} of {top.n_donors} donors")  # fmt: skip
        if len(t) > 1:
            nxt = t.iloc[1]
            said += (f"; {top.pseudobulk_cp10k / max(nxt.pseudobulk_cp10k, 1e-12):.1f}-fold above {nxt[grp]} "
                     f"({nxt.pseudobulk_cp10k:.3g} CP10k)")  # fmt: skip
        lines += [f"## {g}", "", said + "."]
        if by_class:
            c = ct[(ct.gene == g) & (ct.n_donors >= min_donors)].sort_values("rank_pseudobulk").head(5)
            lines.append(f"Top cell types with >= {min_donors} donors: "
                         + ", ".join(f"{r[typ]} ({r.pseudobulk_cp10k:.3g}, {r.pct_expressing:.1f}%)"
                                     for _, r in c.iterrows()) + ".")  # fmt: skip
        shown = t if by_class else t.head(max_rows)
        lines += [
            "",
            md_table(shown[[grp, "n_cells", "pct_expressing", "pseudobulk_cp10k", "n_donors", "donor_median_cp10k",
                            "frac_donors_detected"]].round(3)),
            "",
        ]  # fmt: skip
        if len(shown) < len(t):
            lines += [f"The other {len(t) - len(shown)} cell types are in summary_celltype.tsv.", ""]
    figs = [p for s in ("dotplot_*", "violin_*", "featureplot") for p in sorted(d.glob(f"{s}.png"))]
    lines += ["## Figures", ""] + [f"![{p.stem}]({p.name})\n" for p in figs]
    lines += [
        "## Caveats", "",
        "- snRNA-seq measures nuclear transcripts; low-level detection across many classes can be ambient RNA.",
        ("- Percentages and means over cells are descriptive, not tests; compare groups with donor-aware "
         "pseudobulk DE."),
        "- Pooled multi-donor labels count as one donor; cell-type labels are the atlas annotation.",
    ]  # fmt: skip
    text = "\n".join(lines) + "\n"
    (d / "report.md").write_text(text)
    return str(d / "report.md"), text
