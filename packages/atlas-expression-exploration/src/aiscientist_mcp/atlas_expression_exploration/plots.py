"""Full-cell binned violins, dot summaries, and aligned UMAP rasters."""

import logging
import os
import tempfile
import uuid
from pathlib import Path

import h5py
import numpy as np
import pandas as pd

from .atlas_violin import violin_widths

log = logging.getLogger(__name__)
GRID = 440
OVERVIEW_GRID = 220
BINS = 512


def check_resolution(grid_size, expression_bins):
    if not (2 <= grid_size <= 46340 and expression_bins >= 2):
        raise ValueError(
            "grid size must fit an int32 pixel index and be at least 2; expression bins must be at least 2"
        )


def umap_pixels(coords, grid_size=GRID):
    finite = np.isfinite(coords).all(axis=1)
    pixels = np.full(len(coords), -1, dtype=np.int32)
    if finite.any():
        xy = coords[finite].astype(np.float64)
        low, high = xy.min(axis=0), xy.max(axis=0)
        span = max((high - low).max(), 1e-12)
        xy = (xy - (low + high) / 2) / span + 0.5
        ix, iy = np.clip(xy * grid_size, 0, grid_size - 1).astype(np.int32).T
        pixels[finite] = iy * grid_size + ix
    occupied = np.bincount(pixels[finite], minlength=grid_size**2).reshape(grid_size, grid_size) > 0
    return pixels, occupied


def dominant_classes(pixels, classes, n_classes, grid_size):
    """Most frequent class per occupied pixel. Class order breaks ties; -1 marks empty pixels."""
    valid = pixels >= 0
    pairs = pixels[valid].astype(np.int64) * n_classes + classes[valid]
    keys, counts = np.unique(pairs, return_counts=True)
    positions, labels = np.divmod(keys, n_classes)
    peak = np.zeros(grid_size**2, dtype=np.int64)
    np.maximum.at(peak, positions, counts)
    winners = counts == peak[positions]
    result = np.full(grid_size**2, n_classes, dtype=np.int32)
    np.minimum.at(result, positions[winners], labels[winners])
    result[result == n_classes] = -1
    return result.reshape(grid_size, grid_size)


def overview_raster(values, size=OVERVIEW_GRID):
    """Pool source pixels into the displayed pixels. Works for both maxima and occupancy."""
    n = values.shape[0]
    if n <= size:
        return values
    if n % size == 0:
        factor = n // size
        return values.reshape(size, factor, size, factor).max(axis=(1, 3))
    starts = (np.arange(size) * n + size - 1) // size
    return np.maximum.reduceat(np.maximum.reduceat(values, starts, axis=0), starts, axis=1)


def paired_umap(f, gene, index, occupied, cmap, unit):
    """Matched class and expression rasters for a single marker."""
    import matplotlib.pyplot as plt
    from matplotlib.colors import BoundaryNorm, ListedColormap
    from matplotlib.patches import Patch

    labels = list(f["majorclass/labels"].asstr()[:])
    n = len(labels)
    colors = list(plt.get_cmap("tab10" if n <= 10 else "tab20").colors)[:n]
    if n > len(colors):
        colors.extend(plt.get_cmap("hsv")(np.linspace(0, 1, n - len(colors), endpoint=False)))
    class_cmap = ListedColormap(colors)
    class_norm = BoundaryNorm(np.arange(n + 1) - 0.5, n)
    class_image = np.ma.masked_less(f["umap/class_mode"][:], 0)
    expr = np.ma.array(f["umap/max"][index], mask=~occupied)
    cap = float(f["umap/cap"][index])
    # Reserve enough rows for the category legend, including longer annotation names.
    columns = min(n, max(1, min(4, 48 // max(1, max(map(len, labels))))))
    legend_height = max(0.65, 0.21 * ((n + columns - 1) // columns) + 0.22)
    # Give every native raster pixel at least one physical PNG pixel (export DPI = 110).
    side = max(GRID, occupied.shape[0]) / 110
    width, height = 2 * side + 0.8, side + legend_height + 0.78
    fig = plt.figure(figsize=(width, height))
    bottom = (legend_height + 0.12) / height
    left = fig.add_axes([0.2 / width, bottom, side / width, side / height])
    right = fig.add_axes([(0.6 + side) / width, bottom, side / width, side / height])
    for ax in (left, right):
        ax.set_axis_off()
    left.imshow(class_image, origin="lower", interpolation="nearest", cmap=class_cmap, norm=class_norm)
    left.set_title("Major class\nMost frequent class in each pixel", fontsize=10)
    artist = right.imshow(expr, origin="lower", interpolation="nearest", cmap=cmap, vmin=0, vmax=cap)
    right.set_title(f"{gene}\nHighest expression in each pixel", fontsize=10)
    legends = fig.add_axes([0.2 / width, 0.03 / height, side / width, legend_height / height])
    legends.set_axis_off()
    legends.legend(
        [Patch(facecolor=c) for c in colors],
        labels,
        loc="upper center",
        ncols=columns,
        fontsize=8,
        frameon=False,
        columnspacing=1.0,
        handlelength=1.0,
    )
    scale = fig.add_axes([(0.6 + side) / width, 0.03 / height, side / width, legend_height / height])
    scale.set_axis_off()
    cax = scale.inset_axes([0.15, 0.77, 0.70, min(0.18, 0.12 / legend_height)])
    bar = fig.colorbar(artist, cax=cax, orientation="horizontal", ticks=[0, cap])
    bar.ax.set_xticklabels(["0", f"{cap:.3g}"])
    bar.ax.tick_params(labelsize=8)
    detected = f["umap/detected"][index]
    caption = f"positive expression quantile {f.attrs['vmax_quantile']:g}" if detected else "no positive expression"
    bar.set_label(f"{unit} · {caption}", fontsize=8)
    return fig


def render(f, outdir, kinds, formats):
    """Render figures from the requested panel's in-memory summaries."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    matplotlib.rcParams.update(
        {
            "pdf.use14corefonts": True,
            "font.family": "sans-serif",
            "font.sans-serif": ["Helvetica", "Nimbus Sans", "DejaVu Sans"],
        }
    )
    from matplotlib.collections import PolyCollection

    out = Path(outdir)
    out.mkdir(parents=True, exist_ok=True)
    files = []

    def save(fig, stem):
        try:
            if Path(stem).name != stem:
                raise ValueError(f"invalid plot filename: {stem!r}")
            for fmt in formats:
                dest = out / f"{stem}.{fmt}"
                with tempfile.NamedTemporaryFile(dir=out, prefix=".plot-", delete=False) as tmp:
                    tmp_path = Path(tmp.name)
                try:
                    options = {"pil_kwargs": {"compress_level": 1}} if fmt == "png" else {}
                    fig.savefig(tmp_path, dpi=110, format=fmt, **options)
                    os.replace(tmp_path, dest)
                finally:
                    tmp_path.unlink(missing_ok=True)
                files.append(str(dest))
        finally:
            plt.close(fig)

    chosen = list(f["genes"].asstr()[:])
    ids = list(range(len(chosen)))

    def read(key):
        return f[key][:]

    unit = f"log1p(counts per {f.attrs['target_sum']:g})"

    if "dotplot" in kinds:
        for level, col in (("majorclass", f.attrs["class_col"]), ("celltype", f.attrs["type_col"])):
            if f"{level}/mean_lognorm" not in f:
                continue
            labels = f[f"{level}/labels"].asstr()[:]
            means = read(f"{level}/mean_lognorm")
            percent = read(f"{level}/pct_expressing")
            fig, ax = plt.subplots(figsize=(max(5, len(labels) * 0.23 + 2), max(3.8, len(ids) * 0.21 + 2.4)))
            fig.subplots_adjust(
                left=0.85 / fig.get_figwidth(),
                right=1 - 1.25 / fig.get_figwidth(),
                top=0.97,
                bottom=min(0.42, (0.6 + max(map(len, labels)) * 0.052) / fig.get_figheight()),
            )
            y, x = np.indices(means.shape)
            dots = ax.scatter(x, y, c=means.ravel(), s=percent * 0.85, cmap="Reds", vmin=0, linewidth=0)
            ax.set(xlim=(-0.65, len(labels) - 0.35), ylim=(len(ids) - 0.35, -0.65))
            ax.set_xticks(range(len(labels)), labels, rotation=90, fontsize=7)
            ax.set_yticks(range(len(ids)), chosen, fontsize=8)
            cax = fig.add_axes([1 - 1.05 / fig.get_figwidth(), 0.61, 0.12 / fig.get_figwidth(), 0.23])
            fig.colorbar(dots, cax=cax)
            cax.set_title(f"Mean log1p\n(counts per {f.attrs['target_sum']:g})", fontsize=7, loc="left")
            handles = [ax.scatter([], [], s=n * 0.85, color="#777777", linewidth=0) for n in (10, 50, 100)]
            ax.legend(
                handles,
                ["10%", "50%", "100%"],
                title="Expressing",
                loc="center left",
                bbox_to_anchor=(1.01, 0.35),
                frameon=False,
                fontsize=7,
                title_fontsize=7,
            )
            save(fig, f"dotplot_{col}")

    if "violin" in kinds:
        labels = f["violin/labels"].asstr()[:]
        hist = read("violin/counts")
        ceiling = f.attrs["ceiling"]
        minima, maxima = read("violin/min"), read("violin/max")
        ncol = min(4, len(ids))
        nrow = (len(ids) + ncol - 1) // ncol
        width = max(2.6, 0.24 * len(labels) + 0.6)
        fig, axes = plt.subplots(nrow, ncol, figsize=(max(4.6, width * ncol), 1.5 * nrow + 1.45), squeeze=False)
        fig.subplots_adjust(
            left=0.5 / fig.get_figwidth(),
            right=0.98,
            wspace=0.20,
            hspace=0.55,
            bottom=min(0.43, (0.35 + max(map(len, labels)) * 0.05) / fig.get_figheight()),
            top=1 - 0.55 / fig.get_figheight(),
        )
        fig.suptitle(
            "Expression distributions by " + f.attrs["groupby"] + "  ·  " + unit,
            fontsize=10,
            y=1 - 0.04 / fig.get_figheight(),
        )
        for i, ax in enumerate(axes.flat):
            if i >= len(ids):
                ax.axis("off")
                continue
            shapes = []
            for j, counts in enumerate(hist[i]):
                ys, w = violin_widths(counts, ceiling, minima[i, j], maxima[i, j])
                if len(ys):
                    w = 0.46 * w
                    shapes.append(np.column_stack((np.r_[j - w, j + w[::-1]], np.r_[ys, ys[::-1]])))
            ax.add_collection(PolyCollection(shapes, facecolors="#327b82", edgecolors="#265e63", linewidths=0.5))
            ax.set(xlim=(-0.55, len(labels) - 0.45), ylim=(-ceiling * 0.02, ceiling), title=chosen[i])
            ax.set_xticks(range(len(labels)), labels, fontsize=7, rotation=90)
            ax.tick_params(axis="x", labelbottom=i + ncol >= len(ids), length=2)
            ax.tick_params(axis="y", labelsize=7)
            ax.spines[["top", "right"]].set_visible(False)
        save(fig, f"violin_{f.attrs['groupby']}")

    if "featureplot" in kinds and "umap" in f:
        occupied = f["umap/occupied"][:]
        cmap = matplotlib.colors.LinearSegmentedColormap.from_list(
            "expression", ["#dedede", "#fcae91", "#cb181d", "#67000d"]
        )
        if len(ids) == 1 and "umap/class_mode" in f:
            fig = paired_umap(f, chosen[0], ids[0], occupied, cmap, unit)
        else:
            ncol = min(5, len(ids))
            nrow = (len(ids) + ncol - 1) // ncol
            # Use a fixed physical panel size so a tiny positive region survives PNG export.
            panel, gap_x, gap_y, top = OVERVIEW_GRID, 12, 29, 56
            width = ncol * panel + (ncol - 1) * gap_x + 20
            height = nrow * panel + (nrow - 1) * gap_y + top + 10
            fig = plt.figure(figsize=(width / 110, height / 110))
            fig.suptitle(
                "UMAP · maximum " + unit + " per pixel\nGray = zero · darkest red = upper color limit shown per gene",
                fontsize=8,
                y=1 - 3 / height,
            )
            mask = ~overview_raster(occupied)
            for i, gene_id in enumerate(ids):
                row, col = divmod(i, ncol)
                ax = fig.add_axes(
                    [
                        (10 + col * (panel + gap_x)) / width,
                        (10 + (nrow - row - 1) * (panel + gap_y)) / height,
                        panel / width,
                        panel / height,
                    ]
                )
                ax.set_axis_off()
                cap = f["umap/cap"][gene_id]
                values = np.ma.array(overview_raster(f["umap/max"][gene_id]), mask=mask)
                ax.imshow(values, origin="lower", cmap=cmap, vmin=0, vmax=cap, interpolation="nearest")
                ax.set_title(f"{chosen[i]}   (0-{cap:.2g})", fontsize=8)
        save(fig, "featureplot")
    elif "featureplot" in kinds:
        log.warning("no UMAP embedding in prepared query; featureplot skipped")
    return files


def plot_query(q, outdir, kinds, formats=("pdf", "png"), groupby=None, genes=None, vmax_quantile=0.99):
    """Accumulate requested displays from normalized sparse gene columns and full-cell labels."""
    from .settings import display_settings

    grid, bins = display_settings()
    meta = q.uns["query"]
    cls, typ = meta["class_col"], meta["type_col"]
    groupby = groupby or cls or typ
    if groupby not in q.obs or Path(groupby).name != groupby or groupby in {".", ".."}:
        raise ValueError(f"unknown or invalid grouping column: {groupby!r}")
    chosen = list(q.var_names) if genes is None else list(dict.fromkeys(genes))
    if not chosen or set(chosen) - set(q.var_names):
        raise ValueError("select at least one gene present in the query")
    matrix = (q.X if list(q.var_names) == chosen else q[:, chosen].X).tocsc()
    matrix.sum_duplicates()
    matrix.eliminate_zeros()
    ceiling = np.log1p(meta["target_sum"])
    skipped = []
    groups = {}
    pixels = None
    with h5py.File(uuid.uuid4().hex, "w", driver="core", backing_store=False) as data:
        data.attrs["vmax_quantile"] = vmax_quantile
        data.attrs.update(groupby=groupby, class_col=cls, type_col=typ, target_sum=meta["target_sum"], ceiling=ceiling)
        data["genes"] = chosen
        for role, col in (("majorclass", cls), ("celltype", typ), ("violin", groupby)):
            if role == "violin" and "violin" not in kinds:
                continue
            if role != "violin" and "dotplot" not in kinds and not (role == "majorclass" and "featureplot" in kinds):
                continue
            name = "class" if role == "majorclass" else "cell type"
            if not col:
                if "dotplot" in kinds:
                    skipped.append(f"No dot plot by {name}: the atlas has no {name} column.")
                continue
            cat = pd.Categorical(q.obs[col]).remove_unused_categories()
            if np.any(cat.codes < 0):
                if "NA" not in cat.categories:
                    cat = cat.add_categories(["NA"])
                cat = cat.fillna("NA")
            labels = list(map(str, cat.categories))
            codes = cat.codes.astype(np.intp)
            data[f"{role}/labels"] = labels
            size = np.bincount(codes, minlength=len(labels))
            groups[role] = (codes, size)
            if role == "violin":
                data.create_dataset("violin/counts", (len(chosen), len(labels), bins + 1), dtype="i8")
                for key in ("min", "max"):
                    data.create_dataset("violin/" + key, (len(chosen), len(labels)), dtype="f4")
            elif "dotplot" in kinds:
                if len(labels) < 2:
                    only = f" ({labels[0]})" if labels else ""
                    skipped.append(
                        f"No dot plot by {name}: its column {col} has one value{only} in every cell, so it groups nothing."
                    )
                else:
                    for key in ("mean_lognorm", "pct_expressing"):
                        data.create_dataset(f"{role}/{key}", (len(chosen), len(labels)), dtype="f8")
        if "featureplot" in kinds and "X_umap" in q.obsm:
            pixels, occupied = umap_pixels(q.obsm["X_umap"][:, :2], grid)
            data["umap/occupied"] = occupied
            data.create_dataset("umap/max", (len(chosen), grid, grid), dtype="f4")
            data.create_dataset("umap/cap", (len(chosen),), dtype="f8")
            data.create_dataset("umap/detected", (len(chosen),), dtype="?")
            if cls and len(chosen) == 1:
                codes, sz = groups["majorclass"]
                data["umap/class_mode"] = dominant_classes(pixels, codes, len(sz), grid)
        for j in range(len(chosen)):
            a, b = matrix.indptr[j : j + 2]
            rows, expr = matrix.indices[a:b], matrix.data[a:b]
            for role, (codes, size) in groups.items():
                labels = codes[rows]
                if role == "violin":
                    ix = np.minimum((expr * (bins / ceiling)).astype(np.intp), bins - 1) + 1
                    hist = np.bincount(labels * (bins + 1) + ix, minlength=len(size) * (bins + 1)).reshape(-1, bins + 1)
                    hist[:, 0] = size - hist.sum(axis=1)
                    lo = np.full(len(size), np.inf)
                    hi = np.zeros(len(size))
                    np.minimum.at(lo, labels, expr)
                    np.maximum.at(hi, labels, expr)
                    data["violin/counts"][j] = hist
                    data["violin/min"][j] = np.where((hist[:, 0] > 0) | ~np.isfinite(lo), 0, lo)
                    data["violin/max"][j] = hi
                elif f"{role}/mean_lognorm" in data:
                    data[f"{role}/mean_lognorm"][j] = np.bincount(labels, weights=expr, minlength=len(size)) / size
                    data[f"{role}/pct_expressing"][j] = 100.0 * np.bincount(labels, minlength=len(size)) / size
            if pixels is not None:
                image = np.zeros(grid * grid, dtype=np.float32)
                valid = pixels[rows] >= 0
                np.maximum.at(image, pixels[rows][valid], expr[valid])
                data["umap/max"][j] = image.reshape(grid, grid)
                data["umap/cap"][j] = np.quantile(expr, vmax_quantile) if len(expr) else 1.0
                data["umap/detected"][j] = bool(len(expr))
        return render(data, outdir, kinds, formats), skipped
