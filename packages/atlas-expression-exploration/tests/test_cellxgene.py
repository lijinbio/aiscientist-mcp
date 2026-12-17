"""CELLxGENE mirror matrix, feature identity and annotation compatibility checks."""

import anndata as ad
import numpy as np
import pandas as pd
import pytest
from aiscientist_mcp.atlas_expression_exploration import core, server
from aiscientist_mcp.atlas_expression_exploration.settings import Settings
from scipy.sparse import csr_matrix

SCHEMA = "https://github.com/chanzuckerberg/single-cell-curation/blob/main/schema/7.1.0/schema.md"
IDS = ["ENSG00000163914", "ENSG00000280987", "ENSG00000015479", "ENSG00000140522"]
COUNTS = np.array([[5, 1, 0, 7], [0, 4, 6, 0], [3, 0, 2, 4], [0, 0, 0, 0]], dtype=np.float32)


def mirror_file(path, use_raw, detailed):
    obs = pd.DataFrame(
        {"cell_type": ["rod", "glial", "rod", "glial"], "donor_id": ["D1", "D1", "D2", "D2"], "tissue": ["retina"] * 4},
        index=["c1", "c2", "c3", "c4"],
    )
    if detailed:
        obs["majorclass"] = ["Rod", "MG", "Rod", "MG"]
        obs["author_cell_type"] = ["Rod1", "MG", "Rod2", "MG"]
        obs["Region"] = ["central", "central", "peripheral", "peripheral"]
    var = pd.DataFrame({"feature_name": ["RHO", "MATR3", "MATR3", "RLBP1"]}, index=IDS)
    atlas = ad.AnnData(csr_matrix(COUNTS), obs=obs, var=var)
    atlas.obsm["X_umap"] = np.array([[0, 0], [1, 1], [2, 1], [0, 0]], dtype=np.float32)
    atlas.uns["schema_reference"] = SCHEMA
    atlas.uns["schema_version"] = "7.1.0"
    if use_raw:
        atlas.raw = atlas.copy()
        # Keep only two features in X, and reverse their order. Looking up a feature
        # in var from the wrong matrix would either fail or pick the wrong column.
        atlas = atlas[:, [2, 1]].copy()
        atlas.X = csr_matrix(np.full(atlas.shape, 0.5, dtype=np.float32))
    atlas.write_h5ad(path)


@pytest.mark.parametrize("use_raw,detailed", [(True, True), (False, False)])
def test_mirror_names_counts_and_annotations(tmp_path, monkeypatch, atlas, use_raw, detailed):
    path = tmp_path / "mirror.h5ad"
    mirror_file(path, use_raw, detailed)
    monkeypatch.setenv("ATLAS_HGNC", str(atlas[0] / "hgnc.tsv"))
    monkeypatch.setenv("ATLAS_WORKERS", "1")
    cfg = Settings.from_env()
    requested = ["RHO", "MATR3", IDS[2]]
    resolution = server._resolve(cfg, str(path), ",".join(requested)).set_index("query")
    assert resolution.loc["MATR3", "method"] == "ambiguous"
    assert not resolution.loc["MATR3", "atlas_gene"]
    for feature_id in IDS[1:3]:
        assert feature_id in resolution.loc["MATR3", "candidates"]
    hits = resolution.loc[[requested[0], requested[2]], "atlas_gene"].tolist()
    assert all(hits) and len(set(hits)) == 2
    out = tmp_path / "out"
    core.extract(path, hits, out, "auto", "", target_sum=10000, min_cells_donor=1)
    result = ad.read_h5ad(out / "query.h5ad")
    meta = result.uns["query"]
    assert meta["counts_path"] == ("raw/X" if use_raw else "X")
    assert meta["type_col"] == ("author_cell_type" if detailed else "cell_type")
    assert meta["region_col"] == ("Region" if detailed else "tissue")
    assert meta["donor_col"] == "donor_id"
    assert bool(meta["class_col"]) == detailed
    assert (out / "summary_region_class.tsv").exists() == detailed
    assert (out / "summary_celltype.tsv").is_file()
    totals = COUNTS.sum(axis=1)
    subset = COUNTS[:, [0, 2]]
    np.testing.assert_array_equal(result.obs["total_counts"], totals)
    np.testing.assert_array_equal(result.layers["counts"].toarray(), subset)
    np.testing.assert_allclose(result.X.toarray(), np.log1p(10000 * subset / np.maximum(1, totals[:, None])), rtol=1e-6)


def test_legacy_h5ad_keeps_x_when_raw_snapshot_exists(tmp_path, atlas):
    _, legacy = atlas
    legacy = legacy.copy()
    snapshot = legacy.copy()
    snapshot.X = csr_matrix(np.full(legacy.shape, 2, dtype=np.float32))
    legacy.raw = snapshot
    path = tmp_path / "legacy.h5ad"
    legacy.write_h5ad(path)
    out = tmp_path / "out"
    core.extract(path, ["LRAT"], out, "auto", "")
    q = ad.read_h5ad(out / "query.h5ad")
    meta = q.uns["query"]
    assert meta["counts_path"] == "X"
    assert [meta[role] for role in ("class_col", "type_col", "region_col", "donor_col")] == [
        "majorclass",
        "celltype",
        "tissue",
        "donor",
    ]
    assert "sampleid" in q.obs
    np.testing.assert_array_equal(q.layers["counts"].toarray(), legacy[:, ["LRAT"]].X.toarray())
