"""Check numeric input to the renderer at the normal extraction entry point."""

import anndata as ad
import numpy as np
import pandas as pd
import pytest
import scipy.sparse as sp
from aiscientist_mcp.atlas_expression_exploration import core, plots


def test_full_cell_rasters_and_violin_from_raw_counts(tmp_path, monkeypatch):
    # Tied classes at the origin, another occupied point, one invalid coordinate,
    # an empty count row, and an unrequested gene that changes the denominators.
    raw = np.array([[0, 1], [2, 1], [3, 4], [0, 0], [8, 1]], dtype=np.float32)
    coords = np.array([[0, 0], [0, 0], [1, 1], [1, 1], [np.nan, 1]], dtype=np.float32)
    obs = pd.DataFrame(
        {"majorclass": ["B", "A", "B", "B", "A"], "celltype": ["x", "y", "x", "x", "y"]}, index=list("abcde")
    )
    q = ad.AnnData(sp.csr_matrix(raw), obs=obs, var=pd.DataFrame(index=["G", "unused"]))
    q.obsm["X_umap"] = coords
    src = tmp_path / "atlas.h5ad"
    q.write_h5ad(src)
    monkeypatch.setenv("ATLAS_GRID_SIZE", "4")
    monkeypatch.setenv("ATLAS_EXPRESSION_BINS", "10")
    monkeypatch.setenv("ATLAS_WORKERS", "1")
    called = []

    def inspect(bundle, out, kinds, formats):
        called.append(formats)
        values = np.log1p(np.divide(raw[:, 0] * 10000, raw.sum(1), out=np.zeros(5), where=raw.sum(1) > 0))
        expected = np.zeros((4, 4))
        expected[0, 0], expected[-1, -1] = values[1], values[2]
        np.testing.assert_allclose(bundle["umap/max"][0], expected, rtol=1e-6)
        np.testing.assert_array_equal(bundle["umap/occupied"][:], expected > 0)
        classes = np.full((4, 4), -1)
        classes[0, 0], classes[-1, -1] = 0, 1
        np.testing.assert_array_equal(bundle["umap/class_mode"][:], classes)
        assert bundle["umap/cap"][0] == pytest.approx(np.quantile(values[values > 0], 0.99))
        for i, group in enumerate(["A", "B"]):
            grouped = values[(obs.majorclass == group).to_numpy()]
            counts = np.histogram(grouped[grouped > 0], bins=10, range=(0, np.log1p(10000)))[0]
            np.testing.assert_array_equal(bundle["violin/counts"][0, i], np.r_[(grouped == 0).sum(), counts])
            assert bundle["majorclass/mean_lognorm"][0, i] == pytest.approx(grouped.mean())
            assert bundle["majorclass/pct_expressing"][0, i] == pytest.approx(100 * (grouped > 0).mean())
        return []

    monkeypatch.setattr(plots, "render", inspect)
    out = tmp_path / "figures"
    # A figures-only request requires class/type labels and does not read unused donor/region columns.
    core.extract(src, ["G"], out, "majorclass,celltype,unused_tissue,unused_donor", "A,B", figures_only=True)
    assert called == [("png",)]
    assert {p.name for p in out.iterdir()} == {"figures.json"}


def test_donor_filter_and_quartiles_use_full_library_totals(tmp_path):
    raw = np.array([[0, 5], [2, 3], [1, 4], [3, 2], [9, 1], [0, 0]], dtype=np.float32)
    obs = pd.DataFrame(
        {"celltype": ["A"] * 5 + ["B"], "donor": ["D1", "D1", "D2", "D2", "D3", "D1"]}, index=list("abcdef")
    )
    q = ad.AnnData(sp.csr_matrix(raw), obs=obs, var=pd.DataFrame(index=["G", "unused"]))
    q.obsm["X_umap"] = np.zeros((len(obs), 2))
    src = tmp_path / "atlas.h5ad"
    q.write_h5ad(src)
    out = tmp_path / "query"
    core.extract(src, ["G"], out, ",celltype,,donor", "", min_cells_donor=2)
    tab = pd.read_csv(out / "summary_celltype.tsv", sep="\t").set_index("celltype")
    a, b = tab.loc["A"], tab.loc["B"]
    assert a.n_donors == 2 and a.frac_donors_detected == 1
    np.testing.assert_allclose(
        a[["donor_q25_cp10k", "donor_median_cp10k", "donor_q75_cp10k"]].to_numpy(float),
        np.quantile([2000, 4000], [0.25, 0.5, 0.75]),
    )
    assert a.pseudobulk_cp10k == pytest.approx(150000 / 30)
    assert b.n_donors == 0 and np.isnan(b.donor_median_cp10k) and np.isnan(b.frac_donors_detected)
    assert np.isnan(b.pseudobulk_cp10k)
