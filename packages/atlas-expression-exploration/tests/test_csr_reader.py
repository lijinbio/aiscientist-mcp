"""Compare both CSR scan paths against SciPy across read and compression boundaries."""

import h5py
import numpy as np
import pytest
import scipy.sparse as sp
from aiscientist_mcp.atlas_expression_exploration import atlas_csr, reader


@pytest.mark.parametrize(("index_dtype", "shuffle", "workers"), [("i4", False, 1), ("i8", False, 2), ("i4", True, 2)])
def test_gzip_csr_blocks(tmp_path, index_dtype, shuffle, workers):
    cells, genes = 3200, 1031
    rows = np.arange(cells)
    lengths = 333 + rows % 31
    lengths[::29] = lengths[-1] = 0
    ptr = np.r_[0, lengths.cumsum()]
    offset = np.arange(ptr[-1]) - np.repeat(ptr[:-1], lengths)
    indices = (73 * offset + np.repeat(rows, lengths)) % genes
    values = (np.arange(ptr[-1]) % 19).astype("f4")
    reference = sp.csr_matrix((values, indices, ptr), shape=(cells, genes))
    assert reference.nnz >= 1_000_000  # eligible for the native path
    path = tmp_path / "atlas.h5ad"
    columns = [1019, 10, 3, 800, 0]
    with h5py.File(path, "w") as handle:
        group = handle.create_group("X")
        group.attrs.update({"shape": reference.shape, "encoding-type": "csr_matrix"})
        group.create_dataset("indptr", data=ptr)
        group.create_dataset("data", data=values, chunks=(8191,), compression="gzip", shuffle=shuffle)
        group.create_dataset(
            "indices", data=indices.astype(index_dtype), chunks=(10231,), compression="gzip", shuffle=shuffle
        )
        if shuffle:
            assert not atlas_csr.eligible(group, columns)
    actual, totals = reader.read_csr(path, columns, workers, 150007)
    np.testing.assert_array_equal(actual.toarray(), reference[:, columns].toarray())
    np.testing.assert_array_equal(totals, reference.sum(axis=1, dtype=np.float64).A1)
    assert not np.any(actual.data == 0)
