"""Bounded parallel reads for a row-oriented count matrix."""

import logging
import os
import sys
from concurrent.futures import ProcessPoolExecutor
from itertools import pairwise
from multiprocessing import get_context

import h5py
import numpy as np
import scipy.sparse as sp

from . import atlas_csr

log = logging.getLogger(__name__)
_worker_counts = None
_worker_reader = None


def _init_reader(h5ad, path, library, cols, ncol, layout, ptr):
    global _worker_counts, _worker_reader
    _worker_counts = h5py.File(h5ad, "r")[path]
    if library is not None:
        from .atlas_csr import Reader

        _worker_reader = Reader(_worker_counts, cols, ncol, library, layout, ptr)
    else:
        _worker_reader = None


def _row_block(args):
    r0, r1, cols, ncol = args
    if _worker_reader is not None:
        return _worker_reader.read(r0, r1)
    return _read_block(_worker_counts, r0, r1, cols, ncol)


def _read_block(g, r0, r1, cols, ncol):
    ptr = g["indptr"][r0 : r1 + 1].astype(np.int64)
    lo, hi = int(ptr[0]), int(ptr[-1])
    ptr -= lo
    values = g["data"][lo:hi]
    matrix = sp.csr_matrix((values, g["indices"][lo:hi], ptr), shape=(r1 - r0, ncol))
    totals = np.zeros(r1 - r0, dtype=np.float64)
    nonempty = ptr[1:] != ptr[:-1]
    if nonempty.any():
        totals[nonempty] = np.add.reduceat(values, ptr[:-1][nonempty], dtype=np.float64)
    sub = matrix[:, cols]
    sub.eliminate_zeros()
    return totals, sub


def read_csr(h5ad, cols, workers, block_nnz):
    library = layout = row_ptr = None
    path = "X"
    with h5py.File(h5ad, "r") as f:
        g = f[path]
        n, ncol = map(int, g.attrs["shape"])
        ip = g["indptr"][:]
        nnz = len(g["data"])
        if len(ip) != n + 1 or ip[0] != 0 or ip[-1] != nnz or np.any(ip[1:] < ip[:-1]):
            raise ValueError("invalid CSR row pointer")
        if (
            nnz >= 1_000_000
            and atlas_csr.eligible(g, cols)
            and int(np.diff(ip).max(initial=0)) + block_nnz < np.iinfo(np.int32).max
        ):
            library = atlas_csr.load_library()
            if library is not None:
                layout = atlas_csr.chunk_layout(g)
                row_ptr = ip
        starts = np.searchsorted(ip, np.arange(0, nnz, block_nnz), side="right") - 1
        bounds = sorted({0, n, *starts.clip(0, n).tolist()})
    if not n:
        return sp.csr_matrix((0, len(cols)), dtype=np.float32), np.zeros(0)
    tasks = [(a, b, list(cols), ncol) for a, b in pairwise(bounds) if b > a]
    log.info("streaming %s: %d rows x %d cols, %d blocks, %d workers", path, n, ncol, len(tasks), workers)
    if library is not None:
        log.info("using native deflate CSR reader")
    if workers > 1 and len(tasks) > 1:
        # fork (Linux) lets workers inherit the imported modules; the parent holds no open HDF5 handle here
        ctx = get_context("fork" if sys.platform.startswith("linux") else "spawn")
        with ProcessPoolExecutor(
            max_workers=workers,
            mp_context=ctx,
            initializer=_init_reader,
            initargs=(str(h5ad), path, library, list(cols), ncol, layout, row_ptr),
        ) as ex:
            res = list(ex.map(_row_block, tasks))
    else:
        with h5py.File(h5ad, "r") as f:
            g = f[path]
            if library is None:
                res = [_read_block(g, *t) for t in tasks]
            else:
                reader = atlas_csr.Reader(g, list(cols), ncol, library, layout, row_ptr)
                res = [reader.read(a, b) for a, b, *_ in tasks]
    totals = np.concatenate([r[0] for r in res])
    return sp.vstack([r[1] for r in res], format="csr"), totals


def cli_workers():
    available = len(os.sched_getaffinity(0)) if hasattr(os, "sched_getaffinity") else (os.cpu_count() or 1)
    allocation = os.environ.get("SLURM_CPUS_PER_TASK", "")
    if allocation.isdigit() and int(allocation) > 0:
        available = min(available, int(allocation))
    return min(8, available)
