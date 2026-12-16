"""Optional Linux reader for float32 CSR H5ADs compressed with HDF5 deflate."""

import ctypes
import logging
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np

log = logging.getLogger("atlas_expression")


def eligible(group, columns):
    if sys.platform != "linux" or group.file.driver != "sec2" or len(set(columns)) != len(columns):
        return False
    if group["data"].shape != group["indices"].shape:
        raise ValueError("CSR count and column arrays have different lengths")
    for key, types in (("data", ("float32",)), ("indices", ("int32", "int64"))):
        ds = group[key]
        plist = ds.id.get_create_plist()
        if (
            ds.dtype.name not in types
            or not ds.dtype.isnative
            or ds.chunks is None
            or ds.ndim != 1
            or ds.file.id != group.file.id
            or not hasattr(ds.id, "chunk_iter")
            or (len(ds) + ds.chunks[0] - 1) // ds.chunks[0] > 2_000_000
            or ds.chunks[0] * ds.dtype.itemsize > 32 * 1024**2
            or plist.get_nfilters() != 1
            or plist.get_filter(0)[0] != 1
        ):
            return False
    return True


def load_library():
    """Build into a private temporary directory, then inherit the loaded library across fork."""
    cc = shutil.which("cc")
    prefix = Path(sys.prefix)
    header = prefix / "include" / "libdeflate.h"
    source = Path(__file__).with_suffix(".c")
    if not cc or not header.exists() or not source.exists():
        return None
    with tempfile.TemporaryDirectory(prefix="atlas-csr-") as tmp:
        target = Path(tmp) / "reader.so"
        cmd = [
            cc,
            "-std=c99",
            "-O3",
            "-fPIC",
            "-shared",
            str(source),
            "-o",
            str(target),
            "-I" + str(header.parent),
            "-L" + str(prefix / "lib"),
            "-Wl,-rpath," + str(prefix / "lib"),
            "-ldeflate",
        ]
        try:
            subprocess.run(cmd, check=True, capture_output=True)
            lib = ctypes.CDLL(str(target))
        except (OSError, subprocess.CalledProcessError) as exc:
            log.info("using standard HDF5 reader: %s", exc)
            return None
    ptr = ctypes.c_void_p
    lib.inflate_chunks.argtypes = [ctypes.c_int, ptr, ctypes.c_size_t, ctypes.c_size_t, ctypes.c_size_t, ptr]
    for function in (lib.select_i32, lib.select_i64):
        function.argtypes = [ptr, ctypes.c_size_t, ptr, ptr, ptr, ctypes.c_int64, ptr, ptr, ptr, ptr]
        function.restype = ctypes.c_int64
    return lib


def chunk_layout(group):
    """Visit the HDF5 chunk tree once. Tables are shared read-only by forked readers."""
    layout = {}
    file_bytes = os.fstat(group.file.id.get_vfd_handle()).st_size
    for key in ("data", "indices"):
        ds = group[key]
        width = ds.chunks[0]
        locations = np.zeros(((len(ds) + width - 1) // width, 2), dtype=np.int64)

        def record(info, locations=locations, width=width):
            if not info.filter_mask and info.byte_offset is not None:
                locations[info.chunk_offset[0] // width] = info.byte_offset, info.size

        ds.id.chunk_iter(record)
        offsets, lengths = locations.T
        if np.any(offsets < 0) or np.any(lengths < 0) or np.any(offsets > file_bytes - lengths):
            raise ValueError(f"invalid HDF5 chunk location in {ds.name}")
        layout[key] = locations
    return layout


class Reader:
    def __init__(self, group, columns, ncol, library, layout=None, ptr=None):
        self.lib = library
        self.ptr = group["indptr"][:] if ptr is None else ptr
        self.layout = chunk_layout(group) if layout is None else layout
        self.data = group["data"]
        self.indices = group["indices"]
        self.fd = group.file.id.get_vfd_handle()
        self.lookup = np.full(ncol, -1, dtype=np.int32)
        self.lookup[columns] = np.arange(len(columns), dtype=np.int32)
        self.selected = len(columns)

    def _read(self, ds, start, end):
        width = ds.chunks[0]
        first = start // width
        stop = (end + width - 1) // width
        locations = self.layout["data" if ds is self.data else "indices"][first:stop]
        if not locations[:, 1].all():
            # HDF5 may omit fill chunks or skip its compression filter.
            return ds[start:end]
        block = np.empty((stop - first) * width, dtype=ds.dtype)
        size = ds.dtype.itemsize
        result = self.lib.inflate_chunks(
            self.fd,
            locations.ctypes.data,
            len(locations),
            width * size,
            (end - first * width) * size,
            block.ctypes.data,
        )
        if result:
            raise OSError(f"failed to read or decompress {ds.name} at element {start}")
        return block[start - first * width : end - first * width]

    def read(self, r0, r1):
        import scipy.sparse as sp

        ptr = self.ptr[r0 : r1 + 1].astype(np.int64, copy=True)
        start, end = int(ptr[0]), int(ptr[-1])
        if start < 0 or end > len(self.data) or np.any(ptr[1:] < ptr[:-1]):
            raise ValueError("invalid CSR row pointer")
        nnz = end - start
        if nnz > np.iinfo(np.int32).max:
            raise OverflowError("CSR block exceeds int32 output capacity")
        rows = r1 - r0
        totals = np.zeros(rows, dtype=np.float64)
        if not nnz:
            return totals, sp.csr_matrix((rows, self.selected), dtype=np.float32)
        indices = self._read(self.indices, start, end)
        values = self._read(self.data, start, end)
        out_ptr = np.empty(rows + 1, dtype=np.int32)
        out_cols = np.empty(nnz, dtype=np.int32)
        out_vals = np.empty(nnz, dtype=np.float32)
        ptr -= start
        select = self.lib.select_i32 if indices.itemsize == 4 else self.lib.select_i64
        n = select(
            ptr.ctypes.data,
            rows,
            indices.ctypes.data,
            values.ctypes.data,
            self.lookup.ctypes.data,
            len(self.lookup),
            totals.ctypes.data,
            out_ptr.ctypes.data,
            out_cols.ctypes.data,
            out_vals.ctypes.data,
        )
        if n < 0:
            raise ValueError("CSR column outside atlas gene dimension")
        return totals, sp.csr_matrix((out_vals[:n].copy(), out_cols[:n].copy(), out_ptr), shape=(rows, self.selected))
