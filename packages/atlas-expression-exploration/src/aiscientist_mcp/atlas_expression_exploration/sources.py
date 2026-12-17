"""Select matched count and feature axes for author and CELLxGENE H5ADs."""

import anndata as ad
import pandas as pd


def count_source(handle):
    reference = ad.io.read_elem(handle["uns/schema_reference"]) if "uns/schema_reference" in handle else ""
    mirror = isinstance(reference, str) and reference.startswith(
        "https://github.com/chanzuckerberg/single-cell-curation/"
    )
    if mirror and "raw/X" in handle:
        return "raw/X", "raw/var", mirror
    return "X", "var", mirror


def obs_columns(handle, configured, mirror):
    if configured != "auto":
        return configured
    if not mirror:
        return "majorclass,celltype,tissue,donor,sampleid"
    obs = handle["obs"]
    cls = "majorclass" if "majorclass" in obs else ""
    typ = "author_cell_type" if "author_cell_type" in obs else "cell_type"
    region = next((c for c in ("Region", "tissue") if c in obs), "")
    return ",".join((cls, typ, region, "donor_id"))


def feature_axis(frame, mirror):
    """Use stable IDs as keys for features with a duplicated display symbol."""
    ids = pd.Index(ad.io.read_elem(frame[frame.attrs["_index"]])).astype(str)
    names = pd.Index(ad.io.read_elem(frame["feature_name"])) if mirror and "feature_name" in frame else ids
    good = names.notna() & (names != "") & ~names.duplicated(keep=False)
    keys = pd.Index(names.where(good, ids)).astype(str)
    if not keys.is_unique:
        raise ValueError("gene identifiers are not unique on the count feature axis")
    return ids, names, keys
