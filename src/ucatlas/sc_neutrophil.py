"""M11: third single-cell dataset, with neutrophils (Gubatan et al. 2026, Front Immunol; Broad SCP3755).

408,930 colon cells from 20 UC patients, inflamed and uninflamed biopsies (BD Rhapsody), 47,516 neutrophils in five
states. The portal provides a Seurat object (.RDS) and the cell metadata (.csv). No R is installed: the RDS is
parsed with the pure-Python `rdata` package, the RNA count matrix (dgCMatrix, genes x cells) is located in the
object and summed into pseudobulk per patient x inflammation x cell state, after scaling each cell to 10,000 counts.

Outputs (data/processed/): sc3_pseudobulk.parquet (same columns as sc_pseudobulk) and sc3_celltype_share.parquet.
"""
from __future__ import annotations

import sys

import numpy as np
import pandas as pd

from .paths import PROCESSED, RAW

D = RAW / "scp3755"
STEM = "UC.tissue.merged.annotated.all.objects.harmonized.finalversion.updated.metadata.09.18.2023_upload_ready"
HEALTH = {"Inflamed": "inflamed", "Uninflamed": "noninflamed"}


def _walk(obj, path="", depth=0, found=None):
    """Find every dgCMatrix in the parsed R object tree: (path, dims, nnz, the object)."""
    from rdata.parser import RObjectType
    found = [] if found is None else found
    if depth > 40 or obj is None:
        return found
    attrs = {}
    a = getattr(obj, "attributes", None)
    while a is not None and getattr(a, "info", None) is not None and a.info.type == RObjectType.LIST:
        tag = a.tag.value.value.decode() if a.tag is not None and a.tag.value is not None else None
        attrs[tag] = a.value[0]
        a = a.value[1] if len(a.value) > 1 else None
    cls = attrs.get("class")
    if cls is not None and getattr(cls, "value", None) is not None:
        try:
            names = [c.value.decode() if hasattr(c, "value") else str(c) for c in cls.value]
        except Exception:
            names = []
        if "dgCMatrix" in names:
            found.append((path, attrs))
            return found
    for k, v in attrs.items():
        if k not in ("class",):
            _walk(v, f"{path}@{k}", depth + 1, found)
    val = getattr(obj, "value", None)
    if isinstance(val, list):
        for i, v in enumerate(val):
            if hasattr(v, "info"):
                _walk(v, f"{path}[{i}]", depth + 1, found)
    return found


def _arr(robj):
    return np.asarray(robj.value)


def parse_bounded(path, scratch):
    """Stream gzip/XDR with the locked rdata decoder, spilling large vectors to disk."""
    import gzip
    from rdata.parser._xdr import ParserXDR
    from rdata.parser._parser import DEFAULT_ALTREP_MAP
    from tempfile import TemporaryFile

    class FileParser(ParserXDR):
        def _parse_array_values(self, dtype, length):
            dtype = np.dtype(dtype)
            if dtype.itemsize * length < 8 * 1024**2:
                return super()._parse_array_values(dtype, length)
            with TemporaryFile(dir=scratch) as out:
                data = np.memmap(out, dtype=dtype, mode="w+", shape=(length,))
                for pos in range(0, length, 500000):
                    size = min(500000, length - pos)
                    chunk = self.file.read(size * dtype.itemsize)
                    if len(chunk) != size * dtype.itemsize:
                        raise EOFError("Incomplete R vector")
                    data[pos:pos + size] = np.frombuffer(chunk, dtype=dtype.newbyteorder(">"))
                data.flush()
                return data

    with gzip.open(path, "rb") as stream:
        if stream.read(2) != b"X\n":
            raise ValueError("Expected gzip-compressed XDR RDS")
        reader = FileParser(memoryview(b""), expand_altrep=True, altrep_constructor_dict=DEFAULT_ALTREP_MAP)
        reader.file = stream
        result = reader.parse_all()
        reader.check_complete()
        return result


def aggregate(i, p, x, codes, genes, groups, batch=2048):
    """Aggregate complete cells in input order without expanding all sparse indices at once."""
    if len(p) != len(codes) + 1 or p[0] != 0 or p[-1] != len(i) or len(i) != len(x):
        raise ValueError("invalid sparse dimensions")
    if np.any(np.diff(p) < 0) or np.any(codes < 0) or np.any(codes >= groups):
        raise ValueError("invalid cell partition")
    sums = np.zeros(genes * groups, dtype=np.float64)
    nexp = np.zeros(genes * groups, dtype=np.int64)
    for start in range(0, len(codes), batch):
        stop = min(start + batch, len(codes))
        sl = slice(p[start], p[stop])
        col = np.repeat(np.arange(stop-start), np.diff(p[start:stop+1]))
        totals = np.bincount(col, weights=x[sl], minlength=stop-start)
        if np.any(totals[col] <= 0):
            raise ValueError("nonpositive cell total")
        scaled = x[sl] * (1e4 / totals[col])
        idx = i[sl].astype(np.int64) * groups + codes[start:stop][col]
        np.add.at(sums, idx, scaled)
        np.add.at(nexp, idx, 1)
    return sums, nexp


def load_counts(scratch=None):
    import rdata
    print("parsing RDS (this takes a while)...", flush=True)
    path = D / f"{STEM}.RDS"
    parsed = (rdata.parser.parse_file(path, extension="rds") if scratch is None
              else parse_bounded(path, scratch))
    mats = _walk(parsed.object)
    print("dgCMatrix objects:", [(p, _arr(a["Dim"]).tolist(), len(_arr(a["x"]))) for p, a in mats], flush=True)
    meta = pd.read_csv(D / f"{STEM}.csv", index_col=0)
    cand = [(p, a) for p, a in mats if _arr(a["Dim"])[1] == len(meta)]
    # raw counts: integer-valued x; prefer the path that names counts
    def is_int(a):
        x = _arr(a["x"])[:100000]
        return np.allclose(x, np.round(x))
    cand.sort(key=lambda pa: (not is_int(pa[1]), "counts" not in pa[0]))
    path, a = cand[0]
    dimnames = a["Dimnames"].value
    genes = np.array([s.value.decode() for s in dimnames[0].value])
    cells = np.array([s.value.decode() for s in dimnames[1].value])
    print("using", path, "integer:", is_int(a), flush=True)
    return genes, cells, _arr(a["i"]), _arr(a["p"]), _arr(a["x"]), meta


def build(scratch=None) -> dict:
    from .expression import resolve_symbol
    genes, cells, i, p, x, meta = load_counts(scratch)
    meta = meta.reindex(cells)
    key = (meta["PatientID"].astype(str) + "|" + meta["Biopsy_INFLAMMATION"].map(HEALTH).astype(str) + "|"
           + meta["Annotations_Level_3"].astype(str))
    codes, groups = pd.factorize(key)
    G = len(groups)
    sums, nexp = aggregate(i, p, x, codes, len(genes), G)
    ncell = np.bincount(codes, minlength=G)
    gi, gr = np.nonzero(sums.reshape(len(genes), G))
    flat = gi * G + gr
    parts = pd.Series(groups).str.split("|", expand=True)
    sym = pd.Series(genes).map(lambda g: resolve_symbol(g) or g).to_numpy()
    lvl1 = meta.groupby("Annotations_Level_3")["Annotations_Level_1"].first()
    pb = pd.DataFrame({"gene": sym[gi], "subject": parts[0].to_numpy()[gr], "health": parts[1].to_numpy()[gr],
                       "cluster": parts[2].to_numpy()[gr], "compartment": parts[2].map(lvl1).to_numpy()[gr],
                       "cp10k_sum": sums[flat].astype(np.float32), "n_expressing": nexp[flat].astype(np.int32),
                       "n_cells": ncell[gr].astype(np.int32)})
    pb.to_parquet(PROCESSED / "sc3_pseudobulk.parquet", index=False)
    g = pb.groupby(["gene", "health", "cluster", "compartment"], as_index=False)[["cp10k_sum", "n_expressing"]].sum()
    cells_n = pb.drop_duplicates(["subject", "health", "cluster"]).groupby(["health", "cluster"])["n_cells"].sum()
    g["n_cells"] = [cells_n.get((h, c), np.nan) for h, c in zip(g["health"], g["cluster"])]
    g["mean_cp10k"] = g["cp10k_sum"] / g["n_cells"]
    g["pct_expressing"] = 100 * g["n_expressing"] / g["n_cells"]
    g["share"] = g["cp10k_sum"] / g.groupby(["gene", "health"])["cp10k_sum"].transform("sum")
    g.to_parquet(PROCESSED / "sc3_celltype_share.parquet", index=False)
    return {"cells": len(cells), "genes": len(genes), "groups": G, "pseudobulk_rows": len(pb)}


if __name__ == "__main__":
    print(build())
    sys.exit(0)
