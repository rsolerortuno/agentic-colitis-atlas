"""January 2027 reference snapshot. Never silently mix local and live networks."""
import hashlib
from io import BytesIO

import pandas as pd

from .paths import RAW

PINS = {
    "cellphonedb": "72f1e45b4a2acff1556fb4466115884be65a05091834ad9e4f3626b98ac0fdb0",
    "collectri": "c9241e94d6153e98cb1f3f78d9103a8f368b63400ef26ea421a82cf941b97d12",
    "progeny": "283d9acf08b99a8f550383b2ba7c2c12bcad282137e46c768296befd4c64b7d7"
}


def network(name, *, live=False):
    if name not in PINS:
        raise ValueError(name)
    folder = RAW / "extra" / "replay"
    if not live and folder.exists():
        data = (folder / (name + ".parquet")).read_bytes()
        if hashlib.sha256(data).hexdigest() != PINS[name]:
            raise ValueError(f"Unverified network {name}")
        return pd.read_parquet(BytesIO(data))
    import decoupler as dc
    if name == "progeny":
        return dc.op.progeny(organism="human", top=500)
    if name == "collectri":
        return dc.op.collectri(organism="human")
    return dc.op.resource("CellPhoneDB")


def verify_networks():
    folder = RAW / "extra" / "replay"
    if not folder.is_dir():
        raise FileNotFoundError("Missing pinned references. Run python -m ucatlas.network_refs before offline replay.")
    for name in PINS:
        network(name)


def fetch():
    """Only publish a complete matching snapshot in a previously absent directory."""
    from tempfile import TemporaryDirectory
    folder = RAW / "extra" / "replay"
    if folder.exists():
        verify_networks()
        return
    folder.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=folder.parent) as tmp:
        stage = folder.parent / tmp / "snapshot"
        stage.mkdir()
        for name, digest in PINS.items():
            dest = stage / (name + ".parquet")
            network(name, live=True).to_parquet(dest)
            if hashlib.sha256(dest.read_bytes()).hexdigest() != digest:
                raise ValueError(f"{name} changed. Restore the original snapshot.")
        stage.rename(folder)


if __name__ == "__main__":
    fetch()
