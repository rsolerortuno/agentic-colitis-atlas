"""B14: the v4 graph loaders write a fixed build date, so a rebuild on another day gives the same file (checked once by rebuilding and comparing the sha256: evals/block13/m70_kg_hashes_colitis.json)."""
import inspect

from ucatlas import graph, qtl_layers, surface


def test_no_loader_writes_todays_date():
    for fn in (surface.load, qtl_layers.load):
        assert "today()" not in inspect.getsource(fn), fn.__qualname__
    assert graph.V4_BUILD_DATE == "2026-12-24"
