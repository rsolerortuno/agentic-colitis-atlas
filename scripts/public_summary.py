"""Build a standalone, text-only public preview. Does not deploy or copy report assets."""
from pathlib import Path
import json
import sys
from ucatlas.publication import ROOT, html_table, NOTE


def summary():
    table = html_table(json.loads((ROOT / "evals/results.json").read_text(encoding="utf8")))
    return f"""<!doctype html><html lang="en"><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>UC Atlas | Benchmark summary</title>
<style>body{{font:16px/1.5 system-ui;max-width:72rem;margin:auto;padding:2rem;color:#15304a}}
.tw{{overflow:auto}}table{{border-collapse:collapse}}td,th{{padding:.5rem;text-align:left;border-bottom:1px solid #ccc}}
th{{background:#e8f4fa}}a{{color:#075786}}</style>
<h1>Ulcerative Colitis Atlas</h1><h2>Retrospective benchmark summary</h2>
<p>This limited preview includes aggregate evaluation statistics only. It excludes tissue images,
article quotations, variant predictions, case narratives and downloadable run files.</p>
<p>{NOTE}</p><p>Recall counts the labelled references recovered in the first 100 positions.
Intervals describe resampling of labelled references. Historical scores are reported as stored.</p>
{table}
<p>Source records: <a href="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE189184">GEO</a> ·
<a href="https://pubmed.ncbi.nlm.nih.gov/38744246/">Study</a> ·
<a href="https://platform.opentargets.org/">Open Targets</a>.</p></html>"""


if __name__ == "__main__":
    Path(sys.argv[1]).write_text(summary(), encoding="utf-8")
