"""Run from the atlas root with the archived local inputs. Read only."""
import numpy as np
import pandas as pd
from pathlib import Path
from scipy import stats
if not __debug__:
    raise RuntimeError('Run without -O so validation checks remain active')
from ucatlas import expression as ex
x = ex.rnaseq_genes()
s = pd.read_parquet('data/processed/samples.parquet')
s = s[(s.cohort == 'GSE193677') & (s.timepoint == 'baseline')]
assert s.patient.notna().all() and s['sample'].is_unique
pm = ex.patient_means(x, s)

def ids(g):
    return {c.split('|')[0] for c in pm if c.endswith('|' + g)}
pts = sorted(ids('UC_inflamed') & ids('UC_noninflamed'))
a = [i + '|UC_inflamed' for i in pts]
b = [i + '|UC_noninflamed' for i in pts]
old = pd.read_parquet('data/processed/de_results.parquet').query("contrast=='inflamed_vs_noninflamed_paired'").set_index('gene')
y = ex.paired(pm, a, b[::-1]).loc[old.index]
print(len(pts), len(y), flush=True)
for k in ('log2fc', 'se', 'p'):
    print(k, (y[k] - old[k]).abs().max(), flush=True)
    np.testing.assert_allclose(y[k], old[k], atol=1e-10, rtol=1e-08)
d = pd.read_parquet('data/processed/proteomics.parquet')
tested = d[(d.meta_padj < 0.05) & (d.meta_log2fc.abs() >= 1) & d.padj.notna()]
concordant = np.sign(tested.meta_log2fc) == np.sign(tested.log2_ratio)
counts = (len(tested), int((concordant & (tested.padj < 0.05)).sum()), int((concordant & tested.significant_authors).sum()))
print('Eligible, atlas BH, source significance', counts)
assert counts == (381, 293, 171)
