#!/usr/bin/env python3
"""Put the results of several readers side by side and say whether they agree.

    compare_results.py result.rdf.json result.uproot.json result.podio.json result.podio_rdf.json

The readers are fed the same selection and do the same per-event work, so the
counts and histograms are expected to be equal. A one-bin migration can occur
where a value lands within float rounding of a bin edge, and the mean decay
distance can differ in its last digits. Two times are shown: the whole run
from process start, and the part after imports and start-up.
"""
import json
import sys

import numpy as np

COUNTS = ('events', 'true_pairs', 'reco_pairs', 'within_10pc', 'decays', 'true_electrons',
          'found_electrons', 'true_photons', 'found_photons', 'found_both')

rs = [json.load(open(p)) for p in sys.argv[1:]]
if len(rs) < 2:
    sys.exit(__doc__)
if len({(r['sample'], tuple(r['files'])) for r in rs}) != 1:
    sys.exit('the results were not made from the same files')

pct = lambda r, k: f'{100 * r["mass"][k]:+.2f}' if r['mass'] else '-'
rows = [('seconds, whole run', lambda r: r.get('seconds_total', '-')),
        ('seconds, after start-up', lambda r: r['seconds'])]
rows += [(k.replace('_', ' '), lambda r, k=k: r[k]) for k in COUNTS]
rows += [('mean c*tau [mm]', lambda r: f'{r["ctau_mean_mm"]:.4g}' if r['ctau_mean_mm'] else '-'),
         ('mass median [%]', lambda r: pct(r, 'median')), ('mass res68 [%]', lambda r: pct(r, 'res68'))]
print(f'{rs[0]["sample"]}, {rs[0]["files_read"]} files')
print(f'{"":24}' + ''.join(f'{r["reader"]:>13}' for r in rs))
for name, get in rows:
    print(f'{name:24}' + ''.join(f'{get(r):>13}' for r in rs))

ref = rs[0]
same = True
for r in rs[1:]:
    for k in COUNTS:
        if r[k] != ref[k]:
            same = False
            print(f'DIFF {k}: {ref["reader"]} {ref[k]}, {r["reader"]} {r[k]}')
    a, b = ref['ctau_mean_mm'], r['ctau_mean_mm']
    if (a is None) != (b is None) or (a is not None and abs(a - b) > 1e-6 * abs(a)):
        same = False
        print(f'DIFF mean c*tau: {ref["reader"]} {a}, {r["reader"]} {b}')
    for h in ref['hist']:
        d = np.abs(np.array(r['hist'][h]['counts']) - np.array(ref['hist'][h]['counts'])).sum()
        if d:
            same = False
            print(f'DIFF histogram {h}: {r["reader"]} differs from {ref["reader"]} by {int(d)} entries')
print('all readers agree' if same else 'the readers differ: see DIFF lines')
sys.exit(0 if same else 1)
