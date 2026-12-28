#!/usr/bin/env python3
"""What the faults of planar3d runs did (numpy only):  python3 planar3d/summary.py RUN_DIR [RUN_DIR ...] [--from YEARS] [--min-length KM]

For each run: the sequence of large earthquakes, how often two in a row are on the same fault, the longest silence of each fault, intervals, sizes, how the slip at
10 km is shared, and how the normal and shear stress (means from 2 to 18 km) changed. Spin-up: the far-field stress needs some 1000 yr to build up; use --from."""
import argparse, csv, os
import numpy as np

p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
p.add_argument('runs', nargs='+'); p.add_argument('--from', dest='start', type=float, default=0.0); p.add_argument('--min-length', type=float, default=20.0, help='leave out shorter ruptures')
q = p.parse_args()

def series(path):   # a run may still be writing: drop a last line that is not whole
    rows = [l.rstrip('\n').split(',') for l in open(path)]; return {h: np.array(c) for h, c in zip(rows[0], zip(*[[float(x) for x in r] for r in rows[1:] if len(r) == len(rows[0]) and r[-1]]))}

for run in q.runs:
    if sum(1 for _ in zip(open(os.path.join(run, 'series.csv')), range(5))) < 5: print(run.rstrip('/') + ': nothing written yet'); continue
    s = series(os.path.join(run, 'series.csv')); t = s['time_yr']; faults = [k[:-5] for k in s if k.endswith('_maxV')]; every = list(csv.DictReader(open(os.path.join(run, 'events.csv'))))
    e = [x for x in every if float(x['onset_yr']) >= q.start and float(x['length_km']) >= q.min_length]; seq = ''.join(x['fault'] for x in e); on = np.array([float(x['onset_yr']) for x in e])
    print('%s: %.0f yr, %d large earthquakes from %.0f yr (%d smaller ones)' % (run.rstrip('/'), t[-1], len(e), q.start, sum(float(x['onset_yr']) >= q.start for x in every) - len(e)))
    if len(e) > 1:
        print('  sequence %s; same fault twice in a row %.2f; every %.0f yr (median, %.0f to %.0f)' % (seq, np.mean([a == b for a, b in zip(seq, seq[1:])]), np.median(np.diff(on)), np.diff(on).min(), np.diff(on).max()))
    k = np.searchsorted(t, q.start); k = min(k, len(t) - 2); total = sum(s[f + '_slip10_m'][-1] - s[f + '_slip10_m'][k] for f in faults)
    for f in faults:
        m = [x for x in e if x['fault'] == f]; o = [q.start] + [float(x['onset_yr']) for x in m] + [t[-1]]; g = lambda c: np.median([float(x[c]) for x in m]) if m else float('nan')
        print('  %s: %2d earthquakes, longest silence %5.0f yr, %.0f %% of the slip (%.1f mm/yr); median Mw %.2f, %.0f km, %.1f m; normal stress %.2f -> %.2f MPa, shear %.2f -> %.2f' % (
            f, len(m), max(b - a for a, b in zip(o, o[1:])), 100*(s[f + '_slip10_m'][-1] - s[f + '_slip10_m'][k])/total, 1e3*(s[f + '_slip10_m'][-1] - s[f + '_slip10_m'][k])/(t[-1] - t[k]), g('Mw'), g('length_km'), g('mean_slip_m'),
            s[f + '_sig_MPa'][k], s[f + '_sig_MPa'][-1], s[f + '_tau_MPa'][k], s[f + '_tau_MPa'][-1]))
