#!/usr/bin/env python3
"""Stage 5, four runs again with the numerics of December 2026: null (batch 1), fab10 (batch 2), k5 (lock-in search), y1 (maturity).

The first versions had three numerical faults, all at the faults' base or in their roots:
- above the lock at 20 km the friction law got far too little stress (InteriorFaultLift's elastic formula in creeping rock), the
  faults slipped too little there, and the whole crust kept gaining stress, most of what loaded a quiet fault. Fixed in the code;
- creep never relaxed the remainder of the operators' narrow stencils, a false back-stress where the strain varies over a few cells.
  Fixed in the code (relaxRemainder = 1, the default);
- the fabric law has no width of its own: its weak strands collapsed to a few cells and wandered across the bands with the numerical
  noise. The law now sees the strain rate averaged across y (fabric_averageWidth = 0.1 km): in one dimension the strand then stays in
  the middle of the band, about 0.5 km wide with fab10's fabric and 1.7 km with k5's and y1's, the same with 50 and 25 m cells.
The faults fade out where creep takes over instead of being cut off at 20 km (make_inputs.py --fading-base), which the operators need.
Everything else is as in the first runs.

  null    no evolving strength
  fab10   fabric (beta 10, tau_c 30 yr, gamma_f 9.45e-4): the strongest clustering of batch 2
  k5      fabric with a 300-yr memory (gamma_f 2.36e-3) and cohesion that heals (5 MPa over 1000 yr): the longest silence
  y1      the same fabric, no weak band under the second fault, which breaks first: a mature fault beside a young one
  k2      k5 without the cohesion (added 2026-12-27, after k5 had locked in): does the fabric alone lock two equal faults?

Usage:
  python3 examples/two_faults/stage5_rerun.py OUTDIR [NAME ...]
  SCYCLE_BIN=<optimized build> tools/batch.sh start OUTDIR -j 4
  python3 tools/two_fault.py OUTDIR/null/ --zref 10 --window 1000; python3 tools/trading_stats.py OUTDIR/*/
"""
import os, subprocess, sys

out = sys.argv[1] if len(sys.argv) > 1 else 'data/stage5_rerun'
only = sys.argv[2:]
here = os.path.dirname(os.path.abspath(__file__))
common = ['--rheology', 'powerlaw', '--fading-base', '--weak-band', '2', '--weak-factor', '1000', '--weak-bottom', '30', '--series-depth', '25',
          '--series-width', '1', '--maxTime', '3.8e11', '--out', out]


def FAB(gamma, tau):
    return ['fabric_type=transient', 'fabric_gammaFVals=[%s %s]' % (gamma, gamma), 'fabric_gammaFDepths=[0 500]', 'fabric_betaF=10',
            'fabric_tauC0=%s' % tau, 'fabric_averageWidth=0.1']


COH = ['cohesionEvolution=explicit', 'cohesionMaxVals=[5 5 0 0]', 'cohesionMaxDepths=[0 11 12 500]', 'cohesionTauHeal=3.15e10', 'cohesionDheal=1']
cases = [('null', [], []), ('fab10', [], FAB('9.45e-4', '9.45e8')), ('k5', [], FAB('0.0023625', '9.45e+09') + COH),
         ('y1', ['--weak-factor-f2', '1', '--trigger', 'f2'], FAB('0.0023625', '9.45e+09')), ('k2', [], FAB('0.0023625', '9.45e+09'))]
unknown = set(only) - {c[0] for c in cases}
if unknown:
    sys.exit('no such case: ' + ' '.join(sorted(unknown)))
for name, opts, keys in cases:
    if only and name not in only:
        continue
    args = [sys.executable, os.path.join(here, 'make_inputs.py')] + common + opts + ['--name', name]
    for k in keys:
        args += ['--set', k]
    subprocess.run(args, check=True)
    p = os.path.join(out, name + '.in')
    s = open(p).read().replace('strideChkpt = 500', 'strideChkpt = 2000').replace('stride2D = 0', 'stride2D = 20000')
    open(p, 'w').write(s)
