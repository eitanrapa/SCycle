#!/usr/bin/env python3
"""surface_motion.py against planar3d's own dislocation formula:   PYTHONPATH=SLIPSOLVE python3 planar3d/test_surface_motion.py [TABLES.npz]     (after make -C planar3d tests)
  1 slip on a fault through slipsolve, 2 a sheared block of rock against sixty planes of slip that make the same strain, along and across, 3 with TABLES: blocks through slipsolve's voxels in that crust, close to the half-space."""
import os, subprocess, sys, numpy as np
here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, here); import surface_motion as sm
def okada(rect, xy): r = subprocess.run([here + '/bin/displacement'], input=''.join('R ' + ' '.join('%.12g' % v for v in q) + '\n' for q in rect) + ''.join('P %.12g %.12g\n' % tuple(p) for p in xy), capture_output=True, text=True, check=True).stdout; return np.array([[float(v) for v in l.split()] for l in r.split('\n') if l])
def main():
    bad = 0; xy = np.random.default_rng(1).uniform(-60, 60, (40, 2)); xy = xy[np.abs(xy[:, 1]) > 1.5]; a = np.radians(20.); c, s = 15e3*np.cos(a), 15e3*np.sin(a)
    def say(ok, text): nonlocal bad; bad |= not ok; print(('ok      ' if ok else 'FAILED  ') + text)
    u = sm.slip_task(([((-c, -s), (c, s), 2e3, 14e3)], np.array([[1.]]), xy*1e3, None))[0]; o = okada([(0, 0, 20, 30, 2, 14, -1)], xy); say(np.abs(u - o).max() < 1e-8, 'a metre of left-lateral slip: within %.0e m of %.2f' % (np.abs(u - o).max(), np.abs(o).max()))
    g, n = 1e-4, 60; e = np.zeros((1, 6)); e[0, 3] = g/2; box = ((-7e3, 7e3), (-4e3, 4e3), (25e3, 30.5e3)); v = sm.rock_task(([(*box, e)], xy*1e3, None))[0]; p = okada([(0, -4 + (i + .5)*8/n, 0, 14, 25, 30.5, g*8e3/n) for i in range(n)], xy); q = okada([(-7 + (i + .5)*14/n, 0, 90, 8, 25, 30.5, -g*14e3/n) for i in range(n)], xy); say(max(np.abs(v - p).max(), np.abs(v - q).max()) < 1e-4*np.abs(p).max(), 'a sheared block of rock against planes of slip along and across it: within %.0e of %.1e m' % (max(np.abs(v - p).max(), np.abs(v - q).max()), np.abs(p).max()))
    if len(sys.argv) > 1:
        for k in (0, 3, 4, 5):
            e = np.zeros((1, 6)); e[0, k] = g/2; e[0, 1] = -g/2 if k == 0 else 0; h, l = (sm.rock_task(([(*box, e)], xy*1e3, t))[0] for t in (None, sys.argv[1])); r = np.corrcoef(h.ravel(), l.ravel())[0, 1]; say(r > .98 and .8 < np.abs(l).max()/np.abs(h).max() < 1.25, 'strain %s of a block in the layered crust and in the half-space: correlation %.3f, size %.2f times' % (('xx - yy', '', '', 'xy', 'xz', 'yz')[k], r, np.abs(l).max()/np.abs(h).max()))
    return bad
if __name__ == '__main__': sys.exit(main())
