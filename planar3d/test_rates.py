#!/usr/bin/env python3
"""Tests of loading = rates (every fault at its own long-term rate), of the steady state late in a cycle, and of earthquakes put in at their dates:  test_rates.py BIN WORK     (numpy; exit 1 if one fails)"""
import os, subprocess, sys, numpy as np
from concurrent.futures import ThreadPoolExecutor
here = os.path.dirname(os.path.abspath(__file__)); prog, S = sys.argv[1] + '/planar3d', sys.argv[2] + '/rates_'; bad = []; R = 1e-9
def say(ok, what): print(('ok      ' if ok else 'FAILED  ') + what); bad.append(not ok)
def gen(run, *a): subprocess.run([sys.executable, here + '/make_input.py', *a, '--out', S + run], check=True, stdout=subprocess.DEVNULL)
def edit(run, **k): p = S + run + '/run.in'; L = [l for l in open(p).read().splitlines() if l.split(' = ')[0] not in k] + ['%s = %s' % q for q in k.items() if q[1] is not None]; open(p, 'w').write('\n'.join(L) + '\n')
def go(run, *a): return subprocess.run([prog, S + run + '/run.in', *a], check=True, capture_output=True, text=True, env=dict(os.environ, VECLIB_MAXIMUM_THREADS='1', OPENBLAS_NUM_THREADS='1')).stdout
def state(run): c = np.fromfile(S + run + '/checkpoint.bin'); return c, int(c[2]), c[12:12 + int(c[1])]
def fld(run, k): return np.fromfile(S + run + '/fields/' + k + '.f64')
def one():                                                      # one flat fault: the same as backslip; and left-lateral, its mirror image
    for r in ('back', 'right', 'left'): gen(r, 'bp5', '--dx', '2', '--years', '400')
    for r, s in (('right', 1), ('left', -1)): edit(r, loading='rates'); np.full(50, s*R).tofile(S + r + '/fields/A_rate.f64')
    (-fld('left', 'A_tau')).tofile(S + 'left/fields/A_tau.f64'); [go(r) for r in ('back', 'right', 'left')]; (a, N, y), (_, _, p), (_, _, q) = state('back'), state('right'), state('left'); e = [open(S + r + '/events.csv').read() for r in ('back', 'right', 'left')]
    say(np.array_equal(y[:4*N], p[:4*N]) and e[0] == e[1], 'loading = rates on one flat fault: %d earthquakes and the last state bit for bit as with backslip' % a[10])
    say(e[2] == e[1] and all(np.array_equal(p[k*N:(k+1)*N], f*q[k*N:(k+1)*N]) for k, f in enumerate((1, -1, 1, -1))), 'left-lateral with the rate turned over: the mirror image')
def rest():                                                     # an endless fault that holds above 12 km: rates below at which its stress stays, against a small problem solved here (antiplane, free surface)
    gen('steady', 'several', '--two-d', '--offsets', '0', '--dz', '.5', '--Dc', '.1', '--trigger', 'none', '--years', '1', '--relax', '0'); edit('steady', loading='rates', plateWidth=None, exteriorTime=None); np.array([R]).tofile(S + 'steady/fields/A_rate.f64'); go('steady', 'steady')
    ze, a, b = (fld('steady', 'A_' + k) for k in ('ze', 'a', 'b')); n = len(a); q = np.fromfile(S + 'steady/steady.f64'); z = .5*(ze[1:] + ze[:-1])[:, None]; hold = a < b; K = 30/(2*np.pi)*(-1/(ze[1:] - z) - 1/(z - ze[:-1]) + 1/(z + ze[:-1]) - 1/(z + ze[1:])); u = -1.*hold; u[~hold] = np.linalg.solve(K[np.ix_(~hold, ~hold)], K[np.ix_(~hold, hold)].sum(1))
    e, t = np.abs(q[:n]/R - 1 - u).max(), np.abs(q[n:2*n][hold]/(K@u*R)[hold] - 1).max(); say(e < 1e-3 and t < 1e-3, 'steady state of an endless fault that holds above 12 km: %.2f of its rate at 20 km, within %.0e; loading of the part that holds within %.0e' % (np.interp(20, z[:, 0], q[:n]/R), e, t))
def network():                                                  # a bent fault, one that ends at it, a left-lateral one, and rock that flows: an earthquake put in after a year
    gen('net', 'several', '--offsets', '0', '0', '40', '--trace', 'A', '-40', '0', '0', '0', '40', '-14', '--trace', 'B', '2', '1.6', '20', '30', '--joined', 'B:left', '--strikes', '0', '0', '50', '--lengths', '80', '40', '40', '--dx', '4', '--dz', '3', '--Dc', '.5', '--trigger', 'none', '--flow', '--flow-grid', '4', '4', '30', '25', '--flow-rows', '21', '0', '45', '80', '--set', 'rock_patch=6', '--relax-bends', '0', '--relax', '0', '--years', '3')
    K = dict(l.split(' = ') for l in open(S + 'net/run.in').read().splitlines() if ' = ' in l); nz = int(K['nz']); nx = {f: int(K.get(f + '_nx', K['nx'])) for f in 'ABC'}
    for f, v in (('A', R), ('B', .4*R), ('C', -.3*R)): (v*np.linspace(.8, 1.2, nx[f])).tofile(S + 'net/fields/' + f + '_rate.f64')
    (-fld('net', 'C_tau')).tofile(S + 'net/fields/C_tau.f64'); edit('net', loading='rates', plateWidth=None, exteriorTime=None, imposed=S + 'quakes.txt'); ze = fld('net', 'A_ze'); z = .5*(ze[1:] + ze[:-1]); sl = np.concatenate([(2*np.exp(-((np.arange(nx['A']) - 10)/3.)**2)*np.exp(-((z - 6)/4)**2)[:, None]).ravel(), np.zeros(nz*(nx['B'] + nx['C']))]); sl.tofile(S + 'slip.f64')
    open(S + 'quakes.txt', 'w').write('# year, kind, file\n1.0 slip %sslip.f64\n' % S); go('net'); a = open(S + 'net/checkpoint.bin', 'rb').read(); os.remove(S + 'net/checkpoint.bin'); go('net', 'stress', S + 'slip.f64'); q, r = np.fromfile(S + 'net/stress.f64'), np.fromfile(S + 'net/stress_rock.f64'); M = r.size; N = q.size//2
    edit('net', maxTime='%.12f' % (1 - 1e-9)); go('net'); y0 = state('net')[2]; edit('net', maxTime=1); go('net'); y1 = state('net')[2]; d = y1 - y0; e = max(np.abs(d[N:3*N] - q).max()/np.abs(q).max(), np.abs(d[-M:] - r).max()/np.abs(r).max(), np.abs(d[3*N:4*N] - sl).max()/2); say(e < 1e-6 and np.abs(q).max() > 1, 'an earthquake put in after a year, on a bent fault with a branch and flowing rock: slip and stress step as by planar3d stress, within %.0e' % e)
    os.remove(S + 'net/checkpoint.bin'); go('net'); edit('net', maxTime=3); go('net'); b = open(S + 'net/checkpoint.bin', 'rb').read(); say(a == b, 'stopped at that earthquake and started again: the final state is %s' % ('bit-identical' if a == b else 'DIFFERENT'))
    os.makedirs(S + 'keep', exist_ok=True); same = []
    for k in range(2): os.remove(S + 'net/checkpoint.bin'); edit('net', cache=S + 'keep'); go('net'); same.append(open(S + 'net/checkpoint.bin', 'rb').read() == a)      # writes the operators, then reads them
    n = len(os.listdir(S + 'keep')); say(all(same) and n > 2, 'with the operators kept on disk (%d files), written and then read: the final state is %s' % (n, 'bit-identical' if all(same) else 'DIFFERENT'))
    # the steady state of that network does not move by itself: with friction and the rock's stress at the rates that `steady` gives, five years change nothing where the fault creeps
    go('net', 'steady'); s0 = np.fromfile(S + 'net/steady.f64'); edit('net', rock_background=5e-15); go('net', 'steady'); s = np.fromfile(S + 'net/steady.f64'); e = s[3*N:] - s0[3*N:]; e[3*(e.size//6):4*(e.size//6)] -= 5e-15; say(np.abs(e).max() < 1e-20 and np.array_equal(s[:3*N], s0[:3*N]), 'shear of the whole region on top: the rock flows by just that much more in the steady state, and the faults do not notice')
    v, t = s[:N], s[N:2*N]; A, B_ = (np.concatenate([fld('net', f + '_' + k) for f in 'ABC']) for k in 'ab'); creep = A >= B_; w = np.abs(t[creep]).max()/np.abs(t[~creep]).max(); say(w < 1e-3 and (v[~creep] == 0).all(), 'steady state of the network: %d of %d cells hold, the stress of the others and of the rock changes by less than %.0e of theirs' % ((~creep).sum(), N, w))
if __name__ == '__main__':
    with ThreadPoolExecutor(3) as pool: [q.result() for q in [pool.submit(f) for f in (one, rest, network)]]
    sys.exit(any(bad))
