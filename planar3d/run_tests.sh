#!/usr/bin/env bash
# Tests of planar3d, about a minute on three cores: planar3d/run_tests.sh [work directory]     PYTHON=... (numpy); exit 1 if one fails
#   1 the dislocation solution (six conditions that make it unique), 2 the fast stress operators against direct sums, 3 the 2D limit against an independent program
#   for three sets of laws and for four faults, 4 the SCEC benchmark BP5-QD against the published results, 5 a run stopped and started again against one that was not,
#   6 the stress that an earthquake puts on the other fault (planar3d run.in transfer) against the sum over all cells (coulomb), 7 the stress across the plates that a fault at an
#   angle builds up, with the crust yielding, against its integral over the slip that the run reports, 8 beyond each end a fault goes on after its nearer half,
#   9 the rock that flows: stresses of its blocks, its steady flow under a fault (test_rock), and the 2D limit with it against the independent program,
#   10 bent faults and faults that touch: their stress operator against the sum of all pieces (test_surface), and a straight fault given as a trace against the plain one,
#   11 slip along strike and up dip: the stress operators against the sum of all pieces (test_oblique), the SCEC benchmark BP3-QD for a thrust that dips 60 degrees, and faults
#   that may slip up dip but have no reason to, against those that may not,
#   12 a number that is none in the state stops a run with a message,
#   13 even slip strains nothing on a straight fault and holds back a bent one as plane strain says; with that stress relaxing the bent fault keeps up with the plates, and the cells of a tall row that move as one stay together,
#   14 rock of three times the viscosity on one side of a fault: how the steady flow below the fault divides between the sides, and that the rock of a run follows,
#   15 a stretch of a fault that creeps, 16 a bent fault that dips against the sum of strips laid on its surface, 17 rock of another rigidity on one side: the clamping that slip causes, against the solution
#   for two half-planes, on one fault and across a joint
# surface_motion.py needs slipsolve and has its own test, test_surface_motion.py
set -u
here=$(cd "$(dirname "$0")" && pwd); work=${1:-$(mktemp -d)}; py=${PYTHON:-$HOME/venvs/scycle/bin/python}; export VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1; bad=0
make -s -C "$here" tests || exit 1; b=$here/bin; mkdir -p "$work"; rm -rf "$work"/{null,fab10,k5,four,flow,line,plain,bp3,free,bp5,whole,parts,stress,plates,strong,halves,none,bend,odd,sides,creep,dips,stiff,stiff2}
gen() { "$py" "$here/make_input.py" "$@" > /dev/null || exit 1; }
for l in null fab10 k5; do gen two --two-d --dx 0.2 --Dc 0.02 --years 1200 --law $l --out "$work/$l"; done
gen several --two-d --offsets -30 -10 10 30 --years 1000 --out "$work/four"; gen two --two-d --exterior 1 --years 900 --flow --set rock_patch=0.5 --out "$work/flow"; gen several --offsets 3 --strikes 0 --length 80 --dx 0.8 --Dc 0.03 --years 1 --exterior 1 --set maxSteps=900 --out "$work/plain"; gen several --offsets 3 --trace A -40 3 40 3 --dx 0.8 --Dc 0.03 --years 1 --exterior 1 --set maxSteps=900 --out "$work/line"; gen bp3 --dip 60 --dx 0.1 --years 640 --out "$work/bp3"; gen two --two-d --dx 0.2 --Dc 0.02 --years 1200 --law k5 --set A_slip=oblique --set B_slip=oblique --out "$work/free"
gen several --offsets 0 --trace A -40 -10 0 0 40 -10 --round 10 --dx 2 --dz 4 --Dc 0.5 --years 1800 --exterior 1 --trigger none --out "$work/bend"; gen several --offsets 0 --trace A -40.9 0 40.9 0 --dx 4 --dz 4 --Dc 0.5 --years 1 --exterior 1 --trigger none --set maxSteps=1 --out "$work/odd"
gen several --two-d --offsets 0 --dz 1 --Dc 0.2 --years 400 --exterior 1 --trigger none --flow --left-viscosity 3 A --snapshots 100 400 --out "$work/sides"
gen several --offsets 0 --length 80 --dx 1 --dz 1 --Dc 0.05 --law k5 --years 120 --exterior 1 --trigger none --creep A 30 60 3 --snapshots 80 120 --out "$work/creep"; gen several --offsets 0 --trace A -30 2 -14 -3 0 0 14 9 30 23 --round 12 --dips 65 --dx 1 --dz 1 --Dc 0.1 --exterior 1 --relax-bends 100 --out "$work/dips"
gen several --offsets 0 --length 80 --dx 1 --dz 1 --Dc 0.1 --exterior 1 --left-stiffness 1.5 A --out "$work/stiff"; gen several --offsets 0 0 --trace A -40 0 0 0 --trace B 0 0 40 0 --through A B --joined A:right --joined B:left --dx 1 --dz 1 --Dc 0.1 --exterior 1 --left-stiffness 1.5 A B --out "$work/stiff2"
gen bp5 --years 1000 --out "$work/bp5"; gen two --length 40 --dx 0.8 --Dc 0.08 --angle 15 --years 1 --out "$work/stress"; gen two --length 40 --dx 1.6 --Dc 0.16 --years 150 --relax 50 --out "$work/plates" --set A_strike=0 --set B_strike=35 --set seriesEvery=0.05; gen two --length 40 --dx 1.6 --Dc 0.16 --years 150 --relax 5 --strength 0.02 --out "$work/strong" --set A_strike=0 --set B_strike=35 --set seriesEvery=0.05; gen two --single --length 80 --dx 0.8 --Dc 0.08 --barrier 10 --exterior 0.02 --years 4 --out "$work/halves"; gen two --length 40 --dx 0.8 --Dc 0.08 --law k5 --angle 15 --years 60 --out "$work/whole"; gen two --length 40 --dx 0.8 --Dc 0.08 --law k5 --angle 15 --years 60 --out "$work/parts" --set maxSteps=700
(for l in null fab10 k5 four; do "$b/planar3d" "$work/$l/run.in" > "$work/$l.log"; done; "$b/test_okada" > "$work/okada.log") &
(for l in null fab10 k5 four; do "$b/test_2d" "$work/$l" > "$work/$l.ref"; done) &
("$b/planar3d" "$work/flow/run.in" > "$work/flow.log"; "$b/test_2d" "$work/flow" > "$work/flow.ref") &
("$b/test_surface" > "$work/surface.log"; "$b/planar3d" "$work/plain/run.in" > "$work/plain.log"; "$b/planar3d" "$work/line/run.in" > "$work/line.log"; "$b/planar3d" "$work/bend/run.in" > "$work/bend.log"; "$b/planar3d" "$work/odd/run.in" > "$work/odd.log"; "$b/planar3d" "$work/sides/run.in" > "$work/sides.log") &
("$b/planar3d" "$work/creep/run.in" > "$work/creep.log"; "$b/planar3d" "$work/bp3/run.in" > "$work/bp3.log"; "$b/test_oblique" > "$work/oblique.log"; "$b/planar3d" "$work/free/run.in" > "$work/free.log") &
("$b/test_rock" > "$work/rock.log"; "$b/planar3d" "$work/bp5/run.in" > "$work/bp5.log"; "$b/planar3d" "$work/plates/run.in" > "$work/plates.log"; "$b/planar3d" "$work/strong/run.in" > "$work/strong.log"; "$b/planar3d" "$work/halves/run.in" > "$work/halves.log") &
("$b/planar3d" "$work/whole/run.in" > "$work/whole.log"; "$b/planar3d" "$work/parts/run.in" > "$work/parts.log"; sed -i.bak -e 's/^maxSteps.*//' "$work/parts/run.in"; "$b/planar3d" "$work/parts/run.in" >> "$work/parts.log"; "$b/test_elastic" > "$work/elastic.log") &
wait
cp -R "$work/whole" "$work/none"; "$py" -c "import numpy as np, sys; p = sys.argv[1]; c = np.fromfile(p + '/checkpoint.bin'); N = int(c[2]); c[12 + N + 5] = float('nan'); c[4] = 0.; c.tofile(p + '/checkpoint.bin')" "$work/none"; sed -i.bak "s#^outputDir.*#outputDir = $work/none#" "$work/none/run.in"; "$b/planar3d" "$work/none/run.in" > "$work/none.log" 2>&1; [ $? != 0 ] && grep -q "time step too small" "$work/none.log" && echo "ok      a number that is none stops the run" || { echo "FAILED  a number that is none stops the run"; bad=1; }
for t in okada elastic rock surface oblique; do tail -1 "$work/$t.log" | grep -q "all checks passed" && echo "ok      $t" || { echo "FAILED  $t"; bad=1; }; done
"$py" - "$work" "$b" <<'PY' || bad=1
import csv, sys
w = sys.argv[1]; bad = 0
def rd(p): return list(csv.DictReader(open(p)))
def say(ok, what):
    global bad; bad |= not ok; print(('ok      ' if ok else 'FAILED  ') + what)
for l in ('null', 'fab10', 'k5', 'four'):
    a, b = rd('%s/%s/events.csv' % (w, l)), rd('%s/%s/events_2d.csv' % (w, l)); same = [x['fault'] for x in a] == [x['fault'] for x in b] and len(a) > 3
    dt = max(abs(float(x['onset_yr']) - float(y['onset_yr'])) for x, y in zip(a, b)); dp = max(abs(float(x['moment_Nm'])/30e9/1e8/float(y['potency_m2']) - 1) for x, y in zip(a, b))
    say(same and dt < .5 and dp < .005, '2D limit, %s: %d earthquakes %s, onsets within %.2f yr, potency within %.2f %%' % (l if l != 'four' else 'null with four faults', len(a), ''.join(x['fault'] for x in a), dt, 100*dp))
a, b = rd(w + '/flow/events.csv'), rd(w + '/flow/events_2d.csv'); a, b = a[:3], b[:3]; dt = max([abs(float(x['onset_yr']) - float(y['onset_yr'])) for x, y in zip(a, b)] + [0])
say(len(a) == len(b) == 3 and [x['fault'] for x in a] == [x['fault'] for x in b] and dt < 3, '2D limit, null with flowing rock: the first earthquakes %s, onsets within %.2f yr' % (''.join(x['fault'] for x in a), dt))
e = rd(w + '/bp5/events.csv'); t = [float(x['onset_yr']) for x in e]; r = [y - x for x, y in zip(t, t[1:])]; d = float(e[2]['duration_s']); s = float(e[2]['dtau_MPa'])
say(len(r) > 2 and all(230 < x < 250 for x in r) and 33 < d < 46 and 5 < s < 6, 'BP5-QD: an earthquake every %.1f-%.1f yr (published 230-250), %.0f s (33-43), stress drop %.1f MPa (5.3-5.5)' % (min(r), max(r), d, s))
e = [x for x in rd(w + '/bp3/events.csv') if float(x['mean_slip_m']) > .3]; t = [float(x['onset_yr']) for x in e]; r = [y - x for x, y in zip(t, t[1:])]
say(len(r) >= 5 and all(abs(x - y) < 5 for x, y in zip(r[1:5], (57, 87, 92, 97))) and all(abs(float(x['rake_deg']) - 90) < .1 for x in e), 'BP3-QD, thrust that dips 60 degrees: %s yr between earthquakes (published about 60, 87, 90 and 95 in turn)' % ', '.join('%.0f' % x for x in r[1:]))
a, b = rd(w + '/k5/events.csv'), rd(w + '/free/events.csv'); dt = max(abs(float(x['onset_yr']) - float(y['onset_yr'])) for x, y in zip(a, b)); say(len(a) == len(b) and [x['fault'] for x in a] == [x['fault'] for x in b] and dt < .01 and all(abs(float(y['rake_deg'])) < .1 for y in b), 'k5 with faults free to slip up dip: the same earthquakes, onsets within %.0e yr' % dt)
f = lambda n: open(w + '/' + n + '/checkpoint.bin', 'rb').read(); say(f('whole') == f('parts'), 'stopped after 700 steps and started again: the final state is %s' % ('bit-identical' if f('whole') == f('parts') else 'DIFFERENT'))
import subprocess, numpy as np
a, b = np.fromfile(w + '/plain/checkpoint.bin'), np.fromfile(w + '/line/checkpoint.bin'); N = int(a[2]); q = [abs(a[12 + k*N:12 + (k + 1)*N] - b[12 + k*N:12 + (k + 1)*N]).max() for k in (1, 3)]
say(a[8] == b[8] and q[0] < 5e-2 and q[1] < 5e-3 and a[12 + 3*N:12 + 4*N].max() > .5, 'a straight fault as a trace, in its first earthquake: stress within %.1e MPa, slip within %.1e of %.1f m' % (q[0], q[1], a[12 + 3*N:12 + 4*N].max()))
d = w + '/stress'; k = {l.split(' = ')[0]: l.split(' = ')[1].strip() for l in open(d + '/run.in') if ' = ' in l and l[0] != '#'}; nx, nz, dx = int(k['nx']), int(k['nz']), float(k['dx']); ze = np.fromfile(k['fields'] + '/A_ze.f64'); zc = .5*(ze[1:] + ze[:-1]); x = (np.arange(nx) + .5 - .5*nx)*dx
slip = (3*np.exp(-((x + 4)/9)**2 - (zc[:, None]/8)**2)*(zc[:, None] < 13)).astype('<f4'); slip.tofile(d + '/event_slip.f32')   # a made-up rupture on A
open(d + '/events.csv', 'w').write('event,fault,onset_yr,duration_s,peakV_m_per_s,x_km,depth_km,moment_Nm,Mw,area_km2,length_km,mean_slip_m,max_slip_m,dtau_MPa,dsig_MPa\n1,A,1,50,1,-4,5,1e19,6.6,1,1,1,1,1,0\n2,B,2,50,1,6,5,1e19,6.6,1,1,1,1,1,0\n')
np.zeros(nx*nz, '<f4').tofile(open(d + '/event_slip.f32', 'ab')); subprocess.run([sys.argv[2] + '/planar3d', d + '/run.in', 'transfer', '0.4'], stdout=subprocess.DEVNULL, check=True); T = np.fromfile(d + '/transfer.f32', '<f4')[:2*nx*nz].reshape(2, nz, nx); r = rd(d + '/transfer.csv')[0]
at = lambda f, u: (u*np.cos(np.radians(float(k[f + '_strike']))), float(k[f + '_y0']) + u*np.sin(np.radians(float(k[f + '_strike']))), float(k[f + '_strike']))
L = ['source %.9g %.9g %g 90 %.9g %.9g %.9g %.9g' % (at('A', x[i]) + (ze[j], dx, ze[j+1] - ze[j], slip[j, i])) for j in range(nz) for i in range(nx) if slip[j, i] > 0]; P = [(j, i) for j in range(0, nz, 5) for i in range(3, nx, 7)]
q = np.array([[float(v) for v in l.split()] for l in subprocess.run([sys.argv[2] + '/coulomb'], input='\n'.join(L + ['receiver %.9g %.9g %.9g %g 90' % (at('B', x[i])[:2] + (zc[j], at('B', 0)[2])) for j, i in P]) + '\n', capture_output=True, text=True, check=True).stdout.splitlines()])
e = np.abs(q - np.array([T[:, j, i] for j, i in P])).max()/np.abs(q).max(); i, j = int(np.floor(6/dx + .5*nx)), int(np.searchsorted(ze, 5)) - 1; c = T[0, j, i] - .4*T[1, j, i]
say(e < 5e-3 and abs(float(r['next_coulomb_MPa']) - c) < 1e-4, 'stress on the other fault from an earthquake: within %.1e of the sum over all cells' % e)
for name, T, Y in (('plates', 50., 0.), ('strong', 5., .02)):   # in each interval the slip grows evenly: dP/dt = -2 mu/(1 - nu)/200 km dy/dt - (P beyond the strength Y)/T
    c = np.fromfile(w + '/' + name + '/checkpoint.bin'); N, nz = int(c[2]), len(np.fromfile(w + '/' + name + '/fields/A_ze.f64')) - 1; P = c[12 + 4*N + 4*nz + 2]; q = rd(w + '/' + name + '/series.csv'); t = np.array([float(v['time_yr']) for v in q]); y = np.array([float(v['B_exteriorSlip_m']) for v in q])*np.sin(np.radians(35)); p = 0
    for i in range(1, len(t)):
        r = -2*30/.75/200*(y[i] - y[i-1])/(t[i] - t[i-1])
        for k in range(40): p += (t[i] - t[i-1])/40*(r - (p + Y if p < -Y else p - Y if p > Y else 0)/T)
    say(abs(P/p - 1) < 1e-2 and p < -1e-3, 'stress across the plates from a fault at 35 degrees, 150 yr, %s: %.4f MPa, from its slip %.4f' % ('relaxing in 50' if Y == 0 else 'yielding beyond %.2f MPa' % Y, P, p))
c = np.fromfile(w + '/halves/checkpoint.bin'); N, nz = int(c[2]), len(np.fromfile(w + '/halves/fields/A_ze.f64')) - 1; s = c[12 + 3*N:12 + 4*N].reshape(nz, -1); m = s.shape[1]//2; x = c[12 + 4*N:12 + 4*N + 2*nz].reshape(2, nz)   # exterior slip of each row: left, right
near, far = s[:, :m].mean(1), s[:, m:].mean(1); k = near > .01; e = max(np.abs(x[0]/near - 1)[k].max(), np.abs(x[1]/far - 1)[k].max())   # the lag of a week hardly shows after four years
say(near[0] > 2*far[0] and e < .02, 'the halves of a fault slip %.3f and %.3f m at the surface, the ground beyond them %.3f and %.3f m; all depths within %.1f %%' % (near[0], far[0], x[0, 0], x[1, 0], 100*e))
def even(t, dx):   # a metre of right-lateral slip everywhere on straight strips dx long and on straight on beyond the ends, plane strain: shear stress at the middle of each strip
    L = 5e3; d = np.radians(t[:, 2]); c, s = np.cos(d), np.sin(d); X, Y, D = np.r_[t[:, 0], t[0, 0] - c[0]*(dx/2 + L), t[-1, 0] + c[-1]*(dx/2 + L)], np.r_[t[:, 1], t[0, 1] - s[0]*(dx/2 + L), t[-1, 1] + s[-1]*(dx/2 + L)], np.r_[d, d[0], d[-1]]; a = np.r_[np.full(len(t), dx/2), L, L]
    u, v = t[:, :1] - X, t[:, 1:2] - Y; x, y = u*np.cos(D) + v*np.sin(D), -u*np.sin(D) + v*np.cos(D); p, q = x - a, x + a; r, R = p*p + y*y, q*q + y*y; k = 2*30/(4*np.pi*.75)   # Crouch's displacement discontinuity
    xy, yy, xyy, yyy = k*(y/r - y/R), -k*(p/r - q/R), k*((p*p - y*y)/r**2 - (q*q - y*y)/R**2), 2*k*y*(p/r**2 - q/R**2); sx, sy, t2 = 2*xy + y*xyy, -y*xyy, yy + y*yyy; e = d[:, None] - D; return -(.5*(sy - sx)*np.sin(2*e) + t2*np.cos(2*e)).sum(1)
fld = lambda n, k, m: np.fromfile('%s/%s/fields/A_%s.f64' % (w, n, k)).reshape(-1, m); g = np.fromfile(w + '/odd/even_A.f64'); say(np.abs(g).max() < 2e-3, 'even slip on a straight fault whose length is no whole number of cells strains nothing: %.0e MPa per m' % np.abs(g).max())
t = fld('bend', 'trace', 3); ze = fld('bend', 'ze', 1)[:, 0]; nz, nx = len(ze) - 1, len(t); g = np.fromfile(w + '/bend/even_A.f64').reshape(nz, nx); p = even(t, np.hypot(*np.diff(t[:3, :2], axis=0)[0])); r = g[np.searchsorted(ze, 20)]; r2 = np.add.reduceat(p, range(0, nx, 2))/np.diff(np.r_[range(0, nx, 2), nx])
say(abs(r.mean()/p.mean() - 1) < .1 and p.mean() < -.03, 'even slip on a fault that bends by 28 degrees holds it back by %.3f MPa per m (plane strain %.3f)' % (-r.mean(), -p.mean()))
c = np.fromfile(w + '/bend/checkpoint.bin'); N = int(c[2]); s = c[12 + 3*N:12 + 4*N].reshape(nz, nx)[-1]; q = rd(w + '/bend/series.csv'); T, y = [np.array([float(v[k]) for v in q]) for k in ('time_yr', 'A_exteriorSlip_m')]; v = 1e3*(y[-1] - np.interp(1300, T, y))/(T[-1] - 1300); v0 = 1e3*1e-9*3.15576e7/np.cos(np.arctan(.25))
say(abs(v/v0 - 1) < .02 and np.ptp(s)/s.mean() < .03, 'the bent fault keeps up with the plates: %.1f mm/yr (%.1f); its deepest row slips evenly within %.1f %%' % (v, v0, 100*np.ptp(s)/s.mean()))
k = dict(l.split(' = ') for l in open(w + '/sides/run.in').read().splitlines() if ' = ' in l); ny, dy = int(k['rock_ny']), float(k['rock_dy']); ze = np.fromfile(w + '/sides/fields/rock_ze.f64'); nz = len(ze) - 1; P = np.fromfile(w + '/sides/pattern_A.f64').reshape(6, nz, ny)[3]*dy*1e3; q = np.fromfile(w + '/sides/snapshots.bin'); N, nE, nF = map(int, q[:3]); q = q[4:].reshape(-1, 1 + N + nE + nF); left = np.arange(ny) >= ny//2; F = 3.**-3; r = 3
all_ = (q[1, 1 + N + nE:] - q[0, 1 + N + nE:]).reshape(6, nz, ny)[3]*dy*1e3 + P*(q[1, N + nE] - q[0, N + nE]); a, c = P[r][left].sum(), P[r][~left].sum()
say(len(q) == 2 and abs(a/(F/(1 + F)) - 1) < 1e-3 and abs(a + c - 1) < .02 and all_[r][~left].sum() > 2*all_[r][left].sum() > 0, 'rock three times as viscous on the left: the steady flow puts %.1f %% there (%.1f), the rock of a run, still settling, %.0f %% from 100 to 400 yr (equal sides: 50)' % (100*a/(a + c), 100*F/(1 + F), 100*all_[r][left].sum()/all_[r].sum()))
q = np.fromfile(w + '/creep/snapshots.bin'); N, nE, nF = map(int, q[:3]); q = q[4:].reshape(-1, 1 + N + nE + nF); v = (q[1, 1:1 + N] - q[0, 1:1 + N]).reshape(-1, 80)/40*1e3; a, c, d = v[0, 40:50].mean(), v[0, 15:22].mean(), v[5, 40:50].mean()
say(a > 3*c and a > 1.5*d, 'a stretch that creeps above 3 km: %.1f mm/yr at the surface, %.1f at 5.5 km below it, %.1f at the surface of the fault beside it' % (a, d, c))
def stress(n, slip): slip.astype(float).tofile('%s/%s/slip.f64' % (w, n)); subprocess.run([sys.argv[2] + '/planar3d', '%s/%s/run.in' % (w, n), 'stress', '%s/%s/slip.f64' % (w, n)], check=True, stdout=subprocess.DEVNULL); return np.fromfile('%s/%s/stress.f64' % (w, n)).reshape(2, -1)
# a fault that dips and bends: its surface runs parallel to the trace, farther to the right with depth. Each cell in three strips that lie on it, the strike a parabola through the cell and its neighbours
t = fld('dips', 'trace', 3); ze = fld('dips', 'ze', 1)[:, 0]; n, nz = len(t), len(ze) - 1; zc = .5*(ze[1:] + ze[:-1]); dx = [float(l.split(' = ')[1]) for l in open(w + '/dips/run.in') if l.startswith('A_dx')][0]; sd, cd = np.sin(np.radians(65)), np.cos(np.radians(65)); s = (np.arange(n) + .5 - .5*n)*dx; th = np.radians(t[:, 2])
g = 2*np.exp(-(s/12)**2)*np.exp(-((zc - 6)/4)**2)[:, None]*(zc < 14)[:, None]; got = stress('dips', g).reshape(2, nz, n); q = np.pad(th, 1, mode='edge'); d1, d2 = (q[2:] - q[:-2])/2, q[2:] - 2*q[1:-1] + q[:-2]; ang = lambda i, u: th[i] + d1[i]*u + d2[i]*u*u/2
def at(i, u, d): v, a = ang(i, u/2), ang(i, u); return t[i, 0] + dx*u*np.cos(v) + d*cd*np.sin(a), t[i, 1] + dx*u*np.sin(v) - d*cd*np.cos(a)
L = []; R = [(r, i) for r in (1, 4, 8, 12) for i in range(8, n - 8, 4)]
for r, i in zip(*np.nonzero(g > 1e-3)):
    for u in (-1/3, 0, 1/3): p, e, m = at(i, u - 1/6, zc[r]), at(i, u + 1/6, zc[r]), at(i, u, ze[r]); L.append('source %.9g %.9g %.9g 65 %.9g %.9g %.9g %.9g' % (*m, np.degrees(np.arctan2(e[1] - p[1], e[0] - p[0])), ze[r]*sd, np.hypot(e[0] - p[0], e[1] - p[1]), ze[r+1] - ze[r], g[r, i]))
v = np.array([[float(x) for x in l.split()] for l in subprocess.run([sys.argv[2] + '/coulomb'], input='\n'.join(L + ['receiver %.9g %.9g %.9g %.9g 65' % (*at(i, 0, zc[r]), zc[r]*sd, t[i, 2]) for r, i in R]) + '\n', capture_output=True, text=True, check=True).stdout.splitlines()])
e = np.abs(v - np.array([got[:, r, i] for r, i in R])).max(0)/np.abs(v[:, 0]).max(); say(max(e) < .03, 'a fault that dips 65 degrees and turns by %.0f: shear stress within %.1f %%, normal stress within %.1f %% (of the largest shear stress) of strips on its surface' % (np.ptp(t[:, 2]), 100*e[0], 100*e[1]))
def half(mu, k, up, nu=.25):   # shear stress and tension at the edge y = 0 of a half-plane whose edge moves by (ux, uy) e^{ikx}, from the equations of equilibrium; up: +1 for y > 0
    l = 2*mu*nu/(1 - 2*nu); L, P, s, I = l + 2*mu, l + mu, -k*up, 1j*k; M = np.array([[0, mu*s*s - L*k*k, 0, P*I*s], [0, P*I*s, 0, L*s*s - mu*k*k], [mu*s*s - L*k*k, 2*mu*s, P*I*s, P*I], [P*I*s, P*I, L*s*s - mu*k*k, 2*L*s]]); v = np.linalg.svd(M)[2].conj().T[:, -2:]
    return np.array([mu*(s*v[0] + v[1] + I*v[2]), l*I*v[0] + L*(s*v[2] + v[3])])@np.linalg.inv(v[[0, 2]])
k, m = 2*np.pi/40, (37.5, 25.); A, B = half(m[0], k, 1), half(m[1], k, -1); c = -(B@np.linalg.solve(A - B, -A[:, 0]))[1]; x = np.arange(80) - 39.5; p = (c*np.exp(1j*k*x)).real; nz = len(fld('stiff', 'ze', 1)) - 1; y = np.tile(np.cos(k*x), (nz, 1))
e = [np.abs(q[:12] - p)[:, 1:-1].max()/np.abs(p).max() for q in (stress('stiff', y)[1].reshape(nz, 80), np.concatenate(stress('stiff2', np.r_[y[:, :40].ravel(), y[:, 40:].ravel()])[1].reshape(2, nz, 40), axis=1))]
say(max(e) < .01, 'rock 1.5 times as rigid on the left: slip of a metre that varies over 40 km clamps by up to %.3f MPa, within %.1f %% of two half-planes; with a joint in the middle %.1f %%' % (np.abs(p).max(), 100*e[0], 100*e[1]))
sys.exit(bad)
PY
[ $bad = 0 ] && echo "all tests passed ($work)" || echo "TESTS FAILED ($work)"; exit $bad
