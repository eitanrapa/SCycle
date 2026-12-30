#!/usr/bin/env python3
"""Inputs for planar3d (numpy only): DIR/run.in and the per-cell fields in DIR/fields.

  bp5   SCEC benchmark BP5-QD: one vertical strike-slip fault, 100 x 40 km, 1-km cells (Jiang et al. 2022, JGR 127, e2021JB023519).
        Published: an earthquake about every 235 years (230-250 between codes), ruptures of about 30 s, stress drops of about 5 MPa.
  bp3   SCEC benchmark BP3-QD: one fault that dips --dip degrees and slips up dip, or down with --normal, nothing varies along strike (Erickson et al. 2023, BSSA 113, 499-523).
        Published for thrusts: dip 90, an earthquake every 90 years or so; dip 60, intervals of about 60, 87, 90 and 95 years; dip 30, about 65 and 80 years.
  two   two strike-slip faults with the friction, creep law, geotherm and weak roots of SCycle's stage 5 (examples/two_faults/make_inputs.py,
        --fading-base), --distance km apart in the middle and with strikes --angle degrees apart, half on each side of the plate motion.
        --law null | fab10 | k2 | k5: no evolving strength; fabric with a 30-yr memory; with a 300-yr memory; that and healing cohesion.
        --two-d: parallel faults of one cell 100,000 km long along strike, the 2D problem that test_2d solves independently.
  several   any number of such faults, named A, B, C, ...: --offsets across the plate motion (km), and in the same order --strikes, --lengths and --along (or one value for all).
            --trace A x y x y ... gives fault A as a line through points (km) instead, with rounded corners; --joined A:right that another fault takes over at an end (it then has no taper there).

  --flow: the rock beside and below the roots flows by the same creep law, in blocks from 21 to 100 km; the faults then end with their weak roots (--weak-bottom), and what goes on below is each fault's own steady flow.

The last --end-taper km at both ends of each fault strengthen with slip rate and creep, so that ruptures stop inside; --barrier puts such a stretch in the middle as well. The depth grid is uniform (--dz) down to
--zfine km and grows by --growth per row below.

  python3 planar3d/make_input.py two --out data/planar3d/a15 --angle 15; planar3d/bin/planar3d data/planar3d/a15/run.in
  python3 planar3d/make_input.py several --offsets -30 -10 10 30 --law k5 --exterior 1 --out data/planar3d/four
"""
import argparse, os
import numpy as np

p = argparse.ArgumentParser(formatter_class=argparse.RawDescriptionHelpFormatter, description=__doc__)
p.add_argument('case', choices=['bp5', 'bp3', 'two', 'several'])
p.add_argument('--out', required=True, help='run directory')
p.add_argument('--dx', type=float, default=None, help='cell size along strike (km; default 1 for bp5, 0.4 otherwise)')
p.add_argument('--dz', type=float, default=None, help='cell size in depth, down to --zfine (km; default --dx)')
p.add_argument('--years', type=float, default=None)
p.add_argument('--threads', type=int, default=1)
p.add_argument('--dip', type=float, default=60.0, help='bp3: degrees')
p.add_argument('--normal', action='store_true', help='bp3: the upper side slips down')
p.add_argument('--angle', type=float, default=15.0, help='two: between the strikes (degrees)')
p.add_argument('--distance', type=float, default=20.0, help='two: between the middles of the faults (km)')
p.add_argument('--length', type=float, default=120.0, help='of each fault (km)')
p.add_argument('--offsets', type=float, nargs='+', metavar='Y', help='several: the middle of each fault across the plate motion (km)')
p.add_argument('--strikes', type=float, nargs='+', default=[0.0], metavar='DEG', help='several: counterclockwise from the plate motion (degrees)')
p.add_argument('--lengths', type=float, nargs='+', metavar='KM', help='several: instead of --length')
p.add_argument('--along', type=float, nargs='+', default=[0.0], metavar='X', help='several: the middle of each fault along the plate motion (km)')
p.add_argument('--end-taper', type=float, default=10.0)
p.add_argument('--barrier', type=float, default=0.0, help='width (km) of a stretch in the middle of each fault that strengthens with slip rate like the ends, so that ruptures can stop there and the fault breaks in pieces')
p.add_argument('--bottom', type=float, default=60.0, help='of the roots (km)')
p.add_argument('--zfine', type=float, default=24.0)
p.add_argument('--growth', type=float, default=1.15)
p.add_argument('--Dc', type=float, default=0.04, help='state evolution distance (m); SCycle has 0.02 with 0.2-km cells')
p.add_argument('--law', choices=['null', 'fab10', 'k2', 'k5'], default='null')
p.add_argument('--weak-bottom', type=float, default=30.0, help='bottom of the weak roots (km)')
p.add_argument('--mantle-visc', type=float, default=1.0, help='rock below 38 km this many times more viscous at the same strain rate')
p.add_argument('--flow', action='store_true', help='rock that flows, instead of elastic rock with 20 km of creeping rock per fault in its own plane')
p.add_argument('--flow-rows', type=float, nargs='+', default=[21, 25, 0, 36, 42, 50, 60, 75, 100], metavar='KM', help='depths between the rows of blocks; 0 stands for the bottom of the faults')
p.add_argument('--left-stiffness', nargs='+', default=[], metavar=('R', 'NAME'), help='the rock on the left of these faults has R times the rigidity of that on the right; only its effect on the clamping of these faults')
p.add_argument('--creep', action='append', nargs='+', default=[], metavar=('NAME', 'FROM'), help='several: NAME FROM TO DEPTH [AB]: between FROM and TO km from the left end of the fault and above DEPTH km it strengthens with slip rate (a - b = AB, 0.005) and does not heal, so that it creeps')
p.add_argument('--left-viscosity', nargs='+', default=[], metavar=('F', 'NAME'), help='--flow: the rock on the left of these faults (y > 0 for a strike of 0) has F times the viscosity of that on the right at the same strain rate')
p.add_argument('--snapshots', nargs='+', type=float, default=[], metavar='YR', help='times (yr) at which all slip and the flow of the rock are written to snapshots.bin, for the motion of the surface')
p.add_argument('--flow-grid', type=float, nargs=4, default=None, metavar=('NX', 'NY', 'DX', 'DY'), help='blocks along and across the plate motion and their size (km; default 16 x 32 over 200 km across and 40 km more than the faults at each end)')
p.add_argument('--relax', type=float, default=1000.0, help='relaxation time of the normal stress (yr; 0: never)')
p.add_argument('--normal-stress', type=float, default=50.0, help='on the faults at the start (MPa); it sets the stress drop of the earthquakes. Not for the benchmarks')
p.add_argument('--lock-scale', type=float, default=1.0, help='the laws of friction, the healing and the top of the root lie this many times deeper (1: friction strengthens below 12 km)')
p.add_argument('--b-scale', type=float, default=1.0, help='b times this, and a less by as much, so that a - b and with it the stress drop stay: less energy to tear the fault (with --Dc times this too: by its square), as real ruptures need')
p.add_argument('--healing', type=float, default=5.0, help='law k5: what the cohesion heals to in the end (MPa)')
p.add_argument('--strength', type=float, default=0.0, help='the crust bears this much (MPa) of the push across the plates and of changes of normal stress, and yields, with --relax as its time, only beyond it (0: always)')
p.add_argument('--exterior', type=float, default=100.0, help='time constant with which each fault, beyond its ends and below, follows its own slip (yr)')
p.add_argument('--dips', type=float, nargs='+', default=[90.0], metavar='DEG', help='several: to the right of strike')
p.add_argument('--oblique', nargs='+', default=[], metavar='NAME', help='several: faults that slip up and down dip as well as along strike')
p.add_argument('--trace', action='append', nargs='+', default=[], metavar=('NAME', 'X'), help='several: a fault as a line through the points x y x y ... (km), from left to right; it still needs an entry in --offsets')
p.add_argument('--through', action='append', nargs=2, default=[], metavar=('A', 'B'), help='several: B goes on from the right end of A, both given by --trace: the corner between them is rounded too')
p.add_argument('--round', type=float, default=10.0, help='length (km) over which the corners of a --trace turn')
p.add_argument('--goes-on', action='append', nargs=2, default=[], metavar=('A', 'B'), help='several: beyond the end where A is joined to B, the slip of A goes on along B (--through A B says so too)')
p.add_argument('--relax-bends', type=float, default=100.0, help='bent or joined faults: relaxation time (yr) of the shear stress that even slip builds up around bends, because the crust deforms there; 0: never, and then such a fault cannot keep up with the plates')
p.add_argument('--joined', action='append', default=[], metavar='NAME:END', help='several: the left, right or both ends of a fault are joined to another')
p.add_argument('--trigger', default='A', help='name of the fault that breaks first, or none')
p.add_argument('--two-d', action='store_true')
p.add_argument('--single', action='store_true', help='only fault A, along the plate motion')
p.add_argument('--set', action='append', default=[], metavar='KEY=VALUE', help='append an input line')
q = p.parse_args()
if q.two_d or q.single: q.angle = 0.0   # nothing varies along strike: the faults must be parallel
if q.case == 'several':
    if not q.offsets or len(q.offsets) > 26 or q.single: p.error('several needs --offsets, one for each of up to 26 faults, and no --single')
    each = lambda v, what: v*len(q.offsets) if len(v) == 1 else v if len(v) == len(q.offsets) else p.error('%s: one value, or one for each of the %d faults' % (what, len(q.offsets)))
    if q.two_d and (any(q.strikes) or any(q.along) or q.lengths): p.error('--two-d: endless parallel faults, no --strikes, --along or --lengths')
    faults = list(zip('ABCDEFGHIJKLMNOPQRSTUVWXYZ', each(q.along, '--along'), q.offsets, each(q.strikes, '--strikes'), each(q.lengths or [q.length], '--lengths')))
else: faults = [('A', 0., 0., 0., q.length)] if q.single else [('A', 0., -.5*q.distance, -.5*q.angle, q.length), ('B', 0., .5*q.distance, .5*q.angle, q.length)]
dips = dict(zip([f[0] for f in faults], each(q.dips, '--dips'))) if q.case == 'several' else {}
if q.trigger not in [f[0] for f in faults] + ['none']: p.error('--trigger: %s, or none' % ', '.join(f[0] for f in faults))

if q.flow: q.bottom = q.weak_bottom + .5
def curve(points, dx, turn):   # middles of the columns: x, y, strike; the corners of the line turn over a length, the total length is a whole number of cells
    P = np.array(points, float).reshape(-1, 2); d = np.diff(P, axis=0); L = np.hypot(*d.T); s = np.r_[0, np.cumsum(L)]; n = int(round(s[-1]/dx)); h = s[-1]/n/20; f = (np.arange(-20*n, 40*n) + .5)*h; a = np.unwrap(np.arctan2(d[:, 1], d[:, 0]))[np.clip(np.searchsorted(s, f) - 1, 0, len(L) - 1)]
    w = max(1, int(round(turn/h/2))); k = 1 + np.cos(np.pi*np.arange(-w, w + 1)/(w + 1)); a = np.convolve(a, k/k.sum(), 'same')[20*n:40*n]; X = np.cumsum(np.c_[np.cos(a), np.sin(a)]*h, axis=0) - .5*h*np.c_[np.cos(a), np.sin(a)]; X += P.mean(axis=0)*0 + .5*(P[0] + P[-1]) - .5*(X[0] + X[-1]); m = lambda v: v.reshape(n, 20).mean(axis=1)
    return np.c_[m(X[:, 0]), m(X[:, 1]), np.degrees(m(a))], s[-1]/n
traces = {t[0]: t[1:] for t in q.trace}; joined = {}
for j in q.joined: n, e = j.split(':'); joined[n] = e if joined.get(n, e) == e else 'both'
if (traces or joined) and (q.case != 'several' or q.two_d or not set(traces) | set(joined) <= set(f[0] for f in faults)): p.error('--trace and --joined: for the faults of "several"')
if any(e not in ('left', 'right', 'both') for e in joined.values()): p.error('--joined NAME:left, NAME:right or NAME:both')
fields = os.path.join(q.out, 'fields'); os.makedirs(fields, exist_ok=True); lines = []
def put(fault, name, v, shape): np.broadcast_to(np.asarray(v, dtype='<f8'), shape).astype('<f8').tofile(os.path.join(fields, '%s_%s.f64' % (fault, name)))
f0, v0, Vp = 0.6, 1e-6, 1e-9
def friction(a, sN, V, psi): return a*sN*np.arcsinh(V/(2*v0)*np.exp(psi/a))

if q.case == 'bp5':
    dx = q.dx or 1.0; nx, nz = int(round(100/dx)), int(round(40/dx)); ze = np.linspace(0, 40, nz + 1); x = (np.arange(nx) + .5 - .5*nx)*dx; z = .5*(ze[1:] + ze[:-1])[:, None]
    a = np.clip(.004 + .036*np.maximum(np.abs(z - 10) - 6, np.abs(x) - 30)/2, .004, .04); b, sN = .03, 25.
    patch = (np.abs(x + 24) < 6) & (np.abs(z - 10) < 6); psi = f0 - b*np.log(Vp/v0); s = (nz, nx)
    for n, v in (('a', a), ('b', b), ('Dc', np.where(patch, .13, .14)), ('sN', sN), ('psi', psi), ('tau', friction(a, sN, np.where(patch, .03, Vp), psi))): put('A', n, v, s)
    put('A', 'ze', ze, (nz + 1,))
    lines += ['# SCEC SEAS benchmark BP5-QD', 'faults = A', 'nx = %d' % nx, 'nz = %d' % nz, 'dx = %.12g' % dx, 'mu = 32.03812032', 'nu = 0.25', 'rho = 2.67', 'loading = backslip', 'relaxNormal = 0', 'maxTime = %g' % (q.years or 1800),
              'eventStart = 0.1', 'eventEnd = 0.1']
elif q.case == 'bp3':
    nz = int(round(40/(q.dz or q.dx or .05))); ze = np.linspace(0, 40, nz + 1); x = .5*(ze[1:] + ze[:-1])[:, None]; a = np.interp(x, [15, 18], [.010, .025]); b, sN, L, eta, sign = .015, 50., .008, 32.038e3/2/3464., -1 if q.normal else 1
    t0 = sN*.025*np.arcsinh(Vp/(2*v0)*np.exp((f0 + b*np.log(v0/Vp))/.025)); psi = a*np.log(2*v0/Vp*np.sinh(t0/(a*sN)))   # friction alone; the program keeps the damping apart
    for n, v in (('a', a), ('b', b), ('Dc', L), ('sN', sN), ('psi', psi), ('tau', 0.), ('tau2', sign*t0)): put('A', n, v, (nz, 1))
    put('A', 'ze', ze, (nz + 1,)); nx = 1; dx = 1e5
    lines += ['# SCEC SEAS benchmark BP3-QD, %s, dip %g' % ('normal' if q.normal else 'thrust', q.dip), 'faults = A', 'nx = 1', 'nz = %d' % nz, 'dx = 100000', 'A_dip = %.12g' % q.dip, 'A_slip = oblique', 'rake = %d' % (90*sign), 'mu = 32.03812032', 'nu = 0.25', 'rho = 2.67', 'loading = backslip', 'relaxNormal = 0',
              'maxTime = %g' % (q.years or 1500), 'eventStart = 0.01', 'eventEnd = 1e-3']
else:
    dx = q.dx or 0.4; dz = q.dz or dx; ze = list(dz*np.arange(int(round(q.zfine/dz)) + 1)); h = dz
    while ze[-1] < q.bottom - 1e-9: h *= q.growth; ze.append(q.bottom if ze[-1] + 1.6*h > q.bottom else ze[-1] + h)
    ze = np.array(ze); z = .5*(ze[1:] + ze[:-1])[:, None]; nz = z.size; dx = 1e5 if q.two_d else dx; count = lambda length: 1 if q.two_d else int(round(length/dx)); nx = count(faults[0][4])
    ramp = lambda u: .5*(1 - np.cos(np.pi*np.clip(u, 0, 1)))
    zl = z/q.lock_scale; a = np.interp(zl, [0, 11, 19.3333, 60], [.0135, .03, .07, .07]); b = np.interp(zl, [0, 10, 11, 19.3333, 60], [.023, .0379, .035, .0375, .0375])
    a, b = np.maximum(a - (1 - q.b_scale)*b, .002), q.b_scale*b
    a0, b0 = a, b
    T = np.interp(z, [0, 50, 500], [283.15, 1488.15, 1623.15]); creepA = 1585*np.exp(-41570/T)*q.mantle_visc**(-3*ramp((z - 33)/5)); band = ramp((zl - 13)/3)*ramp((q.weak_bottom + .5 - z)/.5)
    curves = {n: curve([float(v) for v in t], dx, q.round) for n, t in traces.items()}; columns, apart = {n: c[0] for n, c in curves.items()}, {n: c[1] for n, c in curves.items()}
    for n1, n2 in q.through:
        t = [[float(v) for v in traces[n]] for n in (n1, n2)]; c, h = curve(t[0] + t[1][2:], dx, q.round); k = len(columns[n1]); columns[n1], columns[n2] = c[:k], c[k:]; apart[n1] = apart[n2] = h
    for name, x0, y0, st, length in faults:
        if name in traces:
            c = columns[name]; n1 = len(c); put(name, 'trace', c, c.shape); lines += ['%s_dx = %.15g' % (name, apart[name])]   # as long as they are apart, a little off --dx: a gap of 0.2 m between cells of 500 m, which never slips, would hold the fault back by 0.05 MPa for every metre of slip
        else: n1 = count(length)
        L = n1*dx; x = (np.arange(n1) + .5 - .5*n1)*dx; s = (nz, n1)
        far = np.abs(x)*(((x > 0) | (joined.get(name) not in ('left', 'both'))) & ((x < 0) | (joined.get(name) not in ('right', 'both'))))   # no taper at a joined end
        end = 0 if q.two_d else ramp((far - (.5*L - q.end_taper))/(.5*q.end_taper)); end = np.maximum(end, ramp((.5*q.barrier + 2.5 - np.abs(x))/2.5)) if q.barrier > 0 and not q.two_d else end
        a, b = np.broadcast_to(a0 + end*np.maximum(b0 + .015 - a0, 0), s), np.broadcast_to(b0, s)
        weak = np.zeros(s)
        for c in q.creep:
            if c[0] == name: u = (np.arange(n1) + .5)*dx; lo, hi, deep = map(float, c[1:4]); edge = lambda v: np.clip(.5 + v, 0, 1); w1 = edge((deep - z)/max(1., 2*q.dz if q.dz else 1.))*edge((u - lo)/2)*edge((hi - u)/2); weak = np.maximum(weak, w1); a = a + w1*np.maximum(b + (float(c[4]) if len(c) > 4 else .005) - a, 0)
        psi = f0 - b*np.log(Vp/v0); tau = (friction(a, q.normal_stress, Vp, psi)**-4. + (3e-17/(1585*np.exp(-41570/T)))**(-4/3.))**-.25   # what the weaker of friction and the unweakened rock carries
        w = np.exp(-((z - 8)/(1.5 if q.two_d else 2.))**2 - (0 if q.two_d else ((x + .25*L)/5)**2)) if q.trigger == name else 0*z
        for n, v in (('a', a), ('b', b), ('Dc', q.Dc), ('sN', q.normal_stress), ('tau', tau), ('psi', psi - a*w*np.log(1e-6/Vp)), ('creepA', creepA), ('band', band), ('creep', 0*creepA if q.flow else 20e3*creepA)): put(name, n, v, s)   # creep: rock 20 km wide per fault
        if q.law == 'k5': put(name, 'Cmax', np.interp(zl, [0, 11, 12, 500], [q.healing, q.healing, 0, 0])*(1 - weak), s)
        put(name, 'ze', ze/np.sin(np.radians(dips.get(name, 90.0))), (nz + 1,))   # down dip; its rows lie at the same depths as those of the other faults
        lines += ['%s_y0 = %.12g' % (name, y0), '%s_strike = %.12g' % (name, st)] + (['%s_x0 = %.12g' % (name, x0)] if x0 else []) + (['%s_nx = %d' % (name, n1)] if n1 != nx else []) + (['%s_joined = %s' % (name, joined[name])] if name in joined else []) \
            + (['%s_dip = %.12g' % (name, dips[name])] if dips.get(name, 90) != 90 else []) + (['%s_slip = oblique' % name] if name in q.oblique else [])
    lines = (['# one fault; law %s' % q.law, 'faults = A'] if q.single else ['# %d faults; law %s' % (len(faults), q.law), 'faults = ' + ' '.join(f[0] for f in faults)] if q.case == 'several'
              else ['# two faults, strikes %g deg apart, %g km in the middle; law %s' % (q.angle, q.distance, q.law), 'faults = A B']) + lines + ['nx = %d' % nx, 'nz = %d' % nz, 'dx = %.12g' % dx, 'loading = plates', 'plateRate = %g' % Vp, 'plateWidth = 200',
              'exteriorTime = %g' % q.exterior, 'relaxNormal = %g' % q.relax, 'maxTime = %g' % (q.years or 3000), 'bandWidth = 2', 'bandTaper = 0.5', 'bandFactor = 1000']
    if q.strength > 0: lines += ['crustStrength = %g' % q.strength]
    if q.left_stiffness: lines += ['stiffnessRatio = %.12g' % float(q.left_stiffness[0])]
    sides = sorted(set(q.left_viscosity[1:] + q.left_stiffness[1:]))
    if (q.left_viscosity and q.left_viscosity[1:] != (q.left_stiffness or q.left_viscosity)[1:]): p.error('--left-viscosity and --left-stiffness: the same faults part the two rocks')
    if sides: lines += ['rock_boundary = ' + ' '.join(sides)]
    if q.snapshots: lines += ['snapshotTimes = ' + ' '.join('%.10g' % v for v in sorted(q.snapshots))]
    if (traces or joined) and q.relax_bends > 0 and not q.oblique: lines += ['relaxBends = %g' % q.relax_bends] + ['%s_goesOn = %s' % (a, b) for a, b in dict(q.goes_on + q.through).items()]
    if q.flow:
        g = q.flow_grid or ([1, 40, 1e5, 5] if q.two_d else [16, 32, (max(2*np.abs(np.array(traces[f[0]], float)[::2]).max() if f[0] in traces else 2*abs(f[1]) + f[4] for f in faults) + 80)/16, 6.25]); zr = np.linspace(0, max(q.flow_rows), 2*int(max(q.flow_rows)) + 1); rows = np.array([v or q.bottom for v in q.flow_rows])
        T = np.interp(zr, [0, 50, 500], [283.15, 1488.15, 1623.15]); A0 = 1585*np.exp(-41570/T); ar, br = np.interp(zr, [0, 11, 19.3333, 60], [.0135, .03, .07, .07]), np.interp(zr, [0, 10, 11, 19.3333, 60], [.023, .0379, .035, .0375, .0375])
        for n, v in (('ze', rows), ('z', zr), ('A', A0*q.mantle_visc**(-3*ramp((zr - 33)/5))), ('tau', (friction(ar, 50., Vp, f0 - br*np.log(Vp/v0))**-4. + (3e-17/A0)**(-4/3.))**-.25)): put('rock', n, v, v.shape)
        lines += ['rock_nx = %d' % g[0], 'rock_ny = %d' % g[1], 'rock_dx = %.12g' % g[2], 'rock_dy = %.12g' % g[3], 'rock_n = 3']
        if q.left_viscosity: lines += ['rock_leftViscosity = %.12g' % float(q.left_viscosity[0])]
    if q.law != 'null': lines += ['fabric_beta = 10', 'fabric_gammaF = %s' % ('9.45e-4' if q.law == 'fab10' else '2.3625e-3'), 'fabric_tauC = %s' % ('9.45e8' if q.law == 'fab10' else '9.45e9'), 'fabric_averageWidth = 0.1']
    if q.law == 'k5': lines += ['cohesion_tauHeal = 3.15e10', 'cohesion_Dheal = 1']
lines += ['fields = %s' % fields, 'outputDir = %s' % q.out, 'threads = %d' % q.threads]
for kv in q.set:
    k, v = kv.split('=', 1); lines = [l for l in lines if l.split(' = ')[0] != k.strip()] + ['%s = %s' % (k.strip(), v.strip())]
open(os.path.join(q.out, 'run.in'), 'w').write('\n'.join(lines) + '\n')
print('wrote %s/run.in: %s x %d cells per fault, %.3g km along strike, %.3g to %.3g km in depth' % (q.out, nx if q.case in ('bp5', 'bp3') else ', '.join(sorted({str(count(f[4])) for f in faults})), nz, dx, np.diff(ze).min(), np.diff(ze).max()))
