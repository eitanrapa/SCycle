#!/usr/bin/env python3
"""Two parallel strike-slip faults in a full domain loaded by remote plate motion (numpy only).

Writes an SCycle input with two interior faults a distance d apart, centred in y in [0, Ly], with
the left side moving at -vL/2 and the right at +vL/2. The first fault, named fault, reads the plain
keys; the second, named f2, inherits them and overrides some with f2_ keys.

  --f2 rs      f2 has the same rate-and-state friction as fault (examples/ex2.in): two seismic faults
  --f2 vs      f2 is velocity strengthening everywhere (b = a - 0.004): it creeps
  --f2 locked  f2 never slips (lockedVals = 1, constantState): the single-fault limit
  --single     no f2 at all, on the same grid (the reference for --f2 locked)

  --rheology powerlaw  the stage 4 baseline: ex4's dislocation creep and geotherm, the domain
               deepened to --Lz (60 km) on a depth grid that is uniform (--dz) down to --zfine and
               grows geometrically below, temperature evolving with frictional heat (a Gaussian of
               width --w metres on each fault) and viscous heating, and the implicit-explicit
               integrator. --grainsize adds the wattmeter grain-size law with quartz constants,
               uncoupled (no grain-size-sensitive creep law yet).

Stage 5: --lock-depth Z locks both faults below Z km, so that
the plate motion beneath them flows viscously (without it the deep fault creeps and the viscous roots
barely strain); --series-depth Z writes the root-strength probes at Z km to faultSeries.txt; and
--set KEY=VALUE (repeatable) appends any input line, for the bulk state fields and the other stage 5
keys. --weak-band W gives each fault its own viscous root: a band W km wide beneath it, below
--weak-top km and above --weak-bottom km, where the dislocation-creep prefactor is --weak-factor
times larger (the file
ic/disl_A, which the power law reads as a body field; log-linear cosine tapers of --weak-taper km at
the edges). Without one the flow beneath the faults is broad and the two roots merge.
--weak-factor-f2 F gives f2's band its own factor (default --weak-factor; 1 leaves f2 without a
band): a young second fault beside a mature first one.
--mantle-zone W adds a mantle shear zone W km wide beneath both bands (centred between the faults),
weak like them from --weak-bottom to --mantle-bottom and tapering into the asthenosphere below, so
that the plate motion beneath the roots stays localized instead of spreading through the mantle.
--mantle-visc F makes the rock below --mantle-visc-top km (taper 5 km above it) F times more viscous at the same strain rate: ex4's
law is wet feldspar at every depth, far weaker than olivine at the temperatures of the mantle. --weak-bottom takes the weak
bands down into it.
--moving-base W moves the bottom boundary with the plates instead of leaving it traction-free:
from -vL/2 to +vL/2 across a transition W km wide centred between the faults (--base-center), so
the base carries load beneath the far field (the faults must then be locked at depth).

--fading-base lets the faults end where the rock becomes weaker than friction instead of cutting them off at --lock-depth.
A fault that slips hundreds of metres right down to a locked node leaves a slip step one cell wide there, which the
operators cannot represent: slip overshoots and finer grids make it worse. With this option a and b
keep their 19.33-km values below that depth; the weak bands are fully weak from 16 km (tapering over the 3 km above), so
that creep takes over from slip gradually between about 17 and 22 km; the lock moves to 28 km, where nothing slips; and
the rock carries the initial stress (the file ic/GVxy, an initial viscous strain -s/mu that is uniform across the domain
and so in balance) instead of a separate prestress on the faults: friction at vL, or the unweakened rock's strength at
3e-17 1/s where that is less, below about 20 km (what is left after some 1e5 yr; a more stressed deep crust would
relax during the run and load the faults). The flow law then sees the stress the faults see; with a separate prestress
friction alone sees it, and drives a deep fault for ever.

Both faults start at steady sliding at vL. A smooth patch of fault (or f2, --trigger) near 8 km
depth starts at 1e-6 m/s, so the first event nucleates within hours, the same way in every run;
without it the first event grows out of round-off and its timing is arbitrary.

The grid is uniform with spacing --h0 within --band of each fault, each fault midway between two
rows, and grows geometrically (ratio --growth) toward the boundaries and between the faults.

Run from the repository root:
  python3 examples/two_faults/make_inputs.py [--d 20] [--f2 rs]
  ./source/main data/two_faults/rs_d20.in
  python3 tools/two_fault.py data/two_faults/rs_d20/
"""
import argparse, math, os
import numpy as np


def geometric_cells(D, h0, growth):
    """Cell sizes h0 r, h0 r^2, ... h0 r^n that add up to D exactly, with r close to growth."""
    if D <= 1.5*h0:
        return np.array([D])
    n = max(1, math.ceil(math.log(1 + D*(growth - 1)/(h0*growth))/math.log(growth)))
    while n > 1 and n*h0 > D:
        n -= 1
    total = lambda r: h0*n if abs(r - 1) < 1e-14 else h0*r*(r**n - 1)/(r - 1)
    lo, hi = 1.0, growth
    while total(hi) < D:
        hi *= 1.5
    for _ in range(200):
        mid = 0.5*(lo + hi)
        lo, hi = (mid, hi) if total(mid) < D else (lo, mid)
    r = 0.5*(lo + hi)
    cells = h0*r**np.arange(1, n + 1)
    return cells*(D/cells.sum())


def two_fault_grid(Ly, faults, h0, band, growth):
    """Grid rows in [0, Ly]: spacing h0 within band of each fault (each midway between two rows),
    geometric growth elsewhere. Faults closer than 2*band share one uniform band, so their
    separation must then be a multiple of h0 (h0 is adjusted down to make it one)."""
    ys = sorted(faults)
    m = max(1, int(round(band/h0)))
    # uniform bands: one per fault, or one shared by faults whose bands overlap
    groups = [[ys[0]]]
    for y in ys[1:]:
        if y - groups[-1][-1] < 2*m*h0:
            groups[-1].append(y)
        else:
            groups.append([y])
    for g in groups:  # (for two faults at most one shared band, so one h0 fits)
        if len(g) > 1:
            h0 = (g[-1] - g[0])/math.ceil((g[-1] - g[0])/h0 - 1e-9)
    rows = []
    edges = []
    for g in groups:
        lo, hi = g[0] - (m - 0.5)*h0, g[-1] + (m - 0.5)*h0
        n = int(round((hi - lo)/h0))
        rows += list(lo + h0*np.arange(n + 1))
        edges.append((lo, hi))
    if edges[0][0] <= 0 or edges[-1][1] >= Ly:
        raise SystemExit('the faults and their bands must lie inside (0, %g) km' % Ly)
    # growth toward the left and right boundaries
    c = geometric_cells(edges[0][0], h0, growth)
    rows += list(edges[0][0] - np.cumsum(c))
    c = geometric_cells(Ly - edges[-1][1], h0, growth)
    rows += list(edges[-1][1] + np.cumsum(c))
    # between bands: growth from both sides to the midpoint
    for (a0, a1), (b0, b1) in zip(edges[:-1], edges[1:]):
        c = geometric_cells(0.5*(b0 - a1), h0, growth)
        rows += list(a1 + np.cumsum(c)) + list(b0 - np.cumsum(c))
    y = np.unique(np.round(np.array(rows), 12))
    y[0], y[-1] = 0.0, Ly
    return y, h0


def write_vec(path, v):
    """PETSc binary Vec: classid 1211214, length, big-endian doubles."""
    with open(path, 'wb') as fh:
        np.array([1211214, v.size], dtype='>i4').tofile(fh)
        np.asarray(v, dtype='>f8').tofile(fh)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--d', type=float, default=20.0, help='fault separation (km)')
    p.add_argument('--Ly', type=float, default=200.0, help='domain width (km)')
    p.add_argument('--Nz', type=int, default=153, help='grid points in depth (elastic, Lz = 30 km)')
    p.add_argument('--rheology', choices=['elastic', 'powerlaw'], default='elastic', help='bulk rheology')
    p.add_argument('--Lz', type=float, default=60.0, help='depth of the power-law domain (km)')
    p.add_argument('--dz', type=float, default=0.2, help='power law: depth spacing down to --zfine (km)')
    p.add_argument('--zfine', type=float, default=25.0, help='power law: depth of the uniform part of the depth grid (km)')
    p.add_argument('--w', type=float, default=10.0, help='power law: width of the frictional heat source (m)')
    p.add_argument('--grainsize', action='store_true', help='power law: evolve the grain size (uncoupled)')
    p.add_argument('--h0', type=float, default=0.05, help='grid spacing near the faults (km)')
    p.add_argument('--band', type=float, default=4.0, help='half-width of the uniform band around each fault (km)')
    p.add_argument('--growth', type=float, default=1.05, help='spacing ratio of neighbouring cells outside the bands')
    p.add_argument('--f2', choices=['rs', 'vs', 'locked'], default='rs', help='friction of the second fault')
    p.add_argument('--sN2', type=float, default=50.0, help='effective normal stress of f2 (MPa)')
    p.add_argument('--single', action='store_true', help='only the first fault, on the same grid')
    p.add_argument('--trigger', choices=['fault', 'f2', 'none'], default='fault', help='fault with the nucleation patch')
    p.add_argument('--maxTime', type=float, default=3.0e10, help='final time (s); 3e10 s is about 950 years')
    p.add_argument('--stride1D', type=int, default=10, help='steps between 1D outputs (strideSeries is 1)')
    p.add_argument('--lock-depth', type=float, default=None, help='lock both faults below this depth (km)')
    p.add_argument('--fading-base', action='store_true', help='power law: faults that end where creep takes over, not at a cut (see above)')
    p.add_argument('--series-depth', type=float, default=None, help='depth of the root-strength probes in faultSeries.txt (km)')
    p.add_argument('--series-width', type=float, default=2.0, help='half-width of the probe average around each fault (km)')
    p.add_argument('--set', action='append', default=[], metavar='KEY=VALUE', help='append the input line "KEY = VALUE" (repeatable)')
    p.add_argument('--weak-band', type=float, default=None, help='power law: full width (km) of a weak creep band beneath each fault')
    p.add_argument('--weak-factor', type=float, default=1000.0, help='factor on the dislocation-creep prefactor in the band')
    p.add_argument('--weak-factor-f2', type=float, default=None, help='factor in the band beneath f2 (default --weak-factor; 1: no band)')
    p.add_argument('--weak-top', type=float, default=None, help='top of the band (km; default the lock depth, else 20)')
    p.add_argument('--weak-bottom', type=float, default=30.0, help='bottom of the band (km): deeper, the hot mantle is weak already and\n'
                   'a weaker band shortens the Maxwell time that caps the steps')
    p.add_argument('--weak-taper', type=float, default=0.5, help='width of the band edges (km)')
    p.add_argument('--band-wet-dry', type=float, default=None, metavar='R',
                   help='with --weak-band: the band law is the wet end-member (disl2_, ic/disl2_A) of a wet-dry mix whose\n'
                   'dry end-member (disl_, ic/disl_A) creeps R times slower at equal stress; for the water state')
    p.add_argument('--band-dp', type=float, default=None, metavar='W',
                   help='with --weak-band: pressure solution (ic/dp_c) carries the share W of the band\'s weakening at every\n'
                   'depth, at the stress at which the band creeps there when the two faults share vL (about 25 MPa at\n'
                   '21 km, 4 at 25 km) and the initial geotherm, dislocation creep the rest; for phase segregation')
    p.add_argument('--dp-sref', type=float, default=None, help='calibrate --band-dp at this one stress (MPa) instead. The stage 5\n'
                   'matrix used 2: pressure solution then carried 1%% of the creep at 21 km, 5%% at 23 and 24%% at 25 km')
    p.add_argument('--dp-grain', type=float, default=100.0, help='grain size of --band-dp, in the units its constants imply')
    p.add_argument('--mantle-zone', type=float, default=None, metavar='W',
                   help='with --weak-band: a mantle shear zone W km wide below the bands, centred between the faults\n'
                   '(--base-center), weakened like the bands from --weak-bottom to --mantle-bottom')
    p.add_argument('--mantle-bottom', type=float, default=40.0, help='bottom of the fully weak mantle zone (km)')
    p.add_argument('--mantle-taper', type=float, default=5.0, help='width of the mantle zone\'s sides and bottom edge (km)')
    p.add_argument('--mantle-visc', type=float, default=None, metavar='F',
                   help='with --weak-band: the deep rock is F times more viscous at the same strain rate (creep prefactor / F^n)')
    p.add_argument('--mantle-visc-top', type=float, default=38.0, help='depth below which --mantle-visc applies in full (km; taper 5 km above)')
    p.add_argument('--moving-base', type=float, default=None, metavar='W',
                   help='move the bottom boundary with the plates (momBal_bcB_qd = movingBase), from -vL/2 to +vL/2 across\n'
                   'a transition W km wide (holding 90%% of the change; 0: a step); needs --lock-depth')
    p.add_argument('--base-center', type=float, default=None, help='centre of that transition (km; default midway between the faults)')
    p.add_argument('--name', default=None, help='run name (default from the options)')
    p.add_argument('--out', default='data/two_faults', help='directory for inputs, initial conditions and output')
    args = p.parse_args()
    if args.fading_base:
        if args.rheology != 'powerlaw' or args.lock_depth is not None or args.weak_band is None:
            raise SystemExit('--fading-base needs --rheology powerlaw and --weak-band, and replaces --lock-depth')
        args.lock_depth = 28.0
        if args.weak_top is None: args.weak_top, args.weak_taper_top = 16.0, 3.0
        else: args.weak_taper_top = args.weak_taper
    else: args.weak_taper_top = args.weak_taper

    root = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
    name = args.name or ('single' if args.single else '%s_d%g' % (args.f2, args.d)) + ('_pl' if args.rheology == 'powerlaw' else '')
    Ly = args.Ly
    y1, y2 = 0.5*(Ly - args.d), 0.5*(Ly + args.d)
    y, h0 = two_fault_grid(Ly, [y1, y2], args.h0, args.band, args.growth)
    if args.rheology == 'elastic':
        Lz, Nz = 30.0, args.Nz
        z = np.linspace(0, Lz, Nz)
    else:  # uniform to zfine, then geometric growth to Lz
        Lz = args.Lz
        nf = int(round(args.zfine/args.dz))
        z = np.concatenate([args.dz*np.arange(nf + 1), args.zfine + np.cumsum(geometric_cells(Lz - args.zfine, args.dz, args.growth))])
        z[-1] = Lz
        Nz = z.size

    # friction and steady state at vL (examples/ex2.in, Fault::computePsiSS)
    aD, aV = [0, 11.0, 19.3333, 60], [0.0135, 0.0300, 0.0700, 0.2652]
    bD, bV = [0, 10, 11, 19.3333, 60], [0.0230, 0.0379, 0.0350, 0.0375, 0.0497]
    f0, v0, vL, V1 = 0.6, 1e-6, 1e-9, 1e-6
    eta = 0.5*np.sqrt(30.0*3.0)                 # radiation damping sqrt(mu*rho)/2 of an interior fault
    def steady(a, b, sN):
        psi = f0 - b*np.log(vL/v0)
        return psi, a*sN*np.arcsinh(vL/(2*v0)*np.exp(psi/a)) + eta*vL
    a = np.interp(z, aD, aV)
    b1 = np.interp(z, bD, bV)
    if args.fading_base:                        # constant below the deepest laboratory value, so that a slow deep fault stays strong
        a, b1 = np.where(z > aD[2], aV[2], a), np.where(z > bD[3], bV[3], b1)
        aD, aV, bD, bV = aD[:3] + [60], aV[:3] + [aV[2]], bD[:4] + [60], bV[:4] + [bV[3]]
    b2 = np.interp(z, aD, np.array(aV) - 0.004) if args.f2 == 'vs' else b1
    psi1, tau1 = steady(a, b1, 50.0)
    psi2, tau2 = steady(a, b2, args.sN2)
    w = np.exp(-((z - 8.0)/1.5)**2)             # trigger patch: V = vL (V1/vL)^w at the same stress
    if args.trigger == 'fault': psi1 = psi1 - a*w*np.log(V1/vL)
    if args.trigger == 'f2' and not args.single: psi2 = psi2 - a*w*np.log(V1/vL)

    d = os.path.join(args.out, name)
    os.makedirs(os.path.join(d, 'ic'), exist_ok=True)
    write_vec(os.path.join(d, 'ic', 'y'), np.repeat(y, Nz))  # body field, index iy*Nz + iz
    if args.rheology == 'powerlaw':
        write_vec(os.path.join(d, 'ic', 'z'), np.tile(z, y.size))
    write_vec(os.path.join(d, 'ic', 'psi'), psi1)
    if args.fading_base:                        # the rock carries the initial stress s(z)
        if args.sN2 != 50.0: raise SystemExit('--fading-base starts both faults and the rock at one stress: it needs --sN2 50')
        T0 = np.interp(z, [0, 50, 500], [283.15, 1488.15, 1623.15])
        s0 = (tau1**-4. + (3e-17/(1585*np.exp(-41570/T0)))**(-4/3.))**-0.25
        write_vec(os.path.join(d, 'ic', 'GVxy'), np.tile(-s0/30.0, y.size))  # sxy = mu (0 - gVxy): MPa / GPa = 1e-3 strain
        tau1, tau2 = 0*tau1, 0*tau2
    write_vec(os.path.join(d, 'ic', 'prestress'), tau1)
    base = [l for l in open(os.path.join(root, 'examples/ex2.in')).read().splitlines() if not l.startswith((
        'outputDir', 'inputDir', 'guessSteadyStateICs', 'computeSSMomBal', 'maxTime', 'stride1D', 'stride2D',
        'restartFromChkpt', 'momBal_bc', 'Ny =', 'Nz =', 'Ly =', 'Lz =', 'bCoordTrans', 'maxStepCount', 'strideChkpt'))]
    lines = base + [
        'Ny = %d' % y.size, 'Nz = %d' % Nz, 'Ly = %g' % Ly, 'Lz = %g' % Lz,
        'bCoordTrans = -1 # the grid comes from the file y in inputDir',
        'outputDir = %s/' % d, 'inputDir = %s/ic/' % d,
        'guessSteadyStateICs = 0 # interior faults take their initial state from files or keys',
        'computeSSMomBal = 0', 'maxTime = %g' % args.maxTime, 'maxStepCount = 1e8',
        'stride1D = %d' % args.stride1D, 'stride2D = 0', 'strideSeries = 1', 'strideChkpt = 500',
        'restartFromChkpt = 1 # continue from data in outputDir if a run stopped',
        'momBal_bcL_qd = remoteLoading # full domain: the left side moves at -vL/2',
        'momBal_bcR_qd = remoteLoading', 'momBal_bcT_qd = freeSurface', 'momBal_bcB_qd = freeSurface']
    if args.rheology == 'powerlaw':
        pl = [l for l in open(os.path.join(root, 'examples/ex4s.in')).read().splitlines() if l.startswith((
            'disl_', 'maxEffVisc', 'kVals', 'kDepths', 'cVals', 'cDepths', 'withViscShearHeating', 'withFrictionalHeating'))]
        lines = [l for l in lines if not l.startswith(('bulkDeformationType', 'timeIntegrator'))]
        lines += pl + [
            'bulkDeformationType = powerLaw', 'momentumBalanceType = quasidynamic', 'systemEvolutionType = transient',
            'TVals = [283.15 1488.15 1623.15] # (K) the geotherm of ex4 (its LAB at 50 km)', 'TDepths = [0 50 500]',
            'thermalCoupling = coupled', 'evolveTemperature = 1', 'heatEquationType = transient',
            'withRadioHeatGeneration = no', 'timeIntegrator = RK43_WBE',
            'wVals = [%g %g] # (m) frictional heat: a Gaussian of this width on each fault' % (args.w, args.w), 'wDepths = [0 500]',
            'bcLType_trans = Dirichlet # heat: the far left side like the right']
        if args.grainsize:
            lines += ['evolveGrainSize = 1', 'grainSizeEvCoupling = uncoupled # no grain-size-sensitive creep law yet',
                      'grainSizeEv_grainSizeEvType = transient',
                      'grainSizeEv_grainSizeVals = [1e-5 1e-5] # initial grain size', 'grainSizeEv_grainSizeDepths = [0 500]',
                      'grainSizeEv_AVals = [1e-16 1e-16] # quartz, Tokle & Hirth (2021)',
                      'grainSizeEv_ADepths = [0 500]', 'grainSizeEv_QRVals = [16100 16100]', 'grainSizeEv_QRDepths = [0 500]',
                      'grainSizeEv_pVals = [3 3]', 'grainSizeEv_pDepths = [0 500]',
                      'grainSizeEv_gammaVals = [1e-3 1e-3] # 1 J/m^2 (the unit is kJ/m^2)', 'grainSizeEv_gammaDepths = [0 500]', 'grainSizeEv_c = 3.14159',
                      'grainSizeEv_fVals = [0.015 0.015]', 'grainSizeEv_fDepths = [0 500]']
    if args.single:
        lines += ['interiorFaults = [fault]', 'fault_y = %.12g # (km)' % y1]
    else:
        write_vec(os.path.join(d, 'ic', 'f2_psi'), psi2)
        write_vec(os.path.join(d, 'ic', 'f2_prestress'), tau2)
        lines += ['interiorFaults = [fault f2]', 'fault_y = %.12g # (km)' % y1, 'f2_y = %.12g # (km)' % y2]
        if args.f2 == 'vs':
            lines += ['f2_bVals = [%s] # velocity strengthening: a - b = 0.004' % ' '.join('%.4f' % v for v in np.array(aV) - 0.004),
                      'f2_bDepths = [%s]' % ' '.join('%g' % v for v in aD)]
        if args.f2 == 'locked':
            lines += ['f2_lockedVals = [1 1] # f2 never slips', 'f2_lockedDepths = [0 60]',
                      'f2_stateLaw = constantState # and its state does not evolve']
        if args.sN2 != 50.0:
            lines += ['f2_sNVals = [%g %g] # (MPa)' % (args.sN2, args.sN2), 'f2_sNDepths = [0 60]']
    if args.fading_base:                        # the later aVals, ... replace those of ex2.in
        lines = [l for l in lines if not l.startswith(('aVals', 'aDepths', 'bVals', 'bDepths'))] + [
            '# friction constant below 19.33 km (--fading-base)', 'aVals = [%s]' % ' '.join('%.4f' % v for v in aV), 'aDepths = [%s]' % ' '.join('%g' % v for v in aD),
            'bVals = [%s]' % ' '.join('%.4f' % v for v in bV), 'bDepths = [%s]' % ' '.join('%g' % v for v in bD)]
    if args.lock_depth is not None:
        lines += ['lockedVals = [0 0 1 1] # the faults end at %g km: the plate motion beneath flows viscously' % args.lock_depth,
                  'lockedDepths = [0 %g %g 500]' % (args.lock_depth, args.lock_depth)]
    if args.moving_base is not None:
        if args.lock_depth is None: raise SystemExit('--moving-base needs --lock-depth: the base pins the faults where they meet it')
        yc = args.base_center if args.base_center is not None else (y1 if args.single else 0.5*(y1 + y2))
        lines = [l for l in lines if not l.startswith('momBal_bcB_qd')] + [
            'momBal_bcB_qd = movingBase # the base moves with the plates, -vL/2 to +vL/2 across the transition',
            'momBal_bcB_center = %.12g # (km)' % yc,
            'momBal_bcB_width = %g # (km) holds 90%% of the velocity change' % args.moving_base]
    if args.series_depth is not None:
        lines += ['seriesDepth = %g # (km) root-strength probes in faultSeries.txt' % args.series_depth, 'seriesWidth = %g # (km)' % args.series_width]
    if args.weak_band is not None:
        if args.rheology != 'powerlaw': raise SystemExit('--weak-band needs --rheology powerlaw')
        A0 = float([l for l in lines if l.startswith('disl_AVals')][0].split('[')[1].split()[0])
        top = args.weak_top if args.weak_top is not None else (args.lock_depth if args.lock_depth is not None else 20.0)
        T = args.weak_taper
        def ramp(x):  # 0 for x <= 0, 1 for x >= 1, cosine between
            x = np.clip(x, 0.0, 1.0); return 0.5*(1.0 - np.cos(np.pi*x))
        faults_y = [y1] if args.single else [y1, y2]
        F2 = args.weak_factor if args.weak_factor_f2 is None else args.weak_factor_f2
        facs = [args.weak_factor] if args.single else [args.weak_factor, F2]
        if min(facs) < 1: raise SystemExit('--weak-factor and --weak-factor-f2 must be at least 1')
        Tt = args.weak_taper_top
        mz = ramp((z - (top - Tt))/Tt)*ramp((args.weak_bottom + T - z)/T)
        # each fault's band F^m (m from 0 to 1 across the tapers), the larger where two meet; with equal factors
        # this is F^m of the largest m, bit for bit (F^m and m*mz increase with m)
        fm = np.max([F**(ramp((0.5*args.weak_band + T - np.abs(y - yk))/T)[:, None]*mz[None, :])
                     for yk, F in zip(faults_y, facs)], axis=0)
        if args.mantle_zone is not None:  # one zone below both bands: weak from where they end, tapering into the asthenosphere
            yc = args.base_center if args.base_center is not None else (y1 if args.single else 0.5*(y1 + y2))
            Tm = args.mantle_taper
            myz = ramp((0.5*args.mantle_zone + Tm - np.abs(y - yc))/Tm)
            mzz = ramp((z - (args.weak_bottom - T))/T)*ramp((args.mantle_bottom + Tm - z)/Tm)
            fm = np.maximum(fm, args.weak_factor**(myz[:, None]*mzz[None, :]))
        Aband = A0*fm  # index iy*Nz + iz
        if args.mantle_visc is not None:
            if args.band_dp is not None: raise SystemExit('--mantle-visc does not go with --band-dp, which calibrates the band against the unchanged law')
            n0 = float([l for l in lines if l.startswith('disl_nVals')][0].split('[')[1].split()[0])
            Aband = Aband*(args.mantle_visc**(-n0*ramp((z - (args.mantle_visc_top - 5.0))/5.0)))[None, :]
        if args.band_dp is not None:  # pressure solution takes the share W of the band's excess over A0 at (sref, T)
            W = args.band_dp
            if not 0 < W < 1: raise SystemExit('--band-dp needs 0 < W < 1')
            n0 = float([l for l in lines if l.startswith('disl_nVals')][0].split('[')[1].split()[0])
            QR0 = float([l for l in lines if l.startswith('disl_QRVals')][0].split('[')[1].split()[0])
            vals = lambda key: [float(v) for v in [l for l in lines if l.split(' ')[0] == key][0].split('[')[1].split(']')[0].split()]
            Tz = np.interp(z, vals('TDepths'), vals('TVals'))  # the initial geotherm
            Vs, R, dg, mg = 2.27e-5, 8.3144e-3, args.dp_grain, 3.0
            # the stress at which each band takes half of vL: vL/(2 W) = A exp(-Q/RT) s0^n on its axis
            s0 = args.dp_sref if args.dp_sref is not None else np.minimum((vL/(2e3*args.weak_band)/(Aband.max(axis=0)*np.exp(-QR0/Tz)))**(1/n0), 1e3)
            excess = 1e3*(Aband - A0)*s0**(n0 - 1)*np.exp(-QR0/Tz)[None, :]  # the band's extra inverse viscosity at s0
            k = 3*np.sqrt(3)*1e3*Vs/(R*Tz)
            per_c = 1e3*2*np.sqrt(3)*Vs*dg**-mg*(np.expm1(k*s0)/s0)  # pressure solution's inverse viscosity per unit c (B = D = 1)
            write_vec(os.path.join(d, 'ic', 'dp_c'), (W*excess/per_c[None, :]).ravel())
            Aband = Aband - W*(Aband - A0)
            lines += ['wDissPrecCreep = yes # pressure solution in the bands only (ic/dp_c), calibrated by --band-dp',
                      'dp_BVals = [1 1]', 'dp_BDepths = [0 500]', 'dp_DVals = [1 1]', 'dp_DDepths = [0 500]',
                      'dp_cVals = [0 0] # replaced by ic/dp_c', 'dp_cDepths = [0 500]', 'dp_VsVals = [%g %g] # (m^3/mol) quartz' % (Vs, Vs),
                      'dp_VsDepths = [0 500]', 'dp_mVals = [3 3]', 'dp_mDepths = [0 500]',
                      'grainSizeEv_grainSizeVals = [%g %g]' % (dg, dg), 'grainSizeEv_grainSizeDepths = [0 500]',
                      '# band: pressure solution carries %g of the band\'s weakening at %s and the initial geotherm'
                      % (W, '%g MPa' % args.dp_sref if args.dp_sref is not None else 'the band\'s own stress at each depth')]
        if args.band_wet_dry is not None:  # wet end-member: the band law; dry: R times slower at equal stress
            write_vec(os.path.join(d, 'ic', 'disl2_A'), Aband.ravel())
            write_vec(os.path.join(d, 'ic', 'disl_A'), (Aband/args.band_wet_dry).ravel())
            copy = [l for l in lines if l.split(' ')[0] in ('disl_AVals', 'disl_ADepths', 'disl_QRVals', 'disl_QRDepths', 'disl_nVals', 'disl_nDepths')]
            lines += ['wDislCreep2 = yes', 'wDislWetDry = yes # disl_ the dry, disl2_ the wet end-member, mixed by the water state']
            lines += [l.replace('disl_', 'disl2_', 1) for l in copy]
            lines.append('# band: wet law ic/disl2_A, dry ic/disl_A %g times slower at equal stress' % args.band_wet_dry)
        else:
            write_vec(os.path.join(d, 'ic', 'disl_A'), Aband.ravel())
        lines.append('# weak band: ic/disl_A is %s the prefactor within %g km of each fault from %g to %g km (tapers %g km%s)'
                     % ('%g x' % args.weak_factor if len(set(facs)) == 1 else '%g x (fault) and %g x (f2)' % tuple(facs),
                        0.5*args.weak_band, top, args.weak_bottom, T, '' if Tt == T else ', %g km at the top' % Tt))
        if args.mantle_zone is not None:
            lines.append('# mantle zone: the same factor within %g km of y = %g km from %g to %g km (sides and bottom taper %g km)'
                         % (0.5*args.mantle_zone, yc, args.weak_bottom, args.mantle_bottom, Tm))
        if args.mantle_visc is not None:
            lines.append('# mantle: %g times more viscous at the same strain rate below %g km (ic/disl_A; taper 5 km above)' % (args.mantle_visc, args.mantle_visc_top))
    elif args.mantle_visc is not None: raise SystemExit('--mantle-visc needs --weak-band')
    for kv in args.set:
        k, v = kv.split('=', 1)
        lines.append('%s = %s' % (k.strip(), v.strip()))
    open(os.path.join(args.out, name + '.in'), 'w').write('\n'.join(lines) + '\n')
    dy = np.diff(y)
    print('wrote %s.in: Ny = %d (spacing %.3g km at the faults, %.3g km at most), Nz = %d (Lz = %g km), faults at y = %g and %g km'
          % (os.path.join(args.out, name), y.size, h0, dy.max(), Nz, Lz, y1, y2))


if __name__ == '__main__':
    main()
