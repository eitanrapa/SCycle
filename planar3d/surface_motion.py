#!/usr/bin/env python3
"""Motion of the surface in a run of planar3d, with the Green's functions of slipsolve (https://github.com/eitanrapa/SlipSolve-Python).

  PYTHONPATH=SLIPSOLVE python3 planar3d/surface_motion.py RUN --points FILE --out OUT.npz [--tables TABLES.npz] [--patch 2.5] [--workers 4]

RUN has snapshots.bin (make_input.py --snapshots). FILE: x y (km, in the run's own coordinates), one point per line. OUT: t_yr, points, fault and rock (time, point, 3): displacement since the start in m along x, along
minus y where the run is turned over (attribute turned, --turned; right-handed with up), and up. fault: slip of the cells and of what goes on below and beyond them; rock: the flow of the blocks beyond the steady flow
that goes with that slip. --tables: the layered crust of these slipsolve tables (RemainderTables); without: a half-space with Poisson's ratio 0.25. What lies beyond the cells is computed in the half-space.
--turned: y of the run grows to the right of x seen from above, as for left-lateral faults (planar3d is right-lateral)."""
import argparse, os, sys, numpy as np
from concurrent.futures import ProcessPoolExecutor

def quads_to_mesh(quads):                                       # each quad: the ends of its top edge, those of its bottom edge in the same order (m), and the depths of the two (m)
    from slipsolve import FaultMesh
    nodes, tris = [], []
    for p, q, r, s, a, b in quads:
        i = len(nodes); nodes += [(*p, -a), (*q, -a), (*s, -b), (*r, -b)]; tris += [(i, i + 2, i + 1), (i, i + 3, i + 2)]
    n = np.array(nodes, float); return FaultMesh(n, np.array(tris), np.c_[np.hypot(n[:, 0] - n[0, 0], n[:, 1] - n[0, 1]), n[:, 2]])

_E = {}
def engine(tables):
    if tables not in _E:
        if tables: from slipsolve import LayeredTDE, RemainderTables; _E[tables] = LayeredTDE(RemainderTables.load(tables))
        else: from slipsolve import HalfSpaceTDE; _E[tables] = HalfSpaceTDE(.25)
    return _E[tables]

def slip_task(job):                                             # left-lateral slip of each quad at each time -> displacement (time, point, 3)
    quads, slip, xy, tables = job; m = quads_to_mesh(quads); G = engine(tables).displacement(m, xy[:, 0], xy[:, 1])[:, :, :m.n_elements]; G = G[:, :, ::2] + G[:, :, 1::2]; return np.einsum('pcq,tq->tpc', G, slip)

def half_box(x, y, d, xy, n=(4, 3, 3), nu=.25):                 # displacement at the surface of a half-space from unit moment density (Pa) in a box over the shear modulus: its six components, by Gauss points (for boxes at least as deep as they are far apart)
    g = [np.polynomial.legendre.leggauss(k) for k in n]; out = np.zeros((len(xy), 6, 3)); vol = (x[1] - x[0])*(y[1] - y[0])*(d[1] - d[0])
    for a, wa in zip(*g[0]):
        for b, wb in zip(*g[1]):
            for c, wc in zip(*g[2]):
                s = (.5*(x[0] + x[1]) + .5*a*(x[1] - x[0]), .5*(y[0] + y[1]) + .5*b*(y[1] - y[0]), .5*(d[0] + d[1]) + .5*c*(d[1] - d[0])); out += wa*wb*wc/8*vol*surface_moment(xy[:, 0] - s[0], xy[:, 1] - s[1], s[2], nu)
    return out

def surface_moment(X, Y, h, nu):                                # u at the surface from unit moments M_kl (N m) over mu at depth h: -dG_ik/dx_l of the source, G for a force below a free surface, by reciprocity from Boussinesq's and Cerruti's solutions; components xx yy zz xy xz yz
    def G(X, Y, h):                                             # surface displacement (east, north, up) from unit forces along x, y, up at depth h, times 4 pi mu
        R = np.sqrt(X*X + Y*Y + h*h); q = R + h; k = 1 - 2*nu; g = np.empty(X.shape + (3, 3))
        g[..., 0, 0] = 1/R + X*X/R**3 + k*(1/q - X*X/(R*q*q)) ; g[..., 1, 1] = 1/R + Y*Y/R**3 + k*(1/q - Y*Y/(R*q*q)); g[..., 0, 1] = g[..., 1, 0] = X*Y/R**3 - k*X*Y/(R*q*q)
        g[..., 2, 0] = X*h/R**3 - k*X/(R*q); g[..., 2, 1] = Y*h/R**3 - k*Y/(R*q)          # up from horizontal forces
        g[..., 0, 2] = X*h/R**3 + k*X/(R*q); g[..., 1, 2] = Y*h/R**3 + k*Y/(R*q)          # horizontal from an upward force
        g[..., 2, 2] = 2*(1 - nu)/R + h*h/R**3; return g
    e = 1e-3*np.sqrt(X*X + Y*Y + h*h).min(); dx = (G(X - e, Y, h) - G(X + e, Y, h))/(2*e); dy = (G(X, Y - e, h) - G(X, Y + e, h))/(2*e); dz = (G(X, Y, h - e) - G(X, Y, h + e))/(2*e)      # derivatives with the source's x, y and height
    D = (dx, dy, dz); c = lambda k, l: D[l][..., :, k]; return np.stack([c(0, 0), c(1, 1), c(2, 2), c(0, 1) + c(1, 0), c(0, 2) + c(2, 0), c(1, 2) + c(2, 1)], axis=1)/(4*np.pi)

def rock_task(job):                                             # boxes: x, y, depth ranges (m) and strain at each time (time, 6: xx yy zz xy xz yz, tensor, z up)
    boxes, xy, tables = job; total = 0
    for x, y, d, e in boxes:
        if tables:
            from slipsolve.heterogeneity import VoxelSource
            en = engine(tables); cuts = [d[0]] + [float(t) for t in en.tables.tops[1:] if d[0] + 1 < t < d[1] - 1] + [d[1]]
            for a, b in zip(cuts, cuts[1:]): v = VoxelSource(en, x, y, (a, b)); m = 2*v.mu*e; total = total + np.einsum('pkc,tk->tpc', v.displacement(xy[:, 0], xy[:, 1]), m)
        else: total = total + np.einsum('pkc,tk->tpc', half_box(x, y, d, xy), 2*e)
    return total

def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter); p.add_argument('run'); p.add_argument('--points', required=True); p.add_argument('--out', required=True); p.add_argument('--tables'); p.add_argument('--patch', type=float, default=2.5); p.add_argument('--workers', type=int, default=4); p.add_argument('--turned', action='store_true'); q = p.parse_args()
    K = dict(l.split(' = ') for l in open(q.run + '/run.in').read().splitlines() if ' = ' in l); fld = lambda f, n: np.fromfile(K['fields'] + '/%s_%s.f64' % (f, n)); names = K['faults'].split(); num = lambda f, k, d=0.: float(K.get('%s_%s' % (f, k), K.get(k, d))); xy = np.loadtxt(q.points, ndmin=2)[:, :2]*1e3; sgn = -1 if q.turned else 1; xy[:, 1] *= sgn
    w = np.fromfile(K['outputDir'] + '/snapshots.bin'); N, nE, nF = map(int, w[:3]); r = w[4:]; r = r[:len(r)//(1 + N + nE + nF)*(1 + N + nE + nF)].reshape(-1, 1 + N + nE + nF); t = r[:, 0]; slip, ext, flow = r[:, 1:1 + N], r[:, 1 + N:1 + N + nE], r[:, 1 + N + nE:]
    near, far = [], []; at = row = 0; rows = (nE - len(names))//2; left = 1. if q.turned else -1.                 # planar3d's slip is right-lateral in its own coordinates; turned over it is left-lateral
    for k, f in enumerate(names):
        nx, nz, dx = int(num(f, 'nx')), int(num(f, 'nz')), num(f, 'dx')*1e3; ze = fld(f, 'ze')*1e3; path = K['fields'] + '/%s_trace.f64' % f
        if os.path.exists(path): tr = np.fromfile(path).reshape(-1, 3)
        else: a = np.radians(num(f, 'strike')); s = (np.arange(nx) + .5 - .5*nx)*dx/1e3; tr = np.c_[num(f, 'x0') + s*np.cos(a), num(f, 'y0') + s*np.sin(a), np.full(nx, np.degrees(a))]
        c = tr[:, :2]*1e3; d = np.c_[np.cos(np.radians(tr[:, 2])), np.sin(np.radians(tr[:, 2]))]; edge = np.r_[[c[0] - .5*dx*d[0]], .5*(c[1:] + c[:-1]), [c[-1] + .5*dx*d[-1]]]; dip = np.radians(num(f, 'dip', 90)); sd, cd = (1., 0.) if num(f, 'dip', 90) == 90 else (np.sin(dip), np.cos(dip)); a = np.radians(tr[:, 2]); a = np.r_[a[0], .5*(a[1:] + a[:-1]), a[-1]]; right = np.c_[np.sin(a), -np.cos(a)]*cd; S = slip[:, at:at + nx*nz].reshape(-1, nz, nx)*left; at += nx*nz
        pt = lambda i, z, out=0.: tuple((edge[i] + z*right[i] + out*d[0 if i == 0 else -1])*[1, sgn])        # z down dip below edge i of the trace; out: along strike beyond an end
        g = max(1, int(round(q.patch*1e3/dx))); cols = list(range(0, nx, g)); cols = cols[:-1] if len(cols) > 1 and nx - cols[-1] < g/2 else cols; cols += [nx]; lev = [0]
        for i in range(1, nz + 1):
            if i == nz or ze[i] - ze[lev[-1]] >= max(1e3, .22*ze[i]) - 1: lev.append(i)
        h = np.diff(ze)
        for a, b in zip(lev, lev[1:]):
            for i, j in zip(cols, cols[1:]): near.append((pt(i, ze[a]), pt(j, ze[a]), pt(i, ze[b]), pt(j, ze[b]), ze[a]*sd, ze[b]*sd, (S[:, a:b, i:j].mean(2)*h[a:b]).sum(1)/h[a:b].sum()))
        joined = K.get(f + '_joined', ''); deep = ext[:, 2*rows + k]*left; steps = np.array([0, 8, 25, 70, 200, 600, 2000, 6000])*1e3; downs = np.array([ze[-1]*sd] + [z for z in (60e3, 150e3, 400e3, 1500e3, 6000e3) if z > ze[-1]*sd + 1e3]); G = max(1, int(round(20e3/dx))); C = list(range(0, nx, G)) + [nx]
        for a, b in zip(downs, downs[1:]):
            for i, j in zip(C, C[1:]): far.append((pt(i, ze[-1]), pt(j, ze[-1]))*2 + (a, b, deep))                       # below the cells straight down
        for side, (i, way) in enumerate(((0, -1), (nx, 1))):
            if joined in ('both', ('left', 'right')[side]): continue
            for a, b in zip(steps, steps[1:]):
                if side == 0: a, b = b, a                                                                                # along strike in the same order
                for A, B in zip(lev, lev[1:]): E = ext[:, side*rows + row + A:side*rows + row + B]*left; far.append((pt(i, ze[A], way*a), pt(i, ze[A], way*b), pt(i, ze[B], way*a), pt(i, ze[B], way*b), ze[A]*sd, ze[B]*sd, (E*h[A:B]).sum(1)/h[A:B].sum()))
                for A, B in zip(downs, downs[1:]): far.append((pt(i, ze[-1], way*a), pt(i, ze[-1], way*b))*2 + (A, B, deep))
        row += nz
    jobs = [(('slip'), ([v[:6] for v in part], np.array([v[6] for v in part]).T, xy, tab)) for quads, tab, m in ((near, q.tables, 160), (far, None, 160)) for part in (quads[i:i + m] for i in range(0, len(quads), m))]
    if nF:
        gx, gy, bx, by = int(num('', 'rock_nx', 0) or K['rock_nx']), int(K['rock_ny']), float(K['rock_dx'])*1e3, float(K['rock_dy'])*1e3; x0, y0 = float(K.get('rock_x0', 0))*1e3, float(K.get('rock_y0', 0))*1e3; rz = np.fromfile(K['fields'] + '/rock_ze.f64')*1e3; nb = gx*gy*(len(rz) - 1); e = flow.reshape(-1, 6, nb)/np.array([1, 1, 1, 2, 2, 2])[None, :, None]*np.array([1, 1, 1, sgn, 1, sgn])[None, :, None]; big = np.abs(e).max((0, 1)); vol = np.repeat(np.diff(rz), gx*gy); use = np.where(big*vol > 1e-4*(big*vol).max())[0]; boxes = []
        for b in use: j, i, k = b % gy, b//gy % gx, b//gy//gx; X = x0 + (i - .5*gx)*bx; Y = sorted((sgn*(y0 + (j - .5*gy)*by), sgn*(y0 + (j + 1 - .5*gy)*by))); boxes.append(((X, X + bx), tuple(Y), (rz[k], rz[k + 1]), e[:, :, b]))
        jobs += [('rock', (boxes[i:i + 60], xy, q.tables)) for i in range(0, len(boxes), 60)]
    fault, rock = np.zeros((len(t), len(xy), 3)), np.zeros((len(t), len(xy), 3)); print('%d times, %d points; %d patches, %d beyond, %d blocks that flow' % (len(t), len(xy), len(near), len(far), len(boxes) if nF else 0), flush=True)
    with ProcessPoolExecutor(q.workers) as pool:
        done = [(kind, pool.submit(slip_task if kind == 'slip' else rock_task, job)) for kind, job in jobs]
        for kind, d in done: (fault if kind == 'slip' else rock)[...] += d.result()
    np.savez(q.out, t_yr=t/3.15576e7, points_km=xy/1e3*[1, sgn], fault=fault, rock=rock, turned=q.turned); print('wrote', q.out)
if __name__ == '__main__': main()
