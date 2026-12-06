"""Electric charge versus energy in the initial state, and the capped
electric-charge rest-mass fix, on existing 3dMCGlauber string files.

Deposition as in ../2026-12-05-baryon-rest-mass/strings.py (MakeDensity eta
profiles, sigma_eta = 0.5, sigma_x = 0.4 fm, grid 0.2 fm x 0.2 fm x 0.1,
sources integrated over time).  Every source carries E and Pz, so a cell has
an invariant mass density M = sqrt(E^2 - Pz^2).  Charges Qe at (x, eta_s_Qe)
use the same Gaussians as the baryon number.

The rapidity of a charge is not in the string file; it is recovered from
eta_s_Qe with the linear map QCDString uses (y_Q = y_l + (eta_Q - eta_l)
(y_r - y_l) / (eta_r - eta_l)), which is exact for both
FSElectricQFluctStringBreaking values.

Variants (each one adds to the previous one):
  base : as the string files are deposited in MUSIC without rest masses:
         baryon and charge at the transverse position of their end (x_l, x_r).
  bfix : baryon rest mass (capped, mB, baryon moved onto its string), as in
         MakeDensity/MUSIC with baryon_rest_mass = mB.  Charges at their end.
  qon  : bfix, and the charges are moved onto their string (string centre
         line, x_perp; remnant rows have x_perp = x_l = x_r).  No energy moved.
  qfix : qon, and each charge Q takes up to |Q| mQ cosh(y_Q) from its own row
         after the baryons (remnant at its end, string centre, other remnant)
         and deposits it at the charge (the fix in MakeDensity).

Output: share of |Q| in cells with M < mQ |nQ| (all, string rows, remnant
rows), the same for B with mB, the mid-rapidity dE/deta change (paired),
and the share of charges whose own row cannot pay their rest mass.

usage: qfix.py mQ mB run_dir nev
"""
import sys, glob, os
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                '..', '2026-12-05-baryon-rest-mass'))
from strings import load, Grid, gauss_eta, C, SIG_ETA

C.update(Ql=25, Qr=26, etaQl=27, etaQr=28)
mQ, mB = float(sys.argv[1]), float(sys.argv[2])
files = sorted(glob.glob(sys.argv[3] + "/strings_event_*.dat"),
               key=lambda f: int(f.split('_')[-1].split('.')[0]))[:int(sys.argv[4])]
ETA = np.arange(-14, 14 + 1e-9, 0.02)


def shape(eta, el, er):
    sh = ((eta > el) & (eta < er)).astype(float)
    dr, dl = eta - er, el - eta
    sh += np.where((dr > 0) & (dr < 5 * SIG_ETA), np.exp(-dr**2 / (2 * SIG_ETA**2)), 0)
    sh += np.where((dl > 0) & (dl < 5 * SIG_ETA), np.exp(-dl**2 / (2 * SIG_ETA**2)), 0)
    return sh


def rap(eta, el, er, yl, yr):
    return np.where(eta <= el, yl, np.where(eta >= er, yr,
                    yl + (yr - yl) * (eta - el) / max(er - el, 1e-16)))


def y_of_eta(s, eta_q, side):
    el, er, yl, yr = s[C['etal']], s[C['etar']], s[C['ylf']], s[C['yrf']]
    if er - el < 1e-12:
        return yl if side == 'l' else yr
    y = yl + (eta_q - el) * (yr - yl) / (er - el)
    return min(max(y, min(yl, yr)), max(yl, yr))


class Centre:
    def __init__(self, s, E):
        self.x, self.y = s[C['x']], s[C['y']]
        self.a = (s[C['etal']], s[C['etar']], s[C['ylf']], s[C['yrf']])
        self.E = E
        sh = shape(ETA, *self.a[:2])
        self.norm = np.sum(sh * np.cosh(rap(ETA, *self.a))) * (ETA[1] - ETA[0])

    def profile(self, eta):
        sh = shape(eta, *self.a[:2])
        yy = rap(eta, *self.a)
        return self.E * sh * np.cosh(yy) / self.norm, self.E * sh * np.sinh(yy) / self.norm


class Point:
    def __init__(self, x, y, eta, yr, E=0., B=0., Q=0., kind='s'):
        self.x, self.y, self.eta, self.yr = x, y, eta, yr
        self.E, self.B, self.Q, self.kind = E, B, Q, kind

    def profile(self, eta):
        g = gauss_eta(eta, self.eta)
        return self.E * g, self.E * g * np.tanh(self.yr)


def rows_of(d, nstr, variant):
    rows = []
    for irow, s in enumerate(d):
        kind = 's' if irow < nstr else 'r'
        m = s[C['mass']]
        Ec = m * (np.cosh(s[C['yli']]) + np.cosh(s[C['yri']])
                  - np.cosh(s[C['ylf']]) - np.cosh(s[C['yrf']]))
        row = {'c': Centre(s, Ec) if Ec > 0 else None, 'r': {}, 'b': {}, 'q': {}}
        xc = (s[C['x']], s[C['y']])
        for side in 'lr':
            if s[C['rem' + side]] > 0:
                yy = s[C['y' + side + 'f']]
                row['r'][side] = Point(s[C['x' + side]], s[C['y' + side]],
                                       s[C['eta' + side]], yy,
                                       s[C['rem' + side]] * m * np.cosh(yy))
            xe = (s[C['x' + side]], s[C['y' + side]])
            B = s[C['B' + side]]
            if B != 0:
                pos = xc if variant != 'base' else xe
                row['b'][side] = Point(*pos, s[C['etaB' + side]],
                                       s[C['yB' + side]], B=B, kind=kind)
            Q = s[C['Q' + side]]
            if Q != 0:
                pos = xc if variant in ('qon', 'qfix') else xe
                eq = s[C['etaQ' + side]]
                row['q'][side] = Point(*pos, eq, y_of_eta(s, eq, side), Q=Q,
                                       kind=kind)
        rows.append(row)
    return rows


STAT = {'nQ': 0, 'shortQ': 0}


def take_own(rows, key, mass):
    """capped rest mass: each charge of type key takes up to |X| mass cosh y
    from its own row (remnant at its end, centre, other remnant)."""
    for r in rows:
        for side, p in r[key].items():
            X = p.B if key == 'b' else p.Q
            need = abs(X) * mass * np.cosh(p.yr)
            other = 'l' if side == 'r' else 'r'
            for src in (r['r'].get(side), r['c'], r['r'].get(other)):
                if src is None or need <= 0:
                    continue
                t = min(max(src.E, 0.), need)
                src.E -= t
                need -= t
                p.E += t
            if key == 'q':
                STAT['nQ'] += 1
                STAT['shortQ'] += need > 1e-12


def all_sources(r):
    s = list(r['r'].values()) + list(r['b'].values()) + list(r['q'].values())
    return s + ([r['c']] if r['c'] is not None else [])


def deposit(rows):
    g, gq = Grid(), Grid()           # g.B: baryon density, gq.B: net charge
    kinds = {k: Grid() for k in ('qs', 'qr', 'bs', 'br')}   # |charge| by row kind
    for r in rows:
        for x in all_sources(r):
            fE, fP = x.profile(g.eta)
            if x.E != 0:
                g.add(x.x, x.y, fE, fP)
            if isinstance(x, Point) and (x.B or x.Q):
                gg = gauss_eta(g.eta, x.eta)
                z = 0 * gg
                if x.B:
                    g.add(x.x, x.y, z, z, x.B * gg)
                    kinds['b' + x.kind].add(x.x, x.y, z, z, abs(x.B) * gg)
                if x.Q:
                    gq.add(x.x, x.y, z, z, x.Q * gg)
                    kinds['q' + x.kind].add(x.x, x.y, z, z, abs(x.Q) * gg)
    return g, gq, kinds


def shares(g, dens, mass, kinds):
    """share of |charge| of each row kind in cells with M < mass |n|."""
    M = np.sqrt(np.clip(g.E**2 - g.P**2, 0, None))
    n = np.abs(dens)
    bad = (n > 1e-12) & (M < mass * n * (1 - 1e-6))
    return [(np.sum(k.B[bad]), np.sum(k.B)) for k in kinds]


VARIANTS = ('base', 'bfix', 'qon', 'qfix')
acc = {v: dict(q=np.zeros((3, 2)), b=np.zeros((3, 2)), de=[])
       for v in VARIANTS}
for fn in files:
    h, d = load(fn)
    nstr = int(h['Nstrings'])
    for v in VARIANTS:
        rows = rows_of(d, nstr, v)
        E0 = sum(x.E for r in rows for x in all_sources(r))
        if v != 'base' and mB > 0:
            take_own(rows, 'b', mB)
        if v == 'qfix':
            take_own(rows, 'q', mQ)
        E1 = sum(x.E for r in rows for x in all_sources(r))
        assert abs(E1 - E0) < 1e-9 * E0, (E0, E1)
        g, gq, k = deposit(rows)
        sq = shares(g, gq.B, mQ, [k['qs'], k['qr']])
        sb = shares(g, g.B, mB if mB > 0 else 0.938, [k['bs'], k['br']])
        a = acc[v]
        a['q'][1:] += sq
        a['q'][0] += np.sum(sq, axis=0)
        a['b'][1:] += sb
        a['b'][0] += np.sum(sb, axis=0)
        a['de'].append(g.E.sum(axis=(0, 1)) * g.dx**2)

eta = Grid().eta
mid = np.abs(eta) < 0.5
name = sys.argv[3].rstrip('/').split('/')[-1]
base = np.array(acc['base']['de'])
print(f"== {name}: {len(files)} events, mQ = {mQ} GeV, mB = {mB} GeV")
for v, a in acc.items():
    fr = lambda x: x[0] / max(x[1], 1e-30)
    line = (f"  {v:5s}: |Q| with M < mQ|nQ|: {fr(a['q'][0]):.4f} (string {fr(a['q'][1]):.4f},"
            f" remnant {fr(a['q'][2]):.4f}); B with M < mB nB: {fr(a['b'][0]):.4f}"
            f" (string {fr(a['b'][1]):.4f}, remnant {fr(a['b'][2]):.4f})")
    if v != 'base':
        de = np.array(a['de'])
        diff = de[:, mid].mean(axis=1) - base[:, mid].mean(axis=1)
        line += (f"; dE/deta(|eta|<0.5) {diff.mean() / base[:, mid].mean() * 100:+.2f}"
                 f" +- {diff.std() / np.sqrt(len(diff)) / base[:, mid].mean() * 100:.2f}%")
    print(line)
print(f"  string-row share of |Q|: {acc['base']['q'][1][1] / acc['base']['q'][0][1]:.3f}")
print(f"  charges whose own row cannot pay |Q| mQ cosh(y_Q) (bfix taken first): "
      f"{STAT['shortQ'] / max(STAT['nQ'], 1):.4f} of {STAT['nQ']}")
