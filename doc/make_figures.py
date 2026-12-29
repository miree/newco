#!/usr/bin/env python3
# newco - simulation of nuclear collisions and Coulomb excitation
# Copyright (C) 2024-2026 Michael Reese
#
# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with this program.  If not, see <https://www.gnu.org/licenses/>.

"""Creates all figures of physics.md. Needs numpy, scipy, matplotlib and the compiled program ../newco"""
import math, os, subprocess, tempfile
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker
from matplotlib.patches import Circle, FancyArrowPatch, Ellipse
from scipy.special import kn, sph_harm_y, eval_legendre
from scipy.integrate import cumulative_trapezoid, solve_ivp

HERE  = os.path.dirname(os.path.abspath(__file__))
NEWCO = os.path.join(HERE, "..", "newco")
c, hbar, hc, ahc, u = 299.792458, 0.65821195, 197.32698, 1.43996442, 931.49406

# colors: first three slots are distinguishable for color blind readers
BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"
RED, INK, SOFT, GRID = "#ec4647", "#191919", "#666666", "#e4e4e4"
plt.rcParams.update({"font.size": 10, "font.family": "sans-serif", "axes.edgecolor": SOFT, "axes.labelcolor": INK, "xtick.color": SOFT,
    "ytick.color": SOFT, "text.color": INK, "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True, "grid.color": GRID,
    "grid.linewidth": 0.8, "lines.linewidth": 2, "axes.titlesize": 10.5, "axes.titlelocation": "left", "legend.frameon": False, "figure.dpi": 160})

# the example of the text: 80Kr on 197Au, first 2+ state of 80Kr
Ap, Zp, At, Zt, DE, ME = 80, 36, 197, 79, 0.6166, 61.8
E0, B0 = 156, 15

def newco(*args):
    command = [NEWCO, "-p", "80Kr", "-t", "197Au"] + [str(a) for a in args]
    return subprocess.run(command, capture_output=True, text=True, check=True).stdout
def parallel(f, values):
    with ThreadPoolExecutor(6) as pool: return list(pool.map(f, values))
def level(E=DE, me=ME, pole="E2", spin="2+"): return ["--level", "0:0+", "--level", f"{E}:{spin}", "--me", f"0:1:{pole}:{me}"]
def gamma(E): return 1+E/u
def beta(E):  return math.sqrt(1-1/gamma(E)**2)
def half_distance(E): return Zp*Zt*ahc/(u*Ap*At/(Ap+At)*beta(E)**2)

def save(fig, name):
    fig.savefig(os.path.join(HERE, "figures", name), bbox_inches="tight", facecolor="white")
    plt.close(fig)
def bare(ax):
    ax.set_aspect("equal"); ax.axis("off")
def arrow(ax, a, b, color=INK, lw=1.8, scale=13, **kw):
    ax.add_patch(FancyArrowPatch(a, b, arrowstyle="-|>", mutation_scale=scale, color=color, lw=lw, shrinkA=0, shrinkB=0, **kw))

def overview():
    fig, axes = plt.subplots(1, 4, figsize=(13, 3.2))
    for ax, title in zip(axes, ("1. Nuclei fly past each other", "2. The field deforms the nucleus", "3. The excited state is aligned", "4. A gamma ray is emitted")):
        bare(ax); ax.set_xlim(-1.6, 1.6); ax.set_ylim(-1.35, 1.25); ax.set_title(title, loc="center")
    ax = axes[0]
    x = np.linspace(-1.5, 1.5, 100)
    ax.plot(x, 0.42+0.16*np.sqrt(x**2+0.1)+0.16*x, color=ORANGE); arrow(ax, (1.3, 0.84), (1.52, 0.91), ORANGE)
    ax.add_patch(Circle((-0.95, 0.42), 0.2, color=ORANGE)); ax.add_patch(Circle((0, -0.5), 0.3, color=BLUE))
    ax.text(-0.95, 0.75, "projectile", ha="center", color=SOFT); ax.text(0, -1.05, "target", ha="center", color=SOFT)
    ax = axes[1]
    ax.add_patch(Ellipse((0, 0), 1.45, 1.0, facecolor="#fbd9c6", edgecolor=ORANGE, lw=2)); ax.add_patch(Circle((0, 0), 0.6, fill=False, ls="--", ec=SOFT))
    for s in (1, -1): arrow(ax, (0.76*s, 0), (1.15*s, 0)); arrow(ax, (0, 0.95*s), (0, 0.56*s))
    ax.text(0, -1.33, "squeezed towards the partner", ha="center", color=SOFT)
    ax = axes[2]
    for i, m in enumerate((-2, -1, 0, 1, 2)):
        X = -1.2+0.6*i; h = (0.95, 0.05, 0.02, 0.05, 0.95)[i]
        ax.plot([X-0.2, X+0.2], [-0.7, -0.7], color=INK, lw=1.5); ax.bar(X, h, 0.3, bottom=-0.68, color=ORANGE)
        ax.text(X, -0.98, f"{m:+d}" if m else "0", ha="center", color=SOFT)
    ax.text(0, -1.33, "population of substates M", ha="center", color=SOFT)
    ax = axes[3]
    t = np.linspace(0, 2*np.pi, 300); r = 0.85*(1-np.cos(t)**4)
    ax.fill(r*np.cos(t), r*np.sin(t), color="#fbd9c6", ec=ORANGE, lw=2); ax.add_patch(Circle((0, 0), 0.1, color=ORANGE, zorder=3))
    arrow(ax, (-1.5, 0), (1.5, 0), SOFT, 1.2); ax.text(1.5, -0.25, "beam", ha="right", color=SOFT)
    ax.text(0, -1.33, "some directions are preferred", ha="center", color=SOFT)
    save(fig, "overview.png")

def retardation():
    with tempfile.TemporaryDirectory() as d:
        f = os.path.join(d, "t")
        newco("-E", E0, "-b", B0, "--frame", "cm", "--mode", "relativistic", "--timeframe", 1000, "--trajectory", f, *level())
        T = np.loadtxt(f)
    # velocities in the center of mass system. Speed changes by about 1%, this is not visible here
    g, be = gamma(E0), beta(E0)
    bc = g*Ap*be/(g*Ap+At); bp = (be-bc)/(1-be*bc)
    s = np.concatenate([[0], np.cumsum(np.hypot(np.diff(T[:, 0]), np.diff(T[:, 1])))])
    ct = s/bp; ct -= np.interp(0, T[:, 0], ct)
    P = lambda t: np.array([np.interp(t, ct, T[:, 0]), np.interp(t, ct, T[:, 1])])
    Q = lambda t: np.array([np.interp(t, ct, T[:, 2]), np.interp(t, ct, T[:, 3])])
    now = 4.0
    lo, hi = -200.0, now
    for _ in range(60): # light from the target at the time tr reaches the projectile now
        tr = (lo+hi)/2
        if now-tr > np.hypot(*(P(now)-Q(tr))): lo = tr
        else: hi = tr
    fig, ax = plt.subplots(figsize=(7.2, 4.6)); bare(ax)
    m = abs(ct) < 200
    ax.plot(T[m, 0], T[m, 1], color=ORANGE); ax.plot(T[m, 2], T[m, 3], color=BLUE)
    p, q, old = P(now), Q(now), Q(tr)
    ax.add_patch(Circle(old, now-tr, fill=False, ls="--", ec=SOFT, lw=1.3))
    ax.add_patch(Circle(q, 5.4, color=BLUE, alpha=0.85)); ax.add_patch(Circle(old, 5.4, fill=False, ec=BLUE, lw=1.8)); ax.add_patch(Circle(p, 4.4, color=ORANGE, alpha=0.9))
    arrow(ax, p, old, INK, 2)
    ax.set_xlim(-24, 34); ax.set_ylim(-31, 17)
    arrow(ax, (27, P(35)[1]), (31, P(41)[1]), ORANGE); arrow(ax, (-18, Q(38)[1]), (-21, Q(44)[1]), BLUE)
    ax.text(p[0], p[1]+5.4, "projectile, now", ha="center"); ax.text(q[0]-1, q[1]-5.8, "target, now", ha="center", va="top")
    ax.annotate("target as the projectile\nfeels it: at the retarded time", (old[0]+4.6, old[1]-2.8), (old[0]+17, old[1]-9), va="center", arrowprops=dict(arrowstyle="-", color=SOFT, lw=1))
    ax.text(old[0], old[1]-(now-tr)-0.7, "a light signal from the retarded position has reached this circle now", ha="center", va="top", color=SOFT)
    save(fig, "retardation.png")

def scattering_angle():
    data = np.array([[float(x) for x in l.split()] for l in newco("-E", 1, "--Emax", 3000, "-b", B0, "--steps", 40, "--compare").splitlines() if not l.startswith("#")])
    header = newco("-E", 1, "--Emax", 3000, "-b", B0, "--steps", 6, "--compare").splitlines()[0].split()
    col = {h.split(":")[1]: i for i, h in enumerate(h for h in header if ":" in h)}
    E, rel, cl = data[:, 0], data[:, col["theta_cm_relativistic"]], data[:, col["theta_cm_classical"]]
    straight = []
    for e in E: # momentum transfer on a straight line divided by the momentum in the center of mass system
        g, be = gamma(e), beta(e); M = math.sqrt(Ap**2+At**2+2*g*Ap*At)
        straight.append(2*Zp*Zt*ahc/((B0+math.pi/2*half_distance(e)/g)*be) / (g*be*Ap*At/M*u))
    fig, ax = plt.subplots(figsize=(6.8, 3.5))
    ax.axhline(0, color=SOFT, lw=1.2)
    ax.semilogx(E, 100*(cl/rel-1), color=BLUE); ax.semilogx(E, 100*(np.array(straight)/rel-1), color=ORANGE)
    ax.set_ylim(-25, 45); ax.set_xlabel("beam energy [MeV/u]"); ax.set_ylabel("difference to newco [%]"); ax.set_title("Error of the scattering angle, $^{80}$Kr on $^{197}$Au, b = 15 fm (cm system)")
    ax.text(200, 32, "classical", ha="right"); ax.text(14, -14, "straight line", ha="right"); ax.set_xlim(1, 3000)
    save(fig, "scattering_angle.png")
    i = lambda e: np.argmin(abs(E-e))
    print("scattering angle, errors [%] at E, classical, straight:", [(round(E[i(e)]), round(100*(cl/rel-1)[i(e)], 1), round(100*(straight/rel-1)[i(e)], 1)) for e in (10, 50, 156, 1000)])

def field():
    fig, axes = plt.subplots(1, 3, figsize=(11, 3.3), gridspec_kw={"width_ratios": [1, 1, 1.55]})
    for ax, be, title in ((axes[0], 0, "charge at rest"), (axes[1], 0.9, "charge with v = 0.9 c")):
        bare(ax); ax.set_xlim(-1.25, 1.25); ax.set_ylim(-1.25, 1.35); ax.set_title(title, loc="center")
        g = 1/math.sqrt(1-be**2)
        for phi0 in np.arange(24)*2*np.pi/24+np.pi/24: # field lines of a moving charge: angles are contracted
            phi = math.atan2(g*math.sin(phi0), math.cos(phi0))
            arrow(ax, (0.1*math.cos(phi), 0.1*math.sin(phi)), (1.1*math.cos(phi), 1.1*math.sin(phi)), BLUE, 1.2, 8)
        ax.add_patch(Circle((0, 0), 0.12, color=BLUE, zorder=3))
    arrow(axes[1], (-0.35, 1.28), (0.35, 1.28), INK); 
    ax = axes[2]
    g, be = gamma(E0), beta(E0); b = B0+math.pi/2*half_distance(E0)/g
    t = np.linspace(-0.35, 0.35, 500); r3 = (b*b+(g*be*c*t)**2)**1.5
    k = Zt*ahc*g
    ax.plot(t, k*b/r3, color=BLUE); ax.plot(t, k*b*be/r3, color=AQUA); ax.plot(t, -k*be*c*t/r3, color=ORANGE)
    ax.set_xlabel("proper time of the nucleus [zs]"); ax.set_ylabel("field [MV/fm]"); ax.set_title("What the $^{80}$Kr nucleus feels, 156 MeV/u, b = 15 fm")
    ax.text(0.045, 0.52, "E, away from the partner"); ax.text(0.092, 0.225, "B, normal to the plane"); ax.text(-0.345, 0.225, "E, along\nthe beam")
    save(fig, "field.png")
    print("maximum field %.3f MV/fm, B %.2e T, duration b/(gamma v) %.4f zs"%(k/b**2, k/b**2*be*1e21/2.99792458e8, b/(g*be*c)))

def multipoles():
    fig, axes = plt.subplots(1, 3, figsize=(10.5, 3.7))
    names = ("dipole (E1): push", "quadrupole (E2): squeeze and stretch", "octupole (E3): pear shape")
    x = np.linspace(-1, 1, 201); X, Y = np.meshgrid(x, x); R = np.hypot(X, Y); C = np.where(R > 0, Y/np.where(R > 0, R, 1), 0)
    from matplotlib.colors import LinearSegmentedColormap
    cmap = LinearSegmentedColormap.from_list("d", ["#257de0", "#efefef", "#ec4647"])
    for ax, l, name in zip(axes, (1, 2, 3), names):
        bare(ax); ax.set_xlim(-1.6, 1.6); ax.set_ylim(-1.5, 1.5); ax.set_title(name, loc="center")
        # potential of a positive charge far below: sum over l of (-1)^l r^l P_l(cos)/d^(l+1). The field is minus its gradient
        sign = -(-1)**l
        t = np.linspace(0, 2*np.pi, 721); f = sign*eval_legendre(l, np.cos(t))
        for i in range(len(t)-1): ax.plot(1.0*np.sin(t[i:i+2]), 1.0*np.cos(t[i:i+2]), color=cmap(0.5+0.5*f[i]), lw=9, solid_capstyle="butt")
        for tt in np.arange(16)*np.pi/8:
            s, co = math.sin(tt), math.cos(tt); h = 1e-5
            pot = lambda a, b_: math.hypot(a, b_)**l*eval_legendre(l, b_/math.hypot(a, b_))
            ex, ey = (pot(s+h, co)-pot(s-h, co))/(2*h), (pot(s, co+h)-pot(s, co-h))/(2*h)
            n = 0.38/l*sign; arrow(ax, (1.0*s, 1.0*co), (1.0*s+n*ex, 1.0*co+n*ey), INK, 1.3, 9, zorder=5)
        ax.add_patch(Circle((0, 0), 0.42, facecolor="#fbd9c6", ec=ORANGE, lw=1.5)); ax.text(0, 0, "nucleus", ha="center", va="center", fontsize=8)
    fig.text(0.5, 0.07, "arrows: force on positive charge      color on the sphere: radial field component, red = outwards, blue = inwards      the collision partner is far below", ha="center", color=SOFT, fontsize=9)
    save(fig, "multipoles.png")

def sphere_points():
    """the points of the numerical integration for E2, see multipole.d"""
    lmax = 2; x, w = np.polynomial.legendre.leggauss(lmax+2); n = 2*lmax+4
    az, el = math.radians(38), math.radians(22) # view direction: beam points to the right and towards the viewer
    eye   = np.array([math.sin(az)*math.cos(el), -math.cos(az)*math.cos(el), math.sin(el)]); right = np.array([math.cos(az), math.sin(az), 0]); up = np.cross(right, eye)
    flat  = lambda p: (right@p, up@p)
    point = lambda ct, phi: np.array([ct, math.sqrt(1-ct*ct)*math.cos(phi), math.sqrt(1-ct*ct)*math.sin(phi)]) # first axis: beam
    fig, ax = plt.subplots(figsize=(6.6, 4.6)); bare(ax); ax.set_xlim(-1.75, 1.9); ax.set_ylim(-1.2, 1.3)
    ax.add_patch(Circle((0, 0), 1, facecolor="#f6f6f6", ec=SOFT, lw=1.2, zorder=0))
    axis = lambda t: flat(np.array([t, 0, 0]))
    ax.plot(*zip(axis(-2), axis(-1)), color=SOFT, lw=1.2, zorder=-1); ax.plot(*zip(axis(-1), axis(1)), color=SOFT, lw=1, ls=":", zorder=1)
    arrow(ax, axis(1), axis(2), SOFT, 1.2, zorder=5); ax.text(axis(2)[0]+0.05, axis(2)[1], "beam", va="center", color=SOFT)
    for ct, weight in zip(x, w):
        color = BLUE if abs(ct) < 0.5 else ORANGE
        ring = [point(ct, t) for t in np.linspace(0, 2*np.pi, 361)]
        for side in (True, False):
            xy = np.array([flat(q) if (eye@q >= 0) == side else (np.nan, np.nan) for q in ring]); ax.plot(xy[:, 0], xy[:, 1], color=color, lw=1.4, ls="-" if side else ":", alpha=1 if side else 0.7)
        for j in range(n):
            q = point(ct, 2*np.pi*(j+0.5)/n); visible = eye@q >= 0
            ax.scatter(*flat(q), s=130*weight, color=color if visible else "white", edgecolor=color, lw=1.3, zorder=4 if visible else 3)
        key = (lambda a: a[1]) if abs(ct) < 0.5 else (lambda a: a[0]*np.sign(ct)) # label at the top or at the side
        top = max((flat(q) for q in ring), key=key); norm = math.hypot(*top)
        ax.text(top[0]+0.15*top[0]/norm, top[1]+0.13*top[1]/norm, f"{math.degrees(math.acos(ct)):.0f}°", ha="center", va="center")
    save(fig, "sphere_points.png")
    print("rings", np.degrees(np.arccos(x)).round(1), "weights", w.round(4))

def magnetic():
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 3.9), gridspec_kw={"width_ratios": [1, 1.35]})
    ax = axes[0]; bare(ax); ax.set_xlim(-1.7, 1.7); ax.set_ylim(-1.6, 1.5); ax.set_title("Seen from the nucleus, the partner is a current", loc="center")
    arrow(ax, (-1.5, -1), (1.5, -1), BLUE, 2); ax.add_patch(Circle((-0.2, -1), 0.22, color=BLUE, zorder=3)); ax.text(-0.2, -1.5, "passing charge", ha="center", color=SOFT)
    for X in (-1.2, -0.6, 0, 0.6, 1.2):
        for Y in (-0.35, 0.35, 1.05):
            if X == 0 and Y == 0.35: continue
            ax.add_patch(Circle((X, Y), 0.09, fill=False, ec=AQUA, lw=1.6)); ax.plot(X, Y, ".", color=AQUA, ms=4)
    ax.add_patch(Circle((0, 0.35), 0.3, facecolor="#fbd9c6", ec=ORANGE, lw=2)); arrow(ax, (-0.32, 0.12), (0.34, 0.6), INK, 2)
    ax.text(0.40, 0.62, r"$\mu$", fontsize=13); ax.text(1.65, 1.36, "B points out of the plane", ha="right", color=SOFT)
    ax = axes[1]
    E = np.geomspace(5, 5000, 25)
    def P(args): e, pole, me, spin = args; return level_probability(newco("-E", e, "-b", B0, "--mode", "relativistic", *level(1, me, pole, spin)))
    for pole, me, spin, color, label, y in (("E2", 50, "2+", BLUE, "E2, 50 e fm$^2$", 1.7), ("M1", 1, "1+", AQUA, r"M1, 1 $\mu_N$", 0.45)):
        p = np.array(parallel(P, [(e, pole, me, spin) for e in E]))
        ax.loglog(E, p, color=color); ax.text(700, p[np.argmin(abs(E-700))]*y, label)
        print(pole, "at 5, 156, 5000 MeV/u:", p[0], np.exp(np.interp(math.log(156), np.log(E), np.log(p))), p[-1])
        if pole == "E2": e2 = p
        else: print("E2/M1", dict(zip(E.round(), (e2/p).round(-1))))
    ax.set_xlabel("beam energy [MeV/u]"); ax.set_ylabel("excitation probability"); ax.set_title("Electric and magnetic excitation, 1 MeV level, b = 15 fm")
    save(fig, "magnetic.png")

def level_probability(output, l=1):
    for line in output.splitlines():
        w = line.split()
        if len(w) >= 4 and w[0] == str(l) and "+" not in w[0]: return float(w[3])

def straight_line_amplitudes(E, b, dE, me, s):
    """first order amplitudes a_M(t) for 0+ -> 2+ on a straight line, from the radial electric field on a small sphere (as in newco)"""
    g, be = gamma(E), beta(E); v = be*c; r = 0.05
    x, w = np.polynomial.legendre.leggauss(6); phi = 2*np.pi*(np.arange(12)+0.5)/12
    t = b/(g*v)*np.sinh(s); result = {}
    for M in (0, 1, 2):
        S = np.zeros(len(t), complex)
        for ct, wt in zip(x, w):
            for p in phi:
                n = (math.sqrt(1-ct*ct)*math.cos(p), math.sqrt(1-ct*ct)*math.sin(p), ct)
                R = (r*n[0]-b, r*n[1], r*n[2]-v*t); D = (R[0]**2+R[1]**2+(g*R[2])**2)**1.5
                Er = g*(R[0]*n[0]+R[1]*n[1]+R[2]*n[2])/D
                S += -wt*2*np.pi/12/(2*r)*Er*np.conj(sph_harm_y(2, M, math.acos(ct), p))
        f = S*np.exp(1j*dE/hbar*t)*b/(g*v)*np.cosh(s)*Zt*ahc/hbar*me/math.sqrt(5)
        result[M] = cumulative_trapezoid(f, s, initial=0)
    return t, result

def time_evolution():
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 3.6)); s = np.linspace(-7, 7, 4001); b = B0+math.pi/2*half_distance(E0)/gamma(E0)
    ax = axes[0]
    for dE, color, label, xy in ((DE, BLUE, "0.6 MeV: stays excited", (0.17, 5.05)), (25, ORANGE, "25 MeV: swings back", (0.17, 1.9))):
        t, a = straight_line_amplitudes(E0, b, dE, ME, s); P = abs(a[0])**2+2*abs(a[1])**2+2*abs(a[2])**2
        ax.plot(t, 100*P, color=color); ax.text(*xy, label); print("time evolution", dE, "final P", P[-1], "maximum", P.max())
    ax.set_xlim(-0.5, 0.7); ax.set_xlabel("proper time of the nucleus [zs]"); ax.set_ylabel("probability of the 2$^+$ state [%]"); ax.set_title("During the collision at 156 MeV/u")
    ax = axes[1]; dE = np.geomspace(0.1, 100, 28)
    for E, color, y in ((10, BLUE, 0), (156, ORANGE, 0), (1000, AQUA, 0)):
        p = np.array(parallel(lambda d: level_probability(newco("-E", E, "-b", B0, "--mode", "relativistic", *level(d, 10))), dE))
        ax.semilogx(dE, p/p[0], color=color); i = np.argmin(abs(p/p[0]-0.5)); print(E, "half at", round(float(np.exp(np.interp(-0.5, -p/p[0], np.log(dE)))), 2), "MeV")
        x = float(np.exp(np.interp(-0.5, -p/p[0], np.log(dE)))); ax.text(*((x*0.93, 0.35) if E < 1000 else (16, 1.39)), f"{E} MeV/u", ha="right")
    ax.set_xlabel("energy of the level [MeV]"); ax.set_ylabel("probability relative to 0.1 MeV"); ax.set_title("After the collision: only fast enough kicks excite"); ax.set_ylim(0, None)
    save(fig, "time_evolution.png")

def winther_alder(E, b):
    g, be = gamma(E), beta(E); x = 1/be; k = DE/hc; b += math.pi/2*half_distance(E)/g
    G2 = (4*math.pi/25*x*x*(x*x-1), 4*math.pi/150*(2*x*x-1)**2, 4*math.pi/150*x*x*(x*x-1))
    return [(Zt*ahc/hc/(be*g))**2*k**4*G2[M]*kn(M, k*b/(g*be))**2*ME**2 for M in range(3)]

def coulex_type(E, b):
    """Coupled channels 0+ -> 2+ as in COULEX or GOSIA: analytic Rutherford trajectory, Coulomb field of a point charge, v = sqrt(2E/m).
    Independent of newco. Symmetrization (approximate correction for the energy loss) is not included. Returns the probabilities [sum, M=0, M=1, M=2]"""
    be = math.sqrt(2*E/u); a = Zp*Zt*ahc/(u*Ap*At/(Ap+At)*be**2); ecc = math.sqrt(1+(b/a)**2); M = np.arange(-2, 3)
    ez = (-1/ecc, math.sqrt(1-1/ecc**2)); ex = (-ez[1], ez[0]) # beam direction and x-axis relative to the axes of the hyperbola
    def rhs(w, y):
        r, time, dtime = a*(ecc*math.cosh(w)+1), a/(be*c)*(ecc*math.sinh(w)+w), a/(be*c)*(ecc*math.cosh(w)+1)
        X, Y = a*(math.cosh(w)+ecc), a*math.sqrt(ecc**2-1)*math.sinh(w) # target relative to projectile is -(X,Y)
        theta, phi = math.acos(-(X*ez[0]+Y*ez[1])/r), 0 if X*ex[0]+Y*ex[1] <= 0 else math.pi
        S = 4*math.pi*Zt/5*np.conj(sph_harm_y(2, M, theta, phi))/r**3
        Q = -1j*ahc/hbar*ME/math.sqrt(5)*S*np.exp(1j*DE/hbar*time)*dtime
        return np.concatenate([[-(np.conj(Q)*y[1:]).sum()], Q*y[0]])
    P = abs(solve_ivp(rhs, (-10, 10), np.array([1, 0, 0, 0, 0, 0], complex), method="DOP853", rtol=1e-10, atol=1e-12).y[:, -1])**2
    return [P[1:].sum(), P[3], P[4], P[5]]

def substates():
    b = 20
    def P(e): # sum, M = 0,1,2
        out = newco("-E", e, "-b", b, "--mode", "relativistic", "--substates", *level())
        return [level_probability(out)] + [float(l.split()[1]) for l in out.splitlines()[-3:]]
    def straight(e): p = winther_alder(e, b); return [p[0]+2*p[1]+2*p[2]] + p
    E, Es, Ec = np.geomspace(1, 3000, 60), np.geomspace(5, 3000, 40), np.geomspace(1, 500, 16)
    r, rs, rc = (np.array(parallel(P, x)) for x in (E, Es, Ec))
    w, n = np.array([straight(e) for e in Es]), np.array([coulex_type(e, b) for e in Ec])
    fig, axes = plt.subplots(2, 1, figsize=(7.4, 7.6), sharex=True, gridspec_kw={"height_ratios": [2.1, 1], "hspace": 0.16})
    ax = axes[0]; dash = (0, (3, 2)); circle = dict(marker="o", mfc="white", ms=5.5, mew=1.4, clip_on=False, zorder=4)
    for i, color, label in ((0, INK, "sum"), (3, BLUE, "M = ±2"), (2, ORANGE, "M = ±1"), (1, AQUA, "M = 0")):
        ax.loglog(E, r[:, i], color=color); ax.loglog(Es, w[:, i], color=color, lw=1.5, ls=dash); ax.loglog(Ec, n[:, i], ls="", color=color, **circle)
        ax.text(3700, r[-1, i]*(1.5 if i == 0 else 0.8 if i == 3 else 1), label, va="center")
    ax.plot([], [], ls="", color=SOFT, label="COULEX type: Rutherford orbit, non-relativistic", **circle); ax.plot([], [], color=SOFT, label="newco, relativistic")
    ax.plot([], [], color=SOFT, lw=1.5, ls=dash, label="Winther-Alder: straight line, first order"); ax.legend(loc="lower left", bbox_to_anchor=(0.08, 0))
    ax.set_ylim(1e-9, 1); ax.set_ylabel("probability (sum, and per substate)"); ax.set_title("2$^+$ state of $^{80}$Kr and its substates (z-axis along the beam), b = 20 fm")
    ax = axes[1]; ax.axhline(0, color=SOFT, lw=1.2); dn, dw = 100*(n[:, 0]/rc[:, 0]-1), 100*(w[:, 0]/rs[:, 0]-1)
    ax.semilogx(Ec, dn, color=INK, lw=1.2, **circle); ax.semilogx(Es, dw, color=INK, lw=1.5, ls=dash)
    ax.set_ylim(-55, 15); ax.set_xlim(0.9, 3000); ax.set_xlabel("beam energy [MeV/u]"); ax.set_ylabel("difference of the sum [%]"); ax.set_title("Difference to newco")
    ax.text(1.05, -9, "COULEX type"); ax.text(17, -32, "Winther-Alder")
    ax.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda x, _: f"{x:g}"))
    save(fig, "substates.png")
    for x, q, ref, d in ((Ec, n, rc, dn), (Es[::4], w[::4], rs[::4], dw[::4])):
        for k in range(len(x)): print("%7.1f MeV/u: difference %.2f%%, ratio for M=0,1,2 %s"%(x[k], d[k], (q[k, 1:]/ref[k, 1:]).round(3)))

def cross_section():
    out = newco("-E", E0, "-b", 9, "--bmax", 100, "--steps", 60, "--mode", "relativistic", "--absorption", "trhorho", *level()).splitlines()
    d = np.array([[float(x) for x in l.split()] for l in out if not l.startswith("#")])
    b, theta, T, P = d[:, 2], np.degrees(d[:, 5]), d[:, 7], d[:, 8]
    fig, axes = plt.subplots(2, 1, figsize=(6.8, 5.2), sharex=True, gridspec_kw={"hspace": 0.28, "height_ratios": [1, 1.4]})
    axes[0].plot(b, T, color=AQUA); axes[0].set_ylabel("survival probability"); axes[0].set_title("Nuclear reactions remove the close collisions, $^{80}$Kr on $^{197}$Au at 156 MeV/u")
    f = 2*math.pi*b*P*10; ax = axes[1]
    ax.fill_between(b, f, color="#d3e5fa"); ax.plot(b, f, color=BLUE); ok = T > 1e-3
    ax.plot(b[ok], f[ok]/T[ok], color=ORANGE, lw=1.5, ls=(0, (3, 2))); ax.set_ylim(0, 80)
    ax.set_xlim(9, 50); ax.set_xlabel("impact parameter b [fm]"); ax.set_ylabel(r"2$\pi$b P(b)  [mb/fm]"); ax.set_title("Contribution to the cross section = area")
    ax.text(14.6, 70, "without nuclear reactions"); ax.text(19.5, 32, "with nuclear reactions")
    save(fig, "cross_section.png")
    print("half survival at b = %.2f fm, angle %.2f deg; b at 1 and 0.5 deg: %.1f %.1f"%(np.interp(0.5, T, b), np.interp(np.interp(0.5, T, b), b, theta), np.interp(-1, -theta, b), np.interp(-0.5, -theta, b)))

def nuclear_excitation():
    b1, b2, steps = 6, 200, 150
    runs = [[], ["--real", "trhorho", "--nuclear"], ["--real", "trhorho"]]
    with tempfile.TemporaryDirectory() as d:
        def run(i):
            out  = os.path.join(d, str(i))
            text = newco("-E", E0, "-b", b1, "--bmax", b2, "--steps", steps, "--mode", "relativistic", "--absorption", "trhorho", *level(), *runs[i],
                         "--distribution", out, "--distribution-range", "0.2:2.1:400", "--theta-resolution", 0.25)
            return np.array([line.split() for line in text.splitlines() if line[0] != "#"], float), np.loadtxt(out)
        (t1, d1), (t2, d2), (_, d3) = parallel(run, range(3))
    fig, axes = plt.subplots(1, 3, figsize=(13, 3.6))
    ax = axes[0]
    for t, color, label in ((t1, BLUE, "electromagnetic only"), (t2, ORANGE, "with nuclear excitation")): ax.plot(t[:, 2], 2*np.pi*t[:, 2]*t[:, 8]*10, color=color, label=label)
    ax.set_xlim(9, 30); ax.set_ylim(0); ax.set_xlabel("impact parameter [fm]"); ax.set_ylabel("dσ/db [mb/fm]"); ax.set_title("Contribution of the impact parameters"); ax.legend()
    for ax, column, title in ((axes[1], 6, "Perfect angular resolution"), (axes[2], 8, "Angular resolution of 0.25°")):
        s = np.sin(np.radians(d1[:, 0]))*2*np.pi*np.pi/180/1000
        ax.plot(d1[:, 0], d1[:, column-1]*s, color=SOFT, ls="--", lw=1.5, label="particles, with absorption")
        ax.plot(d1[:, 0], d1[:, column]*s, color=BLUE, label="waves, with absorption")
        ax.plot(d3[:, 0], d3[:, column]*s, color=AQUA, lw=1.5, label="+ nuclear attraction")
        ax.plot(d2[:, 0], d2[:, column]*s, color=ORANGE, label="+ nuclear excitation")
        ax.set_ylim(0, 1.05); ax.set_xlim(0.2, 2.1); ax.set_xlabel("scattering angle in the laboratory [degree]"); ax.set_ylabel("dσ/dθ [b/degree]"); ax.set_title(title)
    axes[2].legend(loc="upper right", fontsize=8.5)
    fig.tight_layout(); save(fig, "nuclear_excitation.png")

def angle_and_distance():
    d = np.array([l.split() for l in newco("-E", E0, "-b", 10, "--bmax", 60, "--steps", 400, "--mode", "relativistic", "--absorption", "trhorho").splitlines() if l[0] != "#"], float)
    b, cm, lab, T = d[:, 2], d[:, 4], np.degrees(d[:, 5]), d[:, 7]
    bc = gamma(E0)*Ap*beta(E0)/(gamma(E0)*Ap+At); k = At*u*bc/math.sqrt(1-bc**2)/hc; eta = Zp*Zt*ahc/(hc*beta(E0))
    ratio = 1.21                                         # real part of the potential divided by the imaginary part, nn_real_ratio(156) in folding.d
    attraction = np.gradient(-ratio*np.log(T)/2, b)      # change of the momentum transfer, momentum/hbar
    with_attraction = lab*(1+attraction/(2*k*np.sin(cm/2)))
    fig, ax = plt.subplots(figsize=(6.8, 3.9)); ok = T > 1e-3
    ax.axvspan(9, np.interp(0.1, T, b), color="#e3e3e3", lw=0); ax.axvspan(np.interp(0.1, T, b), np.interp(0.9, T, b), color="#f2f2f2", lw=0)
    ax.text(9.15, 0.1, "absorbed", color=SOFT)
    ax.plot(b, lab, color=BLUE, label="electric repulsion only"); ax.plot(b[ok], with_attraction[ok], color=ORANGE, label="with nuclear attraction")
    for x in (13, 20, 30):
        y, w = np.interp(x, b, lab), x/math.sqrt(2*eta)
        ax.errorbar(x, y, xerr=w, fmt="o", color=INK, ms=4, lw=1.3, capsize=3, zorder=5)
    ax.text(22.8, 1.0, "zone that contributes to this angle", va="center")
    ax.set_xlim(9, 36); ax.set_ylim(0, 2.1); ax.set_xlabel("impact parameter b [fm]"); ax.set_ylabel("scattering angle in the laboratory [degree]"); ax.legend()
    save(fig, "angle_and_distance.png")
    i = np.argmax(np.where(ok, with_attraction, 0)); print("eta = %.1f, largest angle %.2f deg at b = %.1f fm"%(eta, with_attraction[i], b[i]))

def gamma_rays():
    with tempfile.TemporaryDirectory() as d:
        f = os.path.join(d, "g")
        out = newco("-E", E0, "-b", 9, "--bmax", 1000, "--steps", 50, "--mode", "relativistic", "--absorption", "trhorho", "--gamma-file", f, *level())
        D = np.loadtxt(f)
    print([l for l in out.splitlines() if "gamma 1" in l or "level 1 " in l])
    x = np.cos(np.radians(np.linspace(0, 360, 721))); t = np.radians(np.linspace(0, 360, 721))
    W = {0: 7.5*x**2*(1-x**2), 1: 1.25*(1-3*x**2+4*x**4), 2: 1.25*(1-x**4)}
    fig, axes = plt.subplots(1, 5, figsize=(12.5, 3.1), subplot_kw={"projection": "polar"})
    def polar(ax, th, r, color, title, rmax, unit):
        ax.fill(th, r, color=color, alpha=0.25); ax.plot(th, r, color=color); ax.set_ylim(0, rmax); ax.set_yticks([rmax/2, rmax]); ax.set_yticklabels([])
        ax.set_xticks(np.radians([0, 90, 180, 270])); ax.set_xticklabels(["beam", "90°", "", "90°"], fontsize=8); ax.set_title(title, loc="center", pad=8, fontsize=10); ax.text(0.5, -0.24, unit, transform=ax.transAxes, ha="center", fontsize=8.5, color=SOFT)
    for ax, M in zip(axes, (0, 1, 2)): polar(ax, t, W[M], SOFT, f"only M = ±{M}" if M else "only M = 0", 2.6, "outer circle: 2.6 x average")
    th = np.radians(np.concatenate([D[:, 3], 360-D[::-1, 3]])); polar(axes[3], th, np.concatenate([D[:, 4], D[::-1, 4]]), ORANGE, "$^{80}$Kr, rest frame", 2.6, "outer circle: 2.6 x average")
    th = np.radians(np.concatenate([D[:, 0], 360-D[::-1, 0]])); polar(axes[4], th, np.concatenate([D[:, 2], D[::-1, 2]]), BLUE, "$^{80}$Kr, laboratory", 125, "outer circle: 125 mb/sr")
    fig.subplots_adjust(wspace=0.35)
    save(fig, "gamma_pattern.png")
    i = np.argmax(D[:, 2]); print("laboratory maximum at", D[i, 0], "deg", D[i, 2], "mb/sr; rest maximum", D[np.argmax(D[:, 4]), 3], "; E at 0,90,180:", D[0, 1], D[90, 1], D[180, 1], " lab 90, 150:", D[90, 2], D[150, 2])

if __name__ == "__main__":
    os.makedirs(os.path.join(HERE, "figures"), exist_ok=True)
    for f in (overview, retardation, scattering_angle, field, multipoles, sphere_points, magnetic, time_evolution, substates, cross_section, angle_and_distance, nuclear_excitation, gamma_rays): f()
