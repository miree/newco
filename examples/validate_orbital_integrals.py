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

"""Compare newco with orbital integrals for E2 Coulomb excitation.

A target with (practically) infinite mass is excited in first order. In this case the probability follows from
three integrals I(E2,mu) along the orbit, mu = 2,0,-2 (quantization axis normal to the orbital plane). Sources:

  [1] C.A. Bertulani et al., Phys. Rev. C 68, 044609 (2003): Table I and Eq. (11)
  [2] A.N.F. Aleixo, C.A. Bertulani, Nucl. Phys. A505, 448 (1989): Eq. (3.15)
  [3] A. Winther, K. Alder, Nucl. Phys. A319, 518 (1979): straight line

The last term in the integrand has a factor v/c in [1], but (v/c)^2 in [2]. Part 2 shows that only (v/c)^2 has the
correct straight line limit [3]. Table I for gamma=1.1 is not reproduced exactly by any of them, but the v/c version is
much closer (part 4). So newco, which agrees with the (v/c)^2 version (part 3), can't agree with this part of Table I.

Needs numpy and scipy. Exit code is 0 if all checks are passed.
"""
import math, os, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from scipy.integrate import solve_ivp
from scipy.special import kn

NEWCO = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "newco")

# same constants as in kinematics.d
c, ahc, hbar, hc, u = 299.792458, 1.43996442, 0.65821195, 197.32698, 931.49406

Zp, Ap, Zt = 36, 80, 79                    # 80Kr on a target with the charge of gold ...
At         = 1000000000                    # ... but infinite mass
EPSILON    = 1/math.sin(math.radians(10)/2)  # eccentricity for the deflection angle of 10 degree in Table I
MU         = (2, 0, -2)
ME         = 0.01                          # e*fm^2, small enough to exclude higher order excitation

# Table I of [1]:  zeta: (gamma=1, gamma=1.1), each for mu=2,0,-2
TABLE = {0.1: ((8.675e-4, 6.505e-3, 1.195e-2), (1.105e-3, 7.621e-3, 1.205e-2)),
         0.2: ((1.895e-4, 2.280e-3, 7.765e-3), (2.897e-4, 3.276e-3, 9.487e-3)),
         0.4: ((1.069e-5, 2.245e-4, 1.468e-3), (2.122e-5, 4.920e-4, 2.728e-3)),
         0.6: ((6.598e-7, 1.975e-5, 1.908e-4), (1.402e-6, 6.627e-5, 5.431e-4))}

failed = []
def check(name, value, expected, tolerance):
    ok = abs(value/expected-1) < tolerance
    if not ok: failed.append(name)
    return "ok" if ok else "FAILED"


class Kinematics:
    def __init__(self, gamma, relativistic=True):
        self.gamma, self.relativistic = gamma, relativistic
        self.beta = math.sqrt(1-1/gamma**2)
        self.v    = self.beta*c
        self.a    = Zp*Zt*ahc/(Ap*u*self.beta**2) / (gamma if relativistic else 1)

def probability(I, kin):
    """first order excitation probability per B(E2) from the integrals I(E2,mu)"""
    weight = (15/(32*math.pi), 5/(16*math.pi), 15/(32*math.pi)) # |Y_2mu(pi/2,0)|^2
    S2 = sum(w*abs(i)**2 for w, i in zip(weight, I)) / (kin.v*kin.a**2)**2
    return (4*math.pi/5*Zp*ahc/hbar)**2 * S2/5

def newco(kin, b, omega, mode):
    """excitation probability per B(E2), calculated with newco"""
    command = [NEWCO, "--Ap", Ap, "--Zp", Zp, "--At", At, "--Zt", Zt, "-E", repr(u*(kin.gamma-1)), "-b", repr(b), "--mode", mode,
               "--excite", "target", "--level", "0:0+", "--level", f"{hbar*omega!r}:2+", "--me", f"0:1:E2:{ME}",
               "--excitation-accuracy", "1e-14"]
    output = subprocess.run([str(x) for x in command], capture_output=True, text=True, check=True).stdout
    level1 = [line.split() for line in output.splitlines() if line.split()[:1] == ["1"]][0]
    return float(level1[3])/ME**2

def winther_alder(b, omega, kin):
    """straight line result [3] per B(E2)"""
    x, xi = 1/kin.beta, omega*b/(kin.gamma*kin.v)
    G2 = (4*math.pi/25*x*x*(x*x-1), 4*math.pi/150*(2*x*x-1)**2, 4*math.pi/150*x*x*(x*x-1))
    return (Zp*ahc/(hc*kin.beta*kin.gamma))**2 * (omega/c)**4 * sum((1 if m == 0 else 2)*G2[m]*kn(m, xi)**2 for m in range(3))

def hankel(l, z):
    """spherical Hankel function of the first kind without the factor exp(iz)"""
    if l == 2: return 1j*(z*z+3j*z-3)/z**3
    if l == 3: return (z**3+6j*z*z-15*z-15j)/z**4

def integrals_nonrelativistic(zeta, epsilon):
    w = np.linspace(-14, 14, 400001)
    window = np.where(abs(w) < 12, 1, 0.5*(1+np.cos(np.pi*(abs(w)-12)/2)))
    x, y, r = np.cosh(w)+epsilon, math.sqrt(epsilon**2-1)*np.sinh(w), epsilon*np.cosh(w)+1
    return [np.trapezoid(window*np.exp(1j*zeta*(epsilon*np.sinh(w)+w))*(x+1j*y)**mu/r**(2+mu), w).real for mu in MU]

def integrals_eq11(zeta, epsilon, beta, power):
    """Eq. (11) of [1], but with (v/c)^power in the last term"""
    W = np.arcsinh(60/(zeta*epsilon*(1-beta)))+1
    w = np.linspace(-W, W, 400001)
    r = 1j*epsilon*np.sinh(w)+1
    z = beta*zeta*r
    bracket = 3*hankel(2, z) - z*hankel(3, z) - beta**power*epsilon*zeta*np.cosh(w)*hankel(2, z)
    phase   = np.exp(-zeta*epsilon*np.cosh(w) + 1j*zeta*w + 1j*z - math.pi*zeta/2)
    return [-1j*(beta*zeta)**3/6*np.trapezoid(phase*bracket*r*((epsilon+1j*np.sinh(w)-math.sqrt(epsilon**2-1)*np.cosh(w))/r)**mu, w) for mu in MU]

def orbit_coulomb(kin, b):
    """exact relativistic orbit in a fixed Coulomb field: function t -> r, phi, r*v. Closest approach at t=0"""
    M, k = Ap*u, Zp*Zt*ahc
    E, L = kin.gamma*M, kin.gamma*M*kin.beta*b
    A, B, C = E*E-M*M, -2*E*k, k*k-L*L # (E-k/r)^2 = M^2 + (L/r)^2
    r_min = (-B+math.sqrt(B*B-4*A*C))/(2*A)
    def ode(t, y):
        f = k*c/math.hypot(y[0], y[1])**3
        e = math.sqrt(M*M+y[2]**2+y[3]**2)
        return c*y[2]/e, c*y[3]/e, f*y[0], f*y[1]
    def evaluate(t):
        y = solve_ivp(ode, (0, t[-1]), (r_min, 0, 0, L/r_min), method="DOP853", rtol=1e-12, atol=1e-10, dense_output=True).sol(t)
        return np.hypot(y[0], y[1]), np.arctan2(y[1], y[0]), c*(y[0]*y[2]+y[1]*y[3])/np.sqrt(M*M+y[2]**2+y[3]**2)
    return evaluate

def orbit_straight(kin, b):
    return lambda t: (np.hypot(b, kin.v*t), np.arctan2(kin.v*t, b), kin.v**2*t)

def integrals_orbit(orbit, kin, b, omega):
    """same as Eq. (3.11) of [2], but for any orbit that is symmetric in time"""
    t_max = 150*b/kin.v
    s     = np.linspace(0, math.asinh(150), 600001)
    t     = b/kin.v*np.sinh(s)
    r, phi, rv = orbit(kin, b)(t)
    kappa  = omega/c
    z      = kappa*r
    window = np.where(t < t_max/2, 1, 0.5*(1-np.cos(2*np.pi*t/t_max))) * b/kin.v*np.cosh(s) * kappa**3/6*kin.v*kin.a**2
    charge  = np.exp(1j*z)*(3*hankel(2, z)-z*hankel(3, z))
    current = np.exp(1j*z)*1j*kappa*rv/c*hankel(2, z)
    phases  = [np.exp(1j*(omega*t+mu*phi)) for mu in MU]
    return [np.trapezoid(window*(p*(charge+current)+np.conj(p)*(charge-current)), s) for p in phases]


def main():
    b_over_a = math.sqrt(EPSILON**2-1)
    with ThreadPoolExecutor(4) as pool:
        print("1. gamma=1: Table I and newco (classical mode)")
        print("   zeta   P(newco)/P(Table I)")
        kin  = Kinematics(1.001, relativistic=False)
        jobs = {zeta: pool.submit(newco, kin, b_over_a*kin.a, zeta*kin.v/kin.a, "classical") for zeta in TABLE}
        for zeta, job in jobs.items():
            ratio = job.result()/probability(TABLE[zeta][0], kin)
            own   = probability(integrals_nonrelativistic(zeta, EPSILON), kin)/probability(TABLE[zeta][0], kin)
            print(f"   {zeta:.1f}    {ratio:.4f} {check('Table I, gamma=1', ratio, 1, 2e-3)}   (integrals calculated here: {own:.4f})")

        print("\n2. Eq. (11) divided by Winther/Alder, for epsilon*zeta=1 and increasing eccentricity epsilon")
        print("   gamma  last term   epsilon=50   epsilon=200   extrapolated to infinity (has to be 1)")
        for gamma in (1.1, 1.5):
            kin = Kinematics(gamma)
            for power in (1, 2):
                P = []
                for epsilon in (50, 200):
                    b = kin.a*(math.sqrt(epsilon**2-1)+math.pi/2)
                    P.append(probability(integrals_eq11(1/epsilon, epsilon, kin.beta, power), kin)/winther_alder(b, kin.v/kin.a/epsilon, kin))
                limit = (200*P[1]-50*P[0])/150 # deviation is proportional to 1/epsilon
                print(f"   {gamma:.1f}    (v/c)^{power}     {P[0]:.4f}       {P[1]:.4f}        {limit:.4f} ", 
                      check("straight line limit of Eq. (11)", limit, 1, 1e-2) if power == 2 else "")

        print("\n3. Relativistic mode of newco divided by the first order formula with (v/c)^2 on the exact orbit")
        print("   gamma zeta   newco/formula       formula/Winther-Alder on a straight line (accuracy of the formula's numerics)")
        cases = [(Kinematics(gamma), zeta) for gamma, zeta in ((1.1, 0.1), (1.1, 0.4), (1.5, 0.1), (1.5, 0.3))]
        def compare(case):
            kin, zeta = case
            b, omega  = b_over_a*kin.a, zeta*kin.v/kin.a
            return (newco(kin, b, omega, "relativistic")/probability(integrals_orbit(orbit_coulomb, kin, b, omega), kin),
                    probability(integrals_orbit(orbit_straight, kin, b, omega), kin)/winther_alder(b, omega, kin))
        for (kin, zeta), (ratio, reference) in zip(cases, pool.map(compare, cases)):
            print(f"   {kin.gamma:.1f}   {zeta:.1f}    {ratio:.5f} {check('exact orbit', ratio, 1, 1e-3)}          {reference:.5f}")

        print("\n4. gamma=1.1: probabilities divided by Table I. This is for information only, see the comment at the beginning")
        print("   zeta   Eq.(11) with v/c   Eq.(11) with (v/c)^2   newco")
        kin  = Kinematics(1.1)
        jobs = {zeta: pool.submit(newco, kin, b_over_a*kin.a, zeta*kin.v/kin.a, "relativistic") for zeta in TABLE}
        for zeta, job in jobs.items():
            table = probability(TABLE[zeta][1], kin)
            eq11  = [probability(integrals_eq11(zeta, EPSILON, kin.beta, power), kin)/table for power in (1, 2)]
            print(f"   {zeta:.1f}    {eq11[0]:.3f}              {eq11[1]:.3f}                  {job.result()/table:.3f}")

    print("\nFAILED: " + ", ".join(sorted(set(failed))) if failed else "\nall checks passed")
    return 1 if failed else 0

if __name__ == "__main__":
    sys.exit(main())
