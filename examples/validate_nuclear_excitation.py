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

"""Compare nuclear excitation and the differential cross section (--distribution) with an independent calculation:
first order excitation by a deformed Woods-Saxon potential on a straight line, and direct integration over the impact parameter.
Needs numpy, scipy and the compiled program ../newco"""
import os, subprocess, tempfile
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.special import jv, sph_harm_y

newco = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "newco")
u, hc, e2 = 931.49406, 197.32698, 1.43996442
Ap, Zp, At, Zt, E, dE = 80, 36, 197, 79, 156.15, 0.6166
V0, W0, a, delta = 50, 58, 0.8, 0.05            # weak excitation, because this is only the first order
R = 1.2*(Ap**(1/3)+At**(1/3))
collision = f"-p 80Kr -t 197Au -E {E}".split()
potential = f"--absorption ws:{W0}:{R}:{a} --real ws:{V0}:{R}:{a}".split()

def run(*args): return subprocess.run([newco, *collision, *potential, *map(str, args)], capture_output=True, text=True, check=True).stdout

# kinematics in the center of mass system
g  = 1+E/u; beta = np.sqrt(1-1/g**2)
bc = g*Ap*beta/(g*Ap+At); vp = (beta-bc)/(1-beta*bc); v = vp+bc
k, eta = At*u*bc/np.sqrt(1-bc**2)/hc, Zp*Zt*e2/(hc*beta)

b, z = np.arange(5, 30, 0.004), np.arange(-60, 60, 0.04)
r  = np.hypot(b[:, None], z[None, :])
f  = 1/(1+np.exp((r-R)/a))
dU = (V0+1j*W0)*f*(1-f)/a
chi = (V0+1j*W0)*f.sum(1)*0.04/(hc*v) + 2*eta*np.log(k*b)
# newco uses the momentum transfer of its trajectories, which is slightly different from 2*eta/b
table = np.array([line.split() for line in run("--mode", "relativistic", "-b", 5, "--bmax", 400, "--steps", 120).splitlines() if line[0] != "#"], float)
y   = CubicSpline(np.log(table[:, 2]), table[:, 2]*2*k*np.sin(table[:, 4]/2)-2*eta)
chi = chi + y.antiderivative()(np.log(b)) - y.antiderivative()(np.log(400)) - y(np.log(400))
phase = np.exp(1j*dE/hc*z/v*np.sqrt(1-vp**2))   # proper time of the projectile
amplitude = {mu: 1j/(hc*v)*delta/np.sqrt(5)*(dU*np.conj(sph_harm_y(2, mu, np.arccos(z/r), 0.0))*phase).sum(1)*0.04 for mu in range(-2, 3)}

with tempfile.TemporaryDirectory() as d:
    name = os.path.join(d, "distribution")
    run("--mode", "straightline", "--no-recoil", "-b", 7, "--bmax", 100, "--steps", 200, "--level", "0:0+", "--level", f"{dE}:2+", "--me", "0:1:E2:0", 
        "--deformation-length", f"0:1:E2:{delta}", "--nuclear", "--theta-frame", "cm", "--distribution", name, "--distribution-range", "0.3:2.3:12")
    result = np.loadtxt(name)
print("theta_cm [mrad]   dsigma/dOmega [mb/sr]: this script, newco, ratio")
for row in result:
    q = 2*k*np.sin(row[1]*1e-3/2)
    s = 10*sum(abs(k*(b*jv(mu, q*b)*np.exp(1j*chi)*A).sum()*0.004)**2 for mu, A in amplitude.items())
    print(f"{row[1]:10.2f} {s:14.6g} {row[6]:14.6g} {row[6]/s:10.5f}")
