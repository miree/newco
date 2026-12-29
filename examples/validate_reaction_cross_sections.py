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

"""Compare "--absorption trhorho" with measured 12C+12C interaction cross sections.

Data: L. Ponnath et al., Phys. Lett. B 855, 138780 (2024), Table 2, thick targets.
There is no free parameter. The density is a harmonic oscillator density with the rms radius of point-like protons in 
12C, 2.33 fm, which follows from the measured charge radius of 2.47 fm.

The calculation is expected to be some percent too large, because
 - it gives the reaction cross section, but the data don't contain excitation of bound states
 - the optical limit neglects multiple scattering corrections, and there are no in-medium corrections. The more complete 
   Glauber calculation in the paper is still 3% above the data at 1000 MeV/u.
Exit code is 0 if all deviations are between 0 and 10%.
"""
import os, subprocess, sys
from concurrent.futures import ThreadPoolExecutor

NEWCO = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "newco")
DATA  = {400: (758.6, 2.6), 550: (797.0, 2.7), 650: (815.0, 2.6), 800: (834.6, 3.3), 1000: (838.1, 2.5)} # MeV/u: (mb, error)

def newco(E):
    command = f"{NEWCO} -p 12C -t 12C -E {E} -b 0.1 --bmax 40 --steps 60 --mode relativistic --absorption trhorho " \
               "--density projectile:ho:2.33 --density target:ho:2.33"
    output = subprocess.run(command.split(), capture_output=True, text=True, check=True).stdout
    return float(output.splitlines()[-1].split()[-1])

with ThreadPoolExecutor(3) as pool: results = list(pool.map(newco, DATA))
print("E[MeV/u]   measured [mb]    newco [mb]   newco/measured")
ok = True
for (E, (sigma, error)), result in zip(DATA.items(), results):
    ok = ok and 1 < result/sigma < 1.1
    print(f"{E:6}    {sigma:6.1f} +- {error:.1f}   {result:8.1f}      {result/sigma:.3f}")
print("ok" if ok else "FAILED")
sys.exit(0 if ok else 1)
