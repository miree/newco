# newco

Newco is a numerical simulation of the collision of two nuclei and their Coulomb (and nuclear) excitation.

It is a rewrite of [nuco](https://github.com/miree/nuco) (*nu*clear *co*llision), written largely by AI. The name stands for a new (and better) version of the same basic idea. 
Notable improvements over nuco are:
* magnetic excitations
* a more accurate multipole expansion of the electromagnetic field
* the rest frame of the nucleus is accelerated: Thomas precession and position dependent clock rate (both are small and nearly cancel)
* nuclear absorption and nuclear excitation
* differential cross sections with interference between impact parameters
* gamma ray angular distributions

The physics models are exchangeable:

| `--mode`       | trajectory | fields that excite the nucleus |
|----------------|------------|--------------------------------|
| `classical`    | Coulomb repulsion | instantaneous Coulomb field, magnetic field in first order of v/c |
| `magnetic`     | + magnetic force in lowest order | same |
| `relativistic` | relativistic motion in the retarded (Liénard-Wiechert) fields of the other nucleus | the same retarded fields, in the rest frame of the nucleus |
| `straightline` | constant velocity | same as relativistic. Numerical equivalent of the Winther/Alder theory |

`--compare` runs all of them and shows the analytic first order result of Winther and Alder in addition.

# Build
Needs gsl and one of the compilers: `make` (dmd), `make -f makefile.ldc` or `make -f makefile.gdc`.
`make test` runs the unit tests.

# Run
	# only the trajectory: x1 y1 x2 y2
	./newco -p 80Kr -t 197Au -E 10 -b 10 --mode relativistic

	# excitation probabilities with electric and magnetic transitions
	./newco -p 80Kr -t 197Au -E 60 -b 20 --compare \
		--level 0:0+ --level 0.6166:2+ --level 1.2:2+ \
		--me 0:1:E2:61.8 --me 1:2:E2:30 --me 1:2:M1:0.5

	# scan of the beam energy (--Emax) or of the impact parameter (--bmax, prints also cross sections)
	./newco ... -E 60 -b 14 --bmax 300 --steps 50

	# compare all models as a function of energy
	bash examples/compare_energy.sh

`--level energy:spin` in MeV, the first level is the initial state. `--me from:to:multipolarity:value` are
reduced matrix elements `<from||M||to>`, B(from->to) = value^2/(2*I_from+1), in e fm^L for EL and in
mu_N fm^(L-1) for ML. All matrix elements are real, with `<to||M||from> = (-1)^(I_from-I_to) <from||M||to>`.
`--me 1:1:E2:...` is a static moment. The projectile is excited, use `--excite target` for the target.

# Nuclear reactions
`--absorption` adds the imaginary part of an optical potential U(r) = V(r) - i W(r), W >= 0 in MeV, r in fm:

	--absorption ws:W0:R:a      volume Woods-Saxon, W0/(1+exp((r-R)/a)). R is the radius itself, not r0
	--absorption wsd:W0:R:a     surface (derivative) Woods-Saxon with maximum W0
	--absorption file:NAME      table with two columns r and W, everything after # is ignored
	--absorption trhorho        calculated from nuclear densities and nucleon-nucleon cross sections, no free parameters

It can be given more than once, the terms are added. All probabilities are multiplied with the transmission 
T = exp(-2/hbar int W(r(t)) dt), with r and t in the center of mass system. This is exact if W is the same for all levels. 
With `--bmax`, the reaction cross section is printed, too. Start such a scan at small b, where T is zero.
The points of this scan are closer where the nuclei touch: from about 20 to 100 fm they have roughly equal steps of the scattering angle, outside of this range the steps are
logarithmic. Use `--steps 100` or more for differential cross sections. Without absorption the whole scan is logarithmic.

`trhorho` works from 10 to 5000 MeV/u. It uses free nucleon-nucleon cross sections (Phys. Rev. C 81, 064603) with a finite range 
(Phys. Rev. C 75, 044607). Pauli blocking, which reduces the absorption mainly below some 100 MeV/u, is not included. 
On a straight line it is the optical limit of the Glauber theory. The default densities of point-like nucleons are 
Fermi distributions with R = 1.31 A^(1/3) - 0.84 fm, a = 0.5 fm (Phys. Rev. C 66, 014610), the same for protons and neutrons. 
This is not good for light nuclei and has no neutron skin. Use better densities, if there are any:

	--density projectile:ho:2.33             harmonic oscillator with this rms radius, for 2 to 8 protons or neutrons
	--density target-n:fermi:6.7:0.55        Fermi distribution with R and a, only for the neutrons of the target
	--density projectile:gauss:RMS           Gaussian
	--density projectile-p:file:NAME         table with two columns r and density, the normalization doesn't matter

`examples/validate_reaction_cross_sections.py` compares with measured 12C+12C cross sections.

# Nuclear excitation
`--nuclear` adds excitation by the nuclear force, in the same coupled equations as the electromagnetic excitation, so both interfere:

	./newco -p 80Kr -t 197Au -E 156 -b 7 --bmax 300 --steps 120 --mode relativistic \
		--level 0:0+ --level 0.6166:2+ --me 0:1:E2:61.8 --absorption trhorho --real trhorho --nuclear

The surface of the excited nucleus is deformed and the optical potential follows it. The imaginary part is given by `--absorption`, the real 
part by `--real`, where a positive number means attraction. Without `--real` there is only the imaginary part.

	--real ws:V0:R:a, wsd:V0:R:a, file:NAME     same as for --absorption
	--real ratio:X                              X times the imaginary part
	--real trhorho                              real part of the t-rho-rho potential (needs --absorption trhorho)

`trhorho` uses the ratio of real and imaginary part of the nucleon-nucleon amplitude from Phys. Rev. C 75, 044607. It is not well known, so 
try also other values, e.g. `--absorption trhorho --real ratio:1.0`. 

The deformation length of each transition follows from the electric matrix element (not for E1), assuming that protons and neutrons move together:
<delta> = 4 pi <E lambda>/(3 Z R^(lambda-1)), R = 1.2 A^(1/3) fm. `--deformation-length from:to:multipolarity:value` replaces this value. It is a reduced matrix element in fm with 
the same conventions as `--me`, i.e. the usual deformation length beta*R if the spin of the level "from" is 0. 

The potential is expanded to first order of the deformation: the radial shape of the nuclear excitation is the derivative of the optical potential, multiplied with the deformation length. 

`--transition-potential FILE` uses another shape instead, for example a folded transition potential, or the one of a halo neutron. The file has three columns:

	r [fm]   attraction [MeV/fm]   absorption [MeV/fm]

These are the values **for a deformation length of 1 fm**. Positive numbers mean more attraction and more absorption where the surface bulges out, as for `--real` and `--absorption`, so -dV/dr and -dW/dr of these two potentials give the same result as without this option. 
The values are multiplied with the deformation length as above. If your table is already the complete transition potential in MeV, add `--deformation-length from:to:multipolarity:1`. This is also necessary for E1, where the deformation length is 0 by default. The interaction is 
-(attraction + i absorption) \* deformation length \* Y\*(lambda,mu), without any other factor like sqrt(4 pi).

	--transition-potential FILE                 for all transitions
	--transition-potential 0:1:E3:FILE          only for this transition, can be used for each matrix element

Both can be combined: a transition uses its own file, otherwise the one for all transitions, otherwise the derivative of the optical potential. The trajectories, the absorption, and the phase of the waves always 
follow from `--absorption` and `--real`. The points are connected by a cubic spline, so they should describe a smooth curve (steps of 0.1 to 0.3 fm) until the values are negligible. Behind the last point the potential is 0.

**Don't trust the nuclear excitation of 3- and higher states with a deformation length from the electric matrix element.** The derivative of the optical potential is a good approximation for 2+ states, but it
overestimates the nuclear excitation more and more with increasing multipolarity (Beene, Horen, Satchler, Phys. Lett. B 344, 67 (1995)). For 17O on 208Pb, 120Sn, 90Zr and 60Ni at 84 MeV/u the measured 2+ states agree 
with newco within 13% (90Zr: 25%), but the cross sections of the 3- states are only 0.3 to 0.9 times the calculated ones. Other programs with a deformed potential (FRESCO, ECIS) give the same. Use a value of `--deformation-length` that was 
fitted to data of inelastic scattering for these states, or a folded `--transition-potential`. A simple folding model for the same data (density of the target with a vibrating surface, 
density of 17O, and an interaction between the nucleons fitted to the optical potential) describes 2+ and 3- states equally well, with measured/calculated = 0.95 and 0.97 on 208Pb. But on the lighter targets this ratio is between 0.7 and 1.8, for both, and for the 
5- state of 208Pb it is 3.6. Other reasonable recipes for the folding change the 3- cross sections by 10% up to a factor of 2. So a folded potential without any fit to inelastic scattering isn't precise either.

`--nuclear-force` (needs `--absorption` and `--real`, but not `--nuclear`): the attraction acts on the trajectories, too. Without this option it only changes the phase of the waves in 
`--distribution`, which is the same in first order. With it, the angles of `--theta` and of the classical distribution contain the attraction. Several impact parameters can 
then lead to the same angle, and their cross sections are added. The scattering angle has a maximum, where the classical distribution is infinite (rainbow). If the accepted angles end close to it,
use the integral with interference instead. The relativistic mode is calculated in the center of mass system with this option.

# Giant dipole resonance
`--gdr` includes the coupling to the giant dipole resonance (GDR), where protons and neutrons oscillate against each other. It changes the excitation of 
the low-lying levels, because some nuclei are really excited to the GDR and get lost, and because the electric field polarizes the nucleus. For 80Kr on 197Au at 
156 MeV/u the cross section of the 2+ state gets about 10% smaller (depends on the absorption). 

	./newco -p 80Kr -t 197Au -E 156 -b 7 --bmax 200 --steps 40 --mode relativistic \
		--level 0:0+ --level 0.6166:2+ --me 0:1:E2:61.8 --absorption trhorho --gdr

No other input is needed: the states follow from A, Z and the E2 matrix elements. The result contains the total probability of the GDR in addition to the levels. 
The calculation is about 4 times slower.

	--gdr-energy E       energy [MeV], default 31.2 A^(-1/3) + 20.6 A^(-1/6)
	--gdr-strength X     E1 strength in units of the Thomas-Reiche-Kuhn sum rule, default 1
	--gdr-coupling X     scale factor for the influence of the deformation on the GDR, default 1. This is the least certain part. 0: only loss of nuclei

Static moments (`--me 1:1:E2:...`) have a small influence, too. Not included: width of the GDR, transitions between GDR states, and gamma decay of the GDR. 

# Differential cross sections
`--distribution NAME` (together with `--bmax` and `--absorption`) writes dsigma/dOmega of elastic and inelastic scattering of the projectile into a file. There are two 
results: the classical one from the relation between impact parameter and angle, and one with interference between all impact parameters (eikonal approximation, 
same method as in the program DWEIKO, Comput. Phys. Commun. 152, 317). The latter shows a diffraction pattern close to the 
grazing angle. The integrals are the same. `--distribution-range min:max:points` [degree] selects the angles, `--theta-frame cm` the center of mass system.
With `--distribution-dtheta` the file contains dsigma/dtheta = 2 pi sin(theta) dsigma/dOmega in mb/degree instead of dsigma/dOmega in mb/sr. The area under this curve, 
plotted against the angle in degree, is the cross section in mb.
If there is an angular resolution (`--theta-resolution`, `--thickness`), the smeared cross sections of the excited levels are written, too.

This is only valid for small scattering angles. The scan has to begin at small b, where everything is absorbed, 
needs steps of less than 0.5 fm where the absorption starts, and must include the large impact parameters that belong to the smallest angle. There are warnings if this is not fulfilled.

**Use `--nuclear-force` if there is a real part of the optical potential (`--real`).** Without it the attraction is only included along trajectories that don't feel it. This is good up to the grazing angle, 
but not behind it. For elastic scattering of 16O on 208Pb, 90Zr and 40Ca at 94 MeV/u, and the same potential, newco with `--nuclear-force` agrees mostly within 5% with a quantum mechanical calculation (FRESCO), 
and within 0.5% in the angles. Without the option the cross sections are up to 30% too low behind the grazing angle, and more in the minima of the diffraction pattern. There is a warning in this case.

# Angular cuts
`--theta min:max` (in degree, together with `--bmax`) prints cross sections for a limited range of scattering angles of the projectile,
in the laboratory system or with `--theta-frame cm` in the center of mass system. All azimuthal angles are included. The impact 
parameters of the scan have to cover these angles, otherwise there is a warning. Straight lines have no scattering angle, so 
`straightline` and Winther/Alder use the relation between b and angle from the relativistic trajectories. 

With `--absorption`, there is a second result "with interference" in the same line. The first one is classical: each impact parameter has one scattering angle. 
The second one includes that the projectile is a wave, as for `--distribution`. **With `--nuclear`, use the result with interference.** Nuclear excitation happens only in a narrow region 
of impact parameters, and the waves from there are spread over many angles. For 26Mg on 209Bi at 79 MeV/u below 2.38 degree, and a potential with strong nuclear excitation, the classical result 
is 44 mb, the one with interference 62 mb (64 and 61 mb with `--nuclear-force`). Without nuclear excitation both are usually the same within a few percent. Also here, use `--nuclear-force` if there is a real part of the potential.
The result with interference is missing if the scan doesn't start where everything is absorbed, or if a relevant part is at angles above 20 degree (center of mass), because the approximation is only valid for small angles. 
Winther/Alder and the gamma rays (`--gamma`) always use the classical relation.

`--theta-resolution` is the sigma [degree], projected on a plane, of the measured angle: detector resolution and beam divergence. With 
`--thickness`, multiple scattering in the target (angular straggling; formula of Lynch and Dahl, only the Gaussian part) is added to this, if there 
is no `--no-multiple-scattering`. This is only possible for laboratory angles.

# Gamma rays
`--gamma` (together with `--bmax`) prints yield, lifetime and angular distribution W = 1 + a2 P2(cos(theta)) + a4 P4(cos(theta)) + ... of all
gamma rays, for the angular range of `--theta` if there is one. theta is relative to the beam in the rest frame of the nucleus. 
`--gamma-file NAME` writes the complete angular distributions in the laboratory in steps of 1 degree, with the Doppler shifted energy, 
which can be folded with the efficiency and geometry of a detector array. `--gamma-angles 30,90,150` prints also energy and cross section in the laboratory at these angles, where the nucleus moves with 
the beam velocity (projectile) or is at rest (target), or has the velocity `--gamma-beta`.

Branching ratios, mixing ratios (E2/M1 sign: delta = 0.835 E[MeV] <E2>[eb]/<M1>[muN]) and feeding from higher levels follow from the matrix 
elements given with `--me`, so all relevant ones are needed. Internal conversion coefficients are given with `--conversion from:to:alpha`. Not included: deorientation by hyperfine 
fields (reduces a2, a4 for ions in vacuum), decay of level 0, and the angle between scattered nucleus and beam.

# Thick targets
`--thickness` in mg/cm^2 (together with `--bmax`) averages all cross sections over the energy loss of the projectile in the target, by 
integration with 3 points. The table is printed for each of these energies. The energy loss follows from the Bethe formula with shell 
and Lindhard-Sorensen corrections. It agrees with the NIST tables for protons within about 2.5% (10 to 1000 MeV), but was not compared 
with data for heavy ions. If the energy behind the target is known, give it with `--exit-energy`. 

The gamma rays of the projectile are then emitted with the velocity behind the target. The fraction of decays inside of the target
is printed, `--gamma-beta` changes the velocity.

# Physics
The physics is explained from the ground up, with pictures, in [doc/physics.md](doc/physics.md). Here is only a short technical summary:

* **Retarded positions** (`trajectory.d`): the supporting point where the world-line crosses the past light cone is
  searched starting from the previous result, then Newton's method is used on the spline between two points.
  On average this takes two steps. The step size of the trajectory is limited such that retarded
  positions are never extrapolated.
* **Multipole fields** (`multipole.d`): the radial components of E and B on a small sphere around the nucleus, in its rest frame, 
  give the electric and magnetic multipole coefficients. Nuco used the scalar potential in Lorenz gauge, which 
  is not sufficient if v/c isn't small, and has no magnetic part.
* The rest frame of the nucleus is accelerated and rotates (Thomas precession), both is taken into account.
* **Excitation** (`excitation.d`): coupled equations for all magnetic substates, in proper time of the nucleus.

* **Nuclear force** (`dynamics.d`, option `--nuclear-force`): F = -dV/dr as change of the momentum, opposite for both nuclei at the same time in the center of mass system, without retardation.
* **Nuclear excitation** (`excitation.d`): another, non-hermitian term in the same equations, derivative of the optical potential times deformation length.
* **Giant dipole resonance** (`giant_dipole.d`): a dipole oscillation coupled to each low-lying level, its energy depends on the direction relative to the deformed surface.
* **Interference between impact parameters** (`eikonal.d`): Bessel transform of the amplitudes with Coulomb and nuclear phase.

Not included: radiation reaction, and influence of the excitation on the trajectory (energy loss).
If b/gamma is smaller than the nuclear radius, multi-step excitation is not reliable (there will be a warning).

# Tests
The unit tests compare with exact results: 
Rutherford scattering, relativistic scattering in a fixed Coulomb field (also with a nuclear potential), the amplitudes of 
Winther/Alder for E1-E3 and M1-M3 on a straight line, Lorentz invariance (lab and cm system give the same population of magnetic substates), 
relativistic -> classical with deviation ~ beta^2 at low energy, relativistic -> Winther/Alder with deviation ~ 1/gamma at high energy, the analytic transmission on a straight line,
nuclear excitation of a rotor with degenerate levels (exact, all orders), and analytic diffraction patterns.

`examples/validate_orbital_integrals.py` (needs numpy and scipy) compares with published orbital integrals for E2 excitation and
with a first order calculation on the exact relativistic orbit around an infinitely heavy target.

`examples/validate_nuclear_excitation.py` compares nuclear excitation and the differential cross section with an independent calculation. They agree within 0.1%.

# License
Copyright (C) 2024-2026 Michael Reese

Newco is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License as published by the Free Software Foundation, 
either version 3 of the License, or (at your option) any later version. It comes without any warranty. See the file [LICENSE](LICENSE).

`gdc_importc.h` is part of the D runtime library (Copyright D Language Foundation) and has the Boost Software License 1.0, see [LICENSE_BOOST](LICENSE_BOOST).
