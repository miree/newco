# newco
Simulation of the collision of two nuclei and their Coulomb excitation, with exchangeable physics models:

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

# Angular cuts
`--theta min:max` (in degree, together with `--bmax`) prints cross sections for a limited range of scattering angles of the projectile,
in the laboratory system or with `--theta-frame cm` in the center of mass system. All azimuthal angles are included. The impact 
parameters of the scan have to cover these angles, otherwise there is a warning. Straight lines have no scattering angle, so 
`straightline` and Winther/Alder use the relation between b and angle from the relativistic trajectories. 

`--theta-resolution` is the sigma [degree], projected on a plane, of the measured angle: detector resolution and beam divergence. With 
`--thickness`, multiple scattering in the target (Highland formula, only the Gaussian part) is added to this, if there 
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

Not included: radiation reaction, the real part of the nuclear potential, nuclear excitation, and influence of the excitation on the trajectory (energy loss).
If b/gamma is smaller than the nuclear radius, multi-step excitation is not reliable (there will be a warning).

# Tests
The unit tests compare with exact results: 
Rutherford scattering, relativistic scattering in a fixed Coulomb field, the amplitudes of 
Winther/Alder for E1-E3 and M1-M3 on a straight line, Lorentz invariance (lab and cm system give the same population of magnetic substates), 
relativistic -> classical with deviation ~ beta^2 at low energy, relativistic -> Winther/Alder with deviation ~ 1/gamma at high energy, and the analytic transmission on a straight line.

`examples/validate_orbital_integrals.py` (needs numpy and scipy) compares with published orbital integrals for E2 excitation and
with a first order calculation on the exact relativistic orbit around an infinitely heavy target.
