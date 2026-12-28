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

It can be given more than once, the terms are added. All probabilities are multiplied with the transmission 
T = exp(-2/hbar int W(r(t)) dt), with r and t in the center of mass system. This is exact if W is the same for all levels. 
With `--bmax`, the reaction cross section is printed, too. Start such a scan at small b, where T is zero.

# Physics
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
