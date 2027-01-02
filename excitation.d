/*
 * newco - simulation of nuclear collisions and Coulomb excitation
 * Copyright (C) 2024-2026 Michael Reese
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * This program is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with this program.  If not, see <https://www.gnu.org/licenses/>.
 */

/+ Coulomb and nuclear excitation: coupled equations for the amplitudes of all nuclear states
 +
 +    i*hbar * da_r/dtau = sum_s <r|V(tau)|s> exp(i*(E_r-E_s)*tau/hbar) a_s
 +
 + where tau is the proper time of the excited nucleus and V its interaction with the electromagnetic 
 + field (see multipole module) of the collision partner. 
 +
 + Nuclear excitation is optional. The surface of the nucleus is described by R + sum_mu delta(lambda,mu) * Y*(lambda,mu). An optical 
 + potential U(r) = V(r)-i*W(r) that follows this surface has the additional part
 +
 +    -dU/dr * sum_mu delta(lambda,mu) * Y*(lambda,mu)(direction of the collision partner)
 +
 + in first order of the deformation length delta. It has the same structure as the electric multipoles, so it only adds another 
 + term to V(tau). This term isn't hermitian because of W. U and the distance are defined in the center of mass system. 
 + -dU/dr can be replaced by another function, for all transitions or for some of them (TransitionPotential).
 + The undeformed potential is a common factor of all amplitudes and not included here (see absorption module).
 +/
module excitation;

import std.math;
import std.complex;
import kinematics;
import trajectory;
import dynamics;
import multipole;
import absorption : LocalPotential, TransitionPotential;
static import winther_alder;

struct Level
{
	double E;    // excitation energy [MeV]
	int    twoI; // two times the spin 
	int    parity = 0; // +1 or -1, 0 if unknown
}

/+ Reduced matrix element <from||M(E lambda)||to> [e*fm^lambda] or <from||M(M lambda)||to> [muN*fm^(lambda-1)]
 +
 + Wigner-Eckart theorem as in the books of Alder and Winther:
 +   <I1,M1|M(mu)|I2,M2> = (-1)^(I1-M1) * 3j(I1 lambda I2; -M1 mu M2) * <I1||M||I2>
 + i.e.  B(I1->I2) = <I1||M||I2>^2 / (2*I1+1)
 +
 + All matrix elements are real and <I2||M||I1> = (-1)^(I1-I2) <I1||M||I2>. 
 + from and to can be the same level (static moments).
 +/
struct MatrixElement
{
	int           from, to; // indices of the levels
	Multipolarity pole;
	double        value;
	/// value in units of [e*fm^lambda]
	double internal_value() const { return pole.type == 'M' ? value*NatureConstants.muN : value; }
}

/+ Reduced matrix element <from||delta(lambda)||to> [fm] of the deformation length, same conventions as in MatrixElement.
 + It is the usual deformation length (beta*R) if the spin of the level "from" is 0.
 +/
struct DeformationLength
{
	int from, to, lambda;
	double value;
}

/// radial shape of the nuclear excitation for one transition, or for all transitions without their own shape if lambda is 0
struct TransitionShape
{
	int from, to, lambda;
	TransitionPotential potential;
}

/// a nucleus with its levels. Level 0 is the initial state.
struct Nucleus
{
	Level[]         levels;
	MatrixElement[] matrix_elements;
	DeformationLength[] deformation_lengths; // only needed for nuclear excitation, if they are different from the default
	TransitionShape[]   transition_shapes;   // only needed for nuclear excitation, if it doesn't follow the derivative of the optical potential
	size_t          n_giant; // the last n_giant levels belong to the giant dipole resonance, see giant_dipole module

	/// all levels without the giant dipole resonance
	const(Level)[] low_levels() const { return levels[0..$-n_giant]; }

	/+ Reduced deformation length [fm] for one of the matrix elements. By default, protons and neutrons move together: a charged 
	 + sphere with radius R and deformation length delta has the multipole moment 3/(4*pi)*Z*R^(lambda-1)*delta.
	 + This is not possible for lambda=1, because it would only move the whole nucleus.
	 +/
	double deformation_length(size_t i, int A, int Z) const {
		auto me = matrix_elements[i];
		if (me.pole.type != 'E') return 0;
		foreach(d;deformation_lengths) if (d.lambda == me.pole.lambda) {
			if (d.from == me.from && d.to == me.to) return d.value;
			if (d.from == me.to && d.to == me.from) return d.value * (((levels[d.from].twoI-levels[d.to].twoI)/2) % 2 ? -1 : 1);
		}
		if (me.pole.lambda == 1) return 0;
		return 4*PI*me.value/(3*Z*nuclear_radius(A)^^(me.pole.lambda-1));
	}
	/// radial shape of the nuclear excitation for one of the matrix elements, null for the derivative of the optical potential
	const(TransitionPotential) transition_potential(size_t i) const {
		auto me = matrix_elements[i];
		foreach(s;transition_shapes) if (s.lambda == me.pole.lambda && same_transition(s, me)) return s.potential;
		foreach(s;transition_shapes) if (s.lambda == 0) return s.potential;
		return null;
	}
	private static bool same_transition(A,B)(A a, B b) { return (a.from == b.from && a.to == b.to) || (a.from == b.to && a.to == b.from); }

	static double nuclear_radius(int A) { return 1.2*cbrt(cast(double)A); }

	void check() const {
		import std.format, std.exception;
		enforce(levels.length > 0, "no levels defined");
		foreach(i,me;matrix_elements) with(me) {
			string name = format("matrix element %s:%s:%s", from, to, pole);
			enforce(from >= 0 && to >= 0 && from < levels.length && to < levels.length, name ~ ": level does not exist");
			int i1 = levels[from].twoI, i2 = levels[to].twoI, l = 2*pole.lambda;
			enforce(pole.lambda > 0 && (i1+i2+l) % 2 == 0 && l <= i1+i2 && l >= abs(i1-i2), 
				name ~ ": not possible with the spins of these levels");
			int parity = from == to ? 1 : levels[from].parity*levels[to].parity;
			enforce(parity == 0 || parity == pole.parity, name ~ ": not possible with the parities of these levels");
			foreach(other;matrix_elements[0..i]) 
				enforce(other.pole != pole || !((other.from == from && other.to == to) || (other.from == to && other.to == from)),
					name ~ ": defined more than once");
		}
		foreach(d;deformation_lengths) with(d) {
			enforce(has_matrix_element(d), format("deformation length %s:%s:E%s: there is no matrix element for this transition (it can be 0)", from, to, lambda));
		}
		foreach(i,s;transition_shapes) {
			string name = s.lambda ? format("transition potential %s:%s:E%s", s.from, s.to, s.lambda) : "transition potential for all transitions";
			enforce(s.lambda == 0 || has_matrix_element(s), name ~ ": there is no matrix element for this transition (it can be 0)");
			foreach(other;transition_shapes[0..i]) enforce(other.lambda != s.lambda || (s.lambda && !same_transition(other, s)), name ~ ": defined more than once");
		}
	}
	private bool has_matrix_element(T)(T t) const {
		foreach(me;matrix_elements) if (me.pole == Multipolarity('E',t.lambda) && same_transition(me, t)) return true;
		return false;
	}
}

/// parameters of the numerical solution
struct ExcitationSettings
{
	double accuracy;     // absolute accuracy of the amplitudes, default is 1e-12, 1e-10 with nuclear excitation, or 1e-9 with the giant dipole resonance. Probabilities below accuracy^2 are only noise
	double window   = 1;     // scale factor for the integration time
}

struct ExcitationResult
{
	double[] level_probability; // excitation probability of each level
	double[] state_probability; // same for each magnetic substate. All M of level 0 come first, starting with M=-I, then level 1, ...
	Complex!double[][] amplitudes; // [initial M-substate of level 0][state]
}

class CoupledChannels
{
	private {
		struct Substate { int level, twoM; }
		struct Coupling { // V_rs contains e^2*S[pole][mu_index]*factor, V_sr the complex conjugate of that.
		                  // Same for the nuclear part, with the deformation length in nuclear_factor
			int r, s, pole, mu_index;
			double factor, nuclear_factor, omega; // omega = (E_r-E_s)/hbar
			bool hermitian_partner;
			size_t shape; // index in shapes
		}
		CollisionDynamics  dyn;
		int                n;  // index of the excited nucleus (0=projectile, 1=target)
		const Nucleus      nucleus;
		Substate[]         states;
		Coupling[]         couplings;
		MultipoleExpansion expansion;
		Complex!double[][] S;
		const LocalPotential potential; // for nuclear excitation
		const(TransitionPotential)[] shapes = [null]; // radial shapes of the nuclear excitation, null is the derivative of the potential
		double[2][]        dU;     // their values
		int                n_initial; // number of magnetic substates of the initial level
		double             t0, tau0, t_max;
	}

	/// n is the index of the excited nucleus (0=projectile, 1=target). Nuclear excitation is included if there is a potential
	this(CollisionDynamics dyn, int n, const Nucleus nucleus, const LocalPotential potential = LocalPotential()) {
		import gsl_import;
		import std.algorithm;
		nucleus.check();
		this.dyn     = dyn;
		this.n       = n;
		this.nucleus = nucleus;
		this.potential = potential;
		int[] first_state;
		foreach(i,level;nucleus.levels) {
			first_state ~= cast(int)states.length;
			for (int twoM = -level.twoI; twoM <= level.twoI; twoM += 2) states ~= Substate(cast(int)i,twoM);
		}
		n_initial = nucleus.levels[0].twoI+1;

		Multipolarity[] poles;
		foreach(me;nucleus.matrix_elements) if (!poles.canFind(me.pole)) poles ~= me.pole;
		expansion = MultipoleExpansion(poles);
		S         = expansion.allocate();

		foreach(i,me;nucleus.matrix_elements) {
			auto   transition = nucleus.transition_potential(i);
			size_t shape      = 0;
			while (shape < shapes.length && shapes[shape] !is transition) ++shape;
			if (shape == shapes.length) shapes ~= transition;
			// r is a substate of level "to", s is a substate of level "from"
			int Ir = nucleus.levels[me.to].twoI, Is = nucleus.levels[me.from].twoI, l = me.pole.lambda;
			double sign    = ((Ir-Is)/2) % 2 ? -1 : 1; // <r||M||s> = sign*<s||M||r>
			double reduced = sign*me.internal_value;
			double length  = potential.empty ? 0 : sign*nucleus.deformation_length(i, n == 0 ? dyn.tps.Ap : dyn.tps.At, n == 0 ? dyn.tps.Zp : dyn.tps.Zt);
			foreach(r;first_state[me.to]..first_state[me.to]+Ir+1) foreach(s;first_state[me.from]..first_state[me.from]+Is+1) {
				int Mr = states[r].twoM, Ms = states[s].twoM, mu = (Mr-Ms)/2;
				if (abs(mu) > l) continue;
				double factor = (((Ir-Mr)/2) % 2 ? -1 : 1) * gsl_sf_coupling_3j(Ir,2*l,Is, -Mr,2*mu,Ms);
				if (factor*reduced == 0 && factor*length == 0) continue;
				couplings ~= Coupling(r, s, cast(int)poles.countUntil(me.pole), l+mu, factor*reduced, factor*length,
				                      (nucleus.levels[me.to].E-nucleus.levels[me.from].E)/NatureConstants.hbar, me.from != me.to, shape);
			}
		}
		dU = new double[2][shapes.length];
	}

	/+ The interaction is switched on and off smoothly far away from the collision partner, because a 
	 + sudden start would excite the nucleus. The function is 1 for |x|<1/2, 0 for |x|>1 
	 +/
	private static double switch_function(double x) {
		double s = 2*fabs(x)-1;
		if (s <= 0) return 1;
		if (s >= 1) return 0;
		return 1/(1+exp(1/(1-s)-1/s));
	}

	/+ Layout of ys: real and imaginary parts of all amplitudes for the first initial 
	 + substate, then the same for the next initial substate, .... The last element is the thomas_angle
	 +/
	private int ode(double t, const(double)* ys, double *dydts) {
		size_t N     = states.length;
		size_t dim   = 2*N*n_initial+1;
		auto   frame = dyn.rest_frame(n, t);
		dydts[0..dim] = 0;
		dydts[dim-1] = frame.omega_thomas;
		double strength = switch_function((t-t0)/t_max) * NatureConstants.ahc/NatureConstants.hbar * frame.dtaudt;
		if (strength == 0) return 0;
		expansion.calculate(dyn, n, frame, ys[dim-1], S);

		double cos_theta, phi_r;
		if (!potential.empty) {
			// direction of the other nucleus relative to the non-rotating axes
			double rate;
			Vec    r = dyn.partner_cm(n, t, rate);
			double R = r.length, ct = cos(ys[dim-1]), st = sin(ys[dim-1]);
			double factor = switch_function((t-t0)/t_max)/NatureConstants.hbar*rate;
			foreach(i,shape;shapes) {
				dU[i]    = shape is null ? potential.derivative(R) : shape(R);
				dU[i][] *= factor;
			}
			cos_theta = fmax(-1, fmin(1, (ct*r[0]+st*r[1])/R));
			phi_r     = ct*r[1]-st*r[0] < 0 ? PI : 0;
		}
		foreach(ref cpl;couplings) {
			double phi = cpl.omega*(frame.tau-tau0);
			auto   e   = complex(cos(phi),sin(phi));
			// Q = V_rs/(i*hbar) * exp(i*omega*tau), P is the same for V_sr
			auto Q = S[cpl.pole][cpl.mu_index] * e * complex(0,-cpl.factor*strength);
			auto P = -Q.conj;
			if (cpl.nuclear_factor != 0 && (dU[cpl.shape][0] != 0 || dU[cpl.shape][1] != 0)) {
				int  l = expansion.poles[cpl.pole].lambda;
				auto X = Ylm(l, cpl.mu_index-l, cos_theta, phi_r).conj * e * cpl.nuclear_factor;
				auto f = complex(dU[cpl.shape][1], dU[cpl.shape][0]); // = i*d(V-i*W)/dr
				Q += f*X;
				P += f*X.conj;
			}
			foreach(i;0..n_initial) {
				auto y  = ys    + 2*N*i;
				auto dy = dydts + 2*N*i;
				size_t r = 2*cpl.r, s = 2*cpl.s;
				dy[r]   += Q.re*y[s] - Q.im*y[s+1];
				dy[r+1] += Q.re*y[s+1] + Q.im*y[s];
				if (cpl.hermitian_partner) {
					dy[s]   += P.re*y[r]   - P.im*y[r+1];
					dy[s+1] += P.re*y[r+1] + P.im*y[r];
				}
			}
		}
		return 0;
	}
	private extern(C) static int gsl_ode(double t, const(double)* ys, double *dydts, void* params) {
		return (cast(CoupledChannels)params).ode(t,ys,dydts);
	}

	/// Nuclear excitation and the fast oscillations of the giant dipole resonance need more time
	private double default_accuracy() const { return nucleus.n_giant ? 1e-9 : potential.empty ? 1e-12 : 1e-10; }

	/// solve the coupled equations
	ExcitationResult run(ExcitationSettings settings = ExcitationSettings()) {
		import gsl_import;

		auto approach = closest_approach(dyn.worldlines[0], dyn.worldlines[1]);
		t0 = approach.t;
		auto frame = dyn.rest_frame(n, t0);
		tau0 = frame.tau;

		// The integration has to cover many times the collision time and also many
		// periods of the slowest transition. All times are in the simulation frame
		auto   beta = dyn.init_beta();
		double v    = (beta[0]-beta[1])*NatureConstants.c;
		double omega_min = double.infinity;
		foreach(ref cpl;couplings) if (cpl.omega != 0) omega_min = fmin(omega_min, fabs(cpl.omega));
		t_max = 50*approach.distance/v;
		if (omega_min < double.infinity) t_max = fmax(t_max, 10*2*PI/omega_min*frame.g);
		t_max *= settings.window;
		double available = dyn.worldlines[0].points[$-1].t*0.5;
		if (t_max > available) t_max = available;

		size_t N   = states.length;
		size_t dim = 2*N*n_initial+1;
		auto step    = gsl_odeiv2_step_alloc(gsl_odeiv2_step_rk8pd, dim);
		auto control = gsl_odeiv2_control_y_new(isNaN(settings.accuracy) ? default_accuracy : settings.accuracy, 0.0);
		auto evolve  = gsl_odeiv2_evolve_alloc(dim);
		scope(exit) {
			gsl_odeiv2_evolve_free(evolve);
			gsl_odeiv2_control_free(control);
			gsl_odeiv2_step_free(step);
		}
		auto system = gsl_odeiv2_system(&gsl_ode, null, dim, cast(void*)this);
		auto ys = new double[dim];
		ys[] = 0;
		foreach(i;0..n_initial) ys[2*N*i+2*i] = 1;

		double t = t0-t_max, t_end = t0+t_max, h = double.infinity;
		while (t < t_end) {
			// never make steps so large that the collision could be missed
			auto f = dyn.rest_frame(n, t);
			h = fmin(h, 0.3*fmax(f.size, 0.1*fabs(t-t0)*v)/v);
			int status = gsl_odeiv2_evolve_apply(evolve, control, step, &system, &t, t_end, &h, ys.ptr);
			if (status != GSL_SUCCESS) {
				import std.format;
				throw new Exception(format("integration of the amplitudes failed at t=%s zs", t));
			}
		}

		ExcitationResult result;
		result.level_probability = new double[nucleus.levels.length];
		result.level_probability[] = 0;
		result.state_probability = new double[N];
		result.state_probability[] = 0;
		foreach(i;0..n_initial) {
			result.amplitudes ~= new Complex!double[N];
			foreach(s;0..N) {
				auto a = complex(ys[2*(N*i+s)], ys[2*(N*i+s)+1]);
				result.amplitudes[$-1][s] = a;
				result.state_probability[s]                  += a.sqAbs/n_initial; // average over initial states
				result.level_probability[states[s].level] += a.sqAbs/n_initial;
			}
		}
		return result;
	}
}

/+ Analytic first order probability to excite the given level directly from level 0. 
 + See winther_alder module.
 +/
double winther_alder_probability(const Nucleus nucleus, int level, double beta, double b, double Z_source) {
	return winther_alder_sum!(winther_alder.excitation_probability)(nucleus, level, beta, b, Z_source);
}
/// sum over the states of the giant dipole resonance
double winther_alder_probability_giant(const Nucleus nucleus, double beta, double b, double Z_source) {
	double sum = 0;
	foreach(l;nucleus.low_levels.length..nucleus.levels.length) sum += winther_alder_probability(nucleus, cast(int)l, beta, b, Z_source);
	return sum;
}
/// Analytic cross section [fm^2], integrated over all impact parameters larger than b
double winther_alder_cross_section(const Nucleus nucleus, int level, double beta, double b, double Z_source) {
	return winther_alder_sum!(winther_alder.cross_section)(nucleus, level, beta, b, Z_source);
}
private double winther_alder_sum(alias f)(const Nucleus nucleus, int level, double beta, double b, double Z_source) {
	double sum = 0;
	double dE  = nucleus.levels[level].E-nucleus.levels[0].E;
	if (level == 0 || dE <= 0) return double.nan;
	// there is no interference between different multipolarities as long as the magnetic substates are not observed 
	foreach(me;nucleus.matrix_elements) {
		if ((me.from == 0 && me.to == level) || (me.to == 0 && me.from == level)) 
			sum += f(me.pole, me.internal_value^^2/(nucleus.levels[0].twoI+1), beta, b, dE, Z_source);
	}
	return sum;
}

version(unittest) {
	import std.algorithm : cartesianProduct;
	import std.array     : array;
	import std.parallelism : parallel; // the tests take some time, so run independent cases in parallel
	import absorption : WoodsSaxon;
	private ExcitationResult excite(string mode, TrajectoryParameters tps, int n, const Nucleus nucleus, double accuracy = 1e-11) {
		auto dyn = simulate(mode, tps, 1e-9, 1e6);
		return new CoupledChannels(dyn, n, nucleus).run(ExcitationSettings(accuracy));
	}
	// levels and matrix elements (partly invented) with electric, magnetic and diagonal transitions and an initial spin
	private Nucleus complicated_nucleus() {
		return Nucleus([Level(0,3), Level(0.3,5), Level(0.8,7), Level(1.1,1)],
		               [MatrixElement(0,1,Multipolarity('E',2),80), MatrixElement(0,1,Multipolarity('M',1),2),
		                MatrixElement(1,2,Multipolarity('E',2),90), MatrixElement(0,2,Multipolarity('E',2),40),
		                MatrixElement(0,3,Multipolarity('E',1),0.3),MatrixElement(1,1,Multipolarity('E',2),-70),
		                MatrixElement(0,0,Multipolarity('M',1),3),  MatrixElement(1,3,Multipolarity('M',2),50)]);
	}
}
unittest { // small excitation on a straight line has to agree with the analytic amplitudes by Winther and Alder
	foreach(args;parallel(cartesianProduct([0,1],[0.1,0.9],['E','M'],[1,2,3]).array, 1)) {
		int n = args[0], l = args[3];
		double beta = args[1];
		auto pole = Multipolarity(cast(char)args[2],l);
		auto tps  = TrajectoryParameters(80,197,36,79,beta,20);
		auto nuc  = Nucleus([Level(0,0),Level(1,2*l)], [MatrixElement(0,1,pole,1e-3)]);
		double Z  = n == 0 ? tps.Zt : tps.Zp;
		auto r    = excite("straightline", tps, n, nuc, 1e-14);
		assert(isClose(r.level_probability[1], winther_alder_probability(nuc,1,beta,tps.b_recoil,Z), 1e-4));
		foreach(mu;-l..l+1) {
			auto wa = winther_alder.integrated_field(pole, mu, beta, tps.b_recoil, 1, Z, n)
			          * complex(0, -nuc.matrix_elements[0].internal_value*(l%2 ? -1 : 1)/sqrt(2.0*l+1));
			assert(abs(r.amplitudes[0][1+l+mu]-wa) < 1e-4*sqrt(r.level_probability[1]));
		}
	}
}
unittest { // conservation of probability
	foreach(mode;parallel(modes.dup, 1)) {
		auto r = excite(mode, TrajectoryParameters(80,197,36,79,0.12,15), 0, complicated_nucleus);
		double sum = 0;
		foreach(p;r.level_probability) sum += p;
		assert(isClose(sum, 1, 1e-8));
		assert(r.level_probability[1] > 0.01);
	}
}
unittest { // Lorentz invariance: even the population of magnetic substates is the same if calculated in lab and cm system
	foreach(args;parallel(cartesianProduct([0.12,0.8],[0,1]).array, 1)) {
		double beta = args[0];
		int n = args[1];
		auto tps = TrajectoryParameters(80,197,36,79,beta,15);
		auto lab = excite("relativistic", tps, n, complicated_nucleus);
		tps.frame = ReferenceFrame.cm;
		auto cm  = excite("relativistic", tps, n, complicated_nucleus);
		foreach(i;0..lab.state_probability.length) assert(fabs(lab.state_probability[i]-cm.state_probability[i]) < 1e-6);
	}
}
unittest { // Galilei invariance of the classical model (not fulfilled if the magnetic force is considered in the trajectory)
	auto tps = TrajectoryParameters(80,197,36,79,0.3,15);
	auto lab = excite("classical", tps, 0, complicated_nucleus);
	tps.frame = ReferenceFrame.cm;
	auto cm  = excite("classical", tps, 0, complicated_nucleus);
	foreach(i;0..lab.state_probability.length) assert(fabs(lab.state_probability[i]-cm.state_probability[i]) < 1e-6);
}
unittest { 
	/+ At high energy the relativistic simulation approaches the straight line result by Winther and Alder, 
	 + the difference is proportional to 1/gamma. (The matrix element is small to exclude higher order excitation)
	 +/
	foreach(args;parallel(cartesianProduct([0,1],[Multipolarity('E',1), Multipolarity('E',2), Multipolarity('M',1)]).array, 1)) {
		int  n    = args[0];
		auto pole = args[1];
		double[2] deviation;
		foreach(i,g;[2.0,6.0]) {
			auto tps = TrajectoryParameters(80,197,36,79,sqrt(1-1/(g*g)),20);
			auto nuc = Nucleus([Level(0,0),Level(0.6,2*pole.lambda)], [MatrixElement(0,1,pole,0.01)]);
			double wa = winther_alder_probability(nuc, 1, tps.beta, tps.b_recoil, n == 0 ? tps.Zt : tps.Zp);
			deviation[i] = fabs(excite("relativistic", tps, n, nuc, 1e-13).level_probability[1]/wa-1);
		}
		assert(deviation[0] < 0.01 && deviation[1] < 0.002);
		if (pole.type == 'E') assert(deviation[1] < deviation[0]/3);
	}
}
unittest { 
	/+ Relativistic and classical excitation agree at low energy, the difference is proportional to beta^2. 
	 + The level energy is chosen such that the adiabaticity parameter xi = a*dE/(hbar*v) and
	 + the shape of the trajectory don't depend on beta.
	 +/
	foreach(args;parallel(cartesianProduct(["classical","magnetic"],[Multipolarity('E',1), Multipolarity('E',2), Multipolarity('M',1)]).array, 1)) {
		string mode = args[0];
		auto   pole = args[1];
		double[2] deviation;
		foreach(i,beta;[0.02,0.04]) {
			auto tps = TrajectoryParameters(12,197,6,79,beta,0);
			tps.b    = 2*tps.a;
			auto nuc = Nucleus([Level(0,0),Level(0.3*NatureConstants.hc*beta/tps.a,2*pole.lambda)], [MatrixElement(0,1,pole,0.1)]);
			double r = excite("relativistic", tps, 0, nuc, 1e-14).level_probability[1];
			double k = excite(mode,           tps, 0, nuc, 1e-14).level_probability[1];
			deviation[i] = k/r-1;
		}
		assert(fabs(deviation[0]) < 3*0.02^^2);
		assert(isClose(deviation[1]/deviation[0], 4, 0.05));
	}
}
unittest { 
	/+ Nuclear excitation, exact solution: if all levels of a rotor have the energy 0, its axis xi doesn't move during the collision. The 
	 + amplitude for any orientation is exp(-i/hbar*int V(xi) dt), and the amplitude of a level its projection on Y(I,M)(xi)
	 +/
	import std.algorithm : min;
	enum double delta = 0.9, b = 8.5;
	Nucleus nuc;
	foreach(I;0..7) nuc.levels ~= Level(0,4*I); // spins 0,2,4,...
	double sign(int n) { return n%2 ? -1 : 1; }
	foreach(i;0..nuc.levels.length) foreach(j;i..min(i+2,nuc.levels.length)) {
		import gsl_import;
		int I = 2*cast(int)i, J = 2*cast(int)j;
		if (J == 0) continue;
		double Y = sign(I)*sqrt((2*I+1)*5*(2*J+1)/(4*PI))*gsl_sf_coupling_3j(2*I,4,2*J,0,0,0); // <I||Y2||J>
		nuc.matrix_elements     ~= MatrixElement(cast(int)i,cast(int)j,Multipolarity('E',2),0);
		nuc.deformation_lengths ~= DeformationLength(cast(int)i,cast(int)j,2,delta*sqrt(4*PI/5)*Y);
	}
	auto U = LocalPotential([new WoodsSaxon(40,8.5,0.7)], [new WoodsSaxon(30,9,0.8)]);
	foreach(n;0..2) foreach(frame;[ReferenceFrame.lab, ReferenceFrame.cm]) {
		auto tps = TrajectoryParameters(40,60,20,28,0.5,b,frame,false);
		auto dyn = simulate("straightline", tps, 1e-9, 1e6);
		auto r   = new CoupledChannels(dyn, n, nuc, U).run(ExcitationSettings(1e-10));

		// F[mu] = 1/hbar * int dt dU/dr * Y*(2,mu)(direction of the partner)
		Complex!double[5] F = complex(0.0,0.0);
		double v = dyn.closing_velocity_cm;
		foreach(k;-400..401) {
			double z = 0.1*k*(n == 0 ? -1 : 1), R = hypot(b,z);
			auto   d = U.derivative(R);
			foreach(mu;-2..3) F[mu+2] += Ylm(2,mu,z/R,n == 0 ? PI : 0).conj * complex(d[0],-d[1]) * (0.1/v/NatureConstants.hbar);
		}
		auto x = new double[40], w = new double[40];
		gauss_legendre(x, w);
		size_t state = 0;
		double sum = 0;
		foreach(level;nuc.levels[0..4]) foreach(M;-level.twoI/2..level.twoI/2+1) {
			auto a = complex(0.0,0.0);
			foreach(i;0..40) foreach(j;0..40) {
				double phi = 2*PI*j/40;
				auto   V   = complex(0.0,0.0);
				foreach(mu;-2..3) V += F[mu+2]*Ylm(2,mu,x[i],phi)*(-delta*sqrt(4*PI/5));
				auto   e   = V*complex(0,-1);
				a += Ylm(level.twoI/2,M,x[i],phi).conj * exp(e.re)*complex(cos(e.im),sin(e.im)) * (w[i]*2*PI/40/sqrt(4*PI));
			}
			assert(abs(r.amplitudes[0][state]-a) < 1e-5);
			sum += a.sqAbs;
			++state;
		}
		assert(r.level_probability[2] > 1e-3 && fabs(sum-1) > 0.1); // the absorptive part doesn't conserve the probability
	}
}
unittest { // nuclear and Coulomb excitation: independent of the reference frame. Without a potential nothing changes
	auto nuc = complicated_nucleus;
	auto U   = LocalPotential([new WoodsSaxon(60,11.5,0.7)], [new WoodsSaxon(50,11.5,0.7)]);
	foreach(args;parallel(cartesianProduct(["classical","relativistic"],[0,1]).array, 1)) {
		int n = args[1];
		auto tps = TrajectoryParameters(80,197,36,79,0.5,13.5);
		auto dyn = simulate(args[0], tps, 1e-9, 1e6);
		auto run = (CollisionDynamics d, LocalPotential U) => new CoupledChannels(d, n, nuc, U).run(ExcitationSettings(1e-10));
		auto lab = run(dyn, U), coulomb = run(dyn, LocalPotential()), zero = run(dyn, LocalPotential([new WoodsSaxon(0,11.5,0.7)]));
		tps.frame = ReferenceFrame.cm;
		auto cm  = run(simulate(args[0], tps, 1e-9, 1e6), U);
		foreach(i,P;lab.level_probability) {
			// the axes of the two systems are slightly rotated relative to each other
			assert(fabs(P-cm.level_probability[i]) < 1e-5);
			assert(coulomb.level_probability[i] == zero.level_probability[i] || fabs(coulomb.level_probability[i]-zero.level_probability[i]) < 1e-9);
		}
		assert(fabs(lab.level_probability[1]/coulomb.level_probability[1]-1) > 0.05);
	}
}
unittest { // transition potentials: the derivative of the optical potential gives the same result. Otherwise only their own transitions change
	auto U = LocalPotential([new WoodsSaxon(50,11.5,0.7)], [new WoodsSaxon(60,11.5,0.7)]);
	double[] r, V, W, zero;
	foreach(i;0..601) { r ~= 0.05*i; V ~= -60*U.absorptive[0].derivative(r[$-1])/50; W ~= -U.absorptive[0].derivative(r[$-1]); zero ~= 0; }
	auto same = new TransitionPotential(r, V, W), nothing = new TransitionPotential(r, zero, zero);
	auto nuc  = Nucleus([Level(0,0,1),Level(0.6,4,1),Level(1.5,6,-1)], [MatrixElement(0,1,Multipolarity('E',2),40),MatrixElement(0,2,Multipolarity('E',3),300)]);
	auto dyn  = simulate("relativistic", TrajectoryParameters(80,197,36,79,0.5,13.5), 1e-9, 1e6);
	auto run  = (TransitionShape[] shapes, LocalPotential U) { 
		auto n = nuc; 
		n.transition_shapes = shapes; 
		return new CoupledChannels(dyn, 0, n, U).run(ExcitationSettings(1e-10)).level_probability; 
	};
	auto normal = run([], U), coulomb = run([], LocalPotential());
	foreach(P;[run([TransitionShape(0,0,0,same)], U), run([TransitionShape(0,0,0,nothing),TransitionShape(1,0,2,same),TransitionShape(0,2,3,same)], U)])
		foreach(i;0..3) assert(fabs(P[i]-normal[i]) < 1e-7);
	auto none = run([TransitionShape(0,0,0,nothing)], U), only2 = run([TransitionShape(0,2,3,nothing)], U);
	foreach(i;0..3) assert(fabs(none[i]-coulomb[i]) < 1e-9);
	assert(fabs(normal[2]/coulomb[2]-1) > 0.1 && isClose(only2[1], normal[1], 1e-2) && isClose(only2[2], coulomb[2], 1e-2));
	import std.exception;
	assertThrown(run([TransitionShape(0,1,3,same)], U));
	assertThrown(run([TransitionShape(0,1,2,same),TransitionShape(1,0,2,same)], U));
	assertThrown(run([TransitionShape(0,0,0,same),TransitionShape(0,0,0,same)], U));
}
unittest { // default for the deformation length
	auto nuc = Nucleus([Level(0,0),Level(0.6166,4),Level(1,2)], [MatrixElement(0,1,Multipolarity('E',2),61.8),MatrixElement(0,2,Multipolarity('E',1),1),MatrixElement(1,2,Multipolarity('E',1),1)]);
	double R = 1.2*cbrt(80.0);
	assert(isClose(3/(4*PI)*36*R*nuc.deformation_length(0,80,36), 61.8) && nuc.deformation_length(1,80,36) == 0);
	nuc.deformation_lengths = [DeformationLength(1,0,2,1.3), DeformationLength(2,1,1,0.2)];
	nuc.check();
	assert(nuc.deformation_length(0,80,36) == 1.3 && nuc.deformation_length(2,80,36) == -0.2);
	import std.exception;
	nuc.deformation_lengths ~= DeformationLength(0,1,3,1);
	assertThrown(nuc.check());
}
