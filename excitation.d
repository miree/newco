/+ Coulomb excitation: coupled equations for the amplitudes of all nuclear states
 +
 +    i*hbar * da_r/dtau = sum_s <r|V(tau)|s> exp(i*(E_r-E_s)*tau/hbar) a_s
 +
 + where tau is the proper time of the excited nucleus and V its interaction with the electromagnetic 
 + field (see multipole module) of the collision partner. 
 +/
module excitation;

import std.math;
import std.complex;
import kinematics;
import trajectory;
import dynamics;
import multipole;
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

/// a nucleus with its levels. Level 0 is the initial state.
struct Nucleus
{
	Level[]         levels;
	MatrixElement[] matrix_elements;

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
	}
}

/// parameters of the numerical solution
struct ExcitationSettings
{
	double accuracy = 1e-12; // absolute accuracy of the amplitudes. Probabilities below accuracy^2 are only noise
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
		struct Coupling { // V_rs contains e^2*S[pole][mu_index]*factor, V_sr the complex conjugate of that
			int r, s, pole, mu_index;
			double factor, omega; // omega = (E_r-E_s)/hbar
			bool hermitian_partner;
		}
		CollisionDynamics  dyn;
		int                n;  // index of the excited nucleus (0=projectile, 1=target)
		const Nucleus      nucleus;
		Substate[]         states;
		Coupling[]         couplings;
		MultipoleExpansion expansion;
		Complex!double[][] S;
		int                n_initial; // number of magnetic substates of the initial level
		double             t0, tau0, t_max;
	}

	/// n is the index of the excited nucleus (0=projectile, 1=target)
	this(CollisionDynamics dyn, int n, const Nucleus nucleus) {
		import gsl_import;
		import std.algorithm;
		nucleus.check();
		this.dyn     = dyn;
		this.n       = n;
		this.nucleus = nucleus;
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

		foreach(me;nucleus.matrix_elements) {
			// r is a substate of level "to", s is a substate of level "from"
			int Ir = nucleus.levels[me.to].twoI, Is = nucleus.levels[me.from].twoI, l = me.pole.lambda;
			double reduced = me.internal_value * (((Ir-Is)/2) % 2 ? -1 : 1); // = <r||M||s>
			foreach(r;first_state[me.to]..first_state[me.to]+Ir+1) foreach(s;first_state[me.from]..first_state[me.from]+Is+1) {
				int Mr = states[r].twoM, Ms = states[s].twoM, mu = (Mr-Ms)/2;
				if (abs(mu) > l) continue;
				double factor = (((Ir-Mr)/2) % 2 ? -1 : 1) * gsl_sf_coupling_3j(Ir,2*l,Is, -Mr,2*mu,Ms) * reduced;
				if (factor == 0) continue;
				couplings ~= Coupling(r, s, cast(int)poles.countUntil(me.pole), l+mu, factor, 
				                      (nucleus.levels[me.to].E-nucleus.levels[me.from].E)/NatureConstants.hbar, me.from != me.to);
			}
		}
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
		foreach(ref cpl;couplings) {
			double phi = cpl.omega*(frame.tau-tau0);
			// Q = V_rs/(i*hbar) * exp(i*omega*tau)
			auto Q = S[cpl.pole][cpl.mu_index] * complex(cos(phi),sin(phi)) * complex(0,-cpl.factor*strength);
			foreach(i;0..n_initial) {
				auto y  = ys    + 2*N*i;
				auto dy = dydts + 2*N*i;
				size_t r = 2*cpl.r, s = 2*cpl.s;
				dy[r]   += Q.re*y[s] - Q.im*y[s+1];
				dy[r+1] += Q.re*y[s+1] + Q.im*y[s];
				if (cpl.hermitian_partner) { // factor -conj(Q)
					dy[s]   += -Q.re*y[r]   - Q.im*y[r+1];
					dy[s+1] += -Q.re*y[r+1] + Q.im*y[r];
				}
			}
		}
		return 0;
	}
	private extern(C) static int gsl_ode(double t, const(double)* ys, double *dydts, void* params) {
		return (cast(CoupledChannels)params).ode(t,ys,dydts);
	}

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
		auto control = gsl_odeiv2_control_y_new(settings.accuracy, 0.0);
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
