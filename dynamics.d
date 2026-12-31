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

/// the different physics models of the collision and the solver for the equations of motion
module dynamics;

import std.math;
import kinematics;
import trajectory;

enum ReferenceFrame { lab, cm }

/+ trajectory-defining parameters
 +/
struct TrajectoryParameters
{
	int    Ap,At;   // mass number of projectile and target 
	int    Zp,Zt;   // atomic number of projectile and target
	double beta, b; // beta=v/c and impact parameter of the projectile in fm (femtometers)
	ReferenceFrame frame = ReferenceFrame.lab; // the simulation is done in this system
	bool   recoil_correction = true; // only for straight line trajectories: use b_recoil instead of b

	/// reduced mass [MeV/c^2]
	double reduced_mass() const { return NatureConstants.u*Ap*At/(Ap+At); }
	/// half distance of closest approach in a (classical) head-on collision [fm]
	double a() const { return Zp*Zt*NatureConstants.ahc/(reduced_mass*beta*beta); }
	/// impact parameter with the correction for the Coulomb deflection by Winther and Alder [fm]
	double b_recoil() const { return b + PI/2*a/gamma(beta); }
	/// velocity of the center of mass system in the lab system, in units of c
	double beta_cm() const { return gamma(beta)*Ap*beta/(gamma(beta)*Ap+At); }
}

/+ The (instantaneous) rest frame of one of the nuclei. The electromagnetic field 
 + of the other nucleus acts on the nuclear charges and currents in this system.
 +/
struct RestFrame
{
	double t;      // time in the simulation frame [zs]
	Vec    x;      // position of the nucleus in the simulation frame [fm]
	Vec    beta;   // velocity of the nucleus in the simulation frame [c]
	double g;      // Lorentz-factor of the rest frame (=1 in classical models)
	double tau;    // proper time [zs]
	double dtaudt;
	double omega_thomas; // Thomas precession: angular velocity [1/zs] (per simulation frame time) of non-rotating 
	                     // axes relative to the axes that are obtained by boosting the simulation frame 
	double size;   // length scale on which the external field varies [fm]
	Vec    accel = Vec([0,0]); // proper acceleration divided by c^2 [1/fm] (=0 in classical models)
}

/+ Base class of all physics models.
 + Particle 0 is the projectile, particle 1 is the target
 +/
abstract class CollisionDynamics
{
	enum double c = NatureConstants.c;

	double[2]            m;   // masses  [MeV/c^2]
	int[2]               q;   // charges in units of [elementary charge]
	TrajectoryParameters tps;
	WorldLine[2]         worldlines; // everything that is known about the trajectories so far

	/+ Radial component of the nuclear force [MeV/fm] as a function of the distance [fm] in the center of mass system,
	 + positive if repulsive. null if there is none
	 +/
	double delegate(double) nuclear_force;

	this(TrajectoryParameters tps) {
		m = [tps.Ap*NatureConstants.u, tps.At*NatureConstants.u];
		q = [tps.Zp, tps.Zt];
		this.tps = tps;
	}

	/// acceleration [fm/zs^2] of both particles
	abstract void acceleration(double t, in Vec[2] x, in Vec[2] v, out Vec[2] a);

	/+ Add the acceleration by the nuclear force F = dp/dt. It has a short range and acts between the surfaces, not between the centers. So 
	 + there is no retardation like in the electromagnetic field. Instead, the force depends on the distance at the 
	 + same time in the center of mass system, where optical potentials are defined, and is opposite for both nuclei. 
	 + Therefore the simulation has to be done in this system.
	 +/
	protected void add_nuclear_acceleration(in Vec[2] x, in Vec[2] v, ref Vec[2] a) {
		assert(tps.frame == ReferenceFrame.cm);
		Vec    r = x[0]-x[1];
		double R = r.length;
		Vec    F = r * (nuclear_force(R)/R);
		foreach(i;0..2) {
			Vec beta = v[i]/c;
			a[i] = a[i] + (F - beta*(beta*F)) * ((i == 0 ? 1 : -1)*c*c/(m[i]*gamma(beta.length)));
		}
	}

	/// initial velocities [c] of both particles in the simulation frame
	double[2] init_beta() {
		if (tps.frame == ReferenceFrame.lab) return [tps.beta, 0];
		double b_cm = tps.beta_cm;
		return [(tps.beta-b_cm)/(1-tps.beta*b_cm), -b_cm];
	}
	/// Lorentz factor used to estimate the length scale of the fields
	protected double field_gamma(in Vec v1, in Vec v2) {
		return fmax(gamma(v1.length/c), gamma(v2.length/c));
	}

	/// initial values. The undisturbed particles would meet at x=0 at t=0
	double[10] init_ys(double t1) {
		auto beta = init_beta();
		double b  = impact_parameter();
		return 
			[t1*beta[0]*c,  b/2,   //  x1,y1
			 t1*beta[1]*c, -b/2,   //  x2,y2
			 beta[0]*c, 0,         // vx1,vy1
			 beta[1]*c, 0,         // vx2,vy2
			 t1/gamma(beta[0]),    // proper time tau1
			 t1/gamma(beta[1])     // proper time tau2
		    ];
	}
	double impact_parameter() { return tps.b; }

	int ode(double t, const(double)* ys, double *dydts) {
		// unpack quantities from input array
		Vec[2] x = [Vec(ys[0..2]), Vec(ys[2..4])];
		Vec[2] v = [Vec(ys[4..6]), Vec(ys[6..8])];
		Vec[2] a;
		acceleration(t, x, v, a);
		if (nuclear_force) add_nuclear_acceleration(x, v, a);
		// pack calculated results to output array
		dydts[0..2] = v[0].data;
		dydts[2..4] = v[1].data;
		dydts[4..6] = a[0].data;
		dydts[6..8] = a[1].data;
		dydts[8] = 1.0/gamma(v[0].length/c);
		dydts[9] = 1.0/gamma(v[1].length/c);
		return 0;
	}

	/+ Upper limit for the step size, a small fraction of the time in which the fields change. 
	 + This makes sure that interpolation between supporting points is as accurate as the points itself.
	 +/
	double max_step(const(double)* ys) {
		Vec    r  = Vec(ys[0..2]) - Vec(ys[2..4]);
		Vec    v1 = Vec(ys[4..6]), v2 = Vec(ys[6..8]);
		Vec    v  = v1-v2;
		double parallel      = r*v/v.length;
		double perpendicular = cross(r,v)/v.length/field_gamma(v1,v2);
		return 0.04*hypot(parallel,perpendicular)/(v1.length+v2.length);
	}

	/// velocity of the center of mass system [c] in the simulation frame
	private double beta_cm_simulation() const { return tps.frame == ReferenceFrame.lab ? tps.beta_cm : 0; }

	/// distance [fm] of the particles at the same time t in the center of mass system
	double separation_cm(double t) {
		double b = beta_cm_simulation(), g = gamma(b);
		Vec[2] x;
		foreach(n;0..2) {
			// find the time ts in the simulation frame with g*(ts-b*x(ts)/c) = t
			double ts = g*t;
			State  s;
			foreach(iteration;0..50) {
				s = worldlines[n].at(ts);
				double delta = (t/g + b*s.x[0]/c - ts)/(1-b*s.v[0]/c);
				ts += delta;
				if (fabs(delta) <= 1e-13*(fabs(ts)+1)) break;
			}
			s    = worldlines[n].at(ts);
			x[n] = Vec([g*(s.x[0]-b*c*ts), s.x[1]]);
		}
		return (x[0]-x[1]).length;
	}
	/+ Vector from nucleus n to the other one, at the same time in the center of mass system. t is the time of nucleus n 
	 + in the simulation frame, t_cm_rate is dt_cm/dt
	 +/
	Vec partner_cm(int n, double t, out double t_cm_rate) {
		double b = beta_cm_simulation(), g = gamma(b);
		auto   s = worldlines[n].at(t);
		double t_cm = g*(t-b*s.x[0]/c), ts = t;
		t_cm_rate   = g*(1-b*s.v[0]/c);
		State  p;
		foreach(iteration;0..50) {
			p = worldlines[1-n].at(ts);
			double delta = (t_cm/g + b*p.x[0]/c - ts)/(1-b*p.v[0]/c);
			ts += delta;
			if (fabs(delta) <= 1e-13*(fabs(ts)+1)) break;
		}
		p = worldlines[1-n].at(ts);
		return Vec([g*(p.x[0]-s.x[0]-b*c*(ts-t)), p.x[1]-s.x[1]]);
	}
	/// time of closest approach in the center of mass system (approximately)
	double closest_approach_cm() {
		double b = beta_cm_simulation();
		double t = closest_approach(worldlines[0], worldlines[1]).t;
		return gamma(b)*(t - b*(worldlines[0].at(t).x[0]+worldlines[1].at(t).x[0])/2/c);
	}
	/// initial velocity [fm/zs] of the particles relative to each other, as seen in the center of mass system
	double closing_velocity_cm() {
		double b = tps.beta_cm;
		return ((tps.beta-b)/(1-tps.beta*b)+b)*c;
	}

	/// rest frame of nucleus n at time t
	abstract RestFrame rest_frame(int n, double t);

	/+ Fields E and B [e/fm^2] of the other nucleus in the rest frame of nucleus n, at the position 
	 + dr relative to its center. dr is measured in the rest frame as well.
	 +
	 + Since the rest frame is accelerated, clocks at dr run faster than in the center by a factor 1+a*dr/c^2. The electric 
	 + field per unit of proper time of the nucleus, F(d/dtau, d/dr), contains this factor. a*dr/c^2 is 
	 + tiny, but together with the strong homogeneous part of the field it has the shape of a quadrupole field. The influence 
	 + on E2 excitation grows with the energy (80Kr on 197Au, b=15 fm: 0.2% at 156 MeV/u, 2.5% at 10 GeV/u), but it is almost 
	 + completely canceled by the Thomas precession (RestFrame.omega_thomas). Never include only one of them.
	 +/
	abstract void field(int n, ref const RestFrame f, in Vec3 dr, out Vec3 E, out Vec3 B);
}

/+ Coulomb repulsion only
 +/
class NonRelativisticCollisionDynamics : CollisionDynamics 
{
	this(TrajectoryParameters tps) { super(tps); }

	override double[2] init_beta() { // Galilei transformation
		double b_cm = tps.frame == ReferenceFrame.lab ? 0 : tps.beta*tps.Ap/(tps.Ap+tps.At);
		return [tps.beta-b_cm, -b_cm];
	}
	override double field_gamma(in Vec, in Vec) { return 1; }
	// time is the same in all frames
	override double separation_cm(double t) { return (worldlines[0].at(t).x-worldlines[1].at(t).x).length; }
	override Vec partner_cm(int n, double t, out double t_cm_rate) {
		t_cm_rate = 1;
		return worldlines[1-n].at(t).x-worldlines[n].at(t).x;
	}
	override double closest_approach_cm()   { return closest_approach(worldlines[0], worldlines[1]).t; }
	override double closing_velocity_cm()   { return tps.beta*c; }

	override void acceleration(double t, in Vec[2] x, in Vec[2] v, out Vec[2] a) {
		Vec    r21 = x[0]-x[1];
		double R   = r21.length;
		Vec    F   = r21 * (NatureConstants.ahc*q[0]*q[1]/(R*R*R)); // [MeV/fm]
		a[0] = F * ( c*c/m[0]);
		a[1] = F * (-c*c/m[1]);
	}
	// this is possible in any frame
	override void add_nuclear_acceleration(in Vec[2] x, in Vec[2] v, ref Vec[2] a) {
		Vec    r = x[0]-x[1];
		double R = r.length;
		Vec    F = r * (nuclear_force(R)/R);
		a[0] = a[0] + F * ( c*c/m[0]);
		a[1] = a[1] + F * (-c*c/m[1]);
	}
	/+ The nuclear clock shows the simulation time, not the proper time. Using time dilation without the 
	 + corresponding transformation of the fields would be inconsistent: the result would
	 + depend on which of the nuclei is initially at rest.
	 +/
	override RestFrame rest_frame(int n, double t) {
		auto s = worldlines[n].at(t);
		return RestFrame(t, s.x, s.v/c, 1, t, 1, 0, (s.x-worldlines[1-n].at(t).x).length);
	}
	/+ Instantaneous Coulomb field. The magnetic field due to the relative motion is taken in first order of v/c. 
	 + It excites magnetic transitions, no matter if the magnetic force is considered in the trajectory or not.
	 +/
	override void field(int n, ref const RestFrame f, in Vec3 dr, out Vec3 E, out Vec3 B) {
		auto   s = worldlines[1-n].at(f.t);
		Vec3   r = Vec3(f.x-s.x)+dr;
		double R = r.length;
		E = r*(q[1-n]/(R*R*R));
		B = cross(Vec3(s.v/c-f.beta), E);
	}
}

/+ Coulomb repulsion plus magnetic force in lowest order, but still instantaneous fields 
 +/
class NonRelativisticMagneticCollisionDynamics : NonRelativisticCollisionDynamics 
{
	this(TrajectoryParameters tps) { super(tps); }

	override void acceleration(double t, in Vec[2] x, in Vec[2] v, out Vec[2] a) {
		foreach(i;0..2) {
			int    j    = 1-i; // particle j creates the field at the position of particle i
			Vec    r    = x[i]-x[j];
			double R    = r.length;
			Vec    beta = v[i]/c;
			Vec    E    = r * (q[j]/(R*R*R));
			double Bz   = cross(v[j]/c, E);
			a[i] = (E + Vec([beta[1]*Bz, -beta[0]*Bz]) - beta*(beta*E)) * (NatureConstants.ahc*q[i]*c*c/m[i]);
		}
	}
}

/+ Fully relativistic motion of both particles in the retarded fields of each other 
 + (Lienard-Wiechert fields, including the radiation part).
 + The radiation reaction force of the particles on themselves is not included.
 +/
class RelativisticCollisionDynamics : CollisionDynamics
{
	this(TrajectoryParameters tps) { super(tps); }

	/+ Lienard-Wiechert fields [e/fm^2] at (t,x) of the given charge.
	 +/
	static void lienard_wiechert(WorldLine source, double q, double t, in Vec3 x, out Vec3 E, out Vec3 B) {
		auto   s       = source.retarded(t, x);
		Vec3   r       = x-Vec3(s.x);
		double R       = r.length;
		Vec3   n       = r/R;
		Vec3   beta    = Vec3(s.v/c);
		Vec3   betadot = Vec3(s.a/c);
		double k       = 1-n*beta;
		Vec3   nb      = n-beta;
		E = ( nb*((1-beta*beta)/R) + (nb*(n*betadot) - betadot*(n*nb))/c ) * (q/(k*k*k*R));
		B = cross(n,E);
	}

	override void acceleration(double t, in Vec[2] x, in Vec[2] v, out Vec[2] a) {
		foreach(i;0..2) {
			Vec3 E3, B3;
			lienard_wiechert(worldlines[1-i], q[1-i], t, Vec3(x[i]), E3, B3);
			Vec    E    = Vec(E3[0..2]); // in the collision plane only Ex,Ey,Bz are different from zero
			double Bz   = B3[2];
			Vec    beta = v[i]/c;
			a[i] = (E + Vec([beta[1]*Bz, -beta[0]*Bz]) - beta*(beta*E)) 
			       * (NatureConstants.ahc*q[i]*c*c/(m[i]*gamma(beta.length)));
		}
	}
	/+ In addition to the limit in the base class: a particle must not leave the future light cone of the last 
	 + supporting point of the other particle within one step. So retarded 
	 + positions are always interpolated, never extrapolated.
	 +/
	override double max_step(const(double)* ys) {
		double R = (Vec(ys[0..2]) - Vec(ys[2..4])).length;
		double v = fmax(Vec(ys[4..6]).length, Vec(ys[6..8]).length);
		return fmin(super.max_step(ys), 0.9*R/(c+v));
	}

	override RestFrame rest_frame(int n, double t) {
		auto   s    = worldlines[n].at(t);
		Vec    beta = s.v/c;
		double g    = gamma(beta.length);
		auto   p    = worldlines[1-n].retarded(t, Vec3(s.x));
		Vec    r    = s.x-p.x;
		Vec    bp   = p.v/c;
		double gp   = gamma(bp.length);
		// distance in the rest frame of the source divided by the relative gamma
		double size = (r.length-r*bp) / (g*(1-beta*bp));
		Vec    accel = (s.a + beta*(g*g/(g+1)*(beta*s.a))) * (g*g/(c*c));
		return RestFrame(t, s.x, beta, g, s.tau, s.dtaudt, g*g/(g+1)*cross(s.a,s.v)/(c*c), size, accel);
	}
	override void field(int n, ref const RestFrame f, in Vec3 dr, out Vec3 E, out Vec3 B) {
		// (0,dr) in the rest frame corresponds to (dt,dx) in the simulation frame
		Vec3   beta = Vec3(f.beta);
		double bdr  = beta*dr;
		Vec3   dx   = dr + beta*(f.g*f.g/(f.g+1)*bdr);
		double dt   = f.g*bdr/c;
		lienard_wiechert(worldlines[1-n], q[1-n], f.t+dt, Vec3(f.x)+dx, E, B);
		boost_fields(beta, f.g, E, B);
		E *= 1+Vec3(f.accel)*dr;
	}
}

/+ Undisturbed motion with constant velocity, but with the full relativistic fields.
 + The excitation in this model is the numerical equivalent of the theory by Winther and Alder.
 +/
class StraightLineCollisionDynamics : RelativisticCollisionDynamics
{
	this(TrajectoryParameters tps) { super(tps); }
	override double impact_parameter() { return tps.recoil_correction ? tps.b_recoil : tps.b; }
	override void acceleration(double t, in Vec[2] x, in Vec[2] v, out Vec[2] a) {
		a[0] = Vec([0,0]);
		a[1] = Vec([0,0]);
	}
	override void add_nuclear_acceleration(in Vec[2] x, in Vec[2] v, ref Vec[2] a) {}
}

/// names of all available models
static immutable string[] modes = ["classical", "magnetic", "relativistic", "straightline"];

/// select physics class based on mode
CollisionDynamics create_dynamics(string mode, TrajectoryParameters tps) {
	switch(mode) {
		case "classical":    return new NonRelativisticCollisionDynamics(tps);
		case "magnetic":     return new NonRelativisticMagneticCollisionDynamics(tps);
		case "relativistic": return new RelativisticCollisionDynamics(tps);
		case "straightline": return new StraightLineCollisionDynamics(tps);
		default: 
			import std.format;
			throw new Exception(format("unknown mode \"%s\", choose one of %-(%s|%)", mode, modes));
	}
}

struct CollisionSimulation
{
	import gsl_import;
	gsl_odeiv2_step      *step;
	gsl_odeiv2_control   *control;
	gsl_odeiv2_evolve    *evolve;
	enum dim = 10; // we have 10 variables in the two body collision problem

	@disable this(this);
	this(double accuracy, gsl_odeiv2_step_type *type) {
		step    = gsl_odeiv2_step_alloc(type, dim);
		control = gsl_odeiv2_control_y_new(accuracy, 0.0);
		evolve  = gsl_odeiv2_evolve_alloc(dim);
	}
	~this() {
		if (evolve)  gsl_odeiv2_evolve_free(evolve);
		if (control) gsl_odeiv2_control_free(control);
		if (step)    gsl_odeiv2_step_free(step);
	}
	extern(C) static int ode(double t, const(double)* ys, double *dydts, void* params) {
		return (cast(CollisionDynamics)params).ode(t,ys,dydts);
	}

	/// calculate the trajectories from t1 to t2. The result is stored in dynamics.worldlines
	void run(CollisionDynamics dynamics, double t1, double t2)
	{
		gsl_odeiv2_system system = gsl_odeiv2_system(&ode, null, dim, cast(void*)dynamics);
		gsl_odeiv2_evolve_reset(evolve);
		gsl_odeiv2_step_reset(step);

		dynamics.worldlines = [new WorldLine, new WorldLine];
		double t = t1;
		double h = double.infinity;
		double[dim] y = dynamics.init_ys(t1);

		void add_supporting_points(double[dim] dydt) {
			dynamics.worldlines[0].add(t, Vec(y[0..2]), Vec(y[4..6]), Vec(dydt[4..6]), y[8]);
			dynamics.worldlines[1].add(t, Vec(y[2..4]), Vec(y[6..8]), Vec(dydt[6..8]), y[9]);
		}
		// Retarded positions are needed to calculate the acceleration. In the beginning 
		// there is no history, so start with an undisturbed motion
		double[dim] undisturbed = 0;
		add_supporting_points(undisturbed);

		while (t < t2)
		{
			h = fmin(h, dynamics.max_step(y.ptr));
			int status = gsl_odeiv2_evolve_apply(evolve, control, step,
												 &system, 
												 &t, t2,
												 &h, y.ptr);
			if (status != GSL_SUCCESS) {
				import std.format;
				throw new Exception(format("integration of the trajectory failed at t=%s zs", t));
			}

			// call the function once more to get the acceleration at the advanced position.
			// Not doing this implies that the last function call is at the desired position, which is (I believe)
			// not guaranteed by the higher order integration procedures.
			double[dim] dydt;
			dynamics.ode(t, y.ptr, dydt.ptr);
			add_supporting_points(dydt);
		}
	}
}

/// everything about a trajectory that is interesting in the end
struct TrajectorySummary
{
	double t0, dmin;            // time [zs] and distance [fm] of closest approach (in the simulation frame)
	double theta_lab, theta_cm; // scattering angle of the projectile [rad], negative if it is deflected towards the target
}

/// create the dynamics object for the given mode and calculate the trajectories
CollisionDynamics simulate(string mode, TrajectoryParameters tps, double accuracy, double timeframe) {
	return simulate(create_dynamics(mode, tps), accuracy, timeframe);
}
/// same for a dynamics object that is already there, e.g. with a nuclear force
CollisionDynamics simulate(CollisionDynamics dynamics, double accuracy, double timeframe) {
	import gsl_import;
	if (dynamics.nuclear_force && dynamics.tps.frame != ReferenceFrame.cm && 
	    !cast(NonRelativisticCollisionDynamics)dynamics && !cast(StraightLineCollisionDynamics)dynamics) // no force on a straight line
		throw new Exception("relativistic trajectories with nuclear force have to be simulated in the center of mass system");
	auto simulation = CollisionSimulation(accuracy, gsl_odeiv2_step_rkf45);
	simulation.run(dynamics, -timeframe, timeframe);
	return dynamics;
}

TrajectorySummary summary(CollisionDynamics dyn) {
	TrajectorySummary result;
	auto ca = closest_approach(dyn.worldlines[0], dyn.worldlines[1]);
	result.t0   = ca.t;
	result.dmin = ca.distance;
	Vec v1 = dyn.worldlines[0].at(double.max).v/NatureConstants.c;
	Vec v2 = dyn.worldlines[1].at(double.max).v/NatureConstants.c;
	bool lab = dyn.tps.frame == ReferenceFrame.lab;
	Vec v_lab, v_cm;
	if (cast(NonRelativisticCollisionDynamics)dyn) {
		v_lab = lab ? v1 : v1 + Vec([dyn.tps.beta*dyn.tps.Ap/(dyn.tps.Ap+dyn.tps.At), 0]);
		v_cm  = v1-v2;
	} else {
		auto b_cm = Vec([dyn.tps.beta_cm, 0]);
		v_lab = lab ? v1 : boost_velocity(b_cm*(-1), v1);
		v_cm  = lab ? boost_velocity(b_cm, v1) : v1;
	}
	result.theta_lab = atan2(v_lab[1],v_lab[0]);
	result.theta_cm  = atan2(v_cm[1], v_cm[0]);
	return result;
}

version(unittest) {
	enum test_accuracy = 1e-9, test_timeframe = 1e6;
	private double[2] thetas(string mode, TrajectoryParameters tps) {
		auto s = simulate(mode, tps, test_accuracy, test_timeframe).summary;
		return [s.theta_lab, s.theta_cm];
	}
}
unittest { // classical scattering angle: compare with Rutherford formula, in both frames
	foreach(frame; [ReferenceFrame.lab, ReferenceFrame.cm]) {
		auto tps = TrajectoryParameters(80,197,36,79,0.1,15,frame);
		auto th  = thetas("classical", tps);
		assert(isClose(th[1], 2*atan(tps.a/tps.b), 1e-5));
	}
}
unittest { 
	/+ Relativistic motion in the field of a (practically) infinitely heavy, resting 
	 + charge. The exact scattering angle follows from the relativistic Kepler problem:
	 +   theta = pi - 2/s * atan(s*p*L*c^2/(k*E)),  s = sqrt(1-(k/(L*c))^2),  k = Z1*Z2*e^2,  L = p*b
	 +/
	foreach(beta; [0.05, 0.3, 0.8, 0.99]) {
		auto   tps = TrajectoryParameters(80,1_000_000_000,36,79,beta,15);
		double k   = 36*79*NatureConstants.ahc;
		double M   = 80*NatureConstants.u;
		double pc  = M*beta*gamma(beta), E = M*gamma(beta), Lc = pc*tps.b;
		double s   = sqrt(1-(k/Lc)^^2);
		double theta = PI - 2/s*atan(s*pc*Lc/(k*E));
		assert(isClose(thetas("relativistic", tps)[0], theta, 1e-5));
	}
}
unittest { // Lorentz invariance: lab and cm system calculations have to agree
	foreach(beta; [0.1, 0.5, 0.95]) {
		auto lab = thetas("relativistic", TrajectoryParameters(80,197,36,79,beta,15,ReferenceFrame.lab));
		auto cm  = thetas("relativistic", TrajectoryParameters(80,197,36,79,beta,15,ReferenceFrame.cm));
		assert(isClose(lab[0], cm[0], 1e-5) && isClose(lab[1], cm[1], 1e-5));
	}
}
unittest { 
	/+ Nuclear and Coulomb force, compared with the integral over r that follows from conservation of energy and angular momentum:
	 +   theta = pi - 2*int_r0^inf L/(r^2*p(r)) dr,  p(r)^2 = (E-U)^2/c^2 - (M*c)^2 - L^2/r^2   (target infinitely heavy)
	 + and the same with p(r)^2 = 2*M*(E-U) - L^2/r^2 and the reduced mass M in the classical mode, for any target
	 +/
	enum double V0 = 60, R = 10, d = 0.7; // Woods-Saxon
	double V(double r)     { return -V0/(1+exp((r-R)/d)); }
	double force(double r) { double f = 1/(1+exp((r-R)/d)); return -V0*f*(1-f)/d; }
	foreach(relativistic;[false,true]) foreach(beta;[0.2,0.4,0.8]) foreach(b;[8.0,11.5,13.0]) {
		auto   tps = TrajectoryParameters(80, relativistic ? 1_000_000_000 : 197, 36, 79, beta, b, ReferenceFrame.cm);
		double M   = relativistic ? 80*NatureConstants.u : tps.reduced_mass, L = M*beta*(relativistic ? gamma(beta) : 1)*b;
		double p2(double u) { // u=1/r, energies in MeV
			double U = V(1/u) + 36*79*NatureConstants.ahc*u;
			return (relativistic ? (M*gamma(beta)-U)^^2-M*M : 2*M*(M*beta*beta/2-U)) - L*L*u*u;
		}
		// closest approach: first zero for increasing u
		double u1 = 1e-9, u2 = u1;
		while (p2(u2) > 0) { u1 = u2; u2 += 1e-4; }
		foreach(i;0..60) { double u = (u1+u2)/2; if (p2(u) > 0) u1 = u; else u2 = u; }
		// u = u1*sin(phi) removes the singularity
		enum int N = 20000;
		double sum = 0;
		foreach(i;0..N) { double phi = PI/2*(i+0.5)/N; sum += PI/2/N*L*u1*cos(phi)/sqrt(p2(u1*sin(phi))); }
		auto dyn = create_dynamics(relativistic ? "relativistic" : "classical", tps);
		dyn.nuclear_force = &force;
		double theta = simulate(dyn, test_accuracy, test_timeframe).summary.theta_cm;
		assert(isClose(theta, PI-2*sum, 1e-4, 1e-6));
		assert(fabs(theta - thetas(relativistic ? "relativistic" : "classical", tps)[1]) > 1e-4); // the force matters
	}
}
unittest { // nuclear force in the classical mode: any frame. Relativistic: only the center of mass system
	import std.exception;
	double force(double r) { return -20*exp(-(r/8)^^2); }
	double[] theta;
	foreach(frame;[ReferenceFrame.lab,ReferenceFrame.cm]) {
		auto dyn = create_dynamics("classical", TrajectoryParameters(80,197,36,79,0.3,12,frame));
		dyn.nuclear_force = &force;
		auto s = simulate(dyn, test_accuracy, test_timeframe).summary;
		theta ~= [s.theta_cm, s.theta_lab];
		dyn = create_dynamics("relativistic", dyn.tps);
		dyn.nuclear_force = &force;
		if (frame == ReferenceFrame.lab) assertThrown(simulate(dyn, test_accuracy, test_timeframe));
		dyn = create_dynamics("straightline", dyn.tps);
		dyn.nuclear_force = &force;
		assert(simulate(dyn, test_accuracy, test_timeframe).summary.theta_cm == 0);
	}
	assert(isClose(theta[0], theta[2], 1e-6) && isClose(theta[1], theta[3], 1e-6));
}
