
pragma(lib, "gsl");
pragma(lib, "gslcblas");
pragma(lib, "m");

// some constants
enum NatureConstants {
	c    = 299.792458, // speed of light     [fm/zs]
	ahc  = 1.43996442, // alpha*hbar*c(=e^2) [MeV*fm]
	hbar = 0.65821195, // hbar               [MeV*zs]
	hc   = 197.32698,  // hbar*c             [MeV*fm]
	u    = 931.49406,  // atomic mass unit   [MeV/c^2]
	mp   = 938.272013, // proton  mass       [MeV/c^2]
	mn   = 939.565346, // neutron mass       [MeV/c^2]
	me   = 0.51099893, // electron mass      [MeV/c^2]
}

/+ extract mass number (A) and charge number (Z) from the isotope
 + name in the form "208Pb" or "Pb-208"
 +/
void get_AZ(string isotope, out int A, out int Z) {
	string[] elements = [
		"H",  "He", "Li", "Be", "B",  "C",  "N",  "O",  "F",  "Ne",
		"Na", "Mg", "Al", "Si", "P",  "S",  "Cl", "Ar", "K",  "Ca",
		"Sc", "Ti", "V",  "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn",
		"Ga", "Ge", "As", "Se", "Br", "Kr", "Rb", "Sr", "Y",  "Zr",
		"Nb", "Mo", "Tc", "Ru", "Rh", "Pd", "Ag", "Cd", "In", "Sn",
		"Sb", "Te", "I",  "Xe", "Cs", "Ba", "La", "Ce", "Pr", "Nd",
		"Pm", "Sm", "Eu", "Gd", "Tb", "Dy", "Ho", "Er", "Tm", "Yb",
		"Lu", "Hf", "Ta", "W",  "Re", "Os", "Ir", "Pt", "Au", "Hg",
		"Tl", "Pb", "Bi", "Po", "At", "Rn", "Fr", "Ra", "Ac", "Th",
		"Pa", "U",  "Np", "Pu", "Am", "Cm", "Bk", "Cf", "Es", "Fm",
		"Md", "No", "Lr", "Rf", "Db", "Sg", "Bh", "Hs", "Mt",
		"Ds", "Rg", "Cn", "Nh", "Fl", "Mc", "Lv", "Ts", "Og"
	];
	import std.algorithm, std.range, std.conv, std.ascii;
	string massnumber, element;
	if (isotope.canFind('-')) { // "Pb-208"
		massnumber = isotope.split('-')[1];
		element    = isotope.split('-')[0];
	} else { // "208Pb"
		auto len = isotope.countUntil!(c=>!c.isDigit);
		massnumber = isotope[0..len];
		element    = isotope[len..$];
	}
	if (element.length == 1) element = "" ~ element[0].toUpper;
	else if (element.length == 2) element = "" ~ element[0].toUpper ~ element[1].toLower;
	if (!elements.canFind(element)) throw new Exception("unkown element in " ~ isotope);
	A = massnumber.to!int;
	Z = cast(int)elements.countUntil(element);
}


///   beta = v/c
///   gamma = 1/sqrt(1-(v/c)^2)
Real gamma(Real)(Real beta)
{
	import std.math;
	return 1.0/sqrt(1.0-beta*beta);
}

// dot product of two vectors
Real dot(Real)(const(Real[]) a, const(Real[]) b) 
{
	import std.algorithm;
	Real sum = 0;
	foreach(i;0..min(a.length,b.length)) sum+=a[i]*b[i];
	return sum;
	//import std.range, std.algorithm;
	//return zip(a,b).map!(ab=>ab[0]*ab[1]).sum;
}
unittest {
	assert(dot([1,0],[0,1])==0);
	assert(dot([1,1],[1,1])==2);
	assert(dot([2,2],[2,2])==8);
}
enum dim = 2;
struct Vec {
	double[dim] data;
	alias data this;
	this(double[dim] a) { data = a; }
	this(double[]    a) { data = a; }
	ref Vec opOpAssign(string op)(double rhs) if (op == "*" || op == "/") {
		mixin("data[] " ~ op ~ "= rhs;");
		return this;
	}
	ref Vec opOpAssign(string op)(in Vec rhs) if (op == "+" || op == "-") {
		mixin("data[] " ~ op ~ "= rhs.data[];");
		return this;
	}
	Vec opBinary(string op)(double rhs) if (op == "*" || op == "/") { 
		auto result = Vec(data);
		mixin("return result " ~ op ~ "= rhs;"); 
	}
	Vec opBinaryRight(string op)(double lhs) if (op == "*" || op == "/") { 
		auto result = Vec(data);
		mixin("return result " ~ op ~ "= lhs;"); 
	}
	Vec opBinary(string op)(in Vec rhs) if (op == "+" || op == "-") { 
		auto result = Vec(data);
		mixin("return result " ~ op ~ "= rhs;"); 
	}
	double opBinary(string op)(in Vec rhs) if (op == "*") { 
		return dot(data, rhs.data); 
	}
}
unittest {
	auto v = Vec([1,2]);
	auto w = Vec([2,3]);
	auto x = v+w;
	Vec y = v+2*x;
	double vw = v*w;
	double wv = w*v;
	v*=2;
}

/+ 5-th order spline connecting two points (x0=x(0) and x1=x(dt)) 
 + with known: [position, velocity, acceleration]
 + the first 3 spline coefficients are identical with first 3 values of x0
 + remaining 3 spline coefficients are stored in the upper array elements x0[3..6]
 + dt contains the powers of dt: dt[0]=dt^0, dt[1]=dt^1, ..., dt[5]=dt^5
 +/
void makespline(ref real[6] x0, ref real[3] x1, real[6] dt) {
	x0[3..6] = [
		 -((-(20*x1[0])+20*x0[0]+ 8*dt[1]*x1[1]+12*dt[1]*x0[1]-  x1[2]*dt[2]+3*x0[2]*dt[2])/(2*dt[3])),
		   (-(30*x1[0])+30*x0[0]+14*dt[1]*x1[1]+16*dt[1]*x0[1]-2*x1[2]*dt[2]+3*x0[2]*dt[2])/(2*dt[4]),
		 -((-(12*x1[0])+12*x0[0]+ 6*dt[1]*x1[1]+ 6*dt[1]*x0[1]-  x1[2]*dt[2]+  x0[2]*dt[2])/(2*dt[5]))
	];
}

/+ interpolate the given spline at time dt 
 +/
real[3] interpolate(real[6] spline, real dt) {
	alias s = spline;
	real[3] result = [
		s[0]+(s[1]+(s[2]/2+(  s[3]+(   s[4]+   s[5]*dt)*dt)*dt)*dt)*dt,
		      s[1]+(s[2]  +(3*s[3]+( 4*s[4]+ 5*s[5]*dt)*dt)*dt)*dt,
		            s[2]  +(6*s[3]+(12*s[4]+20*s[5]*dt)*dt)*dt  
	];
	return result;
}

/+ trajectory-defining parameters
 +/
struct TrajectoryParameters
{
	int    Ap,At;   // atomic number of projectile and target 
	int    Zp,Zt;   // atomic number of projectile and target
	double beta, b; // beta=v/c and impact parameter of the projectile in fm (femtometers)
}

/+ An explicitly calculated supporting point
 + of the trajectory. 
 + First 3 elements of the [6] element arrays are: value,1st and 2nd derivative
 + The entirety of the [6] element array are spline coefficients that can be used
 + to interpolate between supporting points.
 +/
struct TrajectorySupportPoint
{
	real    t;        // time in the simulation frame [zs]
	real[6] x;        // x-position [fm], 1st and 2nd derivative, followed by three higher order spline coefficients 
	real[6] y;        // y-position [fm], 1st and 2nd derivative, followed by three higher order spline coefficients 
	real[6] tau;      // eigenzeit  [zs], 1st and 2nd derivative, followed by three higher order spline coefficients 	
}

/+ find the index of the left (earlier) of the two supporting points
 + in trajectory that cover the requested point in time t.
 + Also make sure that the spline coefficients for that segment are
 + calculated. 
 +/
long trajectory_index_lookup(TrajectorySupportPoint[] trajectory, real t) {
	assert (trajectory.length > 0);
	assert (t >= trajectory[0].t);
	assert (t <= trajectory[$-1].t);
	long idx_a = 0;
	long idx_b = trajectory.length-1;

	while (idx_b - idx_a > 1) {
		long idx_m = (idx_a+idx_b)/2;
		if (trajectory[idx_m].t > t) idx_b = idx_m;
		else                         idx_a = idx_m;
	}

	auto pa = &trajectory[idx_a];
	auto pb = &trajectory[idx_b];

	if (pa.x[3] is real.init) { // need to calculate spline coefficients
		// compute powers of dt;
		real[6] dt = void;
		dt[0]=1;
		dt[1]=pb.t-pa.t;
		dt[2]=dt[1]*dt[1];
		dt[3]=dt[2]*dt[1];
		dt[4]=dt[2]*dt[2];
		dt[5]=dt[4]*dt[1];
		makespline(pa.x,   pb.x  [0..3], dt);
		makespline(pa.y,   pb.y  [0..3], dt);
		makespline(pa.tau, pb.tau[0..3], dt);
	}
	return idx_a;	
}
interface CollisionDynamics
{
	void set_trajectories_ref(ref TrajectorySupportPoint[][2] traj);
	double[10] init_ys(double t1);
	int ode(double t, const(double)* ys, double *dydts);
}
class NonRelativisticCollisionDynamics : CollisionDynamics 
{
	double m1,m2; // masses
	double q1,q2; // charges in units of [elementary charge]
	TrajectoryParameters tps;

	this(TrajectoryParameters tps) {
		m1 = tps.Ap*NatureConstants.u;
		m2 = tps.At*NatureConstants.u;
		q1 = tps.Zp;
		q2 = tps.Zt;
		this.tps = tps;
	}
	void set_trajectories_ref(ref TrajectorySupportPoint[][2] traj) {}
	double[10] init_ys(double t1) {
		return 
			[t1*tps.beta*NatureConstants.c, tps.b/2,  //  x1,y1
			 0,-tps.b/2,                                 //  x2,y2
			 tps.beta*NatureConstants.c, 0,             // vx1,vy1
			 0,0,                                      // vx2,vy2
			 t1/gamma!double(tps.beta),           // proper time tau1
			 t1/gamma!double(0)                  // proper time tau2
		    ];
	}
	int ode(double t, const(double)* ys, double *dydts)
	{
		with(NatureConstants) {
			// unpack quantities from input array
			auto r1 = ys[0..2];
			auto r2 = ys[2..4];
			auto v1 = ys[4..6];
			auto v2 = ys[6..8];
			// calculate acceleration of both particles
			import std.math;
			double[2] r21 = r1[]-r2[];
			double R = sqrt(dot(r21,r21));
			double[2] a1  = r21[] * ahc*q1*q2*c*c/(m1*R*R*R); 
			double[2] a2  = -m1/m2 * a1[]; 
			// pack calculated results to output array
			dydts[0..2] = v1;
			dydts[2..4] = v2;	
			dydts[4..6] = a1;
			dydts[6..8] = a2;
			dydts[8] = 1.0/gamma(sqrt(v1.dot(v1)));
			dydts[9] = 1.0/gamma(sqrt(v2.dot(v2)));
		}
		return 0;		
	}
}

class NonRelativisticMagneticCollisionDynamics : CollisionDynamics 
{
	double m1,m2; // masses
	double q1,q2; // charges in units of [elementary charge]
	TrajectoryParameters tps;
	TrajectorySupportPoint[][2] trajectories;

	this(TrajectoryParameters tps) {
		m1 = tps.Ap*NatureConstants.u;
		m2 = tps.At*NatureConstants.u;
		q1 = tps.Zp;
		q2 = tps.Zt;
		this.tps = tps;
	}
	void set_trajectories_ref(ref TrajectorySupportPoint[][2] traj) {
		trajectories = traj;
	}
	double[10] init_ys(double t1) {
		return 
			[t1*tps.beta*NatureConstants.c, tps.b/2,  //  x1,y1
			 0,-tps.b/2,                                 //  x2,y2
			 tps.beta*NatureConstants.c, 0,             // vx1,vy1
			 0,0,                                      // vx2,vy2
			 t1/gamma!double(tps.beta),           // proper time tau1
			 t1/gamma!double(0)                  // proper time tau2
		    ];
	}
	int ode(double t, const(double)* ys, double *dydts)
	{
		with(NatureConstants) {
			// unpack quantities from input array
			auto r1 = Vec(ys[0..2]);
			auto r2 = Vec(ys[2..4]);
			auto v1 = Vec(ys[4..6]);
			auto v2 = Vec(ys[6..8]);
			// calculate acceleration of both particles
			import std.math;

			Vec    r12  = r2-r1;
			double R12  = sqrt(r12*r12);
			Vec    E12  = r12 * (ahc*q1/R12/R12/R12);
			double Bz12 = (v1[0]*r12[1] - v1[1]*r12[0])/c * 1.44*q1 / R12/R12/R12;
			Vec    a2   = ( E12 + Vec([v2[1]*Bz12, -v2[0]*Bz12])/c - v2*(v2*E12)/c/c ) * (q2/m2)*c*c; 

			Vec    r21  = r1-r2;
			double R21  = sqrt(r21*r21);
			Vec    E21  = r21 * (ahc*q2/R21/R21/R21);
			double Bz21 = (v2[0]*r21[1] - v2[1]*r21[0])/c * 1.44*q2 / R21/R21/R21;
			Vec    a1   = ( E21 + Vec([v1[1]*Bz21, -v1[0]*Bz21])/c - v1*(v1*E21)/c/c ) * (q1/m1)*c*c; 


			//// pack calculated results to output array
			dydts[0..2] = v1.data;
			dydts[2..4] = v2.data;	
			dydts[4..6] = a1.data;
			dydts[6..8] = a2.data;
			dydts[8] = 1.0/gamma(sqrt(v1*v1));
			dydts[9] = 1.0/gamma(sqrt(v2*v2));
		}
		return 0;		
	}
}


struct CollisionSimulation
{
	import gsl_import;
	gsl_odeiv2_step      *step;
	gsl_odeiv2_control   *control;
	gsl_odeiv2_evolve    *evolve;
	this(double accuracy, gsl_odeiv2_step_type *type) {
		// setup the integrator (we have <dim> variables in the two body collision problem)
		auto dim = 10;
		step    = gsl_odeiv2_step_alloc(type, dim);
		control = gsl_odeiv2_control_y_new(accuracy, 0.0);
		evolve  = gsl_odeiv2_evolve_alloc(dim);
	}
	extern(C) static int ode(double t, const(double)* ys, double *dydts, void* params) {
		return (cast(CollisionDynamics)params).ode(t,ys,dydts);
	}

	TrajectorySupportPoint[][2] 
	run(CollisionDynamics dynamics, double t1, double t2)
	{
		TrajectorySupportPoint[][2] trajectories;
		gsl_odeiv2_system system = gsl_odeiv2_system(&ode, null, 10, cast(void*)dynamics);

		//double t1 = dynamics.t1;
		//double t2 = dynamics.t2;
		double t = t1;
		double h = 2; // zepto seconds

		dynamics.set_trajectories_ref(trajectories);
		double[10] y = dynamics.init_ys(t1);


		while (t < t2)
		{
			int status = gsl_odeiv2_evolve_apply(evolve, control, step,
												 &system, 
												 &t, t2,
												 &h, y.ptr);
			if (status != GSL_SUCCESS)
				break;

			// call the function once more to get the acceleration and the EM-Fields at the advanced position.
			// Not doing this implies that the last function call is at the desired position, which is (I believe)
			// not guaranteed by the higher order integration procedures.
			double[10] dydt;
			dynamics.ode(t, y.ptr, dydt.ptr);
			import std.stdio;
			trajectories[0] ~= TrajectorySupportPoint();
			trajectories[1] ~= TrajectorySupportPoint();
			trajectories[0][$-1].t = t;
			trajectories[0][$-1].x[0..3] = [y[0], y[4], dydt[4]];
			trajectories[0][$-1].y[0..3] = [y[1], y[5], dydt[5]];
			trajectories[1][$-1].t = t;
			trajectories[1][$-1].x[0..3] = [y[2], y[6], dydt[6]];
			trajectories[1][$-1].y[0..3] = [y[3], y[7], dydt[7]];

			//writeln(y[0], " ", y[1], " ", y[2], " ", y[3]);
		}
		return trajectories;
	}
}


/+ driver of the simulation:
 + select physics class based on mode
 + execute the ode integrator
 + output resulting trajectories
 +/ 
int newco(TrajectoryParameters traj_pars, string mode) {

	import gsl_import;

	CollisionDynamics select_mode(string m) {
		switch(m) {
			case "classical": return new NonRelativisticCollisionDynamics(traj_pars); break;
			case "magnetic":  return new NonRelativisticMagneticCollisionDynamics(traj_pars); break;
			default:          return new NonRelativisticCollisionDynamics(traj_pars);
		}
	}
	auto ndyn         = select_mode(mode);//new NonRelativisticMagneticCollisionDynamics(traj_pars);
	auto simulation   = CollisionSimulation(1e-13, gsl_odeiv2_step_rkf45);
	auto trajectories = simulation.run(ndyn,-1000,1000);

	import std.algorithm, std.range;
	foreach(points; zip(trajectories[0],trajectories[1])) {
		import std.stdio;
		writefln("%15f %15f %15f %15f", 
					points[0].x[0], points[0].y[0], 
					points[1].x[0], points[1].y[0]);
	}

	return 0;
}


int main(string[] args) {
	try {
		import std.getopt;
		import std.stdio;

		// read trajectory parameters from args

		string mode; // select between classical/magnetic/relativistic 
		string projectile, target; // these allow input of isotopes in the form 208Pb or Pb-208

		TrajectoryParameters traj_pars;
		with(traj_pars) {
			auto getopt_result = getopt(args,
				"mode", "classical|magnetic|relativistic",   &mode,
				"p|projectile", "projectile isotope written like 12C or Ca-40", &projectile,
				"t|target", "target isotope written like 56Fe or Au-197", &target,
				"Ap", "mass number of projectile",   &Ap,
				"Zp", "charge number of projectile", &Zp,
				"At", "mass number of target",       &At,
				"Zt", "charge number of target",     &Zt,
				"v|beta", "projectile velocity v/c",     &beta,
				"b|ipar", "projectile impact parameter [fm]", &b
				);
			if(getopt_result.helpWanted) {
				defaultGetoptPrinter("newco - nuclear colision simulator\n",
					getopt_result.options);
				return 0;
			}
			
			if (projectile.length) projectile.get_AZ(Ap,Zp);
			if (target.length)     target.get_AZ(At,Zt);

			string error_msg;
			if (At is At.init)     error_msg ~= "  target mass number not defined\n";
			if (At is Zt.init)     error_msg ~= "  target charge number not defined\n";
			if (At is Ap.init)     error_msg ~= "  proectile mass number not defined\n";
			if (At is Zp.init)     error_msg ~= "  proectile charge number not defined\n";
			if (beta is beta.init) error_msg ~= "  proectile velocity not defined\n";
			if (b is beta.init)    error_msg ~= "  proectile impact parameter not defined\n";
		
			if (error_msg.length) throw new Exception(error_msg);
		}

		// run the simulation
		return newco(traj_pars, mode);

	} catch (Exception e) {
		import std.stdio;
		stderr.writeln("Error:\n", e.msg);
		return -1;
	}
	return 0;
}