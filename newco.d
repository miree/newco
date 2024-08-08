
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

///   beta = v/c
///   gamma = 1/sqrt(1-(v/c)^2)
Real gamma(Real)(Real beta)
{
	import std.math;
	return 1.0/sqrt(1.0-beta*beta);
}

Real dot(Real)(Real[] a, Real[] b) 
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
	double beta, b; // beta=v/c and impact parameter of the projectile 
	double accuracy = 1e-9; // reqest to GSL ode integration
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
long trajecotry_index_lookup(TrajectorySupportPoint[] trajectory, real t) {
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
double t_ret(ref TrajectorySupportPoint[] trajecotry, ref real[] x, ref real t, double eps = 5e-12) 
{
	real t_ret_min;
	real t_ret_max;
	return 0;
}
struct relativistic_motion_params {
	real m1,m2; // masses
	real q1,q2; // charges
	TrajectorySupportPoint[]  *traj1;
	TrajectorySupportPoint[]  *traj2;
}
extern(C) int ode_relativistic_motion(double t, double* ys, double* dydts, void* params)
{

	with(cast(relativistic_motion_params*)params) {
		if (traj1.length == 0) {

		}
	}
	return 0;
}
struct nonrelativistic_motion_params {
	real m1,m2; // masses
	real q1,q2; // charges in units of [elementary charge]
	TrajectorySupportPoint[]  *traj1;
	TrajectorySupportPoint[]  *traj2;
}
extern(C) int ode_nonrelativistic_motion(double t, const(double)* ys, double* dydts, void* params)
{
	with(cast(nonrelativistic_motion_params*)params) 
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
	}
	return 0;
}
TrajectorySupportPoint[] 
integrate_eqs_of_motion(ode,T)(TrajectoryParameters tps, ode eqs_of_motion, T type) 
{
	import gsl_import;
	TrajectorySupportPoint[] proj_trajectory, targ_trajectory;
	auto params = nonrelativistic_motion_params(tps.Ap*NatureConstants.u, tps.At*NatureConstants.u, tps.Zp, tps.Zt , &proj_trajectory, &targ_trajectory);	
	auto system = gsl_odeiv2_system(eqs_of_motion, null, 10, cast(void*)&params);

	// setup the integrator
	//auto T       = gsl_odeiv2_step_rkf45;
	auto step    = gsl_odeiv2_step_alloc(type, 10);
	auto control = gsl_odeiv2_control_y_new(tps.accuracy, 0.0);
	auto evolve  = gsl_odeiv2_evolve_alloc(10);

	double t1 = -1000; // [zs] (zeptoseconds)
	double t2 =  1000; // [zs] 

	//double beta1 = params.betap;
	//double beta2 = 0;
	double t = t1;
	double h = 2; // zepto seconds

	double[10] y = [t1*tps.beta*NatureConstants.c, tps.b/2,  //  x1,y1
	                0,-tps.b/2,  //  x2,y2
	                tps.beta*NatureConstants.c, 0,    // vx1,vy1
	                0,0,         // vx2,vy2
	                t1/gamma!double(tps.beta), // proper time tau1
	                t1/gamma!double(0)       // proper time tau2
								];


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
		eqs_of_motion(t, y.ptr, dydt.ptr, cast(void*)&params);
		import std.stdio;
		writeln(y[0], " ", y[1], " ", y[2], " ", y[3]);
	}

	return proj_trajectory;
}

int main(string[] args) {

	import std.getopt;

	TrajectoryParameters traj_pars;
	with(traj_pars) {
		auto getopt_result = getopt(args,
			"Ap", "mass number of projectile",   &Ap,
			"Zp", "charge number of projectile", &Zp,
			"At", "mass number of target",       &At,
			"Zt", "charge number of target",     &Zt,
			"v", "projectile velocity v/c",     &beta,
			"b", "projectile impact parameter", &b
			);
		if(getopt_result.helpWanted) {
			defaultGetoptPrinter("newco - nuclear colision simulator\n",
				getopt_result.options);
			return 0;
		}
		import gsl_import;
		import std.stdio;
		//writeln(Ap, " ",Zp, " ", At, " ", Zt, " ", beta, " ",b);
		integrate_eqs_of_motion(traj_pars, &ode_nonrelativistic_motion, gsl_odeiv2_step_rkf45);
	}

	return 0;
}