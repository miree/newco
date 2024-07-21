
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
	int    Ap,At; // atomic number of projectile and target 
	int    Zp,Zt; // atomic number of projectile and target
	double v, b;  // velocity and impact parameter of the projectile 
}

/+ An explicitly calculated supporting point
 + of the trajectory. 
 + First 3 elements of the [6] element arrays are: value,1st and 2nd derivative
 + The entirety of the [6] element array are spline coefficients that can be used
 + to interpolate between supporting points.
 +/
struct TrajectorySupport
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
long trajecotry_index_lookup(TrajectorySupport[] trajectory, real t) {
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
double t_ret(ref TrajectorySupport[] trajecotry, ref real[] x, ref real t, double eps = 5e-12) 
{
	real t_ret_min;
	real t_ret_max;
	return 0;
}
struct relativistic_motion_params {
	real m1,m2; // masses
	real q1,q2; // charges
	TrajectorySupport[]  *traj1;
	TrajectorySupport[]  *traj2;
}
extern(C) int ode_relativistic_motion(double t, double* ys, double* dydts, void* params)
{

	with(cast(relativistic_motion_params*)params) {
		if (traj1.length == 0) {

		}
	}
	return 0;
}
TrajectorySupport[] integrate_eqs_of_motion(ode)(TrajectoryParameters tps, ode eqs_of_motion) 
{
	import gsl_import;
	TrajectorySupport[] trajectory;
	auto params = equation_of_motion_params(tps, trajectory);
	auto system = gsl_odeiv2_system(eqs_of_motion, null, 10, cast(void*)&params);
}

int main(string[] args) {

	import std.getopt;

	TrajectoryParameters traj_pars;
	with(traj_pars) {
		auto getopt_result = getopt(args,
			"Ap|A", "mass number of projectile",   &Ap,
			"Zp|Z", "charge number of projectile", &Zp,
			"At|a", "mass number of target",       &At,
			"Zt|z", "charge number of target",     &Zt,
			"v",    "projectile velocity",         &v,
			"b",    "projectile impact parameter", &b
			);
		if(getopt_result.helpWanted || (args.length == 1)) {
			defaultGetoptPrinter("newco - nuclear colision simulator\n",
				getopt_result.options);
			return 0;
		}
	}

	return 0;
}