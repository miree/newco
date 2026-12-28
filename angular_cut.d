/// Cross sections for a limited range of scattering angles of the projectile (all azimuthal angles are included)
module angular_cut;

import std.math;
import std.algorithm;

struct AngularCut
{
	double min = 0, max = PI; // [rad]
	bool   cm = false;        // angles are in the center of mass system instead of the laboratory system

	/// parse something like "0.5:3.2" [degree]
	static AngularCut parse(string s, string frame) {
		import std.array, std.conv;
		auto parts = s.split(':');
		if (parts.length != 2) throw new Exception("range of angles has to be given as min:max in degree, not " ~ s);
		if (!["lab","cm"].canFind(frame)) throw new Exception("frame of the angles has to be lab or cm, not " ~ frame);
		auto cut = AngularCut(parts[0].to!double*PI/180, parts[1].to!double*PI/180, frame == "cm");
		if (!(cut.min >= 0 && cut.max > cut.min && cut.max <= PI*(1+1e-12))) throw new Exception("range of angles has to be 0 <= min < max <= 180 degree");
		return cut;
	}
}

struct CutResult
{
	double integral = 0;         // int 2*pi*b*P db over all b with an accepted angle
	double b_min, b_max;         // range of accepted impact parameters, nan if there are none
	bool   truncated = false;    // a relevant part of the integral is outside of the given impact parameters
}

/+ Integral of 2*pi*b*P over all impact parameters with an angle theta(b) inside of the cut. theta(b) doesn't need to be 
 + monotonic, because a heavy projectile on a light target has a maximum laboratory angle.
 + b has to be spaced logarithmically. P and log(theta) are interpolated with cubic splines in log(b).
 +/
CutResult integrate_with_cut(const double[] b, const double[] P, const double[] theta, AngularCut cut) {
	import gsl_import;
	import std.array;
	assert(b.length >= 6 && b.length == P.length && b.length == theta.length);
	size_t n = b.length;
	double[] x  = b.map!(b => log(b)).array;
	double[] f  = new double[n], lt = new double[n];
	foreach(i;0..n) {
		f[i]  = 2*PI*b[i]*b[i]*P[i];
		lt[i] = log(fmax(theta[i], 1e-300));
	}
	gsl_spline *sf = gsl_spline_alloc(gsl_interp_cspline, n), st = gsl_spline_alloc(gsl_interp_cspline, n);
	scope(exit) { gsl_spline_free(sf); gsl_spline_free(st); }
	gsl_spline_init(sf, x.ptr, f.ptr,  n);
	gsl_spline_init(st, x.ptr, lt.ptr, n);

	double lmin = log(fmax(cut.min, 1e-300)), lmax = log(cut.max);
	CutResult result;
	enum int fine = 50; // subdivisions, log(theta) is linear inside of them
	foreach(i;0..n-1) foreach(k;0..fine) {
		double x1 = x[i]+(x[i+1]-x[i])*k/fine, x2 = k == fine-1 ? x[i+1] : x[i]+(x[i+1]-x[i])*(k+1)/fine;
		double t1 = gsl_spline_eval(st, x1, null), t2 = gsl_spline_eval(st, x2, null);
		// accepted part of this interval as fractions s1..s2
		double s1 = 0, s2 = 1;
		if (t1 == t2) { if (t1 < lmin || t1 > lmax) continue; }
		else {
			double sa = (lmin-t1)/(t2-t1), sb = (lmax-t1)/(t2-t1);
			s1 = fmax(0, fmin(sa,sb));
			s2 = fmin(1, fmax(sa,sb));
			if (s2 <= s1) continue;
		}
		double xa = x1+s1*(x2-x1), xb = fmin(x1+s2*(x2-x1), x[$-1]);
		result.integral += gsl_spline_eval_integ(sf, xa, xb, null);
		if (isNaN(result.b_min)) result.b_min = exp(xa);
		result.b_max = exp(xb);
	}
	// the integrand at the ends of the scan has to be small, unless these angles are not accepted
	double limit = 1e-3*result.integral;
	foreach(i;[size_t(0),n-1]) if (theta[i] >= cut.min && theta[i] <= cut.max && f[i] > limit) result.truncated = true;
	return result;
}

version(unittest) private double[] logarithmic(double b1, double b2, int n) {
	double[] b;
	foreach(i;0..n) b ~= b1*pow(b2/b1, double(i)/(n-1));
	return b;
}
unittest { // Rutherford scattering: analytic result
	import std.array;
	enum double a = 0.3;
	auto b = logarithmic(5, 500, 60);
	auto theta = b.map!(b => 2*atan(a/b)).array;
	auto cut = AngularCut(0.004, 0.05);
	double b1 = a/tan(0.025), b2 = a/tan(0.002);
	auto r = integrate_with_cut(b, b.map!(b => 1.0).array, theta, cut);
	assert(isClose(r.integral, PI*(b2^^2-b1^^2), 1e-4) && isClose(r.b_min, b1, 1e-5) && isClose(r.b_max, b2, 1e-5) && !r.truncated);
	r = integrate_with_cut(b, b.map!(b => b^^-4).array, theta, cut);
	assert(isClose(r.integral, PI*(b1^^-2-b2^^-2), 1e-4));
	// adjacent ranges add up to the total
	auto P = b.map!(b => exp(-b/20)/(1+exp((12-b)/0.5))).array;
	double sum = 0;
	foreach(range;[[0.0,0.01],[0.01,0.03],[0.03,double(PI)]]) sum += integrate_with_cut(b, P, theta, AngularCut(range[0],range[1])).integral;
	assert(isClose(sum, integrate_with_cut(b, P, theta, AngularCut()).integral, 1e-12));
	// cut outside of the scan
	r = integrate_with_cut(b, P, theta, AngularCut(1,2));
	assert(r.integral == 0 && isNaN(r.b_min));
	assert(integrate_with_cut(b, b.map!(b => 1.0).array, theta, AngularCut(0,0.05)).truncated);
}
unittest { // angle with a maximum: two separate ranges of b
	import std.array;
	auto b = logarithmic(0.1, 100, 80);
	auto theta = b.map!(b => 2*b/(1+b*b)).array; // is 0.8 at b=0.5 and b=2, 0.6 at b=1/3 and b=3
	auto r = integrate_with_cut(b, b.map!(b => 1.0).array, theta, AngularCut(0.6,0.8));
	assert(isClose(r.integral, PI*(0.25-1.0/9+9-4), 1e-3) && isClose(r.b_min, 1.0/3, 1e-4) && isClose(r.b_max, 3, 1e-4));
}
unittest {
	import std.exception;
	auto cut = AngularCut.parse("0.5:90", "cm");
	assert(isClose(cut.min, PI/360) && isClose(cut.max, PI/2) && cut.cm);
	foreach(s;["1","2:1","-1:3","1:200"]) assertThrown(AngularCut.parse(s,"lab"));
	assertThrown(AngularCut.parse("1:2","foo"));
}
