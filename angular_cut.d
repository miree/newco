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

/// Cross sections for a limited range of scattering angles of the projectile (all azimuthal angles are included)
module angular_cut;

import std.math;
import std.algorithm;

struct AngularCut
{
	double min = 0, max = PI; // [rad]
	bool   cm = false;        // angles are in the center of mass system instead of the laboratory system
	double resolution = 0;    // sigma of the measured angle, projected on a plane [rad]

	/+ Probability that a particle with the angle theta is measured inside of the cut. 
	 + The measured directions n' have a Fisher distribution ~ exp(n*n'/resolution^2) around the direction n. This is the 
	 + equivalent of a two dimensional Gaussian on a sphere.
	 +/
	double acceptance(double theta) const {
		if (resolution == 0) return theta >= min && theta <= max ? 1 : 0;
		import gsl_import : gsl_sf_bessel_I0_scaled;
		import multipole : gauss_legendre;
		static double[] x, w; // thread local
		if (x.length == 0) {
			x = new double[40];
			w = new double[40];
			gauss_legendre(x, w);
		}
		double kappa = 1/resolution^^2;
		double t1 = fmax(min, theta-8*resolution), t2 = fmin(max, theta+8*resolution), sum = 0;
		if (t2 <= t1) return 0;
		foreach(i;0..x.length) {
			double t = (t1+t2)/2 + (t2-t1)/2*x[i];
			// exp(kappa*(n*n'-1)), averaged over the azimuthal angle
			sum += (t2-t1)/2*w[i] * sin(t)*exp(-2*kappa*sin((t-theta)/2)^^2)*gsl_sf_bessel_I0_scaled(kappa*sin(t)*sin(theta));
		}
		return sum*kappa/(1-exp(-2*kappa));
	}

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

/+ Remove jumps of 2*pi in a list of angles, starting from the last one. An attractive nuclear force can turn the projectile
 + around the target, so the angle gets negative. In principle it can grow without limit.
 +/
double[] unwrap(const double[] theta) {
	auto result = theta.dup;
	foreach_reverse(i;1..result.length) result[i-1] = result[i]+remainder(result[i-1]-result[i], 2*PI);
	return result;
}
/// angle between 0 and pi that is measured, independent of the side on which the projectile passes the target
double fold(double theta) { return fabs(remainder(theta, 2*PI)); }

struct CutResult
{
	double integral = 0;         // int 2*pi*b*P db over all b with an accepted angle
	double b_min, b_max;         // range of accepted impact parameters (without resolution), nan if there are none
	bool   truncated = false;    // a relevant part of the integral is outside of the given impact parameters
}

/+ Integral of 2*pi*b*P over all impact parameters with an angle theta(b) inside of the cut. theta(b) doesn't need to be 
 + monotonic, because a heavy projectile on a light target has a maximum laboratory angle, and because of the nuclear 
 + force. Negative angles are possible, too. b has to be spaced logarithmically. P and b*theta (almost constant for large b) are interpolated 
 + with cubic splines in log(b).
 +/
CutResult integrate_with_cut(const double[] b, const double[] P, const double[] theta, AngularCut cut) {
	import gsl_import;
	import std.array;
	assert(b.length >= 6 && b.length == P.length && b.length == theta.length);
	size_t n = b.length;
	double[] x  = b.map!(b => log(b)).array;
	double[] f  = new double[n], bt = new double[n], angle = unwrap(theta);
	foreach(i;0..n) {
		f[i]  = 2*PI*b[i]*b[i]*P[i];
		bt[i] = b[i]*angle[i];
	}
	gsl_spline *sf = gsl_spline_alloc(gsl_interp_cspline, n), st = gsl_spline_alloc(gsl_interp_cspline, n);
	scope(exit) { gsl_spline_free(sf); gsl_spline_free(st); }
	gsl_spline_init(sf, x.ptr, f.ptr,  n);
	gsl_spline_init(st, x.ptr, bt.ptr, n);
	double angle_at(double x) { return gsl_spline_eval(st, x, null)*exp(-x); }

	CutResult result;
	enum int fine = 50; // subdivisions, theta is linear inside of them
	foreach(i;0..n-1) foreach(k;0..fine) {
		double x1 = x[i]+(x[i+1]-x[i])*k/fine, x2 = k == fine-1 ? x[i+1] : x[i]+(x[i+1]-x[i])*(k+1)/fine;
		double t1 = angle_at(x1), t2 = angle_at(x2);
		foreach(turn;-1..2) foreach(side;[1,-1]) {
			double ta = 2*PI*turn+side*cut.min, tb = 2*PI*turn+side*cut.max; // these angles are inside of the cut
			// accepted part of this interval as fractions s1..s2
			double s1 = 0, s2 = 1;
			if (t1 == t2) { if (t1 < fmin(ta,tb) || t1 > fmax(ta,tb)) continue; }
			else {
				double sa = (ta-t1)/(t2-t1), sb = (tb-t1)/(t2-t1);
				s1 = fmax(0, fmin(sa,sb));
				s2 = fmin(1, fmax(sa,sb));
				if (s2 <= s1) continue;
			}
			double xa = x1+s1*(x2-x1), xb = fmin(x1+s2*(x2-x1), x[$-1]);
			if (cut.resolution == 0) result.integral += gsl_spline_eval_integ(sf, xa, xb, null);
			result.b_min = isNaN(result.b_min) ? exp(xa) : fmin(result.b_min, exp(xa));
			result.b_max = isNaN(result.b_max) ? exp(xb) : fmax(result.b_max, exp(xb));
		}
	}
	if (cut.resolution > 0) {
		// Simpson rule, the acceptance is a smooth function here
		enum int sub = 10;
		foreach(i;0..n-1) foreach(k;0..sub+1) {
			double t = fmin(x[i]+(x[i+1]-x[i])*k/sub, x[$-1]);
			result.integral += (x[i+1]-x[i])/sub/3 * (k == 0 || k == sub ? 1 : k%2 ? 4 : 2) 
				* gsl_spline_eval(sf, t, null) * cut.acceptance(fold(angle_at(t)));
		}
	}
	// the integrand at the ends of the scan has to be small, unless these angles are not accepted
	double limit = 1e-3*result.integral;
	foreach(i;[size_t(0),n-1]) if (f[i]*cut.acceptance(fold(theta[i])) > limit) result.truncated = true;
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
unittest { // angle with a change of sign and a maximum, like with an attractive nuclear force
	import std.array;
	auto b = logarithmic(1, 100, 120), one = b.map!(b => 1.0).array;
	double angle(double b) { return 0.3*(1/b-10/(b*b)); } // zero at b=10, maximum 0.0075 at b=20
	auto theta = b.map!angle.array;
	// 0.3*(1/b-10/b^2) = t for b = (0.3 +- sqrt(0.09-12*t))/(2*t)
	double root(double t, int sign) { return (0.3+sign*sqrt(0.09-12*t))/(2*t); }
	double b1 = root(-0.005,-1), b2 = root(0.005,-1), b3 = root(0.005,1);
	assert(isClose(integrate_with_cut(b, one, theta, AngularCut(0,0.005)).integral, PI*(b2^^2-b1^^2+100^^2-b3^^2), 1e-4));
	auto P = b.map!(b => exp(-b/20)).array;
	assert(isClose(integrate_with_cut(b, P, theta, AngularCut()).integral, integrate_with_cut(b, P, b.map!(b => 0.3/b).array, AngularCut()).integral, 1e-10));
	// a full turn doesn't matter
	auto wrapped = theta.map!(t => double(remainder(20*t,2*PI))).array;
	assert(isClose(unwrap(wrapped)[30], 20*theta[30], 1e-10) && isClose(fold(20*theta[30]), fabs(wrapped[30]), 1e-10));
}
unittest {
	import std.exception;
	auto cut = AngularCut.parse("0.5:90", "cm");
	assert(isClose(cut.min, PI/360) && isClose(cut.max, PI/2) && cut.cm);
	foreach(s;["1","2:1","-1:3","1:200"]) assertThrown(AngularCut.parse(s,"lab"));
	assertThrown(AngularCut.parse("1:2","foo"));
}
unittest { // angular resolution
	// known result for theta=0, small resolution, and isotropic particles: the accepted solid angle doesn't change
	foreach(s;[0.005,0.1,0.7]) {
		auto cut = AngularCut(0.2, 0.9, false, s);
		double kappa = 1/(s*s);
		assert(isClose(cut.acceptance(0), (exp(kappa*(cos(0.2)-1))-exp(kappa*(cos(0.9)-1)))/(1-exp(-2*kappa)), 1e-8, 1e-12));
		double sum = 0;
		enum int N = 4000;
		foreach(i;0..N) { double t = PI*(i+0.5)/N; sum += PI/N*sin(t)*cut.acceptance(t); }
		assert(isClose(sum, cos(0.2)-cos(0.9), 1e-6));
	}
	assert(isClose(AngularCut(0.2,0.9,false,0.005).acceptance(0.5), 1, 1e-9) && isClose(AngularCut(0.2,0.9,false,0.001).acceptance(0.2), 0.5, 1e-2));
	// very good resolution gives the sharp cut
	import std.array;
	auto b = logarithmic(5, 500, 60);
	auto theta = b.map!(b => 2*atan(0.3/b)).array, P = b.map!(b => exp(-b/20)).array;
	assert(isClose(integrate_with_cut(b, P, theta, AngularCut(0.01,0.05,false,3e-4)).integral, integrate_with_cut(b, P, theta, AngularCut(0.01,0.05)).integral, 2e-3));
}
