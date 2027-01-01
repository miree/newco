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

/+ Differential cross sections with interference between different impact parameters (eikonal approximation)
 +
 + The projectile is a wave, so all impact parameters contribute to a scattering angle. Their amplitudes are added:
 +
 +    f(theta) = i*k * int_0^inf b db J_mu(q*b) * exp(i*chi(b)) * a(b),    dsigma/dOmega = sum |f|^2,   q = 2*k*sin(theta/2)
 +
 + (C.A. Bertulani, C.M. Campbell, T. Glasmacher, Comput. Phys. Commun. 152, 317 (2003), Eq. (76)). a(b) is the amplitude 
 + from the coupled equations for a change mu of the magnetic quantum number. The phase chi has two parts
 +  - Coulomb phase 2*eta*ln(k*b), with a small correction such that hbar*dchi/db is the momentum transfer in the simulated trajectory
 +  - nuclear phase from the optical potential, with an imaginary part that describes the absorption. If the nuclear force is included in 
 +    the trajectories, the real part is already contained in the momentum transfer and must not be added again.
 + If exp(i*chi) changes fast and everything else slowly, this is the same as the classical cross section 2*pi*b*db*P(b) at the
 + scattering angle theta(b). This isn't fulfilled where the nuclei touch, because absorption cuts off the wave. With a nuclear force, several b 
 + can have the same angle, and theta(b) can have a maximum. The classical cross section is infinite there (rainbow), but its integral isn't.
 +
 + Only valid for small scattering angles. The amplitudes are used as if their z-axis was perpendicular to the momentum transfer. 
 +/
module eikonal;

import std.math;
import std.complex;
import std.algorithm;
import kinematics;
import dynamics;
import absorption : NuclearPhase;
import angular_cut : AngularCut, unwrap;

/// momentum and strength of the Coulomb interaction in the center of mass system
struct WaveParameters
{
	double k;     // wave number [1/fm]
	double eta;   // Sommerfeld parameter Z1*Z2*e^2/(hbar*v)
	double gamma; // Lorentz factor of the center of mass system in the laboratory
	double rho;   // velocity of the center of mass divided by the velocity of the projectile in the cm system

	static WaveParameters create(TrajectoryParameters tps, bool relativistic) {
		WaveParameters result;
		result.eta = tps.Zp*tps.Zt*NatureConstants.ahc/(NatureConstants.hc*tps.beta);
		if (relativistic) {
			double b = tps.beta_cm;
			result.gamma = kinematics.gamma(b);
			result.k     = tps.At*NatureConstants.u*result.gamma*b/NatureConstants.hc;
			result.rho   = b/((tps.beta-b)/(1-tps.beta*b));
		} else {
			result.gamma = 1;
			result.k     = tps.reduced_mass*tps.beta/NatureConstants.hc;
			result.rho   = double(tps.Ap)/tps.At;
		}
		return result;
	}
	double lab_angle(double theta_cm) const { return atan2(sin(theta_cm), gamma*(cos(theta_cm)+rho)); }
	/// sum of f(theta_cm)*dOmega_cm/dOmega_lab for all angles in the cm system that belong to theta_lab
	double to_lab(scope double delegate(double) f, double theta_lab) const {
		double t = gamma*tan(theta_lab), root = 1+t*t*(1-rho*rho), sum = 0;
		if (root < 0) return 0; // larger than the maximum angle
		foreach(i,sign;[1,-1]) {
			double c = fmax(-1, fmin(1, (-t*t*rho + sign*sqrt(root))/(1+t*t)));
			if ((theta_lab < PI/2) != (c+rho > 0)) continue;
			if (theta_lab == 0 && i == 1) continue; // backward scattering, relevant only for the target
			double g = gamma*(c+rho);
			double theta = atan2(fabs(tan(theta_lab)*g), c);
			sum += f(theta) * (g*g+sin(theta)^^2)^^1.5/(gamma*fabs(1+rho*c));
		}
		return sum;
	}
}

/// cubic splines for many functions on the same points
private struct Splines
{
	double[]   x;
	double[][] y, y2; // values and second derivatives, [function][point]

	this(double[] x) { this.x = x; }
	void add(double[] values) {
		import gsl_import;
		import std.array;
		size_t n = values.length;
		assert(n == x.length);
		auto spline = gsl_spline_alloc(gsl_interp_cspline, n);
		scope(exit) gsl_spline_free(spline);
		gsl_spline_init(spline, x.ptr, values.ptr, n);
		y  ~= values;
		y2 ~= x.map!(x => gsl_spline_eval_deriv2(spline, x, null)).array;
	}
	// i is the interval, h its length, A and B are the weights of its ends
	private void locate(double at, out size_t i, out double h, out double A, out double B) const {
		size_t end = x.length-1;
		while (end-i > 1) {
			size_t middle = (i+end)/2;
			if (x[middle] <= at) i = middle; else end = middle;
		}
		h = x[i+1]-x[i];
		B = fmax(0, fmin(1, (at-x[i])/h));
		A = 1-B;
	}
	/// constant outside of the range
	void eval(double x, double[] result) const {
		size_t i; double h, A, B;
		locate(x, i, h, A, B);
		double C = (A*A*A-A)*h*h/6, D = (B*B*B-B)*h*h/6;
		foreach(f, ref r;result) r = A*y[f][i] + B*y[f][i+1] + C*y2[f][i] + D*y2[f][i+1];
	}
	/// derivative of a single function
	double derivative(size_t f, double x) const {
		size_t i; double h, A, B;
		locate(x, i, h, A, B);
		return (y[f][i+1]-y[f][i])/h + h/6*(-(3*A*A-1)*y2[f][i] + (3*B*B-1)*y2[f][i+1]);
	}
}

private extern(C) nothrow @nogc { double j0(double); double j1(double); } // C library

class Eikonal
{
	WaveParameters par;
	private {
		double[]       b;
		double         slope;     // d(log(imaginary phase))/d(log(b)) at the smallest impact parameter
		Splines        functions; // of log(b)
		enum { b_angle, log_absorption, real_ratio, coulomb, first_amplitude } // indices
		struct Channel { int level, abs_mu; bool elastic; } // for each pair of amplitudes (real and imaginary part)
		Channel[]      channels;
		int            n_initial;
		double[]       fine_x, fine_theta; // log(b) and angle, close enough to have at most one solution of theta(b)=theta in between
	}

	/+ b can have any smooth spacing, theta_cm are the scattering angles of the simulation (negative on the other side), twoI the spins of all 
	 + levels. amplitudes[i][initial substate][state] are the results of the coupled equations for b[i] without absorption, or null
	 + if they don't matter because of the absorption. This is allowed only at small b.
	 +/
	this(WaveParameters par, const double[] b, const double[] theta_cm, const NuclearPhase[] phase, const int[] twoI, const(Complex!double[][])[] amplitudes) {
		import std.array, std.exception;
		size_t n = b.length;
		assert(n >= 6 && theta_cm.length == n && phase.length == n && amplitudes.length == n);
		enforce(theta_cm.all!(t => isFinite(t)) && theta_cm[$-1] > 0, "scattering angles are needed to calculate differential cross sections");
		auto theta = unwrap(theta_cm);
		this.par  = par;
		this.b    = b.dup;
		functions = Splines(iota_map(n, i => log(b[i])));
		const x   = functions.x;
		functions.add(iota_map(n, i => b[i]*theta[i])); // almost constant for large b
		// ratio of real and imaginary phase is a much smoother function than the phases
		auto la = new double[n], ratio = new double[n];
		foreach(i;0..n) {
			bool relevant = phase[i].imaginary_part > 1e-30;
			la[i]    = relevant ? log(phase[i].imaginary_part) : -69;
			ratio[i] = relevant ? phase[i].real_part/phase[i].imaginary_part : i > 0 ? ratio[i-1] : 0;
		}
		slope = phase[0].imaginary_part > 1e-30 ? fmin(0, (la[1]-la[0])/(x[1]-x[0])) : 0;
		functions.add(la);
		functions.add(ratio);

		// y = b*(q-2*eta/b), with the momentum transfer q of the trajectory, goes to 0 like 1/b
		auto y = Splines(functions.x);
		y.add(iota_map(n, i => b[i]*2*par.k*sin(theta[i]/2) - 2*par.eta));
		auto correction = new double[n];
		correction[n-1] = -y.y[0][n-1];
		foreach_reverse(i;0..n-1) {
			double h = x[i+1]-x[i];
			correction[i] = correction[i+1] - h/2*(y.y[0][i]+y.y[0][i+1]) + h^^3/24*(y.y2[0][i]+y.y2[0][i+1]);
		}
		functions.add(correction);

		enum int fine = 8;
		foreach(i;0..(n-1)*fine+1) {
			fine_x     ~= i == (n-1)*fine ? x[n-1] : x[i/fine]+(x[i/fine+1]-x[i/fine])*(i%fine)/fine;
			fine_theta ~= angle_at(fine_x[$-1]);
		}

		size_t first = amplitudes.countUntil!(a => a.length > 0);
		enforce(amplitudes[$-1].length > 0, "no amplitudes for differential cross sections");
		n_initial = twoI[0]+1;
		foreach(initial;0..n_initial) {
			size_t state = 0;
			foreach(level,I2;twoI) foreach(M;0..I2+1) {
				int twoM = 2*M-I2, twoMi = 2*initial-twoI[0];
				channels ~= Channel(cast(int)level, abs(twoM-twoMi)/2, state == initial);
				functions.add(iota_map(n, i => amplitudes[max(i,first)][initial][state].re));
				functions.add(iota_map(n, i => amplitudes[max(i,first)][initial][state].im));
				++state;
			}
		}
	}
	private static double[] iota_map(size_t n, scope double delegate(size_t) f) {
		auto result = new double[n];
		foreach(i;0..n) result[i] = f(i);
		return result;
	}

	/// logarithm of the imaginary phase, extrapolated to small b
	private double log_imaginary(double x, const double[] f) const { 
		return x < functions.x[0] ? f[log_absorption]+slope*(x-functions.x[0]) : f[log_absorption]; 
	}

	/// angles smaller than this need larger impact parameters
	double min_angle() const { return angle_at(log(taper_start*b[$-1])); }
	double max_angle() const { return fmin(PI, fine_theta.map!(t => fabs(t)).maxElement); }
	private double angle_at(double x) const { double[1] f; functions.eval(x, f[]); return f[0]*exp(-x); }

	/// all log(b) with this scattering angle in the simulation, on any side of the target. Nothing if it is outside of the scan
	private double[] solutions(double theta_cm) const {
		double[] result;
		foreach(turn;-1..2) foreach(side;[1,-1]) {
			double target = 2*PI*turn+side*theta_cm;
			foreach(i;1..fine_x.length) {
				bool above = fine_theta[i-1] >= target;
				if (above == (fine_theta[i] >= target)) continue;
				double x1 = fine_x[i-1], x2 = fine_x[i];
				foreach(k;0..50) {
					double x = (x1+x2)/2;
					if ((angle_at(x) >= target) == above) x1 = x; else x2 = x;
				}
				result ~= (x1+x2)/2;
			}
		}
		return result;
	}

	/// dsigma/dOmega [fm^2/sr] of all levels from the classical relation between angle and impact parameter. Zero outside of the scan
	double[] classical(double theta_cm) const {
		auto result = new double[channels.map!(c => c.level).maxElement+1];
		auto f      = new double[functions.y.length];
		result[] = 0;
		foreach(x;solutions(theta_cm)) {
			functions.eval(x, f);
			double b      = exp(x);
			double dtheta = (functions.derivative(b_angle, x)-f[b_angle])/b; // d(theta)/d(log(b))
			double weight = b*b/(sin(theta_cm)*fabs(dtheta))*exp(-2*exp(log_imaginary(x,f)))/n_initial;
			foreach(i,c;channels) result[c.level] += weight*(f[first_amplitude+2*i]^^2+f[first_amplitude+2*i+1]^^2);
		}
		return result;
	}
	/// Rutherford cross section [fm^2/sr]
	double rutherford(double theta_cm) const { return (par.eta/(2*par.k*sin(theta_cm/2)^^2))^^2; }

	/// dsigma/dOmega [fm^2/sr] of all levels, including interference. The initial level is elastic scattering.
	double[] waves(double theta_cm) const {
		import gsl_import;
		double q     = 2*par.k*sin(theta_cm/2);
		int    mumax = channels.map!(c => c.abs_mu).maxElement;
		auto   J     = new double[mumax+1], f = new double[functions.y.length];
		auto   sum   = new Complex!double[channels.length];
		sum[] = complex(0.0,0.0);

		/+ The phase is about q*b + 2*eta*log(b), so take equal steps of u = q*b + c*log(b). The trapezoidal rule converges 
		 + very fast, because the integrand is smooth and vanishes at both ends.
		 +/
		enum double h = 0.25;
		double c     = 2*par.eta + 40;
		double x     = log(b[0]*1e-3), x_end = log(b[$-1]); // small b matters only for elastic scattering
		double ex    = exp(x);
		double u     = q*ex+c*x, u_end = q*b[$-1]+c*x_end;
		for (; u < u_end; u += h) {
			// solve for x
			foreach(i;0..50) {
				double dx = (q*ex+c*x-u)/(q*ex+c);
				x -= dx;
				ex = exp(x);
				if (fabs(dx) < 1e-7) break; // the next step would be smaller than 1e-14
			}
			double bi     = ex;
			double weight = h*bi*bi/(q*bi+c) * end_of_scan(bi/b[$-1]);
			functions.eval(x, f);
			double im     = exp(fmin(log_imaginary(x,f), 10.0));
			double coul   = 2*par.eta*(log(par.k)+x);
			bessel(q*bi, J);
			auto   wave   = expi(coul + f[coulomb] + f[real_ratio]*im) * exp(-im);
			foreach(i,ch;channels) {
				auto a = wave*complex(f[first_amplitude+2*i], f[first_amplitude+2*i+1]);
				if (ch.elastic) a = a-expi(coul); // unscattered Coulomb wave is added below
				sum[i] += a*(J[ch.abs_mu]*weight);
			}
		}
		// Coulomb amplitude int b db J_0(q*b)*exp(2*i*eta*log(k*b)) without the factor -i*k
		gsl_sf_result lnr, arg;
		gsl_sf_lngamma_complex_e(1, par.eta, &lnr, &arg);
		auto fc = q > 0 ? expi(2*arg.val + 2*par.eta*log(2*par.k/q)) * complex(0, -2*par.eta/(q*q)) : complex(double.infinity,0);
		auto result = new double[channels.map!(c => c.level).maxElement+1];
		result[] = 0;
		foreach(i,ch;channels) result[ch.level] += (ch.elastic ? sum[i]+fc : sum[i]).sqAbs * par.k^^2/n_initial;
		return result;
	}
	/// J_0(z), J_1(z), ...
	private static void bessel(double z, double[] J) {
		import gsl_import : gsl_sf_bessel_Jn_array;
		if (z < 2*J.length || J.length < 2) { gsl_sf_bessel_Jn_array(0, cast(int)J.length-1, z, J.ptr); return; }
		// upward recursion is stable for large z, and faster
		J[0] = j0(z);
		J[1] = j1(z);
		foreach(n;2..J.length) J[n] = 2*(n-1)/z*J[n-1]-J[n-2];
	}
	private static Complex!double expi(double phi) { return complex(cos(phi),sin(phi)); }
	/// smooth end, because a sharp one causes interference
	private enum taper_start = 0.6;
	static double end_of_scan(double x) {
		double s = (x-taper_start)/(1-taper_start);
		if (s <= 0) return 1;
		if (s >= 1) return 0;
		return 1/(1+exp(1/(1-s)-1/s));
	}
}

/// largest angle in the center of mass system [rad] for which the eikonal approximation is used in integrals
enum double largest_eikonal_angle = 0.35;

/+ Cross sections [fm^2] of all levels with interference between impact parameters, for the angles of the cut. This is an integral over 
 + the angle in the center of mass system, because several of them can belong to one laboratory angle. It stops if nothing is left 
 + beyond the grazing angle (center of mass), or at largest_eikonal_angle. stopped is true in the latter case, if there are more accepted angles.
 +/
double[] integrate_with_cut(const Eikonal e, const AngularCut cut, double grazing_angle, out bool stopped) {
	import std.parallelism;
	double measured(double theta) { return cut.cm ? theta : e.par.lab_angle(theta); }
	// steps have to be smaller than the resolution and the period of the interference pattern
	double step = PI/(e.par.k*20)/6;
	if (cut.resolution > 0) step = fmin(step, cut.resolution/4*1e-3/measured(1e-3));
	size_t n = cast(size_t)(largest_eikonal_angle/step), first = 0;
	while (first < n && measured((first+1)*step) < cut.min-8*cut.resolution) ++first;

	double[] sum, last;
	double   last_angle;
	auto     block = new double[][97]; // the first one is the last one of the previous block
	for (size_t start = first; start < n; start += block.length-1) {
		foreach(i, ref y;taskPool.parallel(block, 1)) {
			double theta = (start+i)*step;
			if (i == 0 && last.length) { y = last; continue; }
			y = e.waves(theta > 0 ? theta : step);
			y[] *= 2*PI*sin(theta);
		}
		if (sum.length == 0) { sum = new double[block[0].length]; sum[] = 0; }
		auto part = new double[sum.length];
		part[] = 0;
		foreach(i;1..block.length) {
			double t1 = measured((start+i-1)*step), t2 = measured((start+i)*step);
			auto   y1 = block[i-1], y2 = block[i];
			if (cut.resolution > 0) {
				part[] += y1[]*(step/2*cut.acceptance(t1)) + y2[]*(step/2*cut.acceptance(t2));
				continue;
			}
			// accepted part of this interval as fractions s1..s2
			double s1 = 0, s2 = 1;
			if (t1 == t2) { if (t1 < cut.min || t1 > cut.max) continue; }
			else {
				double sa = (cut.min-t1)/(t2-t1), sb = (cut.max-t1)/(t2-t1);
				s1 = fmax(0, fmin(sa,sb));
				s2 = fmin(1, fmax(sa,sb));
				if (s2 <= s1) continue;
			}
			part[] += y1[]*(step*((s2-s1)-(s2*s2-s1*s1)/2)) + y2[]*(step*(s2*s2-s1*s1)/2);
		}
		sum[] += part[];
		last       = block[$-1].dup;
		last_angle = (start+block.length-1)*step;
		if (measured(last_angle) > cut.max+8*cut.resolution) return sum;
		if (last_angle > grazing_angle && measured(last_angle) > cut.min+4*cut.resolution && all_levels(sum.length, l => part[l] <= 1e-5*sum[l])) return sum;
	}
	stopped = true;
	if (sum.length == 0) { sum = e.waves(largest_eikonal_angle); sum[] = 0; }
	return sum;
}
private bool all_levels(size_t n, scope bool delegate(size_t) f) {
	foreach(i;1..n) if (!f(i)) return false;
	return true;
}

/+ Average of a differential cross section over the angular resolution (see angular_cut module). y contains values for theta
 + = i*step, i=0,1,..., and has to be longer than the range of interest by about 5*sigma
 +/
double smear(const double[] y, double step, double theta, double sigma) {
	import gsl_import : gsl_sf_bessel_I0_scaled;
	double kappa = 1/sigma^^2, sum = 0;
	foreach(i;0..y.length) {
		double t = i*step;
		if (fabs(t-theta) > 9*sigma) continue;
		sum += y[i]*sin(t)*exp(-2*kappa*sin((t-theta)/2)^^2)*gsl_sf_bessel_I0_scaled(kappa*sin(t)*sin(theta));
	}
	return sum*step*kappa/(1-exp(-2*kappa));
}

version(unittest) {
	private double[] logarithmic(double b1, double b2, int n) {
		double[] b;
		foreach(i;0..n) b ~= b1*pow(b2/b1, double(i)/(n-1));
		return b;
	}
	private Eikonal create(WaveParameters par, double[] b, scope NuclearPhase delegate(double) phase, int I, scope Complex!double delegate(double,int) a) {
		double[]           theta;
		NuclearPhase[]     phases;
		Complex!double[][][] amplitudes;
		foreach(x;b) {
			theta  ~= 2*asin(fmin(1, fmax(par.eta,1e-6)/(par.k*x)));
			phases ~= phase(x);
			Complex!double[] states = [complex(1.0,0.0)];
			foreach(mu;-I..I+1) states ~= a(x,mu);
			amplitudes ~= [states];
		}
		return new Eikonal(par, b, theta, phases, [0,2*I], amplitudes);
	}
}
unittest { // no Coulomb interaction: analytic result for a(b) = b^|mu| * exp(-b^2/(2*s^2))
	enum double s = 4;
	auto par = WaveParameters(20, 0, 1, 0);
	auto wave = create(par, logarithmic(0.02, 60, 400), b => NuclearPhase(), 2, (b,mu) => complex(b^^abs(mu)*exp(-b*b/(2*s*s)),0.0));
	foreach(theta;[0.002,0.01,0.03]) {
		double q = 40*sin(theta/2), sum = 0;
		foreach(mu;-2..3) sum += (20*q^^abs(mu)*s^^(2*abs(mu)+2)*exp(-q*q*s*s/2))^^2;
		assert(isClose(wave.waves(theta)[1], sum, 1e-4));
	}
}
unittest { // elastic scattering by absorption without Coulomb interaction: Gaussian profile
	enum double k = 20;
	auto par  = WaveParameters(k, 0, 1, 0);
	// the absorption is chosen such that 1-exp(i*chi) = exp(-b^2/(2*s^2))
	enum double s = 4;
	auto wave = create(par, logarithmic(0.05, 60, 400), b => NuclearPhase(0, -log(-expm1(-b*b/(2*s*s)))), 1, (b,mu) => complex(0.0,0.0));
	foreach(theta;[0.002,0.01,0.03]) {
		double q = 2*k*sin(theta/2);
		assert(isClose(wave.waves(theta)[0], (k*s*s*exp(-q*q*s*s/2))^^2, 1e-3));
	}
}
unittest { 
	/+ Strong Coulomb field: elastic scattering without absorption is Rutherford scattering, inelastic scattering follows the classical 
	 + relation, and the integrals over the angle agree with those over the impact parameter in any case
	 +/
	import std.array;
	auto par   = WaveParameters(100, 60, 1.05, 0.4);
	Complex!double delegate(double,int) a = (b,mu) => complex(0.0,0.1*(mu+2))*exp(-b/15);
	auto wave  = create(par, logarithmic(5, 250, 100), b => NuclearPhase(), 2, a);
	foreach(theta;[0.02,0.05,0.09]) {
		assert(isClose(wave.waves(theta)[0], wave.rutherford(theta), 1e-6));
		assert(isClose(wave.waves(theta)[1], wave.classical(theta)[1], 0.03));
		assert(isClose(wave.classical(theta)[0], wave.rutherford(theta), 0.01)); // sin(theta) instead of theta
	}
	NuclearPhase delegate(double) phase = b => NuclearPhase(1.3*exp((12-b)/0.7), exp((12-b)/0.7));
	wave = create(par, logarithmic(8, 250, 150), phase, 2, a);
	double integral = 0, expected = 0, step = 5e-4;
	foreach(i;1..400) integral += 2*PI*sin(i*step)*step*wave.waves(i*step)[1];
	foreach(i;0..25000) { 
		double b = 0.01*(i+0.5); 
		foreach(mu;-2..3) expected += 2*PI*b*0.01*a(b,mu).sqAbs*phase(b).transmission;
	}
	assert(isClose(integral, expected, 2e-3));
	// angular cuts in both systems, with and without resolution
	bool stopped;
	assert(isClose(integrate_with_cut(wave, AngularCut(0,PI,true), 0.1, stopped)[1], integral, 1e-3) && !stopped);
	foreach(sigma;[0.0,0.01]) {
		double parts = 0;
		foreach(range;[[0.0,0.0123],[0.0123,double(PI)]]) parts += integrate_with_cut(wave, AngularCut(range[0],range[1],false,sigma), 0.1, stopped)[1];
		assert(isClose(parts, integral, 1e-3));
	}
	double t1 = 0.0401, t2 = 0.0702, part = 0;
	foreach(i;0..301) part += (i == 0 || i == 300 ? 0.5 : 1)*1e-4*wave.par.to_lab(t => 2*PI*sin(t1+i*(t2-t1)/300)*wave.waves(t)[1], t1+i*(t2-t1)/300)*(t2-t1)/0.03;
	assert(isClose(integrate_with_cut(wave, AngularCut(t1,t2), 0.1, stopped)[1], part, 2e-3));
	// but not each of the angles: interference
	double deviation = 0;
	foreach(i;50..120) deviation = fmax(deviation, wave.waves(i*1e-3)[1]/fmax(1e-3,wave.classical(i*1e-3)[1])-1);
	assert(deviation > 0.1);
}
unittest { // elastic scattering with Coulomb field and absorption
	auto par  = WaveParameters(100, 60, 1, 0);
	// slowly increasing absorption: classical result
	auto wave = create(par, logarithmic(1, 250, 150), b => NuclearPhase(0, 3*exp(-b*b/(2*15^^2))), 0, (b,mu) => complex(0.0,0.0));
	foreach(theta;[0.05,0.06,0.07]) assert(isClose(wave.waves(theta)[0], wave.classical(theta)[0], 0.05) && wave.classical(theta)[0] < 0.7*wave.rutherford(theta));
	// Sudden absorption at b=R: the edge of a shadow (Fresnel diffraction), 1/4 of the Rutherford cross section at the angle of R
	enum double R = 12;
	wave = create(par, logarithmic(5, 250, 400), b => NuclearPhase(0, exp((R-b)/0.1)), 0, (b,mu) => complex(0.0,0.0));
	double grazing = 2*asin(0.6/R), highest = 0;
	assert(isClose(wave.waves(grazing)[0]/wave.rutherford(grazing), 0.25, 0.1));
	assert(wave.waves(2*grazing)[0] < 0.02*wave.rutherford(2*grazing) && isClose(wave.waves(grazing/4)[0], wave.rutherford(grazing/4), 0.05));
	foreach(i;50..100) highest = fmax(highest, wave.waves(i*0.01*grazing)[0]/wave.rutherford(i*0.01*grazing));
	assert(highest > 1.2 && highest < 1.4); // first maximum of the Fresnel pattern is 1.37 for a sharp edge
}
unittest { 
	/+ An attractive nuclear potential can be described by its phase, or by the change of the angles. Then the angle has a maximum and 
	 + changes its sign, but the integral of the classical cross section doesn't change
	 +/
	import std.array;
	auto   par = WaveParameters(100, 60, 1, 0);
	auto   b   = logarithmic(7, 250, 300);
	double V(double b)     { return 60/(1+exp((b-10)/0.8)); } // real phase
	double slope(double b) { double f = V(b)/60; return -60*f*(1-f)/0.8; }
	auto   phase   = (double b, bool real_part) => NuclearPhase(real_part ? V(b) : 0, exp((12-b)/0.6));
	Complex!double[][] amplitudes(double b) { return [[complex(1.0,0.0), complex(0.1*exp(-b/15),0.0)]]; }
	Eikonal make(bool force) {
		auto theta = b.map!(b => 2*asin((2*par.eta/b + (force ? slope(b) : 0))/(2*par.k))).array;
		return new Eikonal(par, b, theta, b.map!(b => phase(b, !force)).array, [0,0], b.map!amplitudes.array);
	}
	auto with_phase = make(false), with_force = make(true);
	foreach(theta;[0.03,0.06,0.08,0.1,0.12]) foreach(level;0..2) 
		assert(isClose(with_phase.waves(theta)[level], with_force.waves(theta)[level], 2e-3));
	double[2] sum = 0;
	enum double step = 2e-5; // up to 0.079, slightly below the rainbow
	foreach(i;500..3950) foreach(j,e;[with_phase,with_force]) sum[j] += 2*PI*sin((i+0.5)*step)*step*e.classical((i+0.5)*step)[1];
	double[2] expected = 0; // the same range of angles
	foreach(i;0..100000) foreach(j;0..2) { 
		double x = 7+1e-3*(i+0.5)*2.4, t = fabs(2*asin((2*par.eta/x + j*slope(x))/(2*par.k)));
		if (t > 500*step && t < 3950*step) expected[j] += 2*PI*x*2.4e-3*0.01*exp(-2*x/15)*phase(x,false).transmission;
	}
	foreach(j;0..2) assert(isClose(sum[j], expected[j], 2e-3));
	assert(with_force.classical(0.05)[1] > with_phase.classical(0.05)[1]); // more than one impact parameter
}
unittest { // laboratory system, also for a projectile that is heavier than the target
	foreach(relativistic;[false,true]) foreach(A;[[40,208],[208,40]]) {
		auto   par = WaveParameters.create(TrajectoryParameters(A[0],A[1],20,20,0.5,1), relativistic);
		double sum = 0, expected = 0;
		enum N = 20000;
		double delegate(double) f = t => 1+cos(t)+t*t;
		foreach(i;0..N) {
			double t = PI*(i+0.5)/N;
			expected += f(t)*sin(t)*PI/N;
			sum      += par.to_lab(f,t)*sin(t)*PI/N;
		}
		assert(isClose(sum, expected, 0.02)); // singularity at the maximum angle
		foreach(t;[0.1,0.5]) if (A[0] == 40) assert(isClose(par.to_lab(x => x, par.lab_angle(t)) / par.to_lab(x => 1.0, par.lab_angle(t)), t, 1e-9));
	}
	// same angles as in the simulation
	auto dyn = simulate("relativistic", TrajectoryParameters(80,197,36,79,0.5,10), 1e-9, 1e6).summary;
	assert(isClose(WaveParameters.create(TrajectoryParameters(80,197,36,79,0.5,10), true).lab_angle(dyn.theta_cm), dyn.theta_lab, 1e-6));
}
unittest { // smearing doesn't change the integral
	auto y = new double[2000];
	foreach(i, ref v;y) v = exp(-(i*1e-3/0.2)^^2);
	double s1 = 0, s2 = 0;
	foreach(i;0..1500) { s1 += y[i]*sin(i*1e-3); s2 += smear(y, 1e-3, i*1e-3, 0.02)*sin(i*1e-3); }
	assert(isClose(s1, s2, 1e-4));
}
unittest { // fast calculation of the Bessel functions
	import gsl_import;
	auto J = new double[6];
	foreach(z;[0.0,3,11.9,12.1,500]) {
		Eikonal.bessel(z, J);
		foreach(n;0..6) assert(fabs(J[n]-gsl_sf_bessel_Jn(n,z)) < 1e-13);
	}
}
