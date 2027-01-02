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

/+ Nuclear forces, described by an optical potential 
 +
 +    U(r) = V(r) - i*W(r),  W >= 0
 +
 + The imaginary part describes absorption by nuclear reactions.
 + Nuclear reactions remove amplitude from all nuclear states. As long as W is the same for all of them, it commutes 
 + with the interaction in the coupled equations. The exact solution is then the solution without 
 + absorption multiplied with a common factor. All probabilities are reduced by the transmission
 +
 +    T = exp(-2/hbar * int W(r(t)) dt)
 +
 + r and t are measured in the center of mass system, because this is where optical potentials are defined. 
 + For a straight line this is the usual eikonal result with relativistic kinematics. 
 +
 + The real part V only changes the phase, by -1/hbar * int V(r(t)) dt. This matters if the amplitudes of different impact 
 + parameters are added (see eikonal module). By default, the influence of V on the trajectory is not considered. The change of the
 + scattering angle is then contained only in the phase: hbar*d(phase)/db is the change of the transverse momentum in first order. 
 + With add_nuclear_force() the attraction is a part of the equations of motion.
 + Both parts can excite the nuclei if their surface is deformed (see excitation module).
 +/
module absorption;

import std.math;
import kinematics;
import dynamics;
import folding;

/// a contribution to W(r) or -V(r) [MeV], r in [fm]
interface PotentialShape
{
	double opCall(double r) const;
	double derivative(double r) const; // [MeV/fm]
}

/// volume shape: W0*f(r), f(r) = 1/(1+exp((r-R)/a)),  or surface shape: -4*a*W0*df/dr (the maximum is W0)
class WoodsSaxon : PotentialShape
{
	double W0, R, a;
	bool   surface;
	this(double W0, double R, double a, bool surface = false) {
		if (!(W0 >= 0)) throw new Exception("depth of the potential has to be positive (absorption or attraction)");
		if (!(R >= 0 && a > 0)) throw new Exception("radius and diffuseness of a Woods-Saxon potential have to be positive");
		this.W0 = W0; this.R = R; this.a = a; this.surface = surface;
	}
	double opCall(double r) const {
		double x = (r-R)/a;
		if (x > 700) return 0;
		double f = 1/(1+exp(x));
		return surface ? 4*W0*f*(1-f) : W0*f;
	}
	double derivative(double r) const {
		double x = (r-R)/a;
		if (x > 700) return 0;
		double f = 1/(1+exp(x)), df = -f*(1-f)/a;
		return surface ? 4*W0*df*(1-2*f) : W0*df;
	}
}

/+ Potential given by a table. Interpolation is done without overshooting. W is constant 
 + below the first and zero above the last point
 +/
class TabulatedPotential : PotentialShape
{
	import gsl_import;
	private double[]    r, W;
	private gsl_spline *spline, smooth_spline;

	/+ smooth: use another spline with a continuous second derivative for derivative(). This is much better for solving the
	 + coupled equations, but only possible if the points describe the shape very well
	 +/
	this(double[] r, double[] W, bool smooth = false) {
		import std.algorithm, std.exception;
		enforce(r.length == W.length && r.length >= 3, "a tabulated potential needs at least 3 points");
		enforce(r[0] >= 0, "radius in a tabulated potential has to be positive");
		foreach(i;1..r.length) enforce(r[i] > r[i-1], "radius in a tabulated potential has to be increasing");
		enforce(W.all!(w => w >= 0), "potential in a table has to be positive (absorption or attraction)");
		this.r = r.dup;
		this.W = W.dup;
		spline = gsl_spline_alloc(gsl_interp_steffen, r.length);
		gsl_spline_init(spline, this.r.ptr, this.W.ptr, r.length);
		if (smooth) {
			smooth_spline = gsl_spline_alloc(gsl_interp_cspline, r.length);
			gsl_spline_init(smooth_spline, this.r.ptr, this.W.ptr, r.length);
		}
	}
	~this() {
		gsl_spline_free(spline);
		if (smooth_spline) gsl_spline_free(smooth_spline);
	}

	/// read two columns: r [fm] and W [MeV]. Everything after # is ignored
	static TabulatedPotential read(string filename) {
		auto columns = read_columns!2(filename, "two numbers, r and W");
		return new TabulatedPotential(columns[0], columns[1]);
	}
	double opCall(double x) const {
		if (x > r[$-1]) return 0;
		if (x < r[0])   return W[0];
		// without an accelerator object this can be used by many threads
		return gsl_spline_eval(cast(gsl_spline*)spline, x, null);
	}
	double derivative(double x) const {
		if (x > r[$-1] || x < r[0]) return 0;
		return gsl_spline_eval_deriv(cast(gsl_spline*)(smooth_spline ? smooth_spline : spline), x, null);
	}
}

/// read the first N columns of a file. Everything after # is ignored
private double[][N] read_columns(size_t N)(string filename, string expected) {
	import std.stdio, std.string, std.array, std.conv, std.algorithm;
	double[][N] result;
	int number = 0;
	foreach(line; File(filename).byLine) {
		++number;
		auto columns = line.findSplit("#")[0].split;
		if (columns.length == 0) continue;
		try {
			if (columns.length < N) throw new Exception("missing column");
			foreach(i,ref values;result) values ~= columns[i].to!double;
		}
		catch (Exception) throw new Exception(format("%s line %s: expected %s", filename, number, expected));
	}
	return result;
}

/+ Radial shape of the nuclear excitation, used instead of the derivative of the optical potential. It is given by a table with the attraction 
 + and the absorption for a deformation length of 1 fm [MeV/fm]. Positive numbers mean more attraction and more absorption where the surface 
 + bulges out, as for the optical potential. It is constant below the first and zero above the last point.
 +/
class TransitionPotential
{
	import gsl_import;
	private double[]    r;
	private double[][2] F;
	private gsl_spline*[2] splines; // continuous second derivative, this is better for solving the coupled equations

	this(double[] r, double[] attraction, double[] absorption) {
		import std.exception, std.algorithm, std.range;
		enforce(r.length == attraction.length && r.length == absorption.length && r.length >= 3, "a transition potential needs at least 3 points");
		enforce(r[0] >= 0, "radius in a transition potential has to be positive");
		foreach(i;1..r.length) enforce(r[i] > r[i-1], "radius in a transition potential has to be increasing");
		enforce(chain(r, attraction, absorption).all!(x => isFinite(x)), "numbers in a transition potential have to be finite");
		this.r = r.dup;
		F = [attraction.dup, absorption.dup];
		foreach(i,ref spline;splines) {
			spline = gsl_spline_alloc(gsl_interp_cspline, r.length);
			gsl_spline_init(spline, this.r.ptr, F[i].ptr, r.length);
		}
	}
	~this() { foreach(spline;splines) if (spline) gsl_spline_free(spline); }

	/// read three columns: r [fm], attraction and absorption [MeV/fm]
	static TransitionPotential read(string filename) {
		auto columns = read_columns!3(filename, "three numbers: r, attraction, and absorption");
		return new TransitionPotential(columns[0], columns[1], columns[2]);
	}
	/// takes the place of the derivatives [dV/dr,dW/dr] of the potential V-i*W
	double[2] opCall(double x) const {
		if (x > r[$-1]) return [0, 0];
		x = fmax(x, r[0]);
		return [gsl_spline_eval(cast(gsl_spline*)splines[0], x, null), -gsl_spline_eval(cast(gsl_spline*)splines[1], x, null)];
	}
	/// largest value at the end of the table, relative to the maximum. Should be small
	double remainder() const {
		double result = 0;
		foreach(values;F) {
			double largest = 0;
			foreach(f;values) largest = fmax(largest, fabs(f));
			if (largest > 0) result = fmax(result, fabs(values[$-1])/largest);
		}
		return result;
	}
}

/// optical potential for a given energy. V = -(sum of attractive + ratio*W) - folding_ratio*(folding part of W)
struct LocalPotential
{
	const(PotentialShape)[] absorptive, attractive;
	PotentialShape          folding; // is a part of W, null if not used
	double                  ratio = 0, folding_ratio = 0;

	private double sum(string f)(const(PotentialShape)[] terms, double r) const {
		double result = 0;
		foreach(term;terms) result += mixin("term"~f~"(r)");
		return result;
	}
	private double[2] VW(string f)(double r) const {
		double Wf = folding is null ? 0 : mixin("folding"~f~"(r)");
		double W  = sum!f(absorptive, r) + Wf;
		return [-sum!f(attractive, r) - ratio*W - folding_ratio*Wf, W];
	}
	/// real and imaginary part [V,W] in MeV
	double[2] opCall(double r) const     { return VW!""(r); }
	/// derivatives [dV/dr,dW/dr] in MeV/fm
	double[2] derivative(double r) const { return VW!".derivative"(r); }
	bool empty() const { return absorptive.length == 0 && attractive.length == 0 && folding is null; }
}

/// sum of any number of contributions
class OpticalPotential
{
	PotentialShape[] absorptive, attractive;
	FoldingPotential folding; // an additional term that depends on the energy, null if not used
	bool             real_folding = false; // use also the real part of the folding potential
	double           ratio = 0;            // add this*W to the attraction

	/+ Add a term, given in one of these forms:
	 +   ws:W0:R:a     volume Woods-Saxon
	 +   wsd:W0:R:a    surface (derivative) Woods-Saxon
	 +   file:NAME     table with two columns
	 +/
	void add_absorption(string description) { absorptive ~= parse(description, "absorption"); }
	/// same for the real part, a positive number means attraction. ratio:X adds X times the imaginary part.
	void add_real(string description) {
		import std.algorithm, std.conv;
		if (description.startsWith("ratio:")) ratio += description["ratio:".length..$].to!double;
		else attractive ~= parse(description, "real part of the potential");
	}
	private static PotentialShape parse(string description, string name) {
		import std.algorithm, std.array, std.conv;
		if (description.startsWith("file:")) return TabulatedPotential.read(description["file:".length..$]);
		auto parts = description.split(':');
		if (parts.length != 4 || !["ws","wsd"].canFind(parts[0])) 
			throw new Exception(name ~ " has to be given as ws:W0:R:a, wsd:W0:R:a, or file:NAME, not " ~ description);
		return new WoodsSaxon(parts[1].to!double, parts[2].to!double, parts[3].to!double, parts[0] == "wsd");
	}
	/// the potential for the energy of this collision
	LocalPotential local(CollisionDynamics dyn) const {
		LocalPotential result;
		result.absorptive = absorptive;
		result.attractive = attractive;
		result.ratio      = ratio;
		if (folding) {
			double E = energy_from_beta(dyn.tps.beta);
			result.folding = folding.potential(E, dyn.closing_velocity_cm);
			if (real_folding) result.folding_ratio = nn_real_ratio(E);
		}
		return result;
	}
}

/// let the real part of the potential act on the trajectory. Has to be called before the simulation
void add_nuclear_force(CollisionDynamics dyn, const OpticalPotential U) {
	auto local = U.local(dyn);
	dyn.nuclear_force = (double r) => -local.derivative(r)[0];
}

struct NuclearPhase
{
	double real_part      = 0; // phase shift by the real part, positive for attraction
	double imaginary_part = 0; // amplitudes are multiplied with exp(-imaginary_part)
	/// probability that no nuclear reaction happens
	double transmission() const { return exp(-2*imaginary_part); }
}

/// -1/hbar * int U(r(t)) dt
NuclearPhase nuclear_phase(CollisionDynamics dyn, const LocalPotential U) {
	if (U.empty) return NuclearPhase();
	/+ Substitution t = L/v*sinh(s): steps are small compared to the diffuseness when the nuclei are close, 
	 + and increase with distance. The trapezoidal rule converges very fast here.
	 +/
	double t0 = dyn.closest_approach_cm();
	double L  = fmax(dyn.separation_cm(t0), 5), v = dyn.closing_velocity_cm();
	enum   N  = 1000;
	double h  = asinh(300/L)/N; // up to a distance of at least 300 fm
	double[2] sum = 0;
	foreach(i;-N..N+1) {
		double r = dyn.separation_cm(t0+L/v*sinh(i*h));
		sum[] += h*cosh(i*h)*U(r)[];
	}
	sum[] *= L/v/NatureConstants.hbar;
	return NuclearPhase(-sum[0], sum[1]);
}
/// probability that no nuclear reaction happens
double transmission(CollisionDynamics dyn, const OpticalPotential U) {
	return U is null ? 1 : nuclear_phase(dyn, U.local(dyn)).transmission;
}

version(unittest) private class Gaussian : PotentialShape {
	double W0, s;
	this(double W0, double s) { this.W0 = W0; this.s = s; }
	double opCall(double r) const { return W0*exp(-(r/s)^^2); }
	double derivative(double r) const { return -2*r/s^^2*this.opCall(r); }
}
unittest { // straight line: compare with analytic integral, in both frames
	auto W = new OpticalPotential;
	W.absorptive ~= new Gaussian(30, 6);
	foreach(beta;[0.1,0.6,0.95]) foreach(b;[0.5,8.0,12.0]) foreach(frame;[ReferenceFrame.lab,ReferenceFrame.cm]) {
		auto tps = TrajectoryParameters(40,208,20,82,beta,b,frame,false);
		auto dyn = simulate("straightline", tps, 1e-9, 1e6);
		double bc = tps.beta_cm, v = ((beta-bc)/(1-beta*bc)+bc)*NatureConstants.c;
		double expected = -2/NatureConstants.hbar*30*6*sqrt(PI)/v*exp(-(b/6)^^2);
		assert(isClose(log(transmission(dyn,W)), expected, 1e-6));
	}
}
unittest { // the result doesn't depend on the frame of the simulation
	auto W = new OpticalPotential;
	W.add_absorption("ws:50:9:0.7");
	W.add_absorption("wsd:10:9.5:0.6");
	foreach(mode;["classical","relativistic"]) foreach(beta;[0.15,0.4,0.9]) {
		auto tps = TrajectoryParameters(40,208,20,82,beta,11);
		double lab = transmission(simulate(mode, tps, 1e-9, 1e6), W);
		tps.frame  = ReferenceFrame.cm;
		double cm  = transmission(simulate(mode, tps, 1e-9, 1e6), W);
		assert(lab > 0.001 && lab < 0.999);
		assert(isClose(lab, cm, 1e-6));
	}
}
unittest { // shapes
	auto volume = new WoodsSaxon(50,9,0.7), surface = new WoodsSaxon(10,9,0.7,true);
	assert(isClose(volume(9), 25) && isClose(surface(9), 10) && volume(1e4) == 0);
	double[] r, W;
	foreach(i;0..200) { r ~= 0.1*i; W ~= volume(r[$-1]); }
	auto table = new TabulatedPotential(r, W);
	foreach(x;[0.05,5.55,9.03,13.37]) assert(isClose(table(x), volume(x), 1e-3));
	assert(table(25) == 0);
	foreach(shape;[cast(PotentialShape)volume,surface,table]) foreach(x;[5.52,9.03,13.37]) 
		assert(isClose(shape.derivative(x), (shape(x+1e-5)-shape(x-1e-5))/2e-5, 1e-4));
	assert(isClose(table.derivative(9.52), volume.derivative(9.52), 1e-2) && table.derivative(25) == 0);
	import std.exception;
	assertThrown(new WoodsSaxon(-50,9,0.7));
	assertThrown(new TabulatedPotential([1,2,3],[-1,-1,-1]));
	assertThrown((new OpticalPotential).add_absorption("ws:50:9"));
}
unittest { // transition potential
	double[] r, V, W;
	auto v = new WoodsSaxon(50,9,0.7), w = new WoodsSaxon(40,9.5,0.8);
	foreach(i;0..201) { r ~= 0.1*i; V ~= -v.derivative(r[$-1]); W ~= -w.derivative(r[$-1]); }
	auto F = new TransitionPotential(r, V, W);
	auto U = LocalPotential([w], [v]);
	foreach(x;[3.33,9.03,13.37]) foreach(i;0..2) assert(isClose(F(x)[i], U.derivative(x)[i], 1e-5));
	assert(F(25) == [0,0] && F.remainder < 1e-4 && new TransitionPotential([1,2,3],[1,2,1],[0,0,0]).remainder == 0.5);
	import std.exception;
	assertThrown(new TransitionPotential([1,2,2],[1,2,1],[0,0,0]));
	assertThrown(new TransitionPotential([1,2,3],[1,2,1],[0,0]));
}
unittest { // t-rho-rho on a straight line is the optical limit of the Glauber theory (Gaussian densities), in both frames
	enum double E = 300, b = 6;
	auto W = new OpticalPotential;
	W.folding = new FoldingPotential([40,12], [20,6], [["gauss:3.3","gauss:3.3"],["gauss:2.3","gauss:2.3"]]);
	double s2 = (3.3^^2+2.3^^2)/3 + nn_range(E);
	double expected = -0.1*(sigma_pp(E)+sigma_np(E))/2*40*12*exp(-b*b/(2*s2))/(2*PI*s2);
	foreach(frame;[ReferenceFrame.lab,ReferenceFrame.cm]) {
		auto tps = TrajectoryParameters(40,12,20,6,beta_from_energy(E),b,frame,false);
		assert(isClose(log(transmission(simulate("straightline", tps, 1e-9, 1e6), W)), expected, 1e-5));
	}
}
unittest { // real part
	auto U = new OpticalPotential;
	U.add_absorption("ws:50:9:0.7");
	U.add_real("ws:30:8.5:0.8");
	U.add_real("ratio:0.4");
	auto dyn = simulate("relativistic", TrajectoryParameters(40,208,20,82,0.4,11), 1e-9, 1e6);
	auto phase = nuclear_phase(dyn, U.local(dyn));
	auto V = new OpticalPotential, W = new OpticalPotential;
	V.add_absorption("ws:30:8.5:0.8");
	W.add_absorption("ws:50:9:0.7");
	double v = nuclear_phase(dyn, V.local(dyn)).imaginary_part, w = nuclear_phase(dyn, W.local(dyn)).imaginary_part;
	assert(isClose(phase.imaginary_part, w, 1e-12) && isClose(phase.real_part, v+0.4*w, 1e-12) && v > 0.05);
	auto d = U.local(dyn).derivative(9), plus = U.local(dyn)(9+1e-5), minus = U.local(dyn)(9-1e-5);
	foreach(i;0..2) assert(isClose(d[i], (plus[i]-minus[i])/2e-5, 1e-6));
	assert(d[0] > 0 && d[1] < 0);
	// folding potential
	U = new OpticalPotential;
	U.folding = new FoldingPotential([40,208], [20,82], (string[2][2]).init);
	assert(nuclear_phase(dyn, U.local(dyn)).real_part == 0);
	U.real_folding = true;
	phase = nuclear_phase(dyn, U.local(dyn));
	assert(isClose(phase.real_part, phase.imaginary_part*nn_real_ratio(energy_from_beta(0.4)), 1e-12));
}
unittest { // a weak nuclear force changes the transverse momentum by hbar*d(phase)/db
	auto U = new OpticalPotential;
	U.add_absorption("ws:0:9:0.7");
	U.add_real("ws:0.5:9:0.7");
	enum double b = 11, h = 0.02;
	foreach(mode;["classical","relativistic"]) foreach(beta;[0.2,0.5,0.8]) {
		CollisionDynamics run(double b, bool force) {
			auto dyn = create_dynamics(mode, TrajectoryParameters(40,208,20,82,beta,b,ReferenceFrame.cm));
			if (force) add_nuclear_force(dyn, U);
			return simulate(dyn, 1e-9, 1e6);
		}
		double phase(double b) { auto dyn = run(b, false); return nuclear_phase(dyn, U.local(dyn)).real_part; }
		auto   tps    = TrajectoryParameters(40,208,20,82,beta,b);
		double bc     = tps.beta_cm;
		double k      = (mode == "classical" ? tps.reduced_mass*beta : 208*NatureConstants.u*gamma(bc)*bc)/NatureConstants.hc;
		double change = run(b, true).summary.theta_cm - run(b, false).summary.theta_cm;
		assert(change < 0 && isClose(k*change, (phase(b+h)-phase(b-h))/(2*h), 0.03));
	}
}
