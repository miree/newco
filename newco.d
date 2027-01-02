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

pragma(lib, "gsl");
pragma(lib, "gslcblas");
pragma(lib, "m");

import std.stdio;
import std.math;
import std.conv;
import std.format;
import std.algorithm;
import std.array;
import std.complex : Complex;
import std.range : enumerate, iota;

import kinematics;
import trajectory;
import dynamics;
import multipole;
import excitation;
import giant_dipole;
import absorption;
import folding;
import angular_cut;
import impact_parameters;
import decay;
import stopping;
import eikonal;

/// everything that can be configured on the command line, except the trajectory parameters
struct Settings
{
	string[] modes;
	Nucleus  nucleus; // nucleus that gets excited
	int      excited = 0; // 0=projectile, 1=target
	double   accuracy  = 1e-9; // accuracy of trajectories
	double   timeframe = 1e6;  // simulation from -timeframe to timeframe [zs]
	ExcitationSettings excitation;
	OpticalPotential potential;  // null if there is none
	bool       nuclear = false;  // nuclear excitation by this potential
	bool       nuclear_force = false; // the real part of this potential acts on the trajectories
	string     distribution_file; // write differential cross sections into this file
	double     distribution_min, distribution_max; // [rad], nan for the default
	int        distribution_points = 200;
	bool       distribution_dtheta = false; // write dsigma/dtheta instead of dsigma/dOmega
	bool       use_cut = false; // print cross sections also for a limited range of scattering angles
	AngularCut cut;
	bool       gammas = false; // print gamma ray yields and angular distributions
	double[]   gamma_angles;   // [rad]
	string       gamma_file;   // write angular distributions into this file
	Conversion[] conversions;
	double     gamma_beta;     // velocity of the nucleus at the time of the decay, nan for the default
	bool        use_target = false; // average over the energy loss in a thick target
	ThickTarget target;
	bool        multiple_scattering = false; // is included in cut.resolution
	bool     substates = false;
	string   trajectory_file;
}

/// parse something like "0.6166:2+" or "0.3:3/2"
Level parse_level(string s) {
	auto parts = s.split(':');
	if (parts.length != 2) throw new Exception("level has to be given as energy:spin, not " ~ s);
	string spin = parts[1];
	int parity = 0;
	if (spin.endsWith("+")) parity =  1;
	if (spin.endsWith("-")) parity = -1;
	if (parity != 0) spin = spin[0..$-1];
	double I = spin.endsWith("/2") ? spin[0..$-2].to!double/2 : spin.to!double;
	if (I < 0 || fabs(2*I-round(2*I)) > 1e-9) throw new Exception("spin has to be integer or half integer in " ~ s);
	return Level(parts[0].to!double, cast(int)lround(2*I), parity);
}
/// parse something like "0:1:E2:61.8"
MatrixElement parse_matrix_element(string s) {
	auto parts = s.split(':');
	if (parts.length != 4 || parts[2].length < 2 || !"EMem".canFind(parts[2][0])) 
		throw new Exception("matrix element has to be given as from:to:multipolarity:value, not " ~ s);
	import std.ascii : toUpper;
	return MatrixElement(parts[0].to!int, parts[1].to!int, Multipolarity(cast(char)parts[2][0].toUpper, parts[2][1..$].to!int), parts[3].to!double);
}
unittest {
	assert(parse_level("0.3:3/2-") == Level(0.3,3,-1));
	assert(parse_level("0.6166:2+") == Level(0.6166,4,1));
	assert(parse_level("1:1.5") == Level(1,3,0));
	assert(parse_matrix_element("0:1:m1:-0.5") == MatrixElement(0,1,Multipolarity('M',1),-0.5));
}

/// parse something like "0:1:E2:1.4"
DeformationLength parse_deformation_length(string s) {
	auto me = parse_matrix_element(s);
	if (me.pole.type != 'E') throw new Exception("deformation length is only possible for electric multipoles, not " ~ s);
	return DeformationLength(me.from, me.to, me.pole.lambda, me.value);
}

/// parse something like "0:1:E3:FILE", or only "FILE" for all transitions
TransitionShape parse_transition_potential(string s) {
	import std.regex;
	auto m = s.matchFirst(regex(`^(\d+):(\d+):([A-Za-z])(\d+):(.+)$`));
	if (m.empty) return TransitionShape(0, 0, 0, TransitionPotential.read(s));
	if (!"Ee".canFind(m[3]) || m[4].to!int == 0) throw new Exception("transition potential is only possible for electric multipoles, not " ~ s);
	return TransitionShape(m[1].to!int, m[2].to!int, m[4].to!int, TransitionPotential.read(m[5]));
}

/// parse something like "target:fermi:6.5:0.5" or "projectile-n:ho:2.4", result is [projectile,target][protons,neutrons]
string[2][2] parse_densities(string[] densities) {
	string[2][2] result;
	foreach(s;densities) {
		auto parts = s.findSplit(":");
		int  found = 0;
		foreach(n,nucleus;["projectile","target"]) foreach(i,suffix;["-p","-n"]) 
			if (parts[0] == nucleus || parts[0] == nucleus~suffix) {
				result[n][i] = parts[2];
				++found;
			}
		if (!found || !parts[2].length) throw new Exception("density has to be given as projectile[-p|-n]:shape or target[-p|-n]:shape, not " ~ s);
	}
	return result;
}
unittest {
	assert(parse_densities(["target:gauss:3","target-n:ho:2","projectile-p:file:a:b"]) == [["file:a:b",""],["gauss:3","ho:2"]]);
}

/// result of the simulation of a single collision
struct Collision
{
	TrajectorySummary trajectory;
	ExcitationResult  excitation; // absorption is included in the probabilities
	double            transmission = 1; // probability that no nuclear reaction happens
	NuclearPhase      phase;            // same information and the real part of the phase
}

void write_trajectory(File f, CollisionDynamics dyn) {
	foreach(i; 0..dyn.worldlines[0].points.length) {
		auto p1 = &dyn.worldlines[0].points[i], p2 = &dyn.worldlines[1].points[i];
		f.writefln("%15f %15f %15f %15f", p1.x[0], p1.y[0], p2.x[0], p2.y[0]);
	}
}

/+ Calculate the trajectories, with the nuclear force if there is one. In the relativistic mode this is only possible in the center of mass 
 + system. The other modes keep their system, because the approximations of the magnetic mode depend on it.
 +/
CollisionDynamics simulate_collision(TrajectoryParameters tps, string mode, const Settings settings) {
	if (settings.nuclear_force && mode == "relativistic") tps.frame = ReferenceFrame.cm;
	auto dyn = create_dynamics(mode, tps);
	if (settings.nuclear_force) add_nuclear_force(dyn, settings.potential);
	return simulate(dyn, settings.accuracy, settings.timeframe);
}

/+ driver of the simulation:
 + select physics class based on mode, calculate trajectories and (if there are any levels) the excitation.
 + The excitation is set to zero if the transmission is smaller than min_transmission.
 +/ 
Collision collide(TrajectoryParameters tps, string mode, const Settings settings, string trajectory_file = null, double min_transmission = 0) {
	auto dyn = simulate_collision(tps, mode, settings);
	Collision result;
	result.trajectory = dyn.summary;
	if (trajectory_file.length) write_trajectory(trajectory_file == "-" ? stdout : File(trajectory_file, "w+"), dyn);
	LocalPotential potential;
	if (settings.potential) {
		potential           = settings.potential.local(dyn);
		result.phase        = nuclear_phase(dyn, potential);
		result.transmission = result.phase.transmission;
		// The momentum transfer contains the attraction. For straight lines, it is taken from the relativistic trajectories
		if (settings.nuclear_force) result.phase.real_part = 0;
	}
	if (settings.nucleus.levels.length && result.transmission < min_transmission) { // the excitation doesn't matter
		result.excitation.level_probability = new double[settings.nucleus.levels.length];
		result.excitation.state_probability = new double[settings.nucleus.levels.map!(l => l.twoI+1).sum];
		result.excitation.level_probability[] = 0;
		result.excitation.state_probability[] = 0;
	}
	else if (settings.nucleus.levels.length) 
		result.excitation = new CoupledChannels(dyn, settings.excited, settings.nucleus, settings.nuclear ? potential : LocalPotential()).run(settings.excitation);
	result.excitation.level_probability[] *= result.transmission;
	result.excitation.state_probability[] *= result.transmission;
	return result;
}

/// probability to be in one of the states of the giant dipole resonance
double giant_probability(const Collision c, const Settings settings) {
	return c.excitation.level_probability[settings.nucleus.low_levels.length..$].sum;
}

double source_charge(TrajectoryParameters tps, const Settings settings) { return settings.excited == 0 ? tps.Zt : tps.Zp; }

double winther_alder_probability(TrajectoryParameters tps, const Settings settings, int level) {
	return excitation.winther_alder_probability(settings.nucleus, level, tps.beta, tps.b_recoil, source_charge(tps, settings));
}
double winther_alder_giant(TrajectoryParameters tps, const Settings settings) {
	return excitation.winther_alder_probability_giant(settings.nucleus, tps.beta, tps.b_recoil, source_charge(tps, settings));
}
/+ In a strongly contracted field, large virtual excitations happen for a very short time during the collision. They
 + are described correctly only if the field doesn't change much over the size of the nucleus.
 +/
void check_field_extension(TrajectoryParameters tps, const Settings settings) {
	double radius = 1.25*cbrt(cast(double)(settings.excited == 0 ? tps.Ap : tps.At));
	if (settings.nucleus.levels.length && tps.b/gamma(tps.beta) < radius) 
		stderr.writefln("Warning: at %.4g MeV/u and b=%.4g fm the field is contracted to b/gamma=%.2g fm, less than the nuclear radius of %.2g fm. " ~
			"Coupled channels results are reliable only in first order, i.e. for small excitation probabilities.",
			energy_from_beta(tps.beta), tps.b, tps.b/gamma(tps.beta), radius);
}
string spin_name(int twoI) { return twoI % 2 ? format("%s/2", twoI) : format("%s", twoI/2); }

string potential_text(const Settings settings) {
	return settings.nuclear ? " (including absorption and nuclear excitation, except for Winther/Alder)" : " (including absorption, except for Winther/Alder)";
}

/// results for one set of trajectory parameters in human readable form
void report(TrajectoryParameters tps, const Settings settings) {
	writefln("projectile A=%s Z=%s, target A=%s Z=%s, E = %.6g MeV/u, beta = %.6g", tps.Ap, tps.Zp, tps.At, tps.Zt, energy_from_beta(tps.beta), tps.beta);
	writefln("impact parameter b = %.6g fm, with recoil correction for straight line %.6g fm", tps.b, tps.b_recoil);
	double theta = 2*atan(tps.a/tps.b);
	writefln("Rutherford scattering angle %.6g rad (cm system)", theta);
	Collision[] results;
	foreach(mode;settings.modes) {
		// use separate files if there is more than one mode
		string file = settings.trajectory_file;
		if (file.length && settings.modes.length > 1) file ~= "." ~ mode;
		results ~= collide(tps, mode, settings, file);
	}
	writefln("\n%-14s %12s %14s %14s %14s", "mode", "d_min [fm]", "theta_cm", "theta_lab", settings.potential ? "transmission" : "");
	foreach(i,mode;settings.modes) with(results[i].trajectory)
		writefln("%-14s %12.6g %14.6g %14.6g %14s", mode, dmin, theta_cm, theta_lab, 
			settings.potential ? format("%.6e", results[i].transmission) : "");

	auto levels = settings.nucleus.low_levels;
	if (levels.length == 0) return;
	if (results.any!(r => r.transmission > 1e-3)) check_field_extension(tps, settings);
	writefln("\nexcitation probabilities of the %s%s", settings.excited == 0 ? "projectile" : "target",
		settings.potential ? potential_text(settings) : "");
	writef("%5s %10s %6s %6s", "level", "E [MeV]", "I", settings.substates ? "M" : "");
	foreach(mode;settings.modes) writef(" %14s", mode);
	writefln(" %14s", "Winther/Alder");
	size_t s = 0;
	foreach(l,level;levels) {
		writef("%5s %10.6g %6s %6s", l, level.E, spin_name(level.twoI), "");
		foreach(ref r;results) writef(" %14.6e", r.excitation.level_probability[l]);
		double wa = winther_alder_probability(tps, settings, cast(int)l);
		if (wa > 0) writefln(" %14.6e", wa);
		else        writefln(" %14s", "-");
		for (int twoM = -level.twoI; twoM <= level.twoI; twoM += 2, ++s) if (settings.substates) {
			writef("%5s %10s %6s %6s", "", "", "", (twoM < 0 ? "-" : "") ~ spin_name(abs(twoM)));
			foreach(ref r;results) writef(" %14.6e", r.excitation.state_probability[s]);
			writeln();
		}
	}
	if (settings.nucleus.n_giant) {
		writef("%5s %10s %6s %6s", "GDR", "", "", "");
		foreach(ref r;results) writef(" %14.6e", giant_probability(r, settings));
		writefln(" %14.6e", winther_alder_giant(tps, settings));
	}
}

/+ Integral of 2*pi*b*P over the impact parameter. The points b can have any smooth spacing.
 + (trapezoidal rule over the number of the point with 4th order end corrections)
 +/
double integrate_cross_section(const double[] b, const double[] P) {
	assert(b.length >= 6);
	static immutable double[3] end_weights = [3.0/8, 7.0/6, 23.0/24];
	double sum = 0;
	auto   h   = log_steps(b);
	foreach(i;0..b.length) {
		size_t from_end = min(i, b.length-1-i);
		sum += (from_end < 3 ? end_weights[from_end] : 1) * h[i] * 2*PI*b[i]*b[i]*P[i];
	}
	return sum;
}
unittest {
	double[] b, P;
	foreach(i;0..50) { b ~= 10*exp(0.1*i); P ~= b[$-1]^^-4; }
	assert(isClose(integrate_cross_section(b,P), PI*(b[0]^^-2-b[$-1]^^-2), 1e-4));
	b = absorption_spacing(10, 1000, 80);
	P = b.map!(b => b^^-4).array;
	assert(isClose(integrate_cross_section(b,P), PI*(b[0]^^-2-b[$-1]^^-2), 1e-4));
}

/// collisions for many trajectory parameters
class Scan
{
	TrajectoryParameters[] points;
	Collision[]            results; // [point*number of modes+mode]
	double                 weight = 1; // for the average over the energies in a thick target
	private const Settings settings;
	private double[]       theta_relativistic, theta_cm_relativistic; // calculated only if needed

	this(TrajectoryParameters[] points, const Settings settings, double weight = 1) {
		import std.parallelism;
		this.points   = points;
		this.settings = settings;
		this.weight   = weight;
		size_t M = settings.modes.length;
		results  = new Collision[](points.length*M);
		foreach(i, ref r; taskPool.parallel(results, 1)) r = collide(points[i/M], settings.modes[i%M], settings, null, 1e-9);

		// highest energy and smallest impact parameter are the most critical ones, but only if there is something left after absorption
		size_t[] relevant;
		foreach(i;0..points.length) if (results[i*M..(i+1)*M].any!(r => r.transmission > 1e-3)) relevant ~= i;
		if (relevant.length) check_field_extension(points[relevant.minElement!(i => points[i].b/gamma(points[i].beta))], settings);
	}

	double[] b() { return points.map!(p => p.b).array; }
	/// some quantity f(collision) for all points
	double[] column(size_t mode, scope double delegate(ref Collision) f) {
		double[] result;
		foreach(i;0..points.length) result ~= f(results[i*settings.modes.length+mode]);
		return result;
	}
	double[] winther_alder(size_t level) { return points.map!(p => winther_alder_probability(p, settings, cast(int)level)).array; }

	private double angle(TrajectorySummary s) { return settings.cut.cm ? s.theta_cm : s.theta_lab; }
	/// scattering angles of the relativistic mode, in the reference frame of the angular cut
	double[] relativistic_angles() {
		import std.parallelism;
		if (theta_relativistic.length) return theta_relativistic;
		theta_relativistic = new double[points.length];
		foreach(i, ref t; taskPool.parallel(theta_relativistic, 1)) 
			t = angle(simulate_collision(points[i], "relativistic", settings).summary);
		return theta_relativistic;
	}
	/// same, always in the center of mass system
	double[] angles_cm_relativistic() {
		import std.parallelism;
		if (theta_cm_relativistic.length) return theta_cm_relativistic;
		theta_cm_relativistic = new double[points.length];
		foreach(i, ref t; taskPool.parallel(theta_cm_relativistic, 1)) 
			t = simulate_collision(points[i], "relativistic", settings).summary.theta_cm;
		return theta_cm_relativistic;
	}
	/// There is no scattering angle in a straight line, so use those of the relativistic mode.
	double[] angles(size_t mode) {
		return settings.modes[mode] == "straightline" ? relativistic_angles() : column(mode, (ref r) => angle(r.trajectory));
	}

	/// all results as a table
	void print_table() {
		size_t M    = settings.modes.length;
		auto levels = settings.nucleus.low_levels;
		bool giant  = settings.nucleus.n_giant > 0;
		string[] names = ["E[MeV/u]", "beta", "b[fm]"];
		foreach(mode;settings.modes) names ~= ["dmin_"~mode, "theta_cm_"~mode, "theta_lab_"~mode];
		names ~= "theta_cm_rutherford";
		if (settings.potential) foreach(mode;settings.modes) names ~= "transmission_"~mode;
		foreach(l;1..levels.length) {
			foreach(mode;settings.modes) names ~= format("P%s_%s", l, mode);
			names ~= format("P%s_winther_alder", l);
		}
		if (giant) {
			foreach(mode;settings.modes) names ~= "PGDR_"~mode;
			names ~= "PGDR_winther_alder";
		}
		writeln("#", names.enumerate(1).map!(n => format("%24s", format("%s:%s", n[0], n[1]))).join(" "));
		foreach(i,tps;points) {
			double[] row = [energy_from_beta(tps.beta), tps.beta, tps.b];
			foreach(ref r;results[i*M..(i+1)*M]) with(r.trajectory) row ~= [dmin, theta_cm, theta_lab];
			row ~= 2*atan(tps.a/tps.b);
			if (settings.potential) foreach(ref r;results[i*M..(i+1)*M]) row ~= r.transmission;
			foreach(l;1..levels.length) {
				foreach(ref r;results[i*M..(i+1)*M]) row ~= r.excitation.level_probability[l];
				row ~= winther_alder_probability(tps, settings, cast(int)l);
			}
			if (giant) {
				foreach(ref r;results[i*M..(i+1)*M]) row ~= giant_probability(r, settings);
				row ~= winther_alder_giant(tps, settings);
			}
			writeln(" ", row.map!(x => format("%24.12g", x)).join(" "));
		}
	}
}
/// weighted average of f(scan), 
double average(Scan[] scans, scope double delegate(Scan) f) {
	double sum = 0;
	foreach(scan;scans) sum += scan.weight*f(scan);
	return sum;
}

/// cross sections for scans of the impact parameter, averaged over the energies in the target
void report_cross_sections(Scan[] scans, const Settings settings) {
	auto   levels = settings.nucleus.low_levels;
	auto   b      = scans[0].b;
	if (settings.potential) {
		writefln("# reaction cross sections in mbarn, assuming complete absorption for b < %.6g fm", b[0]);
		foreach(m,mode;settings.modes) {
			writefln("# %22s %14.6g", mode, scans.average(s => 10*(PI*b[0]*b[0]+integrate_cross_section(b, s.column(m, (ref r) => 1-r.transmission)))));
			double T = scans.map!(s => s.results[m].transmission).maxElement;
			if (T > 1e-3) 
				stderr.writefln("Warning: %s: transmission at b=%.4g fm is still %.2g. Start at a smaller impact parameter to get correct cross sections", mode, b[0], T);
		}
	}
	if (levels.length < 2 && !settings.nucleus.n_giant) return;
	writefln("# cross sections for impact parameters from %.6g to %.6g fm in mbarn%s", b[0], b[$-1],
		settings.potential ? potential_text(settings) : "");
	foreach(l;1..levels.length) {
		foreach(m,mode;settings.modes) 
			writefln("# level %s %14s %14.6g", l, mode, scans.average(s => 10*integrate_cross_section(b, s.column(m, (ref r) => r.excitation.level_probability[l]))));
		if (!(scans[0].winther_alder(l)[0] > 0)) continue;
		writefln("# level %s %14s %14.6g", l, "Winther/Alder", scans.average(s => 10*integrate_cross_section(b, s.winther_alder(l))));
		writefln("# level %s %14s %14.6g (above b = %.6g fm, not included in the numbers above)", l, "Winther/Alder", 
			scans.average(s => 10*winther_alder_cross_section(settings.nucleus, cast(int)l, s.points[$-1].beta, s.points[$-1].b_recoil, source_charge(s.points[$-1], settings))), b[$-1]);
	}
	if (settings.nucleus.n_giant) {
		foreach(m,mode;settings.modes) 
			writefln("# GDR     %14s %14.6g", mode, scans.average(s => 10*integrate_cross_section(b, s.column(m, (ref r) => giant_probability(r, settings)))));
		writefln("# GDR     %14s %14.6g", "Winther/Alder", scans.average(s => 10*integrate_cross_section(b, s.points.map!(p => winther_alder_giant(p, settings)).array)));
	}
	if (settings.potential && (settings.use_cut || settings.distribution_file.length)) check_impact_parameters_for_waves(scans, settings);
	if (settings.use_cut) report_cut(scans, settings);
	if (settings.distribution_file.length) report_distribution(scans, settings);
	if (settings.gammas)  report_gammas(scans, settings);
}

/// everything that is needed for interference between impact parameters, one for each energy in the target
Eikonal[] create_eikonals(Scan[] scans, const Settings settings, size_t m) {
	import std.range : iota;
	string mode = settings.modes[m];
	size_t M = settings.modes.length;
	Eikonal[] result;
	foreach(s;scans) {
		auto par = WaveParameters.create(s.points[0], mode != "classical" && mode != "magnetic");
		result ~= new Eikonal(par, s.b, mode == "straightline" ? s.angles_cm_relativistic : s.column(m, (ref r) => r.trajectory.theta_cm),
			iota(s.points.length).map!(i => s.results[i*M+m].phase).array, settings.nucleus.low_levels.map!(l => l.twoI).array,
			iota(s.points.length).map!((i) { Complex!double[][] a = s.results[i*M+m].excitation.amplitudes; return a; }).array);
	}
	return result;
}
/// warnings if the impact parameters are not suitable for cross sections with interference
void check_impact_parameters_for_waves(Scan[] scans, const Settings settings) {
	size_t M = settings.modes.length;
	foreach(m,mode;settings.modes) {
		foreach(s;scans[$/2..$/2+1]) foreach(i;1..s.points.length) {
			double T1 = s.results[(i-1)*M+m].transmission, T2 = s.results[i*M+m].transmission;
			if (T1 < 0.5 && T2 >= 0.5 && s.b[i]-s.b[i-1] > 0.5) 
				stderr.writefln("Warning: %s: distance of the impact parameters is %.2g fm where absorption starts. Use more --steps for the cross sections with interference", mode, s.b[i]-s.b[i-1]);
		}
	}
}

/// Cross sections for the angular range settings.cut, with interference between impact parameters, in mbarn. Empty if this is not possible
double[] waves_in_cut(Scan[] scans, const Settings settings, size_t m) {
	if (!settings.potential || scans.any!(s => s.results[m].transmission > 1e-3)) return [];
	size_t L = settings.nucleus.low_levels.length;
	auto sum = new double[L], beyond = new double[L], missing = new double[L];
	sum[] = 0; beyond[] = 0; missing[] = 0;
	foreach(k,e;create_eikonals(scans, settings, m)) {
		auto s     = scans[k];
		auto b     = s.b;
		auto theta = settings.modes[m] == "straightline" ? s.angles_cm_relativistic : s.column(m, (ref r) => r.trajectory.theta_cm);
		auto T     = s.column(m, (ref r) => r.transmission);
		double grazing = 0;
		foreach(i;0..b.length) if (T[i] > 0.01) grazing = fmax(grazing, fold(theta[i]));
		bool stopped;
		sum[] += integrate_with_cut(e, settings.cut, grazing, stopped)[]*(10*s.weight);
		foreach(l;1..L) {
			auto P = s.column(m, (ref r) => r.excitation.level_probability[l]);
			if (stopped) beyond[l] += 10*s.weight*integrate_with_cut(b, P, theta, AngularCut(largest_eikonal_angle, PI, true)).integral;
			// the largest impact parameters are faded out
			foreach(i;1..b.length) {
				double angle = settings.cut.cm ? fold(theta[i]) : e.par.lab_angle(fold(theta[i]));
				missing[l] += 10*s.weight*log(b[i]/b[i-1])*2*PI*b[i]*b[i]*P[i]*(1-Eikonal.end_of_scan(b[i]/b[$-1]))*settings.cut.acceptance(angle);
			}
		}
	}
	foreach(l;1..L) {
		if (beyond[l] > 0.01*sum[l]) return [];
		if (missing[l] > 0.01*sum[l]) stderr.writefln("Warning: level %s, %s: cross sections with interference need larger impact parameters, about %.2g%% are missing", l, settings.modes[m], 100*missing[l]/sum[l]);
	}
	return sum;
}

/// Cross sections for the angular range settings.cut. Winther/Alder uses the angles of the relativistic mode
void report_cut(Scan[] scans, const Settings settings) {
	writefln("# cross sections for projectile scattering angles from %.6g to %.6g degree (%s system) in mbarn%s", settings.cut.min*180/PI, 
		settings.cut.max*180/PI, settings.cut.cm ? "cm" : "lab", settings.potential ? potential_text(settings) : "");
	if (settings.cut.resolution > 0) writefln("# including an angular resolution of sigma = %.3g degree (projected on a plane)", settings.cut.resolution*180/PI);
	double[][] waves; // [mode][level]
	foreach(m;0..settings.modes.length) waves ~= waves_in_cut(scans, settings, m);
	foreach(l;1..settings.nucleus.low_levels.length) {
		void print(string name, scope double[] delegate(Scan) P, scope double[] delegate(Scan) theta, string interference = "") {
			double sum = 0, b_min, b_max;
			bool   problem = false;
			foreach(s;scans) {
				auto r = integrate_with_cut(s.b, P(s), theta(s), settings.cut);
				sum += s.weight*10*r.integral;
				if (r.truncated || isNaN(r.b_min)) problem = true;
				if (!isNaN(r.b_min)) {
					b_min = isNaN(b_min) ? r.b_min : fmin(b_min, r.b_min);
					b_max = isNaN(b_max) ? r.b_max : fmax(b_max, r.b_max);
				}
			}
			if (isNaN(b_min)) writefln("# level %s %14s %14.6g (no impact parameter of the scan has such an angle)%s", l, name, sum, interference);
			else              writefln("# level %s %14s %14.6g (b = %.6g to %.6g fm)%s", l, name, sum, b_min, b_max, interference);
			if (problem) stderr.writefln("Warning: level %s, %s: range of impact parameters is too small for these angles", l, name);
		}
		foreach(m,mode;settings.modes) print(mode, s => s.column(m, (ref r) => r.excitation.level_probability[l]), s => s.angles(m),
			waves[m].length ? format(", %.6g with interference", waves[m][l]) : "");
		if (scans[0].winther_alder(l)[0] > 0) print("Winther/Alder", s => s.winther_alder(l), s => s.relativistic_angles);
	}
}

/// differential cross sections, classical and with interference between impact parameters
void report_distribution(Scan[] scans, const Settings settings) {
	import std.parallelism;
	import std.range : iota;
	size_t L = settings.nucleus.low_levels.length;
	bool   cm = settings.cut.cm;
	string frame = cm ? "cm" : "lab";
	double sigma = settings.cut.resolution;
	auto   file  = File(settings.distribution_file, "w+");
	string quantity = settings.distribution_dtheta ? format("dsigma/dtheta_%s [mb/degree]", frame) : "dsigma/dOmega [mb/sr]";
	file.writefln("# differential cross sections %s of the projectile (%s system)", quantity, frame);
	file.writeln( "# classical: from the relation between impact parameter and angle. waves: including interference (eikonal approximation)");
	if (sigma > 0) file.writefln("# smeared: average over an angular resolution of sigma = %.4g mrad (projected on a plane)", sigma*1e3);
	foreach(m,mode;settings.modes) {
		auto   eikonals  = create_eikonals(scans, settings, m);
		double theta_min = 0, theta_max = double.infinity;
		foreach(e;eikonals) {
			auto convert = (double t) => cm ? t : e.par.lab_angle(t);
			theta_min = fmax(theta_min, convert(e.min_angle));
			theta_max = fmin(theta_max, convert(e.max_angle));
		}
		double t1 = isNaN(settings.distribution_min) ? theta_min : settings.distribution_min;
		double t2 = isNaN(settings.distribution_max) ? theta_max : settings.distribution_max;
		if (!(t2 > t1)) throw new Exception("empty range of angles for --distribution");
		if (t1 < theta_min*0.999) stderr.writefln("Warning: %s: differential cross sections below %.4g degree need larger impact parameters", mode, theta_min*180/PI);
		if (t2 > 0.35) stderr.writefln("Warning: %s: the eikonal approximation is only valid for small angles", mode);

		// result: [classical levels, waves levels, Rutherford] in mb/sr
		double[] cross_sections(double theta) {
			auto sum = new double[2*L+1];
			sum[] = 0;
			foreach(k,e;eikonals) {
				void add(double theta_cm, double jacobian) {
					auto c = e.classical(theta_cm), w = e.waves(theta_cm);
					sum[0..L]   += c[]*(10*scans[k].weight*jacobian);
					sum[L..2*L] += w[]*(10*scans[k].weight*jacobian);
					sum[2*L]    += e.rutherford(theta_cm)*10*scans[k].weight*jacobian;
				}
				if (cm) add(theta, 1);
				else {
					// find the angles in the cm system and their Jacobians
					double[] angles;
					e.par.to_lab((t) { angles ~= t; return 0.0; }, theta);
					foreach(a;angles) add(a, e.par.to_lab(t => t == a ? 1.0 : 0.0, theta));
				}
			}
			return sum;
		}
		size_t N    = settings.distribution_points;
		auto   grid = iota(N).map!(i => t1+(t2-t1)*i/(N-1)).array;
		auto   rows = new double[][N];
		foreach(i, ref row;taskPool.parallel(rows, 1)) row = cross_sections(grid[i]);
		double[][] smeared; // [column][grid point], excited levels only
		if (sigma > 0) {
			// steps have to be smaller than the resolution and the period of the interference pattern
			double period = PI/(eikonals[0].par.k*20);
			if (!cm) period *= eikonals[0].par.lab_angle(1e-3)/1e-3;
			double step = fmin(sigma/4, period/6), end = fmin(PI, t2+6*sigma);
			auto fine = new double[][cast(size_t)(end/step)+1];
			foreach(i, ref row;taskPool.parallel(fine, 1)) {
				if (i > 0) row = cross_sections(i*step);
				else { row = new double[2*L+1]; row[] = 0; } // has no weight
			}
			smeared = new double[][2*L];
			foreach(j;0..2*L) if (j%L > 0) {
				auto y = fine.map!(row => row[j]).array;
				smeared[j] = grid.map!(t => smear(y, step, t, sigma)).array;
			}
		}
		file.writefln("# mode %s", mode);
		string[] names = ["theta[deg]", "theta[mrad]", "rutherford"];
		foreach(l;0..L) {
			names ~= [format("classical_%s",l), format("waves_%s",l)];
			if (sigma > 0 && l > 0) names ~= [format("smeared_classical_%s",l), format("smeared_waves_%s",l)];
		}
		file.writeln("#", names.enumerate(1).map!(n => format("%21s", format("%s:%s", n[0], n[1]))).join(" "));
		foreach(i,t;grid) {
			// all azimuthal angles: dsigma/dtheta = 2 pi sin(theta) dsigma/dOmega, per degree
			double factor = settings.distribution_dtheta ? 2*PI*sin(t)*PI/180 : 1;
			double[] row = [t*180/PI, t*1e3, rows[i][2*L]];
			foreach(l;0..L) {
				row ~= [rows[i][l], rows[i][L+l]];
				if (sigma > 0 && l > 0) row ~= [smeared[l][i], smeared[L+l][i]];
			}
			row[2..$] *= factor;
			file.writeln(" ", row.map!(x => format("%21.10g", x)).join(" "));
		}
		file.writeln("\n");
		if (m == 0) writefln("# differential cross sections %s from %.6g to %.6g degree (%s system) written to %s. Integrals in mbarn:", quantity, t1*180/PI, t2*180/PI, frame, settings.distribution_file);
		foreach(l;1..L) {
			double[2] sum = 0;
			foreach(i,t;grid) foreach(j;0..2) sum[j] += (i == 0 || i == N-1 ? 0.5 : 1)*(t2-t1)/(N-1)*2*PI*sin(t)*rows[i][j*L+l];
			writefln("# level %s %14s %14.6g classical, %.6g with interference", l, mode, sum[0], sum[1]);
		}
	}
}

/// gamma ray yields and angular distributions for the angular range of --theta or for all impact parameters of the scan
void report_gammas(Scan[] scans, const Settings settings) {
	double beta = 0; // target
	if (settings.excited == 0)       beta = settings.use_target ? beta_from_energy(settings.target.E_out) : scans[0].points[0].beta;
	if (!isNaN(settings.gamma_beta)) beta = settings.gamma_beta;

	writefln("# gamma rays for %s, nucleus with velocity beta = %.6g", settings.use_cut ? "the scattering angles above" : "all impact parameters of the scan", beta);
	File file;
	if (settings.gamma_file.length) {
		file = File(settings.gamma_file, "w+");
		file.writefln("# gamma rays of the %s, velocity beta = %.6g in beam direction. Angles are relative to the beam", settings.excited == 0 ? "projectile" : "target", beta);
		file.writeln( "# integrated over the angles of the scattered particles", settings.use_cut ? " inside of the cut" : "", ". Data blocks are separated by two empty lines");
	}
	foreach(m,mode;settings.modes) {
		double[] sigma; // [mb] for each magnetic substate
		foreach(state;0..scans[0].results[m].excitation.state_probability.length) sigma ~= scans.average((s) {
			auto P = s.column(m, (ref r) => r.excitation.state_probability[state]);
			return 10*(settings.use_cut ? integrate_with_cut(s.b, P, s.angles(m), settings.cut).integral : integrate_cross_section(s.b, P));
		});
		auto lines = gamma_decay(settings.nucleus, sigma, settings.conversions);
		foreach(l;1..settings.nucleus.low_levels.length) if (!lines.canFind!(line => line.from == l))
			stderr.writefln("Warning: level %s has no gamma decay, because there is no matrix element to a lower level", l);
		foreach(line;lines) {
			double lifetime = NatureConstants.hbar/line.level_width*1e-9; // [ps]
			writefln("# gamma %s->%s %s: %.6g MeV, %.6g mb, lifetime of level %s %.4g ps%s%s", line.from, line.to, mode, line.energy, line.yield, line.from, lifetime, 
				isNaN(line.delta) ? "" : format(", mixing ratio %.4g", line.delta),
				line.a[1..$].enumerate(1).map!(a => format(", a%s = %.5f", 2*a[0], a[1])).join);
			if (settings.use_target && settings.excited == 0) 
				writefln("#   about %.2g%% of these nuclei decay inside of the target", 100*(1-exp(-settings.target.time_from_center/(lifetime*gamma(beta)))));
			foreach(t;settings.gamma_angles) 
				writefln("#   at %6.2f degree: %10.6g MeV %12.6g mb/sr", t*180/PI, line.energy_lab(t,beta), line.yield*line.distribution_lab(t,beta)/(4*PI));
			if (settings.gamma_file.length) {
				file.writefln("# transition %s->%s, %s, %.6g MeV, total cross section %.6g mb%s", line.from, line.to, mode, line.energy, line.yield,
					line.a[1..$].enumerate(1).map!(a => format(", a%s = %.5f", 2*a[0], a[1])).join);
				file.writefln("#%13s %14s %16s %16s %14s", "1:theta[deg]", "2:E_lab[MeV]", "3:lab[mb/sr]", "4:theta_rest", "5:W_rest");
				foreach(degree;0..181) {
					double t = degree*PI/180, rest = GammaLine.theta_rest(t, beta);
					file.writefln("%14s %14.8g %16.8g %16.8g %14.8g", degree, line.energy_lab(t,beta), line.yield*line.distribution_lab(t,beta)/(4*PI),
						rest*180/PI, line.distribution(cos(rest)));
				}
				file.writeln("\n");
			}
		}
	}
}

void report_target(const Settings settings) {
	with(settings.target) {
		writefln("# target thickness %.6g mg/cm^2: energy %.6g MeV/u in front, %.6g MeV/u in the center, %.6g MeV/u behind the target%s", 
			thickness, E_in, energy(thickness/2), E_out, scale == 1 ? "" : format(" (stopping power multiplied with %.4f)", scale));
		writefln("# all cross sections are averages over the target. Multiply cross sections in mbarn with %.6g to get the number per projectile", nuclei_per_mbarn);
		writefln("# multiple scattering in the target: sigma = %.3g degree (projected on a plane), %s", multiple_scattering*180/PI, 
			settings.multiple_scattering ? "included in the angular resolution" : "not included");
	}
}

int main(string[] args) {
	try {
		import std.getopt;
		import gsl_import : gsl_set_error_handler_off; // not everything, because C has a stderr, too
		gsl_set_error_handler_off(); // errors are handled by looking at the return values

		// read trajectory parameters from args

		string mode = "classical"; // select between classical/magnetic/relativistic/straightline
		string projectile, target; // these allow input of isotopes in the form 208Pb or Pb-208
		string excite = "projectile";
		string[] levels, matrix_elements, absorption_terms, real_terms, deformation_lengths, transition_potentials, densities, conversions;
		string distribution_range;
		string theta_range, gamma_angles, theta_frame = "lab";
		bool   compare, no_recoil, no_multiple_scattering, frame_given;
		double E, Emax, bmax, thickness, exit_energy, resolution = 0;
		int    steps = 50;
		bool   gdr;
		GiantDipole giant;

		Settings settings;
		TrajectoryParameters traj_pars;
		with(traj_pars) {
			auto getopt_result = getopt(args,
				"mode", modes.join("|"),   &mode,
				"compare", "calculate with all modes", &compare,
				"p|projectile", "projectile isotope written like 12C or Ca-40", &projectile,
				"t|target", "target isotope written like 56Fe or Au-197", &target,
				"Ap", "mass number of projectile",   &Ap,
				"Zp", "charge number of projectile", &Zp,
				"At", "mass number of target",       &At,
				"Zt", "charge number of target",     &Zt,
				"v|beta", "projectile velocity v/c",     &beta,
				"E|energy", "projectile kinetic energy [MeV/u] (instead of --beta)", &E,
				"b|ipar", "projectile impact parameter [fm]", &b,
				"frame", "simulate in this reference frame: lab|cm (default: lab, or cm in relativistic mode with --nuclear-force)", (string option, string value) { 
					if (!["lab","cm"].canFind(value)) throw new Exception("frame has to be lab or cm, not " ~ value);
					frame = value.to!ReferenceFrame; 
					frame_given = true; 
				},
				"no-recoil", "straightline mode: don't correct the impact parameter for the Coulomb deflection", &no_recoil,
				"level", "add a level energy[MeV]:spin[parity], e.g. 0.6166:2+  First one is the initial state", &levels,
				"me", "add a reduced matrix element from:to:multipolarity:value, e.g. 0:1:E2:61.8  Units are e*fm^L (EL) and muN*fm^(L-1) (ML)", &matrix_elements,
				"excite", "nucleus that has these levels: projectile|target", &excite,
				"gdr", "include coupling to the giant dipole resonance, with states calculated from A, Z and the E2 matrix elements. It changes the excitation of the other levels", &gdr,
				"gdr-energy", "with --gdr: energy of the giant dipole resonance [MeV] (default: 31.2 A^(-1/3) + 20.6 A^(-1/6))", &giant.energy,
				"gdr-strength", "with --gdr: E1 strength in units of the sum rule (default: 1)", &giant.strength,
				"gdr-coupling", "with --gdr: scale factor for the influence of the deformation on the giant dipole resonance (default: 1). With 0 only the loss of nuclei by real excitation is left", &giant.coupling,
				"absorption", "imaginary part W(r) [MeV] of an optical potential U=V-iW: ws:W0:R:a (Woods-Saxon), wsd:W0:R:a (surface, i.e. derivative), file:NAME (columns r W), or trhorho (from densities and nucleon-nucleon cross sections). Can be used more than once, terms are added", &absorption_terms,
				"real", "real part of the optical potential, a positive number means attraction: ws:V0:R:a, wsd:V0:R:a, file:NAME (same as for --absorption), ratio:X (X times the imaginary part), or trhorho (real part of the t-rho-rho potential)", &real_terms,
				"nuclear", "nuclear excitation by the optical potential. The surface of the excited nucleus is deformed according to the electric matrix elements (except E1)", &settings.nuclear,
				"nuclear-force", "the real part of the optical potential acts on the trajectories. Without this option it only changes the phase of the waves (--distribution and interference in --theta)", &settings.nuclear_force,
				"deformation-length", "with --nuclear: reduced matrix element from:to:multipolarity:value of the deformation length [fm], e.g. 0:1:E2:1.4, replaces the value derived from the electric matrix element", &deformation_lengths,
				"transition-potential", "with --nuclear: file with three columns r [fm], attraction and absorption [MeV/fm] for a deformation length of 1 fm, used instead of the derivative of the optical potential. FILE for all transitions, or from:to:multipolarity:FILE, e.g. 0:1:E3:FILE, for one of them. Can be used more than once", &transition_potentials,
				"density", "density for --absorption trhorho, given as nucleus:shape. Nucleus is projectile|target, with -p or -n appended for protons or neutrons only. Shape of the point nucleon density is fermi:R:a, ho:RMS (2 to 8 protons/neutrons), gauss:RMS, or file:NAME (columns r rho)", &densities,
				"substates", "print also the population of the magnetic substates (z-axis in beam direction)", &settings.substates,
				"Emax", "scan energies from --energy to this value [MeV/u]", &Emax,
				"bmax", "scan impact parameters from --ipar to this value [fm] and calculate the cross section", &bmax,
				"theta", "with --bmax: calculate cross sections also for this range of projectile scattering angles min:max [degree]. With --absorption also with interference between impact parameters", &theta_range,
				"theta-frame", "angles of --theta are in this system: lab|cm", &theta_frame,
				"theta-resolution", "sigma of the measured scattering angle [degree], projected on a plane (detector resolution and beam divergence, without multiple scattering)", &resolution,
				"no-multiple-scattering", "with --thickness and --theta or --distribution: don't include multiple scattering in the angular resolution", &no_multiple_scattering,
				"distribution", "with --bmax: write differential cross sections into this file, classical and with interference between impact parameters (eikonal approximation, for small angles). Uses --theta-frame and --theta-resolution", &settings.distribution_file,
				"distribution-range", "scattering angles min:max[:points] for --distribution [degree]", &distribution_range,
				"distribution-dtheta", "with --distribution: write dsigma/dtheta [mb/degree], integrated over the azimuthal angle, instead of dsigma/dOmega [mb/sr]", &settings.distribution_dtheta,
				"gamma", "with --bmax: print gamma ray yields and angular distributions, using the given matrix elements", &settings.gammas,
				"gamma-angles", "same as --gamma, and print cross sections and energies in the laboratory for these angles relative to the beam [degree], e.g. 30,90,150", &gamma_angles,
				"gamma-file", "same as --gamma, and write the angular distributions in the laboratory from 0 to 180 degree into this file", &settings.gamma_file,
				"conversion", "internal conversion coefficient of a transition from:to:alpha, e.g. 1:0:0.021", &conversions,
				"gamma-beta", "velocity v/c of the nucleus when it emits the gamma ray (default: beam velocity for the projectile, 0 for the target)", &settings.gamma_beta,
				"thickness", "with --bmax: average over the energy loss in a target with this thickness [mg/cm^2]", &thickness,
				"exit-energy", "projectile energy behind the target [MeV/u], replaces the calculated energy loss", &exit_energy,
				"steps", "number of points in a scan", &steps,
				"trajectory", "write trajectories (x1 y1 x2 y2) into this file. Written to stdout if no level is given", &settings.trajectory_file,
				"timeframe", "simulate from -timeframe to timeframe [zs]", &settings.timeframe,
				"accuracy", "accuracy of the trajectory integration", &settings.accuracy,
				"excitation-accuracy", "accuracy of the excitation amplitudes", &settings.excitation.accuracy,
				"excitation-window", "scale factor for the time interval of the excitation calculation", &settings.excitation.window,
				);
			if(getopt_result.helpWanted) {
				defaultGetoptPrinter("newco - nuclear colision simulator\n",
					getopt_result.options);
				return 0;
			}
			
			if (args.length > 1)   throw new Exception("unknown argument " ~ args[1]);
			if (projectile.length) projectile.get_AZ(Ap,Zp);
			if (target.length)     target.get_AZ(At,Zt);
			if (!isNaN(E)) {
				if (!isNaN(beta)) throw new Exception("give either energy or beta, not both");
				beta = beta_from_energy(E);
			}

			string error_msg;
			if (At <= 0)      error_msg ~= "  target mass number not defined\n";
			if (Zt <= 0)      error_msg ~= "  target charge number not defined\n";
			if (Ap <= 0)      error_msg ~= "  projectile mass number not defined\n";
			if (Zp <= 0)      error_msg ~= "  projectile charge number not defined\n";
			if (At > 0 && At < Zt) error_msg ~= "  target mass number is smaller than its charge number\n";
			if (Ap > 0 && Ap < Zp) error_msg ~= "  projectile mass number is smaller than its charge number\n";
			if (isNaN(beta))  error_msg ~= "  projectile velocity or energy not defined\n";
			else if (beta <= 0 || beta >= 1) error_msg ~= "  projectile velocity has to be between 0 and 1\n";
			if (isNaN(b))     error_msg ~= "  projectile impact parameter not defined\n";
			if (!isNaN(Emax) && !isNaN(bmax)) error_msg ~= "  only one of Emax and bmax can be used\n";
			if (!isNaN(bmax) && !(bmax > b && b > 0)) error_msg ~= "  bmax has to be larger than the impact parameter, and that has to be positive\n";
			if (steps < 6)    error_msg ~= "  at least 6 steps are needed\n";
			if (!["projectile","target"].canFind(excite)) error_msg ~= "  excite has to be projectile or target\n";
			if (error_msg.length) throw new Exception(error_msg);
			recoil_correction = !no_recoil;
		}

		create_dynamics(mode, traj_pars); // this fails if the mode doesn't exist
		settings.modes   = compare ? modes.dup : [mode];
		settings.excited = excite == "projectile" ? 0 : 1;
		settings.nucleus.levels          = levels.map!parse_level.array;
		settings.nucleus.matrix_elements = matrix_elements.map!parse_matrix_element.array;
		settings.nucleus.deformation_lengths = deformation_lengths.map!parse_deformation_length.array;
		settings.nucleus.transition_shapes   = transition_potentials.map!parse_transition_potential.array;
		if (levels.length || matrix_elements.length) settings.nucleus.check();
		if (gdr) with(traj_pars) giant.add_to(settings.nucleus, settings.excited == 0 ? Ap : At, settings.excited == 0 ? Zp : Zt);
		else if (!isNaN(giant.energy) || giant.strength != 1 || giant.coupling != 1) throw new Exception("--gdr-energy, --gdr-strength and --gdr-coupling need --gdr");
		if (absorption_terms.length) {
			settings.potential = new OpticalPotential;
			foreach(term;absorption_terms) {
				if (term != "trhorho") settings.potential.add_absorption(term);
				else if (settings.potential.folding) throw new Exception("trhorho can be used only once");
				else with(traj_pars) settings.potential.folding = new FoldingPotential([Ap,At], [Zp,Zt], parse_densities(densities));
			}
		}
		if (real_terms.length && !settings.potential) throw new Exception("--real needs --absorption");
		foreach(term;real_terms) {
			if (term != "trhorho") settings.potential.add_real(term);
			else if (!settings.potential.folding) throw new Exception("--real trhorho needs --absorption trhorho");
			else settings.potential.real_folding = true;
		}
		if (settings.nuclear && !settings.potential) throw new Exception("--nuclear needs --absorption and usually --real");
		if (settings.nuclear && !settings.nucleus.matrix_elements.length) throw new Exception("--nuclear needs levels and matrix elements (they can be 0 if --deformation-length is used)");
		if (settings.nuclear_force) {
			if (!real_terms.length) throw new Exception("--nuclear-force needs --absorption and --real");
			if (frame_given && traj_pars.frame == ReferenceFrame.lab && settings.modes.canFind("relativistic")) 
				throw new Exception("--nuclear-force in relativistic mode is only possible with --frame cm (this is the default then)");
		}
		if (deformation_lengths.length && !settings.nuclear) throw new Exception("--deformation-length needs --nuclear");
		if (transition_potentials.length && !settings.nuclear) throw new Exception("--transition-potential needs --nuclear");
		foreach(i,shape;settings.nucleus.transition_shapes) with(traj_pars) {
			auto name = "Warning: transition potential " ~ transition_potentials[i];
			bool used = iota(matrix_elements.length).any!(k => settings.nucleus.transition_potential(k) is shape.potential && 
				settings.nucleus.deformation_length(k, settings.excited == 0 ? Ap : At, settings.excited == 0 ? Zp : Zt) != 0);
			if (!used) stderr.writeln(name, " has no effect. It is multiplied with the deformation length, and this is 0 (always for E1 without --deformation-length)");
			if (shape.potential.remainder > 0.01) stderr.writefln("%s has still %.2g%% of its maximum at the last point. It is 0 behind it", name, 100*shape.potential.remainder);
		}
		if (densities.length && !absorption_terms.canFind("trhorho")) throw new Exception("--density needs --absorption trhorho");

		if (theta_range.length) {
			if (isNaN(bmax) || levels.length < 2) throw new Exception("--theta needs a scan of the impact parameter (--bmax) and at least two levels");
			settings.use_cut = true;
			settings.cut     = AngularCut.parse(theta_range, theta_frame);
			if (real_terms.length && !settings.nuclear_force)
				stderr.writeln("Warning: --theta with --real, but without --nuclear-force: the angles don't contain the nuclear attraction. Cross sections behind the grazing angle can be wrong");
		}

		if (!["lab","cm"].canFind(theta_frame)) throw new Exception("frame of the angles has to be lab or cm, not " ~ theta_frame);
		settings.cut.cm = theta_frame == "cm";
		if (settings.distribution_file.length) {
			if (isNaN(bmax) || levels.length < 2 || !settings.potential) throw new Exception("--distribution needs a scan of the impact parameter (--bmax), at least two levels, and --absorption");
			if (real_terms.length && !settings.nuclear_force && !settings.use_cut)
				stderr.writeln("Warning: --distribution with --real, but without --nuclear-force: cross sections can be up to 30% too low behind the grazing angle, and more in the minima of the diffraction pattern");
			if (distribution_range.length) {
				auto parts = distribution_range.split(':');
				if (parts.length < 2 || parts.length > 3) throw new Exception("--distribution-range has to be given as min:max or min:max:points");
				settings.distribution_min = parts[0].to!double*PI/180;
				settings.distribution_max = parts[1].to!double*PI/180;
				if (parts.length == 3) settings.distribution_points = parts[2].to!int;
				if (!(settings.distribution_min > 0 && settings.distribution_max > settings.distribution_min && settings.distribution_max < PI/2 && settings.distribution_points >= 2))
					throw new Exception("--distribution-range has to be 0 < min < max < 90 degree with at least 2 points");
			}
		}
		else if (distribution_range.length) throw new Exception("--distribution-range needs --distribution");
		else if (settings.distribution_dtheta) throw new Exception("--distribution-dtheta needs --distribution");

		if (gamma_angles.length) {
			settings.gammas       = true;
			settings.gamma_angles = gamma_angles.split(',').map!(x => double(x.to!double*PI/180)).array;
		}
		if (settings.gamma_file.length) settings.gammas = true;
		settings.conversions = conversions.map!(Conversion.parse).array;
		foreach(c;settings.conversions) if (min(c.from,c.to) < 0 || max(c.from,c.to) >= levels.length) throw new Exception("conversion coefficient for a level that doesn't exist");
		if (settings.gammas && (isNaN(bmax) || levels.length < 2)) 
			throw new Exception("--gamma needs a scan of the impact parameter (--bmax) and at least two levels");
		if (!isNaN(settings.gamma_beta) && !(settings.gamma_beta >= 0 && settings.gamma_beta < 1)) throw new Exception("--gamma-beta has to be between 0 and 1");

		if (!isNaN(thickness)) {
			if (isNaN(bmax)) throw new Exception("--thickness needs a scan of the impact parameter (--bmax)");
			settings.use_target = true;
			with(traj_pars) settings.target = ThickTarget(Ap, Zp, At, Zt, thickness, energy_from_beta(beta), exit_energy);
		}
		else if (!isNaN(exit_energy)) throw new Exception("--exit-energy needs --thickness");
		if (!(resolution >= 0 && resolution < 60)) throw new Exception("--theta-resolution has to be between 0 and 60 degree");
		bool use_angles = settings.use_cut || settings.distribution_file.length > 0;
		if (resolution > 0 && !use_angles)         throw new Exception("--theta-resolution needs --theta or --distribution");
		if (resolution > 0 && settings.cut.cm)     throw new Exception("--theta-resolution is only possible for laboratory angles");
		if (use_angles && settings.use_target && !no_multiple_scattering) {
			if (settings.cut.cm) stderr.writeln("Warning: multiple scattering is only included for laboratory angles");
			else settings.multiple_scattering = true;
		}
		settings.cut.resolution = hypot(resolution*PI/180, settings.multiple_scattering ? settings.target.multiple_scattering : 0.0);

		// run the simulation
		if (!isNaN(Emax) || !isNaN(bmax)) {
			TrajectoryParameters[] points;
			double E1 = energy_from_beta(traj_pars.beta);
			double[] scan_values = !isNaN(Emax)       ? logspace(E1, Emax, steps) 
			                     : settings.potential ? absorption_spacing(traj_pars.b, bmax, steps) 
			                     :                      logspace(traj_pars.b, bmax, steps);
			foreach(x;scan_values) {
				points ~= traj_pars;
				if (isNaN(bmax)) points[$-1].beta = beta_from_energy(x);
				else             points[$-1].b    = x;
			}
			if (settings.use_target) {
				Scan[] scans;
				foreach(slice;settings.target.slices) {
					auto p = points.dup;
					foreach(ref x;p) x.beta = beta_from_energy(slice[0]);
					scans ~= new Scan(p, settings, slice[1]);
				}
				foreach(s;scans) { s.print_table(); writeln("\n"); }
				report_target(settings);
				report_cross_sections(scans, settings);
			}
			else {
				auto s = new Scan(points, settings);
				s.print_table();
				if (!isNaN(bmax)) report_cross_sections([s], settings);
			}
		}
		else if (levels.length == 0 && !compare && !settings.potential && settings.trajectory_file.length == 0) 
			collide(traj_pars, mode, settings, "-"); // only the trajectory
		else 
			report(traj_pars, settings);
		return 0;

	} catch (Exception e) {
		stderr.writeln("Error:\n", e.msg);
		return -1;
	}
}
