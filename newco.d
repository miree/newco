pragma(lib, "gsl");
pragma(lib, "gslcblas");
pragma(lib, "m");

import std.stdio;
import std.math;
import std.conv;
import std.format;
import std.algorithm;
import std.array;
import std.range : enumerate;

import kinematics;
import trajectory;
import dynamics;
import multipole;
import excitation;
import absorption;
import folding;
import angular_cut;
import decay;

/// everything that can be configured on the command line, except the trajectory parameters
struct Settings
{
	string[] modes;
	Nucleus  nucleus; // nucleus that gets excited
	int      excited = 0; // 0=projectile, 1=target
	double   accuracy  = 1e-9; // accuracy of trajectories
	double   timeframe = 1e6;  // simulation from -timeframe to timeframe [zs]
	ExcitationSettings excitation;
	AbsorptivePotential absorption; // null if there is none
	bool       use_cut = false; // print cross sections also for a limited range of scattering angles
	AngularCut cut;
	bool       gammas = false; // print gamma ray yields and angular distributions
	double[]   gamma_angles;   // [rad]
	double     gamma_beta;     // velocity of the nucleus at the time of the decay, nan for the default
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
}

void write_trajectory(File f, CollisionDynamics dyn) {
	foreach(i; 0..dyn.worldlines[0].points.length) {
		auto p1 = &dyn.worldlines[0].points[i], p2 = &dyn.worldlines[1].points[i];
		f.writefln("%15f %15f %15f %15f", p1.x[0], p1.y[0], p2.x[0], p2.y[0]);
	}
}

/+ driver of the simulation:
 + select physics class based on mode, calculate trajectories and (if there are any levels) the excitation
 +/ 
Collision collide(TrajectoryParameters tps, string mode, const Settings settings, string trajectory_file = null) {
	auto dyn = simulate(mode, tps, settings.accuracy, settings.timeframe);
	Collision result;
	result.trajectory = dyn.summary;
	if (trajectory_file.length) write_trajectory(trajectory_file == "-" ? stdout : File(trajectory_file, "w+"), dyn);
	if (settings.nucleus.levels.length) 
		result.excitation = new CoupledChannels(dyn, settings.excited, settings.nucleus).run(settings.excitation);
	result.transmission = transmission(dyn, settings.absorption);
	result.excitation.level_probability[] *= result.transmission;
	result.excitation.state_probability[] *= result.transmission;
	return result;
}

double source_charge(TrajectoryParameters tps, const Settings settings) { return settings.excited == 0 ? tps.Zt : tps.Zp; }

double winther_alder_probability(TrajectoryParameters tps, const Settings settings, int level) {
	return excitation.winther_alder_probability(settings.nucleus, level, tps.beta, tps.b_recoil, source_charge(tps, settings));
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
	writefln("\n%-14s %12s %14s %14s %14s", "mode", "d_min [fm]", "theta_cm", "theta_lab", settings.absorption ? "transmission" : "");
	foreach(i,mode;settings.modes) with(results[i].trajectory)
		writefln("%-14s %12.6g %14.6g %14.6g %14s", mode, dmin, theta_cm, theta_lab, 
			settings.absorption ? format("%.6e", results[i].transmission) : "");

	auto levels = settings.nucleus.levels;
	if (levels.length == 0) return;
	if (results.any!(r => r.transmission > 1e-3)) check_field_extension(tps, settings);
	writefln("\nexcitation probabilities of the %s%s", settings.excited == 0 ? "projectile" : "target",
		settings.absorption ? " (including absorption, except for Winther/Alder)" : "");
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
}

/+ Integral of 2*pi*b*P over the impact parameter. The points b have to be spaced logarithmically.
 + (trapezoidal rule in log(b) with 4th order end corrections)
 +/
double integrate_cross_section(const double[] b, const double[] P) {
	assert(b.length >= 6);
	static immutable double[3] end_weights = [3.0/8, 7.0/6, 23.0/24];
	double sum = 0, h = log(b[1]/b[0]);
	foreach(i;0..b.length) {
		size_t from_end = min(i, b.length-1-i);
		sum += (from_end < 3 ? end_weights[from_end] : 1) * h * 2*PI*b[i]*b[i]*P[i];
	}
	return sum;
}
unittest {
	double[] b, P;
	foreach(i;0..50) { b ~= 10*exp(0.1*i); P ~= b[$-1]^^-4; }
	assert(isClose(integrate_cross_section(b,P), PI*(b[0]^^-2-b[$-1]^^-2), 1e-4));
}

/// results for many trajectory parameters as a table
void scan(TrajectoryParameters[] points, const Settings settings, bool cross_section) {
	import std.parallelism;
	auto results = new Collision[](points.length*settings.modes.length);
	size_t M = settings.modes.length;
	foreach(i, ref r; taskPool.parallel(results, 1)) r = collide(points[i/M], settings.modes[i%M], settings);

	// highest energy and smallest impact parameter are the most critical ones, but only if there is something left after absorption
	size_t[] relevant;
	foreach(i;0..points.length) if (results[i*M..(i+1)*M].any!(r => r.transmission > 1e-3)) relevant ~= i;
	if (relevant.length) check_field_extension(points[relevant.minElement!(i => points[i].b/gamma(points[i].beta))], settings);

	auto levels = settings.nucleus.levels;
	string[] names = ["E[MeV/u]", "beta", "b[fm]"];
	foreach(mode;settings.modes) names ~= ["dmin_"~mode, "theta_cm_"~mode, "theta_lab_"~mode];
	names ~= "theta_cm_rutherford";
	if (settings.absorption) foreach(mode;settings.modes) names ~= "transmission_"~mode;
	foreach(l;1..levels.length) {
		foreach(mode;settings.modes) names ~= format("P%s_%s", l, mode);
		names ~= format("P%s_winther_alder", l);
	}
	writeln("#", names.enumerate(1).map!(n => format("%24s", format("%s:%s", n[0], n[1]))).join(" "));
	foreach(i,tps;points) {
		double[] row = [energy_from_beta(tps.beta), tps.beta, tps.b];
		foreach(ref r;results[i*M..(i+1)*M]) with(r.trajectory) row ~= [dmin, theta_cm, theta_lab];
		row ~= 2*atan(tps.a/tps.b);
		if (settings.absorption) foreach(ref r;results[i*M..(i+1)*M]) row ~= r.transmission;
		foreach(l;1..levels.length) {
			foreach(ref r;results[i*M..(i+1)*M]) row ~= r.excitation.level_probability[l];
			row ~= winther_alder_probability(tps, settings, cast(int)l);
		}
		writeln(" ", row.map!(x => format("%24.12g", x)).join(" "));
	}

	if (!cross_section) return;
	auto b = points.map!(p => p.b).array;
	if (settings.absorption) {
		writefln("# reaction cross sections in mbarn, assuming complete absorption for b < %.6g fm", b[0]);
		foreach(m,mode;settings.modes) {
			double[] P;
			foreach(i;0..points.length) P ~= 1-results[i*M+m].transmission;
			writefln("# %22s %14.6g", mode, 10*(PI*b[0]*b[0]+integrate_cross_section(b, P)));
			if (results[m].transmission > 1e-3) 
				stderr.writefln("Warning: %s: transmission at b=%.4g fm is still %.2g. Start at a smaller impact parameter to get correct cross sections", 
					mode, b[0], results[m].transmission);
		}
	}
	if (levels.length < 2) return;
	writefln("# cross sections for impact parameters from %.6g to %.6g fm in mbarn%s", points[0].b, points[$-1].b,
		settings.absorption ? " (including absorption, except for Winther/Alder)" : "");
	foreach(l;1..levels.length) {
		foreach(m,mode;settings.modes) {
			double[] P;
			foreach(i;0..points.length) P ~= results[i*M+m].excitation.level_probability[l];
			writefln("# level %s %14s %14.6g", l, mode, 10*integrate_cross_section(b, P));
		}
		double[] P = points.map!(p => winther_alder_probability(p, settings, cast(int)l)).array;
		if (!(P[0] > 0)) continue;
		writefln("# level %s %14s %14.6g", l, "Winther/Alder", 10*integrate_cross_section(b, P));
		writefln("# level %s %14s %14.6g (above b = %.6g fm, not included in the numbers above)", l, "Winther/Alder", 
			10*winther_alder_cross_section(settings.nucleus, cast(int)l, points[$-1].beta, points[$-1].b_recoil, source_charge(points[$-1], settings)), b[$-1]);
	}
	if (settings.use_cut) report_cut(points, settings, results);
	if (settings.gammas)  report_gammas(points, settings, results);
}

/// scattering angle of all points in the relativistic mode, in the reference frame of the angular cut
double[] relativistic_angles(TrajectoryParameters[] points, const Settings settings) {
	import std.parallelism;
	auto theta = new double[points.length];
	foreach(i, ref t; taskPool.parallel(theta, 1)) {
		auto s = simulate("relativistic", points[i], settings.accuracy, settings.timeframe).summary;
		t = settings.cut.cm ? s.theta_cm : s.theta_lab;
	}
	return theta;
}

/// gamma ray yields and angular distributions for the angular range of --theta or for all impact parameters of the scan
void report_gammas(TrajectoryParameters[] points, const Settings settings, Collision[] results) {
	size_t M = settings.modes.length;
	auto   b = points.map!(p => p.b).array;
	double beta = !isNaN(settings.gamma_beta) ? settings.gamma_beta : settings.excited == 0 ? points[0].beta : 0;
	double[] theta_rel;
	if (settings.use_cut && settings.modes.canFind("straightline")) theta_rel = relativistic_angles(points, settings);

	writefln("# gamma rays for %s, nucleus with velocity beta = %.6g", settings.use_cut ? "the scattering angles above" : "all impact parameters of the scan", beta);
	foreach(m,mode;settings.modes) {
		double[] theta, sigma; // sigma [mb] for each magnetic substate
		foreach(i,p;points) if (settings.use_cut) {
			auto s = results[i*M+m].trajectory;
			theta ~= mode == "straightline" ? theta_rel[i] : settings.cut.cm ? s.theta_cm : s.theta_lab;
		}
		foreach(s;0..results[m].excitation.state_probability.length) {
			double[] P;
			foreach(i;0..points.length) P ~= results[i*M+m].excitation.state_probability[s];
			sigma ~= 10*(settings.use_cut ? integrate_with_cut(b, P, theta, settings.cut).integral : integrate_cross_section(b, P));
		}
		auto lines = gamma_decay(settings.nucleus, sigma);
		foreach(l;1..settings.nucleus.levels.length) if (!lines.canFind!(line => line.from == l))
			stderr.writefln("Warning: level %s has no gamma decay, because there is no matrix element to a lower level", l);
		foreach(line;lines) {
			double lifetime = NatureConstants.hbar/lines.filter!(x => x.from == line.from).map!(x => x.width).sum*1e-9; // [ps]
			writefln("# gamma %s->%s %s: %.6g MeV, %.6g mb, lifetime of level %s %.4g ps%s%s", line.from, line.to, mode, line.energy, line.yield, line.from, lifetime, 
				isNaN(line.delta) ? "" : format(", mixing ratio %.4g", line.delta),
				line.a[1..$].enumerate(1).map!(a => format(", a%s = %.5f", 2*a[0], a[1])).join);
			foreach(t;settings.gamma_angles) 
				writefln("#   at %6.2f degree: %10.6g MeV %12.6g mb/sr", t*180/PI, line.energy_lab(t,beta), line.yield*line.distribution_lab(t,beta)/(4*PI));
		}
	}
}

/+ Cross sections for the angular range settings.cut. Every mode uses its own scattering angles. There is no 
 + scattering angle in a straight line, so straightline and Winther/Alder use those of the relativistic mode.
 +/
void report_cut(TrajectoryParameters[] points, const Settings settings, Collision[] results) {
	size_t M = settings.modes.length;
	auto   b = points.map!(p => p.b).array;
	double angle(TrajectorySummary s) { return settings.cut.cm ? s.theta_cm : s.theta_lab; }

	auto theta_rel = relativistic_angles(points, settings);

	writefln("# cross sections for projectile scattering angles from %.6g to %.6g degree (%s system) in mbarn%s", settings.cut.min*180/PI, 
		settings.cut.max*180/PI, settings.cut.cm ? "cm" : "lab", settings.absorption ? " (including absorption, except for Winther/Alder)" : "");
	foreach(l;1..settings.nucleus.levels.length) {
		void print(string name, const double[] P, const double[] theta) {
			auto r = integrate_with_cut(b, P, theta, settings.cut);
			if (isNaN(r.b_min)) writefln("# level %s %14s %14.6g (no impact parameter of the scan has such an angle)", l, name, 0.0);
			else                writefln("# level %s %14s %14.6g (b = %.6g to %.6g fm)", l, name, 10*r.integral, r.b_min, r.b_max);
			if (r.truncated || isNaN(r.b_min)) 
				stderr.writefln("Warning: level %s, %s: range of impact parameters is too small for these angles", l, name);
		}
		foreach(m,mode;settings.modes) {
			double[] P, theta;
			foreach(i;0..points.length) {
				P     ~= results[i*M+m].excitation.level_probability[l];
				theta ~= mode == "straightline" ? theta_rel[i] : angle(results[i*M+m].trajectory);
			}
			print(mode, P, theta);
		}
		double[] P = points.map!(p => winther_alder_probability(p, settings, cast(int)l)).array;
		if (P[0] > 0) print("Winther/Alder", P, theta_rel);
	}
}
/// logarithmic spacing 
double[] logspace(double x1, double x2, int n) {
	double[] result;
	foreach(i;0..n) result ~= n == 1 ? x1 : x1*pow(x2/x1, double(i)/(n-1));
	return result;
}

int main(string[] args) {
	try {
		import std.getopt;
		import gsl_import;
		gsl_set_error_handler_off(); // errors are handled by looking at the return values

		// read trajectory parameters from args

		string mode = "classical"; // select between classical/magnetic/relativistic/straightline
		string projectile, target; // these allow input of isotopes in the form 208Pb or Pb-208
		string excite = "projectile";
		string[] levels, matrix_elements, absorption_terms, densities;
		string theta_range, gamma_angles, theta_frame = "lab";
		bool   compare, no_recoil;
		double E, Emax, bmax;
		int    steps = 50;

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
				"frame", "simulate in this reference frame: lab|cm", &frame,
				"no-recoil", "straightline mode: don't correct the impact parameter for the Coulomb deflection", &no_recoil,
				"level", "add a level energy[MeV]:spin[parity], e.g. 0.6166:2+  First one is the initial state", &levels,
				"me", "add a reduced matrix element from:to:multipolarity:value, e.g. 0:1:E2:61.8  Units are e*fm^L (EL) and muN*fm^(L-1) (ML)", &matrix_elements,
				"excite", "nucleus that has these levels: projectile|target", &excite,
				"absorption", "imaginary part W(r) [MeV] of an optical potential U=V-iW: ws:W0:R:a (Woods-Saxon), wsd:W0:R:a (surface, i.e. derivative), file:NAME (columns r W), or trhorho (from densities and nucleon-nucleon cross sections). Can be used more than once, terms are added", &absorption_terms,
				"density", "density for --absorption trhorho, given as nucleus:shape. Nucleus is projectile|target, with -p or -n appended for protons or neutrons only. Shape of the point nucleon density is fermi:R:a, ho:RMS (2 to 8 protons/neutrons), gauss:RMS, or file:NAME (columns r rho)", &densities,
				"substates", "print also the population of the magnetic substates (z-axis in beam direction)", &settings.substates,
				"Emax", "scan energies from --energy to this value [MeV/u]", &Emax,
				"bmax", "scan impact parameters from --ipar to this value [fm] and calculate the cross section", &bmax,
				"theta", "with --bmax: calculate cross sections also for this range of projectile scattering angles min:max [degree]", &theta_range,
				"theta-frame", "angles of --theta are in this system: lab|cm", &theta_frame,
				"gamma", "with --bmax: print gamma ray yields and angular distributions, using the given matrix elements", &settings.gammas,
				"gamma-angles", "same as --gamma, and print cross sections and energies in the laboratory for these angles relative to the beam [degree], e.g. 30,90,150", &gamma_angles,
				"gamma-beta", "velocity v/c of the nucleus when it emits the gamma ray (default: beam velocity for the projectile, 0 for the target)", &settings.gamma_beta,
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
		if (levels.length || matrix_elements.length) settings.nucleus.check();
		if (absorption_terms.length) {
			settings.absorption = new AbsorptivePotential;
			foreach(term;absorption_terms) {
				if (term != "trhorho") settings.absorption.add(term);
				else if (settings.absorption.folding) throw new Exception("trhorho can be used only once");
				else with(traj_pars) settings.absorption.folding = new FoldingPotential([Ap,At], [Zp,Zt], parse_densities(densities));
			}
		}
		if (densities.length && !absorption_terms.canFind("trhorho")) throw new Exception("--density needs --absorption trhorho");

		if (theta_range.length) {
			if (isNaN(bmax) || levels.length < 2) throw new Exception("--theta needs a scan of the impact parameter (--bmax) and at least two levels");
			settings.use_cut = true;
			settings.cut     = AngularCut.parse(theta_range, theta_frame);
		}

		if (gamma_angles.length) {
			settings.gammas       = true;
			settings.gamma_angles = gamma_angles.split(',').map!(x => double(x.to!double*PI/180)).array;
		}
		if (settings.gammas && (isNaN(bmax) || levels.length < 2)) 
			throw new Exception("--gamma needs a scan of the impact parameter (--bmax) and at least two levels");
		if (!isNaN(settings.gamma_beta) && !(settings.gamma_beta >= 0 && settings.gamma_beta < 1)) throw new Exception("--gamma-beta has to be between 0 and 1");

		// run the simulation
		if (!isNaN(Emax) || !isNaN(bmax)) {
			TrajectoryParameters[] points;
			double E1 = energy_from_beta(traj_pars.beta);
			foreach(x; isNaN(bmax) ? logspace(E1, Emax, steps) : logspace(traj_pars.b, bmax, steps)) {
				points ~= traj_pars;
				if (isNaN(bmax)) points[$-1].beta = beta_from_energy(x);
				else             points[$-1].b    = x;
			}
			scan(points, settings, !isNaN(bmax));
		}
		else if (levels.length == 0 && !compare && !settings.absorption && settings.trajectory_file.length == 0) 
			collide(traj_pars, mode, settings, "-"); // only the trajectory
		else 
			report(traj_pars, settings);
		return 0;

	} catch (Exception e) {
		stderr.writeln("Error:\n", e.msg);
		return -1;
	}
}
