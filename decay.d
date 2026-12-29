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

/+ Gamma decay of the excited states: yields including feeding, lifetimes, and angular distributions
 +
 + All azimuthal angles of the scattered particles are accepted. Then there is no coherence between different magnetic
 + substates with respect to the beam axis, and the angular distribution follows from the populations P(M):
 +
 +    W(theta) = 1 + sum_k a_k P_k(cos(theta)),  k = 2,4,...
 +
 + theta is the angle relative to the beam in the rest frame of the nucleus. The difference between the direction of the 
 + beam and the direction of the scattered nucleus is neglected in the transformation into the laboratory system.
 +
 + Only transitions with given matrix elements are considered. Internal conversion is included if the coefficients are given.
 + Deorientation by hyperfine fields is not included. The giant dipole resonance is assumed to decay by emission of nucleons, i.e. those
 + nuclei are lost.
 +/
module decay;

import std.math;
import std.algorithm;
import kinematics : NatureConstants;
import excitation;
import multipole;
import gsl_import : gsl_sf_coupling_3j, gsl_sf_coupling_6j, gsl_sf_legendre_Pl;

struct GammaLine
{
	int      from, to;
	double   energy;     // transition energy [MeV]
	double   width;      // partial width for the emission of the gamma ray [MeV]
	double   delta;      // mixing ratio: amplitude of the second multipolarity divided by the first one. nan if there is only one
	double   yield;      // number of gamma rays in units of the given populations
	double   level_width; // total width of the initial level including conversion electrons [MeV]
	double[] a;          // a[k/2] for k=0,2,4..., a[0] = 1

	/// angular distribution in the rest frame, the average over all directions is 1
	double distribution(double cos_theta) const {
		double sum = 0;
		foreach(i,x;a) sum += x*gsl_sf_legendre_Pl(cast(int)(2*i), cos_theta);
		return sum;
	}
	/// angular distribution in the laboratory for a nucleus with velocity beta in beam direction
	double distribution_lab(double theta, double beta) const {
		double d = 1-beta*cos(theta);
		return distribution((cos(theta)-beta)/d) * (1-beta*beta)/(d*d);
	}
	/// angle in the rest frame that corresponds to theta in the laboratory
	static double theta_rest(double theta, double beta) { return acos(fmax(-1, fmin(1, (cos(theta)-beta)/(1-beta*cos(theta))))); }
	double energy_lab(double theta, double beta) const { return energy*sqrt(1-beta*beta)/(1-beta*cos(theta)); }
}

/// internal conversion coefficient: number of conversion electrons per gamma ray in the transition between two levels
struct Conversion
{
	int    from, to;
	double alpha;
	/// parse something like "2:0:0.021"
	static Conversion parse(string s) {
		import std.array, std.conv;
		auto parts = s.split(':');
		if (parts.length != 3) throw new Exception("conversion coefficient has to be given as from:to:alpha, not " ~ s);
		auto c = Conversion(parts[0].to!int, parts[1].to!int, parts[2].to!double);
		if (!(c.alpha >= 0)) throw new Exception("conversion coefficient has to be positive: " ~ s);
		return c;
	}
}

private int sign(int exponent) { return exponent % 2 ? -1 : 1; }

/+ Amplitude for the emission of a photon, normalized to width = amplitude^2 (A. Winther, K. Alder, "Electromagnetic excitation").
 + It contains the phase i^lambda (electric) or i^(lambda+1) (magnetic) without the common factor i of all transitions that change the parity
 +/
private double decay_amplitude(const MatrixElement me, int twoI, double energy) {
	int    l = me.pole.lambda, phase = me.pole.type == 'M' ? l+1 : l;
	double kappa = energy/NatureConstants.hc, factorial = 1;
	for (int i = 3; i <= 2*l+1; i += 2) factorial *= i;
	return sign(phase/2) * sqrt(NatureConstants.ahc*8*PI*(l+1)/l/(twoI+1)) / factorial * kappa^^(l+0.5) * me.internal_value;
}
/// F-coefficient for the transition twoI -> twoIf
private double F(int k, int l1, int l2, int twoIf, int twoI) {
	return sign((twoIf+twoI)/2-1) * sqrt((2.0*k+1)*(twoI+1)*(2*l1+1)*(2*l2+1))
		* gsl_sf_coupling_3j(2*l1,2*l2,2*k, 2,-2,0) * gsl_sf_coupling_6j(2*l1,2*l2,2*k, twoI,twoI,twoIf);
}

/+ Decay of all levels except the initial one (level 0).
 + populations has the same order as ExcitationResult.state_probability
 + Feeding by conversion electrons is treated as if they had the angular distribution of the gamma rays.
 +/
GammaLine[] gamma_decay(const Nucleus nucleus, const double[] populations, const Conversion[] conversions = null) {
	import std.array, std.range;
	auto levels = nucleus.levels;
	// orientation of each level: tensor[level][k/2] = sqrt(2I+1) * sum_M (-1)^(I-M) <I M I -M|k 0> P(M). The k=0 component is sum_M P(M).
	double[][] tensor;
	size_t offset = 0;
	foreach(level;levels) {
		int I2 = level.twoI;
		double[] B;
		for (int k = 0; k <= I2; k += 2) {
			double sum = 0;
			foreach(i;0..I2+1) {
				int M2 = 2*i-I2;
				sum += sign((I2-M2)/2) * gsl_sf_coupling_3j(I2,I2,2*k, M2,-M2,0) * populations[offset+i];
			}
			B ~= sqrt((I2+1.0)*(2*k+1))*sum;
		}
		tensor ~= B;
		offset += I2+1;
	}
	assert(offset == populations.length);

	double alpha(int i, int f) {
		foreach(c;conversions) if ((c.from == i && c.to == f) || (c.from == f && c.to == i)) return c.alpha;
		return 0;
	}
	GammaLine[] lines;
	auto order = iota(cast(int)nucleus.low_levels.length).array;
	order.sort!((i,j) => levels[i].E > levels[j].E);
	foreach(i;order) if (i != 0) {
		GammaLine[] decays;
		double total_width = 0;
		double[][] feeding; // [decay][k/2]
		int I2 = levels[i].twoI;
		foreach(f;order) if (levels[f].E < levels[i].E) {
			int If2 = levels[f].twoI;
			double[] amplitude;
			int[]    lambda;
			foreach(me;nucleus.matrix_elements) if ((me.from == i && me.to == f) || (me.from == f && me.to == i)) {
				amplitude ~= decay_amplitude(me, I2, levels[i].E-levels[f].E);
				lambda    ~= me.pole.lambda;
			}
			auto index = iota(lambda.length).array;
			index.sort!((x,y) => lambda[x] < lambda[y]);
			double width = 0;
			foreach(x;amplitude) width += x*x;
			if (width == 0) continue;
			auto line = GammaLine(i, f, levels[i].E-levels[f].E, width);
			if (index.length > 1) line.delta = amplitude[index[1]]/amplitude[index[0]];
			double[] feed;
			foreach(n,B;tensor[i]) {
				int k = 2*cast(int)n;
				double A = 0, U = 0;
				foreach(x;0..lambda.length) {
					foreach(y;0..lambda.length) if ((lambda[x]+lambda[y]) >= k && abs(lambda[x]-lambda[y]) <= k)
						A += amplitude[x]*amplitude[y]/width*F(k, lambda[x], lambda[y], If2, I2);
					if (k <= If2) U += amplitude[x]^^2/width * sign((I2+If2)/2+lambda[x]+k) * sqrt((I2+1.0)*(If2+1))
						* gsl_sf_coupling_6j(I2,I2,2*k, If2,If2,2*lambda[x]);
				}
				if (tensor[i][0] > 0 && k <= 2*lambda.maxElement) line.a ~= A*B/tensor[i][0];
				if (k <= If2) feed ~= U*B;
			}
			if (line.a.length == 0) line.a = [1.0];
			total_width += width*(1+alpha(i, f));
			decays      ~= line;
			feeding     ~= feed;
		}
		foreach(n, ref line;decays) {
			double branching = line.width/total_width;
			line.yield       = branching*tensor[i][0];
			line.level_width = total_width;
			branching *= 1+alpha(i, line.to);
			foreach(k,x;feeding[n]) tensor[line.to][k] += branching*x;
		}
		lines ~= decays;
	}
	return lines;
}

unittest { // known values: E2 transition rate 1.223e9*E^5*B(E2) (depends on the constants used, 1.225e9 here), maximum alignment 2+ -> 0+ (M=0): W ~ sin^2*cos^2
	auto nucleus = Nucleus([Level(0,0,1), Level(0.616,4,1)], [MatrixElement(0,1,Multipolarity('E',2),61.8)]);
	auto line = gamma_decay(nucleus, [0, 0,0,1,0,0])[0];
	assert(isClose(double(line.width/NatureConstants.hbar), 1.223e9*0.616^^5*61.8^^2/5*1e-21, 3e-3));
	foreach(x;[0.0,0.3,0.9,1]) assert(fabs(line.distribution(x) - 7.5*x*x*(1-x*x)) < 1e-12);
	assert(line.yield == 1);
	foreach(x;gamma_decay(nucleus, [0, 1,1,1,1,1])[0].a[1..$]) assert(fabs(x) < 1e-12);
	// number of photons doesn't change in the laboratory system
	double sum = 0;
	enum int N = 2000;
	foreach(i;0..N) { double t = PI*(i+0.5)/N; sum += PI/N*sin(t)/2*line.distribution_lab(t, 0.6); }
	assert(isClose(sum, 1, 1e-5));
}
/+ Direct calculation without angular momentum algebra, for M1+E2 transitions. In the long wavelength limit, the amplitude for a photon 
 + with direction n and polarization e is, up to a common phase, with the quadrupole tensor Q_ab = int rho*r_a*r_b and the magnetic moment m
 +     A = -i/2*kappa^2 * e_a*n_b*<f|Q_ab|i> + kappa*(n x e)*<f|m|i>,   dwidth/dOmega = kappa/(2*pi)*|A|^2
 +/
version(unittest) private double direct_width(double theta, int I2, int If2, const double[] P, double E2, double M1, double energy) {
	import std.complex : complex, sqAbs;
	double kappa = energy/NatureConstants.hc, s = sin(theta), c = cos(theta), result = 0;
	foreach(i;0..I2+1) foreach(f;0..If2+1) {
		int Mi = 2*i-I2, Mf = 2*f-If2;
		double element(int l, int mu, double reduced) { // <f|M(mu)|i>
			return sign((If2-Mf)/2)*gsl_sf_coupling_3j(If2,2*l,I2, -Mf,2*mu,Mi)*reduced;
		}
		double q0 = sqrt(5/(16*PI)), q1 = sqrt(15/(8*PI)), q2 = sqrt(15/(32*PI)), qm = sqrt(3/(4*PI));
		double Q(int mu) { return element(2,mu,E2); }
		double m(int mu) { return element(1,mu,M1*NatureConstants.muN)/qm; }
		enum I = complex(0.0,1.0);
		auto xx_yy = complex((Q(2)+Q(-2))/(2*q2)), xy = -I*(Q(2)-Q(-2))/(4*q2);
		auto xz = complex((Q(-1)-Q(1))/(2*q1)), yz = I*(Q(1)+Q(-1))/(2*q1);
		auto xx_zz = (xx_yy-Q(0)/q0)/2;
		auto mx = complex((m(-1)-m(1))/SQRT2), my = I*(m(-1)+m(1))/SQRT2, mz = complex(m(0));
		// n = (s,0,c), polarizations (c,0,-s) and (0,1,0)
		auto A1 = -I/2*kappa^^2*(s*c*xx_zz + (c*c-s*s)*xz) + kappa*my;
		auto A2 = -I/2*kappa^^2*(s*xy + c*yz)              + kappa*(s*mz-c*mx);
		result += P[i]*kappa/(2*PI)*(A1.sqAbs+A2.sqAbs);
	}
	return result*NatureConstants.ahc;
}
unittest { // compare with the direct calculation: width, angular distribution and sign of the interference
	foreach(spins;[[4,4],[7,3],[5,3],[4,2],[3,3]]) foreach(me;[[30.0,0.0],[0.0,0.5],[30.0,0.05],[30.0,-0.05]]) {
		int I2 = spins[0], If2 = spins[1];
		if (I2-If2 > 2 && me[1] != 0) continue; // no M1
		MatrixElement[] elements;
		if (me[0] != 0) elements ~= MatrixElement(0,1,Multipolarity('E',2),me[0]);
		if (me[1] != 0) elements ~= MatrixElement(0,1,Multipolarity('M',1),me[1]);
		double[] P; // aligned state with sum 1
		foreach(i;0..I2+1) P ~= 1.0/(1+(i-I2/2.0)^^2);
		double norm = P.sum;
		P[] /= norm;
		auto line = gamma_decay(Nucleus([Level(0,If2), Level(0.5,I2)], elements), zeros(If2+1) ~ P)[0];
		// matrix elements are <f||M||i> here, because level 0 is the final state
		foreach(theta;[0.0,0.4,1.1,1.5]) 
			assert(isClose(direct_width(theta, I2, If2, P, me[0], me[1], 0.5), line.width*line.distribution(cos(theta))/(4*PI), 1e-10));
	}
}
version(unittest) private double[] zeros(int n) {
	auto result = new double[n];
	result[] = 0;
	return result;
}
unittest { // cascade 4+ -> 2+ -> 0+ from maximum alignment (stretched, M=0) and conservation of the yield
	auto nucleus = Nucleus([Level(0,0,1), Level(0.5,4,1), Level(1.2,8,1)], 
		[MatrixElement(0,1,Multipolarity('E',2),50), MatrixElement(1,2,Multipolarity('E',2),80)]);
	auto P = new double[1+5+9];
	P[] = 0;
	P[1+5+4] = 2; P[1+2] = 1;
	auto lines = gamma_decay(nucleus, P);
	assert(lines.length == 2 && lines[0].from == 2 && isClose(lines[0].yield, 2) && isClose(lines[1].yield, 3));
	// population of the 2+ state after the first decay, directly from the Clebsch-Gordan coefficients
	auto P2 = P.dup;
	double norm = 0;
	foreach(i;0..5) norm += gsl_sf_coupling_3j(4,4,8, 2*(i-2),-2*(i-2),0)^^2;
	foreach(i;0..5) P2[1+i] = P[1+i] + 2*gsl_sf_coupling_3j(4,4,8, 2*(i-2),-2*(i-2),0)^^2/norm;
	P2[6..$] = 0;
	auto direct = gamma_decay(nucleus, P2);
	foreach(k;0..3) assert(isClose(direct[$-1].a[k], lines[1].a[k], 1e-10));
}
unittest { // internal conversion: yields and total width
	auto nucleus = Nucleus([Level(0,0,1), Level(0.5,4,1), Level(1.2,4,1)], 
		[MatrixElement(0,1,Multipolarity('E',2),50), MatrixElement(1,2,Multipolarity('E',2),80), MatrixElement(0,2,Multipolarity('E',2),10)]);
	auto P = zeros(11);
	P[1+5+2] = 1;
	auto a = gamma_decay(nucleus, P), b = gamma_decay(nucleus, P, [Conversion.parse("0:1:0.5"), Conversion(2,1,1)]);
	double w0 = a[0].to == 0 ? a[0].width : a[1].width, w1 = a[0].to == 1 ? a[0].width : a[1].width;
	foreach(line;b) {
		if (line.from == 2) assert(isClose(line.yield, line.width/(w0+2*w1)) && isClose(line.level_width, w0+2*w1));
		else                assert(isClose(line.yield, 2*w1/(w0+2*w1)/1.5));
	}
	import std.exception;
	assertThrown(Conversion.parse("1:0"));
}
