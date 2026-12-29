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

/+ Coupling of the low-lying levels to the giant dipole resonance (GDR), where all protons oscillate against all neutrons.
 +
 + The GDR is a vibration with spin 1- that can be added to each low-lying level. A level with spin I gives states with J=I-1, I, I+1.
 + They have two effects on the excitation of the low-lying levels: some nuclei are really excited to the GDR and are lost (they usually emit 
 + a neutron), and the electric field polarizes the nucleus, i.e. virtual excitation like 0+ -> GDR -> 2+ interferes with 0+ -> 2+.
 +
 + The second one depends on the orientation of the nucleus: the oscillation in some direction has an energy proportional to 1/R, where
 + R is the radius in this direction. The energy operator of the oscillation is
 +
 +    H = E_GDR * (1 - sum_mu alpha*(2,mu) * T(2,mu))
 +
 + alpha is the deformation of the surface, R*(1 + sum_mu alpha(2,mu) Y*(2,mu)), and follows from the E2 matrix elements between the low-lying levels. T 
 + acts on the oscillation, its expectation value is Y(2,mu)(direction) for an oscillation in this direction. H is diagonal for a rotor in its own system,
 + where it gives the well known splitting of the GDR into two energies, but nothing in here needs a rotor. 
 + The E1 strength of each direction is proportional to 1/energy, as required by the sum rule. 
 +
 + Not included: width of the GDR, and transitions between the GDR states of different levels.
 +/
module giant_dipole;

import std.math;
import std.algorithm;
import excitation;
import multipole;

struct GiantDipole
{
	double energy;       // [MeV], nan for the default
	double strength = 1; // in units of the sum rule
	double coupling = 1; // scale factor for the influence of the deformation, 0: no orientation dependence, only loss

	/// systematics of measured energies
	static double default_energy(int A) { return 31.2*(cast(double)A)^^(-1.0/3) + 20.6*(cast(double)A)^^(-1.0/6); }
	/// Thomas-Reiche-Kuhn sum rule: sum of energy*B(E1) for all excited states [MeV*e^2*fm^2]
	static double sum_rule(int A, int Z) {
		import kinematics : NatureConstants;
		enum double nucleon_mass = 938.92; // [MeV/c^2]
		return 9*NatureConstants.hc^^2/(8*PI*nucleon_mass)*(A-Z)*Z/A;
	}

	/// add the states of the GDR behind the other levels
	void add_to(ref Nucleus nucleus, int A, int Z) const {
		import std.exception : enforce;
		import gsl_import : gsl_sf_coupling_6j;
		enforce(nucleus.levels.length > 0, "the giant dipole resonance needs at least one level");
		enforce(A > Z && Z > 0,            "there is no giant dipole resonance without protons and neutrons");
		enforce(nucleus.n_giant == 0,      "giant dipole resonance is already included");
		double E0 = isNaN(energy) ? default_energy(A) : energy;
		enforce(E0 > 0 && strength >= 0 && isFinite(coupling), "energy and strength of the giant dipole resonance have to be positive");
		
		// levels at high energy don't belong to the ground state region
		int[] cores;
		foreach(i,level;nucleus.levels) if (level.E < 0.5*E0) cores ~= cast(int)i;
		auto levels = nucleus.levels.dup;
		auto elements = nucleus.matrix_elements;
		double radius = Nucleus.nuclear_radius(A);
		enum double T_reduced = -2.5*sqrt(1.5/PI); // <1||T(2)||1>, this is 5/2*<1||Y(2)||1>

		// reduced matrix element <i||alpha(2)||j>
		double alpha(int i, int j) {
			foreach(me;elements) if (me.pole == Multipolarity('E',2)) {
				double x = 4*PI*me.value/(3*Z*radius*radius);
				if (me.from == i && me.to == j) return x;
				if (me.from == j && me.to == i) return ((levels[i].twoI-levels[j].twoI)/2) % 2 ? -x : x;
			}
			return 0;
		}
		int twoJ_max = cores.map!(i => levels[i].twoI).maxElement+2;
		foreach(parity;[-1,0,1]) foreach(twoJ;0..twoJ_max+1) {
			int[] basis; // low-lying levels that can be coupled with the oscillation to spin J
			foreach(i;cores) {
				int I2 = levels[i].twoI;
				if (levels[i].parity == parity && (I2+twoJ) % 2 == 0 && abs(I2-2) <= twoJ && twoJ <= I2+2) basis ~= i;
			}
			size_t n = basis.length;
			if (n == 0) continue;
			auto h = new double[][](n,n), total = new double[][](n,n);
			foreach(x,i;basis) foreach(y,j;basis) {
				int I2 = levels[i].twoI, K2 = levels[j].twoI;
				double s = ((K2+2+twoJ)/2) % 2 ? -1 : 1;
				h[x][y] = -E0*coupling*alpha(i,j)*T_reduced*s*gsl_sf_coupling_6j(twoJ,2,I2, 4,K2,2);
				if (x == y) h[x][y] += E0;
				total[x][y] = h[x][y] + (x == y ? levels[i].E : 0);
			}
			auto oscillation = diagonalize(h), states = diagonalize(total);
			foreach(e;oscillation.values) enforce(e > 0.1*E0, "the deformation is too large for the giant dipole resonance. Check the E2 matrix elements");
			foreach(k,E;states.values) {
				int index = cast(int)nucleus.levels.length;
				nucleus.levels ~= Level(E, twoJ, -parity);
				++nucleus.n_giant;
				foreach(x,i;basis) {
					// <GDR state||M(E1)||i> = sqrt((2J+1)/3)*sqrt(sum rule)*<GDR state|h^(-1/2)|i>
					double sum = 0;
					foreach(m,e;oscillation.values) foreach(y;0..n) sum += states.vectors[k][y]*oscillation.vectors[m][y]*oscillation.vectors[m][x]/sqrt(e);
					double value = sqrt((twoJ+1)/3.0*strength*sum_rule(A,Z))*sum;
					if (((levels[i].twoI-twoJ)/2) % 2) value = -value;
					if (fabs(value) > 1e-10) nucleus.matrix_elements ~= MatrixElement(i, index, Multipolarity('E',1), value);
				}
			}
		}
	}
}

private struct Eigensystem { double[] values; double[][] vectors; } // vectors[k] belongs to values[k]

/// Jacobi's method for small symmetric matrices
private Eigensystem diagonalize(const double[][] matrix) {
	size_t n = matrix.length;
	auto a = matrix.map!(row => row.dup).array_of;
	auto v = new double[][](n,n);
	double norm = 0;
	foreach(i;0..n) foreach(j;0..n) { v[i][j] = i == j; norm += a[i][j]^^2; }
	foreach(sweep;0..100) {
		double off = 0;
		foreach(i;0..n) foreach(j;0..i) off += a[i][j]^^2;
		if (off <= 1e-30*norm) break;
		foreach(p;0..n) foreach(q;p+1..n) if (a[p][q] != 0) {
			double x = (a[q][q]-a[p][p])/(2*a[p][q]);
			double t = (x < 0 ? -1 : 1)/(fabs(x)+sqrt(1+x*x)), c = 1/sqrt(1+t*t), s = t*c;
			foreach(k;0..n) { double y = a[k][p], z = a[k][q]; a[k][p] = c*y-s*z; a[k][q] = s*y+c*z; }
			foreach(k;0..n) { double y = a[p][k], z = a[q][k]; a[p][k] = c*y-s*z; a[q][k] = s*y+c*z; }
			foreach(k;0..n) { double y = v[p][k], z = v[q][k]; v[p][k] = c*y-s*z; v[q][k] = s*y+c*z; }
		}
	}
	Eigensystem result;
	foreach(i;0..n) result.values ~= a[i][i];
	result.vectors = v;
	return result;
}
private auto array_of(R)(R r) { import std.array : array; return r.array; }

version(unittest) {
	// ground state band of a rotor with K=0 and deformation beta, all energies multiplied with e
	private Nucleus rotor(int A, int Z, double beta, double e, int n) {
		import gsl_import : gsl_sf_coupling_3j;
		Nucleus nuc;
		double q = 3*Z*Nucleus.nuclear_radius(A)^^2*beta/(4*PI);
		foreach(i;0..n) nuc.levels ~= Level(e*2*i*(2*i+1)/6, 4*i, 1);
		foreach(i;0..n) foreach(j;i..min(i+2,n)) if (j > 0) 
			nuc.matrix_elements ~= MatrixElement(i,j,Multipolarity('E',2), q*sqrt((4*i+1.0)*(4*j+1))*gsl_sf_coupling_3j(4*i,4,4*j,0,0,0));
		return nuc;
	}
}
unittest { // rotor without rotational energy: known energies and strengths of the oscillations along and across the axis
	foreach(beta;[0.27,-0.2]) {
		auto nuc = rotor(80,36,beta,0,2);
		GiantDipole().add_to(nuc,80,36);
		nuc.check();
		double E = GiantDipole.default_energy(80), S = GiantDipole.sum_rule(80,36), c = beta*sqrt(5/(4*PI));
		int found = 0;
		foreach(me;nuc.matrix_elements) if (me.from == 0 && me.pole.lambda == 1) {
			double e = nuc.levels[me.to].E;
			bool along = isClose(e, E*(1-c), 1e-10);
			assert(along || isClose(e, E*(1+c/2), 1e-10));
			assert(isClose(me.value^^2, S/3/e*(along ? 1 : 2), 1e-10));
			++found;
		}
		assert(found == 2 && nuc.n_giant == 4 && nuc.levels.length == 6);
	}
	assert(isClose(GiantDipole.default_energy(80), 17.17, 1e-3) && isClose(GiantDipole.sum_rule(80,36), 14.85*36*44/80, 1e-3));
}
unittest { // The sum rule is fulfilled for all levels, also with half integer spins. No splitting without coupling
	auto nuc = Nucleus([Level(0,3,1),Level(0,7,1),Level(0,1,1),Level(0,5,-1),Level(12,3,1)], 
		[MatrixElement(0,1,Multipolarity('E',2),134),MatrixElement(2,0,Multipolarity('E',2),-90),MatrixElement(1,1,Multipolarity('E',2),60),MatrixElement(3,0,Multipolarity('E',1),0.1)]);
	foreach(coupling;[1.0,0.0]) {
		auto g = Nucleus(nuc.levels.dup, nuc.matrix_elements.dup);
		GiantDipole(double.nan,1.2,coupling).add_to(g,197,79);
		g.check();
		assert(g.n_giant == 3+3+2+3);
		foreach(i;0..4) {
			double sum = 0;
			foreach(me;g.matrix_elements) if (me.from == i && me.to >= 5) sum += me.value^^2*g.levels[me.to].E/(g.levels[i].twoI+1);
			assert(isClose(sum, 1.2*GiantDipole.sum_rule(197,79), 1e-10));
		}
		if (coupling == 0) foreach(l;g.levels[5..$]) assert(isClose(l.E, GiantDipole.default_energy(197), 1e-10));
	}
}
unittest { // The effect at low energy agrees with the static E1 polarization in the program CLX (E2 field multiplied with 1-const/r, factor 0.005)
	import dynamics, trajectory;
	static immutable double[3][] clx = [[2.5,10,0.9648], [2.5,25,0.9710], [4,10,0.9680], [4,25,0.9688]]; // [MeV/u], [fm], ratio of the probabilities
	foreach(x;clx) {
		import kinematics : beta_from_energy;
		auto dyn = simulate("classical", TrajectoryParameters(208,80,82,36,beta_from_energy(x[0]),x[1]), 1e-9, 1e6);
		double P(bool giant) {
			auto nuc = Nucleus([Level(0,0,1),Level(0.6166,4,1)], [MatrixElement(0,1,Multipolarity('E',2),61.8)]);
			if (giant) GiantDipole().add_to(nuc,80,36);
			return new CoupledChannels(dyn, 1, nuc).run(ExcitationSettings(1e-9)).level_probability[1];
		}
		assert(fabs(P(true)/P(false)-x[2]) < 0.007);
	}
}
