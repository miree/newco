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

/// Energy loss of the projectile in a thick target
module stopping;

import std.math;
import kinematics;

// Mean excitation energy [eV] and density [g/cm^3] (gases: at 20 degree Celsius and 1 atm) of the elements Z=1..92 
// https://physics.nist.gov/PhysRefData/XrayMassCoef/tab1.html 
private static immutable double[92] excitation_energy = [
	19.2, 41.8, 40, 63.7, 76, 78, 82, 95, 115, 137, 149, 156,
	166, 173, 173, 180, 174, 188, 190, 191, 216, 233, 245, 257,
	272, 286, 297, 311, 322, 330, 334, 350, 347, 348, 343, 352,
	363, 366, 379, 393, 417, 424, 428, 441, 449, 470, 470, 469,
	488, 488, 487, 485, 491, 482, 488, 491, 501, 523, 535, 546,
	560, 574, 580, 591, 614, 628, 650, 658, 674, 684, 694, 705,
	718, 727, 736, 746, 757, 790, 790, 800, 810, 823, 823, 830,
	825, 794, 827, 826, 841, 847, 878, 890];
private static immutable double[92] natural_density = [
	8.375e-05, 0.0001663, 0.534, 1.848, 2.37, 1.7, 0.001165, 0.001332, 0.00158, 0.0008385, 0.971, 1.74,
	2.699, 2.33, 2.2, 2, 0.002995, 0.001662, 0.862, 1.55, 2.989, 4.54, 6.11, 7.18,
	7.44, 7.874, 8.9, 8.902, 8.96, 7.133, 5.904, 5.323, 5.73, 4.5, 0.007072, 0.003478,
	1.532, 2.54, 4.469, 6.506, 8.57, 10.22, 11.5, 12.41, 12.41, 12.02, 10.5, 8.65,
	7.31, 7.31, 6.691, 6.24, 4.93, 0.005485, 1.873, 3.5, 6.154, 6.657, 6.71, 6.9,
	7.22, 7.46, 5.243, 7.9, 8.229, 8.55, 8.795, 9.066, 9.321, 6.73, 9.84, 13.31,
	16.65, 19.3, 21.02, 22.57, 22.42, 21.45, 19.32, 13.55, 11.72, 11.35, 9.747, 9.32,
	10, 0.009066, 10, 5, 10.07, 11.72, 15.37, 18.95];

/+ Difference between the exact relativistic result for the scattering of electrons at a point-like nucleus and the Bethe formula.
 + J. Lindhard, A.H. Sorensen, Phys. Rev. A 53, 2443 (1996). At low velocity this is the Bloch correction.
 +/
double lindhard_sorensen(int Z, double beta) {
	import gsl_import : gsl_sf_lngamma_complex_e, gsl_sf_result;
	double g = gamma(beta), aZ = Z*NatureConstants.ahc/NatureConstants.hc, eta = aZ/beta;
	double delta(int k) { // phase shift for the Dirac quantum number k
		double s = sqrt(k*k-aZ*aZ);
		int    l = k > 0 ? k : -k-1;
		double xi = (atan2(-eta/g,double(k))-atan2(-eta,s))/2;
		gsl_sf_result lnr, arg;
		gsl_sf_lngamma_complex_e(s+1, eta, &lnr, &arg);
		return xi - arg.val + PI/2*(l-s);
	}
	double sum = beta*beta/2, d1 = 0, m1 = delta(-1), half = 0;
	enum int kmax = 100;
	foreach(k;1..kmax+1) {
		double d2 = delta(k), m2 = delta(-k-1);
		sum += k/(eta*eta)*((k-1.0)/(2*k-1)*sin(d2-d1)^^2 + (k+1.0)/(2*k+1)*sin(m1-m2)^^2) + k/(4.0*k*k-1)/(g*g*k*k+eta*eta) - 1.0/k;
		d1 = d2;
		m1 = m2;
		if (k == kmax/2) half = sum;
	}
	return 2*sum-half; // the rest of the sum is proportional to 1/kmax
}

/+ Electronic stopping power [MeV/(mg/cm^2)] for a projectile with energy E [MeV/u].
 + Bethe formula with shell correction (W.H. Barkas, M.J. Berger, NASA SP-3013), Lindhard-Sorensen correction and effective charge. 
 + Agrees with the NIST tables for protons within about 2.5% from 10 to 1000 MeV. Not reliable below some 10 MeV/u.
 +/
double stopping_power(int Zp, double E, int Zt, int At) {
	if (Zt < 1 || Zt > 92) throw new Exception("stopping power is only known for targets with Z=1 to 92");
	double beta = beta_from_energy(E), I = excitation_energy[Zt-1], bg2 = beta*beta/(1-beta*beta);
	double shell = (0.422377/bg2 + 0.0304043/bg2^^2 - 0.00038106/bg2^^3)*1e-6*I^^2 + (3.858019/bg2 - 0.1667989/bg2^^2 + 0.00157955/bg2^^3)*1e-9*I^^3;
	double L = log(2*NatureConstants.me*1e6*bg2/I) - beta*beta - shell/Zt + lindhard_sorensen(Zp, beta);
	double q = Zp*(1-exp(-0.95*beta*NatureConstants.hc/NatureConstants.ahc/cbrt(double(Zp))^^2)); // T.E. Pierce, M. Blann, Phys. Rev. 173, 390 (1968)
	return 0.307075e-3*q*q*Zt/At/(beta*beta)*L;
}

/// a target with homogeneous thickness
struct ThickTarget
{
	int    Ap, Zp, At, Zt;
	double thickness; // [mg/cm^2]
	double E_in;      // beam energy in front of the target [MeV/u]
	double scale = 1; // correction factor for the stopping power

	/// if E_out is given, the stopping power is scaled to get this energy behind the target
	this(int Ap, int Zp, int At, int Zt, double thickness, double E_in, double E_out = double.nan) {
		this.Ap = Ap; this.Zp = Zp; this.At = At; this.Zt = Zt; this.thickness = thickness; this.E_in = E_in;
		if (!(thickness > 0)) throw new Exception("target thickness has to be positive");
		if (isNaN(E_out)) return;
		if (!(E_out > 0 && E_out < E_in)) throw new Exception("energy behind the target has to be positive and smaller than the beam energy");
		// thickness that is needed without scaling
		double x = 0;
		enum int N = 100;
		foreach(i;0..N+1) { // Simpson rule for int dE/(dE/dx)
			double E = E_out+(E_in-E_out)*i/N;
			x += (E_in-E_out)/N/3 * (i == 0 || i == N ? 1 : i%2 ? 4 : 2) * Ap/stopping_power(Zp, E, Zt, At);
		}
		scale = x/thickness;
	}
	/// energy [MeV/u] at the depth x [mg/cm^2]
	double energy(double x) const {
		double E = E_in;
		enum int N = 50;
		double f(double E) {
			if (!(E > 5)) throw new Exception("projectile is stopped in the target or gets slower than 5 MeV/u");
			return -scale*stopping_power(Zp, E, Zt, At)/Ap;
		}
		double h = x/N;
		if (x > 0) foreach(i;0..N) {
			double k1 = f(E), k2 = f(E+h/2*k1), k3 = f(E+h/2*k2), k4 = f(E+h*k3);
			E += h/6*(k1+2*k2+2*k3+k4);
		}
		return E;
	}
	double E_out() const { return energy(thickness); }
	/// number of target nuclei per mbarn. Multiplied with a cross section in mbarn this is the number of reactions per projectile
	double nuclei_per_mbarn() const { return thickness*1e-3/At*6.02214076e23*1e-27; }
	/// time [ps] from the center to the end of the target
	double time_from_center() const {
		double length = thickness/2*1e-3/natural_density[Zt-1]; // [cm]
		return length*1e13/(beta_from_energy((energy(thickness/2)+E_out)/2)*NatureConstants.c)*1e-9;
	}
	/+ Width (sigma) of the angular distribution [rad], projected on a plane, by multiple scattering in the whole target. The scattering before and 
	 + after the reaction both change the measured angle.
	 +/
	double multiple_scattering() const {
		return .multiple_scattering(Zp, Ap, energy(thickness/2), Zt, At, thickness);
	}
	/// Average over the depth by Gauss-Legendre integration with 3 points: energies and weights
	double[2][] slices() const {
		double d = sqrt(0.6);
		return [[energy(thickness*(1-d)/2), 5.0/18], [energy(thickness/2), 8.0/18], [energy(thickness*(1+d)/2), 5.0/18]];
	}
}

/+ Multiple scattering (angular straggling): sigma [rad] of the scattering angle, projected on a plane, behind a target with a given thickness [mg/cm^2].
 + The projectile is deflected by the Coulomb field of many nuclei in the target. Only the Gaussian part, i.e. without the tails of single scattering 
 + by larger angles. G. R. Lynch and O. I. Dahl, Nucl. Instrum. Methods B 58, 6 (1991).
 + The often used Highland formula is a fit for light particles. For heavy ions it is up to 30% too large, because it doesn't contain that the number of 
 + collisions is limited if zZ/(137 beta) is larger than 1.
 +/
double multiple_scattering(double Zp, double Ap, double E, double Zt, double At, double thickness) {
	double beta = beta_from_energy(E), p = gamma(beta)*beta*Ap*NatureConstants.u; // [MeV/c]
	double eta   = Zp*Zt*NatureConstants.ahc/NatureConstants.hc/beta;
	double chi_c = 0.157*Zt*(Zt+1)*thickness*1e-3/At*(Zp/(p*beta))^^2;      // square of the characteristic angle
	double chi_a = 2.007e-5*Zt^^(2.0/3)*(1+3.34*eta*eta)/(p*p);             // square of the screening angle
	enum double F = 0.98;                                                   // part of the distribution that is described by the Gaussian
	double v = 0.5*chi_c/chi_a/(1-F);
	return sqrt(chi_c/(1+F*F)*((1+v)/v*log1p(v)-1));
}

unittest { // comparison with NIST PSTAR (protons, electronic stopping power in MeV cm^2/g). MeV/u is slightly different from MeV
	double[4][int] table = [4: [10.18,5.945,4.434,2.856], 6: [11.07,6.486,4.844,3.125], 79: [5.904,3.627,2.769,1.843], 82: [5.804,3.551,2.713,1.810]];
	static immutable int[int] mass = [4:9, 6:12, 79:197, 82:207];
	foreach(Z,values;table) foreach(i,E;[50.0,100,150,300]) 
		assert(isClose(stopping_power(1, E*NatureConstants.u/NatureConstants.mp, Z, mass[Z])*1e3, values[i], 2.5e-2));
}
unittest { // limits of the Lindhard-Sorensen correction: first order Mott and Bloch terms for small Z, Bloch correction at low velocity
	enum double alpha = NatureConstants.ahc/NatureConstants.hc;
	foreach(beta;[0.3,0.5,0.8]) assert(isClose(lindhard_sorensen(1, beta), PI/2*alpha*beta - 1.202*(alpha/beta)^^2, 5e-2));
	assert(isClose(lindhard_sorensen(36, 0.516), 0.0581, 2e-3)); // sum with 3200 terms and extrapolation
	double eta = 3*NatureConstants.ahc/NatureConstants.hc/0.02, bloch = 0;
	foreach(n;1..100000) bloch -= eta*eta/(n*(n*double(n)+eta*eta));
	assert(isClose(lindhard_sorensen(3, 0.02), bloch, 5e-3));
}
unittest {
	auto t = ThickTarget(80,36,197,79, 400, 156);
	assert(isClose(t.E_in-t.E_out, 400*stopping_power(36, (t.E_in+t.E_out)/2, 79, 197)/80, 1e-3));
	assert(isClose(ThickTarget(80,36,197,79, 400, 156, 135).E_out, 135, 1e-6));
	double sum = 0;
	foreach(s;t.slices) sum += s[1];
	assert(isClose(sum, 1));
	import std.exception;
	assertThrown(ThickTarget(80,36,197,79, 1e4, 156).E_out);
	assertThrown(ThickTarget(80,36,197,79, 400, 156, 160));
}
unittest { // multiple scattering: Gaussian fit to the central 98% of the numerically calculated distribution (sum over any number of collisions)
	static struct Reference { double Zp, Ap, E, Zt, At, thickness, sigma; }
	foreach(r;[Reference(1,1,150,4,9,1000,0.305), Reference(1,1,150,82,208,1000,1.118), Reference(6,12,100,6,12,500,0.219), Reference(18,40,90,13,27,300,0.223),
		Reference(30,70,45,82,208,200,0.634), Reference(36,80,156,79,197,380,0.286), Reference(52,136,139,79,197,950,0.448), Reference(92,238,500,82,208,1000,0.147)])
		assert(isClose(multiple_scattering(r.Zp, r.Ap, r.E, r.Zt, r.At, r.thickness)*180/PI, r.sigma, 1e-2));
}
