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

/+ Optical potential from nuclear densities and nucleon-nucleon cross sections ("t-rho-rho")
 +
 +    W(r) = hbar*v/2 * sum_ij sigma_ij(E) * int rho_i(r1) rho_j(r2) g(r-r1+r2) dr1 dr2,   i,j = proton,neutron
 +
 + v is the relative velocity in the center of mass system and g a normalized Gaussian describing the range of the 
 + nucleon-nucleon interaction. On a straight line this gives the optical limit of the Glauber theory: 
 + transmission = exp(-sigma * int thickness_projectile * thickness_target).
 + The real part is V(r) = -alpha(E)*W(r), where alpha is the ratio of real and imaginary part of the nucleon-nucleon amplitude.
 +
 + The densities are those of point-like nucleons, because the size of the nucleons is already contained in g.
 + The free nucleon-nucleon cross sections are used. Pauli blocking and Fermi motion are not included.
 +/
module folding;

import std.math;
import std.algorithm;
import absorption;
import kinematics;

/+ total nucleon-nucleon cross sections in mb. Lab. energy E in MeV, 10 < E < 5000.
 + Fit by C.A. Bertulani, C. De Conti, Phys. Rev. C 81, 064603 (2010), Eq. (1),(2)
 +/
double sigma_pp(double E) {
	if (E < 280) return 19.6 + 4253/E - 375/sqrt(E) + 3.86e-2*E;
	if (E < 840) return 32.7 - 5.52e-2*E + 3.53e-7*E^^3 - 2.97e-10*E^^4;
	return 50.9 - 3.8e-3*E + 2.78e-7*E^^2 + 1.92e-15*E^^4;
}
double sigma_np(double E) {
	if (E < 300) return 89.4 - 2025/sqrt(E) + 19108/E - 43535/E^^2;
	if (E < 700) return 14.2 + 5436/E + 3.72e-5*E^^2 - 7.55e-9*E^^3;
	return 33.9 + 6.1e-3*E - 1.55e-6*E^^2 + 1.3e-10*E^^3;
}
/+ Slope parameter [fm^2] of the nucleon-nucleon profile function ~ exp(-b^2/(2*beta)). 
 + Table I of W. Horiuchi et al., Phys. Rev. C 75, 044607 (2007), linear interpolation, constant outside
 +/
double nn_range(double E) {
	static immutable double[] beta = [0.685,0.521,0.486,0.390,0.349,0.327,0.322,0.255,0.195,0.131,0.075,0.078,0.125,0.16,0.21,0.21];
	return interpolate(beta, E);
}
private double interpolate(immutable double[] y, double E) {
	static immutable double[] energy = [30,38,40,49,85,94,100,120,150,200,325,425,550,650,800,1000];
	assert(y.length == energy.length);
	if (E <= energy[0])   return y[0];
	if (E >= energy[$-1]) return y[$-1];
	size_t i = energy.countUntil!(e => e > E) - 1;
	return y[i] + (y[i+1]-y[i])*(E-energy[i])/(energy[i+1]-energy[i]);
}
/+ Ratio of real and imaginary part of the nucleon-nucleon amplitude in forward direction, averaged over protons and 
 + neutrons. Positive means attraction. Same source and interpolation as nn_range. Not well known.
 +/
double nn_real_ratio(double E) {
	static immutable double[] alpha = [0.87,0.89,0.9,0.94,1.37,1.409,1.435,1.359,1.245,0.953,0.305,0.36,0.04,-0.095,-0.07,-0.275];
	return interpolate(alpha, E);
}
/// functions of the radius are stored for r = i*h, i = 0..N, and are zero for larger r
private enum double h = 0.05; // [fm]
private enum int    N = 800;

/+ Convolution int f(|r1|) g(|r-r1|) dr1 of two spherical functions
 +    = 2*pi/r * int_0^inf dx x*f(x) * int_|r-x|^(r+x) dy y*g(y)
 +/
double[] convolute(const double[] f, const double[] g) {
	// G(i) = int_(i*h)^inf y*g(y) dy with cubic interpolation of y*g(y), an odd function of y
	auto G  = new double[N+1];
	double yg(int i) { return i < 0 ? -yg(-i) : i > N ? 0 : i*h*g[i]; }
	G[N] = 0;
	foreach_reverse(i;0..N) G[i] = G[i+1] + h/24*(13*(yg(i)+yg(i+1))-yg(i-1)-yg(i+2));
	auto result = new double[N+1];
	result[0] = 0;
	foreach(i;0..N+1) result[0] += 4*PI*h * (i*h)^^2 * f[i]*g[i];
	foreach(r;1..N+1) {
		double sum = 0;
		foreach(x;1..N+1) {
			int d = abs(r-x), s = r+x;
			sum += x*h*f[x]*(G[d] - (s > N ? 0 : G[s]));
		}
		result[r] = fmax(0, 2*PI/(r*h)*h*sum);
	}
	return result;
}

/+ Density of point-like protons or neutrons, normalized to their number. The shape is given as
 +   fermi:R:a   1/(1+exp((r-R)/a))
 +   ho:RMS      harmonic oscillator with filled s and partly filled p shell, for 2 to 8 protons or neutrons
 +   gauss:RMS   Gaussian
 +   file:NAME   two columns, r [fm] and density in any units
 +/
double[] nucleon_density(string shape, int number) {
	import std.array, std.conv;
	double delegate(double) rho;
	auto parts = shape.split(':');
	double parameter(int i) {
		double x = parts[i].to!double;
		if (!(x > 0)) throw new Exception("parameters of a density have to be positive: " ~ shape);
		return x;
	}
	if (shape.startsWith("file:")) {
		auto table = TabulatedPotential.read(shape["file:".length..$]);
		rho = r => table(r);
	}
	else if (parts[0] == "fermi" && parts.length == 3) {
		auto f = new WoodsSaxon(1, parameter(1), parameter(2));
		rho = r => f(r);
	}
	else if (parts[0] == "gauss" && parts.length == 2) {
		double s2 = parameter(1)^^2/3;
		rho = r => exp(-r*r/(2*s2));
	}
	else if (parts[0] == "ho" && parts.length == 2) {
		if (number < 2 || number > 8) throw new Exception("density " ~ shape ~ " is only possible for 2 to 8 protons or neutrons");
		double alpha = (number-2)/3.0;
		double a2 = parameter(1)^^2 / (1.5*(1+2.5*alpha)/(1+1.5*alpha));
		rho = r => (1+alpha*r*r/a2)*exp(-r*r/a2);
	}
	else throw new Exception("density has to be given as fermi:R:a, ho:RMS, gauss:RMS, or file:NAME, not " ~ shape);

	auto result = new double[N+1];
	double sum = 0;
	foreach(i, ref x; result) {
		x = rho(i*h);
		sum += 4*PI*h * (i*h)^^2 * x;
	}
	if (!(sum > 0)) throw new Exception("density is zero everywhere: " ~ shape);
	result[] *= number/sum;
	return result;
}
/// average behavior of nucleon densities: L.C. Chamon et al., Phys. Rev. C 66, 014610 (2002), Eq. (6). Not good for light nuclei
string default_density(int A) {
	import std.format;
	return format("fermi:%.6f:0.5", fmax(1.31*cbrt(cast(double)A)-0.84, 0.1));
}

class FoldingPotential
{
	private double[][2][2] rho; // [projectile,target][protons,neutrons]

	/// shapes: [projectile,target][protons,neutrons], empty for the default
	this(int[2] A, int[2] Z, string[2][2] shapes) {
		foreach(n;0..2) {
			if (A[n] < Z[n]) throw new Exception("mass number is smaller than charge number");
			int[2] number = [Z[n], A[n]-Z[n]];
			foreach(i;0..2) {
				if (number[i] > 0) rho[n][i] = nucleon_density(shapes[n][i].length ? shapes[n][i] : default_density(A[n]), number[i]);
				else {
					rho[n][i] = new double[N+1];
					rho[n][i][] = 0;
				}
			}
		}
	}
	/// W(r) for the lab. energy E [MeV/u] and the relative velocity v [fm/zs] in the center of mass system
	PotentialShape potential(double E, double v) const {
		if (!(E >= 10 && E <= 5000)) throw new Exception("nucleon-nucleon cross sections are only known from 10 to 5000 MeV/u");
		const p = rho[0], t = rho[1];
		double pp = 0.1*sigma_pp(E), np = 0.1*sigma_np(E); // [fm^2]
		// the projectile protons see effective target density pp*t_p+np*t_n, neutrons vice versa
		double beta = nn_range(E);
		auto r = new double[N+1], g = new double[N+1], tp = new double[N+1], tn = new double[N+1];
		foreach(i;0..N+1) {
			r[i]  = i*h;
			g[i]  = exp(-r[i]^^2/(2*beta))/(2*PI*beta)^^1.5;
			tp[i] = pp*t[0][i]+np*t[1][i];
			tn[i] = np*t[0][i]+pp*t[1][i];
		}
		auto W = convolute(p[0], tp);
		W[] += convolute(p[1], tn)[];
		W    = convolute(g, W);
		W[] *= NatureConstants.hbar*v/2;
		return new TabulatedPotential(r, W, true);
	}
}

unittest { // cross sections: the fits are continuous within 2%, isospin average is consistent with Horiuchi et al. 
	foreach(E;[280.0,840.0]) assert(isClose(sigma_pp(E-1e-6), sigma_pp(E), 2e-2));
	foreach(E;[300.0,700.0]) assert(isClose(sigma_np(E-1e-6), sigma_np(E), 2e-2));
	double[double] table = [40:135, 100:52.95, 200:34.5, 325:30.3, 550:36.2, 800:42.6, 1000:43.2];
	foreach(E,sigma;table) assert(isClose((sigma_pp(E)+sigma_np(E))/2, sigma, 0.1));
	assert(nn_range(10) == 0.685 && isClose(nn_range(90), 0.349-0.022*5/9) && nn_range(2000) == 0.21);
	assert(nn_real_ratio(10) == 0.87 && isClose(nn_real_ratio(175), (1.245+0.953)/2) && nn_real_ratio(2000) == -0.275);
}
unittest { // densities
	double rms(double[] rho) {
		double s2 = 0, s4 = 0;
		foreach(i,x;rho) { s2 += x*(i*h)^^2; s4 += x*(i*h)^^4; }
		return sqrt(s4/s2);
	}
	foreach(n;[2,6,8]) assert(isClose(rms(nucleon_density("ho:2.33", n)), 2.33, 1e-6));
	assert(isClose(rms(nucleon_density("gauss:3", 20)), 3, 1e-6));
	import std.exception;
	foreach(s;["ho:2.3","fermi:3","gauss:-1","foo:1"]) assertThrown(nucleon_density(s, 20));
}
unittest { // Gaussian densities: everything is analytic
	enum double E = 200, v = 150;
	auto W = new FoldingPotential([40,12], [16,6], [["gauss:3.2","gauss:3.2"],["gauss:2.3","gauss:2.3"]]).potential(E, v);
	double s2 = (3.2^^2+2.3^^2)/3 + nn_range(E); 
	double strength = 0.1*(sigma_pp(E)*(16*6+24*6) + sigma_np(E)*(16*6+24*6));
	foreach(r;[0.0,1,5,10,15]) // at 15 fm, W is 1e-9 of the maximum
		assert(isClose(W(r), NatureConstants.hbar*v/2*strength*exp(-r*r/(2*s2))/(2*PI*s2)^^1.5, 2e-5));
}
