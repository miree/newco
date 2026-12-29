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

/+ First order perturbation theory of relativistic Coulomb excitation on a straight line trajectory 
 + A. Winther, K. Alder, Relativistic Coulomb Excitation, Nuclear Physics A319 (1979) 518 - 532
 +/
module winther_alder;

import std.math;
import std.complex;
import kinematics;
import multipole;
import dynamics;

/// associated Legendre functions for x > 1:   (x^2-1)^(m/2) d^m/dx^m P_l(x)
double legendre_outside(int l, int m, double x) {
	if (m > l || l < 0) return 0;
	double p0 = 0, p1 = 1;
	foreach(i;0..m) p1 *= (2*i+1)*sqrt(x*x-1);
	foreach(k;m+1..l+1) {
		double p2 = (x*(2*k-1)*p1-(k+m-1)*p0)/(k-m);
		p0 = p1;
		p1 = p2;
	}
	return p1;
}

private double factorial(int n)        { double r = 1; for(;n>1;n--)  r*=n; return r; }
private double double_factorial(int n) { double r = 1; for(;n>1;n-=2) r*=n; return r; }

/// The function G as defined in the paper, for any multipolarity. x = c/v
Complex!double G(Multipolarity p, int mu, double x) {
	int l = p.lambda;
	if (mu < 0) return G(p,-mu,x) * ((mu % 2 ? -1.0 : 1.0) * (p.type == 'M' ? -1 : 1));
	if (mu > l) return complex(0.0,0.0);
	double f = sqrt(16*PI)/(l*double_factorial(2*l+1)) * sqrt(factorial(l-mu)/factorial(l+mu)) / sqrt(x*x-1);
	static immutable Complex!double[4] i_pow = [complex(1.0,0.0), complex(0.0,1.0), complex(-1.0,0.0), complex(0.0,-1.0)];
	if (p.type == 'M') return i_pow[(l+mu+1)%4] * (f*mu*legendre_outside(l,mu,x));
	return i_pow[(l+mu)%4] * (f*( (l+1.0)*(l+mu)  /(2*l+1)*legendre_outside(l-1,mu,x)
	                             -l*(l-mu+1.0)/(2*l+1)*legendre_outside(l+1,mu,x)));
}
unittest { // compare with some of the explicit expressions given in the paper
	double x = 1.7, s = sqrt(x*x-1);
	bool eq(Complex!double a, double re, double im) { return abs(a-complex(re,im)) < 1e-13; }
	assert(eq(G(Multipolarity('E',1), 0,x), 0, -4./3*sqrt(PI)*s));
	assert(eq(G(Multipolarity('E',1), 1,x), 1./3*sqrt(8*PI)*x, 0));
	assert(eq(G(Multipolarity('E',2), 0,x), 2./5*sqrt(PI)*x*s, 0));
	assert(eq(G(Multipolarity('E',2), 1,x), 0, 2./5*sqrt(PI/6)*(2*x*x-1)));
	assert(eq(G(Multipolarity('E',2), 2,x), -2./5*sqrt(PI/6)*x*s, 0));
	assert(eq(G(Multipolarity('E',3), 0,x), 0, 2./105*sqrt(PI)*(5*x*x-1)*s));
	assert(eq(G(Multipolarity('M',1), 1,x), 0, -1./3*sqrt(8*PI)));
	assert(eq(G(Multipolarity('M',2), 1,x), 2./5*sqrt(PI/6)*x, 0));
	assert(eq(G(Multipolarity('M',2), 2,x), 0, 2./5*sqrt(PI/6)*s));
}

private double bessel_K(int mu, double xi) {
	import gsl_import;
	if (xi > 600) return 0; // avoid underflow
	return gsl_sf_bessel_Kn(mu < 0 ? -mu : mu, xi);
}

/+ Time integral of the field coefficients S as defined in the multipole module
 + 
 +     1/hbar * int e^2*S(mu) exp(i*omega*tau) dtau       [1/fm^lambda]
 +
 + on a straight line with impact parameter b [fm]. The transition amplitude is this number
 + times (-i)*<f|M(mu)|i>. Energy dE [MeV] = hbar*omega has to be positive.
 + 
 + n is the excited nucleus. In the coordinate system described in the multipole module, the target (n=1) 
 + is passed by the projectile at positive x in positive z direction. This is the situation in the paper. 
 + The projectile (n=0) sees the target passing by at negative x in negative z direction, 
 + which is the same rotated by 180 degree around the y-axis.
 +
 + The factor -1 for electric transitions is needed to be consistent with the sign of the interaction (repulsion of 
 + equal charges) in the multipole module: e.g. S(E2,mu=0) is proportional to d^2/dz^2 (1/R), and the Fourier transform 
 + of this is negative, but G(E2,mu=0) is positive. It has no influence on first order probabilities.
 +/
Complex!double integrated_field(Multipolarity p, int mu, double beta, double b, double dE, double Z_source, int n) {
	int    l  = p.lambda;
	double g  = gamma(beta), k = dE/NatureConstants.hc;
	double xi = k*b/(g*beta);
	int    m  = n == 1 ? mu : -mu;
	auto   result = G(p,-m,1/beta) * ((m % 2 ? -1.0 : 1.0) * bessel_K(m,xi) * sqrt(2.0*l+1) * k^^l 
	                                  * Z_source*NatureConstants.ahc/(NatureConstants.hc*beta*g));
	double sign = p.type == 'E' ? -1 : 1;
	if (n == 0 && (l+mu) % 2) sign = -sign;
	return result*sign;
}

/+ First order excitation probability for a transition with given reduced transition strength 
 + B(E lambda) [e^2 fm^(2 lambda)], or B(M lambda) in the same units
 +/
double excitation_probability(Multipolarity p, double B, double beta, double b, double dE, double Z_source) {
	double sum = 0;
	foreach(mu;-p.lambda..p.lambda+1) sum += integrated_field(p,mu,beta,b,dE,Z_source,1).sqAbs;
	return sum*B/(2*p.lambda+1);
}

/// First order excitation cross section [fm^2] of all impact parameters larger than b
double cross_section(Multipolarity p, double B, double beta, double b, double dE, double Z_source) {
	double k  = dE/NatureConstants.hc;
	double xi = k*b/(gamma(beta)*beta);
	double sum = 0;
	foreach(mu;-p.lambda..p.lambda+1) {
		int    m  = mu < 0 ? -mu : mu;
		double K0 = bessel_K(m,xi), K1 = bessel_K(m+1,xi);
		sum += G(p,mu,1/beta).sqAbs * PI*xi*xi*(K1*K1 - K0*K0 - 2*m/xi*K1*K0);
	}
	return (Z_source*NatureConstants.ahc/NatureConstants.hc)^^2 * k^^(2*(p.lambda-1)) * B * sum;
}
unittest { // cross section = integral over the probability
	foreach(p;[Multipolarity('E',1),Multipolarity('E',2),Multipolarity('M',1)]) {
		double sum = 0, h = 0.001;
		foreach(i;0..10000) { 
			double b = 20*exp((i+0.5)*h);
			sum += 2*PI*b*b*h*excitation_probability(p,1,0.5,b,1,79);
		}
		assert(isClose(sum, cross_section(p,1,0.5,20,1,79), 1e-5));
	}
}
