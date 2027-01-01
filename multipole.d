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

/+ Multipole expansion of the external electromagnetic field in the rest frame of a nucleus
 +
 + The interaction of the nucleus with the external field is 
 +
 +    V = e^2 * sum_{lambda,mu}  S(E lambda,mu)*M(E lambda,mu) + S(M lambda,mu)*M(M lambda,mu)
 +
 + with the nuclear multipole operators (see Winther, Alder, Nucl.Phys. A319 (1979) 518)
 +
 +    M(E lambda,mu) =                  int rho r^lambda Y_{lambda,mu} d^3r 
 +    M(M lambda,mu) = -i/(c(lambda+1)) int j*L (r^lambda Y_{lambda,mu}) d^3r
 +
 + and the coefficients S that depend only on the external field. These follow from the 
 + radial component of the fields on a small sphere with radius r around the nucleus
 +
 +    S(E lambda,mu) = -1/(lambda*r^(lambda-1)) int Y*_{lambda,mu} (r/|r|)*E dOmega
 +    S(M lambda,mu) = -1/(lambda*r^(lambda-1)) int Y*_{lambda,mu} (r/|r|)*B dOmega
 +
 + This corresponds to potentials in the Poincare gauge. It contains only the fields and is therefore gauge invariant. 
 + Using the scalar potential in Lorenz gauge instead of r*E is equivalent only for small velocities, because 
 + the part -dA/dt of the electric field is missing then.
 +/
module multipole;

import std.math;
import std.complex;
import kinematics;
import dynamics;

struct Multipolarity
{
	char type;   // 'E' or 'M'
	int  lambda; // 1 = dipole, 2 = quadrupole, ...
	string toString() const { import std.conv; return type ~ lambda.to!string; }
	/// +1 if the parity of the nuclear state is conserved by the transition, -1 if not
	int parity() const { return (lambda + (type == 'M')) % 2 ? -1 : 1; }
}

/// spherical harmonics (with Condon-Shortley phase)
Complex!double Ylm(int l, int m, double cos_theta, double phi)
{
	import gsl_import;
	int am = m < 0 ? -m : m;
	if (am > l) return complex(0.0,0.0);
	double P = gsl_sf_legendre_sphPlm(l, am, cos_theta);
	if (m < 0 && am % 2) P = -P;
	return complex(P*cos(m*phi), P*sin(m*phi));
}

/+ Gauss-Legendre points and weights for the interval [-1,1]
 +/
void gauss_legendre(double[] x, double[] w) {
	int n = cast(int)x.length;
	foreach(i;0..n) {
		double z = cos(PI*(i+0.75)/(n+0.5)), dp;
		foreach(iteration;0..100) {
			double p0 = 1, p1 = z;
			foreach(k;2..n+1) { double p2 = ((2*k-1)*z*p1-(k-1)*p0)/k; p0 = p1; p1 = p2; }
			dp = n*(z*p1-p0)/(z*z-1);
			double dz = p1/dp;
			z -= dz;
			if (fabs(dz) < 1e-15) break;
		}
		x[i] = z;
		w[i] = 2/((1-z*z)*dp*dp);
	}
}

/+ Calculates the field coefficients S for all requested multipolarities.
 + 
 + The coordinate system is the one that is commonly used for Coulomb excitation: z-axis (quantization axis) in beam 
 + direction, x-axis in the collision plane, y-axis normal to it. This means (x,y,z) here 
 + corresponds to (y,z,x) in the simulation frame.
 +/
struct MultipoleExpansion
{
	Multipolarity[] poles;
	private Vec3[]             directions; // points on the unit sphere, in the axes of the simulation frame
	private Complex!double[][] kernel;     // [pole index][(2*lambda+1)*point + lambda+mu] weight * Y*
	private double             relative_radius; // radius of the sphere divided by the length scale of the field

	this(Multipolarity[] poles) {
		this.poles = poles;
		int lmax = 1;
		foreach(p;poles) if (p.lambda > lmax) lmax = p.lambda;
		// The part of the field that belongs to lambda is proportional to r^(lambda-1). On a very small sphere it gets lost in the 
		// rounding errors of the complete field (1e-16), and the integration of the amplitudes needs tiny steps. This radius keeps 
		// the relative rounding error below 1e-10. The error from the finite radius is about r^2/(4*lambda+6) (retardation), less than 1e-4 up to lambda=5
		relative_radius = lmax > 3 ? 10.0^^(-6.0/(lmax-1)) : 0.003;
		// This is exact for spherical harmonics up to a degree of 2*lmax+3, so the contribution of 
		// unwanted multipoles to S is suppressed at least by relative_radius^4
		int n_theta = lmax+2, n_phi = 2*lmax+4;
		auto x = new double[n_theta], w = new double[n_theta];
		gauss_legendre(x, w);
		kernel = new Complex!double[][poles.length];
		foreach(i;0..n_theta) foreach(j;0..n_phi) {
			double phi = 2*PI*(j+0.5)/n_phi, s = sqrt(1-x[i]*x[i]);
			directions ~= Vec3([x[i], s*cos(phi), s*sin(phi)]);
			foreach(k,p;poles) foreach(mu;-p.lambda..p.lambda+1)
				kernel[k] ~= Ylm(p.lambda, mu, x[i], phi).conj * cast(double)(w[i]*2*PI/n_phi);
		}
	}

	/// allocate an array for the result: S[index of the pole][lambda+mu]
	Complex!double[][] allocate() const {
		Complex!double[][] S;
		foreach(p;poles) S ~= new Complex!double[2*p.lambda+1];
		return S;
	}

	/+ Calculate S [1/fm^(lambda+1)] at the position of nucleus n.
	 + thomas_angle is the rotation angle (around the normal of the collision plane) of the non-rotating axes of the nucleus
	 +/
	void calculate(CollisionDynamics dyn, int n, ref const RestFrame frame, double thomas_angle, Complex!double[][] S) const {
		foreach(s;S) s[] = complex(0.0,0.0);
		double r = relative_radius*frame.size;
		double ct = cos(thomas_angle), st = sin(thomas_angle);
		foreach(i,d;directions) {
			auto dir = Vec3([ct*d[0]-st*d[1], st*d[0]+ct*d[1], d[2]]);
			Vec3 E, B;
			dyn.field(n, frame, dir*r, E, B);
			double Er = dir*E, Br = dir*B;
			foreach(k,p;poles) {
				size_t N = 2*p.lambda+1;
				double f = -(p.type == 'E' ? Er : Br) / (p.lambda*r^^(p.lambda-1));
				foreach(j;0..N) S[k][j] += kernel[k][N*i+j]*f;
			}
		}
	}
}

unittest { 
	/+ Compare with analytic multipoles of a resting point charge: S(E lambda,mu) = 4*pi*Z/(2*lambda+1) * Y*(r')/r'^(lambda+1)
	 +/
	auto tps = TrajectoryParameters(80,1_000_000_000,36,79,0.3,15);
	auto dyn = simulate("relativistic", tps, 1e-9, 1e6);
	auto poles = [Multipolarity('E',1), Multipolarity('E',2), Multipolarity('E',3), Multipolarity('E',4)];
	auto mult  = MultipoleExpansion(poles);
	auto S     = mult.allocate();
	dyn = simulate("classical", tps, 1e-9, 1e6);
	auto frame = dyn.rest_frame(0, 0.1);
	mult.calculate(dyn, 0, frame, 0, S);
	Vec r = dyn.worldlines[1].at(0.1).x - dyn.worldlines[0].at(0.1).x;
	double R = r.length;
	foreach(k,p;poles) foreach(mu;-p.lambda..p.lambda+1) {
		auto expected = Ylm(p.lambda, mu, r[0]/R, r[1] < 0 ? PI : 0).conj * cast(double)(4*PI*79/(2*p.lambda+1)/R^^(p.lambda+1));
		assert(abs(S[k][p.lambda+mu]-expected) < 1e-6*79/R^^(p.lambda+1));
	}
	/+ High multipolarities need a larger sphere. Otherwise rounding errors make S jump from one time to the next. 
	 + S*R^(lambda+1) is almost constant within a very short time, apart from a smooth linear change
	 +/
	foreach(lambda;[4,5,6]) {
		auto high = MultipoleExpansion([Multipolarity('E',lambda)]);
		Complex!double[3] value;
		foreach(i;0..3) {
			double t = 0.1+1e-6*i;
			auto f = dyn.rest_frame(0, t);
			auto s = high.allocate();
			high.calculate(dyn, 0, f, 0, s);
			value[i] = s[0][2*lambda]*R^^(lambda+1)/79;
			Vec q = dyn.worldlines[1].at(t).x - dyn.worldlines[0].at(t).x;
			auto expected = Ylm(lambda, lambda, q[0]/q.length, q[1] < 0 ? PI : 0).conj * cast(double)(4*PI/(2*lambda+1)*(R/q.length)^^(lambda+1));
			assert(abs(value[i]-expected) < 1e-4);
		}
		assert(abs(value[0]-2*value[1]+value[2]) < 1e-9);
	}
}
