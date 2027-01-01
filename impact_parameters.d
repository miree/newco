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

/// Spacing of the impact parameters in a scan
module impact_parameters;

import std.math;

/// logarithmic spacing 
double[] logspace(double x1, double x2, int n) {
	double[] result;
	foreach(i;0..n) result ~= n == 1 ? x1 : x1*pow(x2/x1, double(i)/(n-1));
	return result;
}

/+ Impact parameters [fm] for a scan with absorption. Everything changes fast where the nuclei touch, within about 1 fm, and 
 + slowly at large b. The points have equal steps in
 +
 +    u(b) = (1+k)*log(b) - k*log(b+s),    b*du/db = 1 + k*s/(b+s)
 +
 +  - b much larger than k*s = 100 fm: logarithmic
 +  - in between: du ~ db/b^2, these are roughly equal steps of the scattering angle
 +  - b smaller than s = 20 fm: logarithmic again, but up to k+1 times closer. Equal steps of the angle would put almost all points 
 +    at the beginning, if the scan starts at very small b
 +/
double[] absorption_spacing(double b1, double b2, int n) {
	enum double k = 5, s = 20;
	double u(double x) { return (1+k)*x - k*log(exp(x)+s); } // x = log(b)
	double x = log(b1), u1 = u(x), u2 = u(log(b2));
	double[] result;
	foreach(i;0..n) {
		double target = u1 + (u2-u1)*i/(n-1);
		foreach(iteration;0..100) { // Newton. The slope of u(x) is between 1 and k+1 and decreases, so this converges from below
			double dx = (target-u(x))/(1+k*s/(exp(x)+s));
			x += dx;
			if (fabs(dx) < 1e-13) break;
		}
		result ~= exp(x);
	}
	result[0]   = b1;
	result[$-1] = b2;
	return result;
}

/// d(log(b))/di for points b[i] with any smooth spacing (4th order differences, exact for logarithmic spacing)
double[] log_steps(const double[] b) {
	size_t n = b.length;
	assert(n >= 5);
	auto result = new double[n];
	foreach(i;2..n-2) result[i] = (8*log(b[i+1]/b[i-1]) - log(b[i+2]/b[i-2]))/12;
	// 0 and 1 points from the end. The sum of the weights is 0, so they can be applied to log(b/b_end)
	static immutable double[5][2] weights = [[-25,48,-36,16,-3], [-3,-10,18,-6,1]];
	foreach(i;0..2) {
		double first = 0, last = 0;
		foreach(j;0..5) {
			first += weights[i][j]/12*log(b[j]/b[0]);
			last  -= weights[i][j]/12*log(b[n-1-j]/b[n-1]);
		}
		result[i]     = first;
		result[n-1-i] = last;
	}
	return result;
}

unittest {
	foreach(range;[[8.0,1200.0],[0.01,30.0],[200.0,300.0],[1e-3,1e5]]) foreach(n;[6,50,400]) {
		auto b = absorption_spacing(range[0], range[1], n);
		assert(b.length == n && b[0] == range[0] && b[$-1] == range[1]);
		double u(double b) { return 6*log(b) - 5*log(b+20); }
		foreach(i;1..n) assert(b[i] > b[i-1] && isClose(u(b[i])-u(b[i-1]), (u(range[1])-u(range[0]))/(n-1), 1e-8));
	}
	// closer where nuclei touch, but never much farther apart at large b
	auto b = absorption_spacing(8, 1200, 100), l = logspace(8, 1200, 100);
	size_t near(double[] x) { size_t i = 0; while (x[i+1] < 14) ++i; return i; }
	assert(b[near(b)+1]-b[near(b)] < 0.6*(l[near(l)+1]-l[near(l)]));
	assert(b[$-1]-b[$-2] < 2.5*(l[$-1]-l[$-2]));
}
unittest { // steps
	foreach(x;log_steps(logspace(3, 700, 40))) assert(isClose(x, log(700.0/3)/39, 1e-12));
	auto b = absorption_spacing(8, 1200, 100);
	double du = (6*log(1200.0/8) - 5*log(1220.0/28))/99;
	foreach(i,x;log_steps(b)) assert(isClose(x, du/(1+100/(b[i]+20)), 1e-5));
}
