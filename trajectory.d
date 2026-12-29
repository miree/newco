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

/// supporting points of a trajectory, interpolation and light cone intersection
module trajectory;

import std.math;
import kinematics;

/+ 5-th order spline connecting two points (x0=x(0) and x1=x(dt)) 
 + with known: [position, velocity, acceleration]
 + the first 3 spline coefficients are identical with first 3 values of x0
 + remaining 3 spline coefficients are stored in the upper array elements x0[3..6]
 + dt contains the powers of dt: dt[0]=dt^0, dt[1]=dt^1, ..., dt[5]=dt^5
 +/
void makespline(ref real[6] x0, const real[3] x1, const real[6] dt) {
	x0[3..6] = [
		 -((-(20*x1[0])+20*x0[0]+ 8*dt[1]*x1[1]+12*dt[1]*x0[1]-  x1[2]*dt[2]+3*x0[2]*dt[2])/(2*dt[3])),
		   (-(30*x1[0])+30*x0[0]+14*dt[1]*x1[1]+16*dt[1]*x0[1]-2*x1[2]*dt[2]+3*x0[2]*dt[2])/(2*dt[4]),
		 -((-(12*x1[0])+12*x0[0]+ 6*dt[1]*x1[1]+ 6*dt[1]*x0[1]-  x1[2]*dt[2]+  x0[2]*dt[2])/(2*dt[5]))
	];
}

/+ interpolate the given spline at time dt 
 +/
real[3] interpolate(ref const real[6] s, real dt) {
	real[3] result = [
		s[0]+(s[1]+(s[2]/2+(  s[3]+(   s[4]+   s[5]*dt)*dt)*dt)*dt)*dt,
		      s[1]+(s[2]  +(3*s[3]+( 4*s[4]+ 5*s[5]*dt)*dt)*dt)*dt,
		            s[2]  +(6*s[3]+(12*s[4]+20*s[5]*dt)*dt)*dt  
	];
	return result;
}
unittest { // a 5th order polynomial has to be reproduced exactly
	real[3] poly(real t) { 
		return [1+t*(2+t*(3+t*(4+t*(5+t*6)))), 2+t*(6+t*(12+t*(20+t*30))), 6+t*(24+t*(60+t*120))]; 
	}
	real h = 0.5;
	real[6] s;
	s[0..3] = poly(0);
	makespline(s, poly(h), [1,h,h^^2,h^^3,h^^4,h^^5]);
	auto a = interpolate(s,0.2), b = poly(0.2);
	foreach(i;0..3) assert(isClose(a[i],b[i],1e-14));
}

/+ An explicitly calculated supporting point
 + of the trajectory. 
 + First 3 elements of the [6] element arrays are: value,1st and 2nd derivative
 + The entirety of the [6] element array are spline coefficients that can be used
 + to interpolate between supporting points.
 +/
struct TrajectorySupportPoint
{
	real    t;        // time in the simulation frame [zs]
	real[6] x;        // x-position [fm], 1st and 2nd derivative, followed by three higher order spline coefficients 
	real[6] y;        // y-position [fm], 1st and 2nd derivative, followed by three higher order spline coefficients 
	real[6] tau;      // eigenzeit  [zs], 1st and 2nd derivative, followed by three higher order spline coefficients 	
}

/// state of motion of a particle at some time
struct State
{
	double t;      // time in the simulation frame [zs]
	Vec    x;      // position     [fm]
	Vec    v;      // velocity     [fm/zs]
	Vec    a;      // acceleration [fm/zs^2]
	double tau;    // proper time  [zs]
	double dtaudt; // = 1/gamma
}

/+ The world-line of a particle, made of all supporting points calculated so far.
 + Outside of the calculated range the particle moves with constant velocity.
 +/
class WorldLine
{
	TrajectorySupportPoint[] points;

	// index of the last segment found by at() and retarded(). Consecutive lookups are almost
	// always close to each other, therefore these are excellent starting points for the search
	private long last_segment, last_cone;

	ulong n_cone, n_newton; // number of light cone lookups and Newton steps therein

	void add(double t, in Vec x, in Vec v, in Vec a, double tau) {
		assert(points.length == 0 || t > points[$-1].t);
		if (v*v >= NatureConstants.c^^2) 
			throw new Exception("particle is faster than light, classical dynamics is not applicable here");
		TrajectorySupportPoint p;
		double dtaudt = sqrt(1-v*v/NatureConstants.c^^2);
		p.t          = t;
		p.x[0..3]   = [x[0], v[0], a[0]];
		p.y[0..3]   = [x[1], v[1], a[1]];
		p.tau[0..3] = [tau, dtaudt, -(v*a)/(NatureConstants.c^^2*dtaudt)];
		points ~= p;
	}

	/+ Find the segment, i.e. the index i of the supporting point with inside(i) && !inside(i+1), 
	 + where inside() is true for all points before, and false for all points after some point.
	 + Result is -1 if inside() is never true and points.length-1 if it is always true.
	 + Starting from a guess, the search interval is doubled until it covers the 
	 + result. If the guess is good this takes only two calls of inside().
	 +/
	private long search(scope bool delegate(long) inside, long guess) {
		long n = points.length, lo, hi, step = 1;
		if (guess < 0)  guess = 0;
		if (guess >= n) guess = n-1;
		if (inside(guess)) {
			lo = guess;
			hi = guess+1;
			while (hi < n && inside(hi)) { lo = hi; hi += step; step *= 2; }
			if (hi > n) hi = n;
		} else {
			hi = guess;
			lo = guess-1;
			while (lo >= 0 && !inside(lo)) { hi = lo; lo -= step; step *= 2; }
			if (lo < -1) lo = -1;
		}
		while (hi-lo > 1) {
			long mid = (lo+hi)/2;
			if (inside(mid)) lo = mid;
			else             hi = mid;
		}
		return lo;
	}

	/// evaluate the segment that starts with supporting point i (as returned by search())
	private State evaluate(long i, real t) {
		if (i < 0 || i+1 >= points.length) { // before the first or after the last point
			auto p = &points[i < 0 ? 0 : $-1];
			real dt = t-p.t;
			return State(t, Vec([p.x[0]+dt*p.x[1], p.y[0]+dt*p.y[1]]), 
			                Vec([p.x[1], p.y[1]]), Vec([0,0]), p.tau[0]+dt*p.tau[1], p.tau[1]);
		}
		auto pa = &points[i];
		if (pa.x[3] is real.init) { // need to calculate spline coefficients
			auto pb = &points[i+1];
			real[6] dt = void; // powers of dt
			dt[0]=1;
			dt[1]=pb.t-pa.t;
			dt[2]=dt[1]*dt[1];
			dt[3]=dt[2]*dt[1];
			dt[4]=dt[2]*dt[2];
			dt[5]=dt[4]*dt[1];
			makespline(pa.x,   pb.x  [0..3], dt);
			makespline(pa.y,   pb.y  [0..3], dt);
			makespline(pa.tau, pb.tau[0..3], dt);
		}
		auto x   = interpolate(pa.x,   t-pa.t);
		auto y   = interpolate(pa.y,   t-pa.t);
		auto tau = interpolate(pa.tau, t-pa.t);
		return State(t, Vec([x[0],y[0]]), Vec([x[1],y[1]]), Vec([x[2],y[2]]), tau[0], tau[1]);
	}

	/// state of the particle at time t
	State at(double t) {
		assert(points.length > 0);
		last_segment = search(i => points[i].t <= t, last_segment);
		return evaluate(last_segment, t);
	}

	/+ Intersection of the world-line with the past light cone of the event (t,x), 
	 + i.e. solve f(t_ret) = c*(t-t_ret) - |x-x(t_ret)| = 0
	 +
	 + Since the particle is slower than light, f is strictly decreasing and there is exactly one 
	 + solution. Supporting points inside the light cone have f>=0. So first the 
	 + segment that crosses the cone is searched, which doesn't need any interpolation. 
	 + Then Newton's method is used inside of that segment.
	 +/
	State retarded(double t, in Vec3 x) {
		assert(points.length > 0);
		enum real c = NatureConstants.c;
		real f(long i) {
			real dx = x[0]-points[i].x[0], dy = x[1]-points[i].y[0];
			return c*(t-points[i].t) - sqrt(dx*dx+dy*dy+x[2]*x[2]);
		}
		long i = last_cone = search(i => f(i) >= 0, last_cone);
		++n_cone;

		bool bounded = i >= 0 && i+1 < points.length;
		real t_min, t_max, t_ret;
		if (bounded) { // linear interpolation gives the starting point
			t_min = points[i].t;
			t_max = points[i+1].t;
			real fa = f(i), fb = f(i+1);
			t_ret = t_min + (t_max-t_min)*fa/(fa-fb);
		} else {
			t_ret = points[i < 0 ? 0 : $-1].t;
		}
		foreach (n; 0..50) {
			++n_newton;
			auto s = evaluate(i, t_ret);
			real dx = x[0]-s.x[0], dy = x[1]-s.x[1];
			real R  = sqrt(dx*dx+dy*dy+x[2]*x[2]);
			real delta = (c*(t-t_ret)-R) / (c-(dx*s.v[0]+dy*s.v[1])/R);
			t_ret += delta;
			if (bounded) t_ret = fmin(fmax(t_ret, t_min), t_max);
			if (fabs(delta)*c < 1e-10*R) break; // convergence is quadratic: the error is now much smaller than that
		}
		return evaluate(i, t_ret);
	}
}
unittest { // light cone intersection for uniform and for oscillating motion
	auto w = new WorldLine;
	double c = NatureConstants.c, v = 0.6*c;
	w.add(0, Vec([0,0]), Vec([v,0]), Vec([0,0]), 0);
	foreach(t; [-5.0, 0.0, 3.0]) { // before and after the first point
		auto s = w.retarded(t, Vec3([10,20,5]));
		assert(isClose((Vec3([10,20,5])-Vec3(s.x)).length, c*(t-s.t), 1e-12));
		assert(isClose(s.x[0], v*s.t, 1e-12));
	}
	w = new WorldLine;
	double om = 10, A = 0.5*c/om;
	foreach(i;0..2000) {
		double t = 0.01*i;
		w.add(t, Vec([A*sin(om*t),0]), Vec([A*om*cos(om*t),0]), Vec([-A*om*om*sin(om*t),0]), t);
	}
	foreach(t; [3.0, 18.0, 4.321, 0.5, 19.9]) {
		auto x = Vec3([30,-10,2]);
		auto s = w.retarded(t, x);
		assert(isClose((x-Vec3(s.x)).length, c*(t-s.t), 1e-12));
		assert(fabs(s.x[0]-A*sin(om*s.t)) < 1e-7);
	}
}

/// simultaneous (in the simulation frame) closest approach of two particles
struct ClosestApproach { double t, distance; }
ClosestApproach closest_approach(WorldLine w1, WorldLine w2) {
	double d(double t) { return (w1.at(t).x-w2.at(t).x).length; }
	size_t k = 0;
	double dmin = double.infinity;
	foreach(i, ref p; w1.points) {
		double di = hypot(cast(double)(p.x[0]-w2.points[i].x[0]), cast(double)(p.y[0]-w2.points[i].y[0]));
		if (di < dmin) { dmin = di; k = i; }
	}
	double ta = w1.points[k > 0 ? k-1 : 0].t;
	double tb = w1.points[k+1 < $ ? k+1 : $-1].t;
	foreach(n; 0..80) {
		double t1 = ta+(tb-ta)/3, t2 = tb-(tb-ta)/3;
		if (d(t1) < d(t2)) tb = t2;
		else               ta = t1;
	}
	double t0 = (ta+tb)/2;
	return ClosestApproach(t0, d(t0));
}
