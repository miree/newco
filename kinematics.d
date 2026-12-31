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

/// constants, isotope names, small vectors and Lorentz boosts
module kinematics;

import std.math;

// some constants
enum NatureConstants {
	c    = 299.792458, // speed of light     [fm/zs]
	ahc  = 1.43996442, // alpha*hbar*c(=e^2) [MeV*fm]
	hbar = 0.65821195, // hbar               [MeV*zs]
	hc   = 197.32698,  // hbar*c             [MeV*fm]
	u    = 931.49406,  // atomic mass unit   [MeV/c^2]
	mp   = 938.272013, // proton  mass       [MeV/c^2]
	mn   = 939.565346, // neutron mass       [MeV/c^2]
	me   = 0.51099893, // electron mass      [MeV/c^2]
	muN  = hc/(2*mp),  // nuclear magneton   [e*fm] (Gaussian units, i.e. V = -mu*B)
}

/+ extract mass number (A) and charge number (Z) from the isotope
 + name in the form "208Pb" or "Pb-208"
 +/
void get_AZ(string isotope, out int A, out int Z) {
	static immutable string[] elements = [
		"H",  "He", "Li", "Be", "B",  "C",  "N",  "O",  "F",  "Ne",
		"Na", "Mg", "Al", "Si", "P",  "S",  "Cl", "Ar", "K",  "Ca",
		"Sc", "Ti", "V",  "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn",
		"Ga", "Ge", "As", "Se", "Br", "Kr", "Rb", "Sr", "Y",  "Zr",
		"Nb", "Mo", "Tc", "Ru", "Rh", "Pd", "Ag", "Cd", "In", "Sn",
		"Sb", "Te", "I",  "Xe", "Cs", "Ba", "La", "Ce", "Pr", "Nd",
		"Pm", "Sm", "Eu", "Gd", "Tb", "Dy", "Ho", "Er", "Tm", "Yb",
		"Lu", "Hf", "Ta", "W",  "Re", "Os", "Ir", "Pt", "Au", "Hg",
		"Tl", "Pb", "Bi", "Po", "At", "Rn", "Fr", "Ra", "Ac", "Th",
		"Pa", "U",  "Np", "Pu", "Am", "Cm", "Bk", "Cf", "Es", "Fm",
		"Md", "No", "Lr", "Rf", "Db", "Sg", "Bh", "Hs", "Mt",
		"Ds", "Rg", "Cn", "Nh", "Fl", "Mc", "Lv", "Ts", "Og"
	];
	import std.algorithm, std.range, std.conv, std.ascii;
	string massnumber, element;
	if (isotope.canFind('-')) { // "Pb-208"
		massnumber = isotope.split('-')[1];
		element    = isotope.split('-')[0];
	} else { // "208Pb"
		auto len = isotope.countUntil!(c=>!c.isDigit);
		if (len <= 0) throw new Exception("cannot read isotope name " ~ isotope);
		massnumber = isotope[0..len];
		element    = isotope[len..$];
	}
	if (element.length == 1) element = "" ~ element[0].toUpper;
	else if (element.length == 2) element = "" ~ element[0].toUpper ~ element[1].toLower;
	if (!elements.canFind(element)) throw new Exception("unknown element in " ~ isotope);
	A = massnumber.to!int;
	Z = cast(int)elements.countUntil(element) + 1; // hydrogen is at index 0
	if (A < Z) {
		string message = "mass number is smaller than charge number in " ~ isotope;
		if (A == 1 && element == "N") message ~= ". This was read as nitrogen, a neutron is not possible as projectile or target";
		throw new Exception(message);
	}
}
unittest {
	int A, Z;
	get_AZ("208Pb", A, Z); assert(A == 208 && Z == 82);
	get_AZ("Au-197",A, Z); assert(A == 197 && Z == 79);
	get_AZ("1h",    A, Z); assert(A == 1   && Z == 1);
	get_AZ("14n",   A, Z); assert(A == 14  && Z == 7);
	import std.exception;
	foreach(name;["1n","n-1","20Pb","5Xy","Pb"]) assertThrown(get_AZ(name, A, Z));
}

///   beta = v/c
///   gamma = 1/sqrt(1-(v/c)^2)
Real gamma(Real)(Real beta)
{
	return 1.0/sqrt(1.0-beta*beta);
}
/// velocity v/c of a nucleus with the given kinetic energy per nucleon [MeV/u]
double beta_from_energy(double E) {
	double g = 1 + E/NatureConstants.u;
	return sqrt((g-1)*(g+1))/g;
}
/// kinetic energy per nucleon [MeV/u] from velocity v/c
double energy_from_beta(double beta) {
	double g = gamma(beta);
	return NatureConstants.u * g*g*beta*beta/(g+1); // = (g-1)*u without cancellation
}
unittest {
	assert(isClose(energy_from_beta(beta_from_energy(1e-3)), 1e-3, 1e-9));
	assert(isClose(energy_from_beta(beta_from_energy(1000)), 1000, 1e-12));
}

// dot product of two vectors
Real dot(Real)(const(Real[]) a, const(Real[]) b) 
{
	import std.algorithm;
	Real sum = 0;
	foreach(i;0..min(a.length,b.length)) sum+=a[i]*b[i];
	return sum;
}
unittest {
	assert(dot([1,0],[0,1])==0);
	assert(dot([1,1],[1,1])==2);
	assert(dot([2,2],[2,2])==8);
}

struct Vector(int dim) {
	double[dim] data = 0;
	alias data this;
	this(double[dim] a) { data = a; }
	this(const(double)[] a) { data = a; }
	/// embed a vector of the collision plane into 3D space
	static if (dim == 3) this(Vector!2 a, double z = 0) { data = [a[0],a[1],z]; }
	ref Vector opOpAssign(string op)(double rhs) if (op == "*" || op == "/") {
		mixin("data[] " ~ op ~ "= rhs;");
		return this;
	}
	ref Vector opOpAssign(string op)(in Vector rhs) if (op == "+" || op == "-") {
		mixin("data[] " ~ op ~ "= rhs.data[];");
		return this;
	}
	Vector opBinary(string op)(double rhs) const if (op == "*" || op == "/") { 
		auto result = Vector(data);
		mixin("return result " ~ op ~ "= rhs;"); 
	}
	Vector opBinaryRight(string op)(double lhs) const if (op == "*") { 
		auto result = Vector(data);
		return result *= lhs; 
	}
	Vector opBinary(string op)(in Vector rhs) const if (op == "+" || op == "-") { 
		auto result = Vector(data);
		mixin("return result " ~ op ~ "= rhs;"); 
	}
	double opBinary(string op)(in Vector rhs) const if (op == "*") { 
		double sum = 0;
		foreach(i;0..dim) sum += data[i]*rhs.data[i];
		return sum;
	}
	double length() const { return sqrt(this*this); }
}
alias Vec  = Vector!2; // vector in the collision plane
alias Vec3 = Vector!3; // third component is normal to the collision plane

Vec3 cross(in Vec3 a, in Vec3 b) {
	return Vec3([a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0]]);
}
/// normal component of the cross product of two vectors in the collision plane
double cross(in Vec a, in Vec b) { return a[0]*b[1]-a[1]*b[0]; }

unittest {
	auto v = Vec([1,2]);
	auto w = Vec([2,3]);
	auto x = v+w;
	Vec y = v+2*x;
	assert(y == Vec([7,12]));
	assert(v*w == 8 && w*v == 8);
	v*=2;
	assert(v == Vec([2,4]));
	assert(cross(Vec3([1,0,0]),Vec3([0,1,0])) == Vec3([0,0,1]));
}

/+ velocity b2 (units of c) as seen by an observer moving with b1 (units of c)
 +/
Vec boost_velocity(in Vec b1, in Vec b2) {
	double g  = gamma(b1.length);
	double bb = b1*b2;
	return (b2/g - b1 + b1*(bb*g/(g+1))) / (1-bb);
}
unittest {
	auto v = boost_velocity(Vec([0.5,0]), Vec([0.8,0]));
	assert(isClose(v[0], 0.3/0.6, 1e-12));
	v = boost_velocity(Vec([0.6,0]), Vec([0,0.5]));
	assert(isClose(v[0], -0.6, 1e-12) && isClose(v[1], 0.4, 1e-12));
}

/+ transform electromagnetic fields into a frame moving with beta 
 +/
void boost_fields(in Vec3 beta, double g, ref Vec3 E, ref Vec3 B) {
	double k = g*g/(g+1);
	Vec3 E1 = (E + cross(beta,B))*g - beta*(k*(beta*E));
	Vec3 B1 = (B - cross(beta,E))*g - beta*(k*(beta*B));
	E = E1;
	B = B1;
}
unittest { // E^2-B^2 and E*B are invariant
	auto E = Vec3([1,2,3]), B = Vec3([-1,0.5,2]), b = Vec3([0.3,-0.6,0.2]);
	double i1 = E*E-B*B, i2 = E*B;
	boost_fields(b, gamma(b.length), E, B);
	assert(isClose(E*E-B*B, i1, 1e-12) && isClose(E*B, i2, 1e-12));
}
