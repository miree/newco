# The physics of newco: Coulomb excitation from the ground up

Two nuclei fly past each other without touching. Still, one of them can be excited afterwards, because it was
shaken by the electromagnetic field of the other one. This is Coulomb excitation. The interaction is known exactly, so 
the measured excitation probability tells us something about the nucleus and not about the force. This text explains how 
newco calculates it, from the motion of the nuclei to the direction of the gamma rays.

**How to read this text.** Each section starts with the ideas, in words and pictures. The maths follows in a part
called *In formulas*. You can skip all of these parts and still follow the story.

One example is used everywhere: a <sup>80</sup>Kr beam on a <sup>197</sup>Au target, in most cases at 156 MeV/u, which 
is 52% of the speed of light. The 2<sup>+</sup> state of <sup>80</sup>Kr at 0.617 MeV is excited (reduced E2 matrix 
element 61.8 e fm²). 

1. [The story in four pictures](#1-the-story-in-four-pictures)
2. [How the nuclei move](#2-how-the-nuclei-move)
3. [What the nucleus feels](#3-what-the-nucleus-feels)
4. [Electric and magnetic multipoles](#4-electric-and-magnetic-multipoles)
5. [How the nucleus gets excited](#5-how-the-nucleus-gets-excited)
6. [From probabilities to cross sections](#6-from-probabilities-to-cross-sections)
7. [Angular distribution of the gamma rays](#7-angular-distribution-of-the-gamma-rays)
8. [How far can the results be trusted?](#8-how-far-can-the-results-be-trusted)
9. [References](#9-references)


## 1. The story in four pictures

![Four steps from the collision to the gamma ray](figures/overview.png)

1. **The nuclei fly past each other.** Both are positively charged, so they repel each other and are deflected a bit. 
   The distance by which they would miss each other without this repulsion is called *impact parameter* b.
2. **The field deforms the nucleus.** The side of the nucleus that is closer to the partner is pushed more than the other 
   side. This difference squeezes the nucleus. It is over after about 10<sup>-22</sup> s.
3. **The nucleus remains excited and aligned.** The squeeze has a direction. The nucleus remembers it: its spin prefers certain
   orientations relative to the beam.
4. **A gamma ray is emitted.** This happens some 10<sup>-11</sup> s later, when the partner is long gone. Because of the alignment, 
   the gamma rays are not distributed equally over all directions.

Motion and field are treated classically, the nucleus and its states with quantum mechanics. This mixture is called *semiclassical*. 
It works if the wavelength of the relative motion is tiny compared to the distance of the nuclei, 
and if the excitation energy is small compared to the beam energy. For heavy ions both is true.

#### In formulas

The Sommerfeld parameter compares the size of the trajectory with the wavelength. Classical trajectories are 
justified if it is much larger than one:

$$ \eta = \frac{Z_p Z_t e^2}{\hbar v} \gg 1 $$

In the example it is 40 at 156 MeV/u, and 200 at 5 MeV/u. In this text (and in newco) $e^2 = \alpha\hbar c = 1.44$ MeV fm, lengths 
are in fm, times in zs (10<sup>-21</sup> s), energies in MeV, and electric and magnetic fields have the same unit (Gauss system).


## 2. How the nuclei move

There are two well known approximations:

* **Slow beams: Rutherford scattering.** At a few MeV/u, Newton's mechanics with the Coulomb force is enough. The trajectory is a 
  hyperbola.
* **Fast beams: a straight line.** At many hundred MeV/u there is no time for a deflection. One simply assumes that the 
  projectile moves on a straight line and the target stays where it is. 

Many experiments are in between, where neither is really good. Newco can use both approximations, but it can also do it without
any of them: it moves both nuclei step by step, each in the field of the other one, following the rules of special relativity.

![Scattering angle in the approximations compared to newco](figures/scattering_angle.png)

*Error of the scattering angle if one of the two approximations is used. The classical result is 5% wrong at 50 MeV/u and 14% at 170 MeV/u. 
The straight line is 7% wrong at 50 MeV/u and 2% at 170 MeV/u.*

**The field is late.** Nothing travels faster than light, not even the news about where a charge is. At any moment, a nucleus feels 
the field that its partner has sent out some time ago, from the position where it was at that time. This is the *retarded* position. 

![Retarded position of the target](figures/retardation.png)

*The collision in the center of mass system at 156 MeV/u and b = 15 fm, drawn to scale. The information about the target that 
arrives at the projectile now was sent from the open circle. In the meantime the target has moved on.*

One could think that the force then points away from the old position. This is not the case. The field also
contains the information about the *velocity* at that time, and it points away from the place where the partner would be now if it had kept its velocity. 
The field only "is wrong" about changes of the velocity that happened in the meantime.

For the program, this means that it has to remember the complete path of both nuclei. In each step it 
searches the point in the history of the partner from which light arrives just now. 

**The nuclear force** is not included by default. With the option `--nuclear-force`, nuclei that touch each other are pulled together as well. This is only important for the 
closest collisions, see section 6.

**The option `--mode`** selects the model: `classical` (Coulomb force only), `magnetic` (with the magnetic force between the moving charges, but 
without retardation), `relativistic` (everything described here), `straightline`.

#### In formulas

*Approximations.* Half the distance of closest approach in a head-on collision, and the scattering angle of Rutherford scattering in the center of mass system, are

$$ a = \frac{Z_p Z_t e^2}{\mu v^2} , \qquad \tan\frac{\theta_\mathrm{cm}}{2} = \frac{a}{b} $$

with the reduced mass $\mu$. For the straight line, one can take into account that the nuclei push each other away a bit, by using a larger impact parameter [2]:

$$ b' = b + \frac{\pi}{2}\frac{a}{\gamma} , \qquad \gamma = \frac{1}{\sqrt{1-v^2/c^2}} $$

In the example a = 0.29 fm at 156 MeV/u, and 7.3 fm at 5 MeV/u.

*Equation of motion.* A particle with charge $q$, mass $m$ and velocity $\vec\beta = \vec v/c$ follows

$$ \frac{d\vec v}{dt} = \frac{q}{m\gamma}\left( \vec E + \vec\beta\times\vec B - \vec\beta(\vec\beta\cdot\vec E) \right) , \qquad \frac{d\tau}{dt} = \frac{1}{\gamma} $$

The first two terms are the electric and the magnetic force. The last one makes sure that nothing gets faster than light. $\tau$ is the 
time shown by a clock that travels with the nucleus (*proper time*). It is needed later.

*Fields.* With the vector $\vec R = R\vec n$ from the retarded position of the partner (charge $q$) to the point of interest, and all quantities of 
the partner taken at the retarded time, the fields are (Liénard and Wiechert, see [5])

$$ \vec E = \frac{q(\vec n-\vec\beta)}{\gamma^2(1-\vec n\cdot\vec\beta)^3R^2} + \frac{q}{c}\frac{\vec n\times\left((\vec n-\vec\beta)\times\dot{\vec\beta}\right)}{(1-\vec n\cdot\vec\beta)^3R} , \qquad \vec B = \vec n\times\vec E $$

The first term is the field of a charge with constant velocity. The second one is the radiation of an accelerated charge. The retarded time is the solution of

$$ c(t-t_\mathrm{ret}) = \left| \vec r(t) - \vec r_\mathrm{partner}(t_\mathrm{ret}) \right| $$

*Nuclear force.* With `--nuclear-force` the attraction $V(r)$, the real part of the optical potential, adds a force to the electromagnetic one:

$$ \frac{d\vec p_1}{dt} = -\frac{d\vec p_2}{dt} = -\frac{dV}{dr}\ \frac{\vec r_1-\vec r_2}{r} , \qquad \frac{d\vec v}{dt} = \frac{1}{m\gamma}\left( \vec F - \vec\beta(\vec\beta\cdot\vec F) \right) $$

There is no retardation here. The nuclear force acts between the surfaces that touch each other, so there is no long way to travel. Taking the retarded position of the center would be wrong. 
But "the distance at the same time" depends on the observer. The potential is defined in the center of mass system, so this is where the force is calculated.

Newco stores position, velocity and acceleration of each step and interpolates with polynomials of fifth order. The search 
starts at the previous result, and the exact time is found with Newton's method. The step size is limited, such that the retarded 
position is always inside of the known history. The simulation has to start far away, where the unknown past of the nuclei doesn't matter.


## 3. What the nucleus feels

Now we change the point of view and travel with the nucleus that will be excited. From here, the partner flies past at high speed. Two things are 
different compared to a charge at rest:

* **The field is contracted.** Field lines of a fast charge are concentrated perpendicular to its motion. The field is stronger when 
  the partner passes, but it lasts for a shorter time.
* **There is a magnetic field.** A moving charge is an electric current, and a current has a magnetic field. It is weaker than the electric field by the
  factor v/c. At 156 MeV/u this is already half of it.

![Field of a moving charge and field pulse](figures/field.png)

*Left: field lines of a charge at rest and in fast motion. Right: field at the position of the Kr nucleus (straight line approximation). Positive values 
of the component along the beam point in the direction in which the partner moves.*

The numbers are extreme. The electric field reaches 5.6·10<sup>20</sup> V/m, the magnetic field 10<sup>12</sup> Tesla. The pulse 
lasts for about 0.1 zs, or 10<sup>-22</sup> s.

The travelling nucleus isn't a perfect observer, because it is accelerated. Newco takes two consequences into account. The axes of the nucleus slowly
rotate relative to the laboratory (*Thomas precession*). And in an accelerated system, clocks at the front run a bit faster than 
clocks at the back. This sounds like a joke in view of the tiny effect, but it changes the shape of the strong field a little, 
and this small change looks exactly like the squeezing that causes the excitation.

Each effect alone would be noticeable for very fast beams. But they have opposite signs and nearly cancel. This is how much 
the probability to excite the 2<sup>+</sup> state changes if they are left out (<sup>80</sup>Kr on <sup>197</sup>Au, b = 15 fm):

| Energy | without the clocks | without the precession | without both |
|---|---|---|---|
| 156 MeV/u | +0.24% | -0.23% | +0.01% |
| 1 GeV/u | +0.44% | -0.37% | +0.07% |
| 10 GeV/u | +2.5% | -2.3% | +0.13% |

So one could as well ignore both, but not only one of them. There is still a good reason to include them. Without the precession, a simulation 
in the laboratory system and one in the center of mass system give slightly different results (0.07% at 156 MeV/u, 0.4% at 10 GeV/u). 
Nature doesn't care about our choice of the system, so a correct calculation must not depend on it.

#### In formulas

For a partner with charge $Ze$ that moves with constant velocity $v$ at the distance $b$, the nucleus feels at its proper time $\tau$

$$ E_\perp = \frac{Ze\gamma b}{\left(b^2+\gamma^2v^2\tau^2\right)^{3/2}} , \qquad E_\parallel = -\frac{Ze\gamma v\tau}{\left(b^2+\gamma^2v^2\tau^2\right)^{3/2}} , \qquad B = \frac{v}{c}E_\perp $$

The pulse has the height $\gamma Ze/b^2$ and the duration $b/(\gamma v)$.

In the full calculation the fields of section 2 are transformed into the rest frame of the nucleus, which has the velocity $c\vec\beta$ at this moment:

$$ \vec E' = \gamma(\vec E+\vec\beta\times\vec B) - \frac{\gamma^2}{\gamma+1}\vec\beta(\vec\beta\cdot\vec E) , \qquad \vec B' = \gamma(\vec B-\vec\beta\times\vec E) - \frac{\gamma^2}{\gamma+1}\vec\beta(\vec\beta\cdot\vec B) $$

The next section needs the fields not only in the center, but also at points $\vec r$ close to it. "At the same time" has to mean the same time *for the nucleus*. 
Such a point belongs to a different time and position in the simulation:

$$ \Delta t = \frac{\gamma}{c}\vec\beta\cdot\vec r , \qquad \Delta\vec x = \vec r + \frac{\gamma^2}{\gamma+1}\vec\beta(\vec\beta\cdot\vec r) $$

Finally the electric field is multiplied by $1+\vec g\cdot\vec r/c^2$, where $\vec g$ is the acceleration that the nucleus feels. This is the effect of the clocks.


## 4. Electric and magnetic multipoles

The field at the position of the nucleus is complicated, and the nucleus is complicated, too. Fortunately, the nucleus is small compared to the distance of the partner. 
So one can sort the field by its shape and keep only the simplest shapes. These are the *multipoles*.

### Electric excitation

![Dipole, quadrupole and octupole part of the electric field](figures/multipoles.png)

* **Dipole (E1): push.** The force is the same everywhere and the nucleus moves as a whole. This is the scattering that we already know. To excite the nucleus, protons 
  and neutrons have to move against each other. It takes a lot of energy, more than 10 MeV for most of the E1 strength.
* **Quadrupole (E2): squeeze and stretch.** The side close to the partner is pushed more. Seen from the center, the nucleus is squeezed along the line to the partner 
  and stretched in the other directions. It is like the tides caused by the moon, with the opposite sign, because charges repel and masses attract. The 
  nucleus starts to vibrate or to rotate. This is the most important case for low-lying states.
* **Octupole (E3): pear shape.** The next correction. Each step to a higher multipole makes the effect weaker by the ratio of nuclear radius and distance.

**How to measure the shape of a field?** Imagine a small sphere around the center of the nucleus. At each point of it, look only at the 
component of the electric field that points outwards or inwards. This is the color in the picture. The dipole is out on one side and in on the other side. The 
quadrupole is in, out, in, out. To get the strength of one shape, multiply the color on the sphere with the ideal pattern of this shape, 
and add up everything. All other shapes cancel. This is what newco does at every moment of the collision.

### Magnetic excitation

![Magnetic excitation](figures/magnetic.png)

*Left: a passing charge produces a magnetic field at the position of the nucleus. Right: probability of an electric and a magnetic excitation. The matrix elements are typical, but
not those of a real nucleus.*

Protons that orbit in the nucleus are small loops of current, and protons and neutrons themselves are small magnets. 
So the magnetic field acts on the nucleus as well:

* **Magnetic dipole (M1).** The field tries to turn the magnets. Orbital motion and spins of protons and neutrons react differently. Therefore not only the whole nucleus turns, but 
  its inner structure changes. Typically, a spin flips.
* **Magnetic quadrupole (M2) and higher.** This is the effect of a magnetic field that is different on both sides of the nucleus.

The recipe is the same as before: **use the same small sphere, and look at the outward component of the magnetic field** instead of the electric field. Nothing 
else changes. This is why newco can treat both on the same footing. How the currents in the nucleus react to the field is described by one measured or calculated number, the matrix element.

The energy dependence is different, however, as shown on the right hand side. For slow beams there is almost no magnetic field and M1 excitation is negligible. For
faster beams, the field grows with v while the duration decreases with 1/v. So the total magnetic kick becomes constant. The electric field doesn't grow like this and its effect decreases. 
The ratio of the E2 and M1 probability is 46000 at 5 MeV/u, about 470 at 156 MeV/u, and 120 at 5 GeV/u. M1 excitation remains 
a small effect in most cases, but it can matter if there is no strong E2 transition.

### Why the potential is not enough

One could think that it is simpler to use the electric potential on the sphere instead of the outward electric field. For slow 
collisions both is the same. For fast ones it is not, because a changing magnetic field creates an electric field as well (induction), and the 
electric potential doesn't know about it. The fields themselves always give the complete answer.

The difference is not small. For a straight line at 1 GeV/u, the usual electric potential of a moving charge gives probabilities that are too large by a factor of 2.6 for the M = ±1 substates of the 2<sup>+</sup> state, and by a factor of 10 for M = 0 (the substates are explained in the next section). 
In the sum of all substates this is hardly visible, because these are rarely populated. So the error is easily overlooked.

#### In formulas

The energy of the nucleus in the external field is a sum over all shapes. Each term is a property of the field ($S$) times a property of the nucleus ($M$):

$$ V(\tau) = e^2\sum_{\lambda\mu} \left( S_{E\lambda\mu}(\tau) M_{E\lambda\mu} + S_{M\lambda\mu}(\tau) M_{M\lambda\mu} \right) $$

$\lambda$ is the multipolarity: 1 for dipole, 2 for quadrupole and so on. $\mu = -\lambda\ldots\lambda$ describes the orientation. The sphere has the radius $r$ and $\hat r$ points outwards. The field is described by

$$ S_{E\lambda\mu} = -\frac{1}{\lambda r^{\lambda-1}} \oint Y_{\lambda\mu}^{\ast}(\hat r)\ \hat r\cdot\vec E(\vec r)\ d\Omega , \qquad S_{M\lambda\mu} = -\frac{1}{\lambda r^{\lambda-1}} \oint Y_{\lambda\mu}^{\ast}(\hat r)\ \hat r\cdot\vec B(\vec r)\ d\Omega $$

and the nucleus, with its charge density $\rho$ and current density $\vec j$ in units of e, by the multipole moments (see [2])

$$ M_{E\lambda\mu} = \int \rho\ r^\lambda Y_{\lambda\mu}\ d^3r , \qquad M_{M\lambda\mu} = \frac{-i}{c(\lambda+1)} \int \vec j\cdot\vec L\left(r^\lambda Y_{\lambda\mu}\right) d^3r , \qquad \vec L = -i\vec r\times\nabla $$

*A quick check:* in a homogeneous field only $\lambda=1$ remains, and the sum becomes $-\vec p\cdot\vec E - \vec\mu\cdot\vec B$, the well known energy of an electric and a magnetic dipole moment.

*Where does this come from?* The electric field is $\vec E = -\nabla\phi - \partial\vec A/\partial(ct)$. How it is split into both parts is a matter of convention (*gauge*). One 
can choose potentials with $\hat r\cdot\vec A = 0$ (Poincaré gauge). Then the outward electric field comes from $\phi$ alone:

$$ \phi(\vec r) = -\int_0^1 \vec r\cdot\vec E(s\vec r)\ ds $$

A field that increases like $r^{\lambda-1}$ gives the factor $1/\lambda$ and the formula above. Since it contains only fields, the result doesn't depend on any gauge. The 
most common choice (Lorenz gauge, the potentials of Liénard and Wiechert) does not have this property. There, $\vec A$ contributes to the outward electric field and must not be forgotten.

*Why does this look different in textbooks?* The book of Alder and Winther [1], for example, gives for slow collisions

$$ S_{E\lambda\mu}(t) = \frac{Y_{\lambda\mu}(\theta,\varphi)}{r^{\lambda+1}} , \qquad S_{M\lambda\mu}(t) = \frac{i}{\lambda r^{\lambda+1}}\ \frac{\dot{\vec r}\cdot\vec L}{c}\ Y_{\lambda\mu}(\theta,\varphi) $$

Here $r, \theta, \varphi$ is not a point on the small sphere, but the position of the *collision partner* at the time $t$. These two formulas look very different, and the magnetic one is complicated: it contains the velocity $\dot{\vec r}$ of the partner and, 
in $\vec L$, a vector product. But they are the same as the two formulas above. The difference is that the fields have already been inserted. For a slow point charge $Ze$ at the position $\vec r_p$ with velocity $\vec v$ these are

$$ \vec E(\vec r) = Ze\frac{\vec r-\vec r_p}{|\vec r-\vec r_p|^3} , \qquad \vec B = \frac{\vec v}{c}\times\vec E $$

If they are used in the integrals over the sphere, one gets exactly the formulas of the book, apart from conventions: the book has the factor $4\pi Z/(2\lambda+1)$ outside of $S$, and uses $Y$ instead of $Y^{\ast}$ with a corresponding sign in the sum over $\mu$. 
So the vector product is nothing special about magnetic excitation. It is the one that is needed to calculate the magnetic field of a moving charge.

This is why things are simpler if the fields are known. The question "what does the partner produce?" is separated from the question "what does the nucleus feel?". The first one is answered by the trajectories and the fields of sections 2 and 3, once for all multipoles. For the 
second one it doesn't matter anymore where the fields come from, and electric and magnetic fields are treated in the same way. There is also a more important advantage: the formulas of the book are valid only for slow collisions, because of the simple fields that they contain. The 
integrals over the sphere are also valid with retardation and at any velocity.

*What about the nucleus?* There is a second vector product, in the magnetic multipole moment $M_{M\lambda\mu}$. It appears because a current feels a magnetic field differently than a charge feels an electric field. The sources of the external field are far away. As long as the field changes slowly across the nucleus, both fields can be written with a potential:

$$ \vec E = -\nabla\phi - \frac{\partial\vec A}{\partial(ct)} , \quad \phi = \sum_{\lambda\mu} S_{E\lambda\mu}\ r^\lambda Y_{\lambda\mu} , \qquad\qquad \vec B = -\nabla\chi , \quad \chi = \sum_{\lambda\mu} S_{M\lambda\mu}\ r^\lambda Y_{\lambda\mu} $$

The induced part of $\vec E$ has no outward component, because $\hat r\cdot\vec A = 0$. So the outward component of both fields is $-\lambda r^{\lambda-1}S Y$ for each multipole, and the same integral gives $S$. Charges feel $\phi$ directly. The energy of the currents is $-\frac{1}{c}\int\vec j\cdot\vec A\ d^3r$, with 
the vector potential

$$ \vec A = -\frac{\vec r\times\vec B}{\lambda+1} = \frac{i}{\lambda+1}\ \vec L\ \chi $$

for each multipole. Inserting this gives exactly the magnetic multipole moment from above. This integral never has to be calculated, because in practice it is part of the reduced matrix element.

*The points on the sphere.* On a computer, the integral becomes a sum over a few points. They are placed on rings around the beam axis, like circles of latitude on a globe:

![Points on the sphere](figures/sphere_points.png)

*The 32 points for E2. The numbers are the angles of the rings relative to the beam. The area of the points is proportional to their weight. Open points are on the back side.*

* There are $N_\theta = \lambda_\mathrm{max}+2$ rings, where $\lambda_\mathrm{max}$ is the highest multipolarity in the calculation. Their positions $x_i = \cos\theta_i$ and weights $w_i$ are those of the Gauss-Legendre integration: $x_i$ are the zeros of the Legendre polynomial $P_{N_\theta}$, and

$$ w_i = \frac{2}{(1-x_i^2)\left(P'_{N_\theta}(x_i)\right)^2} $$

* On each ring there are $N_\varphi = 2\lambda_\mathrm{max}+4$ points with equal distances and equal weights, at $\varphi_j = 2\pi(j+\frac{1}{2})/N_\varphi$ with $j = 0,1,\ldots,N_\varphi-1$.

The integral over any function $f$ on the sphere is then

$$ \oint f\ d\Omega \approx \sum_{i=1}^{N_\theta}\sum_{j=0}^{N_\varphi-1} w_i\frac{2\pi}{N_\varphi}\ f(\theta_i,\varphi_j) $$

For E2 or M2 this means 4 rings with 8 points each:

| Ring | $\theta_i$ | $\cos\theta_i$ | $w_i$ |
|---|---|---|---|
| 1 | 30.6° | 0.8611 | 0.3479 |
| 2 | 70.1° | 0.3400 | 0.6521 |
| 3 | 109.9° | -0.3400 | 0.6521 |
| 4 | 149.4° | -0.8611 | 0.3479 |

With so few points one would expect a rough approximation. But the sum is exact for all spherical harmonics up to the degree $2\lambda_\mathrm{max}+3$, which is 7 for E2. Since $f$ is the product of $Y_{2\mu}^{\ast}$ and the field, all multipoles of the field up to $\lambda=5$ are 
separated exactly. The first one that can disturb the result is $\lambda=6$. Its field is smaller by the fourth power of the radius of the sphere. Newco uses a radius of 0.3% of the distance scale of the field, so this error is of the order of 10<sup>-10</sup>.

*Units.* The radius of the small sphere has nothing to do with the size of the nucleus, which is part of $M$. Magnetic matrix elements are given in units of $\mu_N\mathrm{fm}^{\lambda-1}$, with $\mu_N = 0.105$ e fm. 
This small number is one reason why magnetic excitation is weak.


## 5. How the nucleus gets excited

**It is a matter of time.** Consider a swing. If it is pushed slowly and released slowly, it follows and is at rest again in the end. A short kick makes it oscillate. A nucleus 
behaves in the same way. Its "period" is given by the excitation energy: 6.7 zs for 0.617 MeV. The collision at 156 MeV/u takes only 0.1 zs, so this is a real kick. For a 
state at 25 MeV the period is 0.17 zs. The nucleus begins to follow the slow push, and a part of the excitation vanishes before the partner is gone.

![Excitation during the collision and as function of the level energy](figures/time_evolution.png)

*Left: probability of the 2<sup>+</sup> state while the partner flies by, for the real excitation energy and an artificial one (simple first order calculation on a straight line). 
Right: excitation probability after the collision for different excitation energies (newco).*

This is why Coulomb excitation at low beam energies reaches only states of a few MeV, while fast beams can excite states at 10 MeV and more. 

**Many ways to the final state.** A quantum state with spin I consists of 2I+1 substates, which differ in the orientation of the spin. The number M is the 
projection of the spin on the beam axis. During the collision, amplitude flows between all substates of all levels, back and forth. 
Newco follows all of them at the same time. This is called *coupled channels* calculation. It includes excitation in several steps, for example 
0<sup>+</sup> → 2<sup>+</sup> → 4<sup>+</sup>. In our example with b = 20 fm, the 4<sup>+</sup> state gets 6.7% of the probability of the 2<sup>+</sup> state at 5 MeV/u, but only 1.3% at 50 MeV/u and 0.5% at 156 MeV/u. For 
fast beams one step is usually enough.

**The nucleus gets aligned.** Not all substates are populated equally. In a fast collision the kicks along the beam cancel: first the nucleus is pushed forward, then backward. 
What remains is a squeeze and a stretch in the plane perpendicular to the beam. Exactly this shape belongs to M = ±2:

![Population of the substates](figures/substates.png)

*Top: probability of the 2<sup>+</sup> state (black) and of each of its substates (colors) from slow to fast beams. For slow collisions all substates are populated. For fast ones almost everything goes to M = ±2. 
Bottom: difference of the two established methods to newco, for the sum of all substates.*

**Newco connects two established methods.** The figure compares it with both of them, also at energies where they are not valid any more:

* **Slow beams, circles: the method of COULEX and GOSIA.** The nuclei move on analytic Rutherford trajectories, the field is the Coulomb field of a point charge, and the coupled channels equations are solved. Everything is non-relativistic, including 
  the relation between beam energy and velocity. Up to 4 MeV/u this agrees with newco within 0.15%. Then relativity becomes visible: the probability is too low by 1% at 12 MeV/u, 7% at 50 MeV/u, 24% at 200 MeV/u and 46% at 500 MeV/u. The main reason is the velocity, which is too high if it is calculated without relativity.
* **Fast beams, dashed: the analytic formula of Winther and Alder.** The projectile moves on a straight line, and the excitation is calculated in first order. This agrees with newco within 1% above 500 MeV/u. For slower beams 
  the approximation gets worse, mainly because the repulsion slows the nuclei down when they come close. The difference is 4% at 130 MeV/u, 10% at 50 MeV/u and 47% at 5 MeV/u.

In between, neither of them is precise: from 20 to 100 MeV/u both are wrong by at least 2%, and at 50 MeV/u by 7% and 10%. Here the full calculation is needed.

At high energies there is a large relative difference for M = 0. It vanishes if newco is
forced to use a straight line and the matrix element is small. So it is mainly caused by the curvature of the trajectory. In practice it doesn't matter, because the probability is so small.

*Remarks.* The circles are calculated by an independent program (in `make_figures.py`), not by COULEX or GOSIA themselves. These also take into account 
approximately that the projectile loses the excitation energy (*symmetrization*), which is missing here and in newco. An estimate of this effect for the example is 12% at 1 MeV/u, 2% at 2 MeV/u and 0.4% at 5 MeV/u. 
The option `--mode classical` of newco is almost the same calculation, but it uses the correct relativistic velocity.

### The giant dipole resonance

Every nucleus can do something else than rotate or change its shape: all protons can swing against all neutrons. This is the *giant dipole resonance* (GDR). For <sup>80</sup>Kr its 
energy is about 17 MeV. The electric field pulls only at the protons, so it always acts on this motion, too. The option `--gdr` takes this into account. There are two consequences for the 2<sup>+</sup> state:

* **Loss.** In a fast and close collision the kick is short enough to really excite the GDR. Such a nucleus usually emits a neutron and is not seen any more in the 2<sup>+</sup> state. In our example this 
  happens with 9% probability at b = 13 fm, but only 0.2% at 25 fm.
* **Polarization.** Even if the nucleus has no 17 MeV in the end, its protons and neutrons are pulled apart a bit during the collision. A deformed nucleus is polarized more easily along 
  its long axis, so the field turns this axis towards the partner. The quadrupole force does the opposite, it pushes the positive tips away. The polarization cancels a part of the 
  excitation. In quantum mechanics this is the interference of 0<sup>+</sup> → 2<sup>+</sup> with 0<sup>+</sup> → GDR → 2<sup>+</sup>. An oblate nucleus shows the same reduction, because both forces change their sign.

The probability of the 2<sup>+</sup> state at 156 MeV/u is reduced by 20% at b = 13 fm, 13% at 16 fm and 6% at 25 fm. The cross section (with absorption) gets 11% smaller: about 4% by loss and 7% by polarization.

The programs for low energies (COULEX, GOSIA, CLX) contain the polarization, too, as a small correction of the quadrupole force. This is possible if the collision is much slower than the oscillation of the GDR. 
At 4 MeV/u newco gives the same reduction of 3%. Fast collisions are not slow compared to the GDR, so the states of the GDR have to be part of the coupled channels calculation.

*How certain is this?* Energy and strength of the GDR are well known. How much its energy depends on the direction is taken from the deformation of the nucleus, which itself 
follows from the E2 matrix elements. This works well for strongly deformed nuclei. For others it is an assumption, and `--gdr-coupling` shows how important it is. The width of the GDR (some MeV) is neglected.

#### In formulas

The amplitudes $a_n$ of all substates $n$ change with the proper time $\tau$ of the nucleus like

$$ i\hbar\frac{da_n}{d\tau} = \sum_m \langle n|V(\tau)|m\rangle\ e^{i(E_n-E_m)\tau/\hbar}\ a_m $$

The matrix elements of $V$ contain the field coefficients $S$ of section 4 and the matrix elements of the nucleus. The orientation can be separated from the nuclear 
structure (Wigner-Eckart theorem), such that one number per transition is sufficient. This number is the *reduced matrix element*:

$$ \langle I_1M_1|M_{\lambda\mu}|I_2M_2\rangle = (-1)^{I_1-M_1} \begin{pmatrix} I_1 & \lambda & I_2 \cr -M_1 & \mu & M_2 \end{pmatrix} \langle I_1\Vert M_\lambda\Vert I_2\rangle , \qquad B(\lambda; I_1\to I_2) = \frac{\langle I_1\Vert M_\lambda\Vert I_2\rangle^2}{2I_1+1} $$

In the beginning all orientations of the ground state are equally likely. The calculation is done for each of them, and the probability for the final state is the average:

$$ P_f = \frac{1}{2I_0+1}\sum_{M_0}\sum_{M_f} |a_{M_0\to M_f}|^2 $$

If the excitation is weak, one can set $a_m$ to its initial value on the right hand side (*first order*). The amplitude is then the part of the field pulse that oscillates 
with the frequency of the transition:

$$ a_f = \frac{1}{i\hbar}\int_{-\infty}^{\infty} \langle f|V(\tau)|0\rangle\ e^{i\omega\tau}\ d\tau , \qquad \omega = \frac{E_f-E_0}{\hbar} $$

It is small if the pulse is long compared to the oscillation. The *adiabaticity parameter* compares both times:

$$ \xi = \frac{\omega b}{\gamma v} $$

For $\xi \gg 1$ the probability decreases exponentially. In the example $\xi = 0.08$ at 156 MeV/u, and 0.8 at 5 MeV/u (for b = 15 fm, with the corrected impact parameter $b'$). For a straight line, the integral has an analytic solution with Bessel 
functions $K_\mu(\xi)$ [2]. Newco prints this result for comparison.

*Giant dipole resonance.* A vibration with spin 1 is added to each low-lying level $I$, which gives states $|(I1)J\rangle$ with $J = I-1, I, I+1$. The energy of the vibration is proportional to $1/R$ in the direction 
of the oscillation. With the deformation $\alpha_{2\mu} = 4\pi M(E2,\mu)/(3ZR^2)$ of the surface it becomes, in first order, the operator

$$ H = E_{GDR}\left(1-\sum_\mu \alpha^*_{2\mu} T_{2\mu}\right) , \qquad \langle 1\Vert T_2\Vert 1\rangle = \tfrac{5}{2}\langle 1\Vert Y_2\Vert 1\rangle = -\tfrac{5}{2}\sqrt{\tfrac{3}{2\pi}} $$

$T$ acts on the vibration, and $\alpha$ mixes different $I$ with the same $J$. For a rotor with deformation $\beta$ this gives the known splitting into the energies $E_{GDR}(1-0.63\beta)$ and $E_{GDR}(1+0.32\beta)$ for the oscillation along and across the 
axis. The matrix elements between a level and the eigenstates $n$ of $H$ (plus the energy of the levels) are

$$ \langle nJ\Vert M(E1)\Vert I\rangle = \sqrt{\frac{2J+1}{3}S}\ \langle nJ|H^{-1/2}|(I1)J\rangle , \qquad S = \sum_n E_n B(E1) = \frac{9\hbar^2}{8\pi m}\frac{NZ}{A}e^2 $$

with the Thomas-Reiche-Kuhn sum rule $S$. The factor $H^{-1/2}$ gives each direction the same share of $S$.

*Why M = ±2?* If $\omega$ is negligible, only the time integral of the field is important. For a fast charge on a straight line, this is the field of a charged wire in the two dimensions $x, y$ perpendicular to the beam. The quadrupole part of 
its potential is $x^2-y^2$, a combination of $Y_{2,2}$ and $Y_{2,-2}$ without any other component.


## 6. From probabilities to cross sections

Nobody can aim with an accuracy of a few fm. In an experiment all impact parameters occur. Imagine a target disc around each nucleus: a ring with a larger 
radius has more area and is hit more often, but the excitation probability is smaller there. Adding up all rings gives the *cross section*, an effective area.

**Collisions that are too close don't count.** If the nuclei touch each other, there is a nuclear reaction and usually one of them breaks up. These events 
are lost. Newco describes this with an absorption that depends on the distance. The absorption can be calculated from the known collision 
probabilities of protons and neutrons and the density of the nuclei (`--absorption trhorho`).

![Absorption and cross section](figures/cross_section.png)

*Top: probability that no nuclear reaction happens. It is 50% at b = 12.9 fm. Bottom: contribution of the impact parameters to the cross section. The filled area is the result, 574 mb. The dashed line shows what would be expected without
nuclear reactions.*

**Angle and distance belong together.** The scattering angle tells how close the collision was. In the example, 1° in the laboratory corresponds to b = 20 fm, and 0.5° to b = 40 fm. The angle for b = 12.9 fm, where 
half of the nuclei get lost, is 1.6°. An experiment that accepts only small angles selects collisions that are safely free of nuclear reactions. Newco can restrict the cross section to a range of 
angles, and it can take into account the limited angular resolution. Close to the angle where the nuclei begin to touch, this clear relation gets lost, see [below](#when-the-nuclei-touch).

**Thick targets.** The beam loses energy on its way through the target, and the cross section changes with it. Newco averages over the depth in the 
target. It also takes into account that many small deflections in the target blur the scattering angle.

### When the nuclei touch

**The nuclear force excites, too.** Nuclei that just touch each other don't always break up. The nuclear force can also excite them, and leads to the same excited states as the 
electromagnetic field. Imagine the vibrating surface of the nucleus: where it bulges out towards the partner, the attraction is stronger. 
This pulls on the surface and changes its shape. Newco includes this with the option `--nuclear`.
It assumes that the whole potential follows the surface. This is good for the simple shapes of 2<sup>+</sup> states. The pattern on the surface gets finer for higher multipoles, and the partner nucleus, which has a size itself, feels only an average of it. 
Then the force is weaker than in this simple picture. A better calculated function can be given with `--transition-potential`.

**Both forces pull in opposite directions.** The electric field pushes the charge away from the partner, the nuclear force pulls the surface towards it. The amplitudes have opposite 
signs and partly cancel each other. In the example they do this at b = 13 fm (left picture). Closer than that, the nuclear force wins, and a second maximum appears. At b > 17 fm the nuclear 
force has no effect, because its range is so short. 

**When does an angle belong to a distance?** So far, each impact parameter leads to one scattering angle. But the projectile is also a wave, with a very short wavelength of 0.04 fm in this example. 
The waves from all impact parameters overlap at the detector. At a given angle most of them cancel each other. Only those from a zone around the classical impact parameter are in phase, and this zone has a certain width: 
±1.5 fm at b = 13 fm, and ±4.5 fm at b = 40 fm. 

*Where does this zone come from?* Compare two waves that pass at slightly different distances and go to the same detector. The path lengths are different, like in a grating. In addition, the closer wave passes through a 
stronger electric field, which shifts its phase more. At one distance both effects cancel, and all neighbors arrive in phase. This is exactly the distance of the classical trajectory. Further away from it the phase changes faster and faster, and the waves cancel each 
other. The zone in between is the same as a *Fresnel zone* in optics. It gets smaller for a shorter wavelength, and this is how classical mechanics emerges from waves, just like light rays in optics.

The particle picture is a good approximation if two conditions are fulfilled:

1. *Nothing changes suddenly inside of this zone.* This is the case at large distance, where excitation and deflection change slowly with b. It is not fulfilled where the absorption begins: the survival probability 
increases from 10% to 90% between 12 and 14 fm.
2. *Only one distance belongs to the angle.* The electric repulsion alone always deflects more if the nuclei come closer. But when they touch, the nuclear attraction pulls in the other direction. There is a largest angle of 1.4°, at b = 13.4 fm, and 
closer collisions lead to *smaller* angles again. So an angle of 1.2° belongs to 17 fm and also to 12 fm.

![Scattering angle and impact parameter](figures/angle_and_distance.png)

*Relation between impact parameter and scattering angle. The black bars are the zones whose waves are in phase. In the light gray region the survival probability is between 10% and 90%.*

At larger distances, and therefore at angles well below 1°, both conditions are fulfilled, and distance and angle correspond to each other. At low beam energy the zone is narrower: 
±0.6 fm at b = 13 fm and 4 MeV/u. This is why classical trajectories work so well there.

**What happens at the edge.** If the first condition isn't fulfilled, the wave is cut off, like light at the edge of a screen. There are bright and dark stripes next to the shadow (blue line in the middle picture below): a 
maximum just before the cross section drops, and the drop begins at a slightly smaller angle than for particles. The excitation is still purely electromagnetic here, only the absorption is nuclear. If the second condition isn't fulfilled, waves 
from two distances interfere like those from a double slit, and the stripes get much stronger (green line). Nuclear excitation makes the inner source even stronger (orange line).

![Nuclear excitation and interference](figures/nuclear_excitation.png)

*Left: contribution of the impact parameters with and without nuclear excitation. The cross section changes only from 574 mb to 562 mb, because there is less 
excitation at 14 fm but more at 12 fm. Middle: scattering angle of the excited projectiles. The nuclear effects are switched on one after the other. Right: the same, measured with a limited angular resolution.*

**Stripes appear only as a function of the angle.** The contribution of each impact parameter (left picture, and the figure at the beginning of this section) is the intensity *before* the waves overlap. It changes smoothly at the edge. With light it is the same: 
directly behind a screen the brightness goes smoothly from dark to bright, the stripes are visible only at a distance. The interference moves intensity from some angles to others, but the total cross section 
is the same. (The dip at 13 fm in the left picture has a different reason: electromagnetic and nuclear excitation cancel each other at the *same* impact parameter.)

**Why are there stripes even at small angles?** Even there, a very weak wave arrives from the contact zone, where the attraction is strong enough to bend it back. Interference makes it visible: at 0.5° the intensity of the nuclear 
excitation alone is only 0.6% of the electromagnetic one. But amplitudes are added, not intensities. The amplitude is $\sqrt{0.006}\approx 0.08$ of the electromagnetic one, and the intensity changes by twice that, ±16%. 
The distance of the stripes tells where the waves come from. The main part at 0.5° comes from b = 40 fm, the other one from about 12 fm. A double slit with a distance of 28 fm has stripes every 0.06°. This is what the picture shows.

**What this means for an experiment.** On average the stripes cancel. At 0.5° the mean cross section changes only by 0.5%, and an angular resolution of 0.25° is already enough to wash out the pattern (right picture). So 
a measurement at small angles is still a safe way to get the electromagnetic excitation alone, and the simple relation between angle and distance can be used to calculate it. Only if the range of angles ends close to the edge, and 
the angular resolution is very good, the particle picture isn't good enough. If all angles up to 1.4° are accepted in the example, waves give 3% more than particles with absorption alone, and 11% more with the attraction.

**Attraction on the trajectory.** Waves always feel the attraction. For particles there is a choice: by default they move as if there was only the electric force, with `--nuclear-force` the attraction bends the 
trajectories. This doesn't always make the particle picture better. In the example, for all angles up to 1.2° particles and waves agree within 6% with and without the force. But up to 1.4°, close to the largest possible angle, particles with 
the force give 513 mb and waves 460 mb: the particles all stay below the largest angle, but the waves spread out beyond it. For the waves it doesn't matter how the attraction is included, the cross sections below 1.6° change by less than 3%. 
At larger angles it does matter. There only the few waves are left that came close to the nucleus, and their paths are bent most. With the force the waves agree much better with a full quantum mechanical calculation. So for 
angular distributions behind the grazing angle, `--nuclear-force` is the better choice.
At low energy the attraction changes the trajectory more: <sup>86</sup>Kr with 8 MeV/u on <sup>208</sup>Pb at b = 8.7 fm is deflected by 51° instead of 53°, with a potential measured at 43 MeV/u.

**What is uncertain.** The real part of the nuclear potential, i.e. the attraction, is not well known, and the stripes at small angles are very sensitive to it: at 0.5° they are ±15% in the picture, ±3% with half of the depth, and less than 1% without 
the real part. In addition, they come from a zone where the nuclei already overlap, and where the calculation of the nuclear excitation is only a rough approximation. The position of the stripes is more reliable than their strength.
Without any real part, the cross section of the example would be 7% *larger* than without nuclear excitation, instead of 2% smaller.

#### In formulas

With the probability $P(b)$ from section 5 and the probability $T(b)$ to survive without nuclear reaction the cross section is

$$ \sigma = 2\pi\int_0^\infty P(b)\ T(b)\ b\ db , \qquad T(b) = \exp\left( -\frac{2}{\hbar}\int W(r(t))\ dt \right) $$

$W(r)$ is the imaginary part of the optical potential. In the t-ρρ approximation it follows from the densities $\rho_i(r)$ of protons and neutrons in both nuclei and the measured cross sections $\sigma_{ij}$ between free nucleons,

$$ W(r) = \frac{\hbar v}{2}\sum_{i,j=p,n} \sigma_{ij} \iint \rho_i(\vec r_1)\ \rho_j(\vec r_2)\ g(\vec r+\vec r_2-\vec r_1)\ d^3r_1\ d^3r_2 $$

where $g$ describes the short range of the force between two nucleons. A restriction of the scattering angle adds a factor to the integral over $b$. It is the probability that a particle with the angle $\theta(b)$ is accepted.

**Nuclear excitation.** The complete optical potential is $U(r) = V(r) - iW(r)$. In the t-ρρ approximation $V = -\alpha W$, where $\alpha$ is the measured ratio of real and imaginary part of the amplitude for the 
forward scattering of two nucleons, about 1.2 at 156 MeV/u. If the surface of the nucleus in the direction $\hat r$ is moved outwards by $\sum_\mu \delta_{\lambda\mu} Y^*_{\lambda\mu}(\hat r)$, the potential moves with it. The 
change of the potential is, in first order,

$$ V_N(t) = -\frac{dU}{dr}\sum_\mu \delta_{\lambda\mu}\ Y^*_{\lambda\mu}(\hat r(t)) $$

where $\hat r$ is the direction to the partner. This is added to the interaction $V$ of section 5. The structure is the same as for the electric multipoles, with the operator $\delta_{\lambda\mu}$ instead of 
$\mathcal M(E\lambda,\mu)$. If protons and neutrons move together, both are proportional to each other. For a sphere with radius $R$ and charge $Z$

$$ \mathcal M(E\lambda,\mu) = \frac{3}{4\pi} Z R^{\lambda-1}\ \delta_{\lambda\mu} $$

so there is no new parameter. For the first excited state of <sup>80</sup>Kr this gives $\langle\delta\rangle = 1.39$ fm. The part of $V_N$ with $W$ is not hermitian. It describes that a nucleus with a bulge towards the partner is absorbed more often. 

**Interference.** With the amplitude $a(b)$ of section 5 for one initial and one final substate, whose magnetic quantum numbers differ by $\mu$, the scattering amplitude and the cross section are

$$ f(\theta) = ik\int_0^\infty J_\mu(qb)\ e^{i\chi(b)}\ a(b)\ b\ db , \qquad \frac{d\sigma}{d\Omega} = \frac{1}{2I_i+1}\sum_{M_i,M_f} |f(\theta)|^2 , \qquad q = 2k\sin\frac{\theta}{2} $$

$\hbar k$ is the momentum in the center of mass system, and $J_\mu$ is a Bessel function. It results from the sum over all orientations of the collision plane. The phase has a Coulomb and a nuclear part

$$ \chi(b) = 2\eta\ln(kb) - \frac{1}{\hbar}\int U(r(t))\ dt , \qquad \eta = \frac{Z_1Z_2e^2}{\hbar v} $$

The imaginary part of $U$ gives the absorption $|e^{i\chi}|^2 = T(b)$. The classical angle is where the phase of $J_\mu(qb)\ e^{i\chi(b)}$ doesn't change with $b$: $q = d\chi/db$, which is $2\eta/b$ outside of the nuclear potential. 
This is Rutherford scattering at small angles. Adding up the waves of all impact parameters like this is called *eikonal approximation*. 
Evaluating the integral only in the neighborhood of the classical impact parameter $b_0$ is called *stationary phase approximation* and leads back to the classical cross section. Newco calculates the complete integral, but the approximation explains the result. For a pure Coulomb phase 

$$ \chi(b)-qb = \mathrm{const} - \frac{1}{2}\ \frac{2\eta}{b_0^2}\ (b-b_0)^2 + \dots $$

The black bars in the figure show where this phase has changed by 1/2 (about 30°). With the wavelength $\lambda = 2\pi/k$ and $q\approx k\theta = 2\eta/b_0$ this is a distance of

$$ \Delta b = \frac{b_0}{\sqrt{2\eta}} = \sqrt{\frac{\lambda\ b_0}{2\pi\ \theta}} $$

so classical trajectories need a large $\eta$. This is the usual condition for the semiclassical method. It is $\eta = 40$ in the example, and 225 at 4 MeV/u. But even if it is fulfilled, $a(b)$ and the absorption must not change much inside of this zone, and 
$d\chi/db = q$ must have only one solution. The largest angle in the figure, where two solutions merge, is called *Coulomb rainbow*. Newco adds a small correction to the Coulomb phase, such that $\hbar\ d\chi/db$ is exactly the momentum transfer of the simulated trajectory. 
With `--nuclear-force` this momentum transfer already contains the attraction, and the real part of $U$ is left out of the integral in $\chi$. In first order, both are the same. All of this is only 
valid for small angles.


## 7. Angular distribution of the gamma rays

The excited nucleus lives very long compared to the collision (12 ps for the 2<sup>+</sup> state of <sup>80</sup>Kr) and then emits a gamma ray. Two effects determine in which directions it goes.

**First effect: alignment.** Each substate M emits gamma rays with its own pattern. If all M were populated equally, the sum of all patterns would be the same in all directions. But section 5 showed that 
fast collisions populate mainly M = ±2. So we see mainly the pattern of M = ±2: most gamma rays are emitted sideways and almost none along the beam. 

There is a simple reason for the latter. A photon carries an angular momentum of exactly ±1 along its own direction. If it flies along the beam, it can only remove ±1 from M. 
But the nucleus has to go from M = ±2 to the ground state with M = 0. This isn't possible.

**Second effect: motion.** The Kr nuclei are still moving with half of the speed of light when they emit the gamma ray. Seen from the laboratory, the radiation is thrown forward, like rain on the windshield of a fast car. At the same time the energy of 
the gamma rays depends on the angle (Doppler effect). Instead of 0.617 MeV, the detector sees 1.09 MeV in forward direction, 0.53 MeV at 90°, and 0.35 MeV in backward direction.

![Gamma ray patterns](figures/gamma_pattern.png)

*Gamma intensity as function of the direction, for a transition 2<sup>+</sup> → 0<sup>+</sup>. The distance from the center is the intensity. Gray: pure substates. Orange: calculated for <sup>80</sup>Kr in its rest frame, integrated over all 
impact parameters. It is almost the pattern of M = ±2. Blue: the same in the laboratory. The maximum is at 33°.*

For a target nucleus, which is almost at rest, the second effect is absent. To compare the yields of projectile and target excitation in one experiment, 
one therefore needs both angular distributions and the efficiency of the detectors at the shifted energies. Newco writes everything into a file (`--gamma-file`).

**More complicated decays.** Three more things are taken into account if the necessary matrix elements are given:

* *Feeding:* a level can be populated by the decay of a higher level. It then inherits a part of the alignment.
* *Mixed transitions:* some transitions are E2 and M1 at the same time. Both waves interfere, and this can change the pattern a lot, even if one of them is weak.
* *Conversion:* instead of a gamma ray, the nucleus can kick out an electron of the atom. The conversion coefficients have to be given by the user.

#### In formulas

The scattered particles are accepted at all azimuthal angles. Then the populations $P(M)$ of the substates contain everything that is needed. They are normalized to $\sum_M P(M) = 1$. In the rest frame of the nucleus, the distribution of the angle $\theta$ relative to the beam is

$$ W(\theta) = 1 + \sum_{k=2,4,\ldots} a_k P_k(\cos\theta) , \qquad a_k = A_k B_k $$

$P_k$ are the Legendre polynomials. The average of $W$ over all directions is one. $B_k$ describes the alignment of the excited state, with a Clebsch-Gordan coefficient:

$$ B_k = \sqrt{2I+1}\sum_M (-1)^{I-M} \langle I\ M\ I\ {-M}|k\ 0\rangle\ P(M) $$

It is zero for all $k>0$ if all $P(M)$ are equal. $A_k$ describes the transition to a state with spin $I_f$. With the multipolarities $\lambda$ and $\lambda'=\lambda+1$ and the mixing ratio $\delta$ (the ratio of both amplitudes) it is

$$ A_k = \frac{F_k(\lambda\lambda I_fI) + 2\delta F_k(\lambda\lambda'I_fI) + \delta^2F_k(\lambda'\lambda'I_fI)}{1+\delta^2} $$

$$ F_k(\lambda\lambda'I_fI) = (-1)^{I_f+I-1}\sqrt{(2k+1)(2I+1)(2\lambda+1)(2\lambda'+1)} \begin{pmatrix} \lambda & \lambda' & k \cr 1 & -1 & 0 \end{pmatrix} \begin{Bmatrix} \lambda & \lambda' & k \cr I & I & I_f \end{Bmatrix} $$

*Example:* for $2^+\to0^+$ the pure substates have simple patterns, with $x = \cos\theta$:

$$ W_{M=0} = \frac{15}{2}x^2(1-x^2) , \qquad W_{M=\pm1} = \frac{5}{4}(1-3x^2+4x^4) , \qquad W_{M=\pm2} = \frac{5}{4}(1-x^4) $$

The last one has $a_2=-0.71$ and $a_4=-0.29$. The calculation for <sup>80</sup>Kr gives $a_2 = -0.68$ and $a_4 = -0.26$.

*Laboratory.* For a nucleus that moves along the beam with $\beta = v/c$, a gamma ray at the laboratory angle $\theta$ was emitted at the angle $\theta'$ in the rest frame. Its energy and its intensity per solid angle change as well:

$$ \cos\theta' = \frac{\cos\theta-\beta}{1-\beta\cos\theta} , \qquad E = E'\frac{\sqrt{1-\beta^2}}{1-\beta\cos\theta} , \qquad \frac{d\sigma}{d\Omega} = \frac{\sigma}{4\pi}W(\theta')\frac{1-\beta^2}{(1-\beta\cos\theta)^2} $$

*Decay rate.* The lifetime and the branching follow from the same matrix elements as the excitation. The partial width is

$$ \Gamma(\lambda) = \frac{8\pi(\lambda+1)}{\lambda\left((2\lambda+1)!!\right)^2} \left(\frac{E_\gamma}{\hbar c}\right)^{2\lambda+1} e^2\ B(\lambda; I\to I_f) $$

with $B$ in units of fm<sup>2λ</sup>. The lifetime is $\hbar$ divided by the sum of all partial widths.


## 8. How far can the results be trusted?

**Comparison with known results**

| What | Compared with | Result |
|---|---|---|
| excitation, straight line | analytic result of Winther and Alder, each substate | agrees within about 10<sup>-4</sup> for weak excitation, 0.2 to 3 GeV/u |
| excitation, full calculation at low energy | independent non-relativistic calculation of the COULEX type, sum and each substate (b = 20 fm) | agrees within 0.2% from 1 to 4 MeV/u |
| excitation, `--mode classical` | the same, but with the relativistic velocity | agrees within about 10<sup>-4</sup>, 1 to 30 MeV/u |
| excitation, full calculation at high energy | the same (b = 15 fm, total probability) | 2.7% difference at 156 MeV/u, 0.5% at 1 GeV/u |
| excitation cross section for b > 15 fm | the same | the analytic result is 32% too low at 10 MeV/u, 9% at 50 MeV/u, 3% at 156 MeV/u, 0.1% at 1 GeV/u |
| excitation in two steps, `--mode classical` | program CLX, <sup>80</sup>Kr with <sup>208</sup>Pb at 2.5 and 4 MeV/u, 2<sup>+</sup> and 4<sup>+</sup> with very small energies | agrees within 0.15% |
| polarization by the giant dipole resonance | static polarization in CLX, 2.5 and 4 MeV/u | reduction of 3%, difference less than 0.7% of the probability |
| polarization by the giant dipole resonance | independent calculation (Python) for a rotor, 156 MeV/u, b = 13 to 25 fm | agrees within 1% of the probability if the static moment of the rotor is given |
| nuclear reactions | independent calculation (Python), and measured <sup>12</sup>C+<sup>12</sup>C cross sections | same as the independent calculation, 4 to 8% above the data |
| nuclear excitation, straight line | exact result for a rotor whose levels have no energy, each substate, up to spin 6 | amplitudes agree within 10<sup>-5</sup> |
| differential cross section with nuclear excitation | independent calculation (Python), weak excitation on a straight line | agrees within 0.1% |
| nuclear force, `--mode classical`, and `relativistic` with a very heavy target | scattering angle from conservation of energy and angular momentum, b = 8 to 13 fm | agrees within 10<sup>-4</sup> |
| energy loss in the target | NIST table for protons, 50 to 300 MeV | within 2.5%. Not tested for heavy ions |

Many more tests are built in (`make test`).

**What is not included**

* *Nuclear force on the trajectory.* It is only included with `--nuclear-force`. By default, the attraction changes the phase of the waves (`--distribution`, and the result with interference of `--theta`), but not the angles of the classical result.
* *Nuclear excitation of 3<sup>-</sup> and higher states.* By default it follows the derivative of the optical potential, which is too strong for them. A folded transition potential (`--transition-potential`) has to be calculated with another program.
* *Large deformation.* Nuclear excitation is calculated in first order of the deformation length. This is a rough approximation if it is larger than the thickness of the surface.
* *Energy loss due to the excitation, and due to radiation.* The trajectory doesn't know about the excitation.
* *Size of the partner.* It is treated as a point charge. This is correct as long as the nuclei don't overlap.
* *Size of the nucleus compared to the contracted field.* If b/γ gets smaller than the nuclear radius (several GeV/u), excitation in several steps isn't reliable any more. There will be a warning.
* *Giant dipole resonance.* It is only included with `--gdr`, without its width.
* *Loss of alignment before the decay.* The magnetic field of the atomic electrons can turn the spin of the nucleus (*deorientation*).
* *Direction of the scattered nucleus.* For the Doppler effect it is assumed to move along the beam.

All figures can be reproduced with `doc/make_figures.py`.


## 9. References

1. K. Alder, A. Winther, *Electromagnetic Excitation*, North-Holland (1975). The standard book, for low beam energies.
2. A. Winther, K. Alder, *Relativistic Coulomb excitation*, Nucl. Phys. A319 (1979) 518. The straight line approximation.
3. R. Matzdorf, G. Soff, G. Mehler, *Elastic collisions of heavy ions at intermediate energies*, Z. Phys. D 6 (1987) 5. Trajectories with retardation. 
4. A.N.F. Aleixo, C.A. Bertulani, *Coulomb excitation in intermediate-energy collisions*, Nucl. Phys. A505 (1989) 448.
5. J.D. Jackson, *Classical Electrodynamics*, Wiley. Fields of moving charges.
6. C.A. Bertulani et al., *Intermediate energy Coulomb excitation as a probe of nuclear structure at radioactive beam facilities*, Phys. Rev. C 68 (2003) 044609.
7. C.A. Bertulani, C.M. Campbell, T. Glasmacher, *A computer program for nuclear scattering at intermediate and high energies*, Comput. Phys. Commun. 152 (2003) 317. Eikonal approximation and nuclear excitation.
8. W. Horiuchi et al., *Systematic analysis of reaction cross sections of carbon isotopes*, Phys. Rev. C 75 (2007) 044607. Forces between nucleons.
