# What all six orientations reveal on the Pell grid

For the [Pell grid](grid_pell_six.md), the quadratic symbols of all six
reciprocal roots and all fifteen pairwise differences are **always +1**.
The two oriented symbols at five are always opposite, in the same order.
These checks keep every one of the 9,191,709 screened labels. The result
extends to arbitrary abelian reciprocity tests ramified only at the
primes 2, 5 and 11, with an exact measure of which positions they can
distinguish. [Replay](grid_pell_orientation.py)

## Exact classification

Let L be the splitting field of \(w^3-2w^2+2\), with
\(\delta^2=-11,\ K=\mathbf Q(\delta)\), and put
\[
 s=55365436,\quad b_i=2^s(1000000001+10i),\quad
 \lambda=\delta(w^2-2),\qquad \pi_i=1-b_i\lambda.
\]
For each of the six conjugate principal ideals of \((\pi_i)\), take
its Artin symbols in **every finite abelian extension of L** unramified
outside 2, 5, 11 whose Galois group exponent n satisfies
\[
                 \nu_2(n)\le e,\quad \nu_5(n)\le a,\quad \nu_{11}(n)\le c .
\]
For prime ideals these are Frobenius elements. At composite ideals they
are their multiplicative extensions. Keep the orientation labels fixed.
Two positions have identical complete tables if and only if
\[
                i=j\bmod 2^{\max(0,e-s)}5^a11^c .
\]
Consequently a selection based on these tables is a selection by
ordinary address residues. When \(e\le s,\ a=c=0\), there is just one
table even before sieving. This covers joint and adaptive comparisons
of the six rows. Other ramification, tests using an actual large modular
power, and rules using additional input data fall outside this result.

Recomputing the original sieve and counting survivors gives the following
occupancies. Each indicated class is occupied.

| e | a | c | Classes | Least survivors | Most survivors |
|---:|---:|---:|---:|---:|---:|
| s | 0 | 0 | 1 | 9,191,709 | 9,191,709 |
| s | 1 | 1 | 55 | 166,528 | 167,621 |
| s+3 | 1 | 1 | 440 | 20,643 | 21,131 |

## From the roots to a principal ideal

We have \(\lambda^2=22w\), and its minimal polynomial is
\(X^6-44X^4+21296\). Indeed w and \(\delta\) are recovered from
\(\lambda\). The discriminant is \(-2^{26}11^{17}\). The norm
\(N_i=1-44b_i^2+21296b_i^6\) of \(\pi_i\) is prime to 2, 5 and 11.
Consequently
\(\mathcal O_L/(\pi_i)\simeq\mathbf Z/N_i\mathbf Z\):
the index of \(\mathbf Z[\lambda]\) is coprime to \(N_i\),
\(\lambda\) reduces to \(1/b_i\), and both rings have the same size.
This argument allows repeated prime divisors.

All six reciprocal roots and their differences are units outside 2 and
11 by the constant term and discriminant. Adjoining the square root of
any such unit to L ramifies only there. Its quadratic Artin character
on \((\pi_i)\) is the ordinary Jacobi symbol of the reduced element
at \(N_i\), since the residue degrees in this quotient are one.

## Upper bound by local powers

Normalize valuations by \(v_p(p)=1\). At two, w has valuation \(1/3\)
by its Eisenstein equation and \(\lambda\) has valuation \(2/3\).
At each place above eleven, \(\lambda\) has valuation \(1/2\).
It is a unit at five. The ratio \(\pi_i/\pi_j\) therefore differs
from one at depths
\[
 s+1+\nu_2(i-j)+2/3,\qquad
 1+\nu_5(i-j),\qquad
 1/2+\nu_{11}(i-j)
\]
at 2, 5, 11 respectively. The same depths hold after conjugation.
When the displayed index congruence holds, each depth exceeds
\(\nu_p(n)+1/(p-1)\). Local logarithm, division by n and exponential
then give an nth root at each place. Global reciprocity makes every
Artin character of exponent dividing n agree, since all other places
are unramified and L has no real places.

In the absence of ramification at five the same argument on \(\pi_i\)
itself gives trivial symbols whenever \(e\le s-1,\ c=0\). This proves
the opening statement for all elements supported at two and eleven.
For \((3\pm\delta)/2\) the norm down from K is five. Their signs are
constant by the ratio argument and can be computed at \(b=16\)
since \(b_i=1\bmod5\) and both parameters are divisible by sixteen.
With the displayed orientation they are \((-1,+1)\).

## Distinguishing the odd parts

The quadratic norm is
\[
 \operatorname{Norm}_{L/K}(\pi_i)=
  1-44b_i^2+2b_i(1-22b_i^2)\delta .
\]
Pull back the ray characters of K along this norm. The field K has
class number one and units \(\{\pm1\}\). At five use the 5-primary
part modulo \(5^{a+1}\). All these elements agree modulo five, so
their ratios are in the principal unit group, of exponent dividing
\(5^a\). A nonidentity ratio there is detected by a 5-primary character.
The real part determines b modulo \(5^{a+1}\) among \(b=1\bmod5\)
by subtraction of squares. This recovers \(i\bmod5^a\).

At eleven the elements are one modulo \(\delta\), and the corresponding
unit group modulo \(11^c\) has exponent dividing \(11^c\) by the local
logarithm. Its characters similarly recover \(i\bmod11^c\), since
\(2b(1-22b^2)\) has difference quotient two modulo eleven.

## The exact dyadic boundary

There is one place above two, with ramification index three and residue
field of size four. L has class number one. Indeed its Minkowski bound
is \((4/\pi)^3(6!/6^6)\sqrt{21296}<5\). There is no ideal of norm three
since the cubic has no root modulo three. The prime above two has norm
four and is generated by w.

Suppose \(i\ne j,\ d=s+1+\nu_2(i-j)\), and \(x=\pi_i/\pi_j\).
Then \(v_2(x-1)=d+2/3\). The ray class group modulo \(2^{d+1}\)
has a character of order dividing \(2^d\) detecting \((x)\).
To prove this it suffices to exclude
\[
           x=\epsilon y^{2^d}\bmod 2^{d+1}
\]
with a global unit \(\epsilon\) and a local unit y. This uses the
ray class exact sequence and detection modulo powers by the dual
of a finite abelian group.

First, for a principal unit with initial depth t, squaring changes
the depth to \(2t\) below one, increases it by one above one, and
gives at least two at one. Thus for \(d\ge3\) a \(2^d\)-power of
residue one has depth \(d-2/3,\ d+1/3\) or at least \(d+1\).
The first two cases start at \(1/3,2/3\) respectively. The residue
field unit group has order three, so a power reducing to one must
already start at residue one.

To dispose of global units, write \(w_j\) for the three cubic roots
and \(\rho_j=1-w_j\). These are the conjugates of the real fundamental
unit used in the [field computation](grid_pell_six.py). They have
product one. For any global unit \(\epsilon\),
\[
                       \epsilon^3=\pm\rho_0^A\rho_1^B .
\]
Indeed for each transposition in the Galois group, multiplying
\(\epsilon\) by its image gives a unit in the corresponding cubic
subfield. Multiply the three identities. The product of the three
images is the quadratic-subfield norm of a conjugate, hence a sign.

The three \(w_j\) have distinct leading residues at depth \(1/3\).
Each difference has valuation at least \(1/3\) and the discriminant
\(-44\) forces equality for all three. Thus if at least one of A,B
is odd, \(\rho_0^A\rho_1^B\) has depth exactly \(1/3\). Cubing the
proposed congruence makes \(y^3\) principal and forces \(\epsilon^3\)
to have depth at least \(d-2/3\). By the squaring rule this requires
both exponents divisible by \(2^d\) and the positive sign. A negative
sign would give depth at most one. Absorb these global powers into
the local power. The depth of \(x^3-1\) is still \(d+2/3\), excluded
by the three possibilities above. This proves detection at \(e=d\)
and finishes the classification.

## Independent finite checks

The replay evaluated the six roots, fifteen differences and two
oriented symbols at five on 1,024 labels with \(s=4,8,12,16\).
All 21,504 first signs were positive and all 1,024 other pairs agreed,
including 79 primes and 945 composites. The odd ray coordinates gave
the exact counts for powers one through three. At \(d=3,4,5\) it
exhausted the dyadic power images and global unit corrections in the
basis \(1,w,w^2,\theta,\theta w,\theta w^2\) with
\(\theta=(1+\delta)/2\). Representatives modulo two suffice for local
units since a ratio equal to one modulo two becomes one modulo
\(2^{d+1}\) upon powering. The test element \(1-2^d\lambda\)
was detectable at exponent \(2^d\) and a power at \(2^{d-1}\).

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_pell_orientation.py
~~~
