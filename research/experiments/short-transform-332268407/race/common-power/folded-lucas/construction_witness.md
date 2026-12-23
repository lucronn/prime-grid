# Cost of producing and checking a record-prime witness

For the [fixed-point certificate](construction_short.md), an arithmetic
producer with a nonconstant generic output and a separate arithmetic
verifier need **at least 332,192,732 nonlinear field gates together** to
succeed half the time on a prime. This holds even granting \(2^{78}\)
equality tests and free affine operations. A producer that already gives
a particular constant witness escapes this bound. A separate experiment
searched signed ratios of one- and two-bit values for such constants.
All six tiny controls had witnesses. A larger sample of 72 scaled primes
gave zero hits among 33,750,431,638 class pairs.
[Replay](construction_witness.py)

Put \(s=136279841,\ k=195912967,\ P=2^s-1,\ D=2^k v\),
\(v=6j+5<2^{28}\), and \(N=1+PD\). Assume \(N\) prime for the
production problem. The good scalar witnesses in \(\mathbf F_N\) are
exactly the \(P-1\) elements of order \(P\). They satisfy
\(y^{2^s}=y,\ y^2\ne y\). The previous split argument rules out
good witnesses for composite inputs.

## Uniform seeds and rational operations

Allow any number of independent uniform field inputs, arbitrary constants
depending on the candidate, free affine combinations, and equality tests
with adaptive branches. Charge one gate per multiplication or division
of variable field elements. A reciprocal also costs one gate. Failed
divisions abort, or their zero tests count among the branches.
Let \(t\) bound charged gates and \(b\) bound equality tests on any path.
This model includes polynomial expressions and multiplication by
candidate-specific shifts. It leaves open bit-level operations on the
seed and nonuniform seed selection.

Follow the formal path over the rational function field of the inputs.
Take equality only for identical rational functions. After \(t\) gates
all expressions on this path admit one common denominator and numerators
of total degree at most \(2^t\), including the degree of the denominator.
For a product, square the common denominator, multiply the two selected
numerators and rescale all others. For a quotient, multiply the denominator
by the divisor's numerator and rescale the other entries accordingly.
Each gate at most doubles the degree. A nonidentity equality test can
depart from this path on a fraction at most \(2^t/N\) of seeds by the
polynomial zero bound, applied to the difference of the numerators.
Thus the chance of any departure is at most \(b2^t/N\).

If the generic output is nonconstant, each fixed field value costs
another nonzero polynomial equation of degree at most \(2^t\).
For a producer with indices \(t_p,b_p\) and any prescribed acceptable
set \(A\), the resulting probability is at most
\[
              \frac{(|A|+b_p)2^{t_p}}{N}.                       \tag{1}
\]
The same bound holds for a generic constant outside \(A\).
A generic constant in \(A\) is precisely the case where the generic
path already constructs a valid witness for this prime.

Taking all \(P-1\) witnesses in (1), a 50% success probability with
\(b_p\le2^{78}\) needs at least \(k+2=195912969\) nonlinear gates,
even at \(v=5\). Indeed \(P-1+2^{78}<1.01\cdot2^s\) and
\(N>0.99\cdot5\cdot2^{s+k}\).
For \(t\le k\) the map \(z\mapsto z^{2^t}\) attains the bound with
no branches. Each order-\(P\) element has exactly \(2^t\) preimages
by cyclicity. The replay checks the analogous count through
\(\nu_2(N-1)\) on five smaller primes, over 116,478 seed evaluations.

## Combining a producer and a verifier

Suppose the separate verifier receives the scalar \(y\) alone besides
the public candidate data, and accepts a set \(A\) contained in the
genuine witnesses. A generic rejection gives \(|A|\le b_v2^{t_v}\).
A generic acceptance instead gives \(N-|A|\le b_v2^{t_v}\), which
implies the same bound since \(|A|<N/2\). In particular, an exact
verifier accepting every witness requires \(t_v\ge s-78\) with at
most \(2^{78}\) equality tests.

Even for a verifier accepting only a chosen subset, (1) now gives
\[
 \Pr[\text{accept}]\le
    \frac{(b_p+b_v)2^{t_p+t_v}}{N}.
\]
For \(b_p+b_v\le2^{78}\), 50% therefore requires
\(t_p+t_v\ge s+k-76=332192732\) in the nonconstant case.
These are field operation counts. At the earlier illustrative rate
of 2,256,001 seconds per 332,192,808 squarings, the ordinary
\(s\)-square verifier alone takes about 925,509 seconds, or 10.71
days, if every witness is supplied free. This projection leaves
about 34 attempts per GPU-year versus the optimistic modeled
990,954 in the [density analysis](construction_short.md).
Specialized representations and other proof formats have separate
costs.

## Explicit shift searches

Let \(w\) be the bit length of the test prime. Include all nonzero
residues represented up to sign by \(2^a\) or \(2^a\pm2^b\), with
\(0\le a,b<w\) and distinct exponents in the two-term case. Check
both signs of every ratio between these classes. Since \(P\) is odd,
orient each input \(x\) so \(x^P\bmod N\) is between 1 and
\((N-1)/2\). Deduplicate the oriented inputs and group them by this
image. Two distinct inputs in a group give a nontrivial witness by
division, and every permitted signed ratio of order \(P\) occurs
this way. A collision within one signed class would give only
\(1\) or \(-1\), both invalid.

For a fixed gap \(d\), evaluate \((2^d\pm1)^P\) once. Multiplying
the image by \(2^P\) advances the common shift by one. This replaces
a quadratic number of exponentiations with a linear number plus
quadratic scalar work, and grouping avoids the explicit pair scan.

| \(s\) | Prime inputs | Distinct signed classes | Unordered pairs |
|---:|---:|---:|---:|
| 17 | 5 | 11,922 | 14,229,915 |
| 19 | 11 | 31,835 | 46,386,685 |
| 31 | 23 | 151,031 | 496,854,979 |
| 61 | 15 | 295,565 | 2,916,941,995 |
| 89 | 7 | 271,312 | 5,259,955,757 |
| 107 | 4 | 213,947 | 5,725,049,794 |
| 127 | 7 | 519,587 | 19,291,012,513 |

The sample includes every prime at \(k=s+g\), \(g=4,6,8,10,12\),
\(v\equiv5\bmod6,\ 5\le v<2^{\min(g,10)},\ v2^g<P\) for the
listed exponents. None gave a collision. Positive controls used
\((s,L)=(3,2),(3,5),(3,6),(5,6),(7,5),(13,5)\) at
\(N=1+P(P+1)L\). These finite experiments give no extrapolated
collision probability.

At the record exponent the positive two-bit sums with both indices
below \(s+k\) already form more than \(5.5\cdot10^{16}\) distinct
signed classes. All are below \(N/2\) and have unique binary
expansions. An explicit eight-byte entry for each would consume
over 440 PB. This applies to the literal grouping table.

## Identities in a formal shift variable

Replace 2 by \(X\) in the candidate formula with \(s,k,v\) fixed.
The rational algebra
\[
 \mathbf Q[X]/(1+vX^k(X^s-1))
\]
has dimension \(s+k\). In any finite rational algebra of dimension
below \(P-1\), an element \(Y\) satisfying \(Y^{2^s}=Y\) must be
idempotent. Its minimal polynomial divides
\(T(T-1)\Phi_P(T)\). The cyclotomic factor is irreducible of
degree \(P-1\), too large to occur by linear dependence of powers.
Only factors of \(T(T-1)\) remain.

This excludes formal polynomial witness identities even in a finite
extension of rank \(d\) with \(d(s+k)<P-1\). For specialization at
\(X=2\) take coefficients with denominators prime to \(N\) and a
torsion-free integral model admitting that specialization. In the
original quotient this follows by making the defining polynomial
monic after inverting \(v\). The idempotence then specializes with
the identity. A congruence using the particular integer value 2
can still exploit arithmetic outside such formal identities.

## Shortcuts that advance an entire squaring orbit

An order-\(P\) witness gives \(s\) distinct points \(x_i=y^{2^i}\)
with indices modulo \(s\), since 2 has order \(s\) modulo \(P\).
Fix \(0<a<s\). If one rational map \(f\) of degree \(d\) sends
every \(x_i\) to \(x_{i+a}\), then \(f(X^2)=f(X)^2\) at these
points. Clearing denominators gives a polynomial of degree at most
\(4d\). Thus for \(d\le34069960\) the equality is an identity.
Any nonzero finite zero or pole would force all its successive
square roots to be zeros or poles in the algebraic closure, an
infinite set in odd characteristic. Hence \(f=cX^u\), and the
identity forces \(c=1\). Necessarily \(u=2^a\bmod P\).
The minimum possible \(|u|\) is \(\min(2^a,P-2^a)\), excluding
every such map for \(a\ge26\). For \(a\le25\) the usual \(a\)
squarings already attain the degree lower bound on the gate count.

There is also a bound for implicit equations. For
\(11\le a\le s-11\), **no nonzero polynomial of total degree
at most 1,759** can vanish on every pair
\((x_i,x_{i+a})\). This permits a menu whose polynomial product
has that total degree.

Factor the polynomial over the algebraic closure, removing repeated
factors and coordinate axes. Call its total degree bound \(D\).
Components with collinear monomial exponents are binomials on the
torus, since the resulting univariate Laurent polynomial splits.
Such a component \(X^uY^v=c\), with \(|u|,|v|\le D\), contains at
most one orbit point. Otherwise \(u+2^a v=0\bmod P\) from the
ratio of two points. Exchanging coordinates if necessary gives the
same assertion with \(a\) replaced by \(b=\min(a,s-a)\).
Here \(2^b>D\) and \(D(1+2^b)<P\), making the congruence impossible
for a nonzero pair.

Assign each point to one of its components. For the others of degree
\(d_i\), the group of coordinate scalings preserving component \(i\)
has size at most \(d_i^2\). Indeed such scalings must annihilate two
independent differences of exponents relative to a fixed monomial.
The two lattice relations give at most their absolute determinant
many scalings by Smith normal form. The determinant is twice the
area of a triangle in the degree-\(d_i\) exponent simplex.

Call a step between two of these components good if the first
divides the defining equation of the second evaluated at
\((X^2,Y^2)\). For each ordered pair the other steps number at
most \(2d_i d_j\) by Bézout. A run of \(r\) good steps starting
on \(i\) and ending on \(j\) forces the first component to divide
the last polynomial evaluated at \((X^{2^r},Y^{2^r})\). Its
\(4^r\) coordinate translates by pairs of \(2^r\)-th roots of
unity all divide the same polynomial, with at most \(d_i^2\)
repetitions per distinct factor. Degree comparison gives
\(2^r\le d_i d_j\le D^2\).

At most \(D\) points are assigned to binomials, and the remaining
cyclic runs are split by those points and at most \(2D^2\) other
steps. A full good cycle is impossible by repeating it arbitrarily
often. Therefore
\[
 s\le D+(2D^2+D)(1+\lfloor\log_2 D^2\rfloor)
 \le136180021<136279841,
\]
a contradiction. The replay compared 150 rational-map and 84
implicit-equation evaluation matrices with their expected ranks.
These bounds concern a common rule over the entire orbit. They
leave open methods that use other data at individual steps.

~~~sh
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B construction_witness.py
~~~
