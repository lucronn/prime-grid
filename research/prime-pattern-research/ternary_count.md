# A root count modulo nine and its quadratic sums

## Protocol · 2026-12-17

Use the [inert TF28 mask](inert_cube.md) of
\(5,179,132\) positions, \(N=k2^{332192807}-1\),
\(k\le2^{28},\ k=3,6\bmod9\), with Lucas proof and
independent replay. Test if the [nonic count](inert_shift.md)
can be computed through a simpler scalar. An exact test
can use one call per survivor. Price that call with
the same prime model, reservations and rate sensitivity.
Recheck the thresholds for testing a prefix.

1. On odd \(N=2,5\bmod9\) through 257 and on
   \(275,325,425,575,3125\) where eligible, compare
   the projective answer at \(r=-1\) with the affine
   count of \(x^3=x\), the quadratic norm count
   \(x^2+3y^2=1\), the Jordan totient \(J_2(N)\)
   and a primitive-frequency coefficient. Treat prime
   powers separately and check mixed charts. For
   every \(N>1\) prime to six through 257 compare the
   entire quadratic table to Ramanujan sums and to
   a ternary transform by exact polynomial division.
   Check the proposed period-nine Möbius formula,
   including repeated primes and the zero frequency.
2. Use \(Q(s)=(s^2-1)/3\bmod3\) on units at three,
   \(D_N(t)=Q(\gcd(t,N))\). Test a formula via the
   middle residue class of \(xy\bmod N\). Look for
   a contraction with complete quadratic sums,
   short averages of primitive frequencies or
   evaluations at unrelated small roots of unity.
   Test whether a finite collection of fixed probes
   can give exact universal answers along a progression.
   Require an actual input-only evaluator before
   claiming any improvement.
3. For the middle-class table, grant arbitrary
   separated terms and bilinear or quadratic phases
   over a splitting field of characteristic three.
   Seek a short representation valid at large
   moduli. Try a rank bound by isolated first jumps
   and an upper bound on consecutive zeros of sparse
   quadratic exponentials by translating minors.
   Separate unrestricted curvatures from sums with
   at most 21 distinct quadratic coefficients on
   one variable. Check the argument by literal
   elimination on small primes and composites. A
   bound on a table need not apply to a scalar.
4. On the [eight TF64 controls](inert_cube.py) time
   uniform, TF997, affine root enumeration, the
   equivalent one-dimensional residue sum and a
   factor-assisted count including factorization,
   setup, all failures, proof and replay. Keep
   unresolved target labels and ranking holdouts
   untouched. Use low-priority, small local runs.
   Stop any exponential construction at toy sizes.

### Rank protocol extension before elimination

Also test a stronger argument from the prime-researcher
agents. Allow arbitrary functions of \(y\) in both the
constant and linear coefficients of every quadratic in
\(x\). For each column eliminate the phases by a
determinant of shifted rows, choosing the minor for
that particular column. Use jumps separated by the
frequency bound for its cofactors. Check the two
rank arguments over small prime fields with exact
roots of orders \(5,11,17,23,35,65,77,143,257\),
seed 20261217. Include repeated phases, coincident
slopes, dependent columns and wrapped intervals.
On larger toy moduli check triangular minors and
the cofactor expansion on a planted separated
error, with a changing choice of minor. Test
ordinary integer bounds at the target without
constructing the target. The proof should work
in characteristic three as well.

### Scalar protocol extension

Test a second suggestion from the prime-researcher agent.
If a scalar computed by complete quadratic sums is
independent of the choice of primitive root, can the
remaining nonconstant phases affect its answer?
Reduce the two signs of the quadratic Gauss sum
separately in characteristic three. Search for
nonzero sparse annihilators of each sign by literal
polynomial arithmetic on orders 11, 23 and 143
through weights 3, 4 and 3. Check the periodic-probe
collision on an entire weight basis, including
rational subintervals with endpoints in twelfths.

## A simpler exact scalar

For odd \(N=2,5\bmod9\), write \(\omega(N)\) for its
number of distinct prime factors. At each local prime
power the three simple roots of \(x^3=x\) are \(0,1,-1\).
Thus the affine count is \(3^{\omega(N)}\). It agrees
modulo nine with the previous sum of three projective
counts at \(r=-1\). Each nonempty local projective
fiber has size a multiple of three, including the chart
at infinity. At an eligible prime power \(p^e\), \(e\)
is odd and prime to three and \(p=2,5\bmod9\).
Exactly one twist is soluble. Here \(j=1\) sends
the three poles to \(-1\). Simple roots lift uniquely.
The [mask](inert_cube.md) excludes all proper powers,
so the answer 3 characterizes a prime on this mask.

For integers prime to three put
\[
 \chi(a)=\begin{cases}1&a=1\bmod3\\-1&a=2\bmod3,\end{cases}
 \qquad Q(a)=(a^2-1)/3\bmod3 .
\]
Expanding the numerator gives \(Q(ab)=Q(a)+Q(b)\).
Let \(D_N(t)=Q(\gcd(t,N))\), including \(D_N(0)=Q(N)\).
For \(N>1\) coprime to six,
\[
 \begin{aligned}
 J_2(N)&=\#\{(x,y)\bmod N:\gcd(x,y,N)=1\}\\
       &=\prod_{p^e\parallel N}p^{2e-2}(p^2-1),\\
 J_2(N)/3&=\sum_{d\mid N}\mu(d)Q(N/d)\pmod3 .
 \end{aligned}
\]
The last line follows by inclusion-exclusion and
\(\sum_{d\mid N}\mu(d)=0\). It is \(Q(p)\) at \(p^e\)
and zero at mixed moduli. On our mask the desired
answer is therefore a single trit, nonzero exactly
at primes.

### Primitive Fourier coefficient

Work over a splitting field in characteristic three
and let \(\zeta\) have order \(N\). The transform at
\(t\) evaluates the coefficient polynomial at \(\zeta^t\).
Möbius inversion gives
\[
 D_N(u)=\sum_{\substack{e\mid N,\ e>1\\e\mid u}}J_2(e)/3
       =\sum_{p^j\mid N,\ j\ge1}Q(p)[p^j\mid u]\pmod3 .
\]
Consequently at order \(d=N/\gcd(t,N)\) its transform
is \(\sum_{d\mid e\mid N,\ e>1}(N/e)J_2(e)/3\),
giving exactly \(J_2(N)/3\) at every primitive frequency.

A second calculation uses
\(F_N(r)=\#\{(x,y)\bmod N:x^2+3y^2=r\}\).
The complete quadratic sums at order \(d\) multiply
to \((N/d)^2(-3/d)d=N^2\chi(d)/d\), using the Jacobi
symbol and the odd-modulus Gauss square. Inverting
over the complex numbers before reducing gives
\[
 F_N(r)=\sum_{d\mid N}(N/d)\chi(d)c_d(r),\qquad
 F_N(1)=\prod_{p^e\parallel N}p^{e-1}(p-\chi(p)),
\]
where \(c_d\) is a Ramanujan sum. At a prime in the
mask \(F_N(1)=N+1\). At mixed moduli it is divisible
by nine. For eligible powers \(F_N(1)/3=Q(p)\bmod3\)
since \(e\) is odd and \(p=-1\bmod3\).

In fact the full table has a short formula given
the factors. Define \(C_N(r)=(F_N(r)-N^2[r=0])/3\).
Every difference is divisible by three by inversion
of the Gauss formula modulo three, since
\(\chi(d)/d=1\bmod3\). At order \(d\) the transform
of \(C_N\) is
\[
 N^2(\chi(d)/d-1)/3=Q(d)=Q(N)-D_N(t)\pmod3 .
\]
The division is performed before reduction. To check
the middle equality write \(d=\chi(d)(1+3a)\) modulo
nine. Both sides reduce to \(-a\). Inverting gives
the following ternary analogue of the [binary
axis identity](half_theta.md) modulo \(X^N-1\).
\[
 C_N(X)= Q(N)-\sum_{p^j\mid N,\ j\ge1}
     \frac{Q(p)}{p^j}\sum_{b=0}^{p^j-1}X^{bN/p^j}.
\]
The nontrivial periods in this representation depend
on the unknown factors.

### Middle residues

Suppose \(N=3m-1\) and \(g=\gcd(t,N)\).
The residues \(r=tx\bmod N\) run through the
multiples of \(g\) with multiplicity \(g\).
Counting those congruent to one modulo three gives
\[
 A(t)=\#\{0\le x<N:r=1\bmod3\}
     =(N+\chi(g)g)/3=Q(N)-D_N(t)\pmod3 ,
\]
where the first equality after the count is exact.
Summing the first two powers gives the independent
identity \(6\sum_x r(r-N)=N(g^2-N^2)\).
The test that all \(1\le t<N\) have \(A(t)=Q(N)\bmod3\)
is exact even on eligible prime powers. For any composite
with \(Q(N)\ne0\) some prime divisor \(p<N\) has
\(Q(p)\ne0\). Scanning these rows by gcd amounts to a
factor search.

Alternatively swap the two sums in the primitive
transform. Nonunit \(x\) give a vanishing geometric
sum on each nonempty preimage. For a unit \(x\),
put \(Z=\zeta^{1/x}\). Then
\(\sum_{j=0}^{m-1}Z^{1+3j}=Z/(1-Z)^2\) in
characteristic three. Thus
\[
 J_2(N)/3=-\sum_{x\in(\mathbb Z/N)^\times}
             \frac{\zeta^x}{(1-\zeta^x)^2}.
\]
Replacing the unit set by all nonzero residues
would return \(Q(N)\) for every modulus, by the
logarithmic derivatives of \((X^N-1)/(X-1)\)
over the rationals before reduction. The missing
step is the [primitive projection](primitive.md).

## Three constraints on scalar evaluation

**Short explicit averages.** If
\(K(t)=\sum_{a\in H}w_a\zeta^{at}\) uses only
primitive frequencies with \(\sum w_a=1\), then
\(K(0)=1\) and \(\sum_{j=0}^{p-1}K(jN/p)=0\)
for each \(p\mid N\). Its complete support therefore
exhibits a site with gcd \(N/p\) for every prime factor.
Also no \(|H|\) consecutive values can vanish by the
Vandermonde determinant. This gives at least \(N/|H|\)
sites. A compressed summation rule could avoid listing
them.

**Unrelated fixed probes.** For a root \(\rho\)
of order \(M>1\) coprime to \(N\), geometric sums give
\[
 \frac{\sum_{t<N}D_N(t)\rho^t}{1-\rho^N}
 =\sum_{p^j\mid N,\ j\ge1}\frac{Q(p)}{1-\rho^{p^j}}.
\]
Adding the reciprocal probe returns \(Q(N)\). More
generally take weights of period \(M\) with windows
whose endpoints are multiples of \(1/L\). Append a
new prime \(q=1\bmod\operatorname{lcm}(9,3ML)\).
Then \(D_{Nq}(t)=D_N(t\bmod N)\) by additivity.
Every rounded endpoint moves by a multiple of
\(3MN\), so all weighted prefix sums agree in
characteristic three. Dirichlet's theorem permits
additional fixed progression and sieve congruences.
This obstructs finitely many such probes with
unbounded multiplier. The finite target interval
and frequencies tied to \(N\) require other arguments.

**Complete quadratic sums.** On the mask
\(N=7\bmod8,\ N=2\bmod3\). Let
\(G(Z)=\sum_{x\bmod N}Z^{x^2}\).
Then \(G(\zeta)^2=-N=1\) in characteristic three
and \(G(\zeta^a)=(a/N)G(\zeta)\) for units \(a\).
Completing squares in nonsingular quadratic sums
leaves monomials, Jacobi signs and powers of \(G\).
Suppose \(A(Z)+G(Z)B(Z)\) equals a scalar \(b\)
at **every** primitive root, and the union of
exponents in \(A,B,b\) modulo \(N\) has size
\(s\le11586\). Then \(A=b,\ B=0\) modulo \(Z^N-1\).

Indeed \(L=A+B-b\) vanishes on the positive Gauss
half. For every Jacobi-negative unit \(c\), the
cyclic product \(L(Z)L(Z^c)\) vanishes at all
primitive roots. Its support has size at most
\(s^2\le2^{28}\), so the first that many positive
frequencies are units by TF28. The resulting
Vandermonde system forces the cyclic product to be
zero. If \(i\) has nonzero coefficient in \(L\),
a collision \(i+ci=j+ck\) requires \(j,k\ne i\)
apart from the diagonal pair. For fixed \(j,k\)
it determines \(c\) modulo a divisor \(d>1\) of
\(N\), when soluble. The fraction of all units
excluded is at most
\((s-1)^2/(p_{\min}-1)<1/2\) since
\(\varphi(d)\ge p_{\min}-1\).
Exactly half are Jacobi-negative, so for some
such \(c\) the diagonal coefficient survives,
a contradiction. Repeat for \(A-B-b\) using
the negative half. This result allows arbitrary
input-specific information in the constant term.
It leaves open dense products, incomplete sums
and evaluation at a distinguished primitive root.

## A table obstruction using shifted determinants

The change \(t=3y\bmod N\) turns the middle-residue
table into
\[
 K(x,y)=[m\le xy\bmod N<2m],\qquad N=3m-1 .
\]
Indeed \(3^{-1}(1+3j)=m+j\bmod N\). The change of
coordinate is essential for the zero interval near
the origin.

### Consecutive samples

For independent columns \(z^{a_i x^2+b_i x}\)
with \(z\) of order \(N\), any run of
\(W_r=\sum_{j=1}^r j!\) consecutive rows has
full rank \(r\). The case \(r=1\) is immediate.
If a length \(W_r\) interval fails, fix any
\(r\) distinct offsets in \(0,\ldots,W_{r-1}\).
The corresponding determinant vanishes for at
least \(r!\) consecutive translates. Divide each
column by its nonzero value at the starting point.
Expanding gives at most \(r!\) linear frequencies
in that point. Vandermonde forces the determinant
to vanish for every translate. Every window of
length \(W_{r-1}+1\) now has rank at most \(r-1\).
Neighboring windows share \(W_{r-1}\) rows of
rank at least \(r-1\) by induction on independent
subsets. Hence all row spans agree, contradicting
independence. A single common quadratic coefficient
needs just \(r\) samples by demodulation. For dependent
systems first select a basis.

### Eliminate phases separately in each column

Grant a representation over any field containing
an element \(z\) of order \(N\),
\[
 K(x,y)=\sum_{i=1}^R u_i(x)v_i(y)
          +\sum_{\ell=1}^s c_\ell(y)
            z^{a_\ell x^2+b_\ell(y)x}.
\]
All functions are arbitrary and the \(a_\ell\)
are fixed. Multiplying through by \(z^{-a_1 x^2}\)
sets one curvature to zero while preserving rank
of the separated part and the locations of jumps.
Write \(\widetilde K\) for the scaled table and
\(g\) for the number of distinct curvatures. Set
\[
 U=\min\{(s+1)^s,(1+s(s+1)/2)^{g-1}\},\qquad
 Y=(s+1)RU+1 .
\]
Larger integer upper bounds for \(U\) work too.
There is no such representation if
\[
       N>\max\{3UY(Y+1),\ 3Y(sU+1)\}.
\]

Fix \(y\). Call the \(s\) unweighted phases \(P_\ell\).
Let \(r_h\) be the maximum over \(x\) of their
matrix rank on rows \(x-jU,\ 0\le j<h\).
Ranks start at zero and increase by at most one.
At the first plateau \(r_h=r_{h+1}\) we have
\(r_h=h\le s\). Pick \(h\) phase columns attaining
that rank somewhere. Use rows \(0\le j\le h\),
divide each selected column by \(P_\ell(x,y)\)
and append \(\widetilde K(x-jU,y)\). Call the
determinant \(B(x,y)\). The plateau makes every
appended phase contribution vanish, even where
the selected columns drop rank. The cofactor of
the top entry is nonzero somewhere since the
remaining rows translate the original \(h\) rows.

Each normalized entry has \(x\)-frequency
\(-2jUa_\ell\) with the shifted curvatures. Every
cofactor frequency therefore comes from assigning
each of the \(s\) phases an offset in \(0,\ldots,s\),
using zero also for absent phases. Alternatively
record the sum of offsets per nonzero curvature,
each at most \(s(s+1)/2\). This gives at most \(U\)
frequencies **across all choices of minors and all
columns**. Expanding in the last column after phase
elimination shows that \(B\) has rank at most
\((s+1)RU\). Each term has an \(x\)-part
\(z^{fx}u_i(x-jU)\) with the common scaling absorbed
in \(u_i\). The remaining choices may depend on \(y\).

For \(1\le y\le Y\), let \(d_y=\lceil N/(3y)\rceil\).
The intervals \([d_y,d_y+U-1]\) are disjoint in
decreasing order by the first size bound. Vandermonde
gives an \(x_y\) in each where the top cofactor is
nonzero. Here the top row has just entered the
middle third, and the shifted rows are positive
and below it by the second size bound. Thus
\(B(x_y,y)\ne0\), while \(B(x_{y'},y)=0\) for
\(y'>y\). This triangular minor has rank \(Y\),
a contradiction. For \(s=0\) use \(U=1\) and
the same jumps directly.

At the target take \(R\le2^{64}\).
For \(s\le4{,}800{,}000\) unrestricted use
\(U\le2^{110400000}\). For \(s\le2^{64}\) and
\(g\le865{,}000\) use \(U\le2^{110720000}\).
Both satisfy the size bounds, covering the
planned 21-curvature case. The second bound also
allows reassignment among a fixed curvature pool.
The theorem rules out short exact decompositions
of this table. Computing one contraction remains
a separate question.

## Measurements and price

Run the following from the project directory.

~~~sh
/usr/bin/time -l nice -n 15 python3 -B ternary_count.py
/usr/bin/time -l nice -n 15 python3 -B ternary_rank.py
/usr/bin/time -l nice -n 15 python3 -B ternary_scalar.py
~~~

* The [count audit](ternary_count.py) checked 85
  moduli, 1,908,253 pairs, 11,093 norm fibers,
  234 cyclotomic orders and 5,633 middle rows.
  The eligible projective cases comprised 19
  primes, 12 mixed moduli and one proper power.
  Both 275 and 425 gave twist counts \((0,9,0)\).
  The power 3125 gave \((0,3,0)\) and
  \(J_2/3=F_N(1)/3=2\) versus \(Q(N)=1\)
  modulo three. The extra 325 and 575 lie outside
  the specified classes.
* The [rank audit](ternary_rank.py) checked 12,660
  cyclic intervals on 180 systems including 49
  dependent ones. Length equal to rank failed 40
  times. The proved lengths passed throughout.
  At \(N=19607\) over the field of order 117643,
  14 columns required a delayed cofactor and the
  choices switched between two and three phases.
  The table gave rank 29. A planted rank-one
  error plus phases gave rank 8 against ceiling
  28, with all 841 entries checked after elimination.
* The [scalar audit](ternary_scalar.py) found
  zero annihilators among 107,638 translated and
  scaled coefficient choices across both Gauss
  signs. At \(23\) and \(23\cdot1801=41423\)
  all 60 weights, formed from five residue classes
  and twelve windows, agreed. The primitive trits
  differ.
* On the same eight [TF64 inputs](inert_cube.py),
  uniform, TF997, affine enumeration, middle rows
  and factor-assisted count kept 8, 6, 6, 6 and
  6, all six primes. Times through the Lucas proof
  and independent replay including setup were
  0.128, 0.199, 39.901, 17.420 and 0.192 ms.
  The 1.33-fold yield relative to uniform also
  holds for TF997. Direct enumeration took 293,368
  residues and the middle test visited 72,782
  rows. Both scale exponentially in bit length on
  primes. The factor-assisted control pays for trial
  division through the square root. These small
  exact controls give no measured target speedup.

Apple M4, Python 3.14.6 and NumPy, 2.88 CPU seconds
and 7.19 summed wall seconds across the three runs,
under 39 MiB peak RSS. No GPU time or Colab spend.
The [inert model](inert_cube.md) gives a conditional
20-moment lower estimate 0.54045138 for the full
mask. The first uniform prefix crossing half has
4,617,173 positions and estimate 0.50000000546.
The bound increases through this interval since
in each odd-even pair the negative forward difference
is less than 0.79 of the positive one by the rate
and population bounds. Full-mask common-rate
mixtures with relative half-width 0.25, 0.5 and 1
give 53.17%, 50.53% and 39.44%.

Keep the prior 76-day reserve, 1 ms per position
on the entire mask, two full Lucas paths and
365.25 days per year. At historical product cost
and its multiples two and three, an exact scalar
would have respectively 3.9662, 3.1080 and 2.2498
seconds per input over the whole mask, or 4.4489,
3.4863 and 2.5236 seconds on the minimum prefix.
The full-mask ceilings fit only 592, 232 and 112
modular products. No proposed construction meets
these prices. The independent median stays at
4,617,173 tests plus a replay or **325,150 T4-years**
at the optimistic rate before overhead. Next examine
a dense product giving the primitive projection
implicitly, in particular the effect of Möbius
inversion on a cyclic resultant before expansion.
