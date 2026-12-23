# Generating the first signed root by a rational conic

## Protocol · 2026-12-16

The [prefix prices](bank_order.md) make the first
prime-correct root decisive. Seek a generator with
a cost below 2.15798 seconds per reached square
including the certificate check, or below 3.77798
seconds under the additional rough-factor count
assumptions. A fast failure on composites is allowed
only with prime retention covered in the analysis.

For \(N=k2^n-1=7\bmod24\) and a short prime \(\ell\),
let \(d=\ell(\ell/N)\). For the positive sign try
\[
               X^2+NZ^2=\ell Y^2.
\]
The orientation of a prime over \(\ell\) is available
without any long power, since \((-N/\ell)=(\ell/N)\).
A rational point with unit \(Y\bmod N\) gives the
answer \(X/Y\). Determine exactly when a primitive
point can be guaranteed by the local conditions,
including 2 and the prime divisors of \(N\). For
the negative sign try \(X^2+\ell Y^2=qNZ^2\)
with \(q=1\) or a small split auxiliary prime.
Handle possible nonunit denominators. Establish
the price of any extra prime selection, orientation,
local tests and nonconstructive existence step.

* Test Legendre descent starting at the small
  argument. Reduce a known root of \(-N\) modulo
  \(2^j\ell\), allowing \(j\) even and using all
  2-adic orientations. The new coefficient
  \((a^2+N)/(2^j\ell)\) may be much smaller than
  \(N\). Determine which new roots or factorizations
  are needed for the next step. Test whether the
  known dyadic relation can supply them. Account
  for the height of \(a\), square factors, all
  cofactor work and the cost of reversing descent.
  Compare with the earlier [ideal over two](class_orbit.md).
* On the 25 reused TF64 survivors use 17, 19, 23,
  29 and 31, all even \(0\le j\le n\), and every
  orientation. Include small nonsquarefree and
  local-obstruction controls. Use factorization
  only as a labeled oracle control. Compare direct
  signed powers, any factor-free conic generator,
  TF997 and uniform through proof and independent
  replay. Require explicit returned fractions and
  include all attempts in the timing.
* A construction using the wanted root modulo
  \(N\) to set up the lattice, or a claimed descent
  that requires the same missing root in disguise,
  earns no speed credit. Look for a genuinely
  independent smaller request or an exact proof
  of the circularity. Preserve all held-out sets.

### Additional tests fixed before measurement

Use \(D=-N\) on the positive branch. On the negative
branch use \(D=qN\) with the first prime \(q=7\bmod8\)
such that \((\ell/q)=-1\). This choice enables
all dyadic precisions in the experiment. Bound
the failure probability with the first 96 such
primes by averaging products over even subsets.
At small \(N\) guard primes dividing \(N\). Test
both branches at every signed argument and count
soluble requests independently from the factors of
the small candidates. For \(N=175\) include the
agent's primitive points with nonunit denominators.

* For \(L=2^j\ell\) solve \(a^2=D\bmod L\) using
  a small-prime root and the four dyadic orientations
  or the entire shorter list. Center the lifts.
  Check against every residue for the shorter
  moduli, and check the cardinality and distinctness
  at every size. Put \(b=(a^2-D)/L\). Test
  \(\operatorname{sign}(d)b=s^2\) with unit \(s\)
  as a factor-free generator of a fraction. Compare
  a second version taking the first eight centered
  swaps from each orientation, using the inherited
  root. Test all five arguments per prime, count
  the first failed request on composites, and run
  the full profile even where the fast path stops.
  Separately verify whether removing square factors
  converts any \(b\) to a directly usable class.
  Include detection of \(\gcd(a,N)>1\).
* As a second generator try all integral conic
  points within \(1\le |Y|\le\lfloor\sqrt{|D|}\rfloor\),
  \(1\le |Z|\le\lfloor\sqrt\ell\rfloor\), with
  explicit square tests for \(X\), using the direct
  conic \(X^2-D Z^2=dY^2\). Use trial factorization
  only to verify labels and local obstructions.
  Compare proof-inclusive time, missed primes,
  successes, square tests and cost of the first
  check at the target. Preserve counterexamples
  when a short-shell heuristic fails.
* In the positive case try bounding the smallest
  nontrivial value of the entire transported binary
  form. Check primitive coordinate pairs of magnitude
  at most four at every applicable small orientation.
  In the negative case fix one bank argument and
  12-bit auxiliary prime. Try proving that at most
  20 multipliers can ever give a cofactor below
  \(2^{(n-1)/2-4096}\) in absolute value, including
  centered rational lifts with denominators through
  192 bits. Use differences of 2-adic roots across
  multipliers and a real algebraic norm at the
  middle shift. Validate the exact target inequalities,
  including the ranges of the end groups, without
  building any target integer.
* Try \(q\) equal to the squarefree part of \(2k\).
  Now \(D=qN=A^2-q,\ q\mid A\) with a known Pell unit.
  Normalize both real embeddings to test the least
  possible negative and nontrivial positive integral
  norms. Reproduce the agent's checks with \(q\le24\),
  \(2\le A\le80\) a multiple of \(q\), and a wider
  independent grid of small integral points, including
  the exceptional square classes and signed unit jumps.

### Strengthening after the first control run

The first and eight-swap paths kept zero and one
prime respectively. The box kept every prime. Test
the immediate additional square class \(r=\mathrm{sf}(2k)\)
using \(N+1=r w^2\) with \(w\) known. Include all
its setup and retest every earlier failure. Plant
the complementary primitive vector in each positive
form separately because its second coordinate exceeds
the original grid of four.

A review suggested counting all fresh prime divisors
of the exceptional norms. Try replacing the original
centered bound by one for arbitrary rational lifts
\(a/c\), with one dyadic size interval per denominator.
For fixed \(D=\pm qN\) and precision \(M\), compare
two approximants both at the real place and modulo
\(M\). Require \(\gcd(c,M\ell)=1\). Derive a bound
valid even if \(q,j,a,c\) are fitted after observing
the weighted argument. Test \(|b|<2^{m-194}\),
\(m=(n-1)/2\), for the quotient
\((a^2-Dc^2)/(2^j\ell)\). Charge all 32 draws and
the entire measured mask. Try using the near-square
Pell unit to remove the height restriction on \(c\).
Enumerate small determinants with both signs,
\(1\le c<64\), \(N=127,175,511,1023\), \(q=1,2,7\),
\(M=2^j\), \(0\le j\le10\), plus \(M=9,25,45\).
Look for an explicit failure if the orientation is
dropped or the allowed norm enlarged. A bound on a
small cofactor alone gives no lower bound on the
squarefree part after removing an unknown large square.

### Additional square stripping check

Move a known square into the orientation modulus,
\(M=2^j s^2\), \(1\le s\le2^{32}\). Sum the number
of modular root classes over this whole range, charging
any dependence of \(s\) on the bank. Test the bound
with the original short auxiliary menu, the near-square
case and the entire 29-bit menu. Require unit \(s\)
at \(N\) and account for nonprimitive pairs. Test
the divisor sum independently for \(s\le256\) and
check the orientation count by exact lifting on
small moduli, including ramified primes.

### Precomputation and other arguments

For each argument the same auxiliary condition gives
a known quadratic nonresidue modulo \(\ell\). Time
the preparation of one seeded weighted 32-word bank
(seed 20261216, the existing ticket sampler), the
auxiliary selection and roots by Tonelli–Shanks.
Use 16 raw arithmetic inputs \(k=1,4,\ldots,46\)
at the target exponent through reduction modulo the
short arguments only. Check both sign cases and
all tiny roots by an independent loop. No TF28
membership or primality inference on these 16 inputs.
Charge the selection and lifting cost, keeping
target-width powers out of the run.

Also allow stripping any squarefree subproduct of
the other 31 arguments. Condition on those independent
draws first. Sum the admissible orientations over
the subsets and compare with the previous \(s^2\)
menu separately. Use the weighted sum of logarithms
of prime divisors to bound total mass directly.

## Local solution and auxiliary selection

Put \(N=k2^n-1\), \(n=2m+1=332192807\),
\(m=166096403\). Use \(d=\ell(\ell/N)\) for a
fresh odd prime \(\ell\) coprime to \(N\). Seek
\[
                   X^2-DZ^2=dY^2,\qquad (Y,N)=1 .
\]
The answer is \(X/Y\bmod N\). In the positive case
take \(D=-N\). In the negative case take \(D=qN\)
with \(q=7\bmod8\) a prime satisfying
\((\ell/q)=-1\) and \(q\nmid N\). Reciprocity gives
\((-N/\ell)=(\ell/N)\), \((-q/\ell)=(\ell/q)\).
Consequently \(D\) is a square modulo \(\ell\) in both
cases. Also \(D=1\bmod8\) and, on the negative branch,
\((d/q)=1\). The same \(-q\) gives a nonresidue for
Tonelli–Shanks on **either** branch. Every target
candidate is coprime to the auxiliary primes below
2,592 by the known sieve.

For clarity, write the conic as the rational norm
equation \(X^2-dY^2=D Z^2\). The Hilbert symbol
\((d,D)_v\) at infinity is one because at least one
of \(d,D\) is positive. At two this follows from the
square class of \(D\). At \(\ell\) it is \((D/\ell)\),
and at the separate \(q\) it is \((d/q)\). At every
odd \(p^e\parallel N\) it is \((d/p)^e\). All other
places are automatic. Thus by Hasse–Minkowski a
rational point exists precisely when the odd-multiplicity
factors split. For a point with unit \(Y\), all factors
must split. This stronger condition suffices. Each
such local field has a point with \(Y=1,Z=0\) by
Hensel lifting. Weak approximation on the soluble
rational conic permits these open conditions
simultaneously, then clear denominators primitively.

At an inert \(p\) of even multiplicity a primitive
point has \(v_p(\gcd(X,Y))=e/2\), by anisotropy of
the reduced norm and primitivity. A nonunit \(Y\)
on any primitive solution detects a factor because
a prime dividing \(Y,N\) also divides \(X\) and
must have multiplicity at least two. To see that
the factor is proper, choose \(p^e\parallel N\) with
odd \(e\), which exists since \(N=3\bmod4\).
If \(N\mid Y\), then \(p\mid X\) and primitivity
forces \(p\nmid Z\). The two terms of
\(X^2=dY^2+DZ^2\) on the right then have valuations
at least \(2e\) and exactly \(e\), forcing an odd
valuation for a square. At 175,
\((d,D,X,Y,Z)=(23,-175,20,5,1)\) and
\((-17,525,10,5,1)\) give primitive points with
an inert five. For \(d=-19,D=175\) both
\((2,3,1)\) and \((15,5,2)\) work but only the first
has unit denominator. These examples also illustrate
the local alternatives \(q=3\) and \(q=1\) when no
high dyadic lift is required.

### Prices of the small orientations

For the [weighted prime law](cubic_short.md) choose
the first suitable \(q\) among 96 primes seven modulo
eight through 2,591. Their product has 926 bits.
Failure on \(\ell>2^{28}\) requires every
\((\ell/q)=1\). In particular all labels must agree.
The indicator of all equal signs is the average of
the products over even subsets of labels. Its
nonconstant terms are primitive **even** nonprincipal
characters of conductor at most the product. At zero
labels the average stays nonnegative. Apply the same
explicit formula under Dirichlet GRH, plus the ticket
rounding error. The union for all 32 draws is at
most \(3.36\cdot10^{-23}\). Charge this in addition
to the original finite-bank failure and small-prime
exclusions. This step needs no odd-character estimate.

The seeded diagnostic at 20261216 used 17,772 proposals
and 2,513 strong tests, taking 0.13037 seconds. Its
32 probable-prime arguments used \(q=7,23,31,47,71,103\)
with multiplicities 15, 8, 5, 2, 1, 1. Selection and
precomputing \(2^n\bmod\ell\) took 0.000348 seconds.
On the 16 raw arithmetic inputs, 512 small roots
(254 positive signs and 258 negative) took 0.05667
seconds, about 111 microseconds each. Every root
was squared back. Exhaustive enumeration independently
matched 844 short-root controls. The earlier 21-word
sampling entry point reproduced 12,193 proposals,
1,683 tests and a largest product of 574 bits.

High dyadic precision is a separate expense. A root
of \(D\bmod2^j\) depends only on \(1\) or \(-q\)
for \(j\le n\). Newton inversion from precision 3
reaches at least \(2s-2\) bits from \(s\) bits, then
sign and addition of \(2^{j-1}\) give the four
orientations for \(j\ge3\). This costs at most 29
precision doublings per distinct negative auxiliary
through \(n\). Storing one full lift costs 41,524,101
bytes. Its computation can be shared, while combining
it with the root modulo \(\ell\), computing the
cofactor, searching and reversing the descent must
be paid at the visited candidates. No target-width
lift or per-input runtime is assumed from the small
orientation measurements.

## What a Legendre swap transfers

Set \(\sigma=\operatorname{sign}(d)\), \(L=2^j\ell\)
with \(j\) even. Given \(a^2-D=Lb\), the norm
transformation multiplies \(X+Z\sqrt D\) by
\((a-\sqrt D)/L\), replacing \(\sigma L\) by
\(\sigma b\) in the conic. Its inverse uses
\((a+\sqrt D)/b\). An initial denominator scaling
absorbs \(2^{j/2}\). At a unit \(a\bmod N\)
the simpler transfer in either direction is
\[
        b/L=(a/L)^2\bmod N,\qquad
        \sqrt{\sigma L}=(L/a)\sqrt{\sigma b}\bmod N .
\]
A proper gcd already exposes a factor. A whole-modulus
gcd makes that attempt unusable. Every chain
\(b_i b_{i+1}=a_i^2-Dc_i^2\) of unit terms satisfies
the same identity. The local root of \(D\bmod b\)
is already \(a\) in the direct construction. It
allows another swap of the same type. The local
root of \(\sigma b\bmod N\) needed to reduce the
large coefficient converts to the original answer.
Removing any known square unit simply rescales it.
The experiments still try to reach a genuinely easy
coefficient, including the class of the squarefree
part of \(2k\).

### The full transported positive form

Let \(D=-N\), \(j\ge2\), \(\ell\nmid k\).
Write \(a=\delta+2^{j-1}w,\ \delta=\pm1\).
Then \(\ell\nmid w\), since \(a=\delta\bmod\ell\)
would imply \(\ell\mid k\). For every primitive
\((u,v)\), put \(W=2\ell u+wv\). The form with
leading term \(L\) represents
\[
 B(u,v)=\frac{(Lu+av)^2+Nv^2}{L},\qquad
 \ell B=k2^{n-j}v^2+2^{j-2}W^2+\delta vW .
\]
If \(vW\ne0\), AM–GM gives
\[
 B\ge |vW|(\sqrt{N+1}-1)/\ell .
\]
In particular every such coefficient exceeds
\(2^{166096211}\) for fresh arguments below
\(2^{192}\). This concerns all primitive basis
changes of the form, even after arbitrarily many
transported swaps. At \(j=0\) use \(Nv^2/\ell\)
whenever \(v\ne0\). If \(v=0\), \(B=L\).
If \(W=0\), primitivity gives
\((u,v)=\pm(-w/g,2\ell/g)\) for \(g=\gcd(2,w)\), so
\[
 B=\ell k2^{n-j}(2/g)^2 .
\]
Since \(k2^n=1\bmod N\), both exceptional values
are the original challenge times a known square
modulo \(N\). In the one-step centered version
\(b\ge L\) already implies \(|a|\le b/2\),
so keeping the same orientation up to sign
returns to \(L\) within two swaps.

## Fitting the auxiliary and stripping squares

A stronger probabilistic obstruction covers the
indefinite case and any algorithm producing suitable
integers, without charging for its search. Let
\[
 D=\pm qN,\quad M=2^j s^2,\quad
 a^2-Dc^2=M\ell b,\quad 0\le j\le n,
 \qquad 0<|b|<2^{m-194}.
\]
Take positive squarefree \(q\), coprime to \(N\),
\(1\le c<2^H\), \(\gcd(c,M\ell)=1\) and
\(\ell\nmid D\). Let \(s\) be a unit at \(N\).
Allow signs, \(j,s,q,a,c\) to depend on the observed
bank within the stated menus. We can take \(a\ge0\)
and divide out \(\gcd(a,c)\) since its square divides
\(b\). The case \(a=0\) is impossible by the guards.

Fix \(D,M\) and consider **all** possible distinguished
prime arguments \(\ell\). Because \(\ell<2^{192}\),
\[
  0<|a^2-Dc^2|<M2^{m-2}<M\sqrt{|D|}/4.
\]
Thus \(|a-c\sqrt D|<M/(4c)\). For negative \(D\)
use the complex square root and bound the complementary
factor \(|a+c\sqrt D|\ge c\sqrt{|D|}\).
In each dyadic interval for \(c\) assign a rational
pair to its root \(a/c\bmod M\). Two assigned to
the same root have
\[
 M\mid a_1 c_2-a_2 c_1,\qquad
 |a_1 c_2-a_2 c_1|<
 \frac M4(c_2/c_1+c_1/c_2)\le5M/8 .
\]
They are identical after primitive reduction. For
each fixed root and denominator interval there is
at most **one** integer
\(R=|a^2-Dc^2|/M<2^{m-2}\) to test for all \(\ell\).
No centering or bound on the numerator was needed.

For the rounded weighted prime draw, the mass of
all prime divisors of any such \(R\) is at most
\(25\log R/2^{192}\). Indeed \(w(t)<0.385\), the
sum of log primes dividing \(R\) is at most \(\log R\),
and the [weight mass](cubic_short.md) exceeds
\(0.016\cdot2^{192}\) before rounding. The ticket
correction preserves the factor 25. The finite
sampler's failure probability is charged separately.
This divisor estimate is unconditional for the
weighted prime distribution.

For \(s=1\) there are at most four orientations at
two. This includes even squarefree \(q\), when
\(j\ge2\) is impossible. Let \(C\) bound the number
of choices of signed auxiliary for each \(k\).
The union over 32 draws and all \(S=7,766,338\)
screened positions is at most
\[
 U(H,C)=32 S C\,4(n+1) H\,
               \frac{25(m-2)\log2}{2^{192}} .
\]
The main menu has \(C=98\), comprising \(-1\),
the 96 positive auxiliaries, and the special
near-square choice below. Even every signed
squarefree choice with \(q\le2^{29}\) has \(C\le2^{30}\).

For \(1\le s\le2^{32}\) each odd prime in \(s\)
costs at most two orientations, independent of
its exponent, by Hensel lifting. A prime dividing
\(q\) exactly once gives no such root modulo its
square. Thus the extra multiplier on the union
is at most
\(\sum_{s\le R_0}2^{\omega(s)}
 \le\sum_{s\le R_0}\tau(s)
 \le R_0(1+\log R_0)<24\cdot2^{32}\)
for \(R_0=2^{32}\). Here \(s\) can be selected
**after** seeing the cofactor. Alternatively,
for any squarefree subproduct of the other 31
distinct unit prime arguments in place of \(s^2\),
condition on them first. The total orientation
multiplier across all subsets is at most \(3^{31}\).

| Maximum denominator bits | Signed choices | Basic union | With a fitted square through \(s=2^{32}\) |
| ---: | ---: | ---: | ---: |
| 192 | 98 | \(2.85\cdot10^{-27}\) | \(2.94\cdot10^{-16}\) |
| \(n+32\) | 98 | \(4.93\cdot10^{-21}\) | \(5.09\cdot10^{-10}\) |
| \(n+32\) | \(2^{30}\) | \(5.41\cdot10^{-14}\) | 0.00557 |
| \(2^{40}\) | 98 | \(1.64\cdot10^{-17}\) | \(1.69\cdot10^{-8}\) |

At \(H=n+32,C=98\) the separate subproduct
bound is 0.000003045. These probabilities refer
to the existence of **any** indicated small coefficient
with a random shared bank on the actual fixed mask.
They give no restriction on an unrestricted large
square removed adaptively. They also do not require
a prime-density model for the candidates.

### An auxiliary with a known real unit

Choose \(q=\mathrm{sf}(2k)\) and \(A^2=q(N+1)\).
Then \(q\mid A,\ D=qN=A^2-q\) and
\(U=(A+\sqrt D)^2/q\) is an integral norm-one
unit with integral inverse. This choice can itself
have extra local obstructions at the factors of
\(q\) and at \(\ell\). Even when available, the
rational coordinate of \(U\) is \(2N+1\), and
\((\sqrt D)^2=0\bmod N\), so every signed unit
jump preserves \(a\bmod N\).

For \(w=a^2-Dc^2\ne0\), multiply by a power of
\(U\) to bring the absolute first embedding into
\([\sqrt{|w|/U},\sqrt{|w|U}]\). The conjugate
has the complementary size. For positive norm
this gives \(|c|\le\sqrt{w/q}\), and for negative
norm \(|c|\le A\sqrt{|w|/(qD)}\). In the union
calculation \(|w|<2^{n+64+m-2}\) even with
the fitted square, so after reduction
\(|c|<2^{n+32}\). The transformation is unimodular,
preserving primitivity. At every prime dividing
\(M\ell\), if the new \(c\) vanished so would the
new \(a\), impossible. A zero coordinate is
excluded by \(\ell\mid w,\ \ell\nmid D\) and
primitivity. Hence the bound covers **unlimited
initial height** for this auxiliary.

There are also exact gaps for any \(q\mid A,\ A\ge2\).
The smallest possible absolute negative norm is
\(2A-q-1\), attained at \((A-1,1)\). Any positive
norm outside the square and \(q\)-times-square
classes is at least \(2A+q+1\). To prove these
claims suppose \(|w|\le2A-q-1\) on the negative
side or \(w\le2A+q\) on the positive side.
The embedding bounds give \(|c|<2A/q\) in
both cases. Take nonnegative coordinates.
At \(c=0\) or \(a=Ac\) the norms are the two
exceptional classes. For \(1\le c\le2A/q-1\),
\(a\le Ac-1\) implies
\(-w\ge2Ac-qc^2-1\ge2A-q-1\) by concavity.
At \(a\ge Ac+1\) the positive gap follows immediately.
For either target sign, a solution of
\(a^2-Dc^2=\pm\ell Y^2\) therefore needs
\(|Y|\ge\sqrt{(2A-q-1)/\ell}>2^{83048105}\).
The fresh argument cannot divide \(q\).

## Measurements and decision

~~~sh
/usr/bin/time -l nice -n 15 python3 -B root_descent.py
/usr/bin/time -l nice -n 15 python3 -B root_descent_check.py
~~~

The [factor-free controls](root_descent.py) used
the 25 distinct TF64 survivors at exponents 7, 9,
11 and \(k\le64,\ k=1\bmod3\). All retained cases
went through Lucas proof and each prime through
independent U-ladder replay. Factorization was
used only for label and local checks, except for
the publicly known small multiplier in the
complementary-class version.

| Method | Retained | Primes recovered of 19 | Work | Milliseconds |
| --- | ---: | ---: | --- | ---: |
| Uniform | 25 | 19 | 25 proofs attempted | 0.109 |
| TF997 | 19 | 19 | trial primes through 997 | 0.194 |
| Direct signed powers | 19 | 19 | 101 powers | 0.160 |
| One centered swap | 0 | 0 | 1,010 coefficients | 1.048 |
| Up to eight swaps | 1 | 1 | 1,702 coefficients | 1.321 |
| Eight plus known class | 4 | 4 | 1,648 coefficients | 1.484 |
| Conic box | 19 | 19 | 16,879 square tests | 1.946 |

The incomplete variants lose 19, 18 and 15 primes.
Their failure cannot exclude candidates. The box
uses the classical Holzer bounds for a soluble
diagonal ternary quadratic form with pairwise
coprime squarefree coefficients. These hypotheses
hold on target primes. The bounds give
\(|Y|\le\sqrt{|D|}, |Z|\le\sqrt\ell\).
Both are nonzero by the square classes and
\(|Y|<N\) at a target prime. On an insoluble
request just the first \(Z=1\) interval requires
over \(2^{166096306}\) individual square tests at
target size. On a composite the box need only
verify any proposed fraction; missing one cannot
hurt prime retention. The literal scan cannot
meet the pricing threshold. Direct powers, TF997
and the box all gave descriptive enrichment
\(25/19\) at full recall on this reused pool.
There is no independent yield estimate from it.

Across all 125 requests, 62 positive and 63 negative,
the box matched all 108 locally soluble inputs.
The three shorter methods answered 52, 67 and 77.
The audit covered 3,710 orientations with 375 full
CRT comparisons and ten proper gcds. Of the unit
cases 1,540 had a nontrivial square part and 202
provided a direct square-class fraction. The positive
form test verified 71,760 nontrivial values and
1,560 planted complementary vectors.

The [independent arithmetic checks](root_descent_check.py)
matched the agent's 66,142 near-square points on
293 parameter pairs, with 563 negative and 591
positive threshold equalities. In 90,304 rectangular
examples 530 unit reductions were exercised.
The spacing check covered 336 grids, with 118
primitive points under the strict bound. Enlarging
the allowance to \(4M\sqrt{|D|}\) gives 1 and 5
at denominator one for \(D=-127,M=4\) in the same
orientation. Dropping the orientation gives 10
and 15 at denominator one for \(D=175,M=25\).
The square-part sum through 256 was 1,065 with 405
independent modular root counts. The agents checked
the local criteria, real unit gaps, descent equivalence
and orientation count, and supplied the even shorter
weighted-divisor calculation.

On an Apple M4 with Python 3.14.6 and NumPy the
final pair used 0.56 CPU seconds, 0.64 summed wall,
under 35 MiB peak RSS. Earlier runs and the original
sampling regression check added 0.56 CPU seconds.
An agent's independent norm census used another 0.05
CPU seconds. No new ranking data or target-sized
arithmetic. The original budget requires 2.15798
seconds per reached square under Dirichlet GRH and
the joint prime model, or 3.77798 seconds with the
additional rough-factor assumptions. The first small
orientation is affordable. A complete generator
within that allowance remains open. Keep the direct
estimate of 325,150 T4-years for 50% through replay.
