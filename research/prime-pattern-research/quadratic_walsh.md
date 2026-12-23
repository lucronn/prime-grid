# Can projections of all input digits find a prime?

## Protocol · 2026-12-18

Return to the [one-coordinate experiment](quadratic_fiber.md).
Give a predictor any wheel-rough \(A\) and an arbitrary-step
block of \(2^{85500000}\) consecutive progression indices
for \(\beta=Z/(hL)\) inside the original interval. Sample
the index uniformly and apply the original gcd check.
Fix the predictor's random coins. A leaf may query arbitrary
adaptive XORs of input digits. Give every method the same
pre-existing factor information. Measure a **uniform upper
bound** on a fixed slot's prime probability at any nonempty
leaf, before examining any target labels. Charge combined
transcript rank across the entire shortlist, including the
all-fail path if only binary outcomes are retained.

* Expand the Selberg square in centered forbidden-root
  indicators. Test the coefficient estimate
  \(3^{\omega(d)}g(d)/G\) for every nonconstant reduced
  denominator \(d\). Require agreement with a direct CRT
  table, including missing supports and one-root cases.
* Test the prime-researcher deletion lemma for arbitrary
  binary affine spaces of codimension \(r\): delete at
  most \(2r\) positions, bound every remaining Walsh factor
  by its larger magnitude and pay no additional multiplier.
  Compare against direct sums on all small affine spaces,
  test a one-position-per-equation shortcut as a negative
  control and bound the summed error by binary transitions
  of the reduced fractions. Include large common primes and
  step factors. Try ranks of 100,000, 1 million, 10 million
  and 15 million, and raise the sieve cutoff where justified.
  Retire any tested transcript class whose upper bound for
  ten attempts is below 50%, also report the nine-test cost.
* Try nonlinear input aggregates. For adaptive parities of
  bounded-degree binary polynomials test repeated differences
  of the additive character and a prefix count with the same
  transition bound. Quantify the cost of small leaf mass.
  Check the norm formula by direct cubes on short inputs.
  Target nontrivial bounds at degree two through six. Include
  the original gcd law, with a separate population statement
  if a pointwise guarantee requires further assumptions.
* For a positive route, investigate direct aggregate parity
  recovery from the normalized four-square shell. Treat the
  projection of its **unknown solution set** as a separate
  problem from queries on known input digits. Require
  computation of any proposed observation from the fixed
  inputs, charge rejected states and compare with direct
  square pairs on the existing small shells. A supplied
  solution list cannot establish a speedup.

Use integer or rational target bounds, one low-priority
CPU thread for small controls, no GPU or Colab, new
prediction holdouts or target-sized powers. Keep the
same proof and independent replay prices.

### Fixed-input lift protocol before measurement

For the positive route, start from the prime-researcher suggestion
to fix just the canonical dyadic seed \(r=\lambda\bmod h\).
Both target equations then give linear congruences for
\(t=(\lambda-r)/h\) modulo \(h/2,h\), respectively. Use
\(X=h^2 T^2,\ h=8T^2\) at the intended scale. Test a
four-dimensional lattice translated to each signed slope.
Charge reduction and empty states. Use full seed enumeration
at \(T=1,2,4\) on representative \(A=h^2\alpha-1\) and
\(Z=h\beta\) blocks, and independent direct square-pair
counts. Check every residue lift in the two smaller cases.
Verify that three distinct completions with two fixed
coordinates would violate a planar area bound. Estimate
large-instance collisions, including skew lattices, and the
information needed to predict a useful seed. The input to
the full replay is just \(A,Z\), together with the scale.

### Refinements after the first calculations

The initial individual-bit model admits an extension by
deleting two information sets of the affine row space.
Use a separate whole-tree bound at 20 million XORs,
with primes through \(2^{210}\) omitted. The first
Walsh replay had a missing local weight for a prime
above the cutoff and an off-by-one in the phase of a
binary difference. Recheck all absent supports and
difference orders after correction.

A small input gave two true completions of one seed.
Before tightening the target collision estimate, check
this example and count the two-completion obstruction
using relative norm ideals in the eighth cyclotomic
ring. Try to halve the necessary low precision for
**uniqueness** by extracting a balanced common divisor.
Test the dyadic conic sums, singular cases and frequency
axes, the projected wheel, the determinant and the
skew bound on small inputs. Distinguish uniqueness at
a lower precision from a working inversion there.

## Uniform affine selection bounds

Write \(n_0=85500000\), let \(x\) be the binary index in
the block, and use the [same candidate and progression
constants](quadratic_fiber.md). Conditional on \(A\) and a
nonempty transcript, the pre-gcd index is uniform on an
affine binary space. Selection may depend on the transcript
and on all of \(A\). The only test feedback included is a
binary success or failure. On the all-fail path the list is
fixed by the observations and random coins. Apply the union
bound to that list. Additional numeric residues from a failed
test would be extra observations.

The following per-leaf bounds give the predictor every
allowed answer at zero extraction cost. The [certificate](quadratic_walsh.py)
uses the original arbitrary-step Euler overhead below 10.648,
gcd survival above 0.91378 before the extra restrictions,
and \(G\ge(0.3115w\log2-1)/10.648\) for \(Y=2^w\).
The last column uses 1 ms per doubling, 6.6899224 ms per
square, one independent replay, 75 reserve days and 1 ms per
slot. It charges the minimum full tests from the union bound.

| Adaptive XOR rank at most | \(w\) | One prime, upper | Nine attempts, upper | Tests for 50%, lower | T4-years, lower |
|---:|---:|---:|---:|---:|---:|
| 100,000 | 500,000 | 0.000107940 | 0.09715% | 4,633 | 359.30 |
| 1,000,000 | 500,000 | 0.000107940 | 0.09715% | 4,633 | 359.30 |
| 10,000,000 | 500,000 | 0.000108635 | 0.09778% | 4,603 | 356.98 |
| 13,000,000 | 500,000 | 0.000119613 | 0.10766% | 4,181 | 324.27 |
| 15,000,000 | 500,000 | 0.000198333 | 0.17850% | 2,522 | 195.71 |
| 17,000,000 | 360,000 | 0.005845334 | 5.26080% | 86 | 6.94 |

### Center the sieve before summing frequencies

Take the same split sieve primes, omitting factors of the
progression step. For root indicator \(X_p\), fraction
\(f_p=r_p/p\) and \(g_p=f_p/(1-f_p)\), put
\(\eta_p=(f_p-X_p)/(1-f_p)\). Under the uniform CRT measure
\(E\eta_p=0,\ E\eta_p^2=g_p\). The unsquared Selberg
polynomial and its square are
\[
 W=G^{-1}\sum_{j\le Y}\prod_{p\mid j}\eta_p,\qquad S=W^2,
\]
on the squarefree support. Expanding gives the original
divisor coefficients. \(S\) equals one on primes in this
family, is everywhere nonnegative and has mean \(1/G\).

For a normalized nonconstant Fourier coefficient at reduced
denominator \(d\), only \(d\le Y^2\) composed of distinct
sieve primes is possible. Expand the two supported indices.
At primes outside \(d\) the index memberships must coincide
by centering. Their common part \(u\) contributes \(g(u)\),
summing to at most \(G\). At a prime of \(d\) the three
remaining membership choices are \(10,01,11\). The first two
give at most \(g_p\) by summing the forbidden residues and
the last gives at most \(E\eta_p^2\). Thus
\[
 |\widehat S(a/d)|\le3^{\omega(d)}g(d)/G
 \le \frac{6^{\omega(d)}}{dG}
 \exp\left(\frac{4w}{25(B-2)}\right).
\]
This removes the earlier harmonic sum over repeated
denominators. All CRT calculations on this page at target
size are analytic. The immense sieve is only a majorant.

### Two information sets

Let \(C\) be the space of query rows of dimension \(r\)
and \(z\) any member of the affine leaf. The characteristic
function \(\Phi(\theta)=E[e^{2\pi i x\theta}\mid\text{leaf}]\)
for the pre-gcd leaf is
\[
 \sum_{c\in C}\prod_{i=0}^{n_0-1} f_i(c_i),\qquad
 f_i(b)=(-1)^{b z_i}\big(1+(-1)^b e^{2\pi i2^i\theta}\big)/2 .
\]
Here \(x\) in the exponential denotes its integer value.
Choose \(r\) coordinate positions \(I\) on which projection
identifies the rows uniquely, and write \(C=(u,Lu)\).
Group the product on \(I\) by \(Lu=y\), getting \(g(y)\).
Its unnormalized Walsh transform on the image of \(L\)
has modulus one everywhere. Indeed it samples the product
of \(f_i(0)\pm f_i(1)\), each of modulus one. Parseval
gives \(\sum_y|g(y)|^2=1\). Apply Cauchy to the remaining
product and choose an information set \(I'\) of the image
on the other positions. The squared magnitudes there sum
to one since \(|f_i(0)|^2+|f_i(1)|^2=1\).
Consequently, for **one fixed set** \(E=I\cup I'\),
\[
 |\Phi(\theta)|\le
 \prod_{i\notin E}\cos\left(\frac{\pi}2\|2^{i+1}\theta\|\right),
 \qquad |E|\le2r .
\]
There is no exponential prefactor. Deleting only the first
information set fails already for \(x_0=x_1,\theta=1/3\).
The index is 0 or 3, and the remaining factor is below one.

### Sum over denominators

For \(2^{j-1}<d\le 2^j\), all reduced odd-denominator
fractions have spacing at least \(2^{-2j}\). Each binary
prefix of \(2j\) digits contains at most one. A change of
digit at positions one and two of a shifted fraction makes
the corresponding factor at most \(\rho=\cos(\pi/8)<0.924\).
Take \(L_j=\lfloor n_0/(2j)\rfloor\) disjoint blocks of
length \(2j\), keeping \(2j-1\) transitions in each.
A dyadic shift permutes the fractions in a bin because
their denominators are odd. A block with \(e\) deletions
has sum of \(L_j\)-th powers at most
\(2^{1+e}(1+\rho^{L_j})^{2j}\) by summing over the first
digit and the independent change bits of the prefix. Hölder
over the blocks gives
\[
 \sum_{a/d\ {\rm in\ bin}}|\Phi(a/d)|
 \le 2^{1+2r/L_j}(1+\rho^{L_j})^{2j}.
\]
In particular the cost of deletions is diluted by the
number of disjoint blocks.

After multiplying by \(1/d\), bound this by
\(4q^j(1+2^{-70})\) for \(26\le j\le4096\) using
\(q>2^{-1+4r/(n_0-8192)}\). The exact choices of \(q\)
in the table order are 0.502, 0.517, 0.692, 0.763,
0.814 and 0.868. The sums without and with \(6^{\omega(d)}\)
are bounded, apart from the tiny correction, by
\[
 V=\frac{4q^{26}}{1-q},\qquad
 H=\frac{6V(1-q^{25})}{1-6q^{25}} .
\]
Indeed \(\omega(d)\le\lfloor(j-1)/25\rfloor\). For the
larger bins, use \(6^{\omega(d)}\le2^{13j/125}\). The
certificate checks
\[
 \frac{4r}{n_0-4w}
 +\frac{2(0.924)^{\lfloor n_0/(4w)\rfloor}}{\log2}
 +13/125<19/20 .
\]
The tail is at most \(\sum_{j>4096}4\cdot2^{-j/20}<2^{-190}\).

For gcd loss take all primes of \(A\) through \(Y^2\)
in the same enlarged frequency sum, using only \(V\).
A step divisible by such a prime either removes the whole
leaf or costs nothing at that prime. For a larger prime
use 4,096-bit blocks in the same argument. Each prefix
contains at most \(2p/2^{4096}\) of the fractions \(a/p\).
After dividing by \(p\) this gives at most
\(2^{2-4096+2r/\lfloor n_0/4096\rfloor}
(1+\rho^{\lfloor n_0/4096\rfloor})^{4096}\) per prime.
Even \(2^{23}\) such primes cost less than \(2^{-100}\).
Finally divide \(1+H\) with the indicated inflation on
\(H\) by \(G\) and the remaining gcd survival. This gives
the table with all error terms included.

## A whole-tree bound at rank 20 million

Here average the prime numerator over leaves on a uniform
pre-gcd block, then divide by unconditional gcd survival.
This argument allows exceptional leaves of small acceptance.
Use \(w=100000\), drop split primes through \(2^{210}\)
and start at \(j=211\). The same geometric bound uses
\(q=0.96\), replacing 25 by 210 and 26 by 211 in \(H,V\).
The remaining centering and transition corrections together
are below a factor 1.02 on \(H\).

For completeness put \(T=2^{210},\ t=1/(2(\log T+3))\).
The omitted split product \(P_1P_7\) at one through \(T\)
is at most \(e\) times the full product at \(1+t\).
Indeed its logarithmic derivative is bounded by
\(2\sum_{p\le T}\log p/(p-1)\le2(\log T+3)\).
Use \(\sum\log p/p\le(\log(T!)+\vartheta(T))/T\),
\(\vartheta(T)\le2T\log2\) by the central binomial
coefficient on successive dyadic intervals, and
\(\sum_{m\ge2}\log m/(m(m-1))\le\zeta(2)\) by telescoping.
The integral upper bound on \(\log(T!)\) gives the stated
constant. At \(s=1+t\) the full product is
\(\zeta_{\rm odd}(s)L(s,\chi_2)/\zeta_{\rm odd}(2s)\)
by Euler factors. The character partial sums have absolute
value at most one and \(\zeta_{\rm odd}(s)\le(1+t)^2/(2t)\).
Including the odd square product, step and \(A\)-factor
charges gives overhead below 580. The resulting probability
is at most **29.403% for nine attempts**, **32.670% for ten**.
The union bound requires at least 16 full attempts for
50%, or over 1.52 T4-years at the assumed 1 ms rate.

## Nonlinear aggregate tests

Consider adaptive queries that each return a polynomial
over the binary field of degree at most \(s-1\) on the
index bits. A depth-\(r\) leaf indicator expands as an
average of polynomial signs of the same degree, including
the signs from the specified answers. This identity holds
even for dependent tests. For a nonconstant CRT frequency
\(x\), repeated Cauchy or the Gowers norm inequality bounds
its correlation with any such sign by
\[
 \|e^{2\pi i x\,\mathrm{val}(\cdot)}\|_{U^s}=
 \prod_i \left(1-\frac{1-\cos(2\pi 2^{i+s-1}x)}
                              {2^s}\right)^{1/2^s}.
\]
To see this, the polynomial phase disappears in the
\(s\)-fold difference. On one input bit the difference of
the integer digit vanishes unless all \(s\) shifts have
a one there. In that case it equals \(\pm 2^{s-1}\).
The average factors across independent bits.

A binary transition now costs at most
\(\exp(-1/4^s)\). In each \(2j\)-bit prefix the two
\(j\)-bit halves must each contain a transition since
a nonzero fraction with odd denominator through \(2^j\)
has distance greater than \(2^{-j}\) from an integer,
also after dyadic shifts. Put \(x=L_j/4^s\) in the
next estimates. The same block Hölder argument bounds
the sum in the bin by
\[
 2(1+e^{-x})^{2j}\min(1,(2j)^2 e^{-2x}).
\]
The second bound counts a pair of required transitions.
For \(x\ge16,\ j\le2200\) its base-two logarithm is at
most \(27-2x/\log2\). In the remaining ranges
\(x\ge1.18,2,4\) use the respective upper bounds
\(0.39,0.19,0.03\) for \(\log_2(1+e^{-x})\).

Use \(w=1100\). After the multiplier \(2^{1-112j/125}\)
for a centered coefficient, the worst exponents are
as follows. Sum fewer than \(2^{12}\) bins and charge
all \(2^r\) leaves against the frequency error. The
constant terms sum with their actual leaf probabilities.
The combined relative error is below \(2^{-15}\) even
with the centered coefficient correction. The same
single-leaf calculation works conditional on a given
pre-gcd leaf of mass at least \(2^{-r}\) in the numerator.
The population result uses unconditional gcd acceptance.

| Maximum polynomial degree | Worst bin | Exponent upper | Decision depth |
|---:|---:|---:|---:|
| 2 | 1466 | −2600.18 | 2572 |
| 3 | 733 | −1286.10 | 1258 |
| 4 | 367 | −629.05 | 601 |
| 5 | 183 | −300.52 | 272 |
| 6 | 164 | −135.10 | 107 |

All five whole-tree caps are **44.345% for nine attempts**
and **49.273% for ten**. The one-year rejection uses the
modeled prices and reserves. Query answers are free even
for dense expressions. The bounds do not apply to an
arbitrary joint nonlinear function of higher degree.

## Checks

Run [quadratic_walsh.py](quadratic_walsh.py) with the
[one-core command](quadratic_prefix.md). The centered
and original weights agreed on 2,450 CRT inputs. All
2,440 frequency checks passed, including 638 absent
supports. The affine check covered all 464 row spaces
in dimensions one through five, 2,823 leaves and 50,814
frequency comparisons. Removing only one information set
failed 4,280 times. A separate prime-researcher check
used 108 leaves in dimensions three to nine and 3,672
frequencies with 128 negative-control failures. Literal
binary cubes checked 246,784 averaging terms. Toy complex
checks use floating tolerances. The target calculations
use rational inequalities and integer counts.

The [fixed-start lift](quadratic_lift.md) investigates
the low digits of an actual solution.
