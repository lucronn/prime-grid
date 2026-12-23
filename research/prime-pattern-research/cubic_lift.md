# Can a fast auxiliary lift recover the target scalar?

## Protocol · 2026-12-16

A root in the [cyclotomic quotient](cubic_period.md)
still requires a scalar projection. A different
approach uses quadratic-precision Hensel steps in a
small auxiliary characteristic, then tries to transfer
one of the branches to \(N=k2^n-1\).

* For an irreducible homogeneous challenge
  \(F(A,B)=d(A^3-3AB^2)-hB^3\), quantify the height
  needed to keep a root modulo both \(M\) and \(N\),
  for arbitrary coprime moduli. Test the prime-researcher
  agent's proposed obstruction at \(M=2^n\). Handle
  balanced rational reconstruction separately from a
  full-size integer output. Analyze the integral period
  equation at 2, including its bad index primes.
* Permit any precomputed pair \(A(k),B(k)\) of degree
  at most \(D\) with integer coefficient magnitudes
  below \(2^H\). Use \(k=2^{-n}\bmod N\) and the actual
  pairwise coprime TF28 supply to bound the number of
  whole positions that can receive a verified root.
  Include the case in which the cleared expression
  vanishes over the rationals. If every successful
  output retains the auxiliary root modulo \(2^m\),
  seek a sharper bound by interpolation at the
  successful multipliers themselves. Allow arbitrary
  selection among precomputed branches. Compare
  \(D=0,1,8,64\) and \(H=n,2n\) with one challenge
  and all 37 possible adjustments. Distinguish a
  small possible set of hits from a prime probability.
* Use the same split prime conductors and pair
  orientations as the period check. On all 25 reused
  TF64 positions, try every simple 2-adic branch of
  the integral depressed period equation, when one
  exists. Include a version based on a different
  auxiliary prime chosen as the first split prime
  above 3 avoiding the index and conductor. Lift to
  at least \(n\) bits, try the least nonnegative
  representative, the centered one and a balanced
  rational reconstruction. Require a directly
  verified root, and measure eligible prime recall
  and false passes against the true local labels.
  Check at \(n=7,9,11\) with the original multipliers
  and compare with a complete search for roots on the
  small prime factors. Treat any conductor dividing a
  candidate and every degenerate case explicitly.
* Independently test the shared-output bound with
  synthetic polynomials and intentionally planted
  whole roots, including a zero denominator and a
  common multiple of \(k2^n-1\). Price a full-width
  proposal with the previous proof, replay and
  overhead assumptions. Preserve the unused holdouts,
  running no target-scale lifts or GPU calculations.

### Choices before measurement

Use \(g(U)=U^3-3mU-mx\) for the integral period,
with \(m=D\bar D\), \(x=D+\bar D\). This form needs
a separate coefficient bound because \(mx\) can be
larger than the coefficients for \(Y\). For each
conductor and orientation use all simple roots at 2,
and at the first rational auxiliary prime above 3
coprime to \(mxy\) with trivial cubic character. Take
the least positive power \(M\) of this prime with
\(M\ge2^n\). Try rational reconstruction with numerator
and positive denominator at most
\(\lfloor\sqrt{(M-1)/2}\rfloor\), both signed integer
representatives, and the degree-two projector
\((U^2+uU+u^2-3m)/(3u^2-3m)\) using both coefficient
representatives. Test the projector by idempotence,
trace one and the scalar equation for \(\mathrm{Tr}(UE)\).
Include a determinant divisibility check as proposed
by the prime-researcher agent.

Use all 16 characters on all 25 controls, recording
recall on globally admissible prime inputs and false
passes on the globally admissible composites. Treat
a missing simple branch as a failed proposal, exclude
and count a shared auxiliary prime separately. Verify
every global and local prediction on this grid.
Use the earlier TF997 and uniform proof comparison
on the same candidate pool. These are algebraic tests,
with no new training or ranking data.

For shared outputs use 16 characters at each of the
three exponents on the TF64 pool. Plant roots on all
eligible subsets through size three by CRT and also
preserve a dyadic congruence where available. For
every degree through four include signed random
coefficient pairs at seed 20261216 and multiples of
the modulus polynomial. Test the interpolation bound
directly including repeated factors. At the target,
quote the cap for one output pair per possible
adjustment, and allow all branches separately.

### Refinements after the simple-root check

The ordinary 2-adic branch produced no prime hits.
For a split field use the derivative of the simple
even root and the square root \(9my\) of the
discriminant to recover the two odd roots, allowing
one more precision bit before division by two.
Compare all three scalar representatives and rational
reconstructions. Keep the projector check on the
simple root with unit derivative. Record collisions
when odd branches coincide modulo \(2^n\).

The first shared-output run mainly exercised the
degree-zero interpolation bound. Add positive-degree
controls using all sets of four eligible positions
at one exponent, with a half-precision-unit slope
\(2^{n-1}\) when the four multipliers have identical
parity and \(2^n\) otherwise. Verify the exact
valuation loss from the four interpolation denominators.
Add a separate raw unsieved repeated-factor control,
since the 25 baseline positions had none.

## Scalar and projector constraints

Here \(m\) is the conductor. Write \(M\) for the
auxiliary modulus and \(h=\log_2 M\). It is coprime
to \(N\). Each short-bank conductor with a fresh
prime above the sieve has \(m<2^{200}\),
\(0<|x|<2^{101}\), \(0<|y|<2^{101}\), so
\[
 g(A,B)=A^3-3mAB^2-mxB^3,\qquad
 |g(A,B)|<2^{302}\max(|A|,|B|)^3
\]
for a nonzero pair. This integral form is irreducible
over the rationals by the distinct conjugate periods
in the [preceding calculation](cubic_period.md).
If it vanishes modulo both \(M\) and \(N\), its
nonzero integer value has absolute value at least
\(MN>2^{h+n-1}\). Even allowing both magnitudes up
to \(\sqrt M\) requires \(h>2n-606\). This rules
out balanced reconstruction at \(M=2^n\).

A rank-one projector has a stronger restriction for
ordinary integer lifts. Write \(E=a+bU+cU^2\) in
the cubic field. If multiplication by \(E\) is a
rank-one projection modulo \(M\) and modulo \(N\),
then its nonzero determinant is divisible by
\(M^2N^2\). On each prime-power component choose
bases of the image and kernel and lift the basis
matrix with unit determinant locally. Two columns
are multiples of the full prime power, giving the
squared factor. The simple-root projector used here
has rank one by polynomial CRT at the auxiliary
modulus. At the target, idempotence and trace one
force rank one since every residue characteristic is
greater than three.

If each absolute coefficient is at most \(M\), every
conjugate has magnitude at most
\(M(1+2\sqrt m+4m)<2^{h+203}\) by \(|U_i|\le2\sqrt m\).
Thus \(2(h+n-1)<3(h+203)\), or **\(h>2n-611\)**.
This also works for coefficients of size \(M\) in
the three-period basis, since their conjugates are
bounded by \(m\). The agent derived the determinant
obstruction independently of the scalar lift.
An algorithm dropping the auxiliary congruence or
using larger coefficients requires a different test.

### All dyadic scalar branches

At 2 the integral period equation reduces to
\(T^3+T+1\) when \(x\) is odd, and to
\(T(T+1)^2\) otherwise. The first is irreducible.
The second has a simple even root, so the cyclic
field splits completely there. For that even root
\(e\), deflate the polynomial by \(T-e\). The
remaining discriminant is \(12m-3e^2\), and
\[
 (3(e^2-m))^2(12m-3e^2)=81m^2y^2.
\]
The denominator \(3(e^2-m)\) is odd. Using one
extra bit, compute \(\delta=9my/(3(e^2-m))\)
and divide \(-e\pm\delta\) by two. This recovers
the two other field branches even when they are
indistinguishable modulo the initial power of two.
It does not enumerate the additional finite-precision
solutions at the singular residue.

### Measured transfers

Run [python3 -B cubic_lift.py](cubic_lift.py).
Of 400 conductor/input checks, 261 had nonzero global
labels. The remaining 139 included 111 prime cases
and 28 composite cases. Eight composites had roots
locally everywhere. No control shared its auxiliary
prime or met a bad index. Four of 16 fields split at
two, covering 30 prime cases and four composites.
The odd auxiliary was available for every field.

* The simple dyadic lifts retained zero primes. All
  12 lifted triples at the three precisions gave
  distinct branches, still retaining zero primes.
  Both projector representatives and the balanced
  scalar reconstruction failed on every eligible
  input with either auxiliary choice.
* The least and centered odd lifts both found the
  same one prime case, \(m=403,\ x=-37,\ N=127\),
  with \(u=981\bmod47^2\). Here
  \(g(981,1)=47^2\cdot127\cdot3361\). Prime recall
  was \(1/111\), with zero of 28 composites retained.
  These figures refer to repeated algebraic queries
  on just 25 positions. They provide no independent
  estimate of enrichment or transfer to the target.
* The shared lift bank took 2.33 ms and attempts
  1.15 ms. On the underlying 25 TF64 positions,
  uniform and TF997 both found 19 primes with proof
  and independent replay in 0.147 and 0.304 ms.
  TF997 removed the six composites.

## How many positions can use shared data?

Let \(W=2^n\), and let an output pair \(A(k),B(k)\)
have integer coefficients of magnitude below \(2^H\)
and degrees at most \(D\). Set \(d=3D\), \(G=g(A,B)\)
and
\[
 T=W^dG(1/W)=g(W^DA(1/W),W^DB(1/W)).
\]
For every success with unit denominator,
\(N_k=kW-1\) divides \(T\), since \(k=1/W\bmod N_k\).
If \(T=0\), irreducibility forces both arguments to
be zero as integers. Then the denominator vanishes
at every position modulo its candidate, ruling out
any success. Otherwise
\[
 \log_2|T|<L=3(Dn+H+\lceil\log_2(D+1)\rceil)+302.
\]
All successful TF28 moduli are pairwise coprime.
Hence their count \(s\) satisfies \(s(n-1)<L\).

Suppose also \(2^j\mid G(k)\) at every success. If
there are more than \(d\) successes choose any
\(d+1\) of them for Lagrange interpolation of \(G\).
The denominator at \(k_i\) has 2-adic valuation
\(\sum_{a\ne i}v_2(k_i-k_a)\le28d\). Every coefficient
of \(G\), hence also \(T\), is divisible by
\(2^{\max(0,j-28d)}\). Thus
\[
 s\le\max\left(d,
 \left\lfloor\frac{L-1-\max(0,j-28d)}{n-1}\right\rfloor\right).
\]
Here \(H,j\) are integers. The same reasoning works
for the cleared \(Y\) equation with the stated
coefficient allowance. Selection among several
precomputed pairs costs the sum of their caps.

| Degree | \(H=j\) | No auxiliary condition | Retained, one pair | 37 pairs | 37 choices × 3 branches × 2 representatives |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | \(n\) | 3 | 2 | 74 | 444 |
| 1 | \(n\) | 6 | 5 | 185 | 1,110 |
| 8 | \(n\) | 27 | 26 | 962 | 5,772 |
| 64 | \(n\) | 195 | 194 | 7,178 | 43,068 |
| 0 | \(2n\) | 6 | 4 | 148 | 888 |
| 1 | \(2n\) | 9 | 7 | 259 | 1,554 |
| 8 | \(2n\) | 30 | 28 | 1,036 | 6,216 |
| 64 | \(2n\) | 198 | 196 | 7,252 | 43,512 |

These caps apply already to the first fresh challenge
with no adjustment or one of 18 pivots in either
orientation. Even the last bank can produce a verified
root on at most 0.561% of positions. This is a count
of possible successes, not a bound on how many are
prime. A method exploiting those few hits needs
independent evidence of a prime bias. At the modeled
product price, six three-product verifications alone
consume about 0.1204 seconds of the 1.75138 seconds
per request, before preparation, extraction or any
fallback. The balanced and full-width projector
proposals have exactly zero target recall at \(h=n\)
under the stated bounds.

### Independent and planted controls

Run [python3 -B cubic_lift_bound.py](cubic_lift_bound.py).
The 8,471 checks included 469 constant CRT plants,
25 linear four-position plants, 48 identically zero
specializations and nine repeated-factor controls.
The first linear design used a constant denominator,
so clearing \(W\) also supplied extra powers of two.
With denominator \(k\), the one common-parity group
lost a bit of precision as predicted. For example
the slope can differ from the even root by \(2^{n-1}\)
if the intercept cancels this on the chosen parity.
Direct checks gave 1,056 total whole hits and 505
cases above the interpolation degree.

The unsieved repeated-factor follow-up found no regular
positive in the original grid. For a deliberate test
use \(6655=5\cdot11^3\) and conductor 337 with
\(D=8+21\omega\). Here \(x=-5\) makes the \(Y\) map
singular at five. All nine roots of the regular
**integral period** equation passed, retaining the
entire factor \(11^3\).

Apple M4, Python 3.14.6, NumPy. Final runs used 0.41
CPU seconds and 0.45 summed wall seconds with peak
RSS under 40 MiB. Preliminary timed runs added about
1.14 CPU seconds, plus small untimed control searches.
No target-scale lift, GPU, Colab or new holdout.
Keep the 325,150 T4-year uniform median, including
independent replay. The earlier hypothetical solver
budget includes 76 days of reserve and two 25.72-day
proof paths. None of these transfers meets its required
combination of prime recall and cost.
