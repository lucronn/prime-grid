# Random elliptic curves as a composite screen

## Protocol · 2026-12-16

Unlike the groups in the [power and Lucas experiment](order.md),
the group order now varies in the Hasse interval. A cheap
shortcut would need to remove almost all composites. Test the
stronger claim that even \(2^{40}\) free curve trials per input
give less than 30× fewer full tests for the shared exponent
budget and less than 100× for the larger one.

Use the same two binary populations and 84-bit trial sieve.
Allow an arbitrary input and previous history when choosing
an exponent envelope \(E\) before a fresh random draw.
Start with \(\log_2\operatorname{rad}E\le2^{32}\) or \(2^{68}\).
Count an event if reduction at **any** prime factor is singular,
the parameters fail to be defined or the point is annihilated by
\(E\). Include collisions whose order-killing exponents divide it.
Test two distributions, uniform short Weierstrass point triples
and Suyama's family with a uniform parameter modulo the input.
The score sees only the screen outcomes from these trials.

* Bound the event probability at every individual \(q>2^b\)
  by splitting point orders at \(q^{1/3}\). For small orders
  use group torsion or the degrees of the parameter functions.
  For large orders count the multiples of divisors of \(E\)
  in the Hasse interval and use Deuring's trace formula.
  Start with \(b=2400,6000\) respectively. Account for every
  prime factor of the input and every draw. Handle rare events
  on prime inputs separately.
* Combine with the arbitrary order screen of the preceding study
  on the same progression. Count losses jointly. Use the resulting
  survival bound to evaluate both the actual twelve-test ceiling
  and a conditional full cost through proof and independent replay.
* Check the trace formula by enumerating nonsingular curves and
  reduced quadratic forms for all primes 5 through 37. At primes
  17 through 97 exhaust Suyama parameters, compare affine and
  projective arithmetic at indices 1 through 12, 60 and 420,
  and test the exceptions, order degrees and trace bounds.
  Exhaust Hasse intervals for primes 17 through 4,096 with
  envelopes 420 and \(60\cdot37\). Require exact agreement
  on the divisor dichotomy and count bounds.
* On both signs at \(m=10,12,14\), use all odd \(m\)-bit
  multipliers and trial division through 17. Take one or two
  fresh Suyama draws with exponent 420, seed 20261216, stopping
  at a proper gcd. Keep full zeros eligible. Compare uniform
  prime yield and end-to-end time with the common sieve and
  extensions through 97 and 997. Check labels by trial division,
  strong witnesses and deterministic certificates with replay.
  Require zero missed primes and check the reductions at the
  individual prime divisors. The finite argument must hold
  independently of these implementation controls.

No training or tuning uses these labels. Keep the earlier
confirmation sets reserved.

## Bounds

For the full [binary interval](digit_sieve.md), take
\(m=166096404\), \(N=2^m k\pm1\) and odd \(m\)-bit \(k\).
One sign supplies \(2^{m-2}\) different 100-million-digit inputs.
The estimates also apply inside the long progressions of the
[modular probe study](probe.md). Use \(a\) for the support budget
\(\log_2\operatorname{rad} E\le2^a\). The first two rows use
the preregistered cutoffs. The last two refine the finite bound
by changing the cutoff and the power used to sum divisors.

| \(a\) | \(b\) | \(d\) | Event per prime and draw | Any event on an input with every factor above \(2^b\) | Combined yield ceiling |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 32 | 2,400 | 12 | \(6.652\cdot10^{-24}\) | \(1.013\cdot10^{-6}\) | 29.272× |
| 68 | 6,000 | 24 | \(5.713\cdot10^{-32}\) | \(3.478\cdot10^{-15}\) | 73.180× |
| 32 | 2,152 | 12 | \(7.512\cdot10^{-20}\) | 1.275% | **26.586×** |
| 68 | 4,376 | 21 | \(1.230\cdot10^{-19}\) | 1.027% | **53.926×** |

The event bounds concern **each fixed integer** below \(2^{2m}\)
with no smaller prime divisors. The combined ceilings compare
the expected survivor fraction with the original 84-bit sieve
in any covered primitive progression. They allow both the random
curves and the entire larger [power and Lucas screen](order.md)
on the same input. They grant both screens for free.

### What counts as a trial

Fix the candidate, history and a positive integer \(E\) before
each draw. Every tested index must divide this envelope after
converting comparisons to order tests. Arbitrary prime powers
in \(E\) are allowed. The envelope may change at the next trial.
Take at most \(2^{40}\) trials. The local argument allows \(E\)
to depend even on the input. Conditional on all earlier choices
the random residues are fresh and uniform modulo \(N\), hence
also modulo each \(q\mid N\). No independence across the divisors
is needed. A hit is charged even if it leads to a full zero
instead of a proper gcd.

For the ranking calculation use only hit outcomes and the same
observations as in [probe.md](probe.md). The draw itself and
internal computations are private to the screen. On the generic
path the score sees only misses. Stops and choices visible to
the score must obey the same observation rule. With a short
fixed seed list or exponents chosen after inspecting the current
curve outside the envelope, the uniform bound needs a new proof.

The following two trial laws are covered.

* Choose \(a_4,x,y\) independently and uniformly, set
  \(a_6=y^2-x^3-a_4x\) and use \(P=(x,y)\) on
  \(y^2=x^3+a_4x+a_6\).
* Choose \(\sigma\) uniformly. Put
  \[
   w=\frac{\sigma^2-5}{4\sigma},\qquad
   A=\frac{1-6w^2-3w^4}{4w^3},\qquad X=w^3,\qquad
   B=X(X^2+AX+1).
  \]
  Use \(P=(X,1)\) on \(By^2=x^3+Ax^2+x\).
  This is the Suyama parametrization with the twist specified
  by the point.

Charge a trial at a prime factor if the parameters are undefined,
the curve is singular, or \([E]P=O\) on good reduction.
For a denominator test at \([i]P\), include \(i\). For an
\(x\)-coordinate equality at distinct positive indices \(i,j\)
include \(|i-j|\) and \(i+j\), since equal coordinates give
equal or opposite points. An \(x\)-coordinate zero requires
\([2i]P=O\), and \(x=\pm1\) on the Montgomery curve requires
\([4i]P=O\). Include tested intermediates, normalization factors
and each member of a tested product. For a variable difference
\([j]P\) in differential addition, charge \(2j\) to cover
zero and infinite differences. Other sources of factors such
as unrestricted projective rescalings need separate accounting.

### How frequent is a specified group order?

Let \(q>3\) be prime, \(t=q+1-v\) for a group of size \(v\)
and \(D=t^2-4q<0\). Deuring's formula for the isomorphism
classes with this trace is
\[
 \sum_{\mathcal E}\frac1{|\operatorname{Aut}_{\mathbb F_q}\mathcal E|}
 =H(D)=\sum_{f^2\mid D}
  \frac{\sqrt{|D|}}{2\pi f}L(1,\chi_{D/f^2}),
\]
where only discriminants \(D/f^2=0,1\bmod4\) enter.
This includes trace zero. The normalization follows Theorem 4
and equations (6) and (10) of
[David and Smith](https://arxiv.org/pdf/1108.3539).

Write \(z=\log_2 q\). Sum the first \(|D/f^2|\) terms of the
Dirichlet series by absolute value. The remaining partial sums
of the nonprincipal character are bounded by one period, so
partial summation costs at most one more. Since \(f\le2\sqrt q\),
for \(z\ge84\)
\[
 H(D)\le \frac{\sqrt q}{\pi}\big(2+\log(4q)\big)
                 \big(1+\log(2\sqrt q)\big)
       < \tfrac1{10}z^2\sqrt q .
\]
Every short Weierstrass class has \((q-1)/|\operatorname{Aut}|\)
models by scaling. For each such model there are \(v-1\le2q\)
affine points at these sizes. Thus the triple law gives each
trace probability at most \(2H(D)/q\). The \(q\) singular
models are parametrized by a repeated root and contribute at
most \(2/q\) in total.

For the Suyama law the bad parameters are precisely the zeros of
\[
 \sigma(\sigma^2-1)(\sigma^2-25)(\sigma^2-9)
      (9\sigma^2-25)(\sigma^4-25).
\]
There are at most 13. Indeed \(4w^3(A\pm2)=(1\mp w)^3(1\pm3w)\),
\(4B=w^3(w^2-1)^2(4w^2+5)\) and
\(4w^2+5=(\sigma^2+5)^2/(4\sigma^2)\).
At good parameters
\[
 j=256(A^2-3)^3/(A^2-4).
\]
Each \(A\) has at most eight parameter preimages. For ordinary
\(j\ne0,1728\) there are at most six choices of \(A\), and
the automorphism group has size two. At \(j=0\) there are at
most two choices with automorphism count at most six. At 1728
there are at most three since
\(4(A^2-3)^3-27(A^2-4)=A^2(2A^2-9)^2\), with automorphism
count at most four. Each isomorphism class therefore contributes
at most \(96/|\operatorname{Aut}|\) parameters. Summing gives
at most \(96H(D)\) choices of \(\sigma\). For **either** trial
law the probability of each trace on good reduction is at most
\(10z^2/\sqrt q\).

As a control, every good Suyama group has order divisible by 12.
At \(x=w\) the right side divided by \(B\) equals
\(1/(w^4(4w^2+5))\), a nonzero square. Doubling preserves
this coordinate, giving a point of order three. If \(A^2-4\)
is square there is full rational 2-torsion. Otherwise exactly
one of \(x=1,-1\) gives a point, which doubles to \((0,0)\).

### Small point orders

Use \(s=1-2/d\) and the Euler bound
\(\Sigma\ge\sum_{r\mid E}r^{-s}\) from [order.md](order.md).
For the triple law a curve has at most \(r^2\) points killed by
\(r\). Summing over fewer than \(q^2\) nonsingular models
gives an unconditional probability at most \(r^2/q\).
The Suyama point is prescribed, so it needs a different argument.

Over \(\mathbb F_q(w)\), write \(x([r]P)=X_r/Z_r\).
For \(1\le r<q\), the following polynomial representatives have
degrees \(3r^2,3r^2-3\) respectively, with leading ratio
\(x([r]P)\sim w^3/r^2\) at infinity. Start at \((w^3,1)\).
For a double use
\[
 X_{2i}=(X_i^2-Z_i^2)^2,\qquad
 Z_{2i}=4X_i Z_i(X_i^2+A X_iZ_i+Z_i^2).
\]
For an odd index at least three use the fixed difference \(P\)
and write \(j=i+1\). Then
\[
 X_{2i+1}=(X_iX_j-Z_iZ_j)^2/w^3,\qquad
 Z_{2i+1}=(X_iZ_j-Z_iX_j)^2.
\]
In the induction \(w^3\) divides \(X_r\) at odd indices and
\(Z_r\) at even indices. This cancels the denominators involving
\(A\) and \(w^3\) while preserving the indicated divisibilities.
In a double the leading ratio is divided by four since
\(A=O(w)\). In an odd step the leading difference is nonzero
since \(j^2-i^2=2i+1\ne0\bmod q\), giving the stated ratio.
The numerator degrees double twice at an even step and are
\(2(3i^2+3j^2)-3\) at an odd one. Thus these functions never
give the identity identically for the indices in this argument.

At good parameters the doubling coordinates never vanish
together. That would require \(X_i=\pm Z_i\) and \(A=\mp2\).
In differential addition simultaneous zeros would require equal
finite coordinates \(x=\pm1\) and the fixed difference to be
zero or \((0,0)\). The base point satisfies neither. A good
specialization giving \([r]P=O\) therefore gives a pole of
\(x([r]P)\). Its order is even since the local valuation of
\(By^2=x^3+Ax^2+x\) gives \(2v(y)=3v(x)\) at a pole.
Each such \(w\) costs at least two zeros of \(Z_r\) and has
at most two \(\sigma\) preimages. Thus at most \(3r^2-3\)
good parameters give \([r]P=O\).

In either law the probability of a hit with point order below
\(q^{1/3}\) is at most
\[
 3q^{-1}\sum_{\substack{r\mid E\\ r<q^{1/3}}}r^2
 \le 3\Sigma q^{-2/(3d)} .
\]

### Large point orders

If the point has order at least \(q^{1/3}\) and is killed by
\(E\), then \(g=\gcd(v,E)\ge q^{1/3}\). Either some prime
factor of \(g\) exceeds \(q^{1/6}\), or multiplying its prime
factors in succession until crossing \(q^{1/3}\) gives a divisor
\(u\mid g\) between \(q^{1/3}\) and \(\sqrt q\).
There are at most \(6\cdot2^a/z\) possible large prime factors.
By Hasse the interval for \(v\) has length \(4\sqrt q\).
It has at most \(5\sqrt q\,q^{-1/6}\) multiples of each large
prime, and at most \(5\sqrt q/u\) multiples of each intermediate
divisor. The sum of \(1/u\) over the latter is at most
\(\Sigma q^{-2/(3d)}\).

Multiply by the trace probability, add the small-order and
exceptional parameter bounds, and obtain the per-trial bound
at any prime factor
\[
 p(z)\le 13\cdot2^{-z}+
 (50z^2+3)\Sigma\,2^{-2z/(3d)}
 +300z\,2^a\,2^{-z/6}.
\]
The right side decreases for \(z\ge b\) at all cutoffs used.
On a fixed input whose factors exceed \(2^b\), the probability
of any event over all trials is thus at most
\(\delta=2^{40}\lfloor 2m/b\rfloor p(b)\), using the displayed
upper expression for \(p\). On a prime input \(z>2m-1\)
and \(\Sigma<2^{50}\) for the selected parameters. Since
\(d\le24\), \(2/(3d)\ge1/36\), and \(z<2^{29}\) bounds
the sum of the three prefactors by \(2^{120}\). Even with
\(2^{40}\) proposals each using all trials, the probability of
a curve event on any prime is below \(2^{-9000000}\).

### Combining screens on the same input

Within a primitive progression with \(K\ge2^n\),
\(n\ge262144\), grant all trial primes through \(2^b\).
As in [probe.md](probe.md), omit primes dividing the step \(t\).
The independent product \(P_t(b)\) exceeds \(1/4000\) and the
sum of reciprocals is below 9. The order-43 lower Bonferroni
weight gives survival at least
\[
 P_t(b)-9^{43}/43!-2^{43b-n}.
\]
The last error counts distinct subset products. For larger
prime factors of the separate power and Lucas screen, use the
dyadic reciprocal bound at \(d=34\) and the \(2^{68}\) support
budget. It contributes less than \(3.497\cdot10^{-12}\) at
2,152 bits and decreases thereafter. Counting endpoints for
these primes costs at most \(2^{-99928}\) from the previous
product bound. The sum of all these errors is below
\(3\cdot10^{-8}P_t(b)\).

On every remaining input a miss on every random curve has
probability at least \(1-\delta\), even for adaptive envelopes.
Hence the fraction following the generic transcript, averaged
over the random curves, is at least
\[
 P_t(b)(1-\delta-3\cdot10^{-8}).
\]
The first refined case has over \(2^{n-11}\) such inputs in
expectation and the second over \(2^{n-12}\). Divide the
84-bit upper survival estimate and the raw prime bound by this
same quantity. The previous Gram proof cancels the omitted step
primes. Include the previous rare prime path bound
\(2^{-99910}\) as well as the curve event above.

| Observations | \(n\) | 12 tests, \(a=32\) | 12 tests, \(a=68\) |
| --- | ---: | ---: | ---: |
| All bits except one contiguous 32 KiB block | 262,144 | 35.606% | 72.186% |
| All bits except one contiguous 128 KiB block | 1,048,576 | 8.901% | 18.044% |
| A million adaptive 160-bit Jacobi symbols | 6,096,402 | 1.531% | 3.104% |
| Screens alone | 166,096,402 | 0.05619% | 0.11391% |

These bounds concern uniform choices after the stated ranking
information and the 84-bit sieve. The smallest free block with
the larger envelope leaves 50% open.

## Reproduction and discovery costs

Run [python3 -B curve.py](curve.py) and
[python3 -B curve_check.py](curve_check.py). The finite controls
checked the trace formula at 170 trace values from 4,714 short
Weierstrass models. On 812 good Suyama parameters all 11,368
ladder results matched affine arithmetic including 1,556 points
at infinity. All 207 bad parameters matched the factored test.
Of 182,284 Hasse interval and envelope pairs, 150,933 had small
gcd, 30,664 had an intermediate divisor and the remaining 687
had a large prime as required.

| \(m\) and sign | After 17 | Primes | One curve | Two curves | After 97 | After 997 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 10 plus | 94 | 33 | 56 | 44 | 65 | 33 |
| 10 minus | 94 | 41 | 67 | 55 | 64 | 41 |
| 12 plus | 371 | 127 | 239 | 204 | 257 | 166 |
| 12 minus | 370 | 123 | 238 | 200 | 249 | 162 |
| 14 plus | 1,478 | 416 | 947 | 810 | 986 | 655 |
| 14 minus | 1,479 | 441 | 953 | 825 | 985 | 669 |

Of 10,752 raw inputs, 3,886 survived through 17. One and two
curves retained 2,500 and 2,138, and the deeper sieves retained
2,606 and 1,726. All kept all 1,181 primes. With independent
draws per input the two random survivor counts are simultaneously
within 77 of their expectations with at least 95% probability
by Hoeffding on 2,705 composites and a union bound. This gives
intervals [1.507, 1.604] and [1.754, 1.886] for the ratio of
the original count to each mean survivor count. These intervals
describe resampling the curves on these particular inputs.

The 6,386 draws produced seven full zeros. Independent affine
replay agreed on all 11,504 prime reductions. Of the 1,748
proper gcds, 599 arose in setup. After TF84 even \(2^{40}\)
uniform draws on any target survivor give at most
\(13\cdot2^{40}\lfloor2m/84\rfloor 2^{-84}<2.923\cdot10^{-6}\)
probability of any bad setup.

With generation, full tests, proofs and replay, the baseline,
one curve, two curves, and trial extensions through 97 and 997
took 0.0256, 0.0564, 0.1113, 0.0273 and 0.0434 seconds.
The [common harness](order_check.py) charges each measured test
to every method retaining the input. Finite checks, separate
trial labels and independent curve replays took another 0.363 s.
Apple M4, Python 3.14.6, 0.76 s elapsed and 0.49 s CPU across
both scripts, at most 22.5 MiB peak RSS. Single-run wall times
vary with scheduling. A separate high-precision calculation
confirmed the four rational estimates. Independent review checked
the specialization, degree, trace and adaptive sampling arguments.

On the whole interval the actual prime ceilings with screens alone
require at least 10,680 or 5,268 full tests to reach 50% even
with disjoint successes. At 26.11 days per completed test or
proof plus one replay this costs over 763 or 376 T4-years.
At the ordinary independent odds \(e^\gamma84/(2m)\), crediting
the entire free reduction gives 57,890 or 28,540 full tests,
about 4,138 or 2,040 T4-years with replay. No such saving has
been demonstrated. The one-input cost of just writing \(2^{40}\)
full-length random parameters at 320 GB/s would itself exceed
4.52 years. Shorter distributions, actual ECM kernels, screening
through 84 bits, retries and proof replay speeds are unmeasured.
