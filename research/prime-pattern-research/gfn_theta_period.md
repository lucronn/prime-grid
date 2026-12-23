# Bounding the error of a periodic circle query by the size of the square part

## Protocol before measuring · December 21, 2026

Extend the [two-bit quartic](gfn_theta_strip.md#a-quartic-for-the-two-bits).
For odd d let \(c\in\mathbb F_{2^d}\) be normal over the
binary field. Use just \(Z+Z^4=c\Delta\) and the
coefficient of \(\Delta Z\) at the desired odd N, with
the known endpoint removed. Predict d bits corresponding
to the parity of interior points of depths \(j\bmod d\).
Target a fixed quartic with a conditional whole-list
debit below the prior randomized 64-bit bound, without
assuming independence between primes for the error debit.

* Prove that after screening through \(2^b\), with all
  prime factors one modulo eight and \(N<2^{6h-10}\),
  any composite collision forces
  \(Y=\prod p^{\lfloor e_p/2\rfloor}>2^{d+2+b/2}\)
  for \(d\ge2\). Test this on every fourth power plus
  one of an even base \(4\le B\le512\), with a separate
  retained list after screening through 32. Require exact
  reconstruction by Gaussian rotations, a direct positive
  even-coordinate check on a smaller panel through base 64,
  and a collision constructed for each \(d=3,5\). Include
  \(d=2,3,5,7\) on the census. Allow the height condition
  and screen to vary only as indicated. Verify the bound
  at the strongest available cut actually passed.
* Construct the two collisions at \(X=2^{32}D\) by the
  [earlier CRT design](gfn_theta_strip.md#matched-checks),
  with \(r=41,\ s=a^2+2^{2(d+2)}\) the first prime at
  odd a below 256, and exponents two at both r and s.
  Take the first proved prime cofactor with the same
  through-32 screen, D equal to one modulo six and at
  most 4,096 offsets. Require support at exactly
  \(3,4,d+3,d+4\), cancellation modulo d and detection
  modulo \(d+2\). These are controls of the theorem,
  excluded from estimates of frequency.
* Check the field coefficient through 8,193 for
  \(d=3,5,7,9\) directly in a polynomial basis, comparing
  against all positive even-leg counts at odd indices.
  Test the rank loss for even d, and at a non-normal
  coefficient. Check a rotation implementation for the
  longer periods by the exact basis permutation.
* On the [6,151,504-row supply](gfn_clipped.md#supply-and-independent-checks)
  use the exact same marginal assumptions and progression
  prime panel as the two-bit study. Compute the expectation
  bound for \(\log_2 Y\) from all lifts with an integral
  tail from \(k=65536\). Independently check the finite
  sum by outward interval arithmetic and a scalar sum.
  Evaluate odd periods 31, 63, 127 and 255, and find
  the first odd period on the bound beating the former
  random-word debit. Require a period at most 255 or
  reject this target. Reprice the quota at the same
  occupancy, risk and proof assumptions. Debit all
  setup and verification costs. No timing credit from
  an unimplemented fast coefficient evaluator.

### Height refinement before replay

The bin of an orientation with \(u(D)=h\) can exceed h.
The size consequence above therefore requires \(d+3\le h\).
Use the unconditional replacement
\(\min(d+2,h-1)+b/2\) for the exponent in every panel,
and check the stronger exponent separately where applicable.
All requested periods satisfy the original bound at physical
height. Require every orientation reaching the matching
high bin to have a proper nonconstant complementary divisor.
For the quarter-power census use all-height rows for the
ordinary representation count and only the documented
height subset for the size theorem.

### Additional size prices before the same replay

Include a discrete bound suggested by the independent
reviewer. For \(m=d+18\) and each integer threshold
\(32\le b\le39\), let \(K=\lceil m/b\rceil-1\).
Compare the linear price \(y/m\) per prime occurrence
of width \(y=\log_2 p\) with
\((1+(y-b)_+/(m-Kb))/(K+1)\), allowing a cap of one.
Check all occurrence counts up to \(K+2\), all support
widths from 32 to 40 in half-bit steps through K equal
to four, and the linear envelope argument for larger K.
Compute both first odd periods by exact interval
comparisons. These are simultaneous analytic bounds on
the same event. The stronger incidence argument for
exactly two occurrences is left for a separate check.

### Extension after the first run

Among 39 height-eligible fourth powers in the initial
panel there was no odd-count composite. Add bases
\(B=2^s D\) for \(s=5,\ldots,9\), odd \(1\le D<512\),
\(B>512\), keeping \(B^4+1<2^{12s-10}\).
Factor these small norms and take every odd-count
composite, with its exact strongest dyadic screen.
Test the predicted depths and sizes for every proper D
in the orientation calculation. Require a positive
ambiguous case. Also check every shorter width tuple
in the discrete scan and include periods below three as
a control for the first matching price.

## Periodic quartic and a necessary size for collisions

Fix \(d\ge2\) and record the interior bins modulo d,
always by parity. For **odd d**, let c be a normal
element of \(\mathbb F_{2^d}\) over the binary field.
With \(\Delta\) the odd-square series, let
\[
        Z+Z^4=c\Delta,\quad Z(0)=0,\qquad
        Z=\sum_{j\ge0} c^{4^j}\Delta^{4^j}.
\]
The normal basis theorem supplies c. The fourth-power
orbit is the whole basis since two permutes indices
modulo d. Thus the d bits in this basis, in fourth-power
order, are
\[
              [z^N]\Delta Z+c^{4^h}
            = c^{-1}[z^N] Z^5+c^{4^h}.
\]
Only positive even roots in Z contribute at odd N, and
the endpoint has the stated known weight. The square
\(Z^2\) has only even degrees. In a basis ordered this
way the fourth power rotates by one, so the series
definition requires only binary operations and rotations.
For even d, fourth powers return within \(d/2\) steps
in the stated field. The [two-bit construction](gfn_theta_strip.md#a-quartic-for-the-two-bits)
uses a larger field.

Write \(N=X^2+1\), with X even, \(h=\nu_2(X)\).
Assume \(N<2^{6h-10}\), every prime factor is one
modulo eight, and all exceed \(2^b\).
Let \(Y=\prod p^{\lfloor e_p/2\rfloor}\), so \(Y^2\)
is the largest square dividing N. Every prime has zero
interior. **Every composite with zero periodic result
satisfies**
\[
                  \log_2 Y>\min(d+2,h-1)+b/2 .
\]

Indeed the [ordinary count](gfn_circle_minimum.md#the-minimum-over-any-number-of-prime-factors)
must be odd, so \(N=qY^2\) with one odd exponent at q.
By the [height proof](gfn_circle_large_shift.md#a-sufficient-height-bound-for-every-composite)
write \(\alpha=1-iX=\pm\pi C^2,\ |C|^2=Y\), where
\(\pi\) lies over q. For Gaussian numbers of odd real
part put \(u(A)=1+\nu_2(\Im A)\), taking infinity for
a real number. The first occupied interior bin is
\(v=\nu_2(\Im\pi)=u(C)\ge3\), with \(N>2^{6v-4}\).
Hence \(v+1<h\).

Every positive even-odd point has a representative
\(\alpha\bar D/D\) where D divides \(\alpha\) and the
exponent at \(\pi\) is at most \((e_q-1)/2\).
Indeed complementary choices give conjugate points
and exactly one meets the bound. Choose the associates
with odd real part. Then D divides \(C^2\).
Only the endpoint has D a unit. Every other D has
nonzero imaginary part, as \(\alpha\) has at most one
orientation over each prime. If its point lies at depth j,
the numerator \(\alpha\bar D^2\) and odd denominator
give \(j=\min(h,u(D))\) at unequal depths and \(j>h\)
in a tie.

Cancellation of the odd bin v requires another point
at \(j\ge v+d\). At \(D=C^2\) up to sign, the depth
is \(u(C^2)=v+1\). Thus the matching D is proper and
\(|C^2/D|>2^{b/2}\). Also
\[
 |D|>|\Im D|\ge 2^{\min(v+d,h)-1}.
\]
Multiplying proves the bound. The independent reviewer
supplied the proper-divisor improvement by \(b/2\).
In fact \(u(C^2/D)=v+1\) when \(u(D)>v+1\).
The preceding estimate uses only the screen on this
complement. It requires no independence assumptions.

## Matched checks and explicit failures

The [checker](gfn_theta_period.py) enumerates Gaussian
rotations by choosing one member of each complementary
pair at a prime with odd exponent. It checks the number
of distinct points against the divisor formula.
All 255 fourth-power inputs matched, including all
31 direct checks. There were 391 interior points
and 62 primes. Screening through 32 retained 195 rows
and all 62 primes. The 39 height-eligible inputs
included 30 screened rows. No odd-count composite
occurred in this height subset. The extension had
1,099 eligible distinct bases and two such composites,
one surviving the same screen. Both matched every
valuation and divisor bound. These counts check
identities and supply no estimated incidence at scale.

The two constructed inputs met the same screen and
passed exactly the intended collision checks. In each
case \(X=2^{32}D,\ N=q\cdot41^2 s^2\), with q proved
prime by FLINT. The occupied bins are \(3,4,d+3,d+4\).
They cancel modulo d and survive modulo \(d+2\).

| d | s | D | Progression offset | N bits |
| ---: | ---: | ---: | ---: | ---: |
| 3 | 1,033 | 75,906,311,581 | 7 | 137 |
| 5 | 16,433 | 42,706,588,699,141 | 15 | 155 |

Direct field arithmetic checked 32,772 terms of Z
and 16,388 odd product coefficients. All four even-degree
controls lost rank and the constant-one coefficient lost
rank in each odd degree tested. All 127 odd rotation
periods from three through 255 gave permutations. These
last checks use the normal basis theorem and the index
permutation only.

## A whole-list bound from marginal lifts

For the [shift-48 strip](gfn_clipped.md#supply-and-independent-checks)
the necessary size is \(\log_2 Y>m=d+18\) at every
tested period. Use the same [marginal model](gfn_theta_strip.md#conditional-risk-and-price).
For \(p=1+2^{23}k,\ k\ge512\), assume strike probability
at most \(1/k\) and conditional probability at most \(1/p\)
for every subsequent lift. Then
\[
 E\lfloor e_p/2\rfloor
   \le\sum_{j\ge1}1/(kp^{2j-1})
   =\frac{1}{kp(1-p^{-2})}.
\]
These are assumptions on the fixed screened products.
No joint distribution of the square events across primes
or rows is required here. Charge a failure whenever a
composite could be nominated anywhere in the full list.

A first bound prices each occurrence in Y at \(y/m\)
for \(y=\log_2 p\). For an integer threshold B from
32 to 39 put \(K=\lceil m/B\rceil-1,\ G=m-KB\).
An alternative charge per occurrence is
\[
                 \frac{1+(y-B)_+/G}{K+1}.
\]
Indeed \(t\ge K+1\) occurrences already pay one. At
\(t\le K\), their excess widths sum to at least
\(m-tB=G+(K-t)B\ge(K+1-t)G\) on a collision.
Either charge could be capped at one. The numerical
bounds use the uncapped charges. The width checker
confirmed the envelope and 1,048,648 tuples with
repetition and length through K for \(K\le4\).

Use 5,011 proved progression primes for \(512\le k<65536\).
At \(S=2^{23},\ J=65536,\ P=SJ+1\), bound the tail
by integrating on \(x\in[k-1,k]\). There
\(p\le Px/(J-1)\), \(k^{-2}\le x^{-2}\) and
\(1-p^{-2}\ge1-P^{-2}\). Hence a total tail mass
\(1/(S(J-1)(1-P^{-2}))\) with mean width charge
\(\log_2 P+1/\log 2\) suffices for each linear sum,
including excess above every B here. The resulting bounds
are \(1.919270194342\cdot10^{-11}\) for occurrence count
and \(6.546344508076\cdot10^{-10}\) for expected
\(\log_2 Y\). The independent progression sieve and
scalar sums agree with the Arb calculation.

Multiply by 6,151,504 and take the least analytical
bound at each d. The [prior 64-bit word](gfn_circle_large_shift.md#a-single-output-word)
with the [new clipping depth](gfn_theta_family.md#cubes-and-the-improved-shift-48-clip)
has debit .00001851850820 from field randomness alone.
On the marginal model, the first odd period exceeding
its protection by linear pricing is **201**. With the
specified integer thresholds it is **195**, at \(B=33\).
The adjacent values at 193 and 195 are .000018578781
and .000018350448. These are thresholds for these
bounds only. At shorter periods one can also use any
stronger shape-specific estimate available for that
particular grouping.

Keep the [single-nomination prices](gfn_circle_large_shift.md#annual-performance-requirement)
with 5,481,887.417 seconds reserved in the slower case
for setup, one proof, eight retries and independent replay.
Assume independent prime occupancy after screening, distinct
from the marginal error estimate. With nominal per-row
probability \(32e^\gamma/333192839\) or .99 of this
value, require gross hit probability above .504091771761
plus the full debit. Subtract that debit and .0040042001
for execution risk. Check the preceding row at each quota.

| d | B | List debit | Nominal quota | .99 quota | Net at .99 | Slower seconds per row at .99 |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 31 | 39 | .000059839157 | 4,100,932 | 4,142,355 | .500087583089 | 6.294901 |
| 63 | 39 | .000041148362 | 4,100,711 | 4,142,133 | .500087632370 | 6.295238 |
| 127 | 34 | .000025976604 | 4,100,533 | 4,141,952 | .500087604899 | 6.295513 |
| 195 | 33 | .000018350448 | 4,100,443 | 4,141,861 | .500087589277 | 6.295651 |
| 255 | 32 | .000014745273 | 4,100,400 | 4,141,818 | .500087583461 | 6.295717 |

These are conditional thresholds. A larger period also
changes the field width. A single coefficient at the
physical index still needs a fast evaluator, even for
one bit. The two-row quota change at d equal to 195
receives zero time credit against the
[matched campaign](gfn_wave_valuation.md#results-at-the-two-matched-budgets).
An immediate next question is whether the special
normal-basis orbit admits a joint evaluation using only
the requested coefficients of the quartic.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_theta_period.py
~~~

Both runs combined took 1.57 CPU / 1.65 elapsed seconds,
peak RSS 76,464,128 bytes on an Apple M4. A separate
prime-researcher used a progression Eratosthenes sieve
and scalar summation, .51 CPU / .52 elapsed seconds
and 19,546,112 bytes peak RSS, independently confirming
both period thresholds, adjacent values and the tail
argument. No GPU, cloud or physical verdicts.
