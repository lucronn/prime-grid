# Can all small-prime-power characters find a one-year GFN shortlist?

## Protocol · December 21, 2026

Extend the [earlier small character panel](gfn_order_panel.md)
to the [doubled grid](gfn_doubled_order.md) after the 79-bit
screen. Fix all quadratic signs, and give the selector every
prime-power component supported on primes through Y of every
underlying axis factor at every later eligible progression prime.
Include arbitrary postprocessing and adaptive subpanels. Allow
screening and all this extra information for free. Use the
conditional lift model and state precisely the extra assumptions
needed to convert local scores into prime probabilities.

* Two prime-researchers found a bound on the mean score of
  the best n among 6,413,294 at Y = 68,299, larger than every
  prime factor on the axes. Even granting unlimited powers,
  a preliminary log-moment calculation at order 1,346 gave
  .079837 per unit of order minus one. A second method used
  only the modulus three restriction to give .064658.
  Independently bound the sum with the simultaneous 3, 5
  and 7 restrictions on q. Aim below .064658. Also check
  Y = 4,096 and the .5% lift gate at 1,660,855 slots.
* Use upper integer harmonic sums over smooth parts with
  128 subdivisions per binary digit. Separate the four primes
  2, 3, 5, 7 and maximize allowed reciprocal mass over each
  possible remaining unit class modulo 105. Use dyadic bands
  for rough cofactors and direct prime counts through 2^20,
  then a decreasing integral bound. Verify the recurrence and
  the restriction on small exact intervals. Check local conditional
  laws and a failure of the primitive-vector condition.
* Evaluate mean selection ceilings at 12, 15, 16 and 1,660,855
  slots. Compute necessary jobs for gross .5 first under a
  marginal posterior cap and then under the stronger independent
  local-coordinate model. Charge the shortest inverse-height rate
  as an optimistic upper scenario as well as the old rate.
  Compare to an all-mixed year of 16 tests with setup, checks,
  screening, proof and replay all free. Only a ceiling under
  explicit assumptions can be inferred. No device time or labels.

## What the selector can see

For \(N=(256D)^{2^{23}}+1\) use the [shallow inventory](gfn_doubled_order.md#supply)
of \(M=6413294\) distinct primitive inputs. Give the selector
the result of the sieve through 79 bits for free, even though
the current [price model](gfn_doubled_screen.md) charges
2,727.50 T4-years for it. Bounding the number available by M
is conservative. At each remaining progression prime
\(q=1+2^{24}k,\ k\ge K=2^{55}\), fix the value of two and the
Legendre signs of all odd-prime axis factors. Use independent
uniform lifts of these signs for different odd primes and fresh
q. Shared axis factors retain their common lift.

After subtracting the fixed parities and dividing by two, a
compatible row has one affine target equation modulo k with
primitive coefficient vector. Write \(k=ab\) with a the largest
divisor supported on primes through Y. Reveal **every underlying
lift modulo a**. This covers all characters of orders supported
on primes through Y, including unlimited powers, products on the
axes and adaptive choices among these data. Extra dyadic bits
beyond the relevant quotient are independent nuisance coordinates
under uniform lifts. With \(Y=68299\) the support includes every
prime occurring on either axis. Character orders can also have
larger prime divisors, which remain outside this panel.

Primitivity gives a match modulo a with probability \(1/a\).
On a match, the independent complementary components give strike
probability \(1/b\). Otherwise the strike probability is zero.
The factor in the posterior survival score relative to prior
survival for a compatible sign is
\[
 Z_q=\frac{1-I/b}{1-1/k},\qquad E Z_q=1,\qquad
 \operatorname{Var}Z_q=\frac{a-1}{(k-1)^2},
 \quad \Pr(I=1)=1/a.
\]
An incompatible sign gives \(Z_q=1\). At \(b=1\) the panel
performs the full local test. In 120 small laws, all 105,600
cells matched, including the variance and moment bounds.
At \(k=6,a=2\) the nonprimitive coefficients (3,3) and target
zero give nine hits in the even-even cell where the primitive
formula predicts three. This explains the importance of removing
nonprimitive odd cores from the inventory.

## A moment bound that covers arbitrary dependence between rows

Use integer \(m=1346,\ C=K/(K-1)\). Since
\(Z_q\le1+1/(k-1)\), bound \(Z_q^m\) by \(Z_q\) times the
maximum to power \(m-1\). A second bound uses Taylor's formula
at one, the zero mean linear term and the variance. Taking the
smaller of the two bounds on log moments gives
\[
 \log E Z_q^m\le(m-1)\frac{C}{k}\min(1,A/b),\qquad
 A=\frac{mC}{2}\exp((m-2)/(K-1)).
\]
Indeed the variance is at most \(C^2/(kb)\) and the maximum
second derivative is at most \(m(m-1)\exp((m-2)/(K-1))\).
The [driver](gfn_smooth_panel.py) raises A slightly using
\(\exp(x)\le1/(1-x)\). Denote the sum of
\(C\min(1,A/b)/k\) over the eligible prime positions by X.
For each row, \(Z=\prod_qZ_q\) satisfies
\(E Z^m\le\exp((m-1)X)\) by independence across q. Only
finitely many q matter for a finite target. The upper sums
extend to infinity.

For any at most n selected jobs the sum of the scores is at
most \(n^{1-1/m}(\sum_{i=1}^M Z_i^m)^{1/m}\).
Use Jensen on the last power. The expected score per slot is
at most
\[
 R_n=\exp\left(\frac{\log(M/n)+(m-1)X}{m}\right).
\]
Arbitrary dependence among the rows is permitted. The same
argument on the squares gives \(E\sum_{\rm selected} Z_i^2
\le n R_n^2\). These statements concern scores. Conversion into
a prime probability requires the assumptions below.

## Counting the smooth mass without enumerating large moduli

Round each prime's binary length upward in 128ths with
\(\ell_p=\lceil128\log_2 p\rceil\), computed by the bit length
of \(p^{128}-1\). Extend additively to \(s(a)=\sum v_p(a)\ell_p\).
Then \(a\ge2^h\) implies \(s(a)\ge128h\). Use integer scale
\(Q=2^{54}\). For a chosen set of primes maintain upper bounds
\(F_j/Q\) on the sum of reciprocals of products with \(s\ge j\),
for \(0\le j\le7040\). Start with \(F_0=Q\) only. On adding p,
increase \(F_0\) by \(\lceil F_0/(p-1)\rceil\). In ascending
positive j add
\[
 \left\lceil F_{\max(0,j-\ell_p)}/p\right\rceil .
\]
Using the already updated term handles all powers of p, by
writing a multiple as p times another allowed product. Each
operation rounds upward. All arrays stay far below signed
64-bit capacity. The zero-level singleton recurrence controls
the other terms because the tails are nonincreasing.

Split \(a=gt\) where g uses only 2, 3, 5, 7 and t uses the
remaining primes through Y. Because \(bt\) is a unit modulo
105, eligibility for prime q requires
\(\gcd(1+2^{24}cg,105)=1\) for \(c=bt\bmod105\). Enumerate
the 48,040 g with \(s(g)<7040\). For each threshold j maximize
the eligible harmonic tail over the 48 possible unit classes c,
adding the unrestricted remaining tail at 7040 from the recurrence.
Call this integer upper bound \(V_j\) in units of \(1/Q\).
It is nonincreasing. This maximization gives the selector the
benefit of the most favorable remaining residue at every level.

With F now the tails for t, the total reciprocal mass of
eligible a at \(a\ge2^h\), uniformly over allowed b, is bounded
by
\[
 U_h=\frac{V_l F_0+\sum_{j=1}^{l}(V_{l-j}-V_{l-j+1})F_j}{Q^2},
 \qquad l=128h .
\]
This follows by expanding \(V_{\max(0,l-s(t))}\) in positive
increments. No subtraction of upper bounds on two unknown
t-tail masses is used. The finite controls checked 44 small
ranges and residual classes.

The \(b=1\) contribution to \(X/C\) is at most \(U_{55}\).
Every larger rough b exceeds Y and A. In
\(2^j\le b<2^{j+1}\) use the upper mass \(U_{\max(0,54-j)}\).
For \(b<2^{20}<Y^2\) every such b must be prime. Enumerate
these primes and add \(\lceil Q/b^2\rceil/Q\) for each.
On each later band use the telescoping upper bound from
\(1/b^2\le1/(b-1)-1/b\), combining everything from \(2^{54}\)
onward. Multiply this weighted rough sum by A.

| Y | Smooth term | Other term including A | Upward X |
| ---: | ---: | ---: | ---: |
| 4,096 | .001891645191 | .000799841879 | .0026914870691445 |
| 68,299 | .051202533284 | .001102933212 | .0523054664942336 |

The modulus 105 calculation improves the preliminary .064658
ceiling. An independent 114-bit Arb calculation with integer
scale \(2^{57}\) gave .002691486930 and .052305465612, both
slightly tighter than the retained values. The earlier unfiltered
bound .079837 is valid but looser.

## Information and time ceilings

The entries below bound the expected percentage increase in the
average local survival score over one. Every feature is free.

| Y | 12 jobs | 15 jobs | 16 jobs | 1,660,855 jobs |
| ---: | ---: | ---: | ---: | ---: |
| 4,096 | 1.25665% | 1.23986% | 1.23501% | .37001% |
| 68,299 | 6.40318% | 6.38554% | 6.38044% | 5.47148% |

**Marginal posterior scenario.** Suppose that conditional on the
whole panel, selection randomness and earlier screening, each
row has prime probability at most \(pZ_i\). This is an additional
upper assumption on the posterior. Earlier budgets use lower
assumptions. For procedures with binary success feedback, fix
the slate followed if every test fails. Any first success lies on
that slate. A union bound gives gross success at most \(npR_n\).
The condition covers all information used for selection. A
procedure learning additional statistics from failed proofs
requires a new argument.

**Joint local scenario.** Suppose further that success is
modeled by survival at independent progression primes with
row-specific cutoffs and independent terminal thinning, with
unconditional row marginals at most p given the earlier screen
and fixed signs. Condition on the full smooth panel. At \(b>1\)
any pair of remaining strike equations is independent, since
the gcd of the two-row minors is at most 169 and b has no
prime divisor below Y. At \(b=1\) the strike is already fixed.
Replace the rough strike coordinates one q at a time by
independent strikes with identical conditional marginals.

For the [no-winner comparison](gfn_prime_dependence.md), any
nonzero difference needs two rows that survive all other gates
and both match modulo a at this q. Conditional on such rows,
the all-strike difference is at most \(1/b^2\). Union over the
entire shallow inventory before averaging over the panel. A
fixed pair matches modulo a with probability at most \(169/a^2\).
Its other-gate survival probability is at most
\(p^2 C^2\exp(168/(K-2))\), since omitting one gate inflates
each marginal by at most C and the relative pair excess uses
\(\sum_{k\ge K}1/(k-1)^2\le1/(K-2)\). Replaced gates preserve
pair laws and independence across q. The resulting error is
at most
\[
 {M\choose2}\frac{169p^2 C^2\exp(168/(K-2))}{K-1}
 <2\cdot10^{-14}.
\]
After replacement, for conditional probabilities \(x_i\le pZ_i\)
use \(0\le e^{-x_i}-(1-x_i)\le x_i^2/2\) and telescope the
product. Concavity of \(1-e^{-x}\) and the two power-mean bounds
give gross success at most
\[
 1-e^{-nr}+nr^2/2+2\cdot10^{-14},\qquad r=pR_n .
\]
Both upper formulas increase with n.

Take \(p=1.781072417990198\cdot79/H\) as an upper scenario,
once for each endpoint H. Giving every row the shortest rate
is optimistic under the [inverse-height sensitivity](gfn_height_gain.md).
For the existing doubled certificate W has at most 155 bits,
so at least 332,192,650 binary steps remain. Price every step
at the lower-rounded .00588782191 mixed seconds and give away
all other work. This tariff permits 16 jobs in 31,557,600
seconds. The old full initial charge permits at most 15.
At \(Y=68299\) even the shorter endpoint has a 16-job gross
ceiling of **.000721%** under the marginal posterior cap.

| H | Model | Necessary jobs at .5 | Optimistic T4-years | Years at 2,012,699 s/job |
| ---: | --- | ---: | ---: | ---: |
| 333,192,839 | Marginal | 1,122,266 | 69,556.31 | 71,576.53 |
| 333,192,839 | Joint | 1,556,168 | 96,448.88 | 99,250.19 |
| 332,192,807 | Marginal | 1,118,895 | 69,347.38 | 71,361.54 |
| 332,192,807 | Joint | 1,551,494 | 96,159.19 | 98,952.09 |

The driver checks both adjacent analytical ceilings for every
threshold. At the short endpoint the marginal bound would
require at most 28.205 seconds per job on one T4-year. This
is a necessary condition on a hard all-miss budget. Screening,
ranking, retries, proof generation and independent replay were
assigned zero price for this impossibility test. The complete
[conditional projection](gfn_height_gain.md) still charges
those costs. No measured speedup is earned. The bounds rely
on independent lifts across q, the specified posterior model
and the present binary proof tariff. They leave cross-prime
arithmetic outside that model and different proof algorithms
open for investigation.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_smooth_panel.py
~~~

The low-priority M4 run used .36 CPU / .38 wall seconds and
50,151,424 bytes peak RSS. Independent calculations checked
579 exact Abel identities, 156 finite intervals and 267,660
local cells on additional parameters. They reproduced the
moment bounds with different scales and checked the probability
conversion separately. The two preliminary methods and their
controls used about 3.65 CPU seconds. The independent wheel
replay and further checks used .90 CPU / .98 wall seconds,
peak RSS 86,261,760 bytes. No accelerator or candidate labeling.

