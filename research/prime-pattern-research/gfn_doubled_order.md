# Certifying the doubled exponent with a short order test

## Protocol · December 21, 2026

For \(L=2^{23}\) use \(N=B^L+1,\ B=256D\),
where D is the product xy in the closed interval
[3,256,033,567, 3,536,515,888]. Take x in
[62,750,68,300) and y in [49,620,54,009),
excluding multiples of three on both axes.
Deduplicate D and set aside those with odd part
one or a perfect power. Two preliminary counts
give 6,413,294 distinct survivors below \(2^{32}\).
This grid has half as many trial positions per
band as the [clipped study](gfn_clipped.md).
Packing pairs of digits restores the old transform
length but needs a wider carry. An Euler pass
requires a further proof on this grid.

* Try using only the odd primes dividing x
  for a global order bound. For each such r
  choose the least e with \(r^e\ge2^{36}\),
  and put \(W=\prod r^e\). Check that W divides
  the odd part of \(N-1\), and prove that
  \(H=3^{(N-1)/(2W)}\) with \(H^W=-1\) and
  \(H^{W/r^e}\ne-1\) for every r suffices.
  Bound semiprimes and numbers with at least
  three prime factors separately. A failed
  side condition leaves a candidate unresolved.
  Bound the probability of that event under a
  uniform nonsquare model, and keep its use
  for fixed three conditional.
* Verify all x, the pressure on the last
  interval, and full costs including independent
  replays. In small cases check every base
  on all even B through 80 avoiding three at
  exponent two, and through 12 at exponent four.
  Use all odd prime powers in B raised to L,
  test all choices of subsets, and compare
  observed prime recall against the exact cyclic
  group law. Require no false certificates and
  a counterexample with the order bound removed.
* Challenge the fixed-base assumption on unseen
  small analogues. At L = 4 and 8, take odd
  x in [65537,73729) coprime to three, B = 256x.
  Prove prime labels with FLINT. On those primes
  take only the smallest prime divisor r of x.
  Compare failures for e = 1 and e = 2 to
  \(r^{-e}\). Use a two-sided Bernstein
  bound at family risk .05 over four tests.
  Reject the transfer if any test crosses its
  threshold. The small powers cannot validate
  the rare deep failure probability. Retain
  uncertainty even after a null result.
* Price 79 bits with the full partial-band
  comparison's proof and incident allowances.
  Use 39 overload replay pairs, maximum lengths,
  a new generic replay price, and pay for three
  independent terminal calculations on every
  job and every retry. Allow \(10^{-10}\) for
  the first true prime being inconclusive under
  the nonsquare assumption. Use the old screen
  cost at 79 bits divided by two as an explicit
  sensitivity. Stress that cost, the rate of
  inconclusives and the plain phase. Report
  the headroom against the [current plan](gfn_partial_band.md).
  A new carry or screen needs separate validation
  before adopting the estimate. No device runs.

### Supply and price refinement before a fresh pilot

Reproduce the two independent axis counts and
check every shallow exclusion directly. Compare
the full-strip upper bound on the number of
trailing zeros with the exact worst case over
the 32-bit survivors. With the same quota and
assumptions report both prices. Check a
without-replacement pilot of 4,096 survivors
on the 4,858 further primes through 40 bits.
Select from the sorted live D using Python
Random(20261221471), record both 36 and 40
bits and require simultaneous 95% Hoeffding
lower bounds above .90 times 32/b. None of
these D can duplicate the clipped primitive
odd cores when squared to the old exponent.
Keep the old annual screening tariff scaled
by one half as a sensitivity pending new
position tests and arithmetic timings.

## Proving primality with the odd part of one axis

Put \(M=N-1,\ s=v_2(B),\ F=2^{sL}\).
For each distinct odd prime r dividing x, let
\(w_r=r^{e_r}\) be its least positive power
at least \(2^{36}\). Define \(W=\prod w_r\).
There are at most four such primes on these
rows, each at least five, and \(e_r\le16\).
Thus \(2W\mid M\). The [driver](gfn_doubled_order.py)
uses the whole subset of odd primes of x even
when a smaller subset would do. For a repeated
D fix its first representation in ascending x.

Compute \(H=3^{M/(2W)}\bmod N\) once. Accept
a proof only with
\[
 H^W=-1\bmod N,\qquad
 H^{W/w_r}\ne -1\bmod N\quad(r\mid x,\ r\text{ odd prime}).
\]
The first sign is necessary at a prime since
\(N=5\bmod12\). A correct negative sign with
a failed side condition gives an **inconclusive**
result. The following argument proves sufficiency
without needing a gcd for any side test.

Write \(O=\operatorname{ord}_N(3)\) and \(I=M/O\).
The sign implies \(O\mid M\) and forces its
full two-part F at every prime divisor q of N.
For \(q^a\parallel N\) the order modulo \(q^a\)
divides \(q-1\), since it divides M and the only
extra factor allowed on lifting is a power of
q. It is therefore the same as the order modulo
q. For each r, with \(Z=H^{W/w_r}\), we have
\(Z^{w_r}=-1\). Now \(Z=-1\) iff \(Z^2=1\),
as \(w_r\) is odd. This is equivalent to
\(w_r\mid I\). Passing implies
\(v_r(I)\le e_r-1\) at every tested prime.

There are two composite cases.

* For \(N=pq\), including a square, the order
  modulo p divides both \(p-1\) and \(pq-1\),
  hence also \(q-1\). Similarly for q. Their
  lcm O is at most \(\sqrt N-1\), implying
  \(I\ge\sqrt N+1\).
* With at least three prime factors counted
  with multiplicity, O divides the lcm of all
  \(q-1\). Each is a multiple of F. The lcm
  is bounded by their product divided by at
  least \(F^2\), so \(O<M/F^2\) and \(I>F^2\).

All untested odd powers in B divide y. Hence
\[
 I\le y^L\prod_{r\mid W} r^{e_r-1}
 < 54009^L 2^{144}<2^{16L}
 \le F^2,\qquad 2^{16L}<\sqrt N.
\]
For the strict middle bound use
\(2\cdot54009^4<2^{64},\ L/4>144\).
This excludes both composite cases. The same
size argument with a non-strict first bound
applies to an empty product W = 1. Any valid
proof can be independently reproduced with
the same fixed exponent and integer identities.

The exhaustive checks considered 146,860
base and subset combinations, with 6,218
sign passes before enumerating subsets. The
25 arms meeting the order thresholds accepted
5,618 certificates, all at FLINT primes.
Omitting the thresholds allowed 272 composite
acceptances, including witness 22 at
\(N=22^2+1=485,\ W=1\). An independent
968,664-case check of a wider range also found
zero false certificates in safe arms. The
fixed witness for the physical plan is three.

## How many primes could be missed?

At a prime, a uniform nonsquare is an odd
power of a generator with a uniformly sampled
odd exponent. By the Chinese remainder theorem
the odd prime-power conditions are independent,
so the exact probability of passing all sides
is \(\prod_r(1-1/w_r)\). Enumeration at small
primes matched the cardinality exactly. The
worst union bound across 3,700 x is
\(3.774511\cdot10^{-11}\) at 67,795. The largest
W has 155 bits. Thresholds of 27 and 28 bits
would give worst union bounds .000000019104
and .000000009188 respectively.

**For fixed three this is a modeling assumption.**
The relevant event is a higher-power residue
condition at the first actual prime after
selection and earlier misses. Charge an absolute
\(10^{-10}\) debit once against that event,
and separately test .0001 and .001. No failed
side test can certify a composite. The plan
skips inconclusives and charges every job for
the whole short test, so natural composite
Euler passes consume no extra confirmation
budget on a clean run.

In each small range 2,731 x met the input
condition. For each prime let r be the smallest
prime factor of x. The independent null model
assigns the side failure probability \(r^{-e}\)
at each such prime. With V the sum of Bernoulli
variances and \(t=\log(8/.05)\), the two-sided
Bernstein radius is
\(t/3+\sqrt{(t/3)^2+2Vt}\). A union bound
covers the four comparisons even with repeated
x across arms. Within-arm independence is a
null assumption.

| L | e | Proven primes | Inconclusive | Expected | Radius |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 4 | 1 | 226 | 13 | 16.9353 | 13.8447 |
| 4 | 2 | 226 | 1 | 2.6666 | 7.0794 |
| 8 | 1 | 83 | 6 | 6.3595 | 9.2772 |
| 8 | 2 | 83 | 2 | .9728 | 5.2161 |

An independent least-factor, GMP and FLINT
calculation matched all counts. For e = 2 the
prime misses were at (L,x,r) = (4,72625,5),
(8,71075,5) and (8,72067,19). The tests give
no rejection at their shallow depths. They
have little power to assess the physical
rare-event assumption.

### A randomized alternative for inconclusives

At a true prime, using a fresh uniform unit
times itself times three would enforce the
nonsquare law. One can also draw uniform
Jacobi-negative units. At a nonsquare composite
exactly half the units have that symbol. For a
uniform unit the sign at each \(q^a\parallel N\)
is impossible if \(v_2(q-1)<sL\), and otherwise
has probability at most
\(2^{sL-1-v_2(q-1)}/q^{a-1}\) by cyclicity.
The components are independent before conditioning
on the symbol. Three distinct primes give at most
1/8 before that conditioning. For two distinct
primes in a squarefree composite at least one
must have an extra factor two in \(q-1\) since
\(v_2(N-1)=sL\), giving the same bound. Any
repeated prime contributes at most \(1/(2q)\),
with \(q\ge5\). N lies strictly between consecutive
squares. Thus a fresh Jacobi-negative witness
leaves a composite unresolved with probability
at most 1/4. This bounds the expected additional
full powers by 4/3 per ambiguous case, excluding
generation and symbol costs. The number of such
cases could be large. No randomized fallback
credit enters the prices.

## Supply

Since the squared radix lies inside the old
[clipped bounds](gfn_clipped.md), N has at
least 100 million decimal digits. Directed
128-bit logarithms at the strip ends give
100,000,000 to 100,301,039 decimal digits and
332,192,807 to 333,192,839 bits. Its squared odd core separates
it from the old primitive list. Of 7,984,010
in-range pairs, 7,488,795 gave distinct D.
Removing 287 nonprimitive odd cores left
7,488,508. The [batch join](gfn_rectangle.py)
at the 24 primes \(q=1+2^{24}k<2^{32}\)
removed 1,075,214 distinct D. Direct powers
checked every hit. Exactly **6,413,294** remain,
from 3,256,033,660 through 3,536,515,882.
Two independent calculations reproduced the
counts and the sorted candidate digests.

The [pilot](gfn_rectangle.cpp) marked 797
new first strikes. The entire first-strike
array matched an independent GMP batch-power
implementation. The older shift-44 and shift-48
censuses, pilot hashes and counts also matched
after extending the shared entry points.

| Depth | Remaining of 4,096 | Observed | Local product | Simultaneous 95% limits |
| ---: | ---: | ---: | ---: | ---: |
| 36 | 3,680 | .89844 | .89919 | [.87530,.92157] |
| 40 | 3,299 | .80542 | .81024 | [.78229,.82855] |

SHA-256 in order over sorted eligible D,
their first k, sorted surviving D, sample and
additional first k. Each encoding uses unsigned
little-endian 32-bit entries except 64-bit
sample D, with zero for no strike.

~~~text
69e772733cb2bda1b607a6e25addd3c64b5e5fed0c6896fb801756345943c0ee
95b22758fcd298acfc6ad16580f2a8d0d1da4dcb5d0e5802e2f17531d76eeb51
e10a00a40afa85f6588005a68b982fe26438c0f6b622cd55f8fcce1ea6fda973
3daddb2676d2367e3f1a03bd5d0107375d194a1671e1fd0c2f15b0ed4cd08d13
fd62f067f569f28777cd62e8a9672f2d9a2c8513094a3e3faa4025d3c93cf986
~~~

For the [multiplicative variance model](gfn_clipped.md#a-bound-for-arbitrary-subsets-of-the-strip)
fix the unit for two. The extra dyadic valuation
translates each linear form. All odd vectors
are primitive, and equal ones would differ by
a power of two in a strip of ratio below two.
For minor gcd g the same bound \(g\le169\)
holds. For a prime \(j\mid g\) and a fixed
class the other D has form \(2^a R t^j\)
with \(R\ge5\) fixed, t coprime to six, and
\(0\le a\le29\). Sum the old diameter bounds
over a. For j = 2, 3, 5, 7, 11, 13 this gives
1,263, 75, 36, 31, 30 and 30 choices per class.
Larger j force t = 1 and at most one a per
class. The union gives 2,832 possible neighbors.
The sum of \(1/(2k-1)^2\) over the 4,858 new
primes plus the all-k tail from 65,536 is below
.000079248. Dispersion in this model is below
\(1+2832(\exp(168\cdot.00008)-1)<39.32\).
Keep the prior 100 and 200 factors and separate
deep supply assumptions.

## Charging the entire proof

Start with the [same archived T4 phase prices](gfn_tail.md)
at maximum length. Charge 266,083,974 mixed and
67,108,863 plain steps before the valuation
adjustment, without shortening the bill for W.
Dividing by W shortens the exponent by at most
155 bits. The [two-row interval check](gfn_discovery.md)
still fits at most 318 intervals, with 254 mixed
full spans, 62 plain and two plain tail caps.
Initial checks cost 17,984.047244 seconds plus
the terminal stage. An ordinary retry check is
at most 58.055971 seconds.

For each of the five possible short powers
charge 154 generic squares and 154 products.
Add five conversions, five comparisons and ten
seconds in each copy. The price is 23.796211
seconds per copy. Use three copies on separate
mutable state, with protected H, W, schedule,
control and comparisons. Require unanimity on
the full decision. Retry the final interval
on disagreement. A majority vote would permit
two faults to mask a correct decision. With
at most two faults one copy is intact. A full
acceptance forces H to be a unit. The previous
backward argument then proves every normal
accepted interval exact on that unit path.
Overloads and eight consecutive failures keep
their old replay rules. The extended interval
must satisfy the same conditional incident limits,
including all copies and their conversions.
Common failures need separate coverage.

At a true prime the nonzero test and accepted
intervals preserve the intended H subject to
the [first-prime risk assumptions](gfn_clipped_recovery.md).
At a composite a false full proof still requires
an overload on a job that avoided quarantine.
Keep both execution debits, 39 extra replay
pairs, the lookup tail, 4,625-second setup on
every job and retry, .01F in the previous
absolute price convention, and 5% retry
arithmetic premium. Even retries on earlier
intervals pay for the terminal stage. A full
generic replay costs 5,753,913.594923 seconds
rounded up with 10% extra arithmetic. Pay for
82 original and 78 additional generic powers,
41 wide runs, generation and the 100-year
winning proof and independent audit reserve.
The total fixed charge is 133.130271 years.

A valuation \(a=v_2(D)\) moves aL steps
from mixed to the slower plain rate. For any
n members the maximum total a is
\(\sum_{j\ge1}\min(n,C_j)\) where \(C_j\)
counts candidates divisible by \(2^j\).
The maximizing sets are nested. Using the
whole interval before any screening gives
13,818,094 and 13,937,290 at the two quotas.
Among survivors 1,884,970 have valuation at
least three and 1,111,021 at least four.
The exact upper sums are \(3n+2557519\) in
this quota range. This charges the worst case
without assuming a distribution for deeper
survivors. Independent pricing matched the
histogram, totals and terminal counts.

## Conditional 50% comparison

For 79 bits keep the [same conditional hazard and shortage formula](gfn_rectangle.md#matched-cost-results).
Assume 2,701.19186047 years for screening,
half the previous full grid price at this
depth. This is a transfer assumption. In
particular, the larger axes can exceed 16
bits and a new implementation must demonstrate
the position cost and the lookup tail.

| Quantity | Nominal | Supply stress |
| --- | ---: | ---: |
| Jobs | 1,660,976 | 1,678,004 |
| Score before quota | .5000873782081 | .5000875431533 |
| Score at quota | .5000875875814 | .5000877502646 |
| Retry cap | 3,304,545 | 3,338,383 |
| Prime, quarantine and overload bound | .000212315 | .000256321 |
| Price before extra trailing zeros | 110,304.88 | 111,406.63 |
| Whole-strip valuation ceiling, years | 110,965.06 | 112,072.51 |
| Live valuation sums | 7,540,447 | 7,591,531 |
| Live valuation surcharge, years | 360.26 | 362.70 |
| **Projected T4-years** | **110,665.14** | **111,769.33** |
| Previous partial-band plan | 112,760.61 | 113,927.51 |
| Saving, years | 2,095.47 | 2,158.18 |
| Percent saved | 1.85834% | 1.89434% |
| Speedup | 1.01894× | 1.01931× |
| Primary price increase at break-even | 2.01005% | 2.04921% |
| Double the assumed screening price | 113,366.33 | 114,470.52 |
| All steps at the plain rate | 112,822.04 | 113,949.60 |
| Inconclusive debit .0001, resized | 110,696.13 | 111,800.65 |
| Inconclusive debit .001, resized | 110,975.16 | 112,082.73 |

An additional enumeration of ordinary binary
exponentiation at every x reduces the per-copy
upper counts to 617 squares and 327 products,
both attained at 66,185. At 17.860579 seconds
per copy the central and stressed sensitivities
become 110,662.24 and 111,766.40. The difference
from the original provisional Mersenne number
is much smaller than the uncertainty in either
model. Compare with the fully charged partial
band for matched costs.

At natural length \(2^{23}\) the coefficient
bound needs at least four conventional 32-bit
fields, with 1.394× as many transform butterflies
as six fields at \(2^{22}\). Packing in radix
\(B^2=2^{16}D^2\) recovers the old field lengths.
Now \(D^2\) has 64 bits, and only 2,415 live
D have enough factors of two to bring its odd
part down to 32 bits. A validated packed carry,
measured costs, 79-bit supply, conditional prime
and witness rates, and execution evidence are
open. Retain the 112,760.61-year reference until
those new arithmetic assumptions are addressed.
Next test an exact carry via two divisions by
\(256D\) for each packed-radix division.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_doubled_order.py
~~~

Three local runs including the supply and cost
refinements, an endpoint and witness check and
a combined regression of the two older censuses
and pilots used 13.32 CPU / 14.70 wall seconds
on one low-priority M4 thread.
Peak RSS was 340,230,144 bytes. The independent
GMP pilot with its own census used 2.54 CPU /
2.58 wall seconds, peak RSS 137,969,664 bytes.
Small independent controls used .448 CPU seconds
for the wider exhaustive test and .23 for the
fixed-three comparison. No target-sized proof,
accelerator work or cloud charge.
