# Can changing retained sides make distinct mixed exponents share a long prefix?

## Protocol · December 21, 2026

The [fixed schedule](gfn_shared_head.md#certified-separation)
already caps a common leading word at 44 bits, using the
gap between logarithmic codes. Compute the **exact** longest
word by certified binary floors. Then allow each input to
change its retained sides, including input-dependent choices.
Keep the same candidate, witness and component power for
each retained prime. Use the full unsieved two-axis grid.
This is a superset comparison with no target primality labels.

* For \(B=16xy=2^s d\), d odd, use \(L=2^{23}\). For
  each distinct odd prime p in d let \(w_p\) be the least
  p-power at least \(2^{37}\). Omit any product u of
  complete prime powers of d where \(u<2^{2s}\) or
  \(u=385\). Include the prior omission policy separately.
  Test the exact number of distinct products and the largest
  common leading word of \(H=d^L/W\), with W the product of
  retained \(w_p\). Require at most 55 shared leading bits
  on **all** pairs of different products. Reject on any
  missing axis, insufficient precision, ambiguous interval or
  a larger common word. Multiple presentations of the same
  product count once. Never apply one candidate's projection
  to another without reduction.
* Use two independent projections, fixed-point sums and
  direct Arb interval logarithms, for every pair capable
  of sharing 40 bits. Check all cases of the coarse
  near-neighbor filter against exhaustive sorting on a
  small subgrid at reduced precision. Match the known
  fixed schedule spacing or explain a discrepancy. Price
  even free shared steps, free projection and a free choice
  of sides on both wider quotas. Require less than .02
  T4-year per scenario in this generous model. Charge no
  speed benefit unless a real cheaper schedule results.
* One local priority-19 thread, no accelerator, no training
  or holdout ranking. Log the time and peak memory for
  the checker and the independent power checks. No search
  over physical prime candidates.

### Follow-up before recovering the extremal witnesses

The first pass found a 56-bit maximum, rejecting the
55-bit prediction by one bit before printing the two
endpoints. Keep the failed prediction. Repeat with
different coarse-bin widths and require the same maxima,
the same small spacing and identical candidate counts.
Use a sparser reduced control that discards isolated
points. Separate the always certified \(u\le255\)
or \(u=385\) cases. For the wider envelope check the
actual index inequalities on both maximizing witnesses.
The broad size condition alone is a superset of that
proof criterion. Report a claim about actual admissible
maxima only if both certificates are available. Otherwise
report the wider result as an upper bound. No additional
records are to be tested for primality.

### Shallow screen on the two extremal pairs

The second pass found raw common words of 43 and 56 bits.
Check just the four witness products against odd-power
primitivity, the original ascending-list endpoint and
all progression primes through 40 bits. Test modular
powering both directly and by 23 squarings. Retain a
struck witness and any unresolved later screen status
explicitly. This is a four-row membership check with
no new prime labels or full scans.

## Scope and maximum prefixes

For each D on the [two-axis grid](gfn_shift_four.md#inventory-and-the-shared-calculation),
write \(D=xy=2^{s-4}d\). The leading bits of the paid
mixed exponent \(H=d^L/W\) also start the exponent
\((16D)^L/(2W)\). Appending zero bits preserves the
leading mantissa. The [order proof](gfn_order_remainders.md#a-deterministic-order-bound)
uses \(V=\prod_{\rm retained}(w_p/p), U=u^L V\).
Every omission certified by \(U\le F^2\), where
\(F=2^{sL}\), satisfies \(u<2^{2s}\), since u is odd.
The [additional remainder gates](gfn_order_remainders.md#five-computations-shared-by-the-whole-search)
allow all \(u\le255\) and 385. Enumerating the union
of the two size ranges therefore covers both mechanisms.
This allows some choices outside those proof criteria.
The protocol holds the component powers fixed. A different
certificate, higher prime powers, reordering multiplications
or a common modified exponent requires a separate analysis.

| Policy | Maximum common bits | Pair of \((D,u)\) witnesses | Common prefix as integer |
| --- | ---: | --- | ---: |
| Fixed smallest-power omissions | 43 | (54494555150,7), (54418062146,7) | 4637897599285 |
| Any omission through 255 or 385 | 56 | (53561765378,67), (52633440580,1) | 38269873852055178 |
| Also any \(u<2^{2s}\) | 56 | Same pair | 38269873852055178 |

The 55-bit prediction failed. Both maximizing variable
choices meet the short omission rule and the two ordinary
index inequalities \(U^2<N,\ U<F^2\). The four pairs of
axis inputs in table order are (239050,227963),
(242098,224777), (240647,222574), (238252,220915).
All four odd vectors are primitive. Both methods of taking
the power of \(16D\) agreed for all 4,882 progression
primes below \(2^{40}\), with no strikes. Each D is
within the 3,600,000th [ascending 40-bit boundary](gfn_shift_four.py)
56,032,534,376. Thus the maxima are attained on that actual
inventory. On later survivor subsets these are upper bounds.
No claim is made about the primality of any of the four.

## Exhaustive separation without full-width powers

Both axis digests agreed with the project after independent
trial division. The [streaming checker](gfn_axis_separation.cpp)
first keeps one presentation of each D by sorting D and the
23-bit pair index together. For each kept presentation it
merges the prime powers of x and y at shared primes. All
products of whole powers in ascending prime order are
generated, stopping above the larger of \(2^{2s}-1\) and
385. A nine-bit mask suffices. There were 5,360,223
different D and **54,195,523** resulting (D,u) choices,
including those later excluded by primitivity or screening.

For \(S=2^{64}\) assign the integer code
\[
 C=\sum_{p^e\parallel d}e\lfloor SL\log_2 p\rfloor
       -\sum_{\rm retained}\lfloor S\log_2 w_p\rfloor
       \pmod S .
\]
The two axis sums subtract the correction twice for a
shared prime. Add it back once, then restore any omitted
corrections. The largest d is below \(5^{16}\), each odd
prime is at least five and no more than nine are distinct.
Consequently \(\log_2(H)S\) differs from C modulo S by
between −9 and 15 ticks. Every code was over 25 ticks
from both ends, removing any wrap. The derivative of
\(2^z\) is above .69 for \(0\le z<1\). Sharing 40
leading bits implies a normalized mantissa distance below
\(2^{-39}\), hence an integer code distance at most
\[
 R=\left\lfloor100S/(69\cdot2^{39})\right\rfloor+25 .
\]

Mark bins containing multiple codes by two packed bit
vectors. Retain every point in such a bin and every point
within R of a bin edge. The bin width exceeds R, so both
members of every relevant pair survive. Sort these points
in successive contiguous ranges, remembering the final
point of the previous range, and emit each point with at
least one neighbor at distance at most R. Adjacency
suffices since any other close point has one at least
as close on the same side.

The two full runs used 27 and 28 high bits for the
bins. They retained 18,037,061 and 9,976,947 records
before sorting and each emitted 15,374. A reduced
48-by-48 grid had 2,304 products and 22,899 variants.
On the sparse control the bin filter reduced these to
6,004 before sorting across six groups. All 464 emitted
records agreed with a direct full sort at the reduced
radius. The [independent endpoint verifier](gfn_axis_separation.py)
recomputed all emitted mantissas using 192-bit Arb on
the whole d and whole W. All 96-bit leading floors were
unique. Observed signed code errors after flooring were
−3 through 8. The minimum fixed-policy gap of 2,269,405
matched the earlier method, and it fell to 581 for
variable omissions. The 96-bit floor sort determines
each maximum exactly. Every group sharing at least 40
bits and containing two different D had all its records
emitted and contains adjacent entries from different D.

## Price at the wider quotas

At a common node of t bits, compute \(3^e\) for the
prefix integer e. A product-modulus power followed by
reduction into the individual moduli is valid even if
they overlap. It requires a wider representation and
extraction. To bound the possible benefit generously, let
every shared node, product, reduction, conversion, side
choice and scheduling change cost zero. Still require the
existing remaining lane steps, retries, verification,
proof, independent replay and audit. No positive gain
from changing the rest of the proof is assumed. A
t-bit prefix directly shares just \(t-1\) mixed steps.

Let \(a_t\) count neighboring entries with different D
and exactly t common leading bits, in order of mantissas
for the complete variable list. Starting at t=40 the counts
are

~~~text
1438 694 348 165 72 41 9 14 4 1 2 1 1 0 0 0 1
~~~

For a prefix group of k selected distinct D, the full
sorted group contains at least \(k-1\) transitions
between different D. Indeed the number of runs is at
least the number of represented products. This applies
even if the unchosen variants of those products remain
in the group. A free group with \(k\ge2\) saves at most
\(k\le2(k-1)\) individual steps at that depth.
For n jobs the resulting total cap is
\[
      38n+2\sum_{t=40}^{56}(t-39)a_t=38n+2(5421).
\]
The first term charges every job at every depth from
two through 39. For fixed omissions the sum is 55 and
for the small-gate set it is 1,629.

At the [mixed price](gfn_wave_shared.py) .00648008869930816857
seconds and 31,557,600 seconds per year, charging 55 steps
on every job would bound the two savings at .017645687 and
.017824095 T4-years rounded to nine decimals. Using the
depth count instead gives the following ceilings with
[the wider terms](gfn_skip_weave.md#campaign-sensitivity).

| Density | Jobs | T4-year reference | Steps saved at most | T4-years saved at most | Percent | Speedup ceiling |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Nominal | 1,562,424 | 112,524.879600 | 59,382,954 | .012193792 | .000010837% | 1.0000001084× |
| .99 | 1,578,221 | 113,642.206628 | 59,983,240 | .012317056 | .000010839% | 1.0000001084× |

These are conditional per-step price comparisons on the
same list and admitted odds. No extra pool or probability
is counted for alternative exponents. A product operation
or conversion with positive cost can only consume part of
this allowance. Credited time saving is zero, 1×.

## Reproduction

Use a single priority-19 M4 thread. The driver compiles
its local C++17 checker in a temporary directory.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_axis_separation.py
rtk proxy /usr/bin/time -l nice -n 19 env OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -c 'from gfn_axis_separation import witness_checks; witness_checks()'
~~~

The initial full run through the failed prediction took
8.43 CPU seconds, 9.47 elapsed and peak 236,404,736 bytes.
The recovered witness run used 7.37 CPU seconds, 8.14
elapsed and peak 215,973,888 bytes. The shallow four-row
check used .25 CPU seconds, .37 elapsed and peak 46,448,640
bytes. A separate depth-price replay used .15 CPU seconds,
.29 elapsed and peak 45,400,064 bytes. The full timings
include local compilation. There was no device or cloud use.
