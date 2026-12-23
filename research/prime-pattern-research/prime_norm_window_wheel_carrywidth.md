# Narrower squares by exponent and multiplier

## Protocol · December 20, 2026

The [6M bound](prime_norm_window_wheel_randomcarry.md)
used the largest partner weight for every variance term.
The prime-researcher agent proposed using the exact
second moment and each multiplier's own last exponent.
Test \(k=5,\ h=80\) on the previous signed queue with
one table of uniform five-bit thresholds. Keep the
original deterministic 6.3125M verification. The
score must remain at least .50 with the added debit.

1. With \(w=2n/65536\), first try a common \(w=95\).
   Require a proof for every old TF17 input. Check
   every multiplier's last eligible exponent, actual
   paired fields, both signs, exact order, twists and
   both carry passes. Validate the second-moment
   inequality by independent weighted pair sums on
   \(2\le n\le40,\ 3n\le r<5n\). Include a row
   refuting the more optimistic uniform-weight bound.
   Verify the actual Bernstein inequality with
   independent rational comparisons near the cuts.
2. Freeze three adaptive menus before counting their
   use in the sieve. Try integer \(w=90,\ldots,96\),
   then all multiples of \(1/8\) in that range with
   prime factors of \(n\) at most seven, then the
   union. For each menu use the smallest certified
   width per absolute multiplier and 4,096-wide
   exponent bin, clipping the endpoint to actual
   eligibility. Select by coefficient bound only.
   Require two split primes among the first 32
   descending certificates per width with order
   \(P=2^{33}\operatorname{lcm}(165,\operatorname{oddpart}(n))\).
   Bound each field search by 4,096 trials. Skip missing
   pairs, keep every skipped label on a larger width,
   and report any uncovered input. Check if even
   \(w=90,\ U=3\) can pass at the lowest exponent
   with ideal field product, using this rule.
3. Reuse the prior signed strike logic to recover
   counts by multiplier and exponent bin, checking
   prior totals, signed power counts and exact square
   counts. Report width usage, matched projection with
   one five-bit read at 320 GB/s, 1 s plus two copies
   to set up the largest table, and a separate cost
   for one extra full spectral read and write. Compute
   break-even overhead versus the old deterministic
   price and the 6M study. Keep all original fixed
   costs and show a sensitivity to width-specific
   setup per candidate. Avoid transfer of the
   proportional spectral price to a measured time.
4. One low-priority M4 thread. Target under four CPU
   seconds including compilation. No GPU, cloud,
   production powers or new prime labels.

### Arithmetic sensitivity before measurement

The agent suggests a competing metric for the extra
odd radices. Count direct prime-radix complex additions
per unpruned transform as \(n C(n)\), where
\(C(n)=\sum_p v_p(n)(p-1)\).
Prove or disprove \(C(n)\ge24\) on the full open-at-96
range. Price a mixture of the original linear width
metric and this one, each normalized at 96, and give
the crossover share against the four-bit 6M plan.
Check a policy allowed to keep that plan on expensive
branches. Do not assume this direct addition count
for optimized or pruned butterflies.

## Result

A common 95-unit primary passes the tightened range
test on **every** old label. Allowing a smaller width
on each eligible multiplier and exponent bin reduces
the square-weighted mean to 93.978428 units. Within
the spectral price model this gives 495,230 years
versus 531,179 on the same 7,690,190 primary inputs,
a 6.77% saving. The narrower schedule has more
arithmetic under direct prime-radix butterflies.
One extra full-array transpose per step eliminates
the projected gain.

### Second moment and exact cuts

At a given site the complete-row weights \(q_j\) of
the [random carry proof](prime_norm_window_wheel_randomcarry.md)
are a power of two and possibly its double. If a
fraction \(x\) are doubled, then
\[
 \frac{n\sum q_j^2}{(\sum q_j)^2}
   =\frac{1+3x}{(1+x)^2}\le\frac98,
 \qquad 9(1+x)^2-8(1+3x)=(1-3x)^2 .
\]
Use this result in the variance only. The largest
individual weight, diagonal contribution and Bernstein
range still use \(\rho=2/n\). With
\(\epsilon=1/64,\ \eta=2^{-52},\ h=80,\ U=|u|\), set
\[
 \begin{split}
 b&=8h\rho(1+\epsilon^2)/3,\\
 A&=4\epsilon^2+8\rho+4(2\eta+\eta^2)+b,\\
 V&=b^2+\frac{9h}{2n}(1+16\epsilon^2)
                   \frac{U^2+2}{(U+2)^2}.
 \end{split}
\]
The per-coefficient failure probability is at most
\(2e^{-h}\) when \((U+2)H_0(n,r)(A+\sqrt V)<Q\).
Here \(H_0=(n+v)2^{a-1}\) with \(2r=an+v\).
For field product \(Q\) test
\[
 G=\frac{Q}{(U+2)H_0}-A>0,\qquad G^2>V
\]
with rational arithmetic. This is a monotone cut in
\(r\). The replay checked the adjacent endpoints using
48-digit decimal square roots. On 44,278 small sites
the uniform-weight ratio one failed 39,308 times and
the sharp ratio \(9/8\) was attained 904 times.

The seed table has independent uniform entries across
the largest width. Give each shorter vector its prefix.
For the option of using four bits, take the upper four
bits of each entry. One 256-digit tile takes five
32-byte sectors at five bits, or four if the high
four bits are kept together. Widths, fields and any
fallback to four bits must be prescribed **before**
looking at the table or its effects. A fixed policy
uses one geometry per label. There is no union over
unused geometries. With the same two true codes per
residue and bounded queue, the first-error debit is
\(2^{78}e^{-80}<5.455\cdot10^{-12}\). A table-driven
retry schedule would need an additional argument.
Only the old full-width deterministic replay certifies
a discovery. Randomized misses receive no proof status.

### Width verification

All 11 widths yielded 32 certified fields each and
two splitting fields for all 19 magnitudes. Each
catalogue used its own order from the protocol.
The [replay](prime_norm_window_wheel_carrywidth.py)
checked exact orders and 1,312 signed twist endpoints.
Every digit has 52 to 58 bits. For \(|u|\le111\)
the separate top correction fits below \(2^{68}\)
by the same two cross terms and squared trit as before.
Use widened products. The bounds
\[
 6(2^{128}+2^{68})+2^{80}+2^{57}<2^{132},\qquad
 111\cdot2^{80}+2^{38}+2^{58}<2^{90}
\]
retain both passes with at least 104 bits per pair.

The third column counts magnitudes with at least one
eligible exponent, and the fourth is the maximum of
the new bound divided by the actual field product
at each magnitude's own last old exponent. The last
column counts primaries under the combined smallest-
width policy on the .50 prefix.

| Units | \(C(n)\) | Magnitudes | Worst load | Primaries |
|---:|---:|---:|---:|---:|
| 90 | 24 | 0 | 62.051327 | 0 |
| 91 | 33 | 1 | 25.642048 | 286,274 |
| 91.125 | 24 | 1 | 22.615845 | 67,810 |
| 91.875 | 30 | 2 | 12.035759 | 331,231 |
| 92 | 39 | 2 | 10.701981 | 61,578 |
| 93 | 47 | 5 | 4.792455 | 806,605 |
| 93.75 | 27 | 8 | 2.562723 | 1,584,707 |
| 94 | 62 | 10 | 2.164265 | 740,896 |
| 94.5 | 26 | 15 | 1.387134 | 1,788,046 |
| 95 | 37 | 19 | .982051 | 2,023,043 |
| 96 | 22 | 19 | .448717 | 0 |

In particular, at 90 units even the earliest \(U=3\)
bound divided by the ideal \(2^{128}\) is 1.5642.
The expression increases with \(U\) after multiplying
out \(U+2\). At 95 the worst magnitude is 39 and
the minimum chosen product exceeds
\(.99970727\cdot2^{128}\). Independent agent analysis
using ideal upper endpoints for the old capacities
gave a conservative .982398 of \(2^{128}\) and the
same minimum product. The independent numerical
refinement used .06 CPU and .08 wall seconds beyond
the earlier check, peak 19,087,360 bytes.

### Matched costs

The [lane counter](prime_norm_window_wheel_carrywidth.c)
includes the original strike routines. It applies the
same algebraic exclusions, order hits and primes through
\(2^{17}\) before reporting live counts for each
multiplier in each 4,096-exponent bin. Direct modular
checks matched 152 positions including 22 survivors.
The 11,152,124 total, 7,690,190 priced primaries through
bin 483, 3,905,883 negative primaries and
2,567,686,879,025,350 charged primary squares agree
with the old queue. Clip the endpoint to that lane's
last possible slot only when checking eligibility.
The price and prime rate still use the upper bin
endpoint. After the earlier .002002 and the new
range debit, .499672057 rises to .500108327382.

Use one T4 with an M4 thread, the [original prices](prime_norm_window_wheel_signedfold.md)
for preparation, sieve, power corrections, checks and
handoffs, one deterministic base-six replay at 101
units, 75 reserve days and the table charges in the
protocol. Normalize the per-step spectral price to
6.6899224 ms at 9M times 92 bits. Charge 128 bits
per position. The last two columns give the remaining
extra µs per square before losing to the original
101-unit and four-bit 96-unit methods respectively.
They include the effect of the table read.

| Menu | Mean units | Years at .50 | % saved vs 101 | Speed vs 101 | µs vs 101 | µs vs 96 |
|---|---:|---:|---:|---:|---:|---:|
| Fixed 95 | 95 | 500,612.94 | 5.754 | 1.06106 | 375.66 | 62.31 |
| Integer | 94.159349 | 496,183.04 | 6.588 | 1.07053 | 430.11 | 116.75 |
| Small prime factors | 94.386902 | 497,382.16 | 6.363 | 1.06795 | 415.37 | 102.01 |
| Combined | 93.978428 | 495,229.66 | 6.768 | 1.07259 | 441.82 | 128.47 |

Adding 100 seconds of extra field and layout work
per primary moves the combined projection to
495,254.03 years. One additional read and write
of all \(2n\) 128-bit positions per square adds
\(64n/(320\cdot10^9)\) seconds per step, moving
that projection to 545,342.18 years. The added
transpose sensitivity is a cost test. Its necessity
has not been established.

### Cost of prime radices

For a direct unpruned prime-radix transform,
\(C(n)=\sum v_p(n)(p-1)\) gives additions per point
by summing the direct \(p\)-point butterflies at each
level. The prime-researcher agent gave a bound even
between menu entries. At 96 units \(C=22\). Suppose
\(C\le23\) for \(90\cdot2^{15}\le n<96\cdot2^{15}\).
Then \(C-\log_2 n<1.51\), precluding a prime at least
five, since \(4-\log_2 5>1.67\). At most three
factors of three fit. For each \(0\le b\le3\)
the numbers \(2^a3^b\) skip the whole interval.
Thus all strictly narrower widths have \(C\ge24\),
or at least \(45/44\) as many additions overall.
For the combined first-choice menu the ratio is
1.57005. A direct radix 47 is particularly expensive.
This metric does not price optimized prime-length
convolution or pruning by conjugacy.

For a hypothetical arithmetic share \(\alpha\), price
each width's square at its ordinary spectral price
times \(1+\alpha(C/22-1)\), plus its table read.
The fixed 95, integer, smooth and combined first-choice
menus break even versus four-bit 96 at respectively
1.488%, 1.792%, 11.061% and 3.503%. Reselecting the
least-cost eligible plan at each lane and bin, including
the four-bit fallback, gives the following sensitivity.

| Arithmetic share | Years at .50 | Saved vs four-bit 96 | Fallback primaries |
|---:|---:|---:|---:|
| 0 | 495,229.66 | 2.0671% | 0 |
| 1% | 497,589.82 | 1.6004% | 0 |
| 5% | 501,081.83 | .9098% | 2,023,043 |
| 10% | 504,396.03 | .2544% | 4,551,985 |
| 25% | 505,011.51 | .1327% | 7,336,106 |

These are geometry and price results, with no production
throughput measurement. The [direct calendar](prime_norm_window_queueprice.md)
still leads near 138,000 years at .50.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B -u prime_norm_window_wheel_carrywidth.py
~~~

One M4 thread including compilation took 1.56 CPU
and 1.71 wall seconds, peak 54,591,488 bytes. No
production powers, GPU, training or cloud.
