# More frequent publication on the same direct search

## Protocol · 2026-12-19

Keep the [TF66 population and arithmetic prices](prime_near_wide.md)
and [annual TF50 population](prime_near_pipeline.md). Compare
16 and 64 equal increments of the cutoff within each previous
doubling. Earlier availability can improve the list used at a
launch without changing the assigned prime probability of a
final survivor. Rebuild the selection index after every new
publication. Charge the restarts that keep the memory small.
Use one M4 thread and one T4, the same independent final-list
prime flags, one reserve, deterministic proof and signed
independent replay.

The preliminary scalar calculation reproduced the two old
crossings and indicated a saving near 500 years. Test it with
decimal arithmetic on both neighboring days, with or without
canceling the common initial range in the survival ratios.
Check a secant bound separately. Include the extra CPU setup,
range charges and transfers even at snapshots that never lead
to a launch. For a year use only the same final TF50 screen,
check the conditional probability and charge sampler shortfalls.
Do not credit the speculative availability of a deeper screen,
cancel an ongoing primary, or restart from a new population.

## Stages and price

For subdivisions \(h=16,64\), final exponent \(D=50,66\),
use \(j=0,\ldots,h(D-43)\) and
\[
 B_j=2^{43+\lfloor j/h\rfloor}(1+(j\bmod h)/h),
 \qquad w_j=\log_2 B_j .
\]
Every boundary falls on a full segment in both of the old
streams, since even the shortest increment is divisible by
\(8\cdot 2^{20}\). Through \(2^{64}\) keep both generation
states and advance both to each endpoint. After that, within
each new subinterval run the two passes consecutively with
fresh state as in the [wide schedule](prime_near_wide.md).
Release both earlier states first. There is no second scan
of an already completed interval.

Write \(\pi_-,\pi_+\) for the [count bounds](prime_near_supply.md)
on active entries at a given endpoint. Use \(S=2^{26}\)
raw positions in the long comparison and \(S=2^{20}\)
for one year. Let \(C=2200000,16\) seconds respectively
for all CPU launch work, \(t=1.03027344,.57958984\) µs
per active entry in the two comparisons through TF64.
Set \(F=60+6S(50\cdot10^{-9})\) seconds. This reserves
60 seconds for bitmap transfer and rank rebuilding plus
six full scan lengths of range work per snapshot. Charge
a separate 1,000 seconds up front for base generation and
activation through TF64, including on the short schedule.
The availability bound through that point in seconds is
\[
 T_j=1000+C+.001 S+(j+1)F+5\cdot10^{-9}B_j+
        (10^{-6}t+10^{-7})\pi_+(B_j).
\]
For \(b=21h,\ j>b\) take
\[
 T_j=T_b+(j-b)(3600+F)+10^{-8}(B_j-2^{64})
 + (1.42431641\cdot10^{-6}+10^{-7})
                \big(\pi_+(B_j)-\pi_-(2^{64})\big).
\]
This charges 10 and 20 ns per odd integer respectively,
two 50 ns range or strike operations per emission, and
a fresh 3,600 seconds per wide subinterval for both base
generators including allocation and reset. The bound
uses a count for the whole interval up to each snapshot.
Emission work adds over actual disjoint subintervals, so
one may subtract the lower count at the fixed origin
once. Repeatedly subtracting it at each intermediate
boundary would introduce repeated count uncertainty.
The displayed upper times increase across all cutoffs.

As in the [original pipeline](prime_near_pipeline.md),
the working, published and attempted bitmaps and one
word index suffice. Draw uniformly without replacement
from the deepest published list, suppressing all attempted
indices. The estimated peak is the larger of 4,154,212,352
bytes before the wide bands and 3,986,673,664 after,
plus at most 256 KiB for 1,473 schedule records at up to
176 bytes each. This is under 4 GiB, excluding independent
T4 arithmetic and checkpoint space. Earlier lists do not
need to be stored.

## Ratio with common factors removed

The [finite supply proof](prime_near_supply.md) through
TF64 and the [wide bounds](prime_near_wide_supply.md)
hold at the actual \(B_j\) with \(w_j\) in place of the
integer exponent. The theta and partial summation estimates
apply throughout the indicated ranges. For the count
relative to \(B/(2\log B)\), use the earlier absolute
errors .01 before TF50, .00081 from TF50 through TF64
and .000214 thereafter. For the first range the
\(\sqrt B\) endpoint in the integral gives at most
\(8.288/2^{43/4}<.005\) relative theta error on the
small range. The lower-end terms cost under .00005 in
the normalized count. The Bonferroni bounds use only
upper cutoffs, so the same per-position mean error
\(\delta=3\cdot10^{-18}\) and variance ceiling
\(V=S+1.62\cdot10^{-10}S^2\) suffice for every stage.

Let \(P(B)\) be the complete-period survival product and
\(\mu_j\) the expected finite list length. Write
\(s=\log B_j,\ t=D\log 2\) for \(B_j<2^D\).
In the ratio \(P(2^D)/P(B_j)\), the TF26 census and all
subsequent terms through \(B_j\) cancel. The per-class
theta error \(x/(840\log x)\) from the wide proof applies
already at \(2^{43}\). With both endpoints, two classes
and two excluded residues per active prime, partial
summation on just the remaining interval gives
\[
 \left|-\log\frac{P(2^D)}{P(B_j)}-\log(t/s)\right|\le
 E=\frac1{210}\left(\frac1s-\frac1t+
                  \frac3{2s^2}+\frac1{2t^2}\right)
                         +\frac2{B_j-2}.
\]
The two reciprocal-square endpoint terms before combining
are \(s^{-2}+t^{-2}\). The integral contributes
\(s^{-1}-t^{-1}+(s^{-2}-t^{-2})/2\). The last term
in \(E\) bounds the logarithmic product tail.
Since \(P(B_j)>2.995/66\), finite-start errors cost
at most \(2\delta/(2.995/66)<2\cdot10^{-16}\).
Hence a lower ratio for the
[nested launch bound](prime_near_nested.md) is
\[
 \frac{\mu_{\rm final}}{\mu_j}\ge
             \frac{s}{t}(1-E)-2\cdot10^{-16}.
\]
Keep the earlier separate lower mean bounds in the
variance terms. A control uses just the original
lower-final to upper-current ratio without cancellation.

## Calendar rule

Use the all-miss schedule. With \(\ell=0,.001\) seconds
per linear operation the primary step and independent
replay cost, in seconds, are
\[
 P=332198947(.0066899224)+332200996\ell+1,\qquad
 R=332198947(.0066899224)+332211232\ell+1.
\]
The one-second handoffs are in addition to the CPU
allowance. Reserve 75 days and \(R\) before counting
primaries. For any chosen deadline launch them as late
as possible, finishing each even if a new publication
would remove it. For time \(T\) left after the reserve
and replay the number launching at or after publication
\(j\) is \(\max(0,\lfloor(T-T_j)/P\rfloor)\) up to the
planned attempt cap. Take differences to find the
individual counts. Use the existing product, variance,
short-list, secant and capped-randomness calculations.
Only the distinct final survivors get independent
prime flags of probability \(e^\gamma D/332192808\).
The calendar comparison assumes no prior exclusions.

## Results

The 64-subdivision schedule with the common-product ratio
gives **139,864.64–160,604.24 modeled calendar years for
50%**, saving 511.55 and 511.52 years against the original
TF66 comparison. These are .3644% and .3175% reductions.
The final sieve itself completes in 57,669.22 projected
years. Most of the gain comes from using deeper lists
during that period.

| Subdivisions | Ratio calculation | 0 ms years | 1 ms years | 0 ms secant years | 1 ms secant years |
|---:|---|---:|---:|---:|---:|
| 1 | [Original](prime_near_wide.md) | 140,376.19 | 161,115.76 | 140,637.91 | 161,343.55 |
| 16 | Separate | 139,913.99 | 160,653.54 | 140,105.84 | 160,821.22 |
| 16 | Common canceled | 139,885.35 | 160,624.88 | 140,072.82 | 160,788.81 |
| 64 | Separate | 139,893.13 | 160,632.71 | 140,081.83 | 160,797.63 |
| 64 | Common canceled | 139,864.64 | 160,604.24 | 140,049.01 | 160,765.41 |

The revised schedules also charge the extra setup and
range passes above and use one cumulative count after
TF64. The original retained an upper and lower count at
TF65, costing about 8.46 additional years of CPU time.
Both less precise secant crossings of the 64-part
calculation also improve on the original product crossings.

| Linear ms | Days | Primaries | At final depth | Previous day | Reported day |
|---:|---:|---:|---:|---:|---:|
| 0 | 51,085,560 | 1,986,055 | 1,167,160 | .499999897292 | .500000014403 |
| 1 | 58,660,699 | 1,983,989 | 1,271,584 | .499999961364 | .500000078048 |

The adjacent days bracket the stated sufficient budgets
for this rule. They include .002002 absolute execution
loss. Convert to years using 365.25 days.

For one 365-day calendar year the two models fit ten
and eight primaries respectively. Two in each plan can
launch on the final list. Retain the earlier annual rate
of .57958984 µs per active entry through TF50, from the
[shallow timing comparison](prime_near_pipeline.md).

| Publication | 0 ms conditional percent | 1 ms conditional percent |
|---|---:|---:|
| Original | .000259242195% | .000208367187% |
| 16, common canceled | .000261099912% | .000209998774% |
| 64, common canceled | .000261211042% | .000210110093% |
| 64, secant check | .000261211036% | .000210110090% |

These annual probabilities are conditional on successful
execution. The absolute .002002 allowance would remove
the entire annual lower bound. Both calendar comparisons
depend on the specified final-list prime model and the
projected sustained CPU and T4 times. No full-size test
or generation benchmark was performed.

## Checks

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_near_snapshots.py
~~~

A separate floating-point calculation first reproduced
the original 51,272,405 and 58,847,533 day results and the
two original annual probabilities. It then searched for
the new crossing days. The [decimal replay](prime_near_snapshots.py)
checks both days in each of 16 product or secant brackets,
the eight annual schedules, alignment, the ordering of the
upper publication times, the integer-depth count and
survival enclosures, and the first and last launch in
each occupied block. The replay charges the extra 1,000
setup seconds even in the annual comparison. It used
.27 M4 CPU seconds, .30 wall seconds and 31,997,952 bytes
peak RSS. No GPU or cloud resources were used.

