# Repricing deeper preliminary screens on the near-square family

## Protocol · 2026-12-19

Use only the [near-square labels](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearprice.md)
\(L=1+2^{d-1}(b_*+6(u+i))\), \(N=L^2-2\),
\(b_*=7\cdot2^{2045}+3,\ d=166094357,\ i<2^{26}\).
Compare screens through \(2^j\) for integer depths
45 through 63. Keep the same \(2^{2040}\) choices
of start, the same primality certificate and one
independent replay, 75 days reserve, single M4
sieve thread and single T4 at the original rates.
Use serialized costs. Distinguish time to 50%
from the one-year capacity. Count preprocessing
even when the last segments have almost no
strikes. Compare with the 167,689.49-year free-TF84
Mersenne scenario. Do not extrapolate the
Mersenne candidate supply onto these labels.

Use the local product and a central hypothetical
survivor rate \(e^\gamma j/H\), with the same
independent opportunity assumption as at 45.
Check supply and the variance on each depth.
Charge redraws and identify where that assumption
is used. Compare the optimal integer depth under
each linear cost with the original and with a
10-fold root cost, and include a full independent
check of every small-prime root as a variant.
Reject if supply or arithmetic fails, or if
even the zero-linear-price model cannot beat
the reference after the screen is priced.

### Root timing controls

Measure the corrected near-square root locations
on small top intervals at depths 25 and 45, then
fresh 55, 60, 62, 63. Compute both roots of two
in each admissible **prime field**, reconstruct
the slot indices and compare with a separate
direct evaluation of \(L^2-2\) on every index.
Use the same 2040-bit start throughout, with
independent byte and word reductions, and test a
deliberately missing constant. Keep the original
45-bit pilot intact. Use small prime lists from
a deterministic sieve or a proven deterministic
64-bit primality check. For the high intervals
sample a fixed number of consecutive eligible
primes. Time the root kernel separately from
generation and verification. Distinguish the
pilot prime enumerator from a segmented sieve
for a full run. Retain the original 10 ns per
odd integer hypothesis with a sensitivity case.
No large arrays, production candidate tests or
GPU jobs. Use low priority and one thread.

Freeze 2,048 consecutive active primes below each
power of two, listed in descending order by FLINT
primality. Compare repeated double-width division
for the full 2,048-bit multiplier with an alternative
Horner recurrence that multiplies by the radix via
one Montgomery reduction and separately reduces
each limb. Both receive exactly the same prime
list. Take the median of five alternating passes
per kernel. Use the larger of the two fastest
kernel medians from 62 and 63 as the common
high-depth rate. Check the first and last 1,024
separately for correctness, and reconstruct the
multiplier from its original start in the verifier.
For an end-to-end price use the original screen
allowances, include a conservative generation
variant, and compare both the central active-prime
estimate and the upper cost from the finite count.

### Fixed budgets after the first pilot

The initial screen price uses expected time under a
redraw cap. For an actual deadline, pay for one full
pass and lose the entire draw on a shortfall.
Re-evaluate 45–63 at the same high-depth price,
using the upper active count, \(r=.00006\) as a
proposed shortfall bound and the existing .002002
additive execution allowance. Check the variance
at the larger number of tests required after both
charges. Test the central and low density endpoints.
Include 20 and 50 ns per odd integer, and compare
62 and 63 with a smooth local price at one-sixteenth
bit intervals in the 60–63 band. Use upward integer
cutoffs on a dyadic mesh for the latter comparison
or label it as interpolation. No inference of a
globally fastest method.

For a single year cut the bitmap to \(2^{20}\)
raw slots. Only a handful of full tests fit.
Include depths 43 and 44 to avoid discarding a
capacity step, and compare the TF45 kernel median
with the conservative high-depth transfer. Charge
all generation, the 1 ms raw-slot overhead, the
range/strike allowance and the independent replay.
Check the probability of enough positions at the
actual count, without a redraw. Compute the
conditional one-year chance given successful
execution. An additive .002002 error can absorb
the entire annual success probability.

For an arithmetic check on the two residue streams,
compare exhaustive lists at small powers of two
with a separate sieve, handling the first class-seven
activation, segment boundaries and ring wrap. Verify
that the earlier pilot's count and strikes survive
extraction of the common modular-root routines.

## What the deeper screen buys

For integer depths 45 through 63 the fastest central
**fixed-deadline** plan uses depth 63. It needs
**149,569–171,298 calendar years** for a modeled
50% chance on one M4 CPU thread and one T4 in
sequence. This includes one screening pass, the
shortfall risk, 2,064,134 primary tests, one
independent replay, 75 reserve days and .002002
execution loss. The time range varies the linear
term price. The faster endpoint beats the
167,689.49-year [Mersenne budget](LEDGER.md)
which grants free TF84 screening. The slower
endpoint exceeds it. The T4 arithmetic rate and
the prime-density model remain extrapolations.

A one-year run instead admits eight to ten primary
tests after setup and replay. Its modeled chance
given successful execution is about **.000197%–
.000236%** at the common root cost. Deep screening
only becomes economical when many tests can share
its setup. The candidate-generation stage alone
at depth 63 costs about 1,461 M4 years at the
hypothesized generation rate.

### A faster reduction of the start

For \(p\ge5,\ p=\pm1\bmod8\), set
\(b_0=b_*+6u,\ s=2^{1-d}\bmod p\).
The two exact strike classes are
\[
         i=(\pm s\sqrt2-s-b_0)/6\bmod p.
\]
One modular inverse power supplies both terms
involving \(s\). The earlier opposite-trace
family used a different scale. Construct \(b_0\)
once as 32 unsigned limbs and let \(R=2^{64}\).
For each new limb \(a\), the ordinary Horner
step is \((Rv+a)\bmod p\). With **ordinary**
residues on each side, a Montgomery multiplication
with \(R^2\bmod p\) returns \(Rv\bmod p\). Add
\(a\bmod p\) and subtract \(p\) at most once. This
replaces repeated 128-bit division in the
[near-square pilot](prime_near_pilot.c).

The [shared modular routines](prime_two_roots.h)
use \(p<2^{63}\). Each product before Montgomery
reduction is \(<2^{126}\), its added correction
is \(<2^{127}\), and their sum fits 128 bits.
Sums of two reduced residues fit 64 bits.
The multiplication by the inverse of six uses
a widened numerator. A separate verifier rebuilds
\(u\) byte by byte, computes \(2^{d-1}\) and
\(2^{2045}\) by plain modular powers, and checks
both roots in \(L^2-2\) directly. Dropping the
one in \(L\) is the negative control.

The first timed [pilot and price run](prime_near_depth.py)
selected 2,048 consecutive active primes below
each boundary by FLINT primality, then took five
alternating kernel measurements on one M4 core.
The ratio is division time over radix time.
These medians are microseconds per active prime
for both roots together.

| Depth | Division | Radix | Ratio | Direct check |
| ---: | ---: | ---: | ---: | ---: |
| 25 | .55127 | .41895 | 1.316 | 2.66699 |
| 45 | .79932 | .57959 | 1.379 | 2.70508 |
| 55 | .91455 | .67041 | 1.364 | 2.79688 |
| 60 | .94971 | .69580 | 1.365 | 2.78467 |
| 62 | .96973 | .70020 | 1.385 | 2.75732 |
| 63 | .96631 | .69336 | 1.394 | 2.75537 |

All 24,576 roots agreed, and dropping the one
changed every checked remainder. At depth 63
the radix version reduced kernel time by 28.25%.
Sample generation and serialization used .036149
Python CPU seconds. The common high-depth charges
are .70019531 and 2.75732422 microseconds, the
larger values at 62 and 63 for the radix and check.
The extra audit variant charges the direct verifier
on every optimized root. Running a second complete
index generator in production would cost additional
time. The [previous pilot](quadratic_line_radius_strip_singular_grid_shortscan.c)
was recompiled after extracting the shared routines.
It reproduced all three old strike counts and the
1,978,665-prime TF26 census, with fixed-point
product 265801708855961769 at scale \(2^{61}\).

### Supply and the calendar calculation

Use the [finite progression bounds](prime_near_supply.md)
for the sieve only. Their 29th and 30th order
Bonferroni calculations cover the incomplete
\(2^{2040}\)-start interval and give variance
below 68 million on \(2^{26}\) slots. At 63 the
survival fraction is between .04755003 and
.04759605. The entire multiplier band has more
than \(2^{2038}\) distinct screened positions.
In contrast the former four-million-survivor
coefficient reader cannot assume that count on
this bitmap. It can use the 11 MiB alternative
in the supply note if charged for the extra work.

For \(j=43,\ldots,49\) the same mass estimates
apply with \(s=43\log2\le t=j\log2\), and
the calculation uses a looser .01 additive
padding in the active-prime multiplier. On
\([\sqrt B,B]\) the relative theta error is
at most \(8.288/2^{10.75}<.005\) or \(1/(40s)\).
The endpoint, integrated error, fifth integral,
initial range and lower-limit terms total less
than
\[
    1/(40t)+.005/(t-4)+24/(t^4(1-10/t))+.00005<.01 .
\]
From 50 on use .00081 as in the supply note.
The [two-stream generation plan](prime_near_enumerate.md)
needs less than 1.4 GiB for generation and the
8 MiB strike bitmap. Its small replay used
64-index segments and a 16-queue ring, reproducing
507, 3,263 and 21,671 active primes below powers
13, 16 and 19, including queue wraps.

For \(B=2^j,\ t=\log B\) and \(S\) raw positions
use the central active count
\(A=B(1+1/t+2/t^2+6/t^3)/(2t)\), or increase
the multiplier by the appropriate padding above.
At \(g\) ns per odd integer and \(h\) microseconds
per active prime, the sieve seconds are
\[
 C=10^{-9}gB/2+10^{-6}hA+
       50\cdot10^{-9}(6S+2A)+.001S.
\]
The two classes each have at most \(S/p+1\)
hits per active prime, and \(\sum 2/p<3\),
so the strike allowance is conservative.
Use \(g=10\) unless varied. The common generation
allowance covers base primes and initialization.
The rolling-queue throughput is unmeasured.
All production intervals and timings here are
projections, including the cost of a primary test.

Under the same quadratic prime-density heuristic,
conditional on an adequate screened list use
\(p=e^\gamma j/H\) per independent survivor.
Bracket the rate separately by
\(3.6999/(P_{\rm hi}H\log2)\) and
\(3.7003/(P_{\rm lo}(H-1)\log2)\) with the finite
sieve factors. These endpoints vary the local
product and size alone. Neither a finite
prime-supply theorem for \(L^2-2\) nor empirical
independence at target length is available.
Assume zero prior discoveries among the tested
labels. Charge the [deterministic primary and
alternate replay](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearprice.md)
at .0066899224 seconds per square equivalent and
0 to .001 seconds per linear operation, for
25.722–29.567 days per primary. The one successful
test is among the primaries. Use 365.25 days per
calendar year for long projections.

**Expected preprocessing plus a full test prefix.**
The initial comparison uses \(m=\lceil\log(.5)/
\log(1-p)\rceil\) tests and expected sieve cost
at most \(C/(1-r_j)\) under independent redraws,
where \(r_j\) bounds shortage at the higher trial
count. This charges 75 reserve days and replay.

| Depth | Central trials | M4 years | Calendar years at 0–1 ms |
| ---: | ---: | ---: | ---: |
| 45 | 2,872,907 | .02249 | 202,319–232,562 |
| 55 | 2,350,561 | 18.03 | 165,552–190,296 |
| 60 | 2,154,681 | 543.05 | 152,283–174,965 |
| 61 | 2,119,358 | 1,073.99 | 150,326–172,636 |
| 62 | 2,085,175 | 2,124.54 | 148,969–170,920 |
| 63 | 2,052,077 | 4,203.75 | 148,718–170,320 |

With the upper active count, auditing every root
moves both minima to 61 at 152,770–175,080 years.
Ten times the root cost selects 60 at 155,123–
177,805 years. Ten times the generation cost
selects 61 at 153,615–175,925 years. These are
alternative price scenarios on the same family.

**Fixed-deadline 50% calculation.** Use the upper
active count and exactly one screen. For each
depth check that \(r=.00006\) exceeds the
Chebyshev shortage bound at the actual trial count.
Use the least integer \(m\) satisfying
\[
            (1-r)[1-(1-p)^m]-.002002\ge.5 .
\]
A short scan receives zero credit. The execution
debit is additive. Charge \(C\) once and budget
the full \(m\) tests plus one independent replay
and 75 days. The minima across integer depths
45–63 are

| Generation ns | Density | Depth at 0 / 1 ms | Years at 0 / 1 ms |
| ---: | --- | ---: | ---: |
| 10 | Central | 63 / 63 | 149,569 / 171,298 |
| 10 | Low endpoint | 63 / 63 | 149,645 / 171,385 |
| 20 | Central | 62 / 62 | 150,564 / 172,643 |
| 50 | Central | 61 / 62 | 152,665 / 174,835 |

The main row includes 4,205.697 CPU years.
The low-rate row needs 2,065,220 trials. A
smooth interpolation on the one-sixteenth-bit
mesh 60–63 gives 62.6875 and 62.875, at 149,486
and 171,286 modeled years. This small further
change is a sensitivity calculation. The first
pilot sampled integer bit endpoints.

### What fits this year

Use 365 days with the same 75-day reserve.
At a fixed depth the few primary tests require
a far smaller raw population. For \(S=2^{20}\)
the bitmap is 128 KiB. Debit its actual
shortage probability bound from the same
variance proof. The probabilities below are
conditional on successful execution. The
.002002 additive failure allowance alone
exceeds them. The original \(2^{26}\) raw
screen gave .00019731%–.00022680% with the
expected redraw charge at the common root rate.

| Linear ms | Root µs | Depth | Screen days | Tests before replay | Modeled percent |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | .70020 | 44 | 3.8219 | 10 | .0002358600 |
| 1 | .70020 | 46 | 14.7491 | 8 | .0001972610 |
| 0 | .57959 | 45 | 6.6811 | 10 | .0002412181 |
| 1 | .57959 | 46 | 13.1417 | 8 | .0001972610 |

These are the highest priced yields on the
integer grid 43–63 under the corresponding
rates. The last two rows transfer the short
TF45 timing. Even with free preprocessing the
annual capacities at the two linear prices
cannot exceed ten and eight with the reserve
and replay. Deeper sieves raise the per-test
chance slowly while their own cost grows rapidly.

### Reproduction

Compile and run the pilot in a temporary directory.
Each run measures new timings. The last command
replays the price calculation at the first
recorded high-depth charges.

~~~sh
scan_dir=$(mktemp -d)
clang -O3 -std=c11 -Wall -Wextra -Werror prime_near_pilot.c -o "$scan_dir/pilot"
uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_near_depth.py "$scan_dir/pilot"
uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_near_depth.py .70019531 2.75732422
~~~
