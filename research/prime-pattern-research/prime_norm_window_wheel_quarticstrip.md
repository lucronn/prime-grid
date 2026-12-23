# Sixteen quartic exponents from three sliding binary fractions

## Protocol · December 20, 2026

The [short quartic square](prime_norm_window_wheel_quarticmix.md)
is still too expensive at TF17. Estimate the effect
of deep sieving on the actual 102-unit pool before
expanding it. For each prime above \(2^{17}\) scan
the full \(2^{21}\) exponent strip. Never charge for
fewer than all exponents, including positions outside
the eventual arithmetic cut. Compare a scalar recurrence
to a proposed 16-lane byte test. Reject the test at
one missed factor. Require improvement of the median
paired process time in both independent high ranges
before crediting even a local gain.

1. For \(X=2^a\), an exact strike requires
   \(4^a+4^{-a}+t2^a+v=0\bmod p\). At block start
   \(a\), take residues \(Z=4^a,\ I=4^{-(a+15)}\)
   and \(Y=2^a\). Extract 38, 38 and 23 high binary
   fraction bits of \(Z/p,I/p,Y/p\). At lane \(k\)
   use eight-bit windows sliding by \(2k,30-2k,k\)
   respectively. Prove necessary conditions for both
   signs and verify all retained lanes by exact
   substitution. Test unsigned modular wrap, reciprocal
   quotient corrections and the inverse jump. Include
   controls for a dropped boundary and an incorrectly
   oriented inverse. No exclusion by an approximate
   quotient alone.
2. Use deterministic seed 20261220359. Check eight
   primes just above the TF17 region on shorter strips,
   comparing every strike to direct independent powers.
   Exercise every lane including endpoints and each
   admissible sign. Time four primes per high band at
   42, 48, 54 and 58 bits, on the full raw strip, three
   passes alternating order. Use the first two bands
   as development, the last two as confirmation. Compare
   the entire hit sets and report actual coarse retention.
   Include setup and endpoint checks. Use one M4 thread,
   target below four CPU seconds. No production-depth
   sieve, target Euler powers, GPU or cloud.
3. Price serial publication and powers at \(k=40,\ldots,58\)
   with 1, 5, 10, 100 ns per exponent and an observed
   rounded sensitivity. Use an upper prime count,
   10 microseconds per prime setup including emission
   and marks, and an additional 5 ns per integer for
   prime generation. Keep 10,909,730 actual TF17 slots.
   At depth \(k\), hypothesize survival mean at least
   \(.9(17/k)\) of this total, variance at most 100
   times the mean. Bound shortage by Cantelli, charging
   .001 on top of .002002 and the random carry debit.
   For surviving labels use independent prime probability
   \(ke^\gamma/(4a_{\max}+1)\), with \(a_{\max}\)
   the last raw exponent. Report the minimum mean and
   variance sensitivity and a half-rate control.
4. Use the existing reserve, raw, handoff, proof,
   correction and independent replay costs, charging
   the maximum exponent and possible signed correction
   count. Compare linear width, the previous direct
   proxy normalized at 102 and a direct model normalized
   instead at the original 9M reference with cost 24.
   Give a required real square time to beat 138,000
   years at .50. Preserve the independent-prime and
   unmeasured-price caveats. No calendar credit from
   a component benchmark or unobserved survival alone.

### Follow-up after the paired run

All high strips had zero exact hits, and the strict
upper-edge control survived the small random sample.
Keep the original timed medians. Construct separate
congruence hits at every lane by taking the nine
prime values of the quartic at exponents 11 to 14
on the original grid. Add \(p-1\) to the small
exponent and subtract the lane index for an even
block start. This tests the general arithmetic on
44- to 57-bit inputs. Include both signs at each
parity. A finite search just above \(256\cdot63\)
found \(p=16139,a=985,v=-53,t=1\) to test
the discarded byte boundary. Check the complete
scalar and filtered blocks and the explicit target
hit independently. Recheck exact original hit
counts and flags after generalizing the test start.
Exclude these added inputs from the timed pilot.

## Measured result

The byte filter reduced the median cost of the
sampled prime-by-exponent scans by 71.24–71.29%
(3.477–3.483×). It agreed with the scalar scan on
every strike. For a fixed deep sieve and the
Mersenne-normalized arithmetic price the corresponding
projected total saving is 4.51%. Real prime yield and
the price of a full quartic square are still open.

### Exact test

For a block of 16 exponents starting at \(a\) set
\[
 Z=4^a\bmod p,\quad I=4^{-(a+15)}\bmod p,\quad
 Y=2^a\bmod p .
\]
At lane \(j\), the three normalized remainders are
the fractional parts of
\(2^{2j}Z/p,\ 2^{30-2j}I/p,\ 2^jY/p\).
Call their first bytes \(A,B,C\), with a byte defined
by flooring 256 times the fractional part. Let
\(e_A,e_B,e_C\) be the respective remainders after
the floor, each in \([0,1)\). A strike at sign \(t\)
requires
\[
 A+B+tC+e_A+e_B+t e_C+256v/p=0\bmod256 .
\]
Since \(|256v/p|<1\), the plus case requires
\(A+B+C\in\{-3,-2,-1,0\}\bmod256\).
The minus case requires
\(A+B-C\in\{-2,-1,0,1\}\bmod256\).
The reverse inverse stream avoids scaling \(v\)
by a large power. These inequalities were also
derived independently by the prime-researcher agent.
Add three and two to the two byte sums respectively
and retain a lane if their unsigned minimum is below
four. A retained lane is always checked using exact
residues, both signs and the congruence on \(v\).

The [M4 implementation](prime_norm_window_wheel_quarticstrip.c)
gathers the bytes from the three prefixes on little-endian
AArch64. For an odd prime \(p<2^{58}\) let
\(l=\lfloor\log_2p\rfloor,\ R=\lfloor2^{64+l}/p\rfloor\).
For \(0<r<p\) and \(b\le38\),
\(\lfloor rR/2^{64+l-b}\rfloor\) underestimates
\(\lfloor2^b r/p\rfloor\) by at most one since the
unrounded error is below \(2^{b-63}\).
The tentative remainder lies in \([0,2p)\), so
unsigned low-word subtraction is exact. Correct
once if it is at least \(p\). Shifting that prefix
right by \(b-d\) gives the quotient for every
\(0\le d\le b\). Recover the exact residue with
one low-word subtraction. This includes the next
block's \(Z,Y\) at shifts 32 and 16. For the inverse
use \(u=-I p^{-1}\bmod2^{32}\) and replace \(I\)
by \((I+up)/2^{32}\). The numerator uses widened
arithmetic. The new residue is in \((0,p)\).

### Checks and timings

The [independent check](prime_norm_window_wheel_quarticstrip.py)
generated eight 18-bit primes with seed 20261220359.
On 524,288 total positions the filter retained 16,436.
All 113 actual strikes agreed with direct powers and
modular inversion. Together they exercised all lanes
and both signs. Reversing the inverse orientation
missed 110. The strict edge control missed none
on this sample. At \(p=16139,a=985,v=-53,t=1\)
the first two bytes sum to 209 and the third is 47.
The plus sum is exactly zero modulo 256 and the minus
test fails. The strict control loses this real strike.

Each high band used four different primes over
\(2^{21}\) exponents each and three paired passes
with alternating order. The original medians use M4
process CPU time including initial powers and final
checks. The two higher bands were held back for
confirmation. All 48 pairs favored the filter.
There were zero exact hits at these sampled high primes.

| Prime bits | Scalar ns/site | Filter ns/site | Speedup | Retained |
|---:|---:|---:|---:|---:|
| 42 | 2.4500 | .7045 | 3.4775× | 3.1013% |
| 48 | 2.4812 | .7124 | 3.4829× | 3.1033% |
| 54 | 2.4483 | .7031 | 3.4822× | 3.0944% |
| 58 | 2.4505 | .7048 | 3.4770× | 3.1014% |

To force high positive cases, all nine prime
quartic values on the protocol's small exponent
grid were used as trial divisors. Taking the target
exponent to be the small exponent plus \(p-1\)
restores the identical residue while making the
divisor proper. The 72 constructed positions cover
all 32 lane and sign pairs. Independent polynomial
substitution over every label in each block confirmed
the full hit lists. The second run after introducing
variable block starts reproduced all original hit
counts and retention fractions. The high speed
ratios ranged from 3.396 to 3.533. No constructed
hits enter the original medians.

### Conditional deep-sieve budget

The 10,909,730 [TF17 slots](prime_norm_window_wheel_quarticprice.md)
and their coverage by the [recoded primary](prime_norm_window_wheel_quarticmix.md)
are established. For the uncomputed deeper lists
let \(M\) denote survivor count and put
\(\mu=.9(17/k)10{,}909{,}730\).
Assume \(E M\ge\mu,\ \operatorname{Var}M\le100 E M\).
This is a sensitivity for unknown deeper exposure
on a fixed strip. For \(r\) required positions,
Cantelli gives the shortage bound
\[
 \Pr(M<r)\le\frac{100\mu}{100\mu+(\mu-r+1)^2}
\]
when \(\mu>r-1\), since the right side decreases
as the mean increases. Conditional on the survivor
set, assume independent prime probability at least
\(k e^\gamma/340581413\). Take the smallest \(r\)
at a .50 score with .002002 execution, .001 shortage
and \(2^{78}e^{-80}\) carry losses deducted.
At TF51 this gives 2,621,510 primaries against a
minimum assumed mean of 3,272,919. Throughout the
grid the carry argument covers the number of paths.
At half rate, exhausting the assumed floor of the
mean yields only .35067 after the same debits.

| Depth | Mean floor | Required | Shortage bound | Largest variance/mean for .001 | Required fraction of nominal mean at 100 |
|---:|---:|---:|---:|---:|---:|
| 40 | 4,172,972 | 3,342,425 | .000605 | 165.47 | .85674 |
| 48 | 3,477,476 | 2,785,355 | .000725 | 137.89 | .87093 |
| 52 | 3,209,978 | 2,571,097 | .000786 | 127.28 | .87766 |
| 55 | 3,034,889 | 2,430,855 | .000831 | 120.34 | .88257 |
| 58 | 2,877,912 | 2,305,121 | .000876 | 114.12 | .88737 |

Use the prime count upper bound
\(x/(\log x-1.1)\) for \(x\ge60184\),
rounding up. Charge \(5x\) ns and a further
\(10{,}000+2^{21}\delta\) ns per prime through
\(x=2^k\), with \(\delta\) the phase price. Include
the initial TF17 work separately. The additional
prime generation, setup, emission and marking prices
are assumptions. The measured pilot covers the
scan and hit generation on sample primes only.
[Dusart, Estimates of some functions over primes](https://arxiv.org/abs/1002.0442).

Add 75 reserve days, all \(41\cdot2^{21}\) raw
positions at .001 seconds, 2,001 seconds of setup
including threshold generation, the table upload,
eight bytes per raw position and primary at 320 GB/s,
one second per handoff, six .010 second corrections
per primary and six .015 second corrections for a
single independent deterministic base-six replay.
Every power pays the maximum 340,581,411 squares.
The primary includes the 3 MiB threshold read per
square. The random-error debit includes all tested
paths. Use one M4 thread followed by one T4.

The linear primary costs 6.2150 ms. The direct
proxy in the last study scales arithmetic by \(21/33\)
relative to the 102 calibration, giving 3.9586 ms.
Anchoring direct additions at the historical 9M
Mersenne reference instead gives \(21/24\) and
5.4393 ms. Scale the 102 replay consistently.
The historical reference is a different arithmetic
family. These are hypothetical throughputs.

| Phase ns | Best linear years (depth) | Best 102-normalized years (depth) | Best 9M-normalized years (depth) | Maximum primary ms to beat 138,000 |
|---:|---:|---:|---:|---:|
| .8 | 179,348 (52) | 115,514 (51) | 157,408 (51) | 4.7533 |
| 1 | 180,227 (51) | 116,387 (51) | 158,282 (51) | 4.7225 |
| 5 | 188,711 (49) | 121,907 (48) | 165,870 (49) | 4.4939 |
| 10 | 192,643 (48) | 124,501 (47) | 169,327 (48) | 4.3982 |
| 100 | 207,052 (45) | 133,792 (44) | 182,181 (45) | 4.0869 |

At fixed TF51, changing 2.5 ns per site to .8 ns
saves 7,427 projected years on the same arithmetic
and candidate list. The comparators round the
slowest original scalar median and maximum filter
time up to .1 ns. The 9M-normalized projection
falls from 164,836 to 157,408 years, 4.506%
or 1.0472×. The linear and 102-normalized savings
are 3.977% and 6.041%. At .8 ns even granting
perfect overlap of all deep publication and primaries
gives 140,151 years at TF56 in the 9M-normalized
model using the maximum exponent. The earlier
[direct projection](prime_norm_window_queueprice.md)
remains near 138,000 years. The optimistic 115,514
figure depends on an unverified normalization and
deep survivor law. The next test is to bound actual
exponent mix and cost a staggered publication schedule,
including startup and shortage on partial lists.

### Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 cc -O3 -Wall -Wextra -Werror -std=c11 prime_norm_window_wheel_quarticstrip.c -o /tmp/prime_norm_window_wheel_quarticstrip
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --python 3.12 python -B -u prime_norm_window_wheel_quarticstrip.py
~~~

Two builds, two full runs, a control search and
one price replay totaled 2.54 CPU and 2.89 wall
seconds on one low-priority M4 thread, peak RSS
65,519,616 bytes. No GPU, cloud or production-depth
sieve. No qualifying prime identified.
