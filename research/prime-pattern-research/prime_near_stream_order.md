# Pricing the two public sieve streams separately

## Protocol · 2026-12-20

Return to the [direct near-square calendar](prime_near_precision.md)
on the same \(2^{26}\) positions, 2,040-bit uniform start,
zero prior exclusions, two fixed stopping points
\(1168,1344\) in units of \(2^{57}\), same prime model,
publication rule, execution allowance, 75-day reserve,
T4 proof and independent replay. Keep every stage
through TF64. Test two proposed improvements above TF64
on one low-priority M4 thread. Neither changes the
actual final sieve or uses an unpublished strike.

1. The active prime classes 1 and 7 modulo eight have
   identical two-root benefit per prime of equal size.
   The [existing kernel](prime_near_wide.c) does a variable
   search in the former class. Predict log survival removed
   per second by the all-in cost of a public band. Merge
   the two increasing price sequences, paying two passes
   per publication. Compare equal pricing, the predicted
   ordering and its reversal, all with the identical work
   at the final cutoff. Require at least 100 modeled
   years saved at both T4 prices for a material ordering
   gain. Reject any mismatched strike, or a nonpositive
   out-of-panel paired difference at the 95% bootstrap
   lower endpoint. Keep the measured and modeled charges
   distinct.
2. Separate the [queue offset](prime_near_compact_queue.md)
   from the size of the direct flag array. Keep a
   \(2^{16}\)-position due bucket and the six-byte
   codec, but mark direct primes through \(2^{20}\)
   once on a \(2^{20}\)-position segment, then process
   sixteen due buckets on its slices. Test 15 ns per
   odd input against 20 at the same component prices.
   Reject on any missed emission, any width, memory
   or generation-price violation, or failure to save
   at least 100 years at both linear prices without
   any class cost assumption. Price the combined change
   on the same positions. Record sensitivities for
   larger flag segments as projections only.

### Timing and rejection criteria fixed before measurement

Use the existing doubling mode at 66 and 68 bits,
also requiring agreement with binary powering. In
each width take 12 disjoint public windows, each
512 successive primes of each class after the
boundary. At width 66 use \((17+3j)2^{60}\) and at
68 use \((65+7j)2^{60}\) for \(0\le j<12\). The
first four windows per width train the prices. Use
the existing seed 20261219 there and 20261220 on
the eight remaining windows. Verify indices by
direct Python substitution. Alternate the order
of classes by window, using five alternating kernel
passes per panel. Pair the class medians by window.
Freeze the positive half-difference at the smaller
of the two training median half-differences, rounded
down to .025 µs and capped at .375 µs. Hold the
historical mean charge fixed and label the split
a sensitivity. Keep the public generation and two
50 ns strike charges. Use 4,096 paired resamples of
the eight holdout windows per width, seed 203.
Report absolute levels including any failure of
transfer. Retain the ordering comparison if the
100-year threshold fails as a negative result.

For the reduced queue replay use both residue streams
on restart bands separated at 0, 131072, 393216,
786432 and 1048576. Use 128 flags per direct segment,
eight per due bucket and 256 ring slots. Check all
positions with a direct sieve, including delayed
activation, later slices and wraparound. Reject the
deliberate wrong-slice control. Verify separately at
physical widths that all direct primes activate by
TF64 and all offsets keep the original safety margins.
Use one compiler process at a time in temporary storage.

Reproduce both old crossing days. Use the same conservative
nested bound, test the preceding day on every comparison
and use exact Decimal products to check the end signs.
Only the order and generation prices above TF64 change.
Check the equal-price sort against the published grid.
Model a sustained component price only if its underlying
assumptions are explicit. No prize-size tests, GPU, cloud,
new prime labels or fitted prime priors.

## Result

At the original two stopping points the larger flag
segment yields **138,830.20 and 159,129.41 modeled
years for 50%**, saving 186.48 and 224.64 years.
An independent floating implementation reproduced both
old and both new crossing days. This is a component
price projection. Sustained full-width memory traffic
remains unmeasured. The ordering change alone saved
29.93 and 34.81 years, below its registered threshold.
Combining the changes gives a sensitivity of 138,797.31
and 159,091.07 years. Keep the larger-segment comparison
alone as the revised direct pilot. None of these changes
starts before TF64, far beyond the [annual calendar](prime_near_annual_cutoff.md).

### Timing the class split

The [replay](prime_near_stream_order.py) compiles the
[existing C pilot](prime_near_wide.c) in temporary
storage, replacing the seed literal on the held-out
run. A Python start check initially caught a difference
between dropping the top eight bits of the whole word
string and right-shifting the first word by eight.
Reproducing the latter fixed the verifier before any
timing. All 24,576 public primes passed both independent
strike substitutions, 49,152 in total, as well as the
binary and doubling agreement check.

The table reports median CPU microseconds for the
doubling calculation of **both** indices per public
prime. Each pair contains the class-one and class-seven
medians from the same window. The training windows
gave the following ordered pairs.

| Width | Window 0 | Window 1 | Window 2 | Window 3 |
|---:|---:|---:|---:|---:|
| 66 | 1.766, .902 | 1.730, .889 | 1.695, .896 | 1.709, .906 |
| 68 | 1.668, .885 | 1.701, .900 | 1.719, .908 | 1.678, .910 |

The predeclared rule froze \(\delta=.375\) µs.
The 95% intervals are percentile bootstrap intervals
for the paired median difference over eight windows
per width. They describe these small windows.

| Width | Held class 1 range | Held class 7 range | Difference | Paired interval |
|---:|---:|---:|---:|---:|
| 66 | 1.629–1.775 | .869–.902 | .79785 | .73828–.85742 |
| 68 | 1.699–1.793 | .898–.916 | .82422 | .80078–.86328 |

For the split sensitivity price a class-one emission
at the old width-specific rate plus \(\delta\), and
class seven at that rate minus \(\delta\). The old
rates including both strike operations are 1.52431641
and 1.52529297 µs. After removing .1 µs of strikes,
both class prices cover all held window medians.
In the 66-bit case the modeled .750 µs difference
lies inside the interval. At 68 bits it is below the
lower endpoint. The split thus misses the exact level
at 68 bits. A full stream could have a different cost.

### A larger direct mark segment

Keep [the six-byte queued event](prime_near_compact_queue.md)
with a 32-bit base-prime code, 16-bit offset, \(2^{18}\)
ring slots and one live queued event per large prime.
Use \(2^m\) direct flag bytes and make the direct
threshold \(2^m\). Above TF64 all direct primes are
active at the first segment, since even for \(m=25\)
one has \(2^{2m}+8\cdot2^m<2^{64}\). Clip the first
strike to the band. Retain the next offset by subtracting
the direct segment length after marking. The running
offset stays below \(2^{m+1}\). All widths are multiples
of \(8\cdot 2^m\) in label units.

Process consecutive \(2^{16}\)-position slices in
the large segment. Activate the remaining primes just
before draining their original due bucket. Add the
slice start to the local offset only when marking the
flag. For requeue add the prime to the **local** offset,
divide by \(2^{16}\), keep the remainder and advance
the original ring. The advance remains positive and
at most 220,436. This preserves the original recycle
and partial-block bounds. A prime and a direct offset
fit two 32-bit words. Retain the full old peak of
4,223,927,808 bytes and additionally charge the new
flags and eight bytes per direct prime. The procedure
streams each class successively into the existing
common candidate bitmap. Only the completed pair
of passes is released.

For a single pass of width at least \(2^{54}\),
\(M\ge2^{51}\) stream positions. With \(s=m\log2\)
and \(t=33.75\log2\), use the [Euler product bounds](quadratic_line_radius_strip_square_budget.md)
and the [base-prime ceiling](prime_near_compact_queue.md)
\(C=657140754,\ C_m=\lceil 2^m(1+1.5/s)/s\rceil\).
The direct and queued visits per position satisfy
\[
 D_m\le\log(1.782(s+.5/s)/2)+C_m/M,\qquad
 Q_m\le\log\frac{1.782(t+.5/t)}{1.781(s-.5/s)}+C/M.
\]
The replay rounds logarithms outwards using
\(.69314<\log2<.69315\). Retain the .12 maximum
emission fraction per position, the 10 µs cost per
small bucket and the original rates in ns. The cost
per odd input including both classes is bounded by
\[
 (3+.12\cdot5+1.5D_m+8C_m/2^m+
                    10000/2^{16}+40Q_m)/2.
\]

| \(m\) | Direct prime ceiling | Direct visits upper | Queued visits upper | ns per odd upper | CPU peak bytes |
|---:|---:|---:|---:|---:|---:|
| 20 | 83,824 | 2.51642 | .52735 | 14.631 | 4,225,646,976 |
| 24 | 1,099,466 | 2.69794 | .34423 | 11.047 | 4,249,500,752 |
| 25 | 2,103,991 | 2.73862 | .30327 | 10.247 | 4,274,314,168 |

At \(m=20\) the flag size matches the [earlier TF64
implementation model](prime_near_full.md). The
15 ns rate allows up to 41.40 ns per queued mark
with the other components fixed. The larger arrays
would require separate cache and memory-rate evidence.
The projected CPU memory excludes separately charged
T4 arithmetic and checkpoints.

The reduced test matched 262,144 flags and 41,003
prime outputs. It served 70,723 queue visits, 66,269
on later slices, with 10,910 wrap insertions and
619 delayed activations. Marking only the first slice
broke 20,123 flags. This verifies queue logic and
leaves the sustained 40 ns queue price hypothetical.

### Ordering and common score

For the optional split, order each original pass
at midpoint \(B\) by increasing
\(B(g\log B+a_r)/2\), where \(g\) is seconds per odd
and \(a_r\) the class-specific price per prime.
The prime number theorem suggests width cost
\((g+a_r/\log B)/4\) per integer and log survival
removed at rate \(1/(2B\log B)\). This heuristic
only sets the order. Costs and ratios use the same
explicit progression bounds as the [original calendar](prime_near_precision.md).
Each stream remains increasing. Ties at equal prices
give both original classes before either advances.

At each publication average the original cumulative
clocks at the two completed endpoints. This charges
one half of the common reset, pacing and publication
cost per pass, including two launched passes of the
same class if indicated. If the mean endpoint is
\(\bar B\), adjust generation by
\((g-20\cdot10^{-9})(\bar B-2^{64})/2\). For
the arithmetic adjustment add
\(\delta(U_1-U_7)\), with \(U_r\) zero until
that stream advances and then the upper prime count
at its endpoint less the lower count at \(2^{64}\).
Each per-class bound is half the original two-class
formula, as its theta error was already per class.
This adjustment follows by telescoping the actual
class prices at TF64 and TF66 before inserting the
bounds. Both price jumps are nonnegative, including
\(1.52431641-.375>1.13027344\) at TF64 in µs.
The TF66 jump cancels in the adjustment. Round
adjustments up to seconds. Equal depths cancel the
two class adjustments exactly.

For the mean width \(\Delta\) the pacing allowance
is at least \(4+\Delta/(27\cdot10^{12})\) seconds
by averaging the original pass increments. The upper
emission fraction .12 and largest price below 1.901 µs
still give \(10^{-8}+.12(1.901\cdot10^{-6})/4<8\cdot10^{-8}\).
The [same interruption estimate](prime_near_precision.md)
applies. The public release rule depends only on the
public bands and prime counts. No selection uses
the time at which an individual strike finished.

For \(s_r=\log B_r,\ t=\log B_{\rm final}\), the
mean-ratio lower bound from separate partial summation
uses \(\sqrt{s_1s_7}/t\) times one minus the error,
then subtracts \(2\cdot10^{-16}\). Upper bound the
error by
\[
 E(s_{\min})=\left(1/s_{\min}-1/t+1.5/s_{\min}^2+
               .5/t^2\right)/210+2/(\min B_r-2).
\]
Each class contributes half of the first term at its
own endpoint and the square tail is charged once over
the union. For use with the earlier scorer replace
the geometric mean by
\(s_*=\sqrt{s_1s_7}-.00015|s_1-s_7|\), retaining
the smaller cutoff for the tail. In the asymmetric
range \(44\le s_{\min}\le s_*\le t<47\).
The derivative magnitude of the first term is below
\(3\cdot10^{-6}\) and \(1-E>.99\).
Since \(47\cdot3\cdot10^{-6}<.99\cdot.00015\),
\(s_*(1-E(s_*))\) is conservative. The inherited
finite-start and variance bounds still apply because
all the early sets use subsets of the final sieve
primes and contain the final list. The final prime
flag assumption is identical in every comparison.

### Calendar check

| Schedule | 0 ms days | 0 ms years | 1 ms days | 1 ms years |
|---|---:|---:|---:|---:|
| Original | 50,775,841 | 139,016.68 | 58,204,067 | 159,354.05 |
| Order only | 50,764,909 | 138,986.75 | 58,191,353 | 159,319.24 |
| Reversed order | 50,807,633 | 139,103.72 | 58,241,144 | 159,455.56 |
| Larger flags only | 50,707,729 | 138,830.20 | 58,122,018 | 159,129.41 |
| Both | 50,695,717 | 138,797.31 | 58,108,014 | 159,091.07 |

For the larger flags alone, CPU publication ends
by 125,188.91 or 144,361.21 years, concurrent with
the T4. There are 1,971,366 or 1,965,770 launch slots,
including at least 193,700 or 182,432 final-list
launches. The [population](prime_near_wide.md) has
a final mean above 2,970,000 at both endpoints. The
[nested bound](prime_near_nested.md) charges shortages,
caps and dependence in the sieve. Prime flags are
assumed independent on distinct final survivors only.
The assumed rate is \(e^\gamma\log_2(B_{\rm final})/332192808\).
The prior .002002 execution debit and capped-sampling
loss apply. A primary and an independent signed replay
each use 332,198,947 squares at .0066899224 T4 seconds
and 332,200,996 or 332,211,232 linear operations at
the indicated price, plus one second of handoff each.
Reserve 75 days and use 365.25 days per long year.

At zero linear price the larger-flag adjacent scores
are .499999885515471 and .500000003712614. At one
millisecond they are .499999979067623 and .500000095960706.
The direct Decimal products bracketed .50 in all
ten calendars. A second prime-researcher independently
reproduced the four equal-order crossings by a floating
calculation. The calendar savings use two fixed endpoints.
No optimization over a new stopping point is implied.

### Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_near_stream_order.py --timing
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_near_stream_order.py .375
~~~

The second command uses the recorded half-difference
for reproducible calendar arithmetic. The first gives
a new machine timing sample. Three low-priority M4
invocations used **3.70 CPU seconds**, 4.43 summed
wall seconds and 55,492,608 bytes peak RSS including
the initial start check. Auxiliary checks untimed.
No GPU or cloud runs or prize-size candidate tests.
