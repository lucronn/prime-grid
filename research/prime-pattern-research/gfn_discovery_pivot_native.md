# Native cost of changing the first carry matrix

## Protocol before native compilation · December 22, 2026

The [Clang comparison](gfn_discovery_carry_pivot.md) suggested
a small saving from four equal-weight pairs. Measure the same
choice with the pinned native NVIDIA compiler on the two public
d = 484 and 538 fixtures. Compare against the archived original
K and two earlier doubled bases. Revalidate their source bytes
and binary pins. Keep one core and 1 GiB in a temporary Linux
guest. Use offline native compilation only, with no changes to
the screen, assignments, candidate selection, or proof schedule.

Test a factorial comparison on each of the double-even basis
and its 15-bit single-dot successor. Use the earlier paired
formula as the control, direct products with original scales,
direct products on the new scales, and explicit narrow pairs on
the new scales. Verify every new scale against both the field
denominator and the signed-word limits. In the single-dot case
recompute the lift bound before using the earlier alpha shortcut.
Check the combined generated arithmetic against a short-ring
independent power calculation at both fixtures. Require the
same mathematical inputs at every cross-scale comparison.

For both output factors and complete 1,537- and 1,584-step
intervals, test instruction visits, encoded spacing and reached
dependency masks at sum and peak weighting. Include the grid
barrier protocol with one successful poll per participating
block. Check dispatch bytes, register allocation, occupancy,
shared memory and spills for every module, with disassembly
from both NVIDIA tools. Require a reduction in visits with
no increase in either other metric across both fixtures for
a clean win over the parent paired and direct controls. Inspect
same-scale plain dots to isolate the value of explicit grouping.
For mixed outcomes give the crossover price for added waits.
The hardware gate requires measured, correct sustained delivery
and setup cost. Assign no elapsed credit to compiler comparisons.

### Shortening the incoming-word dependency

In a second panel try a reduction that uses only two dependent
multiply-adds after the preceding digit arrives. Write
\(R=2^{32}\), \(L=R/2\), \(b=2-q\), \(P\) the current residue,
\(c=C\bmod q\) centered and f the signed transfer. Since
\(q=1\bmod 2^{19}\), \(bq=1\bmod R\). Prepare
\(X=Pc+L,\ y=P(bc)\bmod R\). Let z be the signed low word of
\(bf+y\), then return the signed high word of \(X-zq\). Indeed

\[
 X-zq=R\,\mathrm{reduce}(Pc+f,q)+L-f,
 \qquad 0\le L-f<R
\]

when \(|f|<L\). Keep z signed, including the low-word tie.
The alternative uses the low word of X to form z by one narrow
addition with f and the bias correction before multiplying by b.
No change to the transferred words. Test both alternatives on
the 15-bit plan with the grouped matrix and compare to its own
unmodified reduction. Include the exact negative boundary and
wrap checks. Test whether the additional preparatory work
increases spills or wait pressure. Reject a violation of the
same native criteria even with fewer encoded instructions.

### Compiler follow-up before the forced-width build

The two C++ expressions raised the regular carry to 484–491
instructions from 351–352. Native code on 484 expanded the
following products into 28 unsigned wide instructions, many
shifts and explicit high corrections, compared with one unsigned
wide instruction previously. Test an explicit signed PTX
multiply-add over the biased word and move only the high
32 bits out of that expression. Keep the precomputed low variant
for the two-dependent-instruction objective. Preserve the C++
fallback as the host reference. Apply the same price and
occupancy checks, accounting separately for any multiplier
asymmetry. In all arms count the actual barrier instruction at
site 16, which can issue at spacing four or five.

### Additional sensitivity check after inspecting the builds

Some pairwise differences have opposite signs. For the summed
intervals, allow *any* common nonnegative linear prices on visits,
encoded spacing and wait sites. At each price let the reference
choose the least expensive of K, even, short and the two direct
formulas on original scales. Let the trial choose the best of
the seven new-scale variants. Bound the largest possible relative
saving over all nonzero prices. Also solve for the interval of
nonnegative extra cost per wait on which each trial strictly
beats all five controls when pricing spacing and waits alone.
These are retrospective sensitivity checks. A schedule's peak
under combined prices requires recomputing the critical path.

### Uniform check after the two sampled intervals

The largest price-dependent gains on the samples were .276021%
and .342677% rounded up. Check whether .277% and .343% bound the
summed improvement for **every** sequence of length at least
1,537 with the same repeated steps and a single final exit.
Allow any mixture of such intervals with the same build and
fixture. If either ceiling fails, distinguish a loose relaxation
from an actual schedule that beats it.

## Arithmetic and implementation

The [audit](gfn_discovery_pivot_native.py) checks the old variable
cofactors doubled for the plain control, and twice the four-pair
[cofactors](gfn_discovery_carry_pivot.md#exact-graph-search) for
the scaled trials. The six fixed fields keep their previous
cofactors in each family. For each scale the script checks its
square against the actual denominator. At d = 484 and 538 the new
lift bounds are .996921041 and .995227356 rounded up. The
15-bit construction bounds the absolute lifted coefficient by
32,675 and 32,617, respectively. The first exceeds the original
control bound of 32,618. Both satisfy the required strict bound
of 32,768. The [original rounding and emission proof](gfn_discovery_even_one.py)
uses 32,768 in its word bounds. The two new absolute h bounds are
9,759,773 and 9,084,033, within the original 10,801,059 limit.

The [host replay](gfn_discovery_pivot_match.py) checked the two
incoming-word identities at 11,164 and 11,163 inputs, including
38 and 36 negative low-word ties. Omitting the high-word bias
failed 5,525 cases on each fixture. The generated grouped carry
ran on 16-digit rings with UBSan. At every projection the two
other C++ reductions were checked on the same inputs. The forced
multiply-add uses the same host fallback as the precomputed low
product. Its inline device assembly still requires execution.

On **each** fixture the original and rescaled plans ran 1,612
mixed and 1,565 plain steps (including 28 initial steps per run).
Both agreed with the ordinary representation after every step,
with GMP powers at the boundaries, and rejected 13 incorrect
scale, field or parity inputs per run. The regular paths had
identical parity maps. With 128 deliberately near-boundary draws
per location and multiplier, 61, 69, 63, 60 maps differed on
484 and 74, 63, 68, 65 on 538, in location-major order. All
represented the correct value, including two further steps
after a difference. Comparing bit maps alone would reject
valid trajectories.

## Native results

All 24 linked images passed the source, binary, embedded dispatch,
two-disassembler and resource checks. None of the 192 kernel
entries had spills, local storage or a stack frame. The pipeline
and columns use 64 registers, middle 80 and comparison 14.
The exit uses 42, except 43 on K and 48 on short_low. The
occupancy checks passed on all entries. The grid protocol with
one successful poll has 548 visits, 71 nonempty wait masks and
2,179 or 2,211 units of encoded spacing. The audit prices the
actual instruction at site 16 in each image.

The table shows regular carry visits, spacing and nonempty masks
for the multiply-by-one path. The script traces the multiply-by-three
path separately. In particular the first two incoming-word changes
can have asymmetric compiled costs.

| Formula | d = 484 | d = 538 |
| --- | ---: | ---: |
| K | 410 / 861 / 16 | 410 / 861 / 16 |
| even | 394 / 847 / 19 | 394 / 847 / 19 |
| even_plain | 367 / 856 / 17 | 367 / 856 / 17 |
| even_scaled | 382 / 852 / 18 | 381 / 854 / 18 |
| even_pairs | 367 / 846 / 18 | 367 / 848 / 16 |
| short | 379 / 806 / 21 | 378 / 799 / 21 |
| short_plain | 352 / 813 / 21 | 351 / 812 / 21 |
| short_scaled | 366 / 817 / 21 | 366 / 829 / 20 |
| short_pairs | 352 / 803 / 20 | 351 / 805 / 19 |
| short_pre | 485 / 979 / 21 | 484 / 976 / 20 |
| short_low | 490 / 951 / 21 | 490 / 955 / 19 |
| short_mad | 364 / 801 / 20 | 363 / 802 / 19 |

In the full mixed intervals after warmup the two fixtures use
800 and 799 triplings. Both end with a simple square. Include
the two columns and standalone output on the final step. Positive
entries are percentage savings for short_pairs, with each metric
charged separately.

| d | Weight | Reference | Visits | Spacing | Wait sites |
| ---: | --- | --- | ---: | ---: | ---: |
| 484 | Sum | K | 2.554421 | .842880 | −3.515614 |
| 484 | Sum | short | 1.205668 | −.257409 | .842570 |
| 484 | Sum | short_plain | 0 | .200887 | .841507 |
| 484 | Sum | short_scaled | .628851 | .225853 | .842163 |
| 484 | Peak | K | 3.009075 | 1.144753 | −4.190493 |
| 484 | Peak | short | 1.423769 | −.169779 | .996107 |
| 538 | Sum | K | 2.598415 | .830502 | −2.637130 |
| 538 | Sum | short | 1.206157 | −.411583 | 1.684068 |
| 538 | Sum | short_plain | −.000022 | −.066327 | 1.683014 |
| 538 | Sum | short_scaled | .673671 | .178490 | 1.424275 |
| 538 | Peak | K | 3.060907 | 1.097897 | −3.143270 |
| 538 | Peak | short | 1.424468 | −.387024 | 1.991199 |

An independent binary trace matched the regular counts and grid
dispatch. For example, the extra summed wait sites per repeated
step against K are 262,144 and 196,608. The forced multiply-add
adds 12 visits per regular carry and saves two or three spacing
units. At 538 it also adds 45,056 waits per repeated step through
the forward column alone. Across the full mixed intervals its
spacing saving over short_pairs is .067621% and .308598%, with
.542448% and .542671% additional visits.

## Best alternative at each price

For sum weighting, let \(c_i\) be the five control triples and
\(t\) one trial triple. At prices \(w\ge0,\ w\ne0\) its saving is
\[
 1-\frac{w\cdot t}{\min_i w\cdot c_i}.
\]
On a cone with one cheapest control, the price ratio is a
weighted mean of the ratios on the extreme rays, with weights
proportional to the cost of that control. Negating the control
rows in the [existing ray enumeration](gfn_skip_compact_weights.py)
finds all such rays. Compute the maximum exactly for each trial.
An independent rational linear program matched the optima in
all 28 comparisons. The same three controls tie at each winning
ray, namely short, even_plain and short_plain.

| d | Steps | Largest summed saving | Winner | Runner-up |
| ---: | ---: | ---: | --- | --- |
| 484 | 1,537 | .276020119% | short_pairs | short_mad, .195809263% |
| 484 | 1,584 | .276019430% | short_pairs | short_mad, .195805380% |
| 538 | 1,537 | .342676744% | short_pairs | even_pairs, .330306035% |
| 538 | 1,584 | .342674731% | short_pairs | even_pairs, .330303790% |

For just spacing plus \(\lambda\) times wait sites, the 484
mixed interval needs \(\lambda<10.57422\) to improve on K and
\(\lambda>12.76518\) to improve on short with short_pairs.
These requirements conflict. Only short_mad improves on all
five controls on 484, for \(9.40317<\lambda<11.41539\).
On 538 the open intervals are (11.20752, 19.97340) for even_pairs,
(10.19753, 13.88970) for short_pairs and (3.84021, 15.46411)
for short_mad. Endpoints here are rounded. The audit retains
exact fractions. A reached wait mask can cost zero extra time
or incur a variable stall on hardware.

## Every word of at least 1,537 steps

Fix a fixture and a trial. The average cost per step lies in
the convex hull of six rows common to all comparisons. At zero
exit fraction take either repeated multiplier. At exit fraction
\(1/1537\) take either repeated multiplier and either exit.
Indeed an n-step word mixes its repeated multipliers in their
observed proportions and its exit fraction is \(1/n\).
Varying that fraction between the two endpoints is linear.
The same representation holds for pooled intervals by step count.

At a proposed saving \(s/100000\) set
\(m_{ij}=\min_v [100000t_{vj}-(100000-s)c_{ivj}]\),
where v ranges over those six rows and j over the three costs.
For normalized prices, the minimum of \(\max_i w\cdot m_i\)
occurs on a ray of the upper envelope. The audit found strictly
positive minima for every trial at s = 277 and 343, respectively.
Thus some control always costs less than the trial divided by
\(1-s/100000\), even allowing each coordinate its own adverse row.

A second verification uses only these integer weights. Each
quadruple b sums to 10,000, in order K, short, even_plain,
short_plain. The even control has zero weight. For every row v
and coordinate j the independently traced binaries satisfy
\[
 10^9 t_{vj}>(100000-s)\sum_i b_i c_{ivj}.
\]
The smallest integer margins were 172,626,696,300,928 and
84,198,985,339,008 across the two sets of 126 inequalities.

| Trial | 484 | 538 |
| --- | --- | --- |
| even_scaled | 1955,2523,5522,0 | 1548,2252,6200,0 |
| even_pairs | 0,1011,7612,1377 | 1576,556,7868,0 |
| short_scaled | 0,3654,461,5885 | 0,3064,1384,5552 |
| short_pairs | 0,1332,1687,6981 | 0,448,3998,5554 |
| short_pre | 2178,7822,0,0 | 7929,2071,0,0 |
| short_low | 5496,4504,0,0 | 4779,5221,0,0 |
| short_mad | 0,4991,1926,3083 | 0,5555,2384,2061 |

The least expensive control costs at most its weighted mean.
The **.277% and .343% ceilings** therefore hold at all nonzero
nonnegative prices with one fixed trial per fixture, arbitrary
bit sequences and any mixture of these interval lengths. They
concern the summed model with one successful poll. Device
scheduling, memory traffic, setup and critical-path timings need
their own measurements.

## Decision and reproduction

The grouped 15-bit plan beats the same-scale plain calculation.
It fails the comparison with the best earlier plans on the three
individual metrics. Retire further tuning of this first matrix
on these inputs. The useful device comparison would time the
original-scale direct dots alongside K and short, with identical
powers, checks, conversion costs, recovery and sustained load.
Keep the [matched estimate](gfn_discovery_prefix42.md#result-at-matched-odds).
Credit zero elapsed savings for this study.

Run the M4 checks with the [offline Python prefix](gfn_discovery_survival.md#reproduction-and-resources)
in an empty staging location. For a fresh build, copy DIR and
the four scripts gfn_discovery_pivot_native.py,
gfn_discovery_even_native.py, gfn_discovery_parity_native.py
and gfn_direct_sass.py to the [ARM64 guest](gfn_direct_sass.md#reproduction)
with CUDA 13.0.2 under /var/tmp/gfn-cuda, lib64 pointing to lib,
NVCC 13.0.88 and g++-13 13.3.0-16. Run the build lines there on
one thread. Return DIR to the host before audit.

~~~text
gfn_discovery_pivot_match.py
gfn_discovery_pivot_native.py stage DIR
python3 -B gfn_discovery_pivot_native.py build DIR
python3 -B gfn_discovery_even_native.py build DIR --arms K even short
gfn_discovery_pivot_native.py audit DIR
~~~

This run reused the six archived control builds after checking
source bytes and binary pins. The 18 new linked builds used
58.39 guest CPU seconds with peak RSS 352,912 KiB. The disposable
one-core, 1 GiB VM was removed. The M4 staging runs used 2.38 CPU
seconds, the host match 2.96 seconds with peak RSS 153,387,008
bytes, and the final audit 6.44 CPU / 12.33 wall seconds with
peak RSS 98,828,288 bytes. Setup, development runs, transfer and
independent checks are additional. No GPU or Colab use.
