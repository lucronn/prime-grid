# Leading bits of the preceding generalized Fermat power

## Protocol · December 21, 2026

For \(N=(2^sD)^{2^j}+1\) take the previous power
\(P=(2^sD)^{2^{j-1}}\). Rank the two extremes of
its leading significand. A power very near a binary
boundary has an unusually long initial string of
identical fractional bits. Test for enrichment at
these boundaries before a full power modulo N.
Competing explanations are an ordinary size effect
and the same local densities in every phase arc.
Fit no parameters. This experiment uses two fresh
prime-label sets and one existing target-width
screen with known aggregate counts. Preserve the
(20,6) confirmation set from the [sign test](gfn_witness_rank.md).

* Define \(u=\{2^{j-1}\log_2 D\}\). Within each
  stratum take the lowest and highest floor of
  5% of eligible u values each, breaking numerical
  ties by increasing D. Use both tails to balance
  size. Compare to equal quotas in uniformly random
  order, to random order after a deeper ordinary
  screen, and to taking both D tails within each
  stratum. Leave unfilled control quotas idle.
  Check phase order independently of the floating
  evaluation, including the selection boundaries.
  Count how often the rule simply picks the size
  control and explain provable redundancies.
* For fresh prime labels take every odd D in
  [8193,16383] at (s,j) = (16,4) and [16385,32767]
  at (21,5). Apply the same screen through 257 to
  all and extend through 4,096 for the deeper
  control. To separate phase from size within
  each power-of-two cycle, split the first list
  into **four** consecutive blocks of two complete
  cycles each and the second into **eight** such
  blocks. Use the deterministic order test and
  replay every positive with a second power.
  Keep the lists disjoint by odd D. Print digests
  and all power costs. A positive finding needs
  both sets to pass and a fresh independent test.
* At (53,22) replay the archived [fixed-shift
  quartet screen](gfn_bases.md) on all 105,634
  products of four distinct primes in its range.
  Require matching sorted input construction and
  first-strike digest, and verify every recorded
  exclusion directly. Rank survivors through 32
  bits in consecutive groups of 512 eligible D,
  including the last group. Outcome is survival
  through 44 bits, with 40 the deeper control.
  These are screen outcomes only. Even a large
  improvement requires separate primality evidence.
* Use NumPy PCG64 seed 20261221451+j. Freeze
  selections before computing prime labels or
  scoring the 44-bit outcomes. Primary metric
  is hits over expected hits under independent
  within-stratum label shuffles at fixed counts.
  Use 9,999 such shuffles and a percentile 95%
  interval from 9,999 paired stratum bootstraps.
  Report recall, missed positives, the hit cost
  including positive replay and the cost of
  scoring the discarded candidates. The gates
  require at least 1.10× lift for primes, one-sided
  p below .025 and lower endpoint above 1 on both
  sets, each matching or beating the deeper screen
  and strictly beating the size control. The
  separate proxy gate for a signal in the next
  sieve band is 1.02×, p below .025 and lower
  endpoint above 1. Report both regardless of
  outcome. Avoid strong inference from four or
  eight clusters. No GPU, new deep run or cloud.
* Give a necessary resolution bound for w binary
  phase bits using the [perfect-count oracle](gfn_residue_oracle.md)
  at 12 slots on all 6,038,901 shallow survivors.
  Check the contribution of consecutive previous
  phases and distinguish an oracle ceiling from
  an implemented predictor. No ranking credit in
  the [current price](gfn_witness_budget.md)
  without a reproducible primality gain.

### Physical resolution precheck

Before seeing the pilot outcomes, sharpen the
necessary oracle bound to an exact bit threshold
if possible. Count raw phase-prefix groups for
19 fractional bits over every odd D at the
target width. Use an anchor logarithm and
a local third-degree expansion, checking every
ambiguous rounding with directed arithmetic.
Use the known 892,141 deletions with arbitrary
positions and the previous histogram inequalities.
If the resulting 12-test lower estimate exceeds
.5020021, compare to the analytic upper estimate
at 18 bits. Otherwise leave the threshold open.
No new physical sieve. Test sharpness of the
group-count upper estimate on tiny partitions.

## The phase rule failed all three gates

The [driver](gfn_phase_rank.py) found fewer primes
than the deeper screen in both small ranges.
On the physical archive the 95% bootstrap interval
for survival lift ended at 1.0106, below the
1.02 proxy gate. Retire this two-tail ranking.

| (s,j) | Eligible | Positive | Slots | Phase / random / deeper / size hits | Expected random | Phase lift and 95% interval | Shuffle p |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| (16,4) | 2,945 | 102 | 292 | 11 / 9 / 13 / 10 | 10.112 | 1.088 [.423, 1.460] | .4280 |
| (21,5) | 5,985 | 72 | 592 | 6 / 7 / 9 / 7 | 7.124 | .842 [.256, 1.509] | .7300 |
| (53,22), 44-bit survival | 92,048 | 67,920 | 8,990 | 6,625 / 6,649 / 8,198 / 6,619 | 6,633.492 | .99872 [.98709, 1.01054] | .5915 |

The central shuffled ranges were 5–16, 3–12 and
6,556–6,711. On the prime tasks the rule kept
10.78% and 8.33% of primes, missing 91 and 66.
On the archive it kept 9.75% of deeper survivors,
missing 61,295. The size and phase lists shared
149, 296 and 895 entries. No candidate was
eliminated based on a prediction. The last row
measures a conditional screening outcome on a
structured subset, with all 67,920 survivors
still unclassified by this experiment.

For the first two sets, odd \(D<2^s\) gives
the [deterministic order test](gfn_witness_choice.md).
All 174 positives passed independent Python powers.
The agent's independent FLINT and GMP decisions
agreed on all 1,323 rows in the unions of phase
and size selections, with 25 prime rows there.
The deeper screen left 2,006 and 4,055 inputs.
An independent pair join matched every archived
D in increasing order, both 32- and 44-bit counts,
the 74,589 remaining at 40 bits, and the exact
phase-selection digest. All 37,714 recorded
exclusions were checked by direct modular powers.
Zero marks rely on the archived search and digest.

### Why related phases carry little extra information

Write \(u_i=\{2^i\log_2D\}\). Multiplying the base
by \(2^s\) adds an integer to the logarithm of
each power and changes no phase. Adding one to
that power sets a trailing zero bit. For positive
odd \(D>1\) the first \(s2^i\) fractional bits
of its binary significand are unaffected. Also
\(u_{i+1}=\{2u_i\}\). Thus w-bit phase prefixes
on h consecutive levels reveal at most \(w+h-1\)
bits. There are no exact phase ties on distinct
odd inputs, since their ratio would have to be
a power of two.

Within a full cycle, ranking u is identical to
ranking D. Our two-cycle strata mix two ordered
lists. Their range in \(\log_2 N\) is less than
four. A common prime weight proportional to
\(1/\log N\) therefore yields at most 1.008621×
and 1.003572× lift on these two sets purely from
size. For fixed i, each arc selects a union of
intervals
\[
 [2^{(k+a)/2^i},2^{(k+b)/2^i})
\]
over a bounded number of k on each fixed-ratio
D interval. Differencing a fixed-polynomial
Bateman–Horn asymptotic would give the same
leading size-adjusted density there. This
heuristic lacks uniformity at growing i. At
\(i=21\) the physical range spans about half
a million cycles.

### Resolution of a different, idealized selector

Grant perfect prime counts in every one of M
cells, with independent random order inside
each. Under the [independent prior](gfn_residue_oracle.md)
at \(p=1.781072417990198\cdot32/333192839\)
over \(N_0=6038901\) survivors, the chance of a
hit in b tests is at most
\[
 1-(1-p)^{\sum_g\min(b,m_g)}
 \le 1-(1-p)^{\min(N_0,bM)} .
\]
Draw all within-cell permutations before learning
the counts. Success requires a prime somewhere
in the union of their first b positions. The
first bound is exact when at most one cell is
oversized. Inspect a known-positive small cell
if available, otherwise use all b slots in the
oversized one. With two oversized cells, the
event of one prime in each and none elsewhere has
positive probability. Even the best single cell
gives less success there than access to both
prefixes. Concentrating all b tests in the best
cell is optimal by the prior log-miss proof.
Over partitions with \(N_0\ge bM\), take M−1
cells of size b and one remainder to attain
the second bound. For \(N_0\le bM\), use groups
of size at most b. All 140 small partition and
budget cases passed, 70 attaining the first bound.

With 12 tests the .5020021 gross target requires
at least 339,637 cells. At 12, 16 and 18 phase
bits the gross ceilings are .83725%, 12.58674%
and **41.61393%**. At 19 bits, count the actual
groups before the 32-bit screen. Of 524,288
possible prefixes one is empty, 12 are singletons,
the largest has 33 and 2,293,050 raw inputs fall
in groups of size at most 12. After arbitrary
deletion of the 892,141 known composites the
last count lies between 1,400,909 and 5,554,914.
The [integrated bounds](gfn_residue_oracle.md)
give **55.21469% to 64.16948%** gross. Hence
19 bits is the least sufficient precision for
this idealized oracle on the actual phase groups.
The prior of independent equal labels is essential.
The phase itself supplies no such count information.

Use \(k=\lfloor 2^{40}\log_2D\rfloor\bmod2^{19}\).
For blocks of 1,024 odd inputs starting at A,
enclose \(\lfloor2^{58}\log_2A\rfloor\) by
directed 112-bit MPFR, retaining 18 extra bits
before adding the increment. With \(x=(D-A)/A\),
evaluate \(2^{40}(x-x^2/2+x^3/3)/\log2\).
Here \(x<2.66\cdot10^{-5}\), so the omitted term
is below \(2.1\cdot10^{-7}\) bin units, the anchor
loss below \(2^{-18}\), and even 32 binary64 unit
roundoffs at the increment scale give less than
\(2\cdot10^{-7}\) under ordinary nearest rounding.
Recompute within \(10^{-5}\) of an integer by
directed logarithms. This required 160 refinements,
taking .075 CPU seconds for the whole histogram.
An independent vector logarithm and atanh series
with 27,644 MPFR refinements gave the same hash.
The selected small-set orders were certified by
aligned integer significands, and the archived
ones by distinct directed 48-bit phase prefixes.
The first attempt converted MPFR values directly
to integers. Opposite rounding modes disagreed,
so the guard stopped that run. Taking the floor
explicitly before conversion resolved it.

### Compute and provenance

Full small-set label costs were .119704 and
1.646520 CPU seconds, including .033248 and
.194869 for positive replay. Selection overhead
for phase alone was .000130, .000184 and .003729 s.
Costs including preparation, selected labels
and replay follow. Both controls pay the same
common preparation. The archival prices are
CPU access to stored marks only. The original
archive reports 3.45033 seconds to construct
the 44-bit screen.

| Set | Phase / random / deeper / size CPU seconds | Phase / deeper seconds per hit | Discarded phase labels, seconds |
| --- | ---: | ---: | ---: |
| (16,4) | .047108 / .046415 / .054871 / .046577 | .004283 / .004221 | .107427 |
| (21,5) | .161780 / .165353 / .180254 / .164895 | .026963 / .020028 | 1.487792 |
| Archive | .077831 / .077892 / .077726 / .074190 | .00001175 / .00000948 | 0 |

SHA-256 in order for little-endian uint32 (D,flag)
pairs in both small sets, archived D, archived
marks, phase-selected archive D and raw 19-bit
histogram frequencies as little-endian uint64

~~~text
8bf8ed2ff1857efd63df09ba6636c1b73a850ca32d796a00929ac8cf2e092449
a7319f3081c3506e4e7fbb283b0cc01a57da8fcf0dadf6631b0b13a540411659
d59b951f20c09efbe09d0895bb3eb063f768690128bc1b3b9e83dc9cf8d3828c
46f4924e9e5fee285ea1d3271beeb90daa3f54c77389e94bb90e1b0ddfbc1b70
e7f79b2878414cf7e1936a06f0284b0404dbcdf42370435e1c85235ef95f20e6
39b01f799f8e9da56b803775338fe626965b5d708982bcf5c53d0657a68cdc0a
~~~

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_phase_rank.py
~~~

The two M4 invocations including the stopped guard
used 3.00 CPU and 3.06 wall seconds, peak RSS
125,730,816 bytes. Independent checks used .65,
.35 and .53 CPU seconds. No GPU or cloud work.
Keep the 134,637.07-year mixed estimate. Next
bound the local information gained by observing
divisibility of earlier powers at eligible primes
beyond the common screen.
