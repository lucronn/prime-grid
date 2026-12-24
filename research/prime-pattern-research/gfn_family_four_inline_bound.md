# Independent count for a packed first screening tag

## Protocol before calculation · December 24, 2026

Use only the [proposed lookup rules](gfn_family_four_inline.md)
and the [published geometry](gfn_family_four_filter.md). Predict
that charging for both head and bitmap on every active pass still
gives at least 5% fewer issued reads per warp for either boundary
rule, at the cost of at least five times as many lane comparisons.
Reject either prediction separately if the computed change misses
the threshold. Average complete warps and the last 19 lanes. Give
the full-warp values for comparison to the earlier model.

Use the binomial occupancy of 2,675 independent uniform left tags
over 1,024 buckets. Treat probe lanes as independent for the price,
then bound the dependence introduced by a shared random table.
Count both passes and the sentinel. Also grant an oracle bitmap
that rejects exactly the lists without rounded hits. Separately
price removing only the sentinel for free and adding a second exact
head, with the displaced bitmap kept in a spare link. Check that
the two-word alternative without a bitmap handles a bucket of
three or more rows. Use no tag fixtures or primality labels.
Keep one low-priority M4 CPU thread under one second of numerical
work. Give no device-time or prime-yield credit.

## Follow-up after the sentinel sensitivity

The free stop would save a further .31308 reads per corrected
warp. For a concrete stop flag try an initial compare-and-swap
on the first K input ranks. Use K = 320, 640, 960 and 1,420 so a
terminal rank can be shifted above 2,674 while preserving the
exact tag. Price increasing rank, decreasing rank and random
insertion under the corrected mask. Count the extra failed atomics.
Also price marking all 2,675 ranks by storing only 19 tag bits on
the terminal row. Reject that code if any rank collides, if it
cannot rebuild the bitmap, or if it omits any hit on a bucket
edge. Bound the load needed to recover exact tags.

## Costs and the effect of sharing one table

Let \(D\sim{\rm Binomial}(2675,1/1024)\), \(S=2^{22}\) and
\(e=12/S\). Let \(n=(D-h)_+\) where h exact rows sit outside
the bitmap. Assume the insertion order is independent of the
low 22 tag bits. For each region of m bits write X for the
fraction marked after n insertions. With \(u=(1-1/m)^n\),

\[
 E[X]=1-u,\qquad
 E[X^2]=(1-u)/m+(1-1/m)(1-2u+(1-2/m)^n).
\]

The second formula splits a pair of independent probe positions
according to whether they coincide. Write X,Y,Z for the three
independent fractions conditional on n. For a fixed bucket the
admission fraction of first probes is

\[
 q=b+XY[(12/4096-b)+(1-12/4096)Z].
\]

Here \(b=12/4096\) or \(12/65536\) for the original or corrected
boundary. Each subcell of length 4,096 has the same number of
interior offsets. Each coarse cell of length 65,536 has fifteen
internal boundaries, so this expression is exact for either
rule. The previous bucket has unconditional admission fraction e.

For each pass A charges one bitmap load per active warp and one
head load if any lane passes the bitmap, even if that bucket is
empty. An admitted lane then loads and compares D rows.
B charges both the head and bitmap unconditionally for the pass.
It compares one row if \(D>0\). On admission it then compares n
more rows and issues D link loads including the end marker. There
is no link access if \(D=0\). The same rules apply to A′ and C
with corrected boundaries.

For each individual load instruction, including each level of a
walk, let P be the conditional fraction of all queries executing
it for one whole random table. For w independent uniform probes,
that instruction issues with probability \(E[f(P)]\) where
\(f(x)=1-(1-x)^w\). Treating the lanes as independent even after
averaging over tables gives \(f(\mu)\), \(\mu=E[P]\), an upper
bound by concavity.

Write P as an average of 1,024 bucket fractions. A link level has
fraction q or e multiplied by an occupancy threshold. The means
of these fractions increase with occupancy. Given the count in
one bucket, the count in a second is binomial on the remaining
rows and decreases stochastically with that count. Given both
counts, the low bits in different buckets are independent. Thus
the covariance is nonpositive, and the variance of P is at most
the single-bucket variance divided by 1,024. This argument also
applies to the direct loads and to the exact-hit oracle below.

Taylor's theorem bounds the overcharge by
\(\binom{w}{2}{\rm Var}(P)\). For \(\mu>.01\) use the smaller
coefficient \([f(\mu)-\mu f'(\mu)]/\mu^2\). The integral Taylor
remainder divided by squared displacement is an average of
\(-f''\) with positive weights, maximized at endpoint zero since
\(-f''\) decreases. This avoids a loose bound on an almost
unconditional read. Sum these errors over instructions. The
intervals below cover table dependence under this model only.
They do not cover nonuniform keys or throughput variation.

| Design | Links per full warp | Reads per full warp | Reads per mixed warp | Max overcharge | Lane tag comparisons |
| --- | ---: | ---: | ---: | ---: | ---: |
| A | 2.626616 | 4.183758 | 4.171219 | .002815 | .108956 |
| B | 1.778252 | 3.778435 | 3.770716 | .001450 | .978202 |
| A′ | 2.526770 | 4.046483 | 4.034285 | .002808 | .102876 |
| C | 1.635513 | 3.635696 | 3.628498 | .001466 | .974126 |

The mixed mean uses 83 full warps and one of 19 lanes. Both
gates pass. The independent-lane savings are 9.602% and 10.058%.
Allowing dependence gives 9.540–9.637% and 9.995–10.095%, rounded
outward. Comparisons increase 8.978× and 9.469× per lane. Each
comparison here is an unsigned rounded-distance test. Actual
confirmation counts are identical by construction. The model
counts issued 32-bit reads without bank-conflict serialization,
register cost, branch overhead or insertion work.

An ideal bitmap would admit a bucket exactly when any tail row
hits. For \(r\bmod4=0\) there are four possible rounded tags,
otherwise three. At offsets 0 through 11 only
\(1+\lfloor(r\bmod S)/4\rfloor\) of those lie in the current
bucket. For c allowed tags in the applicable bucket the probability
of a hit is \(1-(1-4c/S)^n\). This gives 2.000855 mixed reads
with at most .000011 overcharge, using \(q^2\le q\) for the
oracle or \(q^2\le e q\) in the second pass. Even a perfect
bitmap therefore saves at most **52.033%** against A or
**50.404%** against A′ under the fixed two-read, full-walk rule.

## Second head and termination controls

Two exact rows fill the 64 direct bits in the present encoding.
For example a bucket containing three distinct ranks with equal
rounded tags must return all three ranks at that tag. A routine
examining just the two direct ranks loses one. Keeping the rest
as an unfiltered chain costs 7.441466 mixed reads. Either case
rules out discarding the bitmap while retaining the same layout.

There is space for a second exact head *and* an indirect bitmap.
Initialize all links to zero before the existing barrier. Reserve
the first exact head by compare-and-swap. Winners keep their
link as a bitmap. Every loser inserts at a second exact head by
exchange, stores the prior word in its link, and marks the
displaced tag in the winner's bitmap if present. The first
winner is immutable and its rank is never a losing row, so the
bitmap and links cannot alias. Read the second head for any
nonempty bucket and the indirect bitmap for any bucket of at
least two rows. Even granting all additional initialization and
atomic work free, this gives 3.863140 and 3.748952 mixed reads,
worse than B and C. The respective overcharge bounds .001075
and .001040 preserve that ordering.

Removing just the final sentinel load for free gives 3.406757
and 3.315417 reads. A concrete implementation for \(K\le1420\)
tries a compare-and-swap from 4,095 to the usual packed tag with
index \(2675+i\) on ranks \(i<K\). If it succeeds, this is the
oldest row and its code terminates the list. All failed attempts
and other rows do the original packed exchange. Once occupied,
a bucket cannot return to the empty value. Thus the marker can
only attach to the oldest row, and unmarked oldest rows retain
the ordinary sentinel. Every displaced row, marked or otherwise,
still contributes to the bitmap. Reserve the excess indices above
the last valid marker through 4,094 for errors.

Conditional on \(D=d>0\), the chance of a marked oldest row is
\(1-\binom{2675-K}d/\binom{2675}d\) if eligible ranks insert
first, \(K/2675\) for random order and
\(\binom Kd/\binom{2675}d\) if they insert last. Subtract the
expected number of successes from K for the extra atomic count.
These are order sensitivities in the independent-lane model.

| K | Early reads | Extra atomics | Random reads | Extra atomics | Late reads | Extra atomics |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 320 | 3.48252 | 45 | 3.59212 | 206 | 3.62823 | 292 |
| 640 | 3.39996 | 164 | 3.55545 | 413 | 3.62718 | 575 |
| 960 | 3.35550 | 337 | 3.51850 | 619 | 3.62410 | 843 |
| 1,420 | 3.32715 | 652 | 3.46487 | 916 | 3.61085 | 1,195 |

To mark *every* rank, let the terminal word be

~~~text
((v >> 3) << 13) | ((i & 1) << 12) | (2675 + (i >> 1))
~~~

using unsigned 32-bit operations. Low codes 2,675 through 4,012
recover the high rank bits and bit 12 restores rank parity.
The winner stores the original exact rounded tag in its link.
The 19 upper bits in the marker restore \(s'=v\ \&\ {-8}\)
within its known bucket. This keeps all bits used by the bitmap.
Since the exact s is \(s'\) or \(s'+4\), every exact hit has
\((r-s')\bmod 2^{32}\le16\). Only then fetch the original word,
check exactly and terminate. For independent queries an extra
read costs at most \(32\cdot17/S<.000130\) per warp across both
passes in expectation. To see this, count at most 17 query
values per terminal row over the whole circle and at most 1,024
terminal rows. The code checks every rank at five tag extremes
and every distance on both sides of the relevant boundaries.
This approaches the 3.315417 free-stop figure for C and adds
**1,726** atomic attempts per table. At K = 320 the simpler exact
marker is cheaper in favorable order, but its benefit nearly
vanishes if the marked ranks arrive last. Both need a new
insertion schedule, fault controls and measured device costs.

## Reproduction

Run the [analytic calculator](gfn_family_four_inline_bound.py)
with the following command.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B gfn_family_four_inline_bound.py
~~~

The final run used .12 CPU / .14 wall seconds, peak RSS
17,809,408 bytes on one low-priority M4 thread. Including the
first run before the sharper bound and marker study, the total
was .22 CPU / .26 wall seconds. No cloud or device work.
The next test is an independent replay of the mandatory loads
and comparisons on synthetic keys with different insertion orders.
The [4,093,353 fourth-power survivors](gfn_family_four_filter.md)
through 40 bits receive the same tests at fixed depth. No
training, ranking, change to proof or independent verification,
or new prime labels enter these counts. Credit 0% campaign
savings and 1× speed against the [93,490.705158 conditional
T4-year budget](gfn_family_intervals.md#recount-of-the-existing-schedule).
