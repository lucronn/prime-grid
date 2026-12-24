# Can already confirmed cells certify the next grid match?

## Protocol before collecting the counts and paired times · December 24, 2026

The [earlier overlays](gfn_family_four_overlays.md) recovered some
hidden cells by paths through confirmed matches. Instead of hiding
a quadrant, keep the full [shared-power join](gfn_family_four_even_census.md)
and its cheap approximate probes. Build a separate forest of true
matches for each possible divisor. Pay the full confirmation only
when two endpoints belong to different components. Link them only
on success. Count every output address, including repetitions of a
product. Test the two published intervals above 32 through 36 bits
and above 36 through 40 bits. Leave every other outcome sealed.

* Compare to the actual serial 82-seed tag join, including forest
  initialization, graph work, confirmations and writing every hit
  to memory. Warm both arms, use ABBA on the first interval and
  BAAB on the second, repeat each in reverse order. Require equal
  sorted hits, both archived cumulative digests and the original
  total check count. Time CPU and elapsed separately. Exclude
  common offline compilation, graph design, prime generation,
  output sorting and audit. Require at least 1% savings on both
  clocks in each interval and order before further device work.
* Check every component and the exact number of redundant
  confirmations independently using the complete keys on both
  axes. Count the repeated keys even when no cell matches.
  Verify an exact match expanded to all its cells. Include a
  cyclic pattern and a deliberately false probe. A hit at one
  divisor cannot be borrowed at the next one.
* Bound the number of late deductions that could remain if the
  most collision-prone inputs always align. Charge repetitions
  to pairs on the same axis using an integer size bound and
  report dependence on the number of joins. Keep prime positions
  and possible composite passes distinct. No projected timing
  credit from raw instruction or confirmation counts. Use a
single low-priority CPU thread and no accelerator.

## What can be skipped

For a fixed progression prime $q$ put $N=2^{21}$ and $D=4N$.
The left keys are $x_i^{-D}$ and the right keys are
$-4^N y_j^D$ modulo q. They coincide precisely at cells with
$(4(x_i y_j)^4)^N=-1$ modulo q. Every axis entry is a unit.
A path of confirmed equalities certifies equality at its ends.
Initialize a new partition at each q with 5,350 singleton
vertices. On an approximate match, only skip the direct check
if its endpoints are already connected. Otherwise perform the
original check and join the components only if it passes.
Connectivity therefore always certifies equality. Emit the
address in either case. A failed check cannot join components.

A common key occurring on a rows and b columns, both positive,
contributes a complete bipartite graph. Joining its vertices
requires exactly $a+b-1$ successful direct checks, in any
traversal order. Thus the exact number of deductions is
$(a-1)(b-1)$. Every false approximate match still pays for a
direct check. The [host program](gfn_family_four_forest.cpp)
also rebuilds the two full-key lists, sorts them independently
and expands every matching group. The expanded, ordinary and
inferred lists agreed at all 4,858 prime positions. The cycle,
two failed probes and reset checks passed. Both cumulative
digests matched the [independent direct census](gfn_family_four_even_census_check.cpp).

| Divisor bits | Positions | Confirmed cells | Original probes | Direct with forest | Inferred | Direct checks avoided |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 32–36 | 289 | 760,010 | 760,016 | 564,521 | 195,495 | 25.7225% |
| 36–40 | 4,569 | 745,428 | 745,530 | 742,484 | 3,046 | 0.4086% |

| Bits | Extra copies on both axes | Share of keys | Same-axis pairs | Matching groups | Largest group on one side |
| --- | ---: | ---: | ---: | ---: | ---: |
| 32–36 | 491,085 | 31.7618% | 761,826 | 252,025 | 16 |
| 36–40 | 717,951 | 2.9371% | 743,828 | 670,790 | 7 |

A group of size r contributes $r-1$ extra copies and
$\binom r2$ pairs. Count every group on each axis, including
those with no opposite match. The hit total counts repeated
addresses of a product. The 1,505,546 approximate probes belong
to the original serial host join. The [device layout](gfn_family_four_filter.md)
has one fewer false probe and the same confirmed cells.

## Measured time and extrapolation

Each entry sums two visits to a band on one low-priority M4
thread. A runs the original host code and B keeps the forest.
The timed loop covers the same ordered positions and memory
writes in both arms. The checksum over all addresses was
identical. Sorting, reference expansion and digest verification
ran separately. The [driver](gfn_family_four_forest.py) uses
the [pinned environment](gfn_direct_sass.md#reproduction).

| Bits | Order | A CPU seconds | B CPU seconds | A elapsed | B elapsed |
| --- | --- | ---: | ---: | ---: | ---: |
| 32–36 | ABBA | .525382 | .404144 | .528106 | .406612 |
| 32–36 | BAAB | .582940 | .424281 | .645799 | .441278 |
| 36–40 | BAAB | .888896 | .935002 | .890497 | .940795 |
| 36–40 | ABBA | .966510 | .967715 | .998387 | .982246 |

CPU time fell **25.254%** in the first band (1.338× speed)
and increased **2.550%** in the next. Wall time fell 27.772%
and increased 1.808%, respectively. The second band failed the
timing gate. The full build, controls, audits and replay took
10.71 CPU / 11.09 wall seconds, peak 172,523,520 bytes. Two
preliminary build diagnostics used 4.44 CPU seconds.

For a bound independent of random prime placement, use

$$
(a-1)(b-1)\le \binom a2+\binom b2 .
$$

Twice the difference of the right and left sides is
$(a-b)^2+a+b-2\ge0$. Each axis key can belong to at most
one matched group. Every same-axis pair of distinct values
$u,v<2^{20}$ with equal keys has $q\mid u^D-v^D$. The
initial difference is too small. The other 23 terms in the
difference-of-squares expansion are each smaller than
$2^{20\cdot2^j+1}$ for $0\le j<23$. For $q>2^{40}$,
at most $\sum_{j=0}^{22}\lfloor(20\cdot2^j+1)/40\rfloor
=4,194,303$ distinct prime positions can charge one pair.
Even allowing every pair this maximum, all subsequent prime
positions together can skip at most **30,001,639,643,850**
direct confirmations. At $10^{16}$ hypothetical prime positions
that is at most .003001 per position or .561 per million
axis keys. This is a count comparison. The actual number of
prime positions, composite passes of the preliminary gate and
GPU time per operation need separate treatment.

The already completed shallow census is reusable. The forest
removes zero full primality tests and earns zero search-time
credit. Stop this implementation at the host comparison.

The public-tree replay reproduced both counts and the final
digest in 11.17 CPU / 12.55 wall seconds. The early ABBA
comparison saved 19.78% CPU but lost 7.96% elapsed. In the
later interval CPU results ranged from 1.94% saved to 0.71%
extra. Wall readings also changed sign. The timing gate failed
again. The reduction in exact checks is reproducible even
where elapsed-time savings are unstable.
