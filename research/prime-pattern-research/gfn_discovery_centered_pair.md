# Centered signed pairs across the full parity transform

## Protocol before the signed replay · 2026-12-21

The [last split](gfn_discovery_terminal_bridge.md) saved about
one percent of whole-slice instruction visits but increased high
products and repeated a deep table load. The [earlier forward](gfn_carry_center.md)
and [inverse](gfn_carry_center_back.md) experiments on a different
layout centered only the columns. An exploratory fixed-point
calculation suggested using exact root errors in all 17
preceding layers to resolve the two fields that fail generic
interval bounds. Compare the following full-width constructions
with the measured parity design at equal candidate supply.

* In the signed representation, center the plain arm by
  \(F(x)=x-q\lfloor(4x+R/2)/R\rfloor\) at forward depths
  1,3,...,15 and inverse depths 16,14,...,0. Use ordinary rounded
  weights throughout these 17 layers. Keep the last forward
  split and its matching inverse join from chained. The first
  inverse sum at depth 16 still subtracts q. Use exact integer
  endpoints in each shift bin. Propagate generic root errors
  first, then the actual reciprocal and ordinary root errors
  in the failing fields. Require signed range for every product
  argument, both orientations, both inverse child placements
  and the carry contract. Test stale bias and an invalid
  orientation. Include all 64 fields, with actual root tables
  used for every bound that relies on a smaller error.
* Use the [folded partial sums](gfn_skip_butterfly_scout.md)
  at every forward pair and inside each four-layer inverse
  run. Also compare a preconditioned product
  \(P=y(wq^{-1}\bmod R)-[yt/R]\) allowing independent outputs
  \(x\pm qP\) in two low multiply-adds. Both require only the
  existing two root words. Preserve the exact rounded signed
  bit pattern. Test caching both deep roots in registers to
  remove the selected duplicate read. Price every additional
  high and ordinary multiply, root load and register.
* A gross 136 forward and 96 inverse visits per 16-word
  transform triple would be 10,452,992 warp visits per square
  before fold and terminal costs. Check virtual code and, for
  the viable schedules, linked sm_75 code at both d = 484 and
  538 for visits, issue spacing, waits, memory and occupancy.
  Include the cooperative schedule, carry and both slice sizes.
  Require an improvement on both summed and peak visits and
  spacing to prioritize a hardware trial. Compare with the
  control and the earlier chained result.
* Use a separate interval replay, direct arithmetic comparisons
  under undefined-behavior checks, edge cases, ties, all
  four-layer starts, deterministic inputs (seed 20261222001)
  and the 142-epoch full-width shuffled CPU test including
  restart and fault controls. Reject any disagreement. Retain
  the [discrete conditional budget](gfn_discovery_parity_depth.md)
  until a matched device trial verifies real savings. Use a
  single low-priority CPU thread, zero GPU or Colab budget and
  keep reserved 42-bit outcomes sealed.

## Compiler controls before the second comparison

The fully folded pass reduced summed visits by 7.437244%,
but increased summed spacing by 1.157089%. The 136 extra
signed high products against cached match the plain centers.
The preconditioned version added many ordinary multiplies.
Use the folded version for follow-up. Test an explicit wide
multiply-add by four with half-rounding, allowing the
[compiler's paired LEA expansion](gfn_skip_bias_scout.md)
to move this work off the multiply path. Also test a
partially folded version using the established
[skipped-layer identities](gfn_skip_butterfly_scout.md)
and the reversed negative product on the biased layers,
including the internal inverse crossing. That version keeps
the original signed representatives everywhere before
the terminal split. Compare it with a third version using
the original biased corrections only on the forward side
and all centered inverse pairs. The terminal output contract
is independent of the forward representatives. Use the
same two input sizes, cached selector and controls. Require
the same replay and timing prerequisites. Reuse the original
pinned control binaries for comparison.

## Bound from the physical roots

For a word radix \(R=2^{32}\), write \(L=R/2\), \(K=R/4\).
Let \([\,]\) round to the nearest integer with ties up. The
[range calculation](gfn_discovery_centered_bounds.py) takes the
largest \(|x-jq|\) on the two endpoints of each nonempty bin
\([jK-K/2,jK+K/2)\) clipped to \([-L,L-1]\). Denote that
plain bound by A. A signed root w with \(t=[Rw/q]\) maps y to
\(D(y)=yw-q[yt/R]\). For \(|y|\le M\),
\[
  |D(y)|\le B_w(M)=\lfloor(qL+M\,|Rw-qt|)/R\rfloor.
\]
This follows by splitting the residual into root rounding and
high-product rounding. The absolute error is invariant under
negating w. Reciprocal roots can have different errors.

At depth d let \(n=2^d\), \(0\le g<n\). The first nonsquare
raised to \((1+2\operatorname{rev}_d(g))(q-1)/(4n)\) gives
the ordinary root, and reflection to \(n-1-g\) negates its
reciprocal. The [physical root oracle](gfn_discovery_centered_pair.cpp)
checks each unrolled slot, accounting for the compensated
negative signs after each run's first two levels. In the
forward direction use the reciprocal error when g has bit
1 set. In the inverse direction use it when bit 0 is clear.
At d = 0 the two errors coincide since the fourth root
is its own negative reciprocal.

* Start all forward paths at M = q. Both children of a split
  get \(B_w(M)\) plus M at even d or A at odd d. Keep each
  node's bound when the registers move to a new run.
* At depth 17 the [exact terminal split](gfn_discovery_terminal_bridge.md#exactness-on-the-last-split)
  accepts any signed word since \(2B_{\rm encode}(L)=3/2<L/q\).
  Its outputs are centered. Preserve the chained dot reduction
  and its biased inverse outputs. The first inverse pair at
  d = 16 has an input bound \(q+2\max(q-K,2(K-q),\lceil q/4\rceil)\)
  for both the difference and the sum after subtracting q.
* At each inverse node bound the weighted output by \(B_w(M)\)
  and the plain one by A at even d or M at odd d. In the next
  parent the [physical pairing](gfn_skip_layers.md#signed-range-certificate)
  always combines unlike types. Take the larger of the two
  plain-plus-weighted combinations of the two children. At
  depth zero check the two outputs separately against the
  existing per-field carry limit.

| q | Generic forward | Actual forward | Actual inverse input | Output bound | Carry limit |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1,103,626,241 | 2,161,154,905 | 2,144,610,969 | 2,131,909,418 | 618,169,914 | 826,942,377 |
| 1,102,053,377 | 2,154,220,407 | 2,142,354,922 | 2,137,735,509 | 659,840,676 | 825,008,369 |
| 1,099,431,937 | 2,142,675,316 | 2,123,778,571 | 2,120,300,675 | 667,339,906 | 821,791,146 |

Using \(\lfloor q/2\rfloor\) at every root fails to certify
the two largest fields and misses the carry contract in all
nine above K. Using actual errors passes all 64 with at least
2,872,679 units to the signed boundary. The largest output
bound is 800,587,775. The existing carry cap is attained as
a bound in 28 fields. Independent integer recurrence and
fourth-root checks agree. Forcing the ordinary forward
orientation everywhere takes the largest-field envelope to
2,151,968,841. Subtracting q again on a later inverse sum
can give −2,192,310,273 on individually admissible intervals.
These are failures of the respective range tests.

## Paired arithmetic

All low-word arithmetic in the [generator](gfn_discovery_centered_pair.py)
wraps modulo R. The interval proof justifies interpreting
each required signed result. The folded version forms
\(s=x+yw-q[yt/R]\) using two multiply-adds after the high
product, then \(d=2x-s\). In a reversed split form \(-s\)
by changing the subtraction order, then add \(2x\) to get d.
The parallel version precomputes \(w'=w(2-q)\bmod R\) in
the original table slot. Since each \(q-1\) is divisible
by \(2^{19}\), \(q(2-q)\equiv1\bmod R\). Thus
\(p=yw'-[yt/R]\) gives \(qp=D(y)\bmod R\). The two output
multiply-adds \(x+qp,x-qp\) depend only on p and x.
Only the low limb changes in the first 17 layers.

For inverse depths inside a four-layer run, delay the final
weighted product until the plain partner arrives. The sum
and either order of the difference follow from the same
formulas. Materialize the weighted result before each exchange.
The two deep root quotients already needed in the terminal
square feed a register selection in the revised split.

The independent C++ replay matched 35,803,136 words per version
on all 1,118,592 physical starts in both directions combined.
It verified 16,777,088 oriented root slots, forced a high-product
half tie at every start and detected 256 orientation and
256 stale-bias mutations. Stress words deliberately extending
beyond the certified intervals check the low-word identities.
Both versions passed the [physical two-step replay](gfn_discovery_parity_chain.cpp)
at d = 484. The shuffled first step checked 46,137,344 inverse
and carried words over 142 epochs. The second step multiplied
by three. Both ordinary restarts and the sparse wrap passed.
All five transfer and three parity faults per restart were
detected. Nearest-only recovery disagreed at 636,297 positions.

## Compiler results and the partial schedule

The [native checker](gfn_discovery_centered_native.py) regenerated
both complete sources, checked the normalized images against
pinned digests, compared two disassemblies and read the schedule
bits. Both input sizes and both cooperative multipliers agreed.
The three columns below give visits / encoded spacing / nonempty
wait masks per path.

| Version | Forward | Inverse | Middle |
| --- | ---: | ---: | ---: |
| Original parity | 650 / 1,378 / 36 | 672 / 1,399 / 39 | 1,422 / 2,908 / 67 |
| Chained | 650 / 1,378 / 36 | 672 / 1,399 / 39 | 1,387 / 2,837 / 61 |
| Cached | 650 / 1,378 / 36 | 672 / 1,399 / 39 | 1,379 / 2,846 / 66 |
| Folded | 595 / 1,390 / 35 | 618 / 1,429 / 34 | 1,279 / 2,967 / 60 |
| Parallel | 579 / 1,488 / 32 | 642 / 1,495 / 35 | 1,287 / 3,090 / 66 |
| Wide | 631 / 1,375 / 34 | 670 / 1,391 / 30 | 1,363 / 2,872 / 62 |
| Skipped | 609 / 1,333 / 35 | 656 / 1,343 / 32 | 1,327 / 2,825 / 61 |
| Mixed | 609 / 1,346 / 35 | 618 / 1,419 / 34 | 1,295 / 2,907 / 60 |

The initial Clang virtual counts for forward / inverse / middle
were 912 / 936 / 1,945 on the control, 912 / 936 / 1,949 cached,
951 / 990 / 2,051 folded and 943 / 1,008 / 2,061 parallel.
The linked NVCC rankings differ. The following percentage
reductions include the 142-epoch dispatch, both boundaries,
carry, padded exits and every middle. A negative entry means
more work. The peak uses the busiest scheduled block by epoch
for each metric.

| 33 steps vs original | Sum visits | Sum spacing | Sum waits | Peak visits | Peak spacing | Peak waits |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Chained | 1.033821 | 0.987088 | 3.525597 | 0.983763 | 0.943677 | 3.360151 |
| Cached | 1.270123 | 0.861964 | 0.587599 | 1.208623 | 0.824056 | 0.560025 |
| Folded | 7.437244 | −1.157089 | 7.657004 | 7.075737 | −1.281951 | 8.482625 |
| Parallel | 6.978962 | −5.120609 | 5.235382 | 5.569236 | −4.684945 | 5.026823 |
| Wide | 2.367494 | 0.803989 | 9.294755 | 1.803604 | 0.861131 | 8.747499 |
| **Skipped** | **4.494211** | **2.583365** | **8.137362** | **3.621997** | **2.619800** | **8.070224** |
| Mixed | 6.549322 | 0.293009 | 7.620987 | 6.601548 | −0.352012 | 8.448202 |

Against cached, the two fully centered runs add 32, 40 and
64 signed high products on the three paths respectively.
Parallel also adds 184 regular multiply-adds over folded.
Wide removes the 136 additional highs by forcing the wide
operation. Its host path preprocesses identically to folded.
Mixed retains 72 extra highs and still loses peak spacing.
The strongest minimum improvement across both lengths,
both aggregations and both primary metrics comes from skipped.

### Independent check of the skipped version

Keep the original biased corrections and combine the ordinary
skipped products with a plain partner. In a reversed corrected
split form the negative of the floor product after rounding.
The local inverse crossing combines the two interior layers
using the already biased inputs. At the last split the cached
selector and chained terminal complete the design. The skipped
version thus avoids relying on the new tighter centered bounds.

The independent comparison matched **35,794,944** signed
outer-layer output words bit for bit against the original
parity implementation. All 64 reversed half ties detected a
misplaced negation. Skipped and mixed passed the same physical
two-step, restart, parity, transfer and wrap checks as folded.
Nearest-only misses were 636,298 and 636,297 respectively.
The full CPU trajectory uses d = 484. The d = 538 evidence
covers its field arithmetic and compiled paths.

An independent binary and dispatch replay obtained the
following totals for skipped at both d values. Against
chained, the 33-step sum drops 3.496539% in visits and
1.612191% in spacing. The comparison against the original
already includes the earlier terminal gains.

| Steps | Aggregate | Visits | Encoded spacing | Wait sites |
| ---: | --- | ---: | ---: | ---: |
| 32 | Sum | 4,661,713,908 | 10,102,269,012 | 225,396,455 |
| 32 | Peak | 4,943,391,812 | 10,562,612,812 | 236,656,647 |
| 33 | Sum | 4,807,497,396 | 10,418,424,692 | 232,447,079 |
| 33 | Peak | 5,098,261,684 | 10,893,618,292 | 244,070,503 |

At 32 steps the summed reductions are 4.494439%, 2.584246%
and 8.135031%. Peak reductions are 3.623008%, 2.620609% and
8.068061%. All builds are spill-free. Skipped uses the original
64 registers on columns and pipelines and 80 in the middle,
with unchanged shared storage. Register selection removes the
duplicate mixed root read. The earlier chained comparison
accounted for the additional uniform unit load but missed that
the conditional root read replaced a different uniform load.
The resulting deep-table requests per warp, counting 32-byte
sectors separately at each instruction, fall from 21 on chained
to 13, matching the control. Total requested bytes per lane
for the cooperative forward / inverse / middle paths are
328 / 328 / 584 against 328 / 328 / 580. Cache behavior remains
a measurement question.

The 33-step sum adds 34,197,504 signed high products, removes
21,626,880 ordinary multiply-adds and 2,973,696 global load
instructions, and preserves the signed wide count. A surcharge
of 6.615283 extra visits per high alone would erase the visit
gain. If throughput were limited to just the three multiply
classes at weights 1 / 2 / 2, the per-triple cost would instead
rise from 1,623 to 1,655. Both are sensitivities. Issue spacing
and wait masks provide no duration for actual stalls.

## Decision and reproduction

Prioritize skipped for matched timing on the same d = 484 and
538 bases. Compare against standard parity with identical
warmups, draws, interval lengths, plan setup, cold restores and
independently verified endpoints. Keep **98,766.185452 modeled
T4-years** at 50.008871% conditional delivery. A real 2% saving
across both price-sensitive arithmetic phases would save
1,874.789 T4-years with all other charges fixed, by the
[discrete sensitivity](gfn_discovery_terminal_bridge.md#campaign-sensitivity).
No new prime selection or device speedup enters that budget.

Use the [offline host environment](gfn_discovery_survival.md#reproduction-and-resources)
with one low-priority thread and assertions enabled. Use
the same disposable single-core Debian ARM64 build setup as
the [terminal comparison](gfn_discovery_terminal_bridge.md#reproduction-and-resources).
Copy gfn_discovery_centered_native.py, gfn_discovery_terminal_native.py,
gfn_discovery_parity_native.py and gfn_direct_sass.py with the
staged directories. The two
build commands run on Linux with NVCC 13.0.88 and g++ 13.3.0.
Return both directories before auditing.

~~~text
gfn_discovery_centered_bounds.py
gfn_discovery_centered_pair.py local
gfn_discovery_centered_pair.py ptx
gfn_discovery_centered_pair.py chain --mode folded
gfn_discovery_centered_pair.py chain --mode parallel
gfn_discovery_centered_pair.py chain --mode skipped
gfn_discovery_centered_pair.py chain --mode mixed
gfn_discovery_centered_native.py stage TRIALS
gfn_discovery_centered_native.py stage TRIALS --followup EXTRA
gfn_discovery_centered_native.py build TRIALS --toolkit CUDA_ROOT
gfn_discovery_centered_native.py build TRIALS --followup EXTRA --toolkit CUDA_ROOT
gfn_discovery_centered_native.py audit TRIALS --followup EXTRA
~~~

Final M4 CPU seconds were 0.70 for the bounds, 5.25 for
the local oracle, 4.09 for PTX, 12.49 / 12.50 / 12.45 / 11.96
for the four host trajectories and 1.94 for the complete
native audit. Peak RSS was 351,895,552 bytes. The two native
build batches used 29.41 and 16.62 guest CPU seconds, peak
353,164 KiB. The guest was removed. Zero GPU or Colab use.
The reserved 42-bit outcomes stayed sealed.
