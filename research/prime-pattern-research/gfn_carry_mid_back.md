# Centering the inverse middle layers

## Protocol · December 21, 2026

Extend the [inverse column argument](gfn_carry_center_back.md)
to corrected depths 16, 14, 12 and 10. Keep the same
eleven fields, masks and inverse roots. Test all 16 common
subsets before selecting one. Require every intermediate
sum and oriented difference, including the following
centered columns, to fit signed width. Preserve the
biased input subtraction at depth 16. The [terminal
range](gfn_skip_layers.md#signed-range-certificate)
allows both input types here.

* Compute the actual signed-tree errors on every middle
  node and allow either reciprocal orientation as a
  separate control. Compare unconstrained half-modulus
  error with exact roots. Check both unrestricted and
  sibling-dependent caps at the two boundaries. Reject
  a schedule on any unsigned narrowing outside signed
  range. An excessive upper bound rejects that certificate.
* For a passing full choice generate the two inverse
  groups with delayed weighted terms using the existing
  [column fuser](gfn_carry_center_back.py). Check edge
  and deterministic random vectors at all root starts
  against the original transform modulo q and a separate
  exact centered integer model. Require a stale bias
  or wrong-root control to fail. If part of the common
  choice fails, test whether a short list of exceptional
  branches or a sharper envelope can recover it. Compare
  the extra work with the prospective saving.
* Each new fusion could save one visit per warp at
  32 positions across two groups of four. The maximum
  at this price is 1,441,792 visits or 1.061% of the
  [packed square](gfn_skip_bank.md). Credit time only
  after matching integrated measurements and independent
  replication. No candidate filtering or training.
  Small one-thread low-priority local M4 runs only.

## Signed certificate

All sixteen schedules pass on all eleven fields. The
[generator](gfn_carry_mid_back.py) centers all four
corrected depths, which permits delaying 24 of 32
weighted products per four-depth group into the
following sum. The packed middle delays eight.

Write \(R=2^{32}\), \(K=R/4\), \(E=|Rw-qt|\) for
the [rounded root](gfn_carry_center.md#rounded-products-at-both-inputs).
At a node M bounds both the incoming sum and oriented
difference. The terminal supplies
\(M=q+2\lceil q/4\rceil\). Form \(a+b-q\) before
narrowing there. All later sums in the fully centered
middle use \(a+b\). With one bound per tree node,
assign the plain and weighted output caps

\[
 P=\begin{cases}K/2+2|q-K|&\text{corrected},\\
 M&\text{skipped},\end{cases}\qquad
 W=\left\lfloor\frac{qR/2+ME}{R}\right\rfloor.
\]

The plain correction uses the high word of \(4x+R/2\)
in signed 64-bit arithmetic. Products, sums and doubles
in the low word use unsigned wrap. For children 0 and
1, take \(\max(P_0+W_1,P_1+W_0)\) as the next M.
The register swaps in each group send opposite types
from siblings to each join. At a corrected depth left
biased in a partial schedule, substitute
\(P=\max(q-K,2(K-q))\), \(W=\lceil ME/R\rceil\)
and add q to the next M. These caps describe the
two biased intervals \([-P,q+P]\), \([-W,q+W]\).
Only their shifted sum and their difference need to fit.
Taking a uniform half-modulus error on the all-biased
schedule reproduces the [original bounds](gfn_skip_layers.md#signed-range-certificate).

### The transpose at depth 13

The [compiled address replay](gfn_carry_mid_back.cpp)
marks input lane and register with a unique tag. For
logical output lane \(16j+c\) and input register k
of the next group, the tag comes from lane \(16k+c\),
register \(j\mathbin{\mathrm{XOR}}(8(k\bmod 2))\).
Thus the two children have starts \(16r+2i\) and
\(16r+2i+1\) for the same transform row r, and opposite
register bit 3. All 2,048 pairs pass. Removing the
mask gives equal types in all 2,048 pairs. Taking
independent maxima for the two types at this seam
loses enough information to give 2,150,713,103 in the
largest field, exceeding signed width. Even preserving
the siblings, a uniform half-modulus error fails for the
two largest fields at 2,160,931,511 and 2,154,000,436.
These failures concern upper bounds.

At the depth-nine exit it suffices to add the independent
plain and weighted maxima, using the [verified type
exchange](gfn_carry_center_back_audit.md). At each
middle node use the bit-reversed power corresponding to
that position. At even indices the reciprocal uses the
reflected position up to sign, which preserves absolute
error. The second column of bounds below allows the
larger of the direct and reciprocal errors independently
at every node. Both use the fully centered schedule.

| Join depth | Physical roots | Either orientation |
| ---: | ---: | ---: |
| 16 | 1,655,439,363 | 1,655,439,363 |
| 15 | 1,361,141,830 | 1,361,141,830 |
| 14 | 2,084,596,875 | 2,085,392,965 |
| 13 | 1,413,236,628 | 1,415,414,975 |
| 12 | 2,131,909,418 | 2,141,079,055 |
| 11 | 1,417,125,980 | 1,421,611,416 |
| 10 | 2,127,242,179 | 2,143,574,645 |
| 9 | 1,411,291,855 | 1,414,621,144 |
| 8 | 2,139,393,837 | 2,145,785,712 |

Retaining siblings at both exchanges yields 2,118,787,298
at depth eight with physical roots. Indeed the adjacent
physical rows \(32k+c\) have logical starts \(512+16c+k\).
This refinement restores the original depth-eight allowance
in each field. The wider independent-maxima certificate
also passes on its own. Propagating the worst orientation
and schedule at entry through the centered columns gives
2,056,463,571 at depth zero. Scaling stays within \(3q/4\).
The ordinary biased exit gives 2,141,435,626 at zero and
stays below \(2q\) in each field.

## Host comparison and cost

The [host code](gfn_carry_mid_back.cpp) reuses the
[natural-order root oracle](gfn_aligned_octet_transform.py)
and [signed lookup checks](gfn_twinned_roots.py).
On each shift all 1,436,160 middle roots and quotients
matched. Every one of the 8,192 first-group starts in
each field receives an edge vector and a seeded random
vector. Transpose the resulting words separately for
each implementation and feed all 512 second-group
starts. Both groups call the generated run function.
All 5,767,168 checked words per shift matched the
materialized signed 64-bit model exactly and the
previous run modulo q. Representatives changed on
1,531,969 words. A stale q subtraction would underflow
8,677 times. Flipping the last product sign would
change 2,883,584 residues. The shifts share middle
roots and input vectors. Independent full-square
replication remains open.

At one visit saved per newly delayed product, two
groups of sixteen new sites over 45,056 warps save
1,441,792 visits, 1.061034% of the 135,885,544-visit
[packed step](gfn_skip_bank.md). Register pressure,
rounding instructions and occupancy can reverse that
estimate. The next test is a matched native middle
comparison including spills and the ordinary exit,
followed by connected squares on both shifts and
independently replicated protected timings.

Credited elapsed saving is **0%, 1×**. The
[always-split comparison](gfn_skip_weave.md#campaign-sensitivity)
retains 1,562,424 / 1,578,221 jobs and 112,524.879600 /
113,642.206628 T4-years at 50.008836246% / 50.008867697%
modeled discovery and proof odds. The [bounded retry
policy](gfn_wave_grant_limit.md#result) prices the same
lists at 112,535.807783 / 113,653.136004 T4-years.
Both retain screening, recovery, independent replay,
proof and audit charges. Candidate rankings, training
and feature extraction add zero work.

Run gfn_carry_mid_back.py with the [one-thread offline
prefix](gfn_wave_bisect_price.md#reproduction). The
two-shift Clang C++17 undefined-behavior replay and
range check used 2.63 CPU seconds, 3.13 elapsed, peak
157,286,400 bytes. Including source probes and pilots
gives 9.93 CPU seconds and 10.84 elapsed on the M4.
No accelerator or cloud use. The generated shift-one
and shift-four source fingerprints follow.

~~~text
1a55fa65986f10e117bd48c0694ed72884b67627a132d09bbe61c69979c3144b
4801f6313e421e3203f5996e99a2ca4fef765f1c78a70cae5220a535e25b1904
~~~
