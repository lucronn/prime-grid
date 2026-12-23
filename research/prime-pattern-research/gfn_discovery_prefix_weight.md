# Absorbing the first forward root into the parity carry

## Protocol before the range and connected tests · December 22, 2026

On [the timed binary transform](gfn_discovery_signed_middle.md)
run the first eight pairs in each internal forward lane as simple
sums and differences. Give the upper half of the preceding carry
its own precomputed output rows. This removes \(11\,2^{20}\)
modular products per interior square, before any cost for the
selection. The earlier [scaled experiment](gfn_skip_weight_scout.md)
had six variable fields and degree-dependent weights. Here the
five-variable parity carry has a uniform fourth root per field
at depth zero. Keep the original entry, inverse, parity, exit,
checkpoint and proof scale.

* Check all 64 field moduli against the existing guard and output
  caps, using the full emitted-word bound of the five variable
  and six fixed rows separately. Require every signed sum to fit,
  the terminal half folds to meet the existing bounds and every
  cofactor and paired cross correction to be rescaled correctly.
* Use both d = 484 and d = 538, both multipliers, extreme and
  seeded interior carry terms (seed 20261222711). Compare the
  generated upper and lower emission paths with a separate
  scalar product by the exact bank root. Check both half
  choices, old and new paired products, parity and wrong-root
  and omitted-coefficient controls. Use the full physical
  d = 484 connected host oracle with undefined behavior checks,
  all 128 tiles, ordinary entry and exit, and damaged transfers.
  Compare congruences and signed bounds at changed interfaces.
* Count the seven generated sm_75 virtual kernels for each
  physical base. Check the internal forward gain against the
  added work at emission including any compiler-created selects.
  Charge only one arm when a uniform branch really exists.
  Compare with 45,056 forward and 65,536 carry warp visits per
  interior square. Check for extra memory, barriers or local
  accesses. A positive result is a reason to investigate native
  execution. Credit zero elapsed savings until independent timing
  covers the matched implementation and its overhead.
* Use a single low-priority CPU thread offline, with the original
  43-bit and five-set reserves sealed. No new target prime jobs.

## Follow-up after the connected test

The range proof and two-square host chain passed. K uses the
exact wrapping decode at depth 17, which accepts the full
signed range. This supersedes the proposed half-fold check.
Initial Clang counts differed between bases, invalidating an
initial assertion that their signatures would agree. At d = 484
the ordinary non-bootstrap carry had 514 visits on one steady
PTX path and increased to 568 or 570, more than the saving in
the forward pass. Clang moved constants into registers in order
to share the tail of the two branches.

Try reversing field order inside the upper branch, or putting
a compiler memory barrier after its output stores. Account for
both bases independently. For the path comparison, count the
ordinary dispatch epoch with its barrier, each column type and
the two regular carry arms separately. Check the common setup
and seed path. Require a saving even at the larger of the two
regular carry charges. Inspect memory instruction widths and
barriers. Rerun the full chain on the chosen version when the
host arithmetic changes. Treat the branch alternatives as a
compiler sensitivity study.

## Warp and schedule audit plan

Independent review found two gaps in the initial checks. The sign
of the predecessor repeated that of the first projected word in
the corner test. Use all 512 independent choices of nine signs,
then the 256 random cases. In the virtual compiler, odd and even
lanes share a warp. A scalar path comparison can miss work from
the other arm. Count the union of instruction addresses, keeping
the two block-uniform row groups separate. Count the initializer
on warp zero and the row-zero sign change on its owning block.
Classify the columns by the position of the shuffle relative to
the shared-memory barrier. Compare the full work sum and the sum
of per-epoch maximum block loads at equal per-site cost.

The original table has 140 inverse peaks. A preliminary equal-carry
calculation predicts a regression on that schedule. Check the
original, its inverse-first permutation, and the previously
verified [141-epoch variants](gfn_discovery_parity_native.md#physical-check-and-memory-trade-off).
For a same-footprint alternative, also minimize inverse peaks, then
live area at the original maximum of 89 images, keeping the original
per-epoch column counts. Check the physical words and compare
each schedule with its own unweighted control. Look for a win in
both proxies at small live footprint before considering native
compilation. Report locality or memory costs for any new schedule
that clears this test. No GPU allocation for proxy results.

## Locality follow-up

At cap 89, using the original column counts gave 127 inverse
peaks and the most favorable arm still lost on the peak metric.
At 141 epochs, caps 108 and 128 admitted savings, but prior
traffic measurements suggest a large charge. For a less costly
intermediate schedule, sweep caps 90 through 96 with the original
widths. The latter holds 3 MiB of images. For each cap keep the
fewest inverse peaks and then least area under the existing
assignment rules. For the cap with the fewest peaks and smallest
area, check the data and draw traffic against the original, the
locality control and both favorable 141-epoch schedules. Use the
existing two issue orders and 3, 3.5 and 4 MiB LRU models. For a
change of schedule, compare the change in peak visits to the
extra traffic at 320 GB/s, reporting the break-even time per
boundary at proportional speed. Also report a comparison of
each weighted arm with its own schedule control. The PTX
differences include several width conversions. Test the
sensitivity of the result to giving conversions zero price.

## Result

The [generator](gfn_discovery_prefix_weight.py) removes 11,534,336
modular products per interior square. On the original schedule,
the selected compiler fence reduces aggregate virtual work by
0.9895% and 1.0839% on the two bases. The busiest blocks per
round require **0.8144% and 0.6627% more** at equal instruction
prices. Reordering columns within a footprint of 95 images makes
both measures favorable. The result depends on instruction
lowering and memory traffic. Keep the budget at the existing
[95,750.485438 conditional T4-years](gfn_discovery_prefix42.md#result-at-matched-odds).

### Residue and signed range

Let \(R=2^{32}\), \(L=R/2\), \(K_0=R/4\), \(h_q=\lfloor q/2\rfloor\).
In each field the original first pair is
\(x\pm\beta y\) with \(\beta=g^{(q-1)/4}\) for the bank's
first nonsquare g. Logical digit bit 20 distinguishes the two
inputs. In the carry it is set precisely on rows 256 through 511,
owned by blocks 24 through 39. A block owns 16 consecutive rows.

Let c be the original vector of centered output coefficients.
For these upper rows replace each coefficient by the centered
residue of \(\beta c_i\) and regenerate the cross term in the
paired dot. The identity
\((u+b)(v+a)-uv-ab=au+bv\) holds with each new pair of
constants. The signed Montgomery reduction of the resulting
dot is congruent to \(\beta y\) because reduction multiplies
by \(R^{-1}\) in the field. The parity bit comes from the
original integer terms before emission. Entry at pitch 4096
uses the original pair. The internal forward pass at pitch 32
now adds and subtracts the two emitted words directly.

Write \(V_j\) for the existing [projection limits](gfn_discovery_parity_check.py)
and \(H=10{,}800{,}829\) for the carry limit. The five variable
fields use six projections, the level and the preceding carry.
The six fixed fields use one projection and two carries. Hence
\[
 M_S=\sum_j V_j+13+H,\qquad M_{T,j}=V_j+2H,\qquad
 A_q=\left\lfloor\frac{Lq+M h_q}{R}\right\rfloor .
\]
The checks give \(Mh_q<2^{63}\), \(\max V_j+h_q<L\) and
\(A_q<q\). Both ordinary and rescaled dots satisfy the same
limit. Start after the first pair at \(r=2A_q\). For depths
1 through 16, with \(P=\max(q-K_0,2(K_0-q))\), use
\[
 r'=\begin{cases}
 q+P+\lceil rh_q/R\rceil &\text{odd depth},\\
 r+\lfloor(Lq+rh_q)/R\rfloor &\text{even depth}.
 \end{cases}
\]
These are the [biased and skipped bounds](gfn_skip_layers.md#signed-range-certificate)
with the new first input. The exact wrapping split accepts
the resulting signed words since \(3q<R\) makes its combined
encoding error at most \(3/2<R/(2q)\). Its centered output is
unique, restoring the same inputs to the terminal square and
inverse. The range statement uses the original guarded carry
assumptions. [Decoder proof](gfn_discovery_terminal_bridge.md#exactness-on-the-last-split)

| Fields | First pair max | Later max | Distance to \(2^{31}\) |
| --- | ---: | ---: | ---: |
| 58 variable | 2,125,744,802 | 2,083,603,101 | 21,738,846 |
| 6 fixed | 1,286,249,922 | 2,141,433,536 | 6,050,112 |

The [independent scalar check](gfn_discovery_prefix_weight.cpp)
tested both bases and multipliers 1 and 3. It passed 33,792
field cases with 512 sign corners and 256 seeded draws per
configuration. Of those, 1,817 changed the signed representative
by a multiple of q. Negating the root and omitting the weight
on the preceding carry each produced a discrepancy in all
33,792 cases. The first test draft tied two extreme signs. The
reported counts use independent signs at all nine positions.

### Compiler and schedule check

Clang 22 generated sm_75 virtual code for both physical bases.
All five nonpipeline kernels matched the control under the
[opcode and control-flow comparison](gfn_discovery_parity_extremes.py).
Both multipliers gave the same equal-price counts within each
base. All virtual kernels passed the checks on local accesses
and calls. The empty compiler memory barrier after upper stores
keeps the two constant rows separate in this build.

Each cooperative entry uses 279 sites. Idle column and carry
paths use 23 and 13. The forward path uses 733 sites in K
and 694 with the prefix change. The inverse uses 782 and 781.
The first shuffle precedes the column barrier in the forward
path and follows it in the inverse. The forward loads change
from 17 scalar, 15 sixteen-byte and two eight-byte loads to
19 scalar, 14 sixteen-byte and two eight-byte loads. Requested
bytes per active lane go from 324 to 316. Inverse and regular
carry load widths agree across variants. Each regular carry
warp includes both parity byte loads on its even lanes.

| d | Variant | Static pipeline sites | Regular lower / upper | Total saved on original | Peak saved on original |
| ---: | --- | ---: | ---: | ---: | ---: |
| 484 | K | 2,549 | 514 / 514 | 0 | 0 |
| 484 | Branch | 2,671 | 568 / 570 | −1.7556% | −3.9153% |
| 484 | Reverse | 2,723 | 525 / 528 | 0.9576% | −0.8865% |
| 484 | Fence | 2,728 | 525 / 527 | 0.9895% | −0.8144% |
| 538 | K | 2,551 | 516 / 516 | 0 | 0 |
| 538 | Branch | 2,685 | 551 / 552 | −0.5101% | −2.4695% |
| 538 | Reverse | 2,724 | 527 / 527 | 1.0520% | −0.6695% |
| 538 | Fence | 2,729 | 527 / 526 | 1.0839% | −0.6627% |

The count takes the union of instruction addresses across
divergent lanes once within each warp. It charges only the
applicable block-uniform output arm. The first tile adds 3
sites for each of 480 ordinary warps and 265 for each of 32
initializer warps, with 7 extra negations on block 8. The
initially omitted grid stub offsets the final return. This
replaces a preliminary scalar-path estimate that combined
incompatible bootstrap and parity cases.

For each physical dispatch word, add the 16 column and 16
carry warp charges. Sum all blocks for total work. Sum the
largest block in each epoch for peak work. For the total a
separate count uses 45,056 warps per column direction, 65,536
carry warps split equally between the two row groups, the idle
slots and 1,280 entries. At d = 484 the total saving is
\(45{,}056(39+1)-32{,}768(11+13)=1{,}015{,}808\).
Even at the larger increment of 13 on every carry the saving
is 950,272. At d = 538 these values are 1,114,112 and 1,081,344.

An independent count of the original peaks gives 13 inverse
and one forward wave without carry, one inverse bootstrap,
114 regular inverse waves covering both halves, 12 waves where
only upper blocks have inverses and one regular forward wave.
For the 12 waves take the larger of forward plus lower carry
and inverse plus upper carry. This recovers the peak changes
from 2,839,965 to 2,863,094 and 2,844,061 to 2,862,909.

### Alternative dispatch and traffic

The [physical schedule checker](gfn_discovery_shift_order.py)
verifies all 5,632 column identities, bank offsets, carries
and strict predecessor dependencies. Only the original schedule
puts forward jobs first. The others put inverses in the first
eight blocks, which have idle carry halves. The fixed-width
search over caps 89 through 96 gave 127, 127, 114, 114, 112,
112, 91 and 91 inverse peaks. The first minimum was at 95
images, a live footprint of 2.96875 MiB before draws, parity
and roots. The 141-epoch rows reuse the existing schedules
with role prices held fixed. Positive entries below denote
reductions in peak work.

| Epochs and assignment | Max live | Inverse peaks | Fence vs same K 484 / 538 | Fence vs original K 484 / 538 |
| --- | ---: | ---: | ---: | ---: |
| 142 original | 89 | 140 | −0.8144% / −0.6627% | −0.8144% / −0.6627% |
| 142 permuted | 89 | 128 | −0.4440% / −0.4143% | −0.1113% / −0.0821% |
| 142 fixed widths | 89 | 127 | −0.4249% / −0.3930% | −0.0645% / −0.0332% |
| 142 fixed widths | 95 | 91 | 0.2812% / 0.3832% | 1.6301% / 1.7288% |
| 141 locality | 108 | 128 | −0.4658% / −0.4382% | 0.2893% / 0.3156% |
| 141 fewer inverse peaks | 108 | 68 | 0.7282% / 0.8687% | 3.1186% / 3.2523% |
| 141 fewest inverse peaks | 128 | 54 | 1.0337% / 1.1800% | 3.7992% / 3.9375% |

The 95-image schedule changed the cumulative live count from
11,033 to 12,023. Its padded dispatch SHA256 is
~~~text
76de1d2c60bcf4e8d0e5dde79f0fdf39bf5c4742f3b4f607214cbd0aec953d5d
~~~
The [LRU replay](gfn_discovery_parity_retime.py) compares data
and draws in phase and striped issue orders at 3, 3.5 and 4
MiB, checking each compressed trace against literal eviction at
four rows. Charge each additional 32-byte sector at 320 GB/s
without overlap. For fractional peak reduction g versus original
K, the original cooperative boundary would have to cost more
than the extra transfer time divided by g to recover that cost
at proportional speed. The range spans both inputs and all six
traffic assumptions.

| Schedule | Extra sectors | Transfer µs | Break-even boundary ms |
| --- | ---: | ---: | ---: |
| 142 cap 95 | 253,664–2,498,916 | 25.37–249.89 | 1.467–15.330 |
| 141 locality | 31,488–82,888 | 3.15–8.29 | 0.998–2.865 |
| 141 cap 108 | 865,392–3,933,604 | 86.54–393.36 | 2.661–12.613 |
| 141 cap 128 | 2,074,368–4,000,536 | 207.44–400.05 | 5.268–10.530 |

The [observed K mixed step](gfn_discovery_signed_middle.md#cost-sensitivity)
took 3.9784 ms including the middle. Even assigning all that
time to the boundary would miss the entire 128-image range
in this model. The 95-image conclusion changes with issue
order and capacity. The 141-epoch locality schedule favors the
unweighted control on the same schedule.

Giving all virtual conversion instructions zero price changes
the original peak result to savings of 0.4309% and 0.4306%
for the d = 484 multipliers, and 0.3445% for both at d = 538.
Conversion counts differ between multipliers even where totals
agree. Machine code determines which conversions survive.
The next discriminating check is a matched native build of K
and the fence on the original table, measuring spills, load
widths, register pressure, issue spacing and dependency waits.
The 95-image schedule would need a matched locality measurement
before any timing claim. The present counts omit hardware
synchronization stalls, register allocation and cache behavior.

### Connected checks and reproduction

At d = 484, both 142-epoch schedules with the fence passed
the [UBSan two-square replay](gfn_discovery_parity_chain.cpp)
including the original entry and exit. Each checked 46,137,344
internal inverse and carry words, 128 tiles, a second independent
square, two restarts and the opposite wrap draws 1212 and 1220.
The upper carried words are checked modulo q and in signed range.
The second inverse matched the ordinary image bit for bit.
Each run recorded 636,298 nearest-only errors, detected five
corrupted transfers and rejected three parity faults per
restart. The fence itself is active only in device compilation.

On one low-priority M4 thread the final commands used the
following resources. Development, preliminary runs and separate
inspection were additional. There were zero GPU requests,
Colab charges and full target primality runs.

| Action | CPU seconds | Wall seconds | Peak resident bytes |
| --- | ---: | ---: | ---: |
| local | 2.24 | 2.67 | 132,841,472 |
| chain | 14.28 | 14.87 | 350,797,824 |
| small-chain | 14.65 | 15.15 | 350,797,824 |
| ptx | 11.88 | 12.38 | 184,336,384 |
| traffic | 4.32 | 4.54 | 89,866,240 |

Use the [offline environment](gfn_discovery_full_trits.md#reproduction)
with these arguments. The PTX probe uses the Clang cooperative
group stub from the existing virtual compiler harness.

~~~sh
python -B gfn_discovery_prefix_weight.py local --mode fence
python -B gfn_discovery_prefix_weight.py chain --mode fence
python -B gfn_discovery_prefix_weight.py small-chain --mode fence
python -B gfn_discovery_prefix_weight.py ptx
python -B gfn_discovery_prefix_weight.py traffic
~~~

The [inventory replay](gfn_discovery_resident_price.py) verified
42-bit phase sums, fees, eligible steps and quota crossings at
all three densities in 11.93 CPU seconds. The separate [campaign
calculation](gfn_discovery_full_trits.py) took 1.21 CPU seconds.
These checks reached 368,836,608 peak resident bytes. The
inventory contains 3,603,715 shallow survivors. The campaign
projects screening to 82.232432 bits, 1,591,069 primaries and
3,169,437 retry grants. Under the assumed yield of one prime in
2,274,945 deep survivors, gross independent discovery is 50.311068%.
The model gives 50.008899% delivery after the existing allowances.
A 1% lower yield gives 49.660167% at that quota. Sustained speed
and deep survival also remain projected. The current T4 timing
prefix covers 6,364 of 332,504,890 steps on one known composite.

EFF lists $150,000 for the first qualifying discovery at 100
million or more digits. Priority among valid claims uses the
earliest verifiable discovery date. EFF requires a deterministic
proof of the specified integer, a reproducible certificate,
disclosure and prior publication in an approved refereed journal.
Competition and publication fall outside the delivery model.
[EFF awards](https://www.eff.org/awards/coop) · [Rules](https://www.eff.org/awards/coop/rules)
