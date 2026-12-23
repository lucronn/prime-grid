# Sharing roots between the two directions of a GPU square

## Protocol before compilation · December 23, 2026

Start from [B](gfn_discovery_middle_reuse.md) with the shared offset,
negative modulus and restricted root pointer. Compare these changes
to the middle kernel for the two measured arithmetic plans, 484 and
538. Use the existing 2,831,232-byte field bank and the same columns.

* At bases 512 and 8192 let the inverse depth-two group read two
  forward records and one new pair of private roots. Test this alone,
  pairing the depth-zero roots alone, and both together. Align the
  latter pairs on a sector boundary. Also test a single record for
  the modulus and unit root.
* At depth 17, reconstruct the low limb from the high limb that
  the ordinary or reciprocal terminal already needs. The prior
  [compressed split](gfn_discovery_terminal_bridge.md) kept a
  separate high-limb table. Here keep both terminal loads and
  drop the third deep load. Test alone, with the header and with
  both shallow changes, including the combined layout.
* Compare all selected shallow roots and both limbs against B on
  all 64 field primes, bound the error for any signed split input,
  check the physical middle output and inject wrong roots. Check
  vector alignment and per-warp sector requests. Detect any price
  paid in extra arithmetic, instruction scheduling or long-lived
  registers. Use the linked NVCC 13.0.88 sm_75 comparison where
  available. Require unchanged exterior instruction bytes, zero
  spills and stack, three resident blocks, two block barriers and
  17,408 shared bytes for direct comparison.
* Require fewer requested sectors, fewer visits and less encoded
  issue spacing with no extra wait sites against B at both 1,537
  and 1,584 steps, on both boundary prices and plans, before
  recommending a timing experiment. Check the new arithmetic at
  full width before any device work. Static counts give zero
  elapsed time credit. Keep the reserved search outcomes sealed
  and run only on one low-priority CPU at a time.

## Follow-up protocol after the first build

The full combination hits 33 root sectors but spills 32 bytes.
All four depth-two variants spill. The depth-zero pair alone
reduces visits from 1,286 to 1,279 and spacing from 2,746 to
2,723, but wait sites rise from 55 to 62. Try pairing only
base 512 or 8192 to halve the added register lifetimes. Test
the same pairings with a cheaper deep reconstruction, including
both and neither. Include the original nearest reconstruction
with both depth-zero pairs as a control.

For the reconstructed limb replace the rounded high product
with signed high rounded down. Let $R=2^{32}$, $h=\lfloor q/2\rfloor$,
$t$ be the rounded high limb of a root $w$, and $c=Rw-qt$.
The signed low word of $-qt$ equals $c$ since $|c|\le h$.
Encoding $c$ with the unit root gives an error at most
$1+h/(2R)$ from $Rc/q$ using a floor. This is below the gap
$R/(2q)$ to the signed endpoint. The split error for any two
signed words is at most $3/4+1/2+(1+h/(2R))/2$, strictly below
the same decoding tolerance. Require bitwise equality of the
decoded words, including signed endpoints. Apply the original
native gates to this seven-arm follow-up.

## Final packing check

Both depth-zero pairs with a reconstructed limb reached 36 sectors
without spills, but added 35 units of spacing and three waits.
The floor and nearest versions have identical counts. Combine the
two adjacent-in-time deep loads into one aligned 64-bit load per
lane. Keep the exact stored limb as one control and reconstruct
with nearest rounding as the other. Try each with and without
both depth-zero pairs. The vector load must cover all eight
32-byte sectors with no extra scalar read of either half. This
targets an address and one load instruction, with equal ideal
sector demand. Keep the same gates and stop the packing sweep
after these four layouts.

## Results

The 19 alternatives all miss at least one static criterion on both
plans. The test identified a way to eliminate one table read while
preserving the exact decoded results. The largest reduction without
spills was 42 to 36 root sectors per warp, or **14.29% of the root
requests** and 3.53% of the combined 42 root, 64 data read and
64 data write sectors in this kernel. Those variants increased
spacing and waits. No device time reduction is established.

### How the reuse works

For depth two, let $j=b-1-i$ and let $f_k(i)$ denote slot $k b+i$
relative to the first root of base $b$ in the initializer.
The old forward pair $A_i=(f_3(i), f_4(i))$ and its reflection
$A_j$ are both available. Store $C_i=(f_6(i), f_6(j))$ in the
inverse plane. Reading $C_i$ in reverse component order for
the outside positions, with the second components of $A_i,A_j$
between them, gives the original inverse list. The compiler
keeps both second components live until this inverse. At depth
zero, pairing both directions in the unused slots starting at
byte 139,840 keeps the base-8192 half-warps in one sector.
Simply reinterpreting the old base-8192 region would start
16 bytes into the first sector and double the requests.

For the deep word, the selected high limb already chooses the
natural or reciprocal weight in B. The [generator](gfn_family_middle_pairs.py)
feeds it into the low-limb reconstruction. The high limbs still
serve the two terminal operations. The rounding margin derived
above is at least 0.413723477664 word units with nearest rounding
and 0.163723477664 with a floor. Both minima occur at
$q=1{,}103{,}626{,}241$.

The [C++ check](gfn_family_middle_pairs.cpp) compared 16,711,680
shallow roots, including their quotients, and 8,388,608 deep
selectors across all 64 fields for each rounding rule. Replacing
the unused low table with corrupted values left all 134,217,728
signed split outputs identical to B, including the two signed
endpoints. All 131,072 sampled terminal words agreed. Both
orientations were sampled. Each run detected 448 faults involving
an inverse endpoint, exchanged initial roots, either selected
high limb or the unit weight.

Nearest reconstruction changed 121,464 low words by one.
Flooring changed exactly 4,194,304. For complementary selectors
the high words, residuals and exact low words form opposite
pairs. The check verified that each residual times the unit low
word has nonzero remainder modulo $2^{32}$. Flooring the two
opposite products therefore loses exactly one unit per pair.
Each reconstructed integer differs from the exact rounded one
by at most one, since $1+h/(2R)+1/2<2$. Thus exactly one member
of each pair changes, while both final decodes remain exact.

The physical-length geometric-series oracle checked 46,137,344
coefficients per layout on the two plans for `all`, `floor_both`
and `vector_both`. All matched. Each field ran the wrong-scale
and corrupted-root controls with undefined behavior checks.

### Linked T4 code

The [machine-code audit](gfn_family_middle_pairs_audit.py) compares
the two disassemblers, embedded cubins, original B digests, issue
fields, spill instructions and all seven exterior kernels. Their
instruction bytes match the appropriate control. Every middle
uses 80 registers, 17,408 shared bytes and two block barriers.
The native code agrees across the two plans for each layout.
An independent extraction from the 40 ELF code sections also found
only two challengers that reduce both visits and spacing. They
add seven and nine waits respectively.

Each row gives one warp, except for logical bytes and spill
bytes which are per lane. Spill bytes are for **each** direction,
store and load. Sectors count root requests before caching.
Wait sites are instructions with a nonempty dependency mask.

| Layout | Visits | Spacing | Waits | Root sectors | Root bytes | Spill bytes |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| `shared_both` | 1286 | 2746 | 55 | 42 | 440 | 0 |
| `twins` | 1305 | 2807 | 62 | 40 | 408 | 24 |
| `starts` | 1279 | 2723 | 62 | 40 | 440 | 0 |
| `paired` | 1312 | 2834 | 58 | 38 | 408 | 28 |
| `header` | 1287 | 2762 | 54 | 43 | 440 | 0 |
| `limb` | 1288 | 2758 | 57 | 38 | 436 | 0 |
| `light` | 1289 | 2769 | 57 | 39 | 436 | 0 |
| `merged` | 1314 | 2795 | 59 | 34 | 404 | 36 |
| `all` | 1323 | 2823 | 58 | 33 | 408 | 32 |
| `outer` | 1284 | 2779 | 56 | 42 | 440 | 0 |
| `inner` | 1282 | 2757 | 57 | 42 | 440 | 0 |
| `rounded` | 1281 | 2781 | 58 | 36 | 436 | 0 |
| `floor` | 1288 | 2758 | 57 | 38 | 436 | 0 |
| `floor_outer` | 1286 | 2766 | 58 | 38 | 436 | 0 |
| `floor_inner` | 1285 | 2747 | 58 | 38 | 436 | 0 |
| `floor_both` | 1281 | 2781 | 58 | 36 | 436 | 0 |
| `vector` | 1288 | 2794 | 56 | 42 | 440 | 0 |
| `vector_starts` | 1282 | 2736 | 64 | 40 | 440 | 0 |
| `vector_limb` | 1288 | 2787 | 55 | 38 | 436 | 0 |
| `vector_both` | 1282 | 2747 | 59 | 36 | 436 | 0 |

The `all` layout saves 12.375 MiB of requested root sectors per
square. Four unconditional 64-bit stores and four reloads in
each lane add 88 MiB of logical local traffic per square, before
caches. The header-only and one-base changes lose an expected
request saving because the compiler splits the unit lookup.
The vector loads use one 64-bit instruction and eight aligned
sectors. They save a load instruction at the same sector count.
Setup still initializes the low table. The variants with extra
depth-zero pairs also fill 139,264 spare bytes per field once.

The connected comparison uses the common standalone parity
exterior cost model at 1,537 and 1,584 steps. At 1,584 the
`starts` layout reduces aggregate visits and spacing by
0.222253% and 0.332326% and raises waits by 4.308420%.
Under the peak price the corresponding values are 0.208241%,
0.316228% and 4.090159%. Replacing the common exterior price
with any other fixed cost changes the percentages but preserves
the sign of every difference. Each difference equals the
middle difference times 45,056 warps times the step count.

Keeping the current [candidate supply and costs](gfn_family_intervals.md),
one microsecond saved on each of 1,047,024 eligible middle steps
per complete mixed span would save 16.278899 to 16.292119
T4-years before extra costs. The current conditional price is
93,490.705158 T4-years at modeled delivery .500089126765061.
Keep that price. No candidate or prime label was drawn. Close
this packing sweep. The next useful comparison is to measure how
much of the remaining wait count comes from memory versus
arithmetic using the encoded producer and consumer dependencies
of B and `starts`. A wait site can incur zero dynamic delay.

## Reproduction

Use the [offline environment and CUDA toolchain](gfn_direct_sass.md#reproduction).
Here `run_native` uses its pinned Python environment including
the Colab CLI package for imports. Use a fresh working folder
for the generated inputs. These commands require no GPU.

~~~sh
run_native gfn_family_middle_pairs.py host nearest
run_native gfn_family_middle_pairs.py host floor --followup
clang++ -std=c++17 -O2 -Wall -Wextra -Werror -fsanitize=undefined -fno-sanitize-recover=all -Inearest gfn_family_middle_pairs.cpp -o nearest/check
clang++ -std=c++17 -O2 -Wall -Wextra -Werror -fsanitize=undefined -fno-sanitize-recover=all -Ifloor gfn_family_middle_pairs.cpp -o floor/check
nearest/check
floor/check
run_native gfn_family_middle_pairs.py physical oracle --arm all
run_native gfn_family_middle_pairs.py physical oracle_floor --arm floor_both
run_native gfn_family_middle_pairs.py physical oracle_vector --arm vector_both
run_native gfn_family_middle_pairs.py stage plans
run_native gfn_family_middle_pairs.py stage extra --followup
run_native gfn_family_middle_pairs.py stage vectors --vector
~~~

Build each directory with the [same linked command](gfn_family_gauge_native.md#reproduction),
using `plans`, `extra` and `vectors` in place of `staged`.
Give the three resulting directories to
`run_native gfn_family_middle_pairs_audit.py built follow last`.
The ordered digest covers the complete middle instruction bytes
including control words and alignment padding.

The final two host builds, generation and endpoint runs used
4.83 CPU seconds on an Apple M4. The native audit used 3.57 CPU
seconds and 3.72 elapsed. The 40 linked builds used 122.55
compiler child CPU seconds across three batches in one temporary
Debian 13 ARM64 guest, peak 353,228 KiB. These totals exclude
the full-length oracle runs, preliminary checks, VM setup,
transfers and teardown. The guest was removed. No GPU time
or Colab units were used.

## Wait attribution protocol

In an initial inspection of B and `starts`, exclusively shared
store dependencies account for four extra wait sites and shared
loads for two. Test whether the static decision depends on
the assumed penalty of a wait. Decode the six dependency
slots. Group all earlier producers of each slot up to its next
explicit wait. Assign the same delay per producer class in
all compared kernels. Use root and data global load delays
independently in 32, 64, 128, 256 and 512, shared loads in 8,
16, 32 and 64, and source register release and register moves
in 1, 4, 8 and 16. Count fixed encoded spacing as the minimum
between consecutive issues. Compare the single-warp longest
paths for B, `starts`, `rounded`, `vector_starts` and
`vector_both` on the 400 combinations. Check the first and
last combinations independently by a reverse path traversal.
These are stress values, with no fitted latency distribution.
Keep the earlier qualification decision.

## From discrete stress to a symbolic bound

The first stress run favored the depth-zero pairs on 332
combinations, tied on two and reversed on 66. All 300 with
source release and register moves at 1, 4 or 8 favored these
pairs. Check that subset beyond the discrete sample. Treat the
two global delay classes and shared-load delay as arbitrary
nonnegative numbers, with source release and register moves
sharing the interval from zero through eight. Expand each
longest path as a maximum of affine forms. Test dominance
by comparing coefficients and the intercept at both endpoints
of the bounded parameter. If termwise comparison fails, look
for an explicit reversal or an envelope certificate. This
follow-up only concerns the stated dependency model.

## Wait result and exact threshold in the delay model

The [wait analysis](gfn_family_middle_pairs_waits.py) uses bits
105–108 of each instruction for fixed spacing, 110–112 and
113–115 for destination and source dependencies, and 116–121
for wait masks. At a set bit, a warp waits for all producers
since the preceding consumption of that slot. Between consecutive
instructions add the encoded spacing. The four delay classes
$(r,d,s,f)$ cover root loads, work image loads, shared loads,
and source release or register moves. The model uses a common
delay within a class and no overlap from other warps. It omits
cache variation, resource scheduling and synchronization with
other warps. In particular the counts below have no interpretation
as probabilities.

| Compared with B | Shorter path | Equal | Longer path | Trial minus B |
| --- | ---: | ---: | ---: | ---: |
| `starts` | 332 | 2 | 66 | −84 to +22 |
| `rounded` | 80 | 0 | 320 | −21 to +59 |
| `vector_starts` | 190 | 10 | 200 | −27 to +50 |
| `vector_both` | 194 | 4 | 202 | −58 to +25 |

The forward and reverse recurrences agreed on all 2,000 paths.
In `starts` the count of masks waiting exclusively for shared
stores increased from 12 to 16, and exclusively for shared loads
from 14 to 16. These six extra sites explain most of the rise
from 55 to 62. A mask covering a completed operation adds no
delay in the model.

### Certificate

A fixed path has affine cost $a r+b d+c s+e f+k$. At each wait
join the paths ending at a setter with the sequential paths.
For each coefficient tuple keep only the largest constant.
The last setter of a given delay class among the slots being
consumed dominates the earlier ones because issue time is
nondecreasing. Skip a release edge when the intervening fixed
spacing already reaches eight, the allowed maximum for $f$.
Subtracting the running fixed-spacing total while generating
the forms lets an ordinary sequential edge preserve its tuple
and constant. Restore this total at the end.

The resulting maxima have 169 terms for B and 291 for `starts`.
For each trial term choose one control term. Minimize the
control minus trial difference on the box by setting a variable
to its cap for a negative slope difference and to zero otherwise.
Maximize this margin over control terms and take the minimum
over trial terms. With $0\le s\le64$, $0\le f\le8$ and both
$r,d$ between zero and $H$ the result is as follows.

| H | Guaranteed reduction in single-warp path units |
| ---: | ---: |
| 512 | 9 |
| 583 | 9 |
| 591 | 1 |
| 592 | 0 |

At $(32,128,8,8)$ the lengths are 2,775 and 2,766, so nine
is attained. Along $(r,32,8,1)$, the maximizing terms at $r=592$
are $1993+4r$ for B and $1401+5r$ for `starts`. Each reaches
4,361 and has the highest root coefficient in its entire set.
They therefore stay maximal as $r$ increases. This proves the
crossover and rules out extending the common cap above 592.
An independent backward expansion from the ELF instruction
words kept all 125 and 129 setter edges and reproduced the
term counts, box margins, tie and reversal. The cap describes
where the uniform guarantee ends. At $(593,593,64,8)$ the
paired version still wins by 62. At $f=16$ even the original
grid admits a 22-unit reversal.

### Check against existing measurements

Both [historical T4 trials](gfn_family_column_middle.md) gave
the same ordering of pooled times, B then N then K. Use the
80 settings with $r=d$ because the older kernels share the
same load qualifier for roots and image words. The model
reproduces that entire order on 48 settings. Restricting to
those still leaves 37 shorter paths, one tie and ten longer
paths for `starts` relative to B. The archived ordering
cannot resolve which new implementation wins on a GPU.

Run `run_native gfn_family_middle_pairs_waits.py built follow last`.
For the historical check append `--history integrated` with the
[combined K/N/B build](gfn_discovery_middle_reuse.md#combined-executable-check--december-22-2026).
The final run used 1.03 CPU seconds and 1.05 elapsed on M4.
Retain the depth-zero pairing for comparison with a future
arithmetic change. Prioritize removing repeated arithmetic that
also reduces the lifetime of the stored inverse roots.
