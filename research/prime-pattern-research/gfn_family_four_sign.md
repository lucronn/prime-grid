# Signed products in the eleven-field fourth-power square

## Protocol · December 23, 2026

Keep the [existing rotation](gfn_discovery_rotated_joint.py)
with both table changes, the shared screen, both timing endpoints,
all fields, proof schedule and campaign fees. Revisit the
[sign reuse](gfn_family_four_repack_signs.py) in the eleven
signed fields. The goal is to reduce the cost of the predominant
full-length square. This change can affect time per proof step
only. Avoid candidate labels, target PRPs and device allocations.

The initial inspection of the two saved sm_75 images found
that the compiler already fuses many separate PTX arithmetic
sites. A remaining possibility is that the low root product
can execute concurrently with the quotient. Many sites first
multiply the quotient by q and then subtract that from the
root product in a multiply-add. With $R=2^{32}$ use
$xw+h(-q)\bmod R$ instead. Keep the same signed arguments to
the high product, including ties. On a reversed corrected split
require the exact outputs $x-y,q-x-y$, where x denotes the
folded plain word and y denotes the floor product.

* Check whether a change of root sign or a constant multiple
  of q can replace the rounded high product at skipped splits.
  If a root-dependent translation can meet the same range,
  count the extra operations and stored parameters. Test the
  signed input boxes, and identify limits of the box argument.
* Compile the original and candidate four-level Base 32
  blocks with identical unpacked loads, actual layer21 fusion
  and both swap directions. Test the regular floor low product,
  all ordinary floor and rounded low products, and leaving the
  reversed corrected split in its current sign. Consider forced
  wide rounding separately because virtual moves may disappear.
  Charge high and wide products at both unit and double rate.
* Use the pinned 13.0.88 native toolchain and existing full
  endpoint headers. Compile at the high endpoint first. Test
  floor only, both, and both including the reversed split.
  Compare the two multipliers, all seven kernel bodies and
  parity and guard contracts. Trace how many multiply paths
  actually shorten. Keep every memory request and launch cost.
  Record spills, registers, plain and mixed visits, encoded
  spacing and nonempty waits. Repeat a promising choice at
  the low endpoint. Require a drop in visits or spacing with
  no larger value of the other at both lengths and endpoints
  and no increase in wait sites before a timing proposal.
* Use host UBSan on the new arithmetic with exact signed
  endpoints, ties and zero products. Compare against direct
  signed arithmetic, include damaged signs, and check full
  connected outputs for any candidate proposed for timing.
  Retain the [campaign estimate](gfn_family_four_repack.md#campaign-sensitivity)
  until there are matched elapsed measurements and independent
  verification. Work at low priority with a single build thread.

## Results

A selective change to the repeated pipeline gave the best joint
instruction and spacing result. At 1,537 steps it saved **0.226195%
of warp instruction visits** and **0.691693% of encoded spacing**,
with 1.535852% fewer nonempty wait sites. This is a substitution of
compiled kernel counts. The device time and any change to the
campaign cost are open.

### Exact arithmetic

Write $R=2^{32}$, $t=\operatorname{round}(Rw/q)$ and
$h=\lfloor(xt+b)/R\rfloor$, with $b=0$ or $R/2$.
The [generated low operation](gfn_family_four_sign.py) forms
$((xw\bmod R)+h(-q))\bmod R$. Distributivity gives the original
low word, including for negative inputs. The signed high word
uses the original inputs and the same bias. The largest magnitude
of a signed 32-bit product plus the bias is at most $2^{62}+2^{31}$.
For a reversed corrected split let y be the floor product. Replacing
the old negative result by subtraction gives exactly $x-y,q-x-y$
for the folded x. Negating the input before rounding would change
the tie convention.

The host run passed 422,400 comparisons under undefined-behavior
sanitization. It covered 1,334 ties and 2,455 integral products
and detected 103,488 deliberate sign changes. A [second integer
implementation](gfn_family_four_sign_check.py) used the current
depth-zero orientation and compared 725,648 words. It exposed
6,884 half-tie errors and 14,594 integral errors under the two
deliberately damaged formulas.

An inverse shortcut would translate both inputs to eliminate a
subtraction of q. Keeping their weighted difference word fixes
the two translations to the same A modulo R. The remaining sum
shift $f=q-2A$ is odd. For the signed fold
$F(x)=x-q\lfloor x/2^{30}\rfloor$ the step from −1 to 0 is $1-q$.
The step from $f-1$ to f is 1 since f is odd. No constant correction
can match both. The inverse pairs supplied 1,408 local witnesses
and 4,224 translation controls. This argument concerns exact words
under fixed translations preserving the difference.

### Can plain high products replace rounded ones?

The [root census](gfn_family_four_phase.py) covered 961,191
root classes up to sign in the eleven fields at even depths 0
through 16. At noninitial depths the five points $0,t,\ldots,4t$
are distinct modulo R. A collision would give $R\mid jt$ for
$1\le j\le4$, hence $R\mid j(Rw-qt)$ with magnitude at most
$2q<R$. Equality to zero would imply $q\mid jw$, impossible.
A circular gap at most $R/5$ supplies a signed $1\le |y|\le4$
with fractional part $\{yt/R\}\ge4/5$. The floor product
$yw-q\lfloor yt/R\rfloor$ is then at least $4q/5-1$.
The certified input radius plus this value exceeds the signed
limit. A fixed nonzero multiple of q instead fails at $y=0$.
At depth zero a direct witness and its negative cover all
constant offsets. The least observed excess over the positive
signed bound was 1,384,858. These witnesses rule out the existing
independent interval certificate. Reachability inside a whole
transform is a separate question.

A translated floor is feasible. For $t>0$ take
$dt=kR+\phi$ and compute $\lfloor(y+d)t/R\rfloor-k$.
For negative t reverse the input shift. With input radius L
the absolute product is bounded by
$(L|Rw-qt|+q\max(\phi,R-\phi))/R$.
A Euclidean descent finds the first d inside the allowed phase
interval. The largest d was 27,775,525, checked by inverting all
175 attainable phases there. The endpoint and zero checks passed
5,767,146 times, with 175,168 representatives changing by q.
The current layout would require 103,809,024 input additions,
37,188,512 nonzero quotient offsets per square and 4,613,752
extra table bytes. The native reference already encodes the bias
in a high multiply-add. Retire this translated implementation.

### Native measurements

The local Base 32 block contains 16 words in both directions.
Each paired PTX variant has 224 products including 32 high and 32 wide.
With moves free, one per product and half per other arithmetic
site, the prices are 359, 345, 341, 339 and 323 in table order.
Doubling the price of high and wide adds 64 to each. The apparent
10.03% saving for forced wide rounding disappeared at native
compilation.

The ten raw images are pinned in the [audit](gfn_family_four_sign.py).
Both controls reproduced the prior [joint images](gfn_discovery_rotated_joint_sass.py)
after restoring the original eight-character source path tag in
one internal symbol. The raw image hashes are checked first.
The independent high-end comparison located that tag in the ELF
string table. All 8,720 instructions and their control fields
matched. The [role parser](gfn_discovery_direct_paths.py) also
recognizes the forced-wide dispatch word in R7 feeding R0 and
checks the load and both action predicates.

Both disassemblers agreed for all seven kernels per image.
The compiler reported zero spills. Pipeline registers stayed at
64, middle at 80 and exits at 50 and 48. The standalone columns
used 64 and 63 in the reference and 64 and 64 in each variant.
Both multipliers and both endpoint radices gave the same counts.
The two values in each column below are the percent changes for
1,537 plain and 1,584 mixed steps. Negative values cost less.

| Change | PTX sites | Warp visits % | Encoded spacing % | Wait sites % |
| --- | ---: | ---: | ---: | ---: |
| Original | 526 | 0 | 0 | 0 |
| Floor products only | 498 | −0.000837 / −0.000837 | +1.225337 / +1.225322 | −3.018852 / −3.018854 |
| Floor and rounded products | 490 | −0.105339 / −0.105338 | −0.377947 / −0.377966 | −2.140008 / −2.140019 |
| Include reversed split | 486 | −0.105339 / −0.105338 | −0.405104 / −0.405123 | −2.140008 / −2.140019 |
| Force wide rounding too | 456 | +13.311501 / +13.311492 | +4.060438 / +4.060415 | +6.970400 / +6.970489 |

All ten images kept the same global load counts and requested bytes.
The 1,537-step control charges 228,902,788,024 visits, including
60,180,411,616 low, 28,154,359,967 high and 14,753,632,241 wide
IMADs. The reversed form has 60,041,852,128 low and the same
high and wide counts. Extended IMAD.X visits rise from 198,162
to 69,404,178 and are included at unit price. Charging double for
high only, wide only and both gives reductions of 0.093801%,
0.098960% and 0.088710%. Even the most favorable of the four
prices for forced wide costs 5.721037% more.

Per forward and inverse pipeline warp the simple high → low
multiply → subtracting multiply-add pattern falls from 32 and
64 to 1 and 0. This is an immediate consumer count on the
disassembly. Latency also depends on scheduling, other consumers,
memory and the other resident warps.

### Where the small saving survives

The repeated pipeline improves from 87,094,656 to 86,757,568
visits and from 204,357,944 to 202,061,240 encoded spacing units.
The middle goes the other way, from 61,837,312 to 62,017,536
visits. Retaining the original middle and endpoints and changing
only the repeated pipeline gives the following exploratory result.

| Steps | Visits % | Spacing % | Wait sites % |
| ---: | ---: | ---: | ---: |
| 1,537 | −0.226195 | −0.691693 | −1.535852 |
| 1,584 | −0.226199 | −0.691706 | −1.535877 |

A separate direct parse of the binaries reproduced savings of
517,767,168 visits, 3,527,737,344 spacing units and 176,160,768
wait sites over 1,536 pipeline calls. The model allows one
successful poll per block per rendezvous. Giving each metric
its own free best combination across the five versions saves
at most 0.226353% of visits and 0.691954% of spacing at the
two lengths. Those bounds apply to the measured instruction
tables only. The mixed combination still needs a linked device
test. It is too small to justify a dedicated GPU allocation
on this evidence.

### Full-size host verification

The reversed form passed 23,068,672 dense coefficients at each
of the two existing $(16d)^4$ stress radices. At each endpoint
the consecutive ×3 and ×1 squares checked 46,137,344 inverse
words, the same number of emitted words and 4,194,304 parity
bits. All eleven planes detected deliberate root damage.

To check the actual $C=4z^4$ family, the same reorder was applied
to the [staged source](gfn_fourth_port.py) for the [matched
composite](gfn_family_four_connected.md) with $z=596303557241$.
Its 100,042,392-digit target has the known divisor 167,772,161.
The independent long-division comparisons recovered $3/65521^2$
and $9/65521^4$. All three cold restores passed, including
6,291,456 parity checks. The parity redraws changed 1,047,575
and 697,385 positions. The boundary panel checked 49,158 digits
and detected 295 faults. This staged replay uses host arithmetic.
The counts above belong to the two joint stress builds.

Keep the 93,490.705158 conditional T4-year projection at
.500089126765061 modeled discovery and proof. The candidate pool,
proof schedule and independent replay costs get no credit from
static counts. The next high-value comparison is to bound the
cost of removing an entire intermediate transfer or launch
between the middle and the pipeline on the staged layout. Check
cross-block data ownership and synchronization before compiling.

### Replay

Use the [census environment](gfn_family_four_even_census.md#replay),
the existing Clang 22 PTX frontend and the host GMP headers and
libraries. Run one low-priority process at a time with assertions on.

~~~sh
python -B gfn_family_four_phase.py
python -B gfn_family_four_sign_check.py
python -B gfn_family_four_sign.py local
python -B gfn_family_four_repack_price.py
python -B gfn_family_four_sign.py dense --arms reverse
python -B gfn_family_four_sign.py connected --arms reverse
python -B gfn_family_four_sign.py dense --arms reverse --endpoint low
python -B gfn_family_four_sign.py connected --arms reverse --endpoint low
python -B gfn_family_four_sign.py matched
python -B gfn_family_four_sign.py stage high
python -B gfn_family_four_sign.py stage low --endpoint low
~~~

Copy the two staged directories and the
[native builder](gfn_discovery_rotated_native.py) to /var/tmp
in a Linux build environment with CUDA 13.0.88 under
/var/tmp/gfn-cuda and g++-13 version 13.3.0. The absolute build
paths determine the internal symbol tags. Run the two build
commands there. Copy both directories back with the original
names for the host audits.

~~~sh
python3 -B /var/tmp/gfn_discovery_rotated_native.py build /var/tmp/high
python3 -B /var/tmp/gfn_discovery_rotated_native.py build /var/tmp/low
python -B gfn_family_four_sign.py audit high
python -B gfn_family_four_sign.py audit low --endpoint low
~~~

The two five-arm builds used 16.14 guest CPU seconds combined.
On one low-priority M4 thread the two dense and two connected
runs used 23.71 CPU seconds combined. The matched staged run
used 12.92 CPU seconds and peaked at 323,928,064 resident bytes.
GPU and Colab use were zero.
