# Can one conversion absorb the first root on the fourth-power grid?

## Protocol · December 23, 2026

The [partial square](gfn_discovery_lift_partial_octet.md)
failed on a retained wave and exceeded its gross savings.
Test exact arithmetic on the current [three-pair carry](gfn_family_four_carry_gaps.md)
with its ordinary exit. The [earlier weighting](gfn_discovery_prefix_native.md)
uses different fields, a different carry and different storage.
It trades fewer forward products for more work selecting an
output row. Here the variable fields also require a radial
correction in the second layer.

* At internal boundaries only, fold the fourth root of each
  field into every upper-half output coefficient. Generate both
  sets of cross terms and retain the signed wrap. Keep the
  existing standalone entry, exit and checkpoints. Use a single
  upper/lower decision per block with the column and carry
  placement fixed. Check headroom over the entire supported
  radix interval using the actual coefficients, a worst-case
  local carry coefficient, both multipliers and both sets of
  signed bounds. Include all remaining layers and terminal
  decoding. Retain failed bounds.
* On the previously eliminated timing fixture compare the
  compiler's direct branch, a barrier to keep the arms separate,
  and earlier selection at projection, exchange and recovery.
  Use the same LLVM sm_75 target. Price actual warp paths for
  both multipliers on all 142 epochs, then include the ordinary
  edges and middle over 1,584 steps. Count wide products at
  one and two units. Compare aggregate and sum of per-epoch
  busiest-block visits. Count any new traffic, synchronization,
  peak live virtual words and generated code. Require lower
  aggregate and peak work at both tariffs without higher live
  word, load, store or synchronization counts for priority.
  Rank by worst fractional saving then total saving. Recheck
  the leading design on the two timing endpoints and original
  public control. Preserve trade-offs and count setup outside
  steady state.
* Check all lower and upper emissions with both multipliers,
  signed limits, incorrect roots, parity and wrong-half controls.
  For a promising variant require a dense pitched interface
  between full-size squares on the eliminated fixture, using
  the actual 11 fields and independent residue checks. Verify
  restart and the ordinary boundary. A saved operation is a
  hypothesis about time until measured on a matched device.
  One low-priority host thread. Use existing fixtures, no
  accelerator or new candidate outcomes.

### Follow-up before the second compile

All four separated branches used 209 peak virtual words
against 208. The unfenced branch used 304. Test using the
already computed row or full index in the guard for the
four separated arms. The pitch is 4096 and the tile width
is 32, so row ≥ 256 and index ≥ 1,048,576 describe precisely
the same 16-block group. Check the compiled branch sense,
placement and live count. Keep the original dispatch and
the same price and peak criteria.

### Follow-up before changing dispatch

The index test recovers the 208-word cap but the busiest
blocks still cost .049551% more at unit weight. Use the high
byte as a signed tile number. Only 0 through 127 and 255
occur. Regular tiles can bypass both the idle and seed paths
with a single test. Compare this decode alone and with the
recovery split and index guard. Require the same gates and
report the marginal change versus decode alone. Confirm both
on the three other panels if either meets the gate. Count
the new idle path and seed explicitly. Also test whether
choosing the split at block entry (before the call to
advance, using id ≥ 24) helps, with both decodes. Retain
the same arithmetic in every reducer given the adverse
native result on the earlier field set. The carry/pitch
replay will use the best index split even if it misses the
gate. Inspect compiler paths separately from host replay.

### Follow-up after the signed decoder

Signed decode alone passes the first fixture. The joint
index version misses the unit peak by .027386%. Inspect
the two identical conversions of the loop counter from
64 to 32 bits on every epoch and the separate doubling
of the packed column offset. Try a 64-bit unsigned epoch,
express the address in pairs of words, and combine them.
Check the matching signed control and weighted index
version for each. Verify the offset for all schedule words
and pre/post signatures of all ordinary kernels. Use the
same gates. Retain the leading control and leading joint
version separately for the other three fixtures, including
a matched unweighted comparison. Stop after this small
dispatch sweep. Only actual device results could settle
the conversion or branch costs.

### What would a fixed strip flag save at high recall?

Calculate the exact best expected number of known removals
at 99% next-screen recall on the pooled, published 36→40
bit counts, given only one binary top-list flag. Include
the matched overlay, random peers, tight 13-point span,
full rising diagonal and any complete 13-cell line. Allow
the more favorable side in hindsight, report the implied
lost survivors and compare with uniform discard. Verify
by enumerating both orders. This is a retrospective
diagnostic on the published counts, with no new outcomes.

The [joint grid test](gfn_family_four_flags.md) gives
the results for individual masks and their combinations.

## Exact internal change

For field $q$, let $\beta$ be the fourth root selected by
the existing transform, with $\beta^2=-1\bmod q$. The
first forward operation on a paired lower and upper
entry is $(x+\beta y,x-\beta y)$. Multiplying every
upper emission coefficient by $\beta$ gives the same
residues from $(x+y',x-y')$. The [generator](gfn_family_four_rootshift.py)
changes the output scales only inside this step. It
rebuilds the paired cross constants and the separate
level term. The six input words, wrap, incoming carry,
projection, parity rule and ordinary end points still
use their existing definitions. In particular the local
carry coefficient is $-CR\sigma\bmod q$ for output
scale $\sigma$ and $R=2^{32}$.

The 512 rows have pitch 4096. Each active carry block
owns 16 successive rows starting at $16(id-8)$. Blocks
24 through 39 emit the upper words. Testing the digit
index against $2^{20}$ makes exactly the same decision
on every lane of the block. All $11\cdot2^{20}=11,534,336$
upper products disappear per internal square. A checkpoint
interval contains 1,583 such joins and 1,584 middle
passes. The first standalone forward pass still applies
the ordinary fourth root.

### Range check

Use the [three-pair scales and limits](gfn_family_four_carry_gaps.md).
The six projected word bounds are $V_i$, the level bound
is $M=32768$ and both carries are bounded by $H=10801059$.
For each emission form the absolute dot bound $D$ by
multiplying the six word limits, level and preceding carry
by their actual absolute centered weights on variable
fields. On a fixed field use its one word and the preceding
carry. Add $H\lfloor q/2\rfloor$ on all fields for the
local carry. Only this last weight depends on C. The scales
come from field-specific cofactors and fixed transform
targets. The same bounds thus apply throughout the
admissible interval. Paired products have signed inputs
and unsigned wrapping sums, with cross terms canceling
before the final reduction.

The reduced word has magnitude at most
$\lfloor(D+2^{31}q)/R\rfloor$. Sum these limits for
the two halves at each multiplier. A uniform half-modulus
bound for every coefficient instead fails on three variable
fields at the third layer, peaking at 2,219,372,435.
With the actual fixed weights the first pair is bounded by
1,710,481,513 on the five variable fields and 1,248,686,946
on the six fixed fields. Applying the [remaining layer bounds](gfn_discovery_rotated_wings.py)
gives peaks 2,118,437,277 and 2,141,433,527. At the wrapping
decoder the minimum slack $2^{31}/q-1-r/2^{32}$ is .4472519
for incoming radius $r$. The centered result supplies the
precondition of the [joint scan](gfn_discovery_rotated_joint_bounds.py),
[chained finish](gfn_family_join_residue.md) and
[inverse root recovery](gfn_family_join_bias.md). A separate
older single-dot bound alone would not cover the joint scan.

## Full-length replay

The [driver](gfn_family_four_rootshift_replay.py) compiled
the actual generated emitters with Clang and undefined
behavior checks on both timing endpoints, the original
public fixture and the matched composite. For each multiplier
and both halves, vary the signs of six projected words, the
level and both carry limits, and try both parity bits.
The positive level edge also covers one beyond the largest
possible signed 16-bit value. All 16,384 emissions, 180,224
field results and parity checks agreed with a direct 128-bit
dot and the unweighted reference. Substituting the opposite
half or negating the fourth root failed on every affected
nonzero residue.

The [pitched replay](gfn_family_four_rootshift_replay.h)
used $z=596303557241$, already excluded by 167,772,161.
It ran the signed carry groups in dispatch order on the
full pitched inverse array. It then ran the two real column
phases with staged banks by field, checking every encoded
address, against a contiguous scalar column pass. The host
serializes these phases and emulates shuffles. Device
concurrency remains untested.

| Multiplier | Field words at each comparison | Wrong-half failures | Wrong-root failures | Forward words differing by multiples of q | Different inverse words |
| --- | ---: | ---: | ---: | ---: | ---: |
| 3 | 23,068,672 | 23,068,672 | 11,534,336 | 48 | 0 |
| 1 | 23,068,672 | 23,068,672 | 11,534,336 | 36 | 0 |

All forward residues and parity bits matched. Feeding both
forward images directly through the remaining transform
and inverse produced identical machine words. The ordinary
restart path restored 2,097,152 digits per step and checked
$3/t^2$ and $9/t^4$ independently at $t=65521$. The boundary
suite covered 49,152 threshold cases and rejected 295 faults.
A separate host recorder traced 2,098,476 kernel launches
for the 1,048,576-step public prefix, including 662 intervals.
The recorder checks launch choices only.

## Cost and sensitivity

The [price replay](gfn_family_four_rootshift_price.py) compiles
the seven kernels for sm_75 using the repository's LLVM
probe. For each multiplier it follows emitted branches,
including the idle, regular, seed and signed-wrap paths.
Aggregate counts use all 40 blocks at each of 142 epochs.
The peak proxy charges 40 times the busiest block per epoch,
including a two-bank setup allowance. Both prices include
the same middle and standalone work. The second tariff adds
one visit for each wide product or 64-bit low product.
Positive percentages are reductions from the three-pair
control with ordinary exit.

| Change | Static sites | Peak live virtual words | Aggregate | Peak | Extra-wide aggregate | Extra-wide peak |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Control | 2,578 | 208 | 0 | 0 | 0 | 0 |
| Plain branch | 2,608 | 304 | 1.007431% | .136450% | 1.054479% | .125071% |
| Fence at emission, index | 2,748 | 208 | .782404% | −.127883% | .854688% | −.108826% |
| Split at projection, index | 2,827 | 208 | .831560% | −.088583% | .898331% | −.074051% |
| Split at exchange, index | 2,852 | 208 | .831560% | −.088583% | .898331% | −.074051% |
| Split at recovery, index | 2,982 | 208 | .847946% | −.049551% | .912879% | −.039513% |
| Signed tile | 2,579 | 208 | .013826% | .059992% | .012275% | .053085% |
| Signed tile and weighting | 2,982 | 208 | .868812% | −.027386% | .931405% | −.019900% |
| Signed tile and 64-bit epoch | 2,577 | 208 | .195601% | .233792% | .173666% | .206873% |
| Both dispatch changes and weighting | 2,980 | 208 | 1.050587% | .146414% | 1.092795% | .133888% |

The four control totals in table order are 316,572,609,582,
331,100,753,548, 356,559,116,735 and 374,185,090,389.
Row and first-row guards used 209 live words. Splitting
before entry to the carry also required 209 words under
both decoders, with the same visit counts as recovery.
Changing the offset expression alone compiled to the
same costs. Every weighted variant saved 17,301,504
full-warp-equivalent shared load bytes per internal step
in this tally. No loads, stores or synchronization counts
increased. The extra constants are compiled into the
generated code. Larger code can affect instruction cache
behavior. Both leading variants repeated exactly on all
three other inputs.

**The attribution matters.** Signed tile decoding maps
255 to −1. Values 1 through 127 take a single regular
test, with separate paths for 0 and idle. The long loop
counter removes two explicit conversions per warp per
epoch. Charging each resulting 64-bit equality one extra
unit restores $2\cdot142\cdot1280\cdot1583=575452160$
visits and removes that entire benefit at both tariffs.
Under this stress test the joint peak again regresses by
.027386% and .019900%. Against the improved dispatch alone,
adding weighting saves .856662% aggregate at unit price
but increases the peak by .087583%. The inverse work
sets most of the busiest-block costs. Under the specified
worst-gain criterion the simpler dispatch wins.

Virtual words do not determine physical registers or
spills. Neither instruction tariff measures time. The
[next cost threshold](gfn_family_four_carry_gaps.md)
for a 1% total reduction under the nominal trimmed model
is a 1.2031% net improvement in primary mixed-step time.
Both new aggregate estimates fall short even under a
one-for-one transfer. Keep the working estimate of
93,490.705158 conditional T4-years at .500089126765061
modeled delivery. The next comparison needs native
instruction counts, spills, residency and issue spacing
for all three arms before allocating GPU time.

## Reproduction

One low-priority M4 thread used 1.00 CPU / 1.00 wall seconds
for ranges, 49.41 CPU / 50.51 wall seconds for pricing and
21.18 CPU / 21.93 wall seconds for numerical replay and
launch recording. Peak resident sizes were 81,199,104,
193,429,504 and 344,539,136 bytes. Pilots and repeats are
extra. No accelerator or new prime outcomes.

On the research Mac use the following one-thread prefix.
The offline environment includes the existing launcher imports.

~~~sh
probe() {
  rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 \
    OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project \
    --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 \
    --with google-colab-cli==0.8.1 --python 3.12 python -B -u "$@"
}
probe gfn_family_four_rootshift.py
probe gfn_family_four_rootshift_price.py
probe gfn_family_four_rootshift_replay.py
~~~
