# Fewer reductions before the generalized Fermat terminal square

## Protocol · December 21, 2026

The [centered transform](gfn_carry_join_native.md) spends 24
plain reductions per 16 registers over forward depths 13 to 17.
The next split only needs a small plain operand. Reassign the
reductions at depth 14 to the four pairs whose outputs will be
plain, then move the depth-17 corrections to depth 16 and remove
the eight at depth 15. This gives 20 reductions. The necessary
condition for this schedule is a signed 32-bit range proof for
both inputs at every subsequent operation. The initial bound
gives only 844,273 spare positive units at the last split.

* Check all eleven fields, both benchmark shifts, the actual
  parent labels across both transposes and exact root errors.
  Check each variable-width bound, signed octet input and
  square, both terminal branches and the join back into the
  certified inverse. Try breaking the ancestry and moving one
  of the four selected pairs. Check independently with an
  odd-power derivation and the compiled host expressions.
* Test the generated square at every physical start against
  wide products, signed edge cases, ties and the previous
  implementation modulo each field. Check a complete grid and
  a second square at both shifts for a surviving candidate.
  Include the two multiplier orders and GMP first-square checks.
* Compare compiled sm_75 binaries with the same centered
  control, including both middle paths and residency. Four
  folds at two instructions over 45,056 warps would remove
  360,448 visits, about 0.28% of the internal square. Compare
  the optional independent bias change on the negative octet.
  Test sensitivity to issue distances and waits. Preserve
  the existing discovery prices pending device timing.
  Use single-thread low-priority offline host runs.

## Result · December 21, 2026

The four fewer reductions save **zero compiled instruction visits**
against the centered control. The arithmetic passes both complete
host squares. A timing benefit would depend on how the device
handles the changed instruction mix and waits. Keep the centered
control for the next comparison. Retire both [bias variants](gfn_carry_stagger_bias.md)
for this compiler. They increase all three aggregate counts and all
352 peaks of each count.

### Range and negative controls

At depths 13–17 the counts per lane are 8, 4, 0, 8, 0.
Depth 14 folds inputs 0, 1, 10 and 11. They supply every plain
input to depth 15. This gives 68 folds over the 17 layers.
The [matching lower bound](gfn_carry_stagger_audit.md#matching-lower-bound)
fixes the first eight folds and requires a folded endpoint
on every plain dependency edge. Other arithmetic can fall
outside that class.

The [root propagation](gfn_carry_stagger.py) and the
[compiled host walk](gfn_carry_mid.cpp) give these upper
bounds at depths 8–17, in order.

~~~text
2096911860 1417272692 2142064773 1409764772 2137437464
1412989383 2145018990 2138429453 1418337738 2146639375
~~~

The last has 844,273 units to spare below \(2^{31}\).
An [independent proof](gfn_carry_stagger_audit.md#ancestry-and-magnitude)
needs only 14 distinguished depth-12 ancestors. Its looser
bound leaves 90,259 units. Tracking rows alone fails to
certify two nodes. The five-bin octet fold has bound
596,639,746. The absolute accumulator, raw result, prefix
input and final join caps are 2,980,765,242,913,418,116,
1,245,826,610, 1,842,466,356 and 1,789,919,238.

Moving the depth-14 fold from offset 0 to 3 in group zero
can overflow. With q = 1,103,626,241 at start 8192 use
depth-13 registers 0, 8, 4, 2 equal to 536,870,911, 20, 56,
72 respectively and zero elsewhere. The sum at depth 15
is 2,182,668,821 after the move and 1,079,042,580 with the
selected schedule. This is a local test of the allowed input
box. Reachability through the previous layers is open.

Each of the four staggered and combined host passes covered
2,877,952 nodes, 24,600,576 words, 12,640,437 changed signed
representatives, 23,068,672 terminal residues and 2,177,703
ties. Each detected 1,152,690 damaged fold cases and 4,096
incorrect transpose labels. The original centered regression
also passed both shifts.

### Exact second square

The [chain](gfn_carry_join_chain.h) saves the first exact
centered digits \(e_i\) after checking the first output against
the [GMP oracle](gfn_skip_scale_oracle.md). For \(n=2^{21}\)
pack \(E=\sum_i e_i B^i\) at \(B=2^{384}\). Since
\(|e_i|<2^{160}\), every ordinary coefficient \(a_i\)
of the square has \(|a_i|<2^{341}\). GMP squares the absolute
packed integer. If standard base-B digit \(u_i\) has top bit
\(b_i\), recover \(a_i=u_i+b_{i-1}-Bb_i\), with \(b_{-1}=0\).
Indeed each incoming borrow is zero or one and the bound
leaves every adjusted coefficient strictly between −B/2 and
B/2. A run of zero coefficients propagates a borrow correctly.
Use \(c_i=a_i-a_{i+n}\) to account for negative wrap.

For even i the parity of \(c_i\) is the XOR of first output
bits at \(i/2\) and \(i/2+n/2\). Odd coefficients are even.
Use this next-coefficient parity in the adjacent-floor check
for the second carry. Verify all eleven inverse images by
exact divisibility and residues, every output digit, field
word and parity, cyclic correction and the 0.995 ST bound.
The draw table stays fixed within each sequence.

| Shift | Multipliers | First post-forward aliases | Upper bound on observed max \(\lvert c_i\rvert/(ST)\) |
| --- | --- | ---: | ---: |
| 1 | 1 → 3 | 16 | 0.210947 |
| 1 | 3 → 1 | 10 | 0.195390 |
| 4 | 1 → 3 | 6 | 0.280326 |
| 4 | 3 → 1 | 4 | 0.275274 |

All 8,388,608 second coefficients passed. No adjacent floor
occurred. The scalar and cooperative paths matched 92,274,688
words at each of the second inverse and exit, plus 8,388,608
exit parities. All 264 direct residue comparisons passed and
all 264 bit flips were detected. A separate 16-slot packing
probe used every assignment of \(0,\pm1,\pm(2^{160}-1)\)
at indices 0, 1, 7, 15 with zero elsewhere. All 20,000
ordinary coefficients from 625 squares matched direct products.
These checks cover the two benchmark fixtures and both
multiplier orders. Long chains and device execution remain open.

### Machine code

The [audit](gfn_carry_stagger_native.py) matches two disassemblies
and independently decodes the cubin words. CUDA 13.0.88 and
g++ 13.3.0 targeted sm_75. Both shifts give the same counts
for both multipliers under immediate poll success. Every arm
has identical load and byte counts, a 1,000,573 modeled pipeline
path, three middle blocks per SM and zero spills.

| Schedule | Visits | Encoded distance | Wait masks | Exit visits | Middle registers |
| --- | ---: | ---: | ---: | ---: | ---: |
| Centered | 130,031,784 | 321,721,512 | 6,209,136 | 146,705,093 | 80 |
| Staggered | 130,031,784 | 321,971,368 | 6,073,968 | 146,705,093 | 80 |
| Bias | 130,773,160 | 322,692,264 | 6,569,584 | 147,446,469 | 72 |
| Combined | 130,592,936 | 322,016,424 | 6,614,640 | 147,266,245 | 72 |

Staggering removes 180,224 IMAD and 180,224 IMAD.HI visits.
It adds 270,336 IADD3 and 90,112 IMAD.WIDE visits, exactly
offsetting the forecast. Both branches keep their visit counts
of 1,333 and 1,287. Each drops three nonempty masks and adds
six or five distance units respectively. Across 352 placements
the visit peaks tie, distance peaks rise 0.074662–0.075330%
and mask peaks fall 1.914986–2.062943%. The aggregate moves
by +0.077662% and −2.176921%. In a linear price of distance
plus a weight times masks the crossover weight is 61/33.
The encoded masks do not measure the cycles actually stalled.
The worst common nonnegative mixture charges the staggered
arm 40246421/40215189 of the aggregate control and at most
10372831/10365023 of the control peak.

Credit **0% elapsed saving**. The next useful code experiment
would have to remove the extra additions and wide address work
while preserving the reduction savings. Require matched T4
elapsed time with independent replication before repricing
the [discovery campaign](gfn_wave_grant_limit.md#result).

### Reproduction and resources

Use the [offline one-thread prefix and guest setup](gfn_direct_sass.md#reproduction).
Stage into fresh PILOT and REPLICA directories.

~~~text
gfn_carry_mid.py
gfn_carry_stagger_audit.py
gfn_carry_stagger.py host --point one
gfn_carry_stagger.py host --point four
gfn_carry_stagger.py host --arm combined --point one
gfn_carry_stagger.py host --arm combined --point four
gfn_carry_stagger.py chain --point one
gfn_carry_stagger.py chain --point four
gfn_carry_stagger.py stage --point one --arm combined --root PILOT
gfn_carry_stagger.py stage --point four --arm combined --root REPLICA
~~~

Copy both source trees and the two compiler scripts into
the disposable guest. In its working directory run the following.

~~~python
from pathlib import Path
from gfn_skip_scale_sass import compile_all

for root, point in (("PILOT", "one"), ("REPLICA", "four")):
    names = [arm+"_"+point for arm in ("both", "stagger", "bias", "combined")]
    compile_all(Path(root), Path("/tmp/gfn-cuda"), expected=names)
~~~

Return both trees, then run the native audit on the Mac
with the same Python prefix.

~~~text
gfn_carry_stagger_native.py PILOT REPLICA
~~~

The combined source and binary digests by arm are

~~~text
both     650b9600f6b1e703b308f8759887a4e494bfd313534d44e7c128e31b4484885c
stagger  3a005063ac5aa0ddb866c3f0b91bbc15d36b57d1fb9ba1bd57e238d4572bfdd3
bias     969d127fbbee76ac418e6418741e7b3402d838335a57543741ef38a8de4d50f8
combined c11874a481dee0d8036a2022e4bb1d2456976a9d4e856e3694f51541745adcf2
~~~

| Selected M4 checks | CPU seconds | Elapsed seconds | Peak bytes |
| --- | ---: | ---: | ---: |
| Original centered regression | 3.48 | 4.25 | 164,708,352 |
| Staggered one with moved-pair control | 1.98 | 2.24 | 165,363,712 |
| Staggered four with moved-pair control | 2.01 | 2.31 | 165,937,152 |
| Combined one | 2.00 | 2.30 | 166,641,664 |
| Combined four | 2.05 | 2.42 | 166,019,072 |
| Exact two squares at shift one | 25.37 | 25.78 | 1,298,415,616 |
| Exact two squares at shift four | 25.31 | 25.74 | 1,297,842,176 |
| Small signed packing controls | 0.46 | 0.72 | 125,927,424 |
| Native and placement audit | 2.20 | 2.23 | 85,884,928 |

The initial two staggered host passes used another 4.04 CPU
seconds. The disposable one-core guest spent 18.42 CPU and
18.62 elapsed seconds compiling, peak 262,396 KiB. Setup,
transfer and exploratory probes are additional. The independent
[range](gfn_carry_stagger_audit.md#reproduction) and
[bias](gfn_carry_stagger_bias.md#reproduction) checks report
their own costs. The guest was removed after the transfer.
The Colab meter showed zero assignments and zero CU/hour.
