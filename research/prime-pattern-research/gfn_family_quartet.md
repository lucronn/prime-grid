# Four input digits, one reduction per output

## Protocol before any numerical tests · December 23, 2026

Target the repeated forward transform in the [current mixed
steps](gfn_family_intervals.md). The [individual low-word limit](gfn_discovery_quartets.md)
holds the quotients fixed. The [paired Montgomery construction](gfn_discovery_mont_pair.md)
changed a single split. Try doing both layers before reducing.
A quartet starts with coefficients \((a,c,b,d)\) at equal strides.
For first root w, use second roots u and v with \(u^2=w\),
\(v^2=-w\). Form four signed 64-bit dot products with individually
centered weights
\[
 \alpha(1,\pm u,w,\pm uw),\qquad
 \alpha(1,\pm v,-w,\mp vw).
\]
For raw sum t take the signed low word \(m=(q-2)t\bmod R\),
\(R=2^{32}\), then emit \((t+qm)/R\). Use the actual parity
primes. The gain per output is \(\alpha/R\bmod q\).

* First split as usual at depth zero. Use quartet starts at
  depths 1, 5, 9 followed at each start by two ordinary skipped
  layers. Give each quartet group its own positive alpha, chosen
  before any data, by trying 1 through 32,768 in order. Require
  the sum of absolute coefficients in every row below .38q.
  Predict this search always succeeds by dividing each of the
  five unit-interval residues into eight bins and comparing
  32,769 points. Check the resulting bound through both
  skips on all 64 fields, including the two limiting fields.
  Test constant alpha = 1 and alpha = R mod q for comparison.
* Keep a corrected split at depth 13 and a skipped one at 14.
  Restore the accumulated scale with a last unconstrained
  quartet at 15, using one scalar per node. Use the ordinary
  terminal split at 17. Check the true gain at every preterminal
  destination, negative controls for leaving it out or using a
  wrong branch, signed and wide extrema, and a directly evaluated
  16-term transform for each kind of block. Check integer and
  field results independently and confirm output signs in
  a second construction. No candidate outcomes required.
* Price the four aligned forward runs only. Count one per wide
  multiply-add in the optimistic model, then 1.25, 1.5 and two.
  Count low IMADs and three-operand adds at one. Compare with
  the current 7/4 corrected and skipped pair prices and the
  cheaper 6/4 signed implementation. Include the earlier hybrid
  and six-M scalar optima as arithmetic controls. Price both
  free and explicit sign changes, new constants, table bytes
  and the performance change needed to save one percent of the
  [93,490.705158 conditional T4-year budget](gfn_family_intervals.md).
  Check that any eligible region in this sensitivity survives
  setup and transfer assumptions before proposing device work.
  Proceed to a full-width control if the range proof works and
  some positive premium still beats the current kernel. Native
  issues and actual timing require separate evidence.

Use low-priority single-thread runs on the M4. Keep both the
43-bit and reserved five-set outcomes sealed. No GPU or Colab
in this study. Reuse the existing independent coefficient
checks wherever possible. All prices are sensitivity analyses.

## Refinement before testing the transform

The independent interval check passes on all 64 fields. It uses
the earlier parity terminal. The timed B middle has the shared
corrected split at 13, a wrapping split at 17 and a joined octet
finish. Test both with the same tables. Check the exact wrapping
margin at the new restoring-output bound.

Physical orientation can invert the first root independently of
its two children. Use the actual oriented w, u and v, with the
branch exchange at local depth two. Let \(A=\alpha a,\ B=\beta b\),
\(P=A+B,\ N=B-A\) and reverse signs on the second and fourth
raw rows. Alongside the direct eleven wide instructions with
signed addends, try a ten-instruction tree with only positive
wide addends. Write \(Y=P+\gamma c+\delta d,\ U=P+\epsilon c+\zeta d\).
The raw rows are Y, \(Y-2A-2B,\ U-2B,\ U-2A\).
Double the centered coefficients. Compare these integers with
the direct tree, including extremal signed inputs. Use the
additive finish to fix the half tie. Account for coefficient
materialization and the B mixture of corrected split prices.

Reuse two forward-only twin planes and the padding after the unit.
Check the physical table size and three more vector planes.
Evaluate a dense polynomial at all sixteen points of every
16-input block in each field. Replay the 484 and 538 plans
against the independent geometric-square oracle, then use the
paired 484 carry/restart fixture if these pass. Compare generated
virtual instructions against the source control if available.
Device elapsed claims require independent hardware evidence.

## Mirror-table extension before its numerical run

The first two full transforms agreed on 96,468,992 coefficients.
The expanded table required updating the old dispatch size assertion.
Try a second scheme that fits the original 2,831,232 bytes. Fuse
depths 13 and 14 as well. Choose \(\alpha_{13}=R^5/(\alpha_1
\alpha_5\alpha_9)\) in the field and \(\alpha_{15}=1\). Each of
these last two groups independently has the unconstrained bound.
The fixed last multiplier allows the last two groups of four
wires to fetch the first two weight sets at the reflected index.
Store only four words per set by retrieving a child coefficient
from the shared plane used by the inverse.

At unit multiplier omit a from the wide accumulator. Add
\(L=2^{31}\) in its place, fold the signed a into each low-word
correction, then discard the residual \(L\mp a\). Require exact
integer equality to the ten-product construction, including both
endpoints of \(|a|<L\), and test the broken equality at \(-L\).
Recheck the same 64-field selectors and polynomials, the B-style
wrapping square at full width, and the chained carry and restart.
Compare the original, expanded and mirrored virtual instruction
counts. Check the hypothetical costs before allocating hardware.

## Follow-up after the first virtual compilation

The rank-preserving compact schedule passed the same direct,
full-square and carry checks. Clang emitted more PTX than the K
column plus shared middle control in both candidates. The compact
middle read two additional four-word vectors. Repeat with explicit
signed wide multiply-add instructions for each arithmetic edge
and the same common-plane indexing expression as the existing
inverse, to test whether these penalties reflect the arithmetic
tree or the compiler lowering. Count every inline instruction.
Check forward and middle counts, global bytes and cooperative
warp visits on both bases, alongside both original expressions.
No improvement in virtual instructions will count as measured
time or justify paid hardware.

The explicit multiply-add PTX shrank both cases. Common-plane
index alignment left four extra scalar reads in the mirror middle.
Try forcing both half-warp families to read that immutable aligned
plane with the same explicit four-word vector instruction in both
directions. Require recovery of all four extra scalar reads with no
increase in total bytes, control-flow changes or added local memory.
Prefer the mirror form for a native study only if it also keeps
the virtual visit and peak reductions.

## Integration check before compiling the staged form

Using the explicit shared load only at base 8192 caused duplicate
loads at 512 instead. Applying it to both recovered the expected
number of vector reads in a middle-only probe. Check both plans
in a single generated layout with K's exterior and the shared
middle, with the resident 4,368-byte column banks, remapped
dispatch, typed copy and 142 epochs. Require lower static sites
in both pipelines and the middle with the same loads by width
and no extra branches. Verify all full and staged column packets
and damaged tables on 484. Compare the integrated host route to
the direct and geometric references and the compact restart.
Check both old and resident PTX counts. The latter is a source
comparison, with separate launch handles and linking still to
be tested in a native build.

## Results · December 23, 2026

**The mirror construction passes the host checks and fits the original
bank.** On the 142-round staged source the middle shrinks from 1,962 to
1,885 virtual instruction sites and both cooperative pipelines lose 52
sites. Matching the load widths cut the earlier 3.25% estimate to about
3.06% on the separate unstaged visit count. The [current price](gfn_family_intervals.md)
stays at 93,490.705158 conditional T4-years. There is no device timing
for these quartets.

### Why the arithmetic works

In each of the 64 fields \(q=1\bmod 2^{19}\), so
\(q(q-2)=(q-1)^2-1=-1\bmod R\). With \(L=2^{31}\), represent
the correction in \([-L,L-1]\). The high word of \(t+qm\) is
exactly \(t/R\) in the field. At \(t=L\bmod R\) the additive
representative is one q below the older subtractive one. This
ties the integer convention down even when the low product is
exactly half the radix.

Use centered weights
\[
 (\alpha,\beta,\gamma,\delta,\epsilon,\zeta)=
 \alpha(1,w,u,uw,v,-vw)\pmod q.
\]
Here w, u and v are the *oriented* roots stored at the current node
and the two children. The first orientation can reverse independently.
The [implementation](gfn_family_quartet.hpp) forms
\(P=\alpha a+\beta b,\ Y=P+\gamma c+\delta d,\ U=P+\epsilon c+\zeta d\).
Four signed rows are
\[
 Y,\quad Y-2\alpha a-2\beta b,\quad U-2\beta b,\quad U-2\alpha a.
\]
This takes two wide products for P, four more for Y and U, and four
for the other rows. Doubling a centered coefficient fits a signed
word. Every intermediate sum has at most the same absolute coefficient
mass as a full row, since a doubled term flips its original sign.
Each row then costs a low multiply and a wide multiply-add.

The signs on a subproblem agree until the terminal square removes
them. In the last four groups, XOR the inputs and outputs by the
group index h and interchange the children when bit 1 of h is set.
Before including the preceding split the four sign patterns in
increasing h are \(+-+-\), \(----\), \(+--+\), \(--++\).
The [direct transform check](gfn_family_quartet.cpp) uses independently
evaluated 16-term polynomials, bit-reversed evaluation points, the
pre-exchange factors and a separate Boolean sign formula.

For each small scale take 32,769 multiples of the five nontrivial
residues and bin each coordinate in eight equal intervals modulo q.
Two of the points share a box. Their positive index difference
\(\alpha\le32768\) gives five centered magnitudes below \(q/8\).
A single row uses three of them, so its absolute mass is below
\(32768+3q/8<.38q\) throughout the fields. This is an existence
proof independent of the observed search lengths. For each such
row \(|t+qm|/R\le .69q\). With arbitrary centered weights the
corresponding bound is \(1.5q\). Using the latter twice is safe
because \(1.5q<L\). Thus the proof covers the two final quartets
in the mirror as well as the restoring quartet in the expanded version.

Write \(G=\alpha_1\alpha_5\alpha_9\). The expanded version restores
at depth 15 with \(R^4/G\). It stores the doubled restoring weight
in padding and uses 3,093,376 bytes per field. The mirror version
restores at depth 13 with \(R^5/G\), then takes \(\alpha_{15}=1\).
Under \(i\mapsto8191-i,\ h\mapsto3-h\) the oriented final weights
are the same after the child interchange. Plane six already supplies
one needed child coefficient for each of groups 0 and 1. Planes two
and four store four more words per group. Groups 2 and 3 read the
reflections. This fits 2,831,232 bytes per field, 31,143,552 for eleven.

At the unit quartet let t be the full signed dot and replace its
\(\pm a\) term by L, giving \(t'=t+L\mp a\). For the low word use
\((q-2)t'\pm((q-2)a+L)\), which agrees with \((q-2)t\bmod R\)
because q is odd. The full numerator is divisible by R, and
\(0<L\mp a<R\) on the actual inputs. The added residual vanishes
when taking the high word. The test at \(a=-L\) deliberately
produces an off-by-one. This saves three dot products at a cost
of one low adjustment, for seven wide dot terms, five low terms
and four wide finishes.

### Checks and counterexamples

* [Integer bounds](gfn_family_quartet_bounds.py) cover all 64 q from
  810,024,961 through 1,103,626,241. The second skip peaks at
  2,144,268,814, leaving 3,214,834 to the exclusive signed limit.
  With .40 in place of .38 the certificate reaches 2,158,323,106.
  The restoring bound is 1,655,439,360. The largest certified wide
  numerator magnitude is 7,110,057,913,858,654,208. Using an unsigned
  correction in a synthetic example produces 9,467,334,915,231,055,872.
  The inverse peaks at 2,141,433,607, final output at 826,942,377.
  The wrapping terminal has minimum error slack .5356459352548,
  joined dot bound 5,419,665,401,996,902,400 and output bound
  1,813,677,304.
* [Independent root generation and replay](gfn_family_quartet.py)
  agreed in NumPy and C++ on 34,944 choices. It took 2,476,308
  trials, mean 70.865, median 53, maximum 578. The constants 1 and
  R passed at only 444 and 52 nodes. Each direct run checked
  8,947,712 polynomial outputs, including 8,388,608 final selectors
  and 4,194,304 accumulated negatives. Omitting the restore damaged
  8,388,608, using the next parent damaged 8,327,168, and selected
  input swaps changed 26,624 outputs. Some adjacent scales coincide.
* The expanded original and shared layouts, the shared mirror and the
  integrated mirror each checked 48,234,496 coefficients against the
  geometric oracle under undefined-behavior sanitization, 23 field
  records from plans 484 and 538 and the minimum field control.
  The [staged host check](gfn_family_quartet_staged.py) compared 78
  packets, 24,960 lane images, 46,137,344 words per multiplier
  (1 and 3) and 5,632 addresses. It rejected 44 changed roots.
  The integrated 484 chain agreed on 46,137,344 inverse and carried
  words per multiplier, detected 636,298 nearest-only errors and
  five invalid transfers, checked each restart on 25,165,824 words
  with three injected faults, and crossed the wrap on witness
  draws 1,212 and 1,220. The two earlier chains also passed.
  Host replay exercises the integer equivalent of the device
  instructions. Device execution and linked register allocation
  remain outstanding.

### Compiler comparison and price

[Earlier cooperative schedule](gfn_family_quartet_ptx.py), Clang
virtual SM75. Savings are weighted PTX warp visits over 1,584
steps, excluding identical exits. The control combines K columns
with the shared middle used by B. Negative entries cost more.

| Variant | 484 saving | 538 saving |
| --- | ---: | ---: |
| Expanded expression | −1.439303% | −1.438317% |
| Mirror expression | −1.722310% | −1.721130% |
| Explicit wide, expanded | 2.711465% | 2.709607% |
| Explicit wide, mirror, extra reads | 3.253895% | 3.251665% |
| Explicit wide, mirror, matched width | 3.065223% | 3.063123% |

The last case saves 9,275,860,224 visits in either plan.
The active forward path falls from 733 to 680. The cooperative
peak drops by 1,664. Explicit four-word loads at 8192 alone led
to duplicates at 512. Using them at both bases restores the
middle's 21 four-byte, five eight-byte and 24 sixteen-byte reads
(508 bytes per lane counting all operands). The compiler changed
cache modifiers on some loads, so byte counts alone do not settle
cache behavior. The matched version spends eight extra virtual
sites in the middle to remove four scalar reads.

For the [resident 4,368-byte banks](gfn_family_quartet_staged.py)
the full forward goes 871 to 819, middle 1,962 to 1,885,
both pipelines 2,589 to 2,537 on 484 and 2,591 to 2,539 on 538.
Control flow and load-width counts match, with identical inverse
and exit signatures. These are static sites. The weight calculation
above uses the older dispatch without the preload.

The [sensitivity](gfn_family_quartet_price.py) prices four wires
over depths 1 through 16, counting a high or wide multiply at
\(1+p\) and every other counted operation at one. K costs
\(176+32p\), B \(168+32p\), signed \(160+32p\), hybrid
\(156+40p\) and six-M \(152+56p\). Expanded with the stored
double costs \(142.5+72p\). Mirror costs \(136+79p\) before
materializing signs, \(139+79p\) with the three doubled constants,
\(140+79p\) charging another low negation and \(143+79p\)
charging two per doubled constant as well. At 140 the arithmetic
margin over B disappears at \(p=28/47\), before any dependency,
addressing, register or occupancy change.

The mirror model charges a second setup and transfer at 8 GB/s,
208.015206 ms each, totaling 0.032246 years, plus four q−2
generations per warp step. Its target for a 1% campaign saving
is 57.386 microseconds per eligible step on the incumbent
maximizer, or 59.762 across the 298 common spans per primary.
At \(p=.25\), using 140 and scaling by absolute time saved from
the faster host-submitted T4 interval gives 925.791 hypothetical
years saved on those common spans. Raising p to 1 instead costs
1,179.499 years. These are sensitivity examples. The next test
is a matched native comparison of registers, spills, dependencies
and instruction issue before considering sustained device trials.

### Reproduction

Use the [offline Python setup](gfn_fourth_partial.md#reproduction),
assertions enabled. Run each separately at low priority.

~~~sh
nice -n 19 python -B gfn_family_quartet_bounds.py
nice -n 19 python -B gfn_family_quartet.py
nice -n 19 python -B gfn_family_quartet.py --chain
nice -n 19 python -B gfn_family_quartet.py --mirror
nice -n 19 python -B gfn_family_quartet.py --mirror --chain
nice -n 19 python -B gfn_family_quartet_price.py
nice -n 19 python -B gfn_family_quartet_ptx.py
nice -n 19 python -B gfn_family_quartet_staged.py ptx
nice -n 19 python -B gfn_family_quartet_staged.py packets
nice -n 19 python -B gfn_family_quartet_staged.py square
nice -n 19 python -B gfn_family_quartet_staged.py chain
~~~

These eleven main runs on the M4 took 116.62 CPU seconds combined,
peak 354,959,360 resident bytes. Earlier compiler probes, pilots
and development checks were extra. The final four runs exercised
the integrated source. No GPU, VM, Colab or reserved outcomes.
