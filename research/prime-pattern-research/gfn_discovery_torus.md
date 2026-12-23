# Wrapping 32-bit words for the generalized Fermat square

## Protocol before the arithmetic checks · December 21, 2026

Try representing a field element a by an integer near
\(2^{32}a/q\), with wrapping addition on both butterfly
outputs. Retain all 18 external levels, one root per gate,
the signed octets, the first inverse join in signed arithmetic
and the final signed carry interface. Compare against the
[alternating implementation](gfn_skip_layers.md#forward-and-inverse).

* Check the signed rounded-high decoder and a two-limb
  constant multiplier on boundary points, both signs and
  actual root orders. Verify the small transformations against
  exact arithmetic. Test a wrong scale, four fresh errors and
  an attempted two-operation refresh via the low product.
* Under a symmetric additive error envelope, count the
  minimum refreshes in each direction, granting perfect
  orientation and packing. Include all conversions, giving
  credit for eliminated terminal input folds. Price one unit
  per add, shift or multiply-add including rounded high.
  Sum only differences for the identical octet arithmetic,
  transfers, carry and subsequent work.
* If the proposed network costs more even at ideal packing,
  stop before compiling or requesting hardware. Report the
  crossover price of a refresh. Separate the price sensitivity
  from any demonstrated implementation. Keep the existing
  conditional budgets pending a matched timing replication.

An independent review proposed computing a two-operation
correction at the receiver and adding it as the third source
of both sums. Test this version using the original orientation
and a uniform schedule as well as the ideal lower bound.
Report extra deep root bytes and sensitivity to a higher price
for high multiplies. Check the four-way wrap at the largest
field and the sign-dependent orientation against direct
negacyclic squares. A positive count qualifies only for
further investigation.

## Follow-up before testing compressed roots

The first calculation stored two limbs for each deepest
forward and inverse root, expanding the table by 11 MiB.
Try retaining the original one-word quotients at depth 17.
Reconstruct the second limb via the ordinary unit encoder
applied to the negated low product. Recheck the larger
approximation error in both directions on all fields, use
compressed constants in the end-to-end small squares and
charge the reconstruction once for every eight shared uses.
Retain the original control for comparison.

## Full-size check before running the host oracle

Both short replays agreed with direct squares. Test the
compressed schedule at all 18 levels and the actual eleven
benchmark fields. Use the [existing geometric oracle](gfn_discovery_phase_square.cpp)
with signed inputs, three perturbations and both damage
controls. Bypass exactly the eight input folds in a temporary
copy of the signed octet function. Keep signed finishes,
negative output folds and the old carry bounds. Require every
word to match and all scale and wrap controls to fire, with
undefined behavior checks. Recheck the earlier entry points.

## Range certificate

Let \(R=2^{32}\), \(h=\lfloor q/2\rfloor\), and use nearest
rounding with half ties toward positive infinity. Write the
signed word x as \(Ra/q+e\bmod R\). If \(|e|<R/(2q)\),
the decoder \([qx/R]\) produces the centered a. The signed
low word of qx is then exactly \(qe\). A wrap changes the
decoded integer by a multiple of q.

For a centered fixed root w precompute
\(T=[R^2w/q]=R t+u\) with signed low word u. Encode an
ordinary signed y times w by
\[
  yt+[yu/R]\pmod R,\qquad B(|y|)=\tfrac12+|y|/(2R).
\]
The bound B follows from the rounding of T and the high
product. Both limbs fit, since \(|Rw/q|\le R/2-R/(2q)\).
The high limb equals the earlier quotient \(t=[Rw/q]\).
Indeed its distance to either half tie before rounding
is at least \(1/(2q)>1/(2R)\).

Use \(c=[R/q]\), which is 4 or 5 for the 64 eligible primes.
For a plain input x, compute
\[
 z=\operatorname{signedLow}(qx),\qquad
 \delta=[-cz/R],\qquad
 |e+\delta|\le A=\tfrac12+\tfrac12|R/q-c|.
\]
The inequality follows from \(|z|<R/2\). Combine the
correction with both three-input sums. At an inverse
join the sign on the correction follows the corrected
input. This costs two extra operations if both additions
fuse. A separate low product followed by an arithmetic
shift rounding down can fail. For the largest field,
take the clean word −1,103,626,239 with low product one.
The floor correction subtracts one. Adding two unit-encoded
copies of 141,792,800 now decodes incorrectly. Four copies
of that input alone also break decoding.

For the deepest constant, store just t. Recover the signed
residual \(v=-\operatorname{signedLow}(qt)=Rw-qt\), with
\(|v|\le h\). Encoding v with root one reconstructs the low
limb up to \(B(h)\) from \(Rv/q\). Its gap to the signed
boundary before rounding is at least \(R/(2q)>B(h)\).
Use \(B'(r)=1/2+r B(h)/R\) at this depth. The reconstructed
limb can differ from the exact one by a unit.

### Uniform 18-layer schedule

* Encode both forward arms at depth zero. At later stages
  decode and re-encode the weighted arm. Correct the plain
  arm at depths 2, 4, …, 16. The largest possible error is
  bounded by the larger of \(2B(q)+B(h)\) and
  \(A+B(h)+B'(h)\). Decode each octet input once, replacing
  the input half folds. Retain the negative output folds.
* Let J bound either signed sum in the first inverse join,
  from the [terminal bounds](gfn_half_fold_check.py) with
  centered inputs. Encode this sum and the weighted difference.
  At depth 16 the partners can have the same type, so allow
  \(2B'(J)\). Thereafter each join has one plain predecessor
  and one weighted predecessor. Refresh the plain output of
  each even depth 16 through 2 at its receiving join. The
  later error is at most \(A+2B(h)\). These refreshes stay
  within each four-layer register run. On exit, decode both
  sum and difference and apply the signed root product to
  the latter, respecting the [carry bounds](gfn_discovery_parity_check.py).

Exact rational checks at all 64 fields leave at least
0.124645718642 word units of decoding margin. The initial
forward pair at \(q=1{,}103{,}626{,}241\) binds. An independent
range check reproduced that margin and both compressed
endpoint inequalities.

## Arithmetic price and sensitivity

Take \(G=2^{17}\) gates per layer per field and octet
position. The [reference](gfn_discovery_phase_transfer.md)
uses \(36\cdot3+19\cdot2=146\) units per G before the
two three-unit terminal input folds per pair. Retain all
other common terms on both sides. The new costs below count
one for a rounded high, low product or multiply-add. The
two ordinary butterfly additions cancel from the comparison.

| Changed work per G | Forward | Inverse |
| --- | ---: | ---: |
| Two encodes at entry | 4 | 4 |
| Internal weighted paths | 51 | 48 |
| Fused refreshes | 16 | 16 |
| Signed exit including the last inverse weight | 2 | 5 |
| Total before deep root reconstruction | 73 | 73 |

The 146 versus 152 difference saves 6G. Full two-limb
storage adds \(2G\cdot11\cdot4=11{,}534{,}336\) bytes for
the two deep planes. With compression each of the two
deep loads reconstructs a limb at three operations in
place of one. One root serves eight gates. This costs
\(4G/8\) extra. The ordinary octet wrap plane is separate.
One independent inspection of the generated header checked
the group signs, all three loads and the reuse count.

The resulting \(5.5G\cdot8\cdot11/32=1{,}982{,}464\)
warp operations are **1.603499%** of the [123,633,664
compiled role visits](gfn_discovery_parity_native.md)
used for scale. The new weighted arms, conversions and
refreshes require 46G forward and 45G inverse high products,
up 55G combined. The root reconstruction replaces like
high products. A premium of just **10%** on these high
products consumes the entire compressed margin. This is a
price sensitivity. Register pressure, constant loads for the
unit and first root, code generation, movement, occupancy,
latency and clock variation still need a device comparison.

### Free orientation relaxation

Use a symmetric additive envelope. Even ideal uniform
encodings of all possible residues need radius at least
\(h/q\). Four such terms exceed the decode limit at the
largest mandatory field. Treat each refreshed or weighted
word as one term and allow any three terms. After the first
forward split the least costs of producing two or three
terms are \(a=0,b=\infty\). For d from 1 to 17 set
\[
 m=\min(a,b),\qquad (a,b)\gets(2m+2^d,a+m).
\]
A refresh accepts either child. A skip needs a two-term
plain child. Dividing costs by the number of outputs of a
subtree gives a wire potential. At a gate the total outgoing
potential is bounded by the two incoming potentials plus
the refresh cost. The minimizing trees attain equality in
the free choice model. The least final cost is 713,614.

For inverse depths 16 through 1 an unrefreshed plain output
carries at least two terms. Two such outputs cannot meet at
the next join. Each forces the next plain output to be
refreshed before further use. Thus at least G refreshes are
needed for each disjoint pair of successive depths. The
alternating schedule reaches 8G. This argument fixes the
first signed join and the final signed exit.

With three operations per refresh even this idealized
comparison loses 841,043.5 warp units. At two it saves at
most 4,004,979 units before deep reconstruction, equivalent
to 3.239392% of role visits. The forward orientation attaining
the scalar bound need not support the inverse signs or
physical packing. Use the uniform version for practical
comparison.

## Validation and decision

Run [the checker](gfn_discovery_torus.py) from the project
directory with the [offline Python environment](gfn_discovery_survival.md#reproduction-and-resources).
It invokes the full-size C++17 replay with Clang at -O3 and
undefined behavior checks, using a temporary build directory.

* Both encoders passed 99,712 signed word probes each. The
  compressed version changed 45 low limbs among 2,432 constants.
  The nearest and floor controls failed as required.
* The independent direct polynomial square agreed on 32,768
  signed outputs per encoder across 64 fields at length 512.
  Each version caught 64 scale mutations. A separate review
  checked 32,768 fused outputs, 16,384 intermediate joins and
  2,048 final decodes.
* The C++ host replay verified **23,068,672** words at
  length 2,097,152 on eleven fields, including negative
  representatives, the two compressed planes, all 18 levels,
  signed octets and exit bounds. It detected 22 scale and
  wrap mutations. It uses logical index order. The previous
  forward schedule and three original square cases also
  passed after the extension.

| Final M4 replay | CPU s | Wall s | Peak resident bytes |
| --- | ---: | ---: | ---: |
| Wrapping schedule | 5.08 | 5.28 | 154,222,592 |
| Previous forward schedule | 5.41 | 5.66 | 154,468,352 |
| Original three cases | 15.51 | 15.61 | 154,583,040 |

These times include setup and verification on a low-priority
core. Earlier pilots and independent reviews are separate.
The high product sensitivity makes native code generation
the next useful test for this representation. First check
whether the two three-input additions issue without separate
corrections and how their dependencies affect the two
multiplier paths. This change belongs to the parity design,
whose [complete comparison](gfn_discovery_match.md#calibration-audit)
includes a different candidate quota and screening bill.
Retain the incumbent [conditional 50% prices](gfn_discovery_survival.md#joint-support-and-revised-50-price).
GPU usage and credited elapsed savings were zero.
