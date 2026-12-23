# Eleven predecessor words from two scaled final roots

## Test and scope · December 21, 2026

The [anchor screen](gfn_anchor_screen.md#even-residuals-in-the-carry)
uses four full rows and seven short rows in the carry. Test whether
scaling the last inverse butterfly can remove the seven additional
source words and all eleven source products. Reject any incorrect
field congruence or signed overflow. Check the strict output range
and the range accepted by the very next paired forward transform
separately. This is a local arithmetic test with the paired
two-term terminal square and both physical grid endpoints.

## State and roots

Use the [four-column identity](gfn_aligned_carry.md#four-column-identity)
with \(R=2^{32},\ n=2^{21},\ L=n/2,\ Q=ST,\ u=4096d,\ B=uS\).
Let x be the coefficient before multiplier \(a\in\{1,3\}\).
In a field q set \(M=Q/q\). For an incoming digit y, use the following
state, final root scale C, resulting raw word r and recovery weight W.
Each division is in the field.

| Field | Incoming state | C | r | W |
| --- | --- | --- | --- | --- |
| \(q\mid S\) | \(y/R\) | \(aR^2/L\) | \(ax/R\) | \(R^2/(aM)\) |
| \(q\mid T\) | \(uy/R^2\) | \(aR^4/(LSu^2)\) | \(ax/(SR)\) | \(SR^2/(aM)\) |

The paired transform contributes L from its unnormalized inverse and
\(R^{-1}\) from its terminal square. Thus before C the two scales on x
are \(L/R^3\) and \(Lu^2/R^5\). In the last ordinary inverse join
replace the plain sum \(p+h\) by a root product with C and the
weighted difference \((h-p)w\) by the product with Cw. Both are
[oriented signed products](gfn_oriented.cuh). Then the usual
Montgomery recovery of rW gives \(x/M\) in either field.
The new weights preserve the old lift bounds.

Let \(z_i\) be the old full-row \(Z_i/R\) in S or short-row
\(D_i/R\) in T. Send exactly one signed word per field,
\(v_i=z_i\) in S and \(v_i=z_i+r_i\) in T. The latter equals
\(uZ_i/R\) since \(uZ_i-D_i=ax_i/S\bmod q\).
With \(\epsilon=-1\) at wrap and \(+1\) elsewhere the new states are
\[
 r_i+\epsilon v_{i-1}\pmod q\quad(S),\qquad
 \operatorname{Mont}(-B z_i+\epsilon v_{i-1})\quad(T).
\]
The S formula uses \(B=0\bmod q\) and needs no final Montgomery
reduction. Preserve the current short z in a register before writing
the sum to the predecessor slot. The multiplier is chosen before
the final inverse launch. Input conversion, refresh, checkpoint
and export have to respect the two state scales.

## Why adjusting existing inverse twiddles alone fails here

Restrict attention to the [paired inverse](gfn_pair_transform.cuh)
with its fixed swaps and reorders, unchanged inputs to the last
five levels, and coordinatewise scaling at each intermediate stage.
Allow arbitrary changes to weighted-branch multipliers. For arbitrary
inputs \(p,h\), the plain sum of two scaled inputs is a fixed multiple
of \(p+h\) only when their two scales agree. Its output inherits that
scale. Every join after the first combines a weighted child with a
plain child because adjacent sibling orientations disagree. At the
last reorder, sibling one exits with its register index XOR 8.
The [checker](gfn_anchor_roots.py) tracks all 16 disjoint chains
of plain outputs per 32 words. Removing the XOR instead matches
like orientations.

A nonidentity scale on every final output therefore needs at least
one explicit scaling along each plain chain in this model. Each
chain starts unscaled, a weighted edge belongs to none of them, and
each plain result is consumed by just one next join. Scaling all
16 final sums achieves this bound. It leaves every earlier twiddle
unchanged. Other network layouts and simultaneous redesigns of
the forward and inverse maps are outside the bound.

## Signed range and a counterexample

For each last pair the inputs have magnitudes at most q and
\(3q/4\) in either order. An oriented root product with any
centered coefficient has magnitude at most
\(q/2+7q^2/(8R)<3q/4\), since \(7q<2R\).
The full and short z bounds using the old absolute lift caps and
even the off-guard correction \(2^{55}\) in the short rows are
1,766,268,217 and 1,066,305,047. In T the transmitted sum fits
signed 32 bits. The final numerator is below \(Rq/2\) in magnitude
with the centered coefficient for \(-B\), giving output magnitude
below q. The script checks these inequalities separately per field.

For S write \(v=\epsilon v_{i-1}\) and
\(f(v)=v+q\) for negative v or \(v-q\) otherwise.
Since \(|v|<2q\), \(z'=r_i+f(v)\) has magnitude below
\(7q/4<2^{31}\). In the next paired forward butterfly
the plain branch applies f and returns to magnitude at most q,
while its other branch multiplies by a root and returns below
\(3q/4\). Sums and differences restore the same input envelope.
This single correction suffices for **internal paired forward reads**.

For a strict \([-q,q]\) output a second correction \(f(z')\)
always works. At the low grid endpoint, \(a=1,\ q=1224736769\),
three successive coefficients \((-B^2,0,2)\) and zero draws yield
\(Z_{\rm prev}=-1\). The abstract compact representative
698482688 for \(2/R\), with \(v=-349241344\), gives
\(z'=1573978113>q\). A stronger example uses the scaled root
itself. Take \((B^2,0,2)\) instead. The plain input sum 153043469
multiplied by C yields \(r_i=-526254081\) in the signed root
implementation, and \(v=\operatorname{Mont}(1)=349241344\).
Then \(z'=-1401749506<-q\), and the second correction gives
−177012737. These are legal arithmetic inputs. They need no claim
that a particular search trajectory encounters them.

Two further strict alternatives passed. For each S row at the
physical endpoints the bound
\[
 |z|/q\le 1/2+(R+\sum_k |\operatorname{center}(A_k,q)|T_k)/(Rq)
\]
is at most 1.165267, including the twelfth \(T_*=7\).
When it is at most 1.25, compare \(v\ge-r_i\) before adding,
then use an unsigned word sum corrected by minus q on true
and plus q otherwise. The mathematical corrected sum fits.
For a uniform fold set
\(k=((v\gg1)+(r_i\gg1)+2^{28})\gg29\) with arithmetic shifts.
The shifted argument fits a signed word and \(|k|\le3\).
The unsigned word expression for \(v+r_i-kq\) has a signed result
of magnitude at most \(2^{29}+2+3|q-2^{30}|<q\).

## Checks and cost

The [integer pilot](gfn_anchor_roots.py) uses Random(20261221565),
the actual low and high field groups, both multipliers and 256
guarded coefficients per case. It uses exact lifting and rational
floors to isolate the changed handoff. All 2,200 last-butterfly
pairs, 1,078 first-split extreme checks and 11,264 field outputs
passed. The single internal correction exceeded the strict range
on 1,120 of 4,096 S outputs. The other three strict variants
passed. All 7,168 T outputs included the scaled predecessor term.

The packed handoff drops from 18 to 11 words per lane and from
20,480 to 13,312 shared bytes including the slope at 256 lanes.
At 8,257 blocks the seven removed stores per lane and seven
removed reads per live output total 117,906,432 logical shared
bytes per square. The new two-root tables require 352 bytes for
both multipliers and all fields at eight bytes per entry, in
addition to the forward table. Allow for retaining eleven raw
words across the carry calculation and the new root loads.

On the [product-half convention](gfn_aligned_carry.md#packed-transfers-and-matched-control),
remove eleven wide source products and four two-product Montgomery
reductions, and add eleven three-product root multiplications per
two sites. This saves \(22+8-16.5=13.5\) product halves per live
site, or 28,311,552 per square. Ignoring halos as in that
convention, 2,075,131,904 falls to 2,046,820,352, a 1.364325%
count saving (1.013832×). This excludes additions, sign corrections,
launch changes, memory effects and native instruction selection.
The [existing price test](gfn_anchor_order.md#repricing-at-equal-modeled-odds)
still requires measured whole-phase gains of 2.479597% / 2.425519%.
This local test gives no elapsed-time or discovery credit.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B gfn_anchor_roots.py
~~~

Exploratory integer checks and two saved replays together used
1.14 M4 CPU / 2.30 wall seconds, peak RSS 27,377,664 bytes.
No GPU, cloud, candidate test or compiler trial. The next check
is a connected paired square with the actual inverse constants,
mixed state scales, multiplier transitions and strict boundaries.
