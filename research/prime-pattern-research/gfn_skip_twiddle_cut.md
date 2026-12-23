# Thirty-one scalar products for four adjacent transform layers

## Result · December 21, 2026

For a length-16 block of the [eleven-field square](gfn_skip_layers.md),
one can replace 32 variable-by-root products by **31** in either
direction. This is optimal for the fixed natural block with diagonal
scaling of the existing binary butterflies and signs free. The result
holds at all 15 possible starting depths in the 18 external layers.
It concerns field arithmetic with free changes of representatives.

In a hypothetical four nonoverlapping blocks each way, the saving
would be \(8\cdot11\cdot2^{21}/(16\cdot32)=360448\) product visits
per warp-summed square. At three instructions per product this is
1,081,344 visits, about .65% of the [direct instruction counts](gfn_skip_wings.md#native-comparison).
The actual implementation uses swapped orientations, alternating
signed folds and a special final normalization. A correction may
cost two or three instructions. The template below leaves two
last-level splits with both arms unweighted, so the existing
skipped-layer proof with one compact operand cannot be applied
there. The abstract gain has zero elapsed credit.

## Construction

At starting depth d take \(M=16\cdot2^d\). Choose a primitive
\(2M\)-th root u in the field. The block splits modulo
\(X^{16}-u^{16}\). Its local layer l runs from zero to three.
For group h the root exponent is
\[
 e(l,h)=s+\operatorname{rev}_l(h)M/2^l,\qquad s=8/2^l.
\]
The two children square their roots to the positive and negative
parent root respectively. Different choices of u with the same
sixteenth power can permute the evaluation order.

For pair \(a=hs+t,\ 0\le t<s\), the two positions are
\(i=2hs+t,j=i+s\). Assign the following exponents to the eight
pairs at each layer, in increasing a, where \(k=M/4\).

~~~text
0    0   1+k   0   3   -8    -8    -8    -8
1    0   1+k   0   3    0   1+k     0     3
2    0     1   0 1+k    0   1+k     0   1+k
3    0     0   0   0    0     0     0     0
~~~

If x and y came from pairs of exponents p and r and the new
exponent is z, form
\[
  u^{z-p} x\ \pm\ u^{z+e(l,h)-r}y.
\]
Both outputs equal the original ones times \(u^z\) by induction,
starting with input phases zero. The final phases are zero.
The products per layer are 10, 8, 7, 6. For the reverse direction
use the sum and difference followed by reciprocal multipliers.
The composition multiplies every input by 16, as in the
unnormalized binary reference.

## Lower bound for this network

Allow any nonzero internal pair scale. Use additive notation for
the multiplicative group modulo signs, writing t for the class
of \(u^t\), with period M. On each edge the cost is one if
the scale required differs from the scale present and zero
otherwise. No arbitrary change of basis, sharing scalar products
across distinct edges, or change of boundary scale is included.
The inverse constraints are identical on reversing each edge.

The level-three output scales are fixed. For each parity p
of the offset, level zero through two separate into disjoint
problems because the strides there are even. Each outgoing
level-two edge to a last split has its own cost. At level one
keep the variables \(x_h,y_h\) from offsets \(p,p+2\) in group
\(h=0,1\). Eliminate each remaining variable by matching as
many of its four incident edge labels as possible. Its least
cost equals four minus the largest multiplicity among those
labels. The eight quadruples per parity are

* For \(v=x,y\) and \(b=0,1\), take
  \((v_0+4b,v_1+(4+M/2)b,0,-8)\).
* For \(h=0,1,\ g=2h,2h+1\), take
  \((x_h,y_h-e(2,g),p\,e(3,2g),p\,e(3,2g+1))\).

To see why arbitrary field scales need only a short list, join
two of the four variables when their shifted labels coincide in
some quadruple. Mark any component that also has a variable
label equal to a fixed label. Translate an unmarked component
uniformly to hit one of its incident fixed labels. All existing
coincidences persist, so this cannot increase the cost. Repeat
until every component is marked. Each variable is now reachable
from a fixed label along a simple path of at most three variable
edges. Propagating both possible shifts along these paths gives
at most 32, 40 candidates for even and odd parity respectively.
This argument also covers scales outside the subgroup of u.

The remaining four vertices form a cycle. Fix \(x_0,y_1\),
then minimize over \(x_1,y_0\) independently. The [exact
replay](gfn_skip_twiddle_cut.py) finds minima **12 and 19**
at every depth, summing to 31. Searching the full order-M
domains at M = 16, 32 and 64 gives the same values. An
independent direct polynomial evaluation of every basis vector
and one dense input on each of 319 blocks checked 86,768
forward and 86,768 inverse words across the eleven fields.

The M4 replay took 1.33 CPU / 1.39 wall seconds, peak
20,168,704 bytes. Exploratory schedule searches were separate.
No GPU or cloud use. Reproduce from the project directory.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 /opt/homebrew/bin/python3 -B gfn_skip_twiddle_cut.py
~~~
