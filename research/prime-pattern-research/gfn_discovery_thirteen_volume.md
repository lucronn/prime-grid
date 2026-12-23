# Volume bounds with expanded inputs to the odd central products

## Protocol before computation · December 21, 2026

The [mirrored code](gfn_discovery_thirteen_mirror.md) loses
its modeled margin with separate forward centering. Test an
escape. Feed the last two pair butterflies directly into
the odd graph, without requiring centered output. Extend
the first additive region to include these butterflies and
the inputs to the first central products, and similarly
extend the first inverse region through its expansion.
Preserve the same fixed per-field trace budgets and give
all boundary storage a full word except the existing final
centered exit.

* Enumerate all 729 sign assignments. Independently reproduce
  the existing sector price and count k=0 through 3 nested
  symmetric pairs before and after splitting the last negative
  binary axis. Require agreement with the cost-minimizing
  five-point plan. Check local expansion matrices against
  the previously used channels. A desk calculation predicts
  132,048 unsplit words at k=3.
* The three symmetric product inputs x,y,x+y impose extra
  simultaneous interval constraints. For a block of \(2^k\)
  values bound the centered volume using the overlap of the
  constraints on the sum and difference of two equal halves.
  Independently integrate k=2 and check an upper bound of
  \(17/32\) times its squared volume at k=3. Include the
  enlarged boxes from every unit input cube and verify the
  word-wrap uniqueness test again. Use k=3 alone, all eligible
  blocks and the simpler recurrence as sensitivities. Test
  the split cases separately by adding corresponding output
  constraints to cancel the imaginary multiple. Require equal
  expansions on both sides and price all extra offset choices
  within the extended regions in that variant.
* Reject the specified fused graph at central prices only
  if the correction lower bound itself exceeds the optimized
  tie price. Repeat with the 3.5 control dot sums, relaxed
  field bank and free stripe halos. The test concerns the
  stated integral tensors with explicit one-word multiplier
  inputs. No device timing or candidate screening. One
  low-priority offline CPU thread.

## Decision

Fusing the last forward sums into the odd map removes a
separate centering pass. The input intervals of the central
products then matter. With eight-coordinate constraints on
the unsplit sectors alone the optimistic price is 1.748
T4-years over the optimized control. Including all eligible
constraints raises that lower gap to **64.414 T4-years**.
The simpler geometric estimate also rules out a saving at
these prices, even allowing the field replacement relaxation.
This closes the specified five-choice price model. It gives
no hardware timing bound.

## Extending the volume calculation

Use the [four signed regions and trace definition](gfn_discovery_thirteen_corrections.md#signed-additions-and-corrections).
Before the final binary sums the four fixed products in
the [reflected map](gfn_discovery_thirteen_mirror.md#carry-and-reflection)
cover all field residues on the generic input contract.
Each final pair applies a two-point Hadamard matrix.
Combining those matrices with the first odd region A adds
one determinant bit per two words and doubles its absolute
row bound \(a=11059200\). Work on the four frequencies
jointly. The second input-side region \(B^{\mathsf T}\)
on the inverse has row bound \(b=5529600\) and retains
the square-image support allowance. All other terms in
the original bound stay in the price.

Immediately before the fixed scalar products, a k-pair
symmetric form uses all rows of
\[
 T_k=\begin{pmatrix}1&0\\0&1\\1&1\end{pmatrix}^{\otimes k}.
\]
For a specified trace of every data-dependent offset, each
represented input to multiplication is an integer linear row
plus one fixed integer offset. Indeed the difference is fixed
modulo \(V=2^{32}\), zero modulo p, and spans less than
\(V(1+dM)\) for \(d=2^k\le8\) and \(M=2a\) or b. This is
below \(Vp\). A unit cube at a discrete input increases the
possible side lengths to at most \(V+dM\). In the coordinates
of the original region output these are simultaneous strips
on \(T_k x\). The d coordinate rows alone would give the
old box with side \(V+M\).

For the negative binary split consider outputs \(x+Iy,x-Iy\)
using the same word for the field multiple of y and opposite
signs. Both branches have identical expansion rows. Sum
corresponding strips before taking any real half. The
imaginary terms cancel even with word wrapping. For the
difference from \(2T_k x\), the span is bounded by
\(2V(1+dM)<Vp\). The same uniqueness proof applies.
Dividing the resulting real strip by two gives width
at most \(V+dM\) for \(T_k x\). Retain just the original
box on y. This extends the bound to half the split words.
It requires shared opposite products and charges all
additive decisions through the expansion. Giving those
decisions away or moving independent normalizations into
the two branches changes the argument.

The [sector and volume replay](gfn_discovery_thirteen_volume.py)
reproduced all 729 sign assignments, 1,802,556 fixed products
and 14,141,577 sums before restoration of the 95 constants
and outer links. A negative binary axis splits exactly in
the sectors with a quint factor at the half-unit sum price.
Recursive strip rows agreed with the [actual tensor channels](gfn_discovery_smooth_quadratic.py).
The shared-product cancellation passed 16,640 word-level
checks. The opposite-product form for two negative axes
uses \((a-d)\pm I(b+c)\) and \((a+d)\pm I(b-c)\).

| k | Unsplit words | Split words | Eligible including half of split |
| ---: | ---: | ---: | ---: |
| 0 | 729 | 1,152 | 1,305 |
| 1 | 8,676 | 17,328 | 17,340 |
| 2 | 9,852 | 16,128 | 17,916 |
| 3 | 132,048 | 279,552 | 271,824 |

## Centered sections and an elementary recursion

Normalize the common strip width to one. Let K(s) be the
intersection of the strips centered on the components of s.
Then \(K(-s)=-K(s)\) and \((K(s)+K(-s))/2\subseteq K(0)\).
The Brunn–Minkowski inequality shows that the centered case
maximizes volume. Let \(K_k\) denote this centered body and
\(v_k\) its volume. In particular \(v_0=1\).

Take two independent uniform points x,y of \(K_k\) in
dimension d. The events \(x+y\in K_k\) and \(x-y\in K_k\)
have equal probability P by symmetry. Their intersection
has probability \(2^{-d}\). The map to (x+y,x−y) has absolute
determinant \(2^d\), and its inverse maps \(K_k^2\) inside
\(K_k^2\) by convexity and symmetry. The union bound in
the form \(2P-2^{-d}\le1\) gives
\[
 v_{k+1}=P v_k^2\le (1+2^{-d})v_k^2/2 .
\]
The simple bounds are 3/4, 45/128 and 34425/524288
for k = 1, 2 and 3.

The four-dimensional volume can be tightened directly.
For coordinates a,b,c,d use the row sums \(u=a+b,v=c+d\)
and differences \(s=a-b,t=c-d\). The allowed sums satisfy
\(|u|,|v|,|u+v|\le1/2\). The remaining two coordinates obey
\[
 |s|\le A=1-|u|,\quad |t|\le B=1-|v|,\quad
 |s+t|\le C=1-|u+v|.
\]
Here \(|A-B|\le C\le A+B\). Removing the two excluded
triangles and multiplying by the Jacobian 1/4 gives
\(AB-(A+B-C)^2/4\). In the positive quadrant the triangle
integral of \(3/4-u-v+uv\) is 7/128. On the opposite-sign
square the integral is \(9/64-1/32=7/64\), using
\(A+B-C=1-2\min(|u|,|v|)\). Doubling both pieces gives
\(v_2=21/64\), independently reproduced by slicing at
fixed grand total. The recursion yields
\(v_3\le(17/32)(21/64)^2=7497/131072\).

## Cost and scope

For every eligible coordinate in a k-block the additional
bits from replacing the box in one region are at least
\[
 -\frac{\log_2 v_k}{2^k}
 -\log_2\frac{V+2^k M}{V+M}.
\]
Average by multiplicity over \(r=465465\) words in each
of the two regions. The last forward sums independently
contribute \(1/2-\log_2((V+2a)/(V+a))\) through the map
determinant and cube inflation. Add the resulting bits to
16.714358854 and divide by \(\log_2 5\). The new arithmetic
has room for 7.526489 such half-price sums per field word
before matching 98,763.376 optimized T4-years. The counts
below grant free halo work and omit the separate 25-vector
centering charge entirely.

| Constraints | Extra bits | Sums per word | Optimized gap, T4-years |
| --- | ---: | ---: | ---: |
| Final butterflies only | .496299 | 7.412227 | −49.519 |
| Pairs and four-word blocks | .730248 | 7.512983 | −5.853 |
| Eight-word unsplit blocks alone | .770972 | 7.530522 | +1.748 |
| Simple recursion, unsplit | .779795 | 7.534322 | +3.395 |
| Exact four-volume, unsplit | .794967 | 7.540856 | +6.227 |
| Simple recursion including split | 1.075738 | 7.661778 | +58.632 |
| Exact four-volume including split | 1.106718 | 7.675120 | **+64.414** |

The [field relaxation](gfn_discovery_thirteen_mirror.md#allowing-a-different-field-bank)
leaves +13.248 and +19.031 for the last two cases. Charging
the extra 3.5 control dot sums instead leaves up to 1,315.733
years of room in the final case. Neither treatment measures
those instructions on hardware. The data rule out pursuing
this exact tensor and separate correction accounting solely
for its projected arithmetic advantage. A different tensor
schedule, redundant inputs to multiplication, or native
instruction fusion would need a matched test of its own.

The final one-thread replay with Python 3.12 and python-flint
0.9.0 took 1.09 M4 CPU seconds and 90,636,288 bytes peak RSS.
