# One binary tree for a whole power-of-two grid

For odd \(e=2m+3\), all numbers \(n=2^e-z^2\) with positive odd
\(z<\sqrt{2^e}\) prime to three can be classified together. The
tree uses additions, subtractions and doublings up to its leaves.
Each leaf contributes to one counter. A prime has exactly one leaf
and the two remaining coordinates must be coprime. These two conditions
also suffice for primality.

On the 29-bit curve, the [visualizer](<../../../../../../Explore Prime Grid.html>)
showed **1,447 primes in 7,662 positions**. The tree found every one.
Across the full curve including 61 positions above the viewer's ceiling,
the tree took 31 microseconds versus 566 microseconds for individual
three-base tests. For the much thinner [prize family](grid_translate_family.md)
at the same scale, the tree took 16.35 microseconds versus 2.50 for the
[new Lucas check](grid_sphere_lucas.md). At prize scale it would visit
\(2^{166096419}\) leaves.

[Tree, inverse, viewer and checks](grid_sphere_tree.py) · [Native calculation](grid_sphere_tree.cpp) ·
[Fast aggregate calculations](grid_sphere_sections.md) · [Information needed for a target](grid_sphere_moments.md) ·
[Exact parity exclusions](grid_sphere_order.md) · [Reflected pairs](grid_sphere_mirror.md) ·
[Three-block search and Lucas comparison](grid_sphere_rare.md) · [Full-order groups](grid_order_orbit.md)

The [paired grid](grid_cube_cross.md) also reads the other axis in
the same pass. Its column primes supplied 851 new exclusions.

## The two branches

Choose signed representatives \(u,y,z\) that are 1 modulo four.
Start with \((1,1,1)\). At every level take both choices \(s=\pm1\)
in
\[
             T_s(u,y,z)=(z,-y+2su,3y+2su).
\]
Each step multiplies \(4u^2+3y^2+z^2\) by four and preserves the
three residues. Thus at depth \(m\) the norm is \(2^{2m+3}\).
The last coordinate records one of the values in the grid. In
particular a leaf with \(z=1+2^r j\) contributes to the exact
parity request for that signed label.

Every normalized solution occurs exactly once. For depth zero this
follows from the three minimum squares. Given \((u',y',z')\) of
positive depth set
\[
 z=u',\qquad y=(z'-y')/4,\qquad su=(y'+y)/2.
\]
To see that this works, divide the norm equation by four after
substituting \(z'=y'+4y\). It gives
\(1+1+2y'y+4y^2=0\bmod 8\), using \(u',y'=1\bmod4\).
First \(y\) is odd, then \(y=1\bmod4\). The value \(su\) is odd
and exactly one sign produces \(u=1\bmod4\). The recovered state
has one quarter the norm. This proves the bijection by induction.

## Reading primes without other prime tests

The number at the chosen center is \(7\bmod24\). In any positive
representation \(x^2+3y^2=n\), \(y\) is odd and \(x=2u\) for an
odd \(u\), by reduction modulo eight. Signs give a unique normalized
state, including the sign of the outer square \(z^2\). Neither \(z\)
nor \(u\) can be a multiple of three because \(2^e=2\bmod3\).
By the [Eisenstein ideal count](grid_translate_family.md#reading-the-labels)
there are no leaves if any prime \(q=2\bmod3\) has odd valuation.
Otherwise the count is
\[
                 \frac12\prod_{\substack{p^a\parallel n\\p=1\bmod3}}(a+1).
\]
So count one forces \(n=p\,t^2\) for a single split prime \(p\)
and \(t\) supported only on primes \(q=2\bmod3\). Every such odd
\(q\mid t\) divides both \(u\) and \(y\), since \(-3\) is a nonsquare
modulo \(q\). Conversely, a common factor would provide a squared
factor of \(n\). Hence
\[
       \boxed{ n\text{ prime}\iff
          \text{one leaf at }|z|\text{ and }\gcd(u,y)=1. }
\]
The raw parity request just XORs the leaves. At \(e=29\) in the
viewer this left 1,591 hits. Requiring a single leaf removed 105
and checking the gcd removed the remaining 39 composite hits.

## Measurements

For \(e\le29\) the replay uses the actual viewer's numberAt and
smallFactor routines in both directions and counts each displayed
integer once. Separate FLINT primality and representation-count
checks cover the full range through \(e=31\) for the listed
exponents. Direct enumeration independently recovered the full
point sets at 15 and 21. At \(e=29\) the missing 61 centers have
\(z^2<32767\) and \(n>536838145\).

The following are median CPU microseconds per **whole curve** in
21 alternating rounds. They include tree traversal, internal tables
and the gcd checks for the exact version. All versions use the same
preallocated output format. The comparator tests eligible values
after trial primes through 97 with bases 2, 7, 61. Since
\(n=7\bmod8\), the strong test reduces to checking the half power
for either sign. The reported measurements exclude compilation, the
viewer and independent verification. The replay exhaustively compared
each output byte with the reference for these inputs.

| \(e\) | Centers | Leaves | Primes | Raw parity | Tree, exact | Individual tests |
|---:|---:|---:|---:|---:|---:|---:|
| 21 | 483 | 512 | 130 | 2.4 | 3.4 | 24.8 |
| 23 | 965 | 1,024 | 232 | 3 | 5 | 53.5 |
| 25 | 1,931 | 2,048 | 425 | 5 | 10 | 122 |
| 27 | 3,862 | 4,096 | 803 | 8 | 16 | 257 |
| 29 | 7,723 | 8,192 | 1,457 | 14 | 31 | 566 |
| 31 | 15,447 | 16,384 | 2,713 | 25 | 58 | 1,220 |

For \(z=1+2^r j\), \(j\) odd and \(3\nmid z\), the comparator uses
the single-chain Lucas certificate at every eligible label, with
the construction of each number included. The tree keeps counters
only for requested labels. Both methods independently classify the
entire sparse set. The existing decoder also receives the actual raw
parity answers computed from the tree.

| \(e\) | \(r,b\) | Eligible | Primes | Tree, exact | Lucas |
|---:|---:|---:|---:|---:|---:|
| 23 | 8, 3 | 8 | 3 | 3.35 | 1.75 |
| 25 | 9, 3 | 8 | 1 | 5.60 | 1.90 |
| 27 | 10, 3 | 8 | 2 | 8.65 | 1.80 |
| 29 | 10, 4 | 15 | 6 | 16.35 | 2.50 |
| 31 | 11, 4 | 15 | 1 | 30.50 | 2.55 |

## Why merging equal branches becomes expensive

For any depth-\(t\) word, let \(v=y/u,\ w=z/u\) in the 2-adic
integers. If two distinct words have exactly \(a\) final signs in
common, then
\[
                         v_2(v_1-v_2)=a+2 .
\]
Here the subscripts on \(v\) distinguish the two states, and
\(v_2(\cdot)\) on the left denotes the 2-adic valuation. Thus the
\(2^t\) slopes run through **every** residue 1 modulo four at
precision \(2^{t+2}\).

Indeed \(w^2+3v^2=2^{2t+3}/u^2-4\). At positive depth,
\(v,w\in1+4\mathbb Z_2\) have opposite residues modulo eight
by reducing this equation modulo 16. Hence \(vw=5\bmod8\).
At depth zero both equal one. The new slope
\(v'=(2s-v)/w\) therefore distinguishes opposite signs modulo eight
at every fixed depth. For the same sign, write \(\bar v,\bar w\)
for the second state and set \(D=v-\bar v\). Then
\[
 (v'-\bar v')w\bar w(w+\bar w)=
 D\left[-\bar w(w+\bar w)+3(2s-\bar v)(v+\bar v)\right]
 -(2s-\bar v)2^{2t+3}(u^{-2}-\bar u^{-2}).
\]
The bracket is 4 modulo eight, using \(w\bar w=v\bar v\bmod8\).
The last term is divisible by \(2^{2t+6}\). By induction the
valuation of \(D\) is at most \(t+1\), and \(w+\bar w\) has
valuation one. Each common sign raises the valuation by exactly one.

Even preserving **just the final coordinate modulo \(2^h\)** on
every subsequent sign sequence prevents merging any of the
\(2^{h-4}\) prefixes of length \(h-4\), provided at least two steps
remain. Fix all but the first two signs of the continuation.
The fixed tail produces a linear functional \(Au+By+Cz\) with
\(A\) even and \(B+C\) odd. The endpoint row \((0,0,1)\) has the
property and pulling back through a step gives
\((2s(B+C),-B+3C,A)\), which preserves it. The four possible
continuations therefore have outputs
\[
 (3A+B-3C)y+2s(A-B+3C)u+2t'(B+C)z,\qquad s,t'=\pm1 .
\]
Each parenthesized coefficient is odd. The four outputs determine
\(u,z\bmod2^{h-2}\) by differencing and then \(y\bmod2^{h-2}\)
by substitution. The slope identifies the entire prefix.

For the two initial queries \(h=r+2\), \(r=166096393\).
This gives \(2^{166096391}\) distinct prefix behaviors with 28
steps left. It rules out merging states that must preserve the
endpoint on every path. Computing a single parity after summing
paths can use other cancellations. The [moment calculation](grid_sphere_sections.md)
does so on coarse conditions.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_sphere_tree.py
~~~
