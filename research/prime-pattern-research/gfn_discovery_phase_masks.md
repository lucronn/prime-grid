# Optimal product masks on fixed-ended natural butterflies

## Sharp bound with at most one double

Use the [natural binary network](gfn_skip_twiddle_cut.md) with
\(D\) layers starting at depth \(d\), \(N=2^D\) inputs and fixed
unit scales at both boundaries. A **double** is a butterfly with
two paid arm products. A **zero** has neither. Signs are free,
internal scales are arbitrary nonzero field elements and each
paid edge costs one product. Reverse the edge order and invert
the multipliers to obtain the same count for the inverse map.

Put \(H=2^{\max(0,\lfloor(D-2-d)/2\rfloor)}\).
The minimum product count with at most one double is exactly

\[
                 D2^{D-1}+1-H .
\]

More generally, with \(k\) doubles the reduction from the
ordinary \(D2^{D-1}\) is at most \(k(H-1)+\binom{k}{2}\).
When \(H=1,\ D\ge4\), two doubles therefore save at most
one product. The four-layer construction below reaches this
limit in the tested depth range by rescaling a single
length-16 component and leaving the other phases zero.

| Layers | Start | Ordinary | Minimum with at most one double |
| ---: | ---: | ---: | ---: |
| 4 | 0 | 32 | 31 |
| 4 | 1 through 14 | 32 | 32 |
| 9 | 0 | 2,304 | 2,297 |
| 9 | 9 | 2,304 | 2,304 |
| 18 | 0 | 2,359,296 | 2,359,041 |

### Counting zero sites

Write \(M=2^{D+d}\) and take a primitive \(2M\)-th root.
Use additive phases modulo signs, identifying the root subgroup
with integers modulo M. Put \(c=2^{d+1}\).
At local layer \(\ell\), the stride is \(s=2^{D-1-\ell}\),
the frequency prefix is \(0\le f<2^\ell\) in low-bit-first
branch order, and the right-arm root exponent is \(s(1+cf)\).
Each free arm copies the source phase minus its root exponent,
with zero exponent for the left arm.

Trace either incoming edge of a zero site backward through free
edges until reaching an input or a double. Call that vertex its
origin. A path from an origin of offset v and phase z to a site
of offset \(b<s\) must give phase

\[
                    z-(v-b)(1+cf).
\]

Each step consumes the next high offset bit. Replacing its
shorter frequency prefix by f changes the phase by a multiple
of M. The path between two fixed vertices, if one exists, is
unique because the consumed offset and branch bits prescribe it.

Two incoming free paths cannot have the same origin. They also
cannot come from two distinct inputs, since \(1+cf\) is odd
and the inputs have phase zero at distinct indices below M.
Thus every zero can be assigned either to one double and an
input, or to two different doubles.

For the second case the two origin offsets differ in the bit
of weight s and agree below it. Their difference has valuation
\(D-1-\ell\), fixing the layer. Equating the two path phases
then determines f uniquely modulo \(2^\ell\). The common
suffix determines b. This gives at most one site per unordered
pair, even when both phases are outside the root subgroup.

For a double at layer t, offset v, phase z, and input i,
the equality becomes

\[
               z=(v-i)(1+cf)\pmod M .
\]

In particular z lies in the root subgroup, and its valuation
\(D-1-\ell\) forces every such meeting into the same layer.
For \(\ell=D-1\) the imposed output phase forces \(i=0\),
so again there is at most one meeting.

Otherwise compare two meetings of the same double. Their
prefixes f and \(f'\) are distinct since their offsets coincide.
Put \(r=\nu_2(f-f')\ge t\). Subtraction gives

\[
                  \nu_2(i-i')=D+d+r-\ell .
\]

The right side is below \(D+d\), so this valuation is exact.
If it were at least \(D-1-r\), the two input paths would
meet at layer r. They have the same first r frequency bits
and would have equal suffixes at that cut. Two distinct
inputs cannot both reach one vertex on free paths. Consequently
\(\ell\ge d+2r+2\). The prefixes must differ within the low
\(\lfloor(\ell-d)/2\rfloor\) bits and already agree in the
low t bits. There are at most
\(2^{\max(0,\lfloor(\ell-d)/2\rfloor-t)}\le H\) meetings.

Each double costs one extra product, each zero saves one.
Summing the two kinds of meetings proves the claimed bound.

### Matching construction

For \(H=1\) use the ordinary network. Otherwise inject phase
2 at layer zero, offset 3. This costs two products. Use
\(\ell=D-2\) and for \(0\le m<H\) choose

\[
 i_m=1+2^{d+2}m,\qquad
 f_m=m(1-2^{d+1}m)^{-1}\pmod {2^\ell}.
\]

The indices lie below N. Route input \(i_m\) along free edges
to prefix \(f_m\) by matching its incoming arm at each earlier
layer. For two indices put \(r=\nu_2(m-m')\), which also equals
\(\nu_2(f_m-f_{m'})\). The input difference has valuation
\(d+2+r<D-1-r\) because \(r<\log_2 H\).
Their offsets stay distinct until their prefixes separate.
The injection uses offset 3 modulo four and these input paths
use offset 1 modulo four, so they too stay disjoint until
layer \(\ell\).

Elsewhere inherit the left phase. This propagates the injection
to all the required prefixes. At layer \(\ell\) the two arms
at offset 1 agree since
\((3-i_m)(1+cf_m)=2\bmod M\). Each supplies one zero.
All changed paths have odd offset, so the last layer inherits
zero from every left arm as required. This attains the bound.

## Complete four-layer enumeration

The [mask checker](gfn_discovery_phase_masks.py) uses the
[eight constraints per parity](gfn_skip_twiddle_cut.md#lower-bound-for-this-network).
The finite restriction captures **every** optimum. Join the
vertices of every free edge, including fixed boundary vertices.
An unanchored component can be translated to satisfy one
incident paid edge, preserving every free edge. This would
strictly improve the solution. Thus each internal scale at
optimum is determined by a free path from a boundary. In the
reduced four-cycle one can choose a simple path involving
at most three variable-to-variable equalities. This also proves
that a complete optimal mask determines the phases modulo signs.

Keep all minimizing pairs of opposite cycle vertices, all ties
on the two connecting paths, and every mode at each eliminated
vertex. The checker replays each resulting phase assignment
on the split graph and checks distinctness of the masks.
Full-domain replays at \(M=16,32\) give identical dictionaries.

| Start | Even masks | Odd masks | Ordered masks | Distinct layer profiles |
| ---: | ---: | ---: | ---: | ---: |
| 0 | 768 | 8,192 | 6,291,456 | 122 |
| 1 through 14 | 768 | 4,096 | 3,145,728 | 56 |

Even masks are identical at all these depths. The positive
depths have identical odd masks, a strict subset of those
at depth zero. All even final arms are free. Every optimum
has at least one zero at the third layer, counting from one.

The table lists **all** profiles using at most two doubles.
Vectors follow forward layer order. At each layer the number
of single-product sites is eight minus its doubles and zeros.

| Doubles | Zeros | Masks at d = 0 | Masks at each d = 1 through 14 |
| --- | --- | ---: | ---: |
| 1000 | 0020 | 16,384 | 0 |
| 1010 | 0021 | 32,768 | 0 |
| 1100 | 0030 | 32,768 | 0 |
| 2000 | 0012 | 16,384 | 16,384 |
| 2000 | 0030 | 32,768 | 0 |
| 2000 | 0120 | 49,152 | 0 |

To obtain every profile, encode the six counts
\((D_0,D_1,D_2,Z_1,Z_2,Z_3)\) as six digits. Always
\(D_3=Z_0=0\). Add one following even row and one odd
term coordinatewise. Multiply their multiplicities and sum
over any coinciding results. The last zero count belongs
to the odd term because the even final arms are free.

~~~text
even profile and multiplicity in units of 16
000000 2     010010 4     020020 2     100010 4
100100 4     110020 4     110110 6     120120 2
200020 1     200110 6     200200 2     210120 5
210210 2     300120 1     300210 2     310220 1
~~~

* All starts have odd terms \((2+i,0,j,i,1,2+j)\) with
  \(0\le i\le2,\ 0\le j\le1\), multiplicity \(512\binom2i\).
* Start zero also has \((1+i,0,j,i,2,j)\) with
  \(0\le i\le1,\ 0\le j\le2\), multiplicity \(512\binom2j\).

### Use in a lane check

Call the following from the project directory.

~~~python
from gfn_discovery_phase_masks import histogram, optimum_masks

even, odd = [optimum_masks(16 << start, p) for p in (0, 1)]
counts = histogram(even, odd)
~~~

Each dictionary key is a pair of 32-bit words for the left
and right arms. A set bit at \(8\ell+j\) indicates a product
at site j of layer \(\ell\). OR one even key with any odd key
arm by arm. Each value stores three phase rows at pair indices
\(p,p+2,p+4,p+6\). Interleave them and append a zero row.

As a local [lane permutation](gfn_discovery_phase_lanes.md)
check, take two lanes differing only by an XOR of 4 on the
first eight site indices. Allow independent phases in each
lane. A common ordered product mask must occur both directly
and after that permutation. At depth zero 393,216 ordered
masks qualify and require at least two doubles. At positive
depths 131,072 qualify and require at least four. If each
site may exchange arms freely, intersect the per-site counts
instead. There are then 62,400 and 43,680 common count masks,
with minima of one and two doubles respectively. This local
test omits signed envelopes, folds and all other permutations.

### Checks and cost

The single-double construction passed sparse edge replays for
all 171 pairs \(D\ge1,\ d\ge0,\ D+d\le18\). Unvisited sites
have zero scales at both parents and inherit zero, so each
costs one. Direct field evaluations at lengths 16 and 512
with \(d=0\) reproduced every value of a dense polynomial at
the odd roots and independently counted 31 and 2,297 products.
The final M4 run used 1.38 CPU / 1.40 wall seconds and peak
43,892,736 bytes. Exploratory checks were separate. No GPU or
cloud use. Timing credit for the prime search is zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 /opt/homebrew/bin/python3 -B -u gfn_discovery_phase_masks.py
~~~
