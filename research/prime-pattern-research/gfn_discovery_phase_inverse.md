# Global inverse correction count with nonuniform intermediate bounds

For the [parity square](gfn_discovery_phase_price.md#cost-and-boundary-assumptions),
one nonunit product per butterfly requires exactly **1,310,720
inverse unit corrections** per logical transform. The inherited
orientation and alternating corrections attain this count. Passing
different radii at every intermediate wire, even across register
runs, leaves **zero** inverse corrections available to save under
these contracts.

The [replay](gfn_discovery_phase_inverse.py) counts one length
\(2^{18}\) transform for one octet position in one field. There
are \(b=2^{17}\) joins at each of 18 levels. The mandatory prime
\(q=1,103,626,241\) sets the lower bound on a schedule shared by
the fields. The arithmetic price is \(3W+2F=W+2T\) for W products,
F unit corrections and \(T=W+F\) treated arms. Multiplying by
\(8\cdot11/32\) converts scalar counts to ideal warp units.
A fixed treatment at every site of a full layer packs exactly.

## Two endpoints

Use \(h=\lfloor q/2\rfloor\), \(L=2^{31}\), so \(4h\ge L\).
Each treated arm has envelope radius at least h. Each untreated
arm retains its incoming radius. Before either outgoing treatment,
the sum and difference at a join both get the sum of the two
incoming radii. Require that sum strictly below L. These rules
include the shifted sums in the [biased representation](gfn_skip_layers.md#forward-and-inverse)
when the two inputs are centered about \(q/2\).

At depth 17 the [terminal octets](gfn_half_fold_check.py)
supply the positive raw row and the corrected negative raw row.
Across the eight positions, the individual bounds on their sums
range from 1,716,871,683 to 1,770,330,202. Every one exceeds
\(L-h=1,595,670,528\), so even the smallest next partner forces
treatment. Each later sum is at least \(2h\) by induction.
At depth zero the [carry cap](gfn_discovery_parity_check.py)
is 826,942,377, strictly below \(2h\), again requiring treatment.
These are statements about the specified bounds on the arithmetic.

## Counting skips

Write \(s_i\) for the number of untreated outgoing arms at
depth i, in inverse execution order 17 down to 0. The endpoints
give \(s_{17}=s_0=0\). For every interior level each skipped
arm enters a distinct next join. Two such arms would reach
\(4h\). A single skipped arm makes the receiving join's radius
at least \(3h\). Both its outgoing arms must be treated because
even a partner of radius h would reach L. At the last join the
carry cap gives the same requirement.

With one product per gate there is at most one possible skip per
join. Consequently \(s_i+s_{i-1}\le b\). Pair the 16 interior
levels as (16,15), (14,13), through (2,1). They allow at most
\(8b=1,048,576\) skips. The proof allows any arm orientation.
It uses no uniform radius at depth 16 or any interior boundary.

The alternating schedule corrects depth 17 and all even depths,
including the carry output at zero. For the attaining schedule
the checker verifies the [opposite arm types](gfn_floor_masks.py)
after the first same-type boundary. At depth 16 it uses
\(q+2\max(q-K,2(K-q),\lceil q/4\rceil)\), \(K=2^{30}\),
then propagates the biased and skipped bounds through the
last quotient bins. The 6,688 pairing checks and all 64 eligible
fields pass.

| One product per gate | Scalar per transform | Warp units per square |
| --- | ---: | ---: |
| Products | 2,359,296 | 6,488,064 |
| Unit corrections | 1,310,720 | 3,604,480 |
| Treated arms | 3,670,016 | 10,092,544 |
| Arithmetic price | 9,699,328 | 26,673,152 |

## Arbitrary product counts

Let \(z_i\) count gates with zero nonunit arms at level i.
Each pair above satisfies
\(s_{2j}+s_{2j-1}\le b+z_{2j-1}\). Each skip beyond the
alternating count thus requires an available zero-product gate
on an odd depth.

Allowing both arms to be untreated gives a second, global bound.
For \(p=1,2\) available plain arms per gate, the count relaxation
has \(s_1\le b\) and
\[
 s_{i+1}+s_i/p\le b \qquad (1\le i<16).
\]
Equality throughout is optimal for this relaxation. Starting
with the inequality for \(s_{16}\), multiply successive
inequalities by \(d_0=1,\ d_{j+1}=1-d_j/p\), finishing with
the bound on \(s_1\). These nonnegative weights make every
coefficient one. Setting \(s_1=b,\ s_{i+1}=b-s_i/p\)
attains the weighted bound with integer counts.

For p = 2 the maximum is 1,427,228 skips, requiring at least
3,291,364 treatments. With the [product floor](gfn_discovery_phase_floor.md)
of 1,775,359 under fixed input scales, the inverse arithmetic
price is at least 8,358,087 per logical transform, or
22,984,739.25 ideal warp units per square. This limits the
possible gross inverse reduction to **13.828185%**. The two
floors may require different schedules. Actual phase constraints,
packing, root loads and the forward pass can reduce the available
saving. No elapsed-time savings are credited.

## Replay

Run `gfn_discovery_phase_inverse.py` from this directory using
the [low-priority offline Python environment](gfn_discovery_survival.md#reproduction-and-resources).
One replay used .67 CPU and .68 elapsed seconds with 73,433,088
bytes maximum resident memory. No GPU or cloud compute was used.
