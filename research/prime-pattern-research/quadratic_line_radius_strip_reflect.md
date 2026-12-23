# Reflecting a cyclic prefix on one signed progression

## Protocol · 2026-12-18

Use the [single progression](quadratic_line_radius_strip.md)
and its [cyclic boundary values](quadratic_line_radius_strip_mask.md).
Test reflection at one endpoint, forcing the two endpoints
to be reflections, and two arrays starting at reflected
boundaries. Price the number of distinct absolute labels
and the boundary values through recovery.

* Check the exact reflection and prefix formulas over the
  field of 16 elements with an order-five tag. At periods
  11 and 13 use every symmetric binary input vanishing at
  the self-opposite position, all starts and all strides
  including zero. Try lengths 2 through 8. Compare the
  marginal and pair laws after forcing reflection.
* At periods 23, 33 and 69 use length four and a toy
  core \(|y|<Q-4\). Seek two on-support symmetric masks,
  each containing one opposite pair, with the same
  starting prefix but different requested words. Include
  a nonunit stride whose reflected orbit is disjoint.
  Check failure if the mirror location is ignored.
* At lengths 2, 4, 8 and 16 test every reflected mask
  through binary descent. Compare all cached boundaries
  with the direct half query and seek a nonzero half
  lost by reflection. Verify both production tag capacities.
  Test the pairwise-only optimum by exact exchangeable
  laws for 2 through 12 sites and the two production
  sample caps. No edits to other studies, new labels,
  production powers or accelerators. One small local thread.

## Reversing the signed arguments

Write \(Jx=-1-x\bmod Q\), so \(c(Jx)=c(x)\) for the
[signed coefficient](quadratic_line_radius_strip_mask.md).
The unique fixed residue \((Q-1)/2\) is empty. With step
\(b\), orbit length \(w=Q/(Q,b)\), and norm-one weight
\(\alpha\) of order \(r>1\), write
\[
 R(x)=\frac{\sum_{j=0}^{w-1}\alpha^j c(x+jb)}{1+\alpha^w},
 \qquad
 U_L(a)=\sum_{j=0}^{L-1}\alpha^j c(a+jb)
       =R(a)+\alpha^L R(a+Lb).
\]
Here \(L\) denotes the slot count in the query. The
[production modulus](quadratic_line_radius_strip.md) is
coprime to both tag orders. Write a bar for conjugation
over the half-degree subfield. Reindex the numerator by
\(j\mapsto w-1-j\) and use \(\bar\alpha=\alpha^{-1}\).
This gives
\[
                \boxed{R(Jx+b)=\alpha^{-1}\overline{R(x)}.}
\]
The extra step compensates for the asymmetric endpoints
of the geometric sum. The scalar \(\alpha^{-1}\) remains
necessary even at zero stride.

Two boundaries at offsets \(u,v\) match by this reflection
precisely when \(2a+1+(u+v-1)b=0\bmod Q\). For fixed
\(b\) and uniform \(a\) each offset sum has one such
start. Even inspecting every boundary \(0,\ldots,L\),
the probability of any match is at most \((2L+1)/Q\).
This includes adaptive choices of endpoints. For
\(L\le2^{22}\) and \(Q>2^{82292758}\) the bound is
below \(2^{-82292734}\).

## One prefix is ambiguous on symmetric binary inputs

For a fixed start and step, put \(d=r\lceil L/r\rceil\).
Suppose \(w>3L+r\). Let \(s\) solve
\[
                  2a+1+sb=0\bmod Q,\qquad 0\le s<w,
\]
if possible. If there is no solution the reflected orbit
is disjoint. Otherwise require \(s>d+L\). Consider two
binary masks, one marking just the opposite pair containing
\(a\), the other just the pair containing \(a+db\).
Assume both selected arguments are inside the prize core.

On disjoint orbits the two prefix numerators are \(1\)
and \(\alpha^d=1\). On a common orbit the two numerators
are \(1+\alpha^s\) and \(\alpha^d+\alpha^{s-d}\), again
equal. The guard places both mirror positions outside the
requested interval, and the core excludes the fixed point.
The actual answers on \([0,L)\) are **one and zero**.
The same obstruction applies to the last prefix after
reversing the interval. Its reflected starting residue
is \(Ja-(L-1)b\), still uniform for fixed \(b\).

For the production laws \(r\le2^{32}+1\). The
[orbit estimate](quadratic_line_radius_strip_mask.md)
charges less than \(2^{-758}\) for \(w\le2^{41146000}\).
For fixed step, at most \(d+L+1\) starts violate the
guard, and each of the two selected residues is uniform.
Thus the probability that the construction fails is at most
\[
 2^{-758}+(d+L+1)/Q+2(2^{-27}+2^{-100}).
\]
For a random tag use the largest allowed \(d\) in the
bound, or condition on the independently chosen tag.
Additional common marked pairs outside the four test
sites may be added to both masks without changing the
disagreement. This rules out a universal reconstruction
from the one boundary and the reflection and support laws.
The alternative masks are synthetic. Arithmetic identities
of the specific theta coefficients could give more information.

## Forcing the two boundaries to agree by reflection

Choose \(b\) uniformly and set \(2a+1=-(L-1)b\bmod Q\).
For \(0\le j<L\) this gives
\[
 2(a+jb)+1=(2j+1-L)b\bmod Q,\qquad
 c(a+jb)=c(a+(L-1-j)b).
\]
Every noncentral position is uniform, since its nonzero
multiplier has magnitude below \(2^{22}\). At odd \(L\)
the central position is empty. The row vector now has
only one random parameter. Two noncentral positions have
joint support of size \(Q\), and the number of distinct
absolute arguments is at most \(\lfloor L/2\rfloor\).
Except at zero step, every two positions of the first
half have different absolute arguments. This follows
from \(w>L\) and the reflection index \(L-1\).

The folded word is \(R(a)+\alpha^{L-1}\overline{R(a)}\).
With \(F\) the ordinary first-half word it is also
\[
                  U_L=F+\alpha^{L-1}\overline F .
\]
In fact the output lies in the line \(u=\alpha^{L-1}\bar u\)
over the half-degree subfield. The map has a kernel of
that same dimension, since \(\alpha^{L-1}\) has norm one
and hence is \(v/\bar v\) for some nonzero \(v\).
If the terminal answer itself is folded and must resolve
every empty, singleton or pair support on \(m\) distinct
addresses, counting codewords requires
\[
                  1+m+\binom m2\le2^{e/2}
\]
for field degree \(e\). This gives \(m\le361\) at
32 bits and \(m\le92681\) at 64 bits. The ordinary
half-widths 32,768 and 262,144 already exceed these limits.

### Cost through recovery

Use a full tree with \(d\ge1\) levels of binary descent
and equally sized terminal leaves. A nonzero folded total
forces \(F\ne0\), so the first left-child query selects
the left half. Every later boundary lies in \([0,L/2]\).
Two distinct such boundaries cannot be reflections, since
their offsets would have to sum to \(L\bmod w\) and
\(w>L\) at nonzero step. Thus the endpoint method
acquires one cyclic prefix for the total and one new
prefix at each step, \(1+d\) in all. Asking the useful
half directly takes two initial prefixes and \(d-1\)
new ones, exactly the same set. It can also detect a
nonzero \(F\) in the kernel of the folded total.
This count prices reuse by the stated reflection on
a full successful path. Shortened or padded trees may
have different paths.

Write \(W=2^{23}\) and let \(x\) be the marginal fraction
of signed sites giving core primes. If both arrays are
forced to reflect, the probability of seeing a core prime
is at most \(x\) times the total number of first-half
positions by a union bound. At \(x_0=.87/W\), within
the [modeled interval](quadratic_line_radius_strip.md),
even perfect acquisition gives these ceilings before any
further debits.

| Leaf width | Total leaves | First-half slots | Core-hit ceiling at \(x_0\) |
| ---: | ---: | ---: | ---: |
| 65,536 | 127 | 4,161,536 | .4316015625 |
| 65,536 | 105 | 3,440,640 | .3568359375 |
| 524,288 | 15 | 3,932,160 | .4078125 |
| 524,288 | 14 | 3,670,016 | .380625 |
| 4,194,304 | 2 | 4,194,304 | .435 |

Rounding \(x_0\) to the next attainable even number of
core residues costs at most \(2/Q\) per position. Thus
the assumed lower density and these supplies alone
cannot certify half odds. The true marginal is unknown.

## Sharing a boundary by extending in opposite directions

Keep \(a,b\) independent uniform. Use the same step and
weight for the second array and start it at \(Ja+b\).
Then its position \(j\) has bit \(c(a-(j+1)b)\). The
two arrays correspond to adjacent disjoint index intervals
on one longer progression and share a prefix by reflection.
Pairwise independence of the sampled residues follows when
all position differences in the combined array are units
modulo \(Q\). Beyond \(2^{22}\) combined positions this
may require enlarging the primorial in the modulus rule.
The two arrays no longer have independent random sources.

With \(T\) pairwise independent prime flags of marginal
\(x\le1/(T-1)\), \(T\ge2\), the **sharp lower bound using
only these moments** for a hit is
\[
                       Tx-\binom T2 x^2 .
\]
The indicator of a nonempty set dominates its size minus
its pair count. For equality assign probability \(x^2\)
to each two-site set, \(x-(T-1)x^2\) to each singleton,
and the remainder to the empty set. The remainder is
nonnegative by the minimum of the quadratic. Every
marginal is \(x\) and every prescribed pair has joint
probability \(x^2\). For a finite marked population with
that fraction, drawing each site independently within
its indicated class conditional on these flags even gives
pairwise uniform population samples.

At \(x_0=.87/W\) the expression increases through \(T=W\)
and there equals .49155004511475564 to displayed precision.
This countermodel uses pairwise information alone. The
actual progression satisfies higher-order relations, so
a stronger bound would need information such as counts
of prime configurations on those progressions. The
independence of the two original arrays provides an
additional condition absent in this shared-boundary law.

## Tiny replay

Run the [standalone control](quadratic_line_radius_strip_reflect.py)
with

    rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_reflect.py

The M4 used .09 CPU seconds, .11 elapsed seconds and
16,580,608 bytes peak RSS. All 14,688 prefix identities,
8,288 forced queries and 14 forced sampling laws agreed.
The one-prefix construction gave 3,880 ambiguous pairs
of masks, including 840 on disjoint reflected orbits.
Dropping the mirror guard broke 724 comparisons.
Every one of 208 nonzero folded paths visited the same
reduced boundaries as the direct half. There were 51
nonzero half words lost in the full word. The replay
also checked 33 small exchangeable laws, the capacity
inequalities and the production first moments.

These identities give no acquisition speedup and require
no fitting or new prediction data. A candidate would still
require the [deterministic proof and independent replay](quadratic_line_radius_pool_geometry.md).
