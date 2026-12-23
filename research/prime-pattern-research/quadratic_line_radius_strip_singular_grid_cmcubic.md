# Computing all cyclic weights of a translated band together

## Protocol · 2026-12-19

Study the rational weights of [the translated spectral
bands](quadratic_line_radius_strip_singular_grid_cmrootcut.md).
For the specified odd length 332192845, test whether
the roots of \(1+(T^3+T)^n\) all lie in an extension of
degree at most 128. Check nearby larger lengths through
an increase of one million, keeping \(n=13\bmod24\)
so the height class at five and the length class at
three agree with the original. Compare with the
explicit alternate \((2^{30}-1)/3\) if necessary.
Reject a short common field if the order of two modulo
\(n\) already exceeds the limit. Distinguish the period
of the binary Frobenius operation from a period in
ordinary consecutive coefficients.

Use the sparse cubic relation \(T^3+T=U,\ U^n=1\).
Predict that all outer weights in one band can be read
from two triples of \(n\)-bit arrays, updated in one
linear pass per band, including the wrap at the cyclic
boundary. Test by comparison with the previous binary
sections on every address at small powers of two, with
lengths 5, 7 and 9 for development, then 11, 13 and 21.
Require exact agreement. Omit the wrap correction
as a negative control. Check the proposed period on
small rings and bound traffic for the actual low-zero
address pattern. Include the smallest bands and costs
of accessing the true root data before drawing any
conclusion about an affordable scalar. No target-size
powers or polynomial arrays, new labels, training,
GPU or cloud.

## One cubic state for the entire band

In fact one triple suffices. Assume \(n\ge5\) odd,
\(D=2^e>n\), \(0\le r<D\), and write the band size as
\(M=D/B\), with \(B=2,4,\ldots,D/2\). Include the
prefix as a second band at \(M=2\). Put
\[
 Q(T)=1+(T^3+T)^n,\qquad
 {\cal R}=\mathbb F_2[U]/(U^n+1),\qquad
 {\cal A}={\cal R}[T]/(T^3+T+U).
\]
Write \([1]_T\) for the constant coordinate in the
basis \(1,T,T^2\) over \({\cal R}\). Define
\[
 H=\lfloor r/M\rfloor,\quad g=\lfloor n/M\rfloor,\qquad
 C=T^{-H}\left(\frac{T}{1+T}\right)^B(1+T)^g\in{\cal A}.
\]
Both \(T\) and \(1+T\) are units since their product
with the indicated multiplicities is \(U=T(1+T)^2\).

For each \(0\le i<M\) let \(ni=tM+x,\ 0\le x<M\)
and set \(\delta=[x>r\bmod M]\). Let \(\sigma=1\)
for an ordinary band, zero for the prefix. For each
carry \(\epsilon=0,1\) use
\[
 s=\sigma+\epsilon+\left\lfloor
             (2x+(n\bmod M))/M\right\rfloor,\qquad
 E=2t+g+s,\qquad J=t+\delta+E.
\]
Then \(0\le s\le4\), and the weight (3) of the
translated-band formula is precisely
\[
 \boxed{\displaystyle
 R_n(E,H-t-\delta,B)
   =[U^{-t}][1]_T\, C T^\delta(1+T)^s
                    +[\,H\le J-3n\,].}                         \tag{1}
\]
The exponent of \(U\) is read modulo \(n\).
One may return zero immediately if \(E\ge B\).
Each of the ten output types uses boundedly many
cyclic neighbors of the three arrays, even at the
last two bands.

### Derivation and boundary term

Shift the requested coefficient to \([T^H]\) by using
the numerator \(P=T^{t+\delta}(1+T)^E\) over \(Q\)
in the cyclic ring \(T^B=1\). Since \(i<M\),
\[
 E=\left\lfloor\frac{(2i+1)n}{M}\right\rfloor
                 +\sigma+\epsilon\le 2n+1,\qquad
 t+\delta\le n,\qquad J\le3n+1.
\]
The polynomial quotient of \(P\) by \(Q\) is zero,
one, or \(T+1\) according as \(J<3n,\ J=3n\)
or \(J=3n+1\). In the last case \(E=2n+1\) is odd
and \(Q\) lacks the degree \(3n-1\) term. This gives
the bracket in (1), since \(B\ge2\).

At every root \(\alpha\) of \(Q\) one has
\(Q'(\alpha)=1/\alpha\). Thus all roots are simple
and the proper part is a sum of
\(\alpha P(\alpha)/(T+\alpha)\). The coefficient
of \(T^H\) in \((T+\alpha)^{-1}\bmod T^B+1\)
is \(\alpha^{B-1-H}/(1+\alpha)^B\) by the finite
geometric identity. Summing over each cubic fiber
\(\alpha^3+\alpha=u,\ u^n=1\), the resulting terms
are \(u^t C(\alpha)\alpha^\delta(1+\alpha)^s\).
The fiber trace on \(1,T,T^2\) is \(1,0,0\)
by the cubic coefficients and squaring. Summing
over all \(n\)-th roots of unity now extracts
\([U^{-t}]\) since \(n\) is odd. This proves (1).

### Passing to the next band

Start formally at \(B=1,\ H=g=0\) with
\[
 C=T/(1+T)=1+(T+T^2)/U .
\]
On halving \(M\), append the next binary digits \(h,f\)
of \(r,n\) respectively to \(H,g\). The update is
\[
             C\longmapsto C^2 T^{-h}(1+T)^f.                   \tag{2}
\]
For a triple \((a,b,c)\) squaring gives
\((a^2,Uc^2,b^2+c^2)\). Multiplication by \(T\)
gives \((Uc,a+c,b)\), and division by \(T\)
gives \((b+a/U,c,a/U)\). Keep exponents of \(U\)
in coordinates scaled by \(2^{-j}\bmod n\) after
\(j\) steps. Squaring then skips the physical
permutation, and a power of \(U\) becomes a circular
shift by its corresponding scaled exponent.
All operators in (2) reduce to XOR and shifts,
with at most a constant number of reads per bit.

## A degree-504 alternate height

Write \(m=\operatorname{ord}_n(2)\), \(F\) for
squaring. The least positive \(p\) for which \(F^p\)
fixes the entire algebra is the least common field
degree of all roots of \(Q\). It is a multiple of
\(m\) because \(U\) takes all \(n\)-th root values.
Also \(p\mid6m\), since \(G=F^m\) permutes the
three roots on each fiber. For any divisor \(v\)
of \(n\), the period measured with \(v\) divides
the full one by inclusion of roots. The small
divisors below already force equality with \(6m\)
by taking the lcm of their measured degrees with \(m\).

| Length \(n\) | Factors | \(m\) | Witness \(v\) | Degree at \(v\) | Exact \(p\) |
| ---: | --- | ---: | ---: | ---: | ---: |
| 332192845 | \(5,37,43,41759\) | 5261508 | 185 | 216 | 31569048 |
| 332981293 | \(43,1429,5419\) | 84 | 1429 | 504 | 504 |
| 357913941 | \(3,7,11,31,151,331\) | 30 | 331 | 180 | 180 |

To check a witness, square \(T\) until both \(U,T\)
return. At step \(j\), \(U\) has returned precisely
when \(2^{-j}=1\bmod v\). For \(T=bT+cT^2\)
at a return the pair must be \((1,0)\).
The replay uses the rotated update in (2).
The 41,667 lengths from 332192845 through an
increase of one million in steps of 24 contain just
one with \(m\le128\), namely 332981293. The search
first requires divisibility of the product of
\(2^j-1\) for \(29\le j\le128\), then checks the
order exactly on survivors. The protocol's degree
128 cutoff fails for all. The second row adds
788448 to \(n\), about 0.2374%, keeping the
congruences at five and three. The last row changes
the length class at three.

The periods here are for pure squaring stretches.
They imply an ordinary coefficient period dividing
\(2^p-1\) for a proper rational numerator, since
all poles are nonzero and simple. No ordinary
period of just \(p\) coefficients is assumed.

**Direct access to an individual band.** For
\(L=2^p-1\) reduce \(H-B\) and \(g-B\) modulo \(L\),
giving \(a,b\) respectively. Then
\(C=T^{-a}(1+T)^b\), since both units have
\(L\)-th power one. Starting with the unit triple,
run (2) on the \(p\) paired bits of \(a,b\) from
high to low. No intervening band outputs need to
be visited. At the alternate height the reductions
use 504-bit end-around sums of the address prefix,
with \(B=2^j\) replaced by \(2^{j\bmod504}\).

## Retaining only four of six blocks

Under the identification of the cubic algebra
over the splitting field with triples of values,
\(G\) acts by a permutation of order one, two or
three. Consequently its action is killed by
\[
        \operatorname{lcm}(X^2+1,X^3+1)=X^4+X^3+X+1.
\]
Equivalently, evaluate the corresponding sum
of four Frobenius iterates at each pole. The values
cancel fiber by fiber, proving the identity over
the original algebra. Rotations of \(U\) agree at
indices differing by \(m\). Thus during a pure
squaring run one needs only \(4m\) consecutive
rotated \(c_j\) arrays. For the rest use
\[
 c_{j+4m}=c_{j+3m}+c_{j+m}+c_j,\qquad
 b_j=c_{j+1}+c_j,\qquad a_j=a_0 .
\]
Use the period \(6m\) at the endpoint. The
remaining two blocks each use at most three cached
arrays per \(c_j\), by substituting the recursion
once in the last block. This also gives a direct
lookup for a specified coefficient with no need
to reconstruct whole intermediate vectors.

## Side costs for lag 22

Let \(K=(n-1)/2,\ e=K-24,\ W=1180672,\ d=K-W\),
as in [the TF39 plan](quadratic_line_radius_strip_singular_grid_cmdeep.md).
The signed root is one modulo \(2^{d-1}\), so its
exponent \(r\) is zero modulo \(2^{d-2}\).
For a conservative schedule take the first
\(W+7=1180679\) updates explicitly. At this point
\(M=2^{d-31}\), so every lower digit of \(r\)
is zero. While \(M\ge2^{29}>n\) the multiplier
digit of \(g\) is also zero. This leaves \(d-60\)
pure squarings and 28 final updates.
The memory figures store one bit per coefficient
and round up each array to whole bytes.

| \(n\) | Pure updates | Cache bytes, \(4m+1\) arrays | Passes with cache |
| ---: | ---: | ---: | ---: |
| 332192845 | 164915690 | 873917705171498 | 22226739 |
| 332981293 | 165309914 | 14026837094 | 1181043 |
| 357913941 | 177776238 | 5413448403 | 1180827 |

At the original height, streaming forward with just
the current and next triples avoids a cache of
874 TB. At the second height the packed cache needs
14.027 GB, with working buffers, runtime overhead
and the consumer additional. At nominal T4 peak
320 GB/s, charging one read and write of each
triple per scheduled pass gives 295 TB or **.010668
T4-days** at the second height. This is an ideal
bandwidth model. Kernel launch time, alignment,
extra memory transactions and generating the
address \(r\) are outside that figure.
Streaming even one full \(n\)-bit output vector for
every band at that height costs .25064 T4-day
one way at peak, or 1.0026 days for four. A consumer
using individual lookups has a different traffic bill.
The polynomial quotient in (1) is a local test.

If only one band is requested at the second height,
504 passes give a peak-bandwidth estimate of .3934
seconds after exponent reduction. If all low-zero
bands and the suffix are required, jump to the **last**
pure-run state, save it for the suffix and build the
cycle forward from there. Read earlier states by negative
offsets modulo 504. This also covers the 29 pure updates
included in the conservative prefix at lag 22.
The \(504+336+28=868\) passes give .6775 seconds
under the same traffic assumption. This skips
the prefix outputs. Charging every band uses the
longer schedule in the table. On that schedule reconstructing
the suffix state from the cache may need four additional
packed-array reads. These add less than .001 second at
peak, or fit within the 29 updates above.

The prior [nonzero-mask count](quadratic_line_radius_strip_singular_grid_cmrootcut.md)
still applies at the original height. The calculation
only supplies the outer weights. The [height and
address calculation](quadratic_line_radius_strip_singular_grid_cmlength.md)
prices the exponent preparation and proof separately.
The true inner coefficients and the contraction over
the exponentially many rows remain unpriced.

## Replay and controls

The first wrap control at width 64 for \(n=5\)
found no difference. The polynomial quotient
explains why the active terms at this width all
gave zero correction. Add a targeted check at
\(D=2M^2\) for the first power of two \(M>n\),
at \(r=0,M,2M\). Taking \(i=M-1\) realizes the
high numerator degrees. The final comparison
against the previous independent binary sections
matched **145,920** weights, including 116,736
at the three fresh lengths. Of these, 121,339
were forced zero by \(E\ge B\). The remaining
24,581 included 11,203 ones. Omitting the quotient
changed 18 boundary answers. Direct physical
squaring matched the reduced cache on 918 triples
at odd lengths 5 to 31. Direct access agreed at
56 bands beyond the initial period. Substituting
\(m\) for \(p\) caused 54 errors.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmcubic.py
~~~

The length scan, two witness pilots, initial control,
first replay and [direct-access replay](quadratic_line_radius_strip_singular_grid_cmcubic.py)
used .06, .01, .02, .10, .22 and .26 M4 CPU seconds.
Total **.67 CPU seconds**, .75 summed wall, peak RSS
20,561,920 bytes. No production powers, model
fitting, prime labels, GPU or cloud. Independent
polynomial squaring and long division reproduced
the three witness periods. A separate lcm filter
left 291 lengths before the order test and found
the same unique alternate. It also checked the
traffic and endpoint accounting. Cost .14 M4 CPU
seconds, .16 wall, peak RSS 16,056,320 bytes.
