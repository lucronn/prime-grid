# Folding the quadratic filter into both transforms

## Result · December 23, 2026

At length $2^{21}$, folding eight layers removes **9,098,240
modular multiplications and 9,175,040 ordinary wide products**
per square across the five filtered fields, relative to the
[resident filter](gfn_family_four_sign_stream.h). This count
charges the explicit scales left at both ends. The proposed
tables need up to 1,171,456 additional bytes per filtered
field under the layout below. The extra table traffic and
lane indexing need a matched implementation test. Both
transforms, all eleven fields and the carry remain in use.

## A scalar filter in each quarter

Use the [signed representation](gfn_family_four_sign_rotate.md).
Write $n=2^{21}$, $M=n/8$, $J^n=-1$,
$W=J^{n/4}-J^{3n/4}$, $S=\pm W$,
$\Delta=A+BS=(x+yS)^8$ and $\lambda=S-1$.
In a filtered field the desired image K satisfies

$$
(J-\Delta)K=J\lambda^k f^2.
$$

On each terminal $J^8=t$, $S=\pm(t^{M/4}-t^{3M/4})$
is a scalar. In bit-reversed order both $\delta=A+BS$ and
$u=\lambda^k$ are constant in each of four quarters.
This extends the [scalar preweight](gfn_discovery_rotated_carry.py)
to the two embedding values of a real quadratic radix.

For $\delta\ne0$ set $J=\delta X$. Feed the octet
$f_i\delta^i$ to the square with wrap $X^8=t/\delta^8$.
Let $c_0,\ldots,c_7$ be the resulting coefficients.
Obtain the coefficients of $k'(X)=K(\delta X)/u$ by

$$
k'_0=\frac{t}{t-\delta^8}\sum_{i=0}^7 c_i,\qquad
k'_{i+1}=k'_i-c_i\quad(0\le i<7).
$$

Indeed $(X-1)k'=Xc$ gives the seven differences and
the constant equation $(t/\delta^8)k'_7-k'_0=(t/\delta^8)c_7$.
Recover $K_i=u\delta^{-i}k'_i$. If $\delta=0$, use the
ordinary square with wrap t, omit the filter and apply
only u. The two embedding values can take different paths.
On the current grid $q\nmid H=s^2|a^2-2b^2|$ because both
s and the primitive norm are smaller than any filtered
prime q. Thus $\delta$ is nonzero there. A zero denominator
$t-\delta^8$ is a separate singular case excluded by the
[screened inverse condition](gfn_family_four_sign_rotate.md#rotation-and-inverse).

## Paying for only a fraction of the lane scales

Let $0\le d\le16$ and $L=n/(4\cdot2^d)$, a multiple of
eight. Keep the first two forward layers ordinary. In
each resulting quarter, multiply just its first L words
by $p_i=\delta^i$, where i is the offset modulo eight.
For each of the next d layers, consider a butterfly
$(a,b)\mapsto(a+wb,a-wb)$ on two halves of a group.
On the **first L offsets** of that half change w to
$wp_i$. The low input a already includes $p_i$ there.
Hence both output children have exactly their first L
words scaled. After d layers each child has length L.
All further forward splits preserve that scale, since
each pair of input positions agrees modulo eight.

Reverse this operation with $r_i=u\delta^{-i}$ in the
inverse. Start with ordinary inverse layers until each
child has length L. For the next d joins, both children
still need $r_i$ on their first L offsets. Fold it into
the existing difference twiddle there. Only the first
L sum positions still need the scale. At the quarter
boundary pay for those explicitly before the last two
ordinary joins and the usual normalization. This is the
[deferred inverse](gfn_family_four_sign_fold.md) with a
lane-dependent scale and an adjustable stopping depth.
The quarter boundaries and the first L offsets are fixed
by the schedule, independently of data.

## Accounting per square

The resident dot $C(\delta)$ takes seven wide products
after granting multiplication by one for free, seven
integer additions and one field reduction. The subsequent
correction and recurrence take eight modular multiplications
and eight modular additions. The new sum takes seven
integer additions, one field reduction, one modular
multiplication and seven modular subtractions. With
$q<1104000000$, the old dot is below $8q^2<2^{64}$ and
the new sum below $8q<2^{34}$. The terminal square uses
the same products and wrap count with a different constant.

Charge seven explicit forward and up to eight explicit
inverse scale products per octet in the first L words of
each quarter. Give the original unit scale zero cost.
The resulting reduction across five fields is
$5M(7-15/2^d)$ modular multiplications, $35M$ wide products
and $5M$ modular additions. The two product categories
have different execution costs.

| d | Explicit scale products per field | Changed twiddle table bytes per field | Modular products saved across five |
| ---: | ---: | ---: | ---: |
| 0 | 3,932,160 | 0 | −10,485,760 |
| 4 | 245,760 | 7,200 | 7,946,240 |
| 8 | 15,360 | 122,400 | 9,098,240 |
| 12 | 960 | 1,965,600 | 9,170,240 |
| 16 | 60 | 31,456,800 | 9,174,740 |

For each of $4(2^d-1)$ groups store up to 15 adjusted
twiddles, each a pair of 32-bit words. Add 480 bytes for
the four scale rows and $8M/2=1048576$ bytes for changed
wrap twiddles, sharing one per sibling pair $t,-t$.
The new correction factor replaces the previous division
factor. This grants no credit for retiring earlier scaled
tables. Setup includes computing two sets of lane powers,
the adjusted twiddles and wraps, and preparing the new
correction constants using the existing batch inverses.

At depth eight each adjusted constant is reused $L/8=256$
times within its group. Reading the changed tables once
per group costs 122,400 bytes per field. Reloading each
adjusted twiddle for every use could instead read
31,334,400 bytes per field before cache effects. Scale
rows, terminal roots and the usual data streams incur
additional accesses. A comparison needs to charge these
loads, indexing, any extra passes and setup. The counts
above imply no measured time or discovery-rate change.

## Reproduction

Use the [one-thread environment](gfn_family_four_flags.md#reproduction).

~~~sh
probe gfn_family_four_sign_preweight.py
~~~

The [exact replay](gfn_family_four_sign_preweight.py) checks
$(J-\Delta)K=J\lambda^k f^2$ by direct integer convolution
and signed shifts on every output. The tests cover the
five filtered primes, both signs and all eight host labels
at lengths 64 and 256, plus one field and both signs at
8,192 with depths 0, 4 and 8. All 486 cases and **141,312**
coefficients agreed. All 480 omitted forward, inverse or
wrap corrections failed. Ten additional tests with exactly
one zero embedding passed. The script computes constants
on demand to check the formulas. The timing covers that
check alone. One low-priority M4 thread used 1.31 CPU /
1.33 wall seconds with 79,806,464 bytes peak RSS.

The publication run reproduced all coefficient and
damage checks and the depth table in 1.40 CPU / 1.41
wall seconds.
