# Rotations, reflections and a shared Lambert section

## Protocol · 2026-12-19

Use cyclic and dihedral actions on ordered factorizations
into two, four and eight factors, allowing ones. Test the
parity reductions \(hk,\ hkb^2,\ hkb^2a^4\) with the
first endpoint one and the second three modulo four.
Compare with direct rotations and ordered convolution
on all \(N=7\bmod8\) through 512. Check all signed
shells \(K=3,\ldots,7\) then 8 through 11.
Include a control dropping the square factor, another
dropping the fourth power, and an orientation control
on norms with noncoprime coordinates.

Group the first endpoint and the squares by their
product. For a dyadic address, extract the common
progression of the second endpoint before varying
the center. Check each coefficient from the resulting
Lambert section against independent ordered counts.
Use complete small progressions with negative signed
coordinates, the five selector and the seven mask.
Check sharing of the low index bits separately for
the two center scalings. Estimate the cost of expanding
the resulting terms individually, and try to disprove
a short common period for the new ordinary series.
Reject exact identities at the first discrepancy.
No target-size powers or hardware extrapolation
from small checks.

## A dihedral reduction

Let \(n=7\bmod8\). A cyclic rotation acts freely on
ordered positive factorizations of length \(L=4,8\).
A shorter orbit would repeat the same block an even
number of times, making \(n\) a square. On the quotient
by rotations, pair each necklace with its reflection.
A surviving necklace has exactly one reflection axis
in any fixed placement, since two would give a rotation.
An axis through edges would pair every position and is
impossible. The two single vertices have opposite signs
modulo four. Start with the endpoint \(h=1\bmod4\).
This picks one representative, with the other endpoint
\(k=3\bmod4\).

At eight the word is \((h,a,b,c,k,c,b,a)\).
Interchanging \(a,c\) pairs the cases \(a\ne c\).
At four the word is \((h,b,k,b)\). At two, orient
the single pair by the same rule. This gives
\[
 \frac{\tau_L(n)}L\bmod2=
 \begin{cases}
 \#\{hk=n\}\bmod2 & L=2,\\
 \#\{hkb^2=n\}\bmod2 & L=4,\\
 \#\{hkb^2a^4=n\}\bmod2 & L=8 .
 \end{cases}
\]
In all three rows impose the endpoint classes above.
The proof allows every coincidence except \(h=k\).
It is independent of the [multiplicity calculation](quadratic_line_radius_strip_singular_grid_cmspineighttype.md).
Using \(h=1\bmod8\) would fail on general norms
with factors three or five modulo eight.

## Taking the address before choosing the center

Over \(\mathbb F_2\) put \(D=h,hb^2,hb^2a^4\) in
the respective rows. Let \(w_L(D)\) count these choices
modulo two when \(D=1\bmod4\), zero otherwise.
In particular \(w_2(D)=1\) throughout that class.
The corresponding series on indices seven modulo eight
is the restriction of
\[
              \sum_D w_L(D)\frac{q^{3D}}{1+q^{4D}}.
\]
For a power of two \(Q\ge8,\ 0<r<Q,\ r=7\bmod8\),
the section keeping \(n=Qj+r\) is
\[
 \boxed{\quad f_{Q,r,L}(t)=
  \sum_{D=1\bmod4}w_L(D)\frac{t^{(D k_D-r)/Q}}{1+t^D},
  \qquad k_D=rD^{-1}\bmod Q,\ 0<k_D<Q.\quad}                \tag{1}
\]
The least \(k_D\) is three modulo four and
\(0\le(D k_D-r)/Q<D\). Increasing it by \(Q\) gives
the exact next admissible endpoint.

For the [seven mask](quadratic_line_radius_strip_singular_grid_cmspinmaskseven.md)
take \(x=x_0+2^{m+2}i\) with \(|x_0|<2^{m+1}\).
Use \(Q=2^{m+3},\ r=-x_0^2\bmod Q\).
Here \(Q\mid2y^2\). The answer is
\[
 [t^{n(u)}] f_{Q,r,4}(t)\sum_i t^{x_0i+2^{m+1}i^2},
 \qquad n(u)=(2y^2-x_0^2-r)/Q ,
\]
with positions selected at five and unstruck at seven.
For fixed \(v\) and address the series is identical
for all \(u\). The unfiltered raw slot interval is
also identical. Only the requested index moves, by
\[
 n(u)-n(0)=2^{2d-m-2}\big((Cu)^2-2^{W+2}Cu\big).
\]
For \(m\le K+1,\ W=42000000\) this preserves at least
82,490,643 low bits. They can be extracted once if
a suitably cheap section algorithm is found.

For the [ordinary plan](quadratic_line_radius_strip_singular_grid_cmspinordinaryprice.md)
the same high address may depend on \(u\).
Instead put \(Q=2^d,\ r=Q-1\) for **every** slot.
The single common series \(f=f_{Q,Q-1,2}\) suffices
at all lags, all starts and all descendants:
\[
 \boxed{\quad [t^{2Y^2-1}]\, f(t)
         \sum_i t^{b_i+Q b_i^2/4} .\quad}                       \tag{2}
\]
This follows from \(x_i^2=1+Qb_i+Q^2b_i^2/4\).
The retained indices obey the five selector and all
preliminary primes through \(2^{20}\). The offset sum
depends on \(v\) and the address, while \(Y\) depends
on \(u\). The mask is independent of \(u\) because
the second coordinate is fixed modulo every struck
prime. Formula (2) is equivalent at the target to the
binary theta product with its original offset mask.

### Direct expansion and period obstruction

Every residual index of a retained term in (2) is
\((N_i+1)/Q-1\ge2^{H-d-25}\). This uses the integer
strict endpoint \(N_i>2^{H-25}\) and \(Q\mid N_i+1\).
All \(1\le D<2^{H-d-26},\ D=1\bmod4\), therefore start
inside the required prefix of (1). That alone gives
**\(2^{214490621}\)** progressions for a literal
expansion. At \(10^{15}\) visits per second even the
larger 7.783 T4-day allowance buys fewer than \(2^{70}\).

A simple lookup table with a period also fails on a
long initial segment, even after multiplication by the
offset sum. For any nonempty addressed subset, remove
its least monomial. Two different raw positions have
squared gap at least \(2T_0 x_0\) where \(T_0\) is
the original stride and \(0<x_0<T_0/4\) the original
center. This follows by subtracting the squares,
as in the [uniform spacing estimate](quadratic_line_radius_strip_singular_grid_cmspindiltheta.md).
Since \(T_0\ge2^{K-23},\ x_0\ge2^{d+3}\), the normalized
offset polynomial is one through degree \(2^{K-19}-1\)
after dividing the exponents by \(Q\). The product in
(2) thus begins with precisely those coefficients of \(f\).

Take \(g=K-19=166490627\) for the normalized product,
or \(g=H-d-2=214490647\) for \(f\) alone. The latter
prefix fits below the unshifted target.
Write \(f_j=\tau(Q(j+1)-1)/2\bmod2\). There is **no**
preperiod \(A\ge0\) and period \(T\ge1\) on the first
\(2^g\) coefficients satisfying
\[
                  A+T\le2^g-2^{g-10000000}.                    \tag{3}
\]
A period here requires equality of every pair at
distance \(T\) with both indices in \([A,2^g)\).

First choose three primes \(p=3\bmod4\) between
\(2^{40}\) and \(2^{1000000}\) not dividing \(T\).
An elementary supply estimate is given below. For each,
exactly one sign \(\sigma=\pm1\) makes \(-\sigma QT/7\)
a square modulo \(p\). Take two primes \(p_1,p_2\)
sharing a sign. Choose \(s\) by CRT with
\[
 \begin{gathered}
 7s^2=-1\bmod Q,\qquad s=1\bmod7,\qquad
 v_{p_i}(7s^2+\sigma QT)=1\quad(i=1,2).
 \end{gathered}
\]
The dyadic square exists since \(-1/7=1\bmod8\).
At the two odd primes take any nonlifting class above
the simple root. The step is \(7Qp_1^2p_2^2\).
Take the first such \(s\) above
\(\sqrt{(A+[\sigma<0]T+1)Q/7}\).
Then \(j=(7s^2+1)/Q-1\) and \(j+\sigma T\) both
lie in \([A,2^g)\). Indeed the upward rounding error
in the index is below \(2^{(g+d)/2+4000010}\),
smaller than the gap allowed in (3). This follows by
expanding the square with the CRT step as error.
Now \(f_j=1\) since \(7\nmid s\), whereas the other
label has two prime divisors of exponent one, giving
\(f_{j+\sigma T}=0\).

For the supply estimate write \(B_0=2^{40}, R_0=2^{20000}\),
\(X=2^{1000000},\ a=1+1/\log R_0,\ b=1+1/\log B_0\).
At \(t>1\) the Euler products give
\[
 D(t)=\log\frac{(1-2^{-t})\zeta(t)}{L(t,\chi_{-4})}
     =2\sum_{p=3\bmod4}\operatorname{atanh}(p^{-t}).
\]
The alternating series gives \(2/3<L<1\).
The integral bounds \(1/(t-1)\le\zeta(t)\le1+1/(t-1)\)
give \(D(a)-D(b)\ge\log(\log R_0/(3(1+\log B_0)))>5\).
The primes through \(B_0\) contribute at most
\[
 \tfrac94(b-a)\sum_{p\le B_0}\log(p)/p
       \le\tfrac94(1+\log4/\log B_0)<2.4
\]
by differentiating each term and using
\(\log(B_0!)\ge B_0\sum_{p\le B_0}\log(p)/p-\sum_{p\le B_0}\log p\)
with the dyadic binomial bound. The tail above \(X\)
is at most \((9/4)\log R_0\,e^{-50}<10^{-16}\)
by integration. The primes above \(B_0\) dividing \(T\)
and two more can contribute at most
\((9/4)(g+2)/B_0<.001\). This proves the required supply.

The obstruction concerns a finite prefix and a literal
period. Computing one distant coefficient could bypass
both this table and the progression expansion.

## Replay

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmspinrotlambert.py
~~~

The [replay](quadratic_line_radius_strip_singular_grid_cmspinrotlambert.py)
checked 12,150 ordered tuples, 1,783 rotation classes,
431 reflected classes and 28 paired off by the extra
swap. All 5,781 signed labels and 6,144 individual
section coefficients agreed. At 3,468 selected labels
the square and fourth-power omission controls changed
102 and two bits. At 2,544 general norm comparisons
the modulo-eight orientation failed 300 times.
There were 180 addressed comparisons, 88 odd, and
omitting seven changed 16. Across 96 checks of the
two coordinate scalings the larger modulus ceased
to work 32 times. A first CRT pilot forced two prime
divisors at a multiple of a proposed period in 1,152
tests. Independent review supplied the one-step version
and the prime estimate above. The final replay checked
1,152 one-step witnesses, 555 forward and 597 backward.
Both runs used **.78 M4 CPU seconds**, .80 summed
wall and peak RSS 24,690,688 bytes. No large powers,
accelerator or training.

## Two finite state consequences

Any fixed deterministic stream generator for the indicated
prefix needs more than \(2^g-2^{g-10000000}\) states.
Indeed the first repeated state forces a preperiod and
a period whose sum is the second state's index. In
particular a binary constant-coefficient recurrence with
fewer than \(g\) previous bits cannot suffice. This
argument counts the full state including any clock.
It does not prevent a short program using a counter.

A different bound applies when a **binary linear** method
processes the low and high index bits separately. The
matrix of \(f_{2^{17}b+c}\) over the prefix, with rows
indexed by \(b\) and columns by \(0\le c<2^{17}\),
has rank at least **65,537** over \(\mathbb F_2\).
It suffices to exhibit a unit triangular minor. Put
\(r_*=65536\). For each \(1\le i\le r_*\) choose two
fresh odd primes below \(2^{85}\), prime to \(7i\),
at which \(-7i\) is a square. Their existence is
checked below. As \(d\) is even, each prime admits
a simple root of \(7s^2+iQ\). Require divisibility
exactly once by taking a nonlifting class modulo its
square. Impose these conditions simultaneously with
\(s=1\bmod7\).

For each \(a=0,\ldots,r_*\) add the condition
\[
        7s_a^2=(a+1)Q-1\bmod 2^{17}Q .
\]
This is solvable by the odd-square criterion. A positive
CRT representative fits below \(2^{d+17+3+4\cdot85r_*}\).
Then \(j_a=(7s_a^2+1)/Q-1\) is \(a\bmod 2^{17}\),
and \(j_a+r_*<2^g\) for either prefix.
Take \(b_a=\lfloor j_a/2^{17}\rfloor\).
The diagonal indexed by \(a\) is one. At every column
\(a<c\le r_*\) the two primes for \(i=c-a\) give
a zero. This proves the rank claim, including for
the normalized masked product. In particular any
factorization into a sum of products of a high-index
and a low-index bit function needs at least that
many products.

To supply the primes, set \(X_0=2^{32}, B_1=2^{20}\)
and consider \(\prod_{n=1}^{X_0}(1+28i n^2)\).
Every prime divisor satisfies the conditions, including
the square condition by multiplying \(28i n^2=-1\)
by \(-7i\). If there are at most \(2r_*\) primes,
the factorial bound used above and monotonicity give
\[
 \sum_p\frac{\log p}{p-1}
 \le\log B_1+\log4+2+\frac{2r_*\log B_1}{B_1-1}<19.1 .
\]
Here the correction through \(B_1\) uses
\(\sum_{m\ge2}\log(m)/(m(m-1))
 =\sum_{n\ge1}\log(1+1/n)/n<2\) by summation by parts.
Every prime power has at most two root classes. Summing
their lengths and rounding costs bounds the log product
by \(2X_0\cdot19.1+4r_*\cdot85\log2<39X_0\).
Yet \(2\log(X_0!)>42X_0\) by integration. So each
shift has more than \(2r_*\) choices, enough to keep
every prime distinct.

Independent review supplied the minor construction. The
additional replay checked triangular orders five and
nine by certifying the indicated local exponents and
verified the size bounds numerically. It used **.04 M4
CPU seconds**, .05 wall, peak RSS 19,005,440 bytes.
Total for all three runs **.82 M4 CPU seconds**, .85
summed wall. This rank does not price arbitrary methods
for evaluating the one requested coefficient.
