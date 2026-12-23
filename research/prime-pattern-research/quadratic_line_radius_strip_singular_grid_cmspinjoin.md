# Fixed short labels determine a quadratic count for the symmetric join

## Protocol · 2026-12-19

Use an even palindrome of length \(p\) and a minus-centered
odd palindrome of length \(q\) in the
[symmetric join](quadratic_line_radius_strip_singular_grid_cmgram.md).
Predict that both normalized spin elements have the
same signed norm-coordinate conditions. For prescribed
short labels and one exact joined trace, predict that
counting a single ideal divisor in \(\mathbb Z[\sqrt{-5}]\)
recovers the multiplicity. For a nonzero cross product
predict a parity test by one integer square and the
square status of a gcd, even for raw inputs whose short
labels have not been checked. Test the zero cross
product separately, including noncoprime lengths.

Use all \(p=2,4,6\) and \(q=1,3,5\), then fresh pairs
\((8,5),(6,9),(10,7),(8,9),(10,9),(10,11)\).
Compare all signed short triples and exact joined trace
histograms to direct products of the three-dimensional
integer matrices. Include every raw label pair, scanning
the nonnegative cross-coordinate range and rejecting
nonsquares before counting. Compare actual group positions
at depth \(\min(p,q,5)\) where at least two. Check every
even address with independent cone walks. Omit the gcd
test, double the commuting count and reverse the relative
sign as controls. Reject a stated identity on its first
discrepancy. Price the cost of supplying the labels and
aggregating a single requested address. No large powers,
prime labels, training, GPU or cloud.

## The exact multiplicity

Let \(p\ge2\) be even, \(q\ge1\) odd, \(n=p+q\).
Use the adjusted labels of the [cone](quadratic_line_radius_strip_singular_grid_cmcycle.md),
so a word of length \(l\) has label equal to its
three-dimensional trace plus \(2^l\). Consider ordered
pairs of palindromes of these two lengths, requiring
the odd center to be minus. The two short labels
are squares \(t^2,s^2\); choose \(t,s=1\bmod4\),
allowing negative signs. Put
\[
      D_1=2^{p+2}-t^2>0,\qquad D_2=2^{q+2}-s^2>0 .
\]
For an exact joined label \(z^2\), take \(z=1\bmod4\)
if \(q>1\) and \(z=-1\bmod4\) if \(q=1\). Here
\(z\) is a signed integer trace. Define
\[
 m=ts-2z,\quad N=2^{n+2}-z^2,\qquad
                      D_1D_2-m^2=80c^2 .                       \tag{1}
\]
Unless (1) holds for a nonnegative integer \(c\),
the count is zero. Otherwise set
\[
 G=\gcd(D_1,D_2,m,4c),\qquad \chi(d)=\left(\frac{-20}{d}\right).
\]
The number of pairs with these three exact labels is
\[
 \boxed{\displaystyle
    \frac{1}{1+[c=0]}\sum_{d\mid G}\chi(d).}                    \tag{2}
\]
In particular at \(c>0\) the parity is exactly
**one if \(G\) is a square and zero otherwise**.
The test applies to the full raw ranges above, even
without first checking whether the short words exist.
It requires two integer square tests and one gcd
after forming (1). For coprime \(p,q\) the only
contributing pair at \(c=0\) consists of two
all-minus words.

Another form of (1) is
\[
    2^q t^2-zts+2^p s^2+20c^2=N,\qquad G\mid N.               \tag{3}
\]
The binary form on \(t,s\) has discriminant \(-N\).
For the divisibility reduce \(t^2,s^2,ts\) modulo
the odd integer \(G\) using its first three inputs.
At a fixed \(z\), completing the square gives
\[
  (2^{q+1}t-zs)^2+20\cdot2^{q+2}c^2=N(2^{q+2}-s^2).
\]
The symmetric identity exchanges \(p,q\) and \(t,s\).
Thus positive \(N\) and (3) already force both short
ranges since the odd squares cannot equal those powers
of two.

## The common signed lattice

Use the [quaternion order and letter peeling](quadratic_line_radius_strip_singular_grid_cmderivative.md).
Write the spin letters as \(e,f\), of norm \(2,10\)
and trace \(-1,-5\). In particular
\[
 e^2=-e-2,\qquad f^2=-5f-10,\qquad ef+fe=-5e-f .
\]
Reversal is the anti-involution fixing \(e,f\),
since these relations are stable under reversal.
The rational basis is \(1,e,f,ef\), so its fixed
space has basis \(1,e,f\). Put
\[
 I=2e+1,\quad J=2f+5,\quad
 U=(I-J)/4,\qquad V=(5I+3J)/4 .
\]
Then \(U^2=-2,\ V^2=-10,\ UV=-VU\), by the
displayed products. Both short palindromes have
an even number of \(f\)'s. Divide out one five per
pair and choose the overall sign giving trace
\(\tau=1\bmod4\). At length \(l\ge1\) the elements
obtained this way are exactly, once each,
\[
 \boxed{\displaystyle
       P=\frac{2\tau+aU+bV}{4},\quad
       a^2+5b^2=2(2^{l+2}-\tau^2),\qquad
       \tau\equiv a\equiv1,\quad b\equiv-1\pmod4 .}           \tag{4}
\]

To verify integrality in both directions, let
\(\zeta\) be a primitive cube root of unity,
\(\rho=1+2\zeta,\ \pi^2=-5,\ \pi\zeta=\bar\zeta\pi\).
The coefficients of \(\pi\) in \(e,f\) are
\(\zeta/\rho,\bar\zeta/\rho\) respectively. Thus
every fixed element of the maximal order has the
form \(\alpha+\beta e+\gamma f\) with integer
\(\beta,\gamma\), since \(\zeta,\bar\zeta\) form
an integral basis. Then \(\alpha\) is integral too.
The change of variables gives
\[
 \begin{aligned}
 \tau&=2\alpha-\beta-5\gamma,&a&=3\beta-5\gamma,&b&=\beta+\gamma,\\
 \alpha&=(2\tau-a+5b)/4,&\beta&=(a+5b)/8,&\gamma&=(3b-a)/8 .
 \end{aligned}                                                \tag{5}
\]
For odd trace and even norm the kernel modulo two
is the line \(\mathbb F_2\) in \(\mathbb F_4\)
precisely when \(\alpha\) is even: both letters
annihilate one. Every normalized word has this
kernel. Hence \(\tau\equiv a\equiv-b\bmod4\) by
(5). The norm of \(P\) gives (4). Conversely (4)
modulo sixteen requires one of \(a^2,b^2\) to be
nine and the other one. With the displayed signs
this says
\[
              (a,b)=(1,3)\text{ or }(5,7)\bmod8 .            \tag{6}
\]
So (5) has integral entries and \(\alpha\) is even.

There is one more condition in reversing the peeling:
the final unit up to sign can be \(1\) or \(\pi\).
Let \(\mathcal B\) be the integral span of \(1,e,f,ef\),
a ring by the multiplication rules. Here
\[
 \pi=(5e+ef)/2\notin\mathcal B,\qquad
 e\pi=-\pi-5-f,\qquad f\pi=5+5e-5\pi .
\]
Multiplication on the left by either letter preserves
the nonzero coset \(\pi+\mathcal B\) since \(2\pi\)
belongs to the ring. A word ending with an extra
\(\pi\) therefore cannot belong to \(\mathcal B\),
even after normalization by a power of five. Formula
(5) puts \(P\) in this ring, so the terminal choice
must be \(1\). The unique peeling yields a word with
an even number of \(f\)'s; changing the overall sign
does not affect its letters. Reversal fixes the
element, so uniqueness makes the word a palindrome.
At odd length its center must be minus. This proves
the bijection in (4).

## Dot product and cross product

Use \((t,a_1,b_1)\) and \((s,a_2,b_2)\) in (4).
Taking the trace of the product gives
\[
     4z=2ts-a_1a_2-5b_1b_2,\qquad
     2m=a_1a_2+5b_1b_2,\qquad
     8c=|a_1b_2-b_1a_2| .                                    \tag{7}
\]
The spin identity shows that \(z^2\) is exactly the
adjusted label of the concatenation. Equation (6)
implies \(m=3\bmod4\) and integrality of \(c\).
The norm of the dot and cross product gives (1).
Since \(m^2=(ts)^2+8[q=1]\bmod16\), writing
\(m=-ts+4r\) gives \(r=[q=1]\bmod2\).
This proves the claimed sign of \(z\) including the
short boundary \(q=1\).

At \(c=0\) the two pure quaternion parts are parallel,
so the elements commute. Their concatenations have
the same spin element and the same normalization.
Unique peeling implies the words commute. Two nonempty
commuting words are powers of a common word, as follows
by cancelling the shorter prefix repeatedly. When the
lengths are coprime this word is a single sign, which
must be minus. The exceptional label can be computed
from the traces \(r_0=2,r_1=-1,r_{k+2}=-r_{k+1}-2r_k\)
by taking the squares at \(p,q,n\).

## Counting the orientations by ideals

In \(R=\mathbb Z[\theta],\ \theta^2=-5\), the class
group has order two, the units are the two signs and
the ramified prime \(P_2\) over two is nonprincipal.
Every ideal of norm \(D_i=7\bmod8\) is nonprincipal
since any odd norm of an element is one modulo four.
These facts also give the [single-label count](quadratic_line_radius_strip_singular_grid_cmappell.md).

Let \(\alpha_0=m+4c\theta\), of norm \(D_1D_2\).
Choose an ideal divisor \(\mathfrak a\) of
\((\alpha_0)\) of norm \(D_1\) and put
\(\mathfrak b=(\alpha_0)/\mathfrak a\).
Both \(P_2\bar{\mathfrak a}\) and \(P_2\mathfrak b\)
are principal. Choose their respective generators
\(A=a_1+b_1\theta,\ B=a_2+b_2\theta\) with
\(a_i=1\bmod4\). The two coordinates are odd
by the norm \(2D_i=14\bmod16\). Now
\[
                     \bar A B=\pm2\alpha_0 .
\]
The imaginary coefficient is divisible by eight, so
\(b_1=b_2\bmod4\). Simultaneous conjugation if needed
puts both \(b_i\) at minus one modulo four. Then
(6) shows the real coefficient is six modulo eight,
forcing the positive sign since \(m=3\bmod4\).
Consequently for \(c>0\) each divisor gives one
permitted pair, with either sign of the cross product.
Conversely the sign of the cross product specifies
whether to conjugate both generators back before
recovering the divisor. At \(c=0\) both choices
recover the same normalized pair and the distinct
divisors are conjugate. They are distinct because
conjugation reverses the odd \(b_i\) residue while
preserving the chosen \(a_i\) sign. This gives the
division by two in (2).

At a split rational prime \(\ell\), let \(r,s'\)
be the two ideal valuations of \(\alpha_0\) and
\(e_i=v_\ell(D_i)\). A divisor of the required norm
has first exponent in
\([\max(0,e_1-s'),\min(e_1,r)]\). Since
\(r+s'=e_1+e_2\), its number of choices is
\[
   1+\min(e_1,e_2,r,s')=1+v_\ell(G).
\]
Here \(\min(r,s')\) is the divisibility of both
integer coordinates of \(\alpha_0\). At an inert
prime \(e_1+e_2=2\min(v_\ell(m),v_\ell(4c))\).
Hence \(v_\ell(G)=\min(e_1,e_2)\), sharing their
common parity. The local count is one for even
valuation and zero otherwise. The ramified prime
five gives one choice, and \(5\nmid D_2\) because
\(q\) is odd. The norms are odd throughout.
Multiplying the local counts gives the divisor sum
in (2). In particular \(\gcd(G,10)=1\), so modulo
two every divisor contributes one. Pairing complementary
divisors proves the square criterion, including the
failure of raw labels at inert primes.

## From an address to the aggregate

At depth \(h\) let \(D=2^{h+1}\). An even group
address \(r\) selects the integer traces with
\[
    z^2=5^r+2^{n+1}+4^n/5^r\bmod 4D,\qquad
                                 |z|<2^{n/2+1}.
\]
The chosen sign of \(z\bmod4\) fixes a single
residue modulo \(2D\), since the sum of any two
such roots has valuation one. For each \(z\), sum
(2) over signed short labels. At \(p,q\ge h\)
this recovers the compatible cyclic-position count
in the [symmetric kernel](quadratic_line_radius_strip_singular_grid_cmgram.md)
when both exact short labels are fixed. To condition
on short group addresses instead, include every lift
of each short adjusted label using the same equation
with its own length. The counts above use all
palindromes, including repeats at a common position;
binary cancellation can be taken at the end.

As a check on what the sum prices, writing the words
as \(A A^*, B e B^*\), cyclic rotation of their
concatenation gives \(A^* B e B^* A\).
This is a bijection to all length-\(n\) minus-centered
palindromes. Thus the aggregate at an exact joined
trace is also the number of positive solutions of
\(a^2+5b^2=2N\) by (4). Equation (2) resolves the
two short labels within that aggregate.

For specified \(t,s,z\), all integer operands have
\(O(n)\) bits. The parity check at positive cross
uses a constant number of products, a gcd and integer
square roots, bounded by \(O(M(n)\log n)\) bit
operations with fast multiplication cost \(M(n)\).
Exact multiplicity also needs the character divisor
sum. The replay uses \(O(\sqrt G)\) trial divisors.
At [lag 22](quadratic_line_radius_strip_singular_grid_cmlength.md),
\(p=166490646,\ q=166490647,\ h=166490621\).
These lengths are coprime, so the zero-cross exception
has just one possible pair. The raw positive odd
square roots on the first side number \(2^{83245323}\);
the second side has more. Even at one exact \(z\),
the explicit rectangular scan therefore visits over
**\(2^{166490646}\)** pairs. This method has no
priced production gain. A next test is to sum the
gcd condition on the discriminant-\(-N\) form (3)
over a prescribed address without listing short labels.

## Replay

The [checks](quadratic_line_radius_strip_singular_grid_cmspinjoin.py)
used the rational spin recurrence for the short
triples, actual three-dimensional matrix products
for both short and long labels, and independent
cone walks at every even address. For fixed \(t,s\)
the arithmetic comparison ran over every possible
\(0\le c\le\sqrt{D_1D_2/80}\), retaining the unique
signed \(m=3\bmod4\) when the difference was square.

| Test | First nine length pairs | Six fresh pairs |
|---|---:|---:|
| Raw label pairs | 140 | 3,176 |
| Cross trials | 1,061 | 808,826 |
| Word pairs | 98 | 2,240 |
| Occupied triples | 98 | 2,127 |
| Cyclic position checks | 84 | 2,240 |
| Even address checks | 84 | 192 |
| One bits | 44 | 98 |

All histograms agreed exactly. Treating every nonzero
cross solution as odd changed 125 parities, including
16 cases of zero multiplicity. Doubling the commuting
count changed 17 parities. Reversing the relative
sign in the dot product changed all 2,338 labels.
An independent paper review checked the simultaneous
orientation, the zero-cross division, the split and
inert counts and the sign exception at \(q=1\).

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmspinjoin.py
~~~

One run used **.13 M4 CPU seconds**, .14 wall,
peak RSS 19,513,344 bytes. No production powers,
training or accelerator.
