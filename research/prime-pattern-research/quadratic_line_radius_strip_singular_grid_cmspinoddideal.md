# Complementary ideal pairs and a short list of positive cones

## Protocol · 2026-12-19

For the [uncorrected theta query](quadratic_line_radius_strip_singular_grid_cmspinoddraw.md)
take \(\xi=x+y\sqrt2\), of norm \(-N\).
Predict an exact signed divisor formula **in the real quadratic
ring** even at nontrivial common content, and a parity formula
using a single choice of one ideal in each complementary pair.
Try centering *both* ideal generators. Require a bounded number
of relative unit exponents at the three scheduled lags. For
each, reduce the two cones to positive integer coordinates and
geometric series. Test how the parity restriction interacts
with the unit exponent and address, and whether the inner
progression count still requires generating the other axis.

On even centers prime to five through 48, then through 128,
compare the ideal formula, actual four-parameter count,
coordinate divisors, direct pairs of positive cone generators,
and extraction by finite geometric series. Include both signs,
unselected residues at five, negatives of the unit exponent,
common inert and split factors, and empty bins. Test using a
single unit power, all ideal divisors, and dropping the
content correction in the ordinary divisor formula. Reject
an exact assertion on the first discrepancy. Check endpoint
and surviving-term bounds with small integer arithmetic only.
Keep the existing 55M start law and unstruck terminal costs.

## Additional progression test

The first comparison checked separate unit powers and their
geometric expansions on whole labels. Now test counting an
entire addressed interval by two floors per progression,
using the smaller ideal instead of a unit power. Compare
integer counts over both the full and five-selected addresses
at depths 3, 5, 7 and 9 on the same two ranges. Also test
the alternative of keeping primitive first generators in
the norm-one class at eight. Predict ordinary divisor parity
for the latter. Drop the interval cut and drop the content
multiplicity separately as controls. Check empty bins and
multiple hits. This tests exact identities on reused data,
with no ranking or probability fit.

## One divisor from each complementary pair

Take \(y>0\) even, \(5\nmid y,\ x\) odd and
\(N=2y^2-x^2>0\). Then \(N=7\bmod8\) and \(5\nmid N\).
Let \(\xi=x+y\sqrt2,\ I=(\xi)\) in
\(\mathcal O=\mathbb Z[\sqrt2]\). Write \(g=\gcd(x,y)\),
\(\chi_8(j)=(2/j)\) on odd integers, \(\mathrm n\) for
absolute ideal norm and \(\tau_F\) for ideal divisor count.
Define
\[
  D(x,y)=\#\{J\mid I:\mathrm nJ=1\bmod8\}
       =\frac{\tau_F(I)}2
       =\frac12\sum_{h\mid g}\chi_8(h)\tau(N/h^2).              \tag{1}
\]
Every odd ideal norm is one or seven modulo eight by
splitting at odd primes. Complementary norms multiply to
seven modulo eight. At a split prime with ideal exponents
\(e,f\), its local factor in the last sum is
\(\sum_{i=0}^{\min(e,f)}(e+f-2i+1)=(e+1)(f+1)\).
An inert prime of exponent \(j\) in \(g\) contributes
\(\sum_{i=0}^j(-1)^i(2j-2i+1)=j+1\). These are exactly
the two local divisor counts. There is no factor at two.

Every prime gives \(D=1\). If \(D\) is odd, some
\(\tau(N/h^2)/2\) is odd since each divided label is
seven modulo eight. It has exactly one odd prime exponent,
so \(N=P w^2\) with \(P\) prime. This argument works
**on every slot**, including those rejected at five.
On selected slots, where \(N=2,3\bmod5\), we have the
stronger identity for the [raw count](quadratic_line_radius_strip_singular_grid_cmspinoddraw.md)
\[
 \frac{T_1}4
  =\frac12\sum_{J\mid I}\chi_{-5}(\mathrm nJ)
  =\sum_{\substack{J\mid I\\ \mathrm nJ=1\bmod8}}
               \left(\frac{\mathrm nJ}{5}\right)
  \equiv D(x,y)\pmod2 .                                        \tag{2}
\]
Here \(\chi_{-5}(z)=(-5/z)\). Use the
[common-content formula (2)](quadratic_line_radius_strip_singular_grid_cmspinoddmass.md)
with [the integer count \(A\)](quadratic_line_radius_strip_singular_grid_cmspinoddinteger.md).
For \(s=\chi_{-5}(p)\), write \(S_j(s)=\sum_{i=0}^j s^i\).
At a split prime the convolution gives
\(\sum_{i=0}^{\min(e,f)}s^i S_{e+f-2i}(s)=S_e(s)S_f(s)\),
by collecting equal powers. At an inert prime it gives
\(\sum_{i=0}^j(-s)^i S_{2j-2i}(s)=j+1\) for either sign.
This proves the first equality. For selected \(N\),
\(\chi_{-5}(N)=1\), so the two characters agree on
complementary divisors. At a norm one modulo eight the
character is just the symbol at five. On rejected slots
the full signed sum vanishes by complementation. The
unsigned count in (1) can still be odd there.

For a direct enumeration without choosing generators,
each divisor has a unique expression \(h(t,e+\sqrt2)\)
in ideal notation, with \(h>0,\ t>0,\ e\bmod t,\ e^2=2\bmod t\).
Indeed remove the integer content \(h\). In a triangular
lattice basis \((t,e+f\sqrt2)\) of the remaining ideal,
closure under \(\sqrt2\) forces \(f\mid t,e\), so \(f=1\).
Closure on the second vector gives the square congruence.
Membership of \(\xi\) now means \(h\mid g\) and
\(x/h=e(y/h)\bmod t\). The norm is \(h^2t\). Enumerating
only norms below \(\sqrt N\) visits each pair once, since
\(N\) is nonsquare. The signed test in the replay chooses
the symbol on whichever norm is one modulo eight.

## Two centered generators and twelve possible powers

Write \(\epsilon=1+\sqrt2\). The ring is norm-Euclidean
by rounding the two rational coordinates separately, which
leaves absolute norm at most \(1/2\). Its units are
\(\pm\epsilon^j\). To see the positive-unit step directly,
there is no unit strictly between \(1\) and \(\epsilon\)
in the first embedding, since the integer coefficient of
\(\sqrt2\) would be strictly between zero and one in
absolute value. Choose the unique totally positive generators
\(\delta=a+b\sqrt2,\ \kappa=c+d\sqrt2\) of \(J,I/J\)
in the cones
\[
 a>2|b|,\qquad c>2|d| .
\]
Indeed these conditions put the ratios of each generator to
the square root of its norm between \(\epsilon^{-1}\)
and \(\epsilon\). Multiplication by \(\epsilon^2\)
tiles the positive line, and odd norms exclude the endpoints.
The coordinates \(a,c\) are odd. In (1), \(b\) is even
and \(d\) odd by the norms modulo eight. Necessarily
\[
                    \xi=\epsilon^j\delta\kappa
                        \qquad (j\text{ odd}).
\]
Conversely these conditions give exactly one tuple per
divisor in (1). In particular both generators are centered
independently of the product.

Put \(s=\log_\epsilon(\xi/\sqrt N)\) and write
\(\epsilon^i=P_i+Q_i\sqrt2\). Then \(|s-j|<2\).
The endpoints would force \(xQ_i=yP_i\) for odd \(i\),
impossible by parity. In fact exactly two adjacent odd
powers are possible per position before testing integrality.
The equivalent open interval for \(x/y\) has endpoints
\(P_{j-2}/Q_{j-2}\) and \(P_{j+2}/Q_{j+2}\), since
\(x/y=\sqrt2(\epsilon^{2s}-1)/(\epsilon^{2s}+1)\).
At all three [scheduled lags](quadratic_line_radius_strip_singular_grid_cmspinoddmaskprice.md)
\(K=166490646,\ y\le2^{K+1},\ N>2^{2K-22}\).
Both \(\xi\) and \(-\bar\xi\) are below \(2^{K+2.5}\);
their product is \(N\). Thus \(\epsilon^{|s|}<2^{13.5}
<\epsilon^{11}\) and \(|j|\le11\). The replay also
checks the endpoint ray \(8119/5741\) directly. The small
centers meet the same bound since \(2\sqrt2\,128<\epsilon^{11}\).

Set \(A=a+2b,\ B=a-2b,\ C=c+2d,\ E=c-2d\).
They are positive odd integers with \(A=B\bmod8\)
and \(C-E=4\bmod8\), sufficient also in reverse. Then
\[
 8\xi=\epsilon^{j+2}AC+\epsilon^j(AE+BC)+\epsilon^{j-2}BE .
\]
The coefficients \(Q_i\) are positive for all odd \(i\),
so \(8y\ge(A+B)(C+E)=4ac\). For fixed \(A,B,j\) let
\(z(P+Q\sqrt2)=q^Q X^P\) and put
\[
 U=z(A\epsilon^{j+2}+B\epsilon^j),\qquad
 V=z(A\epsilon^j+B\epsilon^{j-2}).
\]
The inner sum over \(C,E\) is exactly
\[
     \sum U^C V^E =
     \frac{UV(U^4+V^4)(1+U^2V^2)}{(1-U^8)(1-V^8)} .           \tag{3}
\]
The numerator enumerates the four possible residue pairs
modulo eight. At physical address \(x=\beta\bmod 2^k\),
take the coefficient at \(q^{8y}X^{8\beta}\) with
\(X^{8\cdot2^k}=1\), summing the twelve powers and
the allowed \(A,B\). To apply the five selector, wrap
at five times this period and sum the three allowed lifts.
This expression counts all terms as integers before parity.

## Counting a whole inner interval

For one term with \(P+R\sqrt2=\epsilon^j\delta\) put
\(n=2R^2-P^2=a^2-2b^2\) and \(h=\gcd(P,R)=\gcd(a,b)\).
Here \(R>0,\ |P|<\sqrt2 R\). Inverting gives
\[
 nc=2Ry-Px,\quad nd=Rx-Py,\qquad
 \frac{2(P-R)y}{2R-P}<x<\frac{2(P+R)y}{2R+P}.
\]
The open interval gives precisely \(c>2|d|\).
Require \(h\mid y\) and put
\[
   t=n/h^2,\qquad e=(P/h)(R/h)^{-1}\bmod t .
\]
Since \(P/h,R/h\) are coprime, \(R/h\) is a unit modulo
\(t\). The single condition \(x=e y\bmod ht\) is necessary
and sufficient for integrality of both coordinates, using
\(e^2=2\bmod t\). It already enforces \(h\mid x\).
Odd \(x\) and even \(y\) force \(c,d\) odd. At the physical
address the step is \(2^k ht\), by the Chinese remainder
theorem. With \(h=1\) the length in steps is
\(4y/(2^k(4R^2-P^2))<2y/(2^k R^2)\). At \(R\ge2^{13}\)
this leaves at most one point even at lag 22.

There is a shorter way to choose the outer terms for the
unsigned query. Take the smaller norm in each pair as in the
triangular lattice proof. Now allow **either** parity of \(b\)
and retain just the centered \(\delta\). Use
\[
 \begin{gathered}
 n=a^2-2b^2,\quad h=\gcd(a,b),\quad t=n/h^2,\quad h\mid y,
 \quad e=(a/h)(b/h)^{-1}\bmod t,\\
 x=e y\bmod ht,\qquad |x|\le L=\lfloor\sqrt{2y^2-n^2-1}\rfloor .
                                                               \tag{4}
 \end{gathered}
\]
Use slope zero at modulus one. This follows by dividing
\(\xi\) by \(\delta\) and imposing \(n^2<N\).
Thus the twelve powers disappear. Since \(n>a^2/2\)
it suffices to use \(a\le\sqrt{3y}\). For a representative
\(v\) of the combined progression and step \(T=2^k ht\)
the exact contribution is
\(\lfloor(L-v)/T\rfloor-\lfloor(-L-1-v)/T\rfloor\).
No factor five divides \(T\), since five is inert and
\(5\nmid y\). Each complete block of five consecutive
points contributes three selected ones. At most four
residual positions require separate tests.

A different simplification keeps the norm-one class modulo
eight of (1) but requires \(\gcd(a,b)=1\). This recovers
**ordinary divisor parity**. At a split prime of exponents
\(u,v\), a primitive first divisor can take either side
but never both, giving \(u+v+1\) choices. At an inert prime
there is only one. A split prime seven modulo eight with
\(u+v\) odd must occur, since \(N=7\bmod8\). At this prime
the two norm classes are balanced, as
\(1+\sum_{i=1}^u(-1)^i+\sum_{i=1}^v(-1)^i=0\).
The resulting count is \(\tau(N)/2\) divided by the odd
factors \(2v_p(g)+1\) at inert primes. This alternative
uses a prescribed norm class. Imposing primitivity on
the smaller divisor in (4) changes answers.

## A second count by real norm representatives

Map each \(J\mid I\) to \(J\overline{I/J}\), of norm \(N\).
At a split prime with exponents \(u,v\), if the chosen
side of the image has exponent \(f\), its multiplicity is
\(1+\min(u,v,f,u+v-f)\). Indeed solve \(i+v-j=f\) with
\(0\le i\le u,\ 0\le j\le v\). At an inert prime of
exponent \(l\) in \(I\) the image is forced and has
multiplicity \(l+1\). This gives every ideal of norm \(N\).
Complementation is conjugation on images, with no fixed
ideal because an odd conjugation-invariant ideal has square
norm. Center the positive generator of each image and take
one of the two signs of its second coordinate. The result is
\[
 D(x,y)=
 \sum_{\substack{t>2r>0\\t^2-2r^2=N}}\tau(\gcd(x,y,t,r)).       \tag{5}
\]
The minimum above is exactly the local exponent of this
joint gcd. Thus parity keeps square joint content. Ignoring
the weight gives the ordinary bit, by the same split-prime
product as for the primitive first divisor. The count in (5)
includes a weight even where the input and the representation
have different integer contents.

An independent check works with \(u+v\sqrt2=\epsilon^{-j}\xi\)
and \(t+r\sqrt2=\delta\bar\kappa\) before centering the image.
The rank-one matrix
\[
 \begin{pmatrix}(u+t)/2&(v-r)/2\\(v+r)/2&(u-t)/4\end{pmatrix}
     =\binom ab(c\ \ d)
\]
has determinant zero by equality of norms. Under
\(t=u\bmod8,\ r=-v\bmod4\), the top row is odd and
the bottom row even. Extracting the primitive top row
leaves exactly one positive scalar choice for each divisor
of the matrix content. Its odd part is the joint gcd by
the two invertible changes of variables at odd primes.
This checks the multiplicity at matching orientations.
The ideal argument handles all orientations at once.

## How many outer progressions survive grouping?

Take \(A_0=2^{83245300}\). Choose \(A_0\le a<2A_0\)
odd and \(b=2z,\ 1\le z\le A_0/8\). All are centered,
with \(n<4A_0^2<\sqrt N\) for every scheduled position.
Keep \(\gcd(a,z)=1,\ \gcd(n,y)=1\). Each pair then has
\(h=1\). In the offset index \(i\) where \(x=x_0+2^k i\),
its period is \(n\) and its residue is
\((e y-x_0)2^{-k}\bmod n\). Equal periods and residues
recover equal \(e\), since \(\gcd(n,y)=1\). Such a pair
determines the ideal by the triangular lattice description,
hence its unique centered generator. An imprimitive generator
with the same period in (4) would require \(h\mid n,y\),
forcing \(h=1\). Thus there is no cancellation by merely
matching whole progressions of the same period and residue.

For a uniform lower bound write \(B=2^{20}\) and let \(m\)
count the distinct odd primes dividing \(y\). All exceed
\(B\) and \(m<110745324/20<6B\). For fixed \(z\), exclude
one class of \(a\) for each odd prime dividing \(z\) and at
most two classes for each odd prime dividing \(y\). At an
overlap just the zero class is excluded. The density among
odd \(a\) is at least
\[
  \prod_{\substack{p\mid z\\p>2}}(1-1/p)
  \prod_{\substack{p\mid y\\p>2}}(1-2/p)
  \ \ge\
  \prod_{\substack{p\mid z\\p>2}}(1-1/p)
  \frac{B(B-1)}{(B+m)(B+m-1)} .
\]
The last fraction is above \(1/49\), using
\(m<5537267\). The first product averages over \(1/2\),
by the union bound and \(\sum_{j\ge3}1/j^2<1/2\).
The discrepancy for each \(z\) from counting the
\(A_0/2\) odds at the stated density is at most
\(3^{m+\omega(z)}<2^{21000000}\), by inclusion-exclusion
and one rounding per residue. Here
\(\omega(z)<2^{19}+83245300/20\). Consequently there
are more than
\[
   (A_0/8)(A_0/196-2^{21000000})>
                     A_0^2/2^{11}=2^{166490589}
\]
distinct progressions before testing the finite interval.
At any one period there are at most \(2^{\omega(n)}\)
primitive orientations, one per choice of split sides.
Since \(\omega(n)<2^{19}+166490602/20\), there are also
over \(2^{157000000}\) different periods. Intersecting
with the three allowed classes at five preserves the
distinction by reduction modulo \(n\).

These are counts **before** evaluation on the short
addressed interval. Many progressions miss entirely.
There is room for a method that can aggregate across
different periods or find hits directly. A separate visit
for each period already exceeds the \(2^{70}\) idealized
visits per answer. The proof gives no general time lower
bound for the requested bit.

## Replay and budget

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddideal.py
~~~

The [replay](quadratic_line_radius_strip_singular_grid_cmspinoddideal.py)
checked 7,076 occupied coordinate and unit triples with
11,544 occurrences. Of 2,390 addressed labels, 1,437 passed
five, 1,182 had negative \(x\), 74 had common split factors
and 298 common inert factors. All 935 primes gave one.
Dropping the joint weight changed 250 bits, as did using
the ordinary bit. Summing both complementary ideals changed
1,056 bits and using only \(j=1\) changed 887. The primitive
first divisor matched ordinary parity throughout.

The interval calculation matched both integer totals in
8,840 bins including 4,574 empty ones and 1,258 containing
several positions. Omitting the interval cut changed 556 full
parities. Keeping just primitive smaller generators changed
548. The endpoint check, initial replay and expanded replay
used **.38 M4 CPU seconds**, .40 summed wall, peak RSS
23,494,656 bytes. The last run alone used .24 CPU seconds.
These are exact comparisons on small centers.

On the five-selected 55M law (2) inherits the
[28-answer schedule](quadratic_line_radius_strip_singular_grid_cmspinoddmaskprice.md)
and its \(5.06\cdot10^{-9}\) bound per slot on false marks.
The .51721024 floor requires the stated prime moments,
acquisition reliability and at most 6.31727–7.23562 T4-days
per answer at TF36. Equation (1) also permits a
[full signed progression](quadratic_line_radius_strip_singular_grid_cmspinoddallprice.md)
with a separate terminal and proof price. Neither formula
supplies the required fast evaluator.
