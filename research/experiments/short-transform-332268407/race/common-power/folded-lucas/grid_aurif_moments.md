# Three moments force ten terms on each minimum layer

Take distinct signed grid arguments
\[
 T_j=\sigma_j 2^{625a_j}5^{625b_j+312},\qquad
 a_j=132876-\lfloor b_j\log_2 5\rfloor+i_j,\quad 0\le i_j<512,
\]
with \(\sigma_j,\epsilon_j\in\{-1,1\}\). The sign of the argument
and its coefficient are independent. Suppose the nonempty list satisfies
\[
 d_\ell=\sum_j\epsilon_j T_j^\ell=0,\qquad \ell=1,2,3.
\]
Then **at least ten terms have minimum \(a\), and at least ten have
minimum \(b\)**. This gives the same minimum-layer bound for a cubic
as for four moments in the [short-list argument](grid_aurif_lists.md).

For either minimum layer, divide by the common power in that layer
raised to \(\ell\). All terms outside the layer disappear modulo
\(2^{625}\) for minimum \(a\) and \(5^{625}\) for minimum \(b\).
The remaining normalizing factor is a unit. Below, write \(h\) for
the number of terms on the layer and assume \(1\le h\le9\).

## Minimum a

At fixed \(a\), the floor values differ by at most 511. The span of
\(b\) is at most 220 since \(221\log_2 5>512\).
After subtracting the smallest \(b\) on this layer, write
\(q=5^{625}\), \(0\le t_j\le220\), \(x_j=\sigma_j q^{t_j}\).
The three sums of \(\epsilon_j x_j^\ell\) vanish modulo \(2^{625}\).

Put \(y_j=\epsilon_j\sigma_j,\ q^{t_j}=1+4z_j\).
The third sum minus three times the first gives
\[
 -2\sum y_j+48\sum y_j z_j^2+64\sum y_j z_j^3\equiv0\pmod{2^{625}}.
\]
Reduction modulo 16 gives \(8\mid\sum y_j\). The first sum modulo 8
now gives \(2\mid\sum y_jz_j\), hence \(2\mid\sum y_jz_j^2\).
Reducing the display modulo 32 gives \(16\mid\sum y_j\).
Thus the two signs of \(y\) occur equally often, at most four times each.

On each side pad the exponent list to length four with the same
number of zeros. The first and third power sums still match. Normalize
each list separately by subtracting its own minimum. For a normalized
tuple \(B=(0,i,j,k)\), \(0\le i\le j\le k\le220\), write
\[
 S_\ell(B)=\sum_{t\in B}q^{\ell t},\quad
 v(B)=v_2(S_1(B)),\quad
 C(B)=S_3(B)\,(S_1(B)/2^{v(B)})^{-3}\bmod2^{64}.
\]
Translation of all exponents by \(s\) multiplies \(S_1\) by \(q^s\)
and \(S_3\) by \(q^{3s}\). It preserves both \(v\) and \(C\).

The [exact enumeration](grid_aurif_moments.py) establishes three facts.

* All \(\binom{223}{3}=1,823,471\) normalized tuples have distinct \(C\).
* The largest \(v\) is 24. Consequently congruence of the original
  sums modulo \(2^{625}\) implies equality of the signatures after
  removing at most 24 bits from the first sum.
* The \(\binom{222}{2}=24,531\) sums \(q^{2i}+q^{2j}\) with
  \(0\le i\le j\le220\) are distinct modulo \(2^{64}\).

The normalized tuples agree by the first two facts. Their original
shifts agree too, since a nonzero difference \(s\) would give
\(v_2(q^{|s|}-1)=2+v_2(s)\le9\), insufficient for the first sum.
Remove the padding. Each exponent now occurs with both signs of \(y\).
Since signed arguments are distinct, each such pair consists of
opposite \(\sigma\) with identical \(\epsilon\).

Divide the second moment by 2 to obtain a sum of at most four signed
\(q^{2t}\) vanishing modulo \(2^{624}\). Each term before its sign is
1 modulo 8, so equal numbers have each sign. Pad both lists to length
two with zeros in the exponents. The third enumeration fact forces
identical lists, impossible because each used exponent has only one pair.

The script uses Python 3.12 and NumPy 2.5.5, with assertions enabled.
It stores \(S_1\) modulo \(2^{96}\) in a low 32-bit part and a high
64-bit part, retaining the low-part carry during summation. It verifies
that every valuation is below 32. All signature operations thereafter
use unsigned arithmetic modulo \(2^{64}\), including checked inverses
of odd integers. Sorting tests exact equality. A scalar Python integer
check independently verifies the largest-valuation entry in each row.

## Minimum b

At fixed \(b\), after removing the common factor the inputs are
\(x_j=\sigma_j2^{625i_j}\). Work modulo \(5^{625}\).
In the 5-adic integers let \(\omega^2=-1,\ \omega\equiv2\bmod5\)
and \(u=2^{625}/\omega\). Then
\[
 v_5(u-1)=v_5(16^{625}-1)=5,\qquad
 x_j=\omega^{r_j}u^{i_j},\quad 0\le r_j<4,\quad r_j\equiv i_j\bmod2.
\]
Distinct entries differ with valuation at most 8. Different classes
already differ modulo 5, and within a class
\(v_5(u^i-u^{i'})=5+v_5(i-i')\le8\).

Write \(c_r=\sum_{r_j=r}\epsilon_j\) and
\(M_r=\sum_{r_j=r}\epsilon_j i_j\). Reducing the three moments modulo
\(5^5=3125\) gives
\(\sum_r\omega^{\ell r}c_r=0\) for \(\ell=1,2,3\).
The four-point Fourier matrix is invertible since 4 is a unit and
the four roots are distinct modulo 5. Hence all \(c_r\) are congruent
and therefore equal to one integer \(k\), since \(h\le9\).

Expand \(u^{\ell i}=1+\ell i(u-1)\bmod 5^{10}\).
The constant terms cancel exactly and division by \(\ell(u-1)\)
gives the same three Fourier equations for \(M_r\) modulo 3125.
All \(M_r\) are equal to one integer \(S\), since after subtracting
\(511k/2\) from each, every pairwise difference is bounded by
\(511h/2<3125\). But \(M_r\equiv rk\bmod2\), so \(k\) is even.
Only \(k=0,2,-2\) remain.

### Equal counts on each side

Suppose \(k=0\). If a class is absent then \(S=0\). The two lists
of \(x_j\) with opposite coefficients have equal sizes at most four
and equal products since
\[
 \prod_j x_j^{\epsilon_j}
 =\omega^{\sum_r r c_r}u^{\sum_r M_r}=1.
\]
Newton's identities from the first three moments, together with the
product when the size is four, give identical monic polynomials
modulo \(5^{625}\). Evaluating at an entry on one side forces a product
of at most four differences on the other side to vanish. Its valuation
is at most \(4\cdot8\), a contradiction.

If all classes occur, each has exactly one positive and one negative
coefficient. Their index difference equals \(S\ne0\). Write \(i_r\)
for the negative-coefficient index. Dividing the second moment by
\(u^{2S}-1\) loses at most eight powers of 5 and gives
\[
 u^{2i_0}+u^{2i_2}\equiv u^{2i_1}+u^{2i_3}\pmod{5^{617}}.
\]
First-order expansion gives \(i_0+i_2=i_1+i_3\) modulo 3125 and
hence exactly, since both sums lie between 0 and 1022. The two pairs
thus have equal products too. Evaluating the corresponding monic
quadratics at \(u^{2i_0}\) gives a contradiction, since its differences
from the odd-index terms each have valuation at most 8.

### Two entries of the same sign per class

If \(|k|=2\), then \(h=8\) and every coefficient has the same sign.
Take it positive. Within class \(r\), the two values of \(u^i\) have
sum \(V_r\) and common product \(P=u^S\). Let \(F(V)=V^3-3PV\).
The first and third moments give
\[
 V_0-V_2+\omega(V_1-V_3)=0,\qquad
 F(V_0)-F(V_2)-\omega(F(V_1)-F(V_3))=0
 \pmod{5^{625}}.
\]
Each divided difference \(V_r^2+V_rV_s+V_s^2-3P\) is 9 modulo 5
because \(V_r\equiv2,\ P\equiv1\). Their sum is a unit. The two
equations therefore force \(V_0=V_2,\ V_1=V_3\) modulo \(5^{625}\).
The second moment gives \(2(V_0^2-V_1^2)=0\), hence \(V_0=V_1\)
because \(V_0+V_1\equiv4\bmod5\). Equal pair sums and products
again contradict the valuation bound between even and odd indices.
