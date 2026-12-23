# Selecting the prime labels with one gcd and a scaled CRT base

For a batch of pairwise coprime signed labels in the
[level-five grid](grid_aurif_tower.md#screening-the-grid), one gcd can
return the **product of exactly the prime labels**. The exponent used
for one label can be tested at every other label. The Chinese remainder
theorem (CRT) lets each modulus supply its own missing order factors
through the base. The full product modulus and the per-label work
still enter the cost.

## Why the smaller order is insufficient in general

Write \(X=hY\), \(T=\sigma X\), and
\(N=f(T)=25T^4+25T^3+15T^2+5T+1\). A congruent split
\(N=(5Yu+1)(5Yv+1)\) now has
\[
 u+v=kY+\sigma h,\quad uv=h^4Y^2+\sigma h^3Y-c,\quad k=5c+3h^2 .
\]
The [original descent](grid_aurif_order.md#proper-splits-and-descent)
would use coordinates \(h^2Y,u\) with mixed coefficient \(k/h^2\),
which can be nonintegral. Even the strong test requiring order \(5Y\)
at **all** prime factors admits these composites.

| \(T\) | \(h\) | \(Y\) | Prime factors of \(f(T)\) | Witness of order \(5Y\) at both |
|---:|---:|---:|---|---:|
| 4 | 2 | 2 | 11 and 751 | −80 |
| −500 | 5 | 100 | 154501 and 10093001 | 1170186548804 |

In the second case \(k=205\), so \(k/h^2=41/5\).
Both examples have \(X^2<9h^7\). The smaller-order question with
\(X^2\ge9h^7\) stays open here. The selector below works directly
with the full order.

## Construction

Take distinct \(T_i=\sigma_i X_i,\ X_i=2^{a_i}5^{b_i}\),
\(a_i\ge2,\ b_i\ge0,\ T_i\ne-40\). For now suppose the labels
\(N_i=f(T_i)\) are pairwise coprime. Set
\[
 \begin{aligned}
 P&=\prod_i N_i,\qquad Y=\gcd_i X_i,\qquad h_i=X_i/Y,\\
 A_i&=(N_i-1)/(5X_i)=5X_i^3+5\sigma_iX_i^2+3X_i+\sigma_i,\\
 E_i&=(N_i-1)/(10h_i)=(Y/2)A_i.
 \end{aligned}
\]
Any common even divisor \(Y\) also works. Use CRT to set, for each \(j\),
\[
 B\equiv3^{h_j}\pmod{N_j},\qquad
 R\equiv-(5T_j^2)^{k_j}\pmod{N_j},\qquad
 k_j=\begin{cases}4&T_j\equiv1\bmod3,\\2&T_j\equiv2\bmod3.\end{cases}
\]
Then
\[
 \boxed{\displaystyle
 \gcd\left(P,\prod_i(B^{E_i}-R)\right)
   =\prod_{\{j:N_j\ {\rm prime}\}} N_j.}
\]

**Inclusion.** At the intended component \(i=j\),
\(B^{E_j}=3^{(N_j-1)/10}\bmod N_j\). For a prime \(N_j\) this
equals \(R\) by the [quintic prediction](grid_aurif_quintic.md).
Here \(N_j\equiv5\bmod12\).

**Exclusion of every composite component.** Let \(q\mid N_j\) be
prime, and suppose *any* term \(i\) vanishes modulo \(q\). Then
\[
 (3^{A_i})^{X_j/2}=3^{h_j E_i}\equiv R\bmod q.
\]
The identity \(f(T_j)f(-T_j)=\Phi_5(5T_j^2)\) gives \(5T_j^2\)
order 5 modulo \(q\) because \(q\ne5\). Since \(q\) is odd, \(R\)
has exact order 10. Every prime dividing \(X_j/2\) divides 10.
Consequently \(3^{A_i}\) has order \(10(X_j/2)=5X_j\) modulo \(q\)
by the power-of-an-element order formula. Thus \(q\equiv1\bmod 5X_j\).
The [one-prime-divisor theorem](grid_aurif_order.md#all-mixtures-of-powers-of-2-and-5)
forces \(N_j\) prime. This argument also excludes matches at a proper
factor of a prime power. It permits a match at a different prime label,
which is already included in the product.

**Target-free variant.** Replace each term by \(\Phi_{10}(B^{E_i})\).
As \(q\nmid10\), a root of this polynomial has exact order 10.
The two implications still apply. This version needs just the CRT base.

## Removing labels with shared factors

Suppose \(q\mid N_i,N_j\) is prime. Both \(5X_i^2\) and \(5X_j^2\)
have order 5 modulo \(q\), so \(q\mid h_i^{10}-h_j^{10}\) since
\(q\nmid5Y\). If \(h_i=h_j\) the labels must have opposite signs.
Their difference \(10X_i(5X_i^2+1)\) cannot vanish modulo \(q\)
because \(5X_i^2\) has order 5. For unequal \(h_i,h_j\), a sufficient
condition for the shared factor to be proper on both sides is
\[
 (\max_i h_i)^{10}<\min_i N_i.
\]
Under this condition, remove each label sharing a factor with any
other label before constructing the CRT. The reduced product contains
every original prime. An empty reduced set returns 1.

On the level-five grid \(X_i=2^{625a}5^{625b+312}\), with \(a\ge95000\)
even in the last row, so the gcd scale \(Y\ge2^{625\cdot95000}\).
The [integer size bounds](grid_aurif_tower.md#screening-the-grid)
give \(2^{83048224}\le X_i<2^{83368225}\) and \(N_i>16X_i^4\).
Thus \(h_i^{10}<2^{239932250}<2^{332192900}<N_j\) for every pair.
The small controls check the bound whenever they remove a label.

## Four common powers

Compute \(U_1=B^{Y/2}\bmod P\), then \(U_{j+1}=U_j^Y\bmod P\)
for \(j=1,2,3\). For an unsigned multiplier \(h\) put
\[
 C=U_4^{5h^3}U_2^{3h},\qquad D=U_3^{5h^2}U_1 .
\]
Then \(B^{E_i}=CD^{\sigma_i}\) for \(h=h_i\), so the two signs
can use \(CD-R\) and \(C-RD\). Clearing the denominator is valid
because \(3\nmid P\). The four shared powers cost roughly
\(4\log_2Y\) binary squarings on a modulus with the sum of the
input bit lengths. CRT preparation, shared-factor checks and
the \(h\)-dependent products are additional work. The identity
alone establishes no end-to-end speedup.

## Reduced checks

The [one-thread script](grid_aurif_scaled.py) uses Python 3.12 and
python-flint 0.9.0. Nine rectangles gave 186 signed input instances
including repeats across batches. Shared factors removed 104, all
composite by FLINT. Of 82 retained instances, 11 were prime.
Both forms of the gcd matched the exact product in all nine batches,
including two with no prime. All 886 off-diagonal comparisons
were checked separately.

* For \(T_i=20\), \(N_i=4206101\) is prime. Taking either
  \(T_j=-2500\) or \(T_j=5\cdot2^{24}\) gives a coprime composite
  label with \(101\mid N_j\). The ordinary comparison from \(i\)
  gives \(3^{420610}=R_j=65\bmod101\), and its gcd with \(N_j\) is
  exactly 101. Scaling the base changes each gcd to 1.
* With \(T_j=-4,\ T_i=1000\) the scaled comparison from \(i\)
  matches the prime \(N_j=5021\). The returned product is 5021.

The controls use small labels. The shared-factor bound and the
selector proof apply to the full grid without constructing its product.
