# Exact dyadic projections of the palindrome count

Use the [palindrome family](../palindrome/proof.md) with \(h\ge2\),
\(p=2h+3\) and signed \(X\equiv5\bmod8\). Let \(c_X\) count half-words
giving \(X\). All series and counts below use characteristic two.
For every \(d=2^a\), the \(d\) possible classes modulo \(8d\) can
be indexed by
\[
 X\equiv 5\cdot25^i\bmod 8d,\qquad 0\le i<d.
\]
Indeed \(v_2(25^{2^a}-1)=a+3\). Define an inverse limit by
\[
 \Gamma_h(z)\equiv\sum_X c_X (1+z)^{i(X)}\pmod {z^d}.
\]
The coefficient of \(y^i\) after setting \(z=1+y\) in the degree
\(<d\) representative is the XOR of all counts in class \(i\).

The following two properties hold.
\[
 \boxed{\displaystyle
 \nu_z(\Gamma_h)=h,\qquad
 z^{-h}\Gamma_h(z)=B(z)\,\beta(z)^h+O(z^{h-2}).} \tag{1}
\]
Here \(B,\beta\) are units independent of \(h\), and
\(z\beta\) is the first eigenvalue of the
[Lambert section operator](../transient/proof.md).

In particular every dyadic projection with \(d\le h\) vanishes.
For \(h=d-1\), **every** one of the \(d\) classes modulo \(8d\)
has odd total, since \((1+y)^{d-1}=\sum_{i<d}y^i\).
For \(h=d-b\) with \(h\ge b+2\), even when \(d\) is enormous,
the entire projection is determined by the two small heights
\(b+2,b+3\). Indeed their normalized ratio gives \(\beta\bmod z^b\).
If \(s\) is the smallest power of two at least \(b\), the
coefficient of \(y^i\) depends only on \(i\bmod s\), since
\[
 (1+y)^{d-b+j}
   =\left(\sum_{u<d/s} y^{us}\right)(1+y)^{s-b+j},
       \qquad 0\le j<b . \tag{2}
\]
Thus a table with \(s\) entries gives the complete projection.

For \(d=2^{28},b=13\), we get \(h=268435443,\ p=536870889\).
At this height the **entire** table modulo \(2^{31}\) is given
by a short rule. A class has odd total exactly when
\[
 X\bmod128\in\{21,29,53,61,77,85,101,125\}.
\]
There are \(134217728\) such classes, each containing at least
one hit with \(N_X=P v^2\). This allows square multiples.
The computation uses the \(131068\) half-words of heights 2 to
16 for the full set of controls. Only heights 15 and 16 are
needed for the table.

## The exact cutoff by finite differences

Start with unrestricted words of length \(n=2h\), first coordinate
\(a_n\), and write the signs as \(s_j=1-2\eta_j\) with
\(\eta_j\in\{0,1\}\). Their matrices are \(A_++4\eta_j E\), where
\(E(a,b,c,d)=(-d,d,0,0)\).
In the multilinear expansion \(a_n=\sum_S b_S\prod_{j\in S}\eta_j\),
\(4^{|S|}\) divides \(b_S\). A singleton coefficient is exactly
4 times an odd number. Before applying \(E\) every coordinate is
odd, and afterwards the first coordinate stays odd under \(A_+\).

In \(\sum_{\eta}(1+u)^{a_n}\), expand each nonempty monomial
using the factor
\[
 1+\left(\prod_{j\in S}\eta_j\right)((1+u)^{b_S}-1).
\]
This works for negative \(b_S\) as well. Summing over the cube
retains only collections of sets covering all \(n\) indices.
Each selected factor costs order at least \(4^{|S|}\), strictly
more than \(4|S|\) for \(|S|>1\). The unique cheapest cover is
all singletons, of total order \(4n\). The constant monomial gives
a unit factor. Reversal cancels every nonpalindrome, leaving
\(\sum_X c_X(1+u)^X\). Since \(X=5+8j\), factoring out \((1+u)^5\)
and putting \(z=u^8\) gives exact order \(h\) for the transform
in the additive index \(j\).

The map \(j\mapsto i(5+8j)\) preserves this order. It is a compatible
bijection modulo each power of two. Thus bit \(k\) of its output
is bit \(k\) of its input plus a function of earlier bits.
By Lucas, \(\binom{i}{r}\bmod2\) is the product of the output bits
at the set positions of \(r\). On expanding into input-bit products
the leading term is \(\binom{j}{r}\) and every other term has a
smaller index, by considering the highest bit replaced. This
unit triangular change proves the first part of (1).

In fact, for any \(d>h\) at least
\(2^{\operatorname{popcount}(h)}\) classes have odd total.
For a polynomial in \(y\) of degree \(<d\) and multiplicity \(h\)
at 1, write \(f=f_0+y^{d/2}f_1\) in two halves.
If \(h\ge d/2\) then \(f_0=f_1\), and the weight doubles that
for multiplicity \(h-d/2\). Otherwise the weight is at least that
of \(f_0+f_1\), which has multiplicity \(h\). Induct from \(d=1\).

There is a finer support statement whenever the leading order
\(h\) ends with \(s\) one bits. Write \(h=2^s L+2^s-1\).
In the additive index \(j=(X-5)/8\), for every \(u\bmod 2^s\),
\[
 \bigoplus_{j\equiv u\bmod2^s}
      c_{5+8j}\binom{\lfloor j/2^s\rfloor}{L}=1.
\]
Indeed for \(0\le r<2^s\), the \(r\)-th Pascal transform of these
weighted sums is the additive coefficient at \(2^s L+r\) by Lucas.
The only nonzero entry is the last one. Inverting gives all ones.
This applies to any finite signed-index parity with that leading
order, including after compatible changes of index.

## From signed words to a weighted theta series

Let \(\chi(d)=(1+z)^{\log_5(\pm d)}\) for odd \(d\), interpreted
at precision \(z^{2^k}\) by taking classes up to sign modulo
\(2^{k+2}\). Thus \(\chi(5)=1+z\). Write
\[
 t=\Delta(q)=\sum_{d>0\ {\rm odd}}q^{d^2},\quad
 \Psi(z,q)=
 \frac{\sum_{d>0\ {\rm odd}}\chi(d)q^{(d^2-1)/8}}
      {\sum_{d>0\ {\rm odd}}q^{(d^2-1)/8}} .
\]
For unrestricted words, the absolute values of the four coordinates
give the ordered positive odd representations at norm \(2^{2h+3}\).
Weighting the first coordinate by \(\chi\) and using reversal gives
\[
 \begin{aligned}
 (1+z)\Gamma_h(z^2)
   &=[q^{2^{2h+3}}]t^7\sum_{d>0\ {\rm odd}}\chi(d) q^{d^2}\\
   &=[q]U^{2h}\bigl(t\Psi(z,q)\bigr), \tag{3}
 \end{aligned}
\]
where \(U\) selects even exponents and halves them, leaving \(z\)
alone. Indeed the product in the first line is
\(t^8\Psi(z,q^8)\). The substitution \(t=\Delta(q)\) commutes with
\(U\).

## A degree bound for the weighted theta quotient

Use \(W=\sum z^r B_r\) of the [character proof](../transient/proof.md),
so \(B_r\) has weight at most \(r/2\) when \(t\) has weight 1.
We will prove
\[
 \Psi/W=\sum_{r\ge0} z^r P_r(t),\quad
 P_r\in\mathbf F_2[t],\quad \deg P_r\le \lfloor r^2/2\rfloor,\quad
 P_0=1. \tag{4}
\]

Use the independent variable \(y\) with \(s=y+y^{-1}\).
Introduce
\[
 D_d(s)=y^d+y^{-d},\quad
 S_q(y)=\sum_{j\in\mathbf Z}q^{j(j+1)/2}y^{2j+1},\quad
 \Theta_q(y)=\frac{S_q(y)}{\sum_{j\ge0}q^{j(j+1)/2}}.
\]
For positive odd \(d\), \(D_d\) is a monic odd polynomial of
degree \(d\), with linear coefficient 1, by the recursion
\(D_{d+1}=s D_d+D_{d-1}\). Hence \(\Theta_q=s+O(s^3)\).
The following identity is proved below.
\[
 X_q(y)=\sum_{\ell\in\mathbf Z}
       \frac{q^\ell y}{(1+q^\ell y)^2}
       =\frac{\Theta_q(y)}{\Theta_{q^2}(y)^2}. \tag{5}
\]
Put \(u_i=1/X_{q^{2^i}}(y)\), \(u=u_0\).
The [Lambert cut](../stationary/cut.md), equations (3) and (4),
gives
\[
 u_i=u_{i-1}(1+t^{2^{i-1}}u_i^2),\qquad
 s=u H(t,u^2),\quad H(t,v)=\sum_{j\ge0}H_j(t)v^j,
\]
and conjugating the series \(u H(t,u^2)\) coefficientwise by
\(\sigma_a\) gives \(D_a(u H(t,u^2))\) for odd positive \(a\).
By (5),
\[
 \Theta_q(y)=u\prod_{i\ge1}(u_i/u_{i-1})^{2^i}. \tag{6}
\]
Indeed \(\Theta_q/u=(\Theta_{q^2}/u_1)^2 (u_1/u)^2\), and
iteration converges in the \(s\)-adic topology.

As a series in \(u^2\), the coefficient at index \(j\) of
\(u_i/u_{i-1}\) is a polynomial in \(t\) of degree at most
\(2^{i-1}j\). This follows successively from the displayed recurrence
by solving \(u_i/u_{i-1}=1+t^{2^{i-1}}u_{i-1}^2(u_i/u_{i-1})^2\).
After the \(2^i\) power in (6), a positive index \(j\) must be
at least \(2^i\), so the degree is at most \(j^2/2\).
This bound is preserved in products since the sum of squares
is at most the square of the sum. Inverting \(s=uH(t,u^2)\)
by coefficient comparison gives \(u=s+\sum_{j>0}a_j s^{2j+1}\)
with \(a_j\) of weight at most \(j/2\), using the same bound for
\(H_j\). Consequently the coefficient of \(s^{2j+1}\) in
\(\Theta_q\) has weight at most \(j^2/2\).

Define \(\mathcal D_\chi\) on odd polynomials in \(s\) by
\(D_d\mapsto\chi(d)\). It extends to series because
\[
 \nu_z\mathcal D_\chi(s^{2j+1})\ge j .
\]
For a proof, let \(\delta f=f(D_5(s))+f(s)\), so
\(\mathcal D_\chi(\delta f)=z\mathcal D_\chi(f)\).
Modulo \(s^{2D+1}\) on odd polynomials at precision \(z^D\),
the functional is well defined for \(D=2^k\). In fact
\(s^{2D}=y^{2D}+y^{-2D}\), so
\(s^{2D}D_d=D_{2D+d}+D_{2D-d}\) has value zero modulo \(z^D\)
as the two indices agree up to sign modulo \(4D\).
Since \(D_5=s+s^3+s^5\), \(\delta^j s\) starts at \(s^{2j+1}\).
This unit triangular basis proves the valuation bound.
It also gives \(\mathcal D_\chi(f(D_a))=\chi(a)\mathcal D_\chi(f)\)
by the polynomial identity \(D_d(D_a)=D_{ad}\) and continuity.

We have \(\Psi=\mathcal D_\chi(\Theta_q)\) by pairing positive
and negative powers of \(y\). Thus \([z^r]\Psi\) has weight at
most \(r^2/2\). The automorphism \(\sigma_a\) on the inverse map
\(u(s)\) replaces \(s\) by the composition inverse \(D_a^{-1}(s)\).
The series (6) in \(u\) has coefficients in \(\mathbf F_2[t]\),
so \(\sigma_a\Psi=\chi(a)^{-1}\Psi\). As \(W\) transforms by the
same character, \([z^r]\Psi/W\) is invariant. Formal division by
\(W\) preserves the weight bound and integrality at finite places.
The \(H_j\) basis in the character proof therefore gives (4).

## Proof of the theta identity (5)

For clarity, work with Laurent series in \(y\) having coefficients
in \(\mathbf F_2((q))\) that converge on every annulus, meaning
\(\nu_q(c_j)+ej\to+\infty\) as \(|j|\to\infty\) for every rational
\(e\). Their valuation at \(e\) is the minimum of those expressions.
It is multiplicative in the additive valuation convention by taking
the finite leading Laurent polynomials, allowing fractional powers
of \(q\). The series \(S_{q^2}\) is of this type by its quadratic
exponents, and satisfies
\[
 S_{q^2}(qy)=q^{-1}y^{-2}S_{q^2}(y),\qquad S_{q^2}(1)=0.
\]
Thus \(S_{q^2}(y)^2/(1+q^\ell y)^2\) again converges on every
annulus. For the zero at 1 this follows by dividing \(S_{q^2}\)
by \(1+y\) via partial sums of Laurent coefficients, which decay
at both ends since their total is zero. The shift law treats every
other zero. The terms of \(X_q(y)S_{q^2}(y)^2\) have valuations at
\(e\) equal to \(2\nu_e(S_{q^2})+|e+\ell|\), so their sum converges.

That sum is symmetric in \(y,y^{-1}\), uses only odd exponents,
and transforms under \(y\mapsto qy\) by \(q^{-2}y^{-4}\), since
\(X_q\) is invariant. These properties determine it up to a scalar.
Indeed the shift law gives \(c_{j+4}=q^{j+2}c_j\) and symmetry
identifies the two odd classes. The same laws hold for \(S_q\).
Finally \(X_q=1/s+O(1)\) near \(y=1\), and the normalized
\(\Theta_q,\Theta_{q^2}\) both have linear coefficient 1 there
in \(s\). This determines the scalar and proves (5).

## Uniform convergence to a single mode

Set \(N=2h\). For each \(r\), take the contribution of
\(W z^r t P_r(t)\) to the last expression of (3).
Define \(\ell_r=\lceil\log_2(1+\lfloor r^2/2\rfloor)\rceil\).
In the unscaled section rule (2) of the character proof a term
\(z^v t^e\) after dividing by \(W\) goes to terms
\(z^{v'}t^{(e+j)/2}\) with \(j\ge0\) and \(v'\ge v+j\).
The powers of \(t\) stay positive. After \(\ell_r\) steps a
term of order \(v'\) has exponent at most
\[
 (1+\lfloor r^2/2\rfloor)/2^{\ell_r}+(v'-r)/2
   \le 1+(v'-r)/2.
\]
Consequently the scaled positive vector \(f_r\) at that time,
in \(x=zt\) after dividing by \(W\), has order at least
\(r-1\). A single power of \(z^{-1}\) is allowed at \(r=0\).

Recall the projection \(Q\) and unit \(\beta\) of (3) in the
character proof. For \(N\ge\ell_r\) the contribution to (3)
divided by \(z^N\) is
\[
 \beta^N C_r + O(z^{r+N-2\ell_r}),\qquad
 C_r=\beta^{-\ell_r}z^{1-\ell_r}[x]Q f_r .
\]
Indeed \(W\) has constant 1 and \(x=z\Delta(q)\) starts at \(zq\).
The projection formula for exponent zero is valid with an error
of order zero. The constants \(C_r\) have order at least
\(r-\ell_r\), hence sum to a Laurent series \(C\).
For \(N<\ell_r\) the actual normalized contribution has order
at least \(r-N\), while the proposed main term has order at least
\(r-\ell_r\). Both are at least \(r+N-2\ell_r\).

For all \(r\ge0\), \(r-2\ell_r\ge-4\). Check \(r=0,\ldots,9\)
directly. Thereafter \(1+\lfloor (r+2)^2/2\rfloor\le
2(1+\lfloor r^2/2\rfloor)\) proves it by induction in steps of two.
We conclude
\[
 (1+z)\frac{\Gamma_h(z^2)}{z^{2h}}
       = C(z)\beta(z)^{2h}+O(z^{2h-4}).
\]
Since the left side divided by \((1+z)\beta^{2h}\) is an even
series with constant 1, taking arbitrarily large \(h\) shows
\(C/(1+z)=B(z^2)\) for a unit \(B\). This proves (1).

The result supplies signed residue classes, with no restriction on
the magnitude of \(X\) within a class. At the first nonzero modulus
each class still contains exponentially many possible indices.
The bound in (1) controls about \(h\) further series coefficients.
An individual index selected solely by congruence would require
a modulus on the order of \(2^h\).
For a fixed linear evolution across heights, the [rank argument](rank.md)
gives a nearly full finite Hankel rank in the additive index and
unbounded rank in the log index for the complete parity sequences.

## Checks

[The program](check.py) verifies the degree bound through \(q^{511}\)
and \(z^{31}\) by direct Lambert and triangular series. It compares
the weighted theta expression with signed paths at three heights,
the unrestricted and palindrome transforms at six heights, and the
two exact orders at all heights 2 to 16. An independent matrix
calculation gives the same \(\beta\bmod z^{13}\) as the ratio of
heights 16 and 15. With binary coefficients packed low bit first,
the unit is 0x6f3, the normalized series at the large height is
0x135b and the 16-entry class table in the log index is 0xe256.
Run from the common-power directory with Python 3.

~~~sh
nice -n 19 python3 -B pal-dyadic/check.py
~~~
