# Sharing the quarter-power calculation across seeds

One universal integral basis removes the Hermite normal form step
from the [shared polynomial algorithm](proth_eta_quarter.md).
On its central divisor interval a fixed linear combination of those
basis vectors gives a certified short relation for at most
\(\max(2,d)\) seeds at bidegree \((d,d)\).

Changing coordinates before caching still leaves more than
\(2^{83048207}\) different global polynomials in the original
operands. A separate bound below treats local polynomials. These
counts apply to covering seeds by short relations under the stated
norm and divisibility test. Computing the total parity implicitly,
without producing such a cover, remains open.
[Finite checks and timings](proth_eta_sharing.py)

## One central interval

Use the notation of the [quarter-power proof](proth_eta_quarter.md).
Put \(m=332192807,\ W=2^m,\ L=3\cdot2^{26}\) and write
\[
 WL=\tfrac32\,2^{2n},\qquad n=166096417,\qquad K=(n+1)/2=83048209.
\]
Take \(B=2^r>L,\ M=W/B=2^\mu,\ S=2^{n-r}\), with \(S\ge8\).
All tabulated parameters satisfy these conditions. Use
\(S\le j<2S\), giving the norm scales \(J=4S,\ Y=3S\).
All \(B/2\) odd seeds \(0<x<B\) enter the geometric search since
\((x+BS)^2<1+W(L-1)\).
Set \(z=x^{-1}\bmod B,\ k=(xz-1)/B\), and
\[
 a=x+Bj,\qquad b=z+By,\qquad F_x=k+zj+xy+Bjy.
\]
We need \(F_x=Mh\) for the permitted multipliers \(h\).
For \(P\in\mathbf Z[j,y]\) of \(y\)-degree at most \(d\) use
\[
 \|P\|=\sum |P_{ij}|J^iY^j,\qquad
 \nu_x(P)=v_2\left(a^dP\left(j,\frac{Mh-k-zj}{a}\right)\right),
\]
where polynomial valuation means the minimum coefficient valuation.
Taking \(d\) larger than necessary leaves \(\nu_x\) unchanged since
\(a\) has odd constant term. The certificate is
\(\|P\|<2^{\nu_x(P)}\). Removing integer content preserves it.

## A universal basis

Let \(\mathcal P_e\) be the integral polynomials of bidegree at
most \((e,e)\). The saturated lattice equals
\[
 \sum_{e=0}^d M^e F_x^{d-e}\mathcal P_e .
\]
Indeed it contains the original boundary generators, and the term
at \(e=d\) contains \(M^d\mathcal P_d\). Conversely, modulo \(M^d\)
each \(\mathcal P_e\) has basis
\(F_x^{e-i}E_i,\ 0\le i\le e\), where
\(E_i=\{1,y,\ldots,y^i,jy^i,\ldots,j^iy^i\}\).
This follows from the odd determinant in the quarter-power proof.
Multiplying by \(M^eF_x^{d-e}\) therefore produces combinations of
the original generators.

For the fixed form \(j+y\), the same boundary basis before its
row multipliers is unimodular over the integers. Substituting
\(j=-y\) gives the monomials through degree \(2e\) with signs.
The kernel consists of \((j+y)\mathcal P_{e-1}\), which gives the
claim by induction. Apply the change of variables
\[
 U_{x,d}(H)=(z+By)^d H\left(j,\frac{k+xy}{z+By}\right).
\]
Its inverse uses numerator \(zy-k\) and denominator \(x-By\)
since \(xz-Bk=1\). It sends
\((j+y)^{d-e}\mathcal P_e\) onto
\(F_x^{d-e}\mathcal P_e\). Thus the images of
\(M^e(j+y)^{d-e}E_e\) are an integral basis. The replay builds these
images directly and then applies the usual column scales.

### Summing the low bits

Reflection sends \((x,z,k)\) to \((B-x,B-z,B-x-z+k)\), which is
identical modulo 2. Every coefficient of the transported basis is
an integer polynomial in those three inputs for fixed parameters.
Consequently the XOR over all seeds of any fixed function of the
unscaled basis modulo 2 is zero, since the reflection has no fixed
odd seed. The required histogram can have odd parity.

At \(m=25,\ T=256,\ r=11,\ S=64\), direct factorization gives
just one pair in this interval, \((137429,155773)\) at label 212.
Its seed is 213. The triples \((213,125,13)\) and \((629,1501,461)\)
even agree modulo 32, so the transported bases have the same low
five bits at every degree. Their actual seed contributions differ.
This rules out recovering all seed contributions from that truncation.

### How often a fixed combination works

Suppose \(U_{x,d}(H)\) passes the certificate on a set of seeds.
If \(j+y\) divides \(H\), remove it and decrease \(d\) by one.
This divides each image by \(F_x\), preserving the certificate
by the [exceptional division argument](proth_eta_quarter.md) at \(h=0\).
A nonzero constant cannot pass. Continue with \(H(j,-j)\ne0\).

Write \(\nu\) for the largest valuation among the covered seeds.
At \(h=0\) the cleared image equals \(H(j,-j)\) exactly,
since \(z+By=1/a\). Thus its 1-norm at scale \(J\) is at least
\(2^\nu\). On the other hand, the coefficient of \(y^d\) in
the image is \(B^dH(j,x/B)\). If \(d+1\) covered seeds are spaced
by at least \(\delta\), ordinary Lagrange interpolation in the
second variable evaluated at \(-j\) gives
\[
 \|H(j,-j)\|_J
 <\frac{2^\nu}{d!}\left(\frac{2(J+1)}{\delta Y}\right)^d .
\]
Indeed the ordered interpolation denominators on the integer seeds
are at least \(\delta^d i!(d-i)!\), and each numerator factor
\(-Bj-x_\ell\) has norm at most \(B(J+1)\).
For \(d\ge2\) take \(\delta=2\). Then
\((J+1)/Y<\sqrt2\) and \(d!\ge2^{d/2}\), a contradiction.
For \(d=1\) even two seeds spaced by 4 are impossible.
This proves the stated bound on reusing the same combination.

## Low-bit interpolation

For the next two bounds, consider \(N\ge D+1\) distinct residues
modulo \(2^r\), with \(N\ge2^{r-q}\) and integer \(q\ge0\).
Order the residues by their bits from low to high. Select entries
of ranks \(\lfloor iN/(D+1)\rfloor,\ 0\le i\le D\), starting at rank 0.
Each class modulo \(2^s\) is an interval in this ordering. At
\(s=q+t,\ t\ge1\), it contains at most \(2^{r-s}\) points for
\(s\le r\), hence at most \(\lceil(D+1)/2^t\rceil\) selected points.
At greater depths there is at most one. Counting other points in the
same class at each depth gives, for every selected \(x_i\),
\[
 v_2\left(\prod_{\ell\ne i}(x_i-x_\ell)\right)
 \le qD+\sum_{t\ge1}\lfloor D/2^t\rfloor <(q+1)D
 \quad(D\ge1).
\]

## Sharing a polynomial in the original operands

Convert a local certificate \(P\) to the primitive integral polynomial
\(G(a,b)=cP((a-x)/B,(b-z)/B)\), up to sign. Clearing denominators
and removing content gives \(c=2^s/g\) for integers \(s,g\ge0,\ g>0\),
so \(|c|\le2^{v_2(c)}\). Put \(R=2BS=2^{2K}\).
Since \((R+x)/B\le J,\ (R+z)/B\le Y\), the 1-norm of \(G\) at
scales \(R,R\) is less than \(2^{v_x}\). Here \(v_x\) is the
coefficient valuation of the expansion below after translating
\(a=x+Bj\), with \(v=\deg_bG\).
\[
 a^v G(a,(1+Wh)/a)=\sum_u W^u h^u Q_u(a).
\]

Take the first \(u\) with \(Q_u\) nonzero modulo 2. Such a term
exists since replacing \(Wh\) by a formal variable gives an
invertible substitution over the rational function field in \(a\).
Let \(D\) be the difference of the highest and lowest odd-coefficient
exponents of \(Q_u\). Each such exponent has the form \(v+s\)
for a diagonal offset \(s=i-j\) of \(G_{ij}\).
On that diagonal the polynomial
\(\sum_{i-j=s} G_{ij} (1+t)^j\bmod2\) starts at \(t^u\).
After removing the factor \((1+t)^{\max(0,-s)}\), its degree is
the largest \(\min(i,j)\) at an odd coefficient, hence at least \(u\).
One extreme offset has \(|s|\ge D/2\), so
\[
 2^{mu+KD}\le R^{2u+D/2}\le \|G\|_{R,R}<2^{v_x}.
\]
It follows that **every coefficient** of \(Q_u(x+Bj)\) is divisible
by a power of two strictly greater than \(2^{KD}\).

The multiplicity \(e\) of \(X=1\) in \(Q_u\bmod2\) is at most \(D\)
after discarding its initial monomial. The coefficient of \(j^e\)
in \(Q_u(x+j)\) is odd. Scaling \(j\) by \(B\) gives valuation
\(re\le rD\). Thus \(D=0\) is impossible and **\(r>K\)** is necessary
even for a single short relation at these scales.

If \(G\) covered at least \(2^{r-K+1}\) seeds, take all their
lifts \(a=x+Bj\bmod 2^{r'}\) for sufficiently large \(r'\).
Every lift satisfies \(v_2(Q_u(a))>KD\). This step also permits
interpolation when the original number of seeds is below \(D+1\),
or when \(r<K\). Apply the low-bit lemma with \(q=K-1\) to these
lifts. Divide \(Q_u\) by the monic product of the \(D+1\) linear
factors at the selected points. The remainder has degree at most
\(D\). Its interpolation formula has even coefficients because
every numerator value has valuation above \(KD\) and every denominator
has valuation below \(KD\). Reducing modulo 2 would then force
\((X+1)^{D+1}\mid Q_u\), impossible. Hence a single \(G\) covers
fewer than \(2^{r-K+1}\) seeds. Covering all odd seeds requires
more than \(2^{K-2}=2^{83048207}\) primitive global relations.

Using only \(R=BS\) gives a weaker version with valuation threshold
\((K-\tfrac12)D\). Taking \(q=K-2\) still forces more than
\(2^{83048206}\) global relations.

### An explicit family within a factor four

For either sign \(\epsilon=\pm1\), all \(2^{r-K-1}\) seeds
\(x=\epsilon\bmod 2^{K+1}\) share \(G=a+b-2\epsilon\).
Indeed \((x-\epsilon)^2=0\bmod B\), so \(z=2\epsilon-x\bmod B\).
The local line \(G/B=j+y+c\) has \(c\in\{0,1,2\}\).
Its valuation is at least \(2K+2-r\) by
\(aG=(a-\epsilon)^2+Wh\), while its norm is at most
\(7S+2<8S=2^{2K+2-r}\). All the corresponding blocks are empty,
since the line cannot vanish at positive \(j,y\).

## Sharing a local polynomial or the identical lattice

Write \(\gamma\) for the minimum coefficient valuation on polynomials
in \(j\), extended to fractions by subtraction. For
\(f_x(j)=-(k+zj)/(x+Bj)\), the coefficient of \(j\) in its power
series is \(-1/x^2\). The denominators have odd constant terms,
so all series coefficients of a difference have valuation at least
its \(\gamma\). For distinct seeds,
\[
 \gamma(f_x-f_{x'})\le v_2(x^2-x'^2)\le r+1.
\]
If the two unscaled lattices were equal, \(M^{d-1}F_x\) would belong
to the second lattice. At \(y=f_{x'}\) this requires
\(\gamma(f_x-f_{x'})\ge\mu\), contradicting \(\mu>r+1\).
Thus all \(2^{r-1}\) lattices are different even though they share
the universal basis construction.

For a fixed primitive local polynomial \(P\) of \(y\)-degree \(v\),
put \(p=\lfloor\log_2Y\rfloor=n-r+1\). A certificate implies
\(\gamma(P(j,f_x))>pv\) by the cost \(Y^v\) of its top term.
Degree zero cannot pass. Map each seed to the representative
\(w=\pm x\bmod B\) with \(w=1\bmod4\). Each representative comes
from at most two seeds. For distinct representatives
\(v_2(x^2-x'^2)=1+v_2(w-w')\).
If a polynomial covered at least \(\max(2v+1,2^{r-p+3})\) seeds,
apply the low-bit lemma to the representatives with \(D=v,\ q=p-2\).
Interpolate \(P\) in \(y\) at the corresponding rational functions
\(f_x\). Each Lagrange denominator has valuation below \(pv\),
including one extra bit per difference. Each numerator polynomial
has integral coefficients in the valuation ring, and each value
has valuation above \(pv\). This would make every coefficient of
\(P\) even, contradicting primitivity.

At these [sufficient seed widths](proth_eta_quarter.md),
\(2^{r-p+3}>2d\). The lower bound for the number of distinct local
relations is therefore strictly greater than \(2^{p-4}\).

| Degree | Seed width \(r\) | Exponent \(p-4\) | Empty seeds per sign, exponent |
|---:|---:|---:|---:|
| 1 | 110,730,960 | 55,365,454 | 27,682,750 |
| 2 | 102,213,197 | 63,883,217 | 19,164,987 |
| 8 | 89,781,868 | 76,314,546 | 6,733,658 |
| 128 | 83,530,179 | 82,566,235 | 481,969 |
| 1,024 | 83,109,363 | 82,987,051 | 61,153 |
| 12,885 | 83,057,892 | 83,038,522 | 9,682 |

## Replay

~~~sh
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_eta_sharing.py
~~~

The direct bases matched the original construction in all 64 small
cases, with 64 different Hermite forms. A rank-9 calculation over
512 seeds gave 465 global polynomials, 483 local polynomials and 512
universal-basis combinations after normalizing sign and content.
Two explicit lines each removed 16 seeds. The replay also checks
500 interpolation sets including 286 lifted sets, and 500 rational
function distances.

Median CPU microseconds from three low-priority trials on the
planted \(m=259\) block, with scaling and reduction included in
the last column, were

| Rank | Basis | Setup | Through LLL |
|---:|---|---:|---:|
| 9 | Hermite form | 143 | 1,797 |
| 9 | Transported | 91 | 3,027 |
| 25 | Hermite form | 5,057 | 134,698 |
| 25 | Transported | 463 | 68,012 |

The basis choice changes the work of reduction. These timings
measure one block and exclude extraction and the larger search.
