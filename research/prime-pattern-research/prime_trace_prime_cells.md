# Prime counts in the two local trace signs

## Result under Dirichlet GRH · 2026-12-19

On any fixed [rounded grid](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcycle.md)
draw the common anchor uniformly. At each slot use the two
[prefix-28 numerators](prime_trace_zero.md)
\[
    i=\lfloor 2^{28}(N_e+1)/X\rfloor,\qquad
    A_i=U_{i+1}-U_i,\qquad B_i=(U_{i+1}+U_i)/3 .
\]
Call the ordered pair of their Jacobi symbols a cell. Give the
entire vector of prefix indices. Optionally give the anchor
residue modulo the product \(P\) of the sixteen additional
primes from 1151 through 1259. This supplies the ordinary
sieve results and residues at every slot.

Before using any trace signs, designate preferred cells at
each slot using this public information and independent coins.
Under Dirichlet GRH, if at most half of the locally attainable
unit cells are preferred at every surviving slot, the chance
of **any preferred prime anywhere on the grid is below .459**.
For a quarter of the cells the ceiling is **.2295**. This
counts every preferred prime even when the ranking would
never test it. Correlations between slots are unrestricted.

The criterion below handles forced signs. In particular, if
the product sign varies at a slot, an ordered list of two
different cells with the same product sign takes exactly half
of the support. Either individual cell takes at most half.
The proof does not require both individual signs to vary.
The arithmetic of the indices determines whether the product
sign varies and must be checked separately.

## Local unit support including the wheel

Write \(X=2^{332192808},\ K=2^{166096853}\),
\(N_e=C_e+ma,\ 0\le a<K\), where \(m=2^{166094358}W\)
with \(W\) the odd primorial through 1129. Take \(u=1\)
for the original wheel or \(u=P<2^{165}\) for the refined
observation and put \(m'=mu\). Fix \(a=b\bmod u\).
At this slot the label has class \(c=C_e+mb\bmod m'\).
If this class is imprimitive then the label has a divisor
at most 1259 and contributes no prime. Otherwise \(c\) is
seven modulo 24 and one modulo \(W\).

The identities \(A_iB_i=V_{2i+1}\) and
\(3B_i^2-A_i^2=2\) follow from
\((2+\sqrt3)^j=U_j+\sqrt3 V_j\). Both numerators are
positive odd integers, since \(U_j\bmod 2\) alternates.
They are coprime. For \(T=A_i,B_i\) let \(s_T\) be the
positive squarefree part, retaining just primes with odd
valuation, and let \(d_T\) be the part of \(s_T\) coprime
to \(m'\). On labels coprime to \(A_i B_i\), reciprocity
gives
\[
    (T/N_e)
       =(-1)^{(s_T-1)/2}
         \prod_{\substack{p\mid s_T\\p\mid m'}}(c/p)
         \prod_{p\mid d_T}(N_e/p).                         \tag{1}
\]
In the original wheel the first product is one. The
refined version uses the actual extra residues.

Call a coordinate active if \(d_T>1\). If it is inactive,
(1) specifies its one possible unit sign. Every active
coordinate can take either sign, independently of the
other coordinate in the complete set of unit residues,
because their outside prime supports are disjoint. This
is CRT on units modulo \(\operatorname{lcm}(m',4A_iB_i)\)
above the class \(c\). Primes occurring to even powers
impose a unit restriction but no sign. Denote the resulting
support by \(\mathcal S\) and its size by
\[
        \kappa=2^{[d_{A_i}>1]+[d_{B_i}>1]}\in\{1,2,4\}.
\]
Each supported cell has equal multiplicity in that complete
unit group. A short physical interval need not fill out
the group. The prime count on the physical interval follows
from a different estimate below.

A pair of different cells in \(\{\pm1\}^2\) fixes exactly
one of the first coordinate, second coordinate or product.
If that character is active it selects half of
\(\mathcal S\). Otherwise it selects all or none. By
coprimality the product is active exactly when at least
one coordinate is active. With just one active coordinate,
two cells fixing the forced coordinate to its actual value
can take the entire prime main term. With two active
coordinates every distinct pair takes half.

## Compositum and endpoint errors

Use the abelian extension
\[
       F=\mathbb Q(\zeta_{m'},\sqrt{A_i},\sqrt{B_i})
                \ \subseteq\ \mathbb Q(\zeta_M),
       \qquad M=\operatorname{lcm}(m',4A_iB_i).
\]
Indeed the discriminant of each quadratic field divides
\(4s_T\), which also covers a trivial square class.
The restrictions of automorphisms above \(c\) to the two
square roots give exactly the signs (1), by the quadratic
characters of those fields. CRT realizes every supported
pair in the larger cyclotomic field. Their restrictions
to \(F\) are distinct, and the actions on the three
generators determine the entire automorphism. Hence
\([F:\mathbb Q]=\kappa\varphi(m')\). Each supported
pair over \(c\) specifies a singleton Frobenius class,
including when the two square roots add no degree.

Every prime label is unramified here. It exceeds every
wheel prime. The [trace order argument](prime_trace_zero.md)
excludes divisibility of \(V_{2i+1}\) by a prime label,
so it is also coprime to \(A_iB_i\). This step matters
because a raw numerator can exceed its label. Every zero
Jacobi answer on either coordinate has prime mass zero.

The tower discriminant identity bounds the log root
discriminant of \(F\) by that of the containing cyclotomic
field, hence by \(\log M\). We have \(m'<2^{166096113}\),
\(2i+1\le469762049\), and
\(A_i B_i=V_{2i+1}<(2+\sqrt3)^{2i+1}\). Consequently
\[
      \log_2 M \le 166096113+2+1.9\cdot469762049<2^{30}.
\]
Dirichlet GRH supplies the required Dedekind zeta
hypothesis since \(F/\mathbb Q\) is abelian. Apply
the [same explicit singleton Chebotarev estimate](quadratic_line_radius_strip_grh.md)
at each endpoint \(X/2<y<X\). Its absolute error is
at most
\[
 \sqrt y\left[\frac{\log y}{8\pi}+\frac1{4\pi}
       +\frac6{\log y}+
       \left(\frac1{2\pi}+\frac3{\log y}\right)\log M\right]
            < 2^{28}\sqrt X .
\]
Use \(2^{27}<\log y<2^{28}\) and
\(2^{24}+1+2^{30}/5<2^{28}\).
[Grenié–Molteni bound in Lee, Appendix A, equation (39)](https://arxiv.org/pdf/2301.13457v2#page=24)

Partition the integer anchors by the entire vector of
prefix indices. There are fewer than \(2^{52}\) intervals
by adding the cuts from the \(2^{24}\) monotone indices.
For one such interval \(I=[a_0,a_1)\) with integer
endpoints take \(y_j=C_e+ma_j-1\). These endpoints
enforce the precise half-open anchor interval even when
a label lies at a cut. The physical size bounds also
hold at the right endpoint \(a_1=K\) in the enlarged
range \((X/2,X)\).

For one supported cell \(\sigma\), the probability of
\(a\in I,\ a=b\bmod u,\ N_e\) prime and local cell
\(\sigma\), normalized by the full \(K\), is
\[
     \frac{\operatorname{Li}(y_1)-\operatorname{Li}(y_0)}
          {K\kappa\varphi(m')}+\epsilon,\qquad
          |\epsilon|<2^{-420}.                             \tag{2}
\]
The error is \(2^{29}\sqrt X/K\) before strict rounding.
There is no cost proportional to the number of residue
classes in the containing field of conductor \(M\).

## Whole-grid accounting

Let \(L_{I,b}\) count actual anchors in \(I\) congruent to
\(b\bmod u\), so \(|L_{I,b}-|I|/u|\le1\).
Bound the integral in (2) between \(m|I|/\log X\) and
\(m|I|/\log(X/2)\). On replacing \(|I|/u\) by \(L_{I,b}\)
the absolute error stays below \(2^{-419}\) per supported
cell, since \(m'/\varphi(m')<13\). The latter follows
from \(m/\varphi(m)<12.59690\) and the additional factor
at most \(\exp(16/1150)\).

At each \((I,b,e)\) let \(\mathcal T_{I,b,e}\) be the
publicly designated cells. Define
\[
 B=\sum_{I,b}\frac{L_{I,b}}K
       \sum_{\substack{e\\(C_e+mb,m')=1}}
         \frac{|\mathcal T_{I,b,e}\cap\mathcal S_{I,b,e}|}
              {\kappa_{I,b,e}} .
\]
For the count \(H_*\) of preferred primes,
\[
   \frac{m'}{\varphi(m')\log X}\, B-2^{-176}
   \ \le\ \mathbb E H_*
   \ \le\ \frac{m'}{\varphi(m')\log(X/2)}\, B+2^{-176}.
                                                               \tag{3}
\]
The accumulated error uses fewer than
\(2^{52+165+24+2}\) interval, residue, slot and sign
choices. For \(u=1\) the analogous error is below
\(2^{-341}\). These are additive estimates on the full
draw, including arbitrarily short endpoint cells.

If the preferred fraction of support is everywhere at
most \(\eta\), each slot has exactly \(\varphi(u)\)
admissible classes \(b\) because \(m\) is a unit modulo
\(u\). Summing first over intervals gives
\[
       B\le\eta\,2^{24}\varphi(u)(1/u+1/K).
\]
Since \(m'/\varphi(m')=(m/\varphi(m))u/\varphi(u)\),
the sieve density cancels. Thus
\[
 \Pr(H_*\ge1)\le
      \eta\,2^{24}\frac{12.59690}{332192807\log2}
                         (1+u/K)+2^{-176}.
\]
With \(\log2>.69314\), the bounds in the opening
paragraph follow. If some slots lack the required active
sign, use their actual support fractions in (3).

This argument allows arbitrary subsequent ranking within
the preferred sets. A rule that also selects outside them
must account for those additional proposals. The count
uses Dirichlet GRH throughout the prime estimates. It
requires no physical computation of a squarefree part,
no empirical independence assumption and no hardware
trial.
