# An 89-bit factorial resultant and a lower bound for local probes

The determinant below would identify up to two prime labels among the
[4,798,678 survivors](proth_eta_band34.md). Even its residue modulo 9
distinguishes an odd number of prime hits from an even number. The
entire set of local polynomial reductions through degree
\(2^{332192807}-1\), at 56 ternary digits, can miss that parity bit.
The lower bound applies to access by local reductions of a hidden
power. A method using the factorial formula directly could bypass it.
[Replay](proth_eta_resultant.py)

## The integer to project

Write \(m=332192807,\ W=2^m,\ n_t=1+Wh_t,\ h_t=2+3t\),
\(0\le t<2^{26}\). Let \(P\) be the product of a nonempty subset of
survivors and put \(F=(W-1)!\). The labels are pairwise coprime.
A common prime factor would divide a nonzero difference of multipliers,
which is smaller than \(2^{28}\), and every prime factor exceeds \(2^{34}\).

A prime dividing a composite label is smaller than \(W/64\) since its
cofactor exceeds \(2^{34}\). If its exponent is at least two, the
prime is below \(2^{166096418}\), so its multiples in the factorial
alone supply more than \(m+28\) copies. A prime label is larger than
\(W\). Therefore
\[
 C=\gcd(P,F)=\prod_{n_t\ \mathrm{composite}} n_t,\qquad
 D=P/C=\prod_{n_t\ \mathrm{prime}}n_t .
\]
Both products are 1 modulo \(2^m\), so their first \(m\) binary digits
are independent of which labels are prime.

For any positive \(E\), let \(g=\gcd(P,E)\). The map
\(\zeta\mapsto\zeta^E\) sends the \(P\)-th roots of unity onto the
\(P/g\)-th roots with multiplicity \(g\). Since \(P/g\) is odd,
\[
 R(E)=\operatorname{Res}_X(X^P-1,X^E+1)
      =\prod_{\zeta^P=1}(1+\zeta^E)=2^g.
\]
Equivalently this is the determinant of multiplication by \(1+X^E\)
in the cyclic algebra with \(X^P=1\). Every \(n_t\) is \(-1\bmod 3\).
Thus \(R(F)\bmod9\) is 2 for an even number of composite labels and
5 for an odd number. Compare with \(2^P\bmod9\) to read prime parity.
Ordinary Euclidean reduction of the second polynomial first needs the
exponent \(F\bmod P\). This is zero for an empty prime set and
otherwise a positive multiple of \(C\).

## How much local information is lost?

Suppose at least one label \(p\) is prime. Given \(P\), consider
an unknown exponent \(E\) accessible through arbitrary queries
\[
             X^E\bmod Q(X) \quad\text{over } \mathbb Z/3^{56},
 \qquad Q\text{ monic},\quad \deg Q<W.
\]
There is a second positive multiple \(E'\) of \(F\) giving **all the
same answers as \(F\)**, with \(R(E')\ne R(F)\bmod9\). This covers
adaptive queries, nonunit roots, repeated roots, and lower ternary
precisions. By Cayley–Hamilton it also covers the entries of \(A^E\)
for any square matrix of dimension below \(W\) over this ring.

Indeed every prime label \(p=17\bmod24\) has
\((3/p)=-1\), hence \(3^{(p-1)/2}=-1\bmod p\). Thus
\(W\mid\operatorname{ord}_p(3)\). In particular every irreducible
factor of \(X^P-1\) in characteristic three with some root
\(\zeta^F\ne1\) has degree at least \(W\). Its root order divides
\(P\) and fails to divide \(F\), so it contains a prime label, and
a degree-\(d\) root has order dividing \(3^d-1\).

For the unrestricted queries define
\[
 L_1=3^{\lceil\log_3 W\rceil}
         \operatorname{lcm}_{1\le d<W}(3^d-1),\qquad
 L_a=3^{a-1}L_1 .
\]
Each \(L_a\) is coprime to \(D\). For every such \(Q\), in the quotient
by \(Q\) one has
\[
                X^{aW}(X^{L_a}-1)=0\bmod 3^a .               \tag{1}
\]
At \(a=1\) the power \(X^W\) handles the zero root. The lcm handles
each nonzero root, and the initial power of three covers all
multiplicities by Frobenius. For the inductive step multiply (1) by
\(X^W(1+X^{L_a}+X^{2L_a})\), which vanishes modulo 3 by the base
case. This proves (1) through \(a=56\).

Select \(k>0\) divisible by \(D/p\) with \(kL_{56}=-1\bmod p\).
Such a \(k\) exists by coprimality. Set \(E'=F(1+kL_{56})\).
As \(F\ge56W\), equation (1) gives \(X^{E'}=X^F\bmod Q\) at the
full precision. But \(\gcd(P,E')=Cp\), which flips the parity signal.
The argument makes no restriction on the total number of small
queries. Its premise is that the exponent is supplied through them.

## Decoding at most two labels

Use \(M=3^{55}\) and obtain \(R(F)\bmod 3M\), an **89-bit** quantity.
The order of 2 modulo \(3^{s+1}\) is \(2\cdot3^s\) since
\(v_3(4^{3^j}-1)=j+1\) by lifting the exponent. Starting with the odd
exponent class, try the three lifts at each precision to recover
\(C\bmod 2M\). Compute
\[
     D=PC^{-1}\bmod M,\qquad
     u=(D-1)W^{-1}\bmod M .
\]
Pad the prime multipliers with zeros to give \(h_1,h_2\).
Their sum \(A\) and product \(B\) satisfy
\[
       A+WB=u\bmod M,\quad
       0\le A\le2^{29},\quad 0\le B\le2^{56}.
\]
Write \(S=2^{27},\ T=2^{56}\). The possible \((SA,B)\) lie in the
square \([0,T]^2\) and in the coset \((Su,0)+\mathcal L\). Here
\(\mathcal L\) is the lattice of \((Sx,y)\) with \(x+Wy=0\bmod M\).
The following rows form a basis, verified by the congruence and
determinant \(SM\).

~~~
b1 = (99664850455625728, -30900201285356674)
b2 = (16634108092350464, 229771874036741245)
~~~

The squared Gram–Schmidt lengths divided by \(2T^2\) are
1.048467 and 4.848684, rounded down. Both exceed 1 by exact integer
comparison. Thus the square's radius \(T/\sqrt2\) is less than half
each orthogonal length. Nearest-plane rounding of
\((Su,0)-(T/2,T/2)\) recovers the unique lattice correction,
first perpendicular to \(b_1\) and then along \(b_1\). Subtract it
from \((Su,0)\) and take the roots of \(x^2-Ax+B\). Extra prime hits
can violate the decoding assumption. A recovered label still needs
the [Proth proof and independent verification](proth_eta.md).

## Checks

* Rebuilding the eligible mask gives \(P\bmod M\) equal to
  134559249698971554168483058. The empty-set reference
  \(2^P\bmod3M\) is 300704772040929106755108401. Computing \(R(F)\)
  at this scale remains open. All 105 synthetic subsets at the full
  exponent decoded successfully, including both extreme positions.
* At \(W=8,\ P=17\cdot41,\ F=7!\), the changed exponent includes
  41 in its gcd. Polynomial resultants after monomial reduction give
  2 and \(2^{41}\), hence 2 and 5 modulo 9. All 1,001 lower-degree
  comparisons agreed, including every monic polynomial of degree
  1 through 3 modulo 9. The five degree-eight irreducible factors of
  \((X^{41}-1)/(X-1)\) over \(\mathbb F_3\) each separated the two
  powers, attaining the bound at this scale.
* At \(W=32\), the factorial gcd kept 65 and 161 and excluded 257
  and 353. The four individual polynomial resultants and 100 other
  odd sizes agreed with the integer gcd identity.

~~~sh
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_eta_resultant.py --archive
~~~

Omit --archive to skip rebuilding the eligible mask.
