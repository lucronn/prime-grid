# Joint Lucas readouts from raw root groups

The primitive sign in the [powered Lucas test](proth_diffusion_fareyfrobenius.md)
has an exact joint version. For any subset of the pool and any positive
powers \(j_i\),
\[
 \operatorname{disc}\left(\prod_i\Phi_{n_i^{j_i}}\right)
   =(-1)^{\#\{i:n_i\ {\rm prime}\}}\qquad\text{in }\mathbf F_3.
\]
A way to evaluate the left side efficiently would supply the
[parity decoder](proth_diffusion_fareyhash.md). The difficulty is
selecting the primitive roots. Starting with all roots, the group
operations below give only small-prime information, even if we can
observe every discriminant and every pairwise resultant over
\(\mathbf F_3\) after folding inverse pairs.

The [replay](proth_diffusion_fareyjoint.py) gives a **1.450511×**
ceiling for the probability gain from these data under the specified
local comparison. The identities below hold unconditionally.

## Why the primitive product works

Let \(\mu_m\) be the roots of \(X^m-1\) over
\(\overline{\mathbf F}_3\), taking \(m\) odd and prime to three.
The discriminant of a monic squarefree polynomial over
\(\mathbf F_3\) is the sign of Frobenius on its roots.
Indeed if \(V\) is the Vandermonde product, then \(V^3/V=V^2\).

On the primitive roots of order \(m>1\) the permutation is
multiplication by three on the units modulo \(m\). With two or
more distinct prime divisors this has sign \(+1\). By CRT it is
a product action on at least two even-sized sets. At \(m=p^e\)
the sign is \((3/p)\). The unit group is cyclic of even order
and a translation has negative sign exactly when the translating
element is a nonsquare. On the full group \(\mu_m\) the signs of
all primitive strata multiply to \((3/m)\) in Jacobi notation.

Recall \(n_i=1+58\cdot4^u s_i^2,\ u=166096403,\ s_i=3073+6i,\)
\(0\le i<2^{26}\). Every \(n_i=17\bmod24\) has \((3/n_i)=-1\)
and [cannot be a proper prime power](proth_diffusion_fareyfirst.md).
Distinct \(n_i\) have gcd below \(2^{55}\) by the pair identity
below. Equal positive powers would force one index value to
divide the other, so the primitive strata are disjoint.
The product formula follows. In contrast the full \(\mu_{n_i^j}\)
has sign \((-1)^j\), and its difference from
\(\mu_{n_i^{j-1}}\) always has sign \(-1\).

## Folding the resultant

Write \(G_m(X)=(X^m-1)/(X-1)\) and let \(F_m\) be the monic
integer polynomial satisfying
\[
 F_m(X+X^{-1})=X^{-(m-1)/2}G_m(X).
\]
Thus \(F_m\) records one coordinate per inverse pair. For
\(g=\gcd(m,n)\), \(A=m/g,\ B=n/g\), one has the integer identities
\[
 \operatorname{Res}(G_m/G_g,G_n/G_g)=1,\qquad
 \operatorname{Res}(F_m/F_g,F_n/F_g)=(B/A).
\]
Here \((B/A)\) denotes a Jacobi symbol, with value one for \(A=1\).

For coprime \(A,B\), multiplying \(F_B\) over the roots of \(F_A\)
gives
\[
 \prod_{k=1}^{(A-1)/2}
       \frac{\sin(\pi Bk/A)}{\sin(\pi k/A)}.
\]
The absolute value is one because multiplication by \(B\) permutes
the nonzero residues modulo sign. The sign is
\((-1)^{\sum_k\lfloor Bk/A\rfloor}=(B/A)\) by Gauss's lemma
in its odd Jacobi form. To see this parity, reduce \(Bk\) to
\(r_k\in[1,A-1]\) and replace \(r_k>A/2\) by \(A-r_k\).
The replacements give a permutation of the half interval,
and each replacement flips parity. Since \(A,B\) are odd the
floor sum therefore has the parity of the number of replacements.
This is the sign of multiplication by \(B\) on all residues,
by pairing opposite residues, hence the Jacobi symbol by Zolotarev.

For a common divisor, \(F_m/F_g=F_A(D_g)\), where the monic
Dickson polynomial \(D_g\) sends \(X+X^{-1}\) to \(X^g+X^{-g}\).
Composition raises the resultant to the odd power \(g\).
Unfolding squares the resultant. In fact for **any** disjoint
inverse-stable sets of odd-order roots omitting 1 and defined
over \(\mathbf F_3\), the unfolded resultant is one in that field.
The two factors for an inverse pair multiply to the square of
the folded evaluation.

For nested groups the missing identities are
\[
 \operatorname{Res}(F_g,F_n/F_g)=B^{(g-1)/2},\qquad
 \operatorname{Res}(G_g,G_n/G_g)=B^{g-1}.
\]
The quotient at each root equals \(B\). For \(m>1\) the discriminants
are
\[
 \operatorname{disc}(G_m)=(-1)^{(m-1)/2}m^{m-2},\qquad
 \operatorname{disc}(F_m)=m^{(m-3)/2}.
\]
The first follows from the derivative of \(X^m-1\) and
\(G_m(1)=m\). The first discriminant is also
\(F_m(2)F_m(-2)\operatorname{disc}(F_m)^2\), by grouping inverse
pairs. Here \(F_m(2)=m,\ F_m(-2)=(-1)^{(m-1)/2}\), and all the
folded roots are real.

## How much the joint operations can see

Give the algorithm the complete local data at every prime
\(p<2^{29}\), including valuations and unit residues to arbitrary
precision. Write \(n_i=d_i b_i\), where \(d_i\) contains these
prime-power factors in full. The \(b_i>1\) are pairwise coprime.
Use as bases these private \(b_i\) and the small primes other than
two and three. Omit any \(b_i=1\), detectable from the stripped part.
Allow all indices built from these bases by products, powers, exact
division, gcd and lcm. The following construction uses only the
bases modulo 24 and their pairwise Jacobi symbols, given the formal
exponents of each base.

* Start with raw root groups of any such indices. Use Boolean
  operations inside a finite ambient group, setwise products,
  powering and inverse images with the same index family.
  Allow pointwise arithmetic and multiplicative group convolution
  of the indicators over \(\mathbf F_3\), including selection
  by the resulting values.
* Read cardinalities modulo 12 and discriminants and resultants over
  \(\mathbf F_3\) on the resulting sets. Use either raw coordinates
  or fold each inverse pair. These operations may be adaptive.

To prove the closure, group the coordinates of the ambient roots
by coprime base. For a base \(b\), partition them into layers
\(L_0=\{1\}\) and \(L_k=\mu_{b^k}\setminus\mu_{b^{k-1}}\)
for \(k\ge1\). Raw groups are unions of Cartesian products of layers.
Raising to a power containing \(b^e\) and a factor coprime to \(b\)
maps \(L_k\) onto \(L_{\max(k-e,0)}\). Different layers multiply
to the larger layer, with constant multiplicity the size of the
smaller layer. For \(k>0\), \(L_k L_k=\mu_{b^k}\).
The exact multiplicity at \(x\in\mu_{b^k}\) is
\[
 b^{k-1}(b-2+1_{x\in\mu_{b^{k-1}}}).
\]
This follows by subtracting the two smaller-group exclusions and
adding their intersection. The multiplicity is positive even for
composite \(b\). Hence the specified operations preserve unions of
boxes. Counts of raw roots modulo 12 are immediate. For folded
counts modulo 12 one can use the bases modulo 24 instead.

For a nonidentity box indexed by \(m=\prod b^{k_b}\), its
polynomial is the factor of \(F_m\) or \(G_m\) remaining after
removing all boxes for proper coordinatewise divisors. The
discriminant of a union of disjoint boxes is the product of
their discriminants in \(\mathbf F_3\), since cross-resultants
square to one. Thus the given discriminant formulas recover
the individual ones by induction. For incomparable boxes
\(m,n\) use the quotient resultant with \(g=\gcd(m,n)\).
Its product expansion contains the requested pair once and
all other pairs have smaller sum of indices. For \(m\mid n\)
use the nested formula instead. Reversing orientation uses
the degree parities. All divisions are by nonzero field
elements. The singleton 1 contributes \(G_m(1)=F_m(2)=m\)
in the corresponding coordinates. This recovers every pair
resultant. Distinct bases on opposite sides of a Jacobi symbol
are coprime, so multiplicativity finishes the induction.

Here the exponents and inputs to subsequent operations are
selected from the stated observations and prior local data.
A primitive-order filter inside a composite private base,
arbitrary new exponent probes or access to polynomial coefficients
beyond those readouts would require a separate analysis.

## Pair signs at prize size

For \(j>i\), define \(D=(j-i)(3073+3(i+j))\). Then
\[
 n_j-n_i=174\cdot4^{u+1}D,\qquad
 g=\gcd(n_i,n_j)=\gcd(n_i,D).
\]
Both factors of \(D\) are below \(2^{29}\), and \(D<2^{55}\).
This proves the coprimality assertion for the private bases.
Set \(A=n_i/g,\ B=n_j/g,\ 174D/g=2^w c\) with \(c\) odd.
Quadratic reciprocity gives
\[
 (B/A)=(-1)^{w(A^2-1)/8+(A-1)(c-1)/4}(A/c).
\]
The value of \(A\bmod 8c\) needs only \(n_i\bmod 8cg\), a
modulus below \(2^{65}\) supported on small primes. Dividing
the Jacobi symbol by the three known cross terms involving
\(d_i/g\) or \(d_j/g\) gives \((b_j/b_i)\). Signs between
private bases and small primes follow by the same reciprocity
rule and the local unit data. The private bases modulo 24 are
also known, since every removed factor is coprime to six.

## Conditional ceiling and replay

Use the [local posterior cap](proth_diffusion_fareybudget.md)
with \(v=2.2/16670138\) for the 16,670,138 unresolved snapshot.
Assume this cap also conditions on the small-prime unit data used
above. After seeing everything through \(2^{29}\), the marginal
probability is bounded by \(vR\), with
\[
 R=\prod_{\substack{2^{20}<p<2^{29}\\(-58/p)=1}}
       (1-2/(p-1))^{-1}<1.450511 .
\]
The replay bounds each log factor by \(2/(p-3)\) at the lower
endpoint of its [split-prime bin](proth_diffusion_fareymix.py).
Even if all readouts were free, the union bound on the twelve
terminal attempts along the all-failure path is
\(12vR<2.297131\cdot10^{-6}\) under this comparison. Actual
primality is deterministic, and this probability calculation
assumes the stated conditional cap.

The single-thread nice-19 M4 replay took 0.8203 internal CPU
seconds, 1.00 elapsed and 50,200,576 peak resident bytes. An
initial pilot also ran. GPU and Colab use was zero. The checks
covered 903 pairs of integer polynomial resultants including
65 nontrivial intersections, 22 primitive discriminant groups,
27 layer products and power maps and 5,135 direct comparisons
with integer Jacobi symbols. At the full exponent 1,027 pairs
from the original pool passed the reciprocal orientation check,
including 15 nontrivial intersections. The latter checks used
the small-modulus formulas in both directions.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_fareyjoint.py
~~~
