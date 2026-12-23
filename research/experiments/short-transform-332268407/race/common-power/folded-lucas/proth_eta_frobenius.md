# One weighted Frobenius trace across the Proth progression

A single **54-bit field element** identifies the prime positions if
there are at most two. The trace uses two common Frobenius powers,
even when the multipliers have different 2-parts. The modulus can
include all 67,108,864 positions, including composites that share
factors. A second weighting handles any number of primes with at
most 81 traces and a probability of error below \(2^{-78}\).

The full modulus has degree above \(2^{332192859}\). Every analogous
trace on a polynomial over \(\mathbf F_3\) of degree below
\(2^{332192807}\) vanishes, whatever weight is chosen. Direct matrices
at small sizes verify both behaviors. Computing the global trace
quickly remains open. [Replay](proth_eta_frobenius.py)

## Two powers on one polynomial algebra

Use the [Proth progression](proth_eta.md) with
\[
 m=332192807,\quad W=2^m,\quad h_t=2+3t,\quad n_t=1+Wh_t,
 \qquad 0\le t<N=2^{26}.
\]
For a fixed nonempty subset \(I\) of positions define
\[
 L=\operatorname{lcm}_{t\in I}\operatorname{oddpart}(h_t),\quad
 E=2^{m-1}L,\quad E'=2^{28}E,\quad
 H(X)=\prod_{t\in I}(X^{n_t}-1).
\]
For the full interval, this is a product with exponents in arithmetic
progression, of degree \(N+WN(3N+1)/2\).
Over \(K=\mathbf F_{3^{34}}\), set \(A=K[X]/H\) and let
\(\sigma\) be the \(K\)-linear substitution \(X\mapsto X^3\).
It is well defined since \(H(X^3)=H(X)^3\).
Let \(M_T\) denote multiplication by \(T\) in \(A\).

For any weights \(w_t\in K\), put
\(T=\sum_t w_t(X^{n_t}-X)\). The weights may also include positions
outside \(I\) with distinct positive multipliers less than \(W\).
Then
\[
 \boxed{\displaystyle
  2\operatorname{Tr}_{K}\big(M_T(\sigma^{E'}-\sigma^E)\big)
       = \sum_{\substack{t\in I\\ n_t\ \mathrm{prime}}}w_t .}      \tag{1}
\]
Here the trace is the ordinary matrix trace over \(K\). Both powers
use the same algebra, regardless of the weights.

### Which roots contribute?

After extending scalars to an algebraic closure, reduction modulo the
nilradical \(J\) identifies the algebra with functions on the distinct
roots of \(H\). The substitution acts there by pulling back functions
along \(\zeta\mapsto\zeta^3\). For \(e>0\) its \(e\)-th iterate takes
\(J^s\) into \(J^{3^e s}\) for \(s>0\), since each vanishing order at
a root is multiplied by \(3^e\). Multiplication by \(T\) preserves
every such ideal. Hence the nilpotent layers contribute zero trace,
even if a root occurs on many labels. On the reduced algebra the
trace of \(M_T\sigma^e\) is the sum of \(T(\zeta)\) over the roots
fixed by that iterate.

For a root of order \(d\mid n_t\) the orbit length is
\(\operatorname{ord}_d(3)\), taking length 1 for \(d=1\). All
\(n_t=17\bmod24\). If \(n_t\) is prime then 3 is a nonsquare, so
\[
 \operatorname{ord}_{n_t}(3)=2^{m+v_2(h_t)}u,
 \qquad u\mid\operatorname{oddpart}(h_t).
\]
Every nontrivial root for this label is fixed at \(E'\) and moves at
\(E\), since \(h_t<2^{28}\).

For a composite \(n_t\) and any prime \(\ell\mid n_t\), put
\(s=\min(m,v_2(\ell-1))\). Both \(\ell\) and \(n_t/\ell\) exceed
one and are 1 modulo \(2^s\). Hence
\[
     2^{2s}<n_t<2^{m+28},\qquad v_2(\ell-1)\le166096417 .
\]
The same bound holds for the 2-part exponent of the order at
**every prime power** \(\ell^j\mid n_t\), since that order divides
\(\ell^{j-1}(\ell-1)\). Taking least common multiples gives a
2-part strictly below \(2^m\) at every divisor of the composite.
The bound also covers a composite that itself is a prime power.
Thus its orbit lengths divide \(E\) exactly when they divide \(E'\).
In the small controls \(h_t<W\) alone gives \(s<m\), which suffices.

The nontrivial roots of a prime label cannot occur elsewhere. Indeed
\(n_t\mid n_v\) would give \(n_t\mid h_v-h_t\), a difference of
absolute value below \(W<n_t\). Since \(T(1)=0\), sum over all
\(n_t\)-th roots. Orthogonality leaves \(n_t w_t=2w_t\) in
characteristic three. This proves (1). For the alternative constant
weight polynomial \(T=1\), the **unscaled** trace difference gives
the prime count modulo three, since each prime contributes \(n_t-1\).

The same order separation gives an ordinary integer identity. With
\(P=\prod_{t\in I}n_t,\ z=3^E\bmod P\), one has
\[
 \gcd\left(P,\sum_{j=0}^{2^{28}-1}z^j\right)
       =\prod_{t\in I,\ n_t\ \mathrm{prime}}n_t .
\]
At a prime label \(z\) has nontrivial order dividing \(2^{28}\).
At each prime factor of a composite \(z\) has odd order, so the
geometric sum is a unit there, including when \(z=1\).

## Encoding and recovering positions

Represent \(K=K_0[i]\) for \(K_0=\mathbf F_{3^{17}}\) and
\(i^2=-1\), valid since \(3^{17}=3\bmod4\). Let \(a(u)\) use
the 17 ternary digits of \(u\) as coordinates in the power basis
of \(K_0\). Give position \(t\) weight
\(a(t+1)+i a(t+1)^2\). All labels are distinct and nonzero since
\(N<3^{17}\). For up to two hits pad with zeros, giving elements
\(a,b\). The answer \(s+i v\) gives \(s=a+b,\ v=a^2+b^2\).
Recover the unordered pair as
\[
                  \frac{s\pm\sqrt{2v-s^2}}2 .
\]
Drop zero and convert the power-basis digits back to indices.
Additional hits may cause ambiguous outputs. Every selected label
still requires a Proth proof and independent confirmation.

### A short weight polynomial

Extend the weights to \(u=t+1=1,\ldots,3^{17}-1\). The largest
multiplier \(3^{18}-4\) remains below \(W\), so no extra term can
alias a prime. Set \(Y=X^{3W}\) and
\(B_r(Y)=\sum_{u<3^r}(a(u)+ia(u)^2)Y^u\). Then
\[
 T=X^{1+2W} B_{17}(Y)/Y-X B_{17}(1).
\]
Here \(B_{17}(1)=0\) by summing powers one and two over \(K_0\).
The constant term is zero, so division by \(Y\) is a shift.

For each additional digit \(j\), let \(b\) be its basis element
and \(y=Y^{3^j}\). Keep the count polynomial \(C\) and the two
moment polynomials \(A_1,A_2\) before division by \(Y\). Start at
\((1,0,0)\) and use \(U=1+y+y^2,\ V=y-y^2,\ Z=y+y^2\):
\[
 (C,A_1,A_2)\longmapsto
 (CU,\ A_1 U+bCV,\ A_2 U+2bA_1V+b^2CZ).
\]
This follows by adding \(0,b,2b\) to each encoded element.
The replay carries the two moments already shifted, using
\(Y^{3^j-1}\) to keep every operation polynomial. The 17 updates
describe the weight after obtaining the initial powers of \(X\).
They leave the Frobenius trace to compute.

### Any number of hits

For a query interval \([a,b)\), sample \(s\) uniformly from \(K\) and
use \(G_k(z)=\sum_{j=0}^{k-1}z^j\). Set
\[
        T=X^{n_a}G_{b-a}(sX^{3W})-XG_{b-a}(s).
\]
Equation (1) gives \(\sum_{t\ \mathrm{hit}}s^{t-a}\) in the
interval. If there is a hit, this is a nonzero polynomial of degree
less than \(N\). With fresh independent samples, three zeros on a
nonempty query have probability at most \((N/3^{34})^3\).
Check the full interval once, then test the left half at each of
26 levels to locate a hit. A union bound over the adaptive queries
gives error at most \(27(N/3^{34})^3<2^{-78}\). The 81 traces can
reuse the same two substitutions.

## Why small local projections lose the signal

Replace \(H\) by any monic \(Q\in\mathbf F_3[X]\) with degree below
\(W\). A root's orbit length \(d\) is below \(W\). Its 2-part
already divides \(2^{m-1}\), so it is fixed at \(E\) exactly when
fixed at \(E'\). The two weighted traces agree for every \(T\),
including on nonreduced quotients.

There is a stronger obstruction if a hidden index \(e\) is accessed
only via the two monomial residues modulo arbitrary such \(Q\).
Set \(J=\operatorname{lcm}(1,\ldots,W-1)\). Then \(J/E\) is an odd
integer. Choose \(k\ge0\) with \(1+kJ/E=0\bmod 2^{28}\) and put
\(e_*=E+kJ\). On every \(Q\) the two substitutions at \(E,2^{28}E\)
agree respectively with those at \(e_*,2^{28}e_*\). Root orbit
lengths divide \(J\) and the powers \(3^E>W\) erase all nilpotent
directions. But the global trace at \(e_*\) is zero since the
2-part of every orbit length on \(H\) divides \(e_*\). Thus whenever
(1) is nonzero, these two hidden inputs give different answers
despite agreeing on every permitted small probe. An algorithm using
the explicit index or additional structure of \(H\) can bypass
this access restriction.

## Direct matrix checks

The replay builds each scalar-coordinate matrix of
\(M_T(\sigma^{E'}-\sigma^E)\) column by column in the monomial
basis and sums its diagonal. To compute the two substitutions in the
small controls, \(X\) has period dividing
\(3^{\lceil\log_3|I|\rceil}\operatorname{lcm}_t n_t\) modulo \(H\),
since raising to the indicated power of three covers multiplicities.
The comparison uses independent trial division.

| Candidate values | Matrix size | Recovered positions |
|---|---:|---|
| 17, 41 | 58 | 0, 1 |
| 65, 161 | 226 | none |
| 65, 161, 257 | 483 | 2 |
| 257, 353 | 610 | 2, 3 |
| 65, 257, 545 | 867 | 2 |

These tests use one or two ternary digits in the same field.
The last case has a triple root at 1 and repeated nontrivial fifth
roots shared by 65 and 545. There were 20 comparisons of the digit
recurrence with direct evaluation and 104 synthetic subset decodings
at the full index range. Nine interval probes at the three base-field
seeds include cancellation at \(s=-1\) on the two-prime case.

For 17 and 41, all 3,279 monic polynomials of positive degree below
eight gave zero signal. On 312 the two substitutions differed.
Each of the five degree-eight irreducible factors of
\((X^{41}-1)/(X-1)\) detected a nonzero weight coordinate.
The cutoff in the local bound is attained in this control.

~~~sh
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_eta_frobenius.py
~~~
