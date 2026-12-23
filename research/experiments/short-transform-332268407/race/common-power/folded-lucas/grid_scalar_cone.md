# Pulling back a single output through the cubic tower

For the [first requested coefficient](grid_read_cube.md) fix
\(m=332192807,\ k=191897,\ d=209590335\) and write \(R=3^d\),
\(U=2^{m-3}\), \(K=kU\). Cut the tower after site \(J=52397500\).
Even for this one output, the map from the coefficient array after
three Cartier steps to the final bit has binary matrix rank at least

\[
               3^{52397500}>2^{83048072}
\]

across that cut. The lower bound holds after discarding orders too low
to arise from the initial differential and orders too high to affect
the residue. It applies to representing the exact backward linear
functional on that space by an ordered product of matrices. It also
bounds a table of the individual coordinates that can affect the bit.

The proof uses shifts of the actual polynomial after step three.
The shifts give an exact full-row-rank matrix. Their zero-shift entry
is the desired bit. An algorithm tailored to that entry could exploit
the special initial coefficients, including their exact local support.
The bit remains unknown. [Replay](grid_scalar_cone.py)

## Which perturbations?

Use \(x_0=w=W(q)\), \(x_i=W(q^{3^i})\), where
\(W(q)=\sum_{a>0,3\nmid a}q^{a^2}\). In the [three-step
calculation](grid_read_tensor.md) the differential at the read is

\[
 w^{-K}\omega_3,\qquad
 \omega_3=\frac{w^3\,\prod_{i=1}^{d-1}p_i(x_i)\,dw}
                {x_d^{a/R}\prod_{i=1}^d(1+x_i)^2},\qquad
 a=(1+5R)/8.
\]

Here \(p_i(x)=x^2\) at odd sites and \(x+x^2\) at even ones.
At the last site the factor is one since \(d\) is odd. For each
trit word \(e\in\{0,1,2\}^d\), take the residue after multiplying
this differential by \(\prod_i x_i^{e_i}\). These shifts keep
exponents within the native ranges 0 through 4 in the interior
and 0 through 2 at the end. Group the first \(J\) trits into a row
and the rest into a column. Multiplication by each \(p_i\) acts
on a single site. These local maps can only decrease the rank of
the unshifted backward functional on arbitrary coefficient arrays.

For a monomial with exponents \(b_i\) let \(V=\sum_{i=1}^d 3^i b_i\).
Its order is \(3-K+V-a\). Each initial monomial has order at least
\(15-8K\) and a Cartier step satisfies \(2\nu'\ge\nu-1\). Thus after
three steps the lower cutoff is \(1-K\), or \(V\ge a-2\).
The product of the \(p_i\) has precisely that minimum \(V\),
by summing the geometric series. Shifting only raises it. All
terms with \(V>a+K-4\) already give zero residue. Hence these two
order cutoffs preserve the entire shifted matrix.

## Keeping only the last suffix orders

In \(q\) coordinates write \(\omega_3=H_d(q)\,dq/q\). Since
\(qW'=W(1+W^3)\), logarithmic Cartier extraction gives

\[
 H_d=\Lambda_{0,8}\left(q^{-1}P(q)
                (x_d/q^R)^{-1/R}\right),\qquad
 P=W^{17}(1+W^3).
\]

Here \(\Lambda_{0,8}\) keeps powers divisible by eight and divides
their exponents by eight. Every power of \(P\) is 17 modulo 24.
The extra unit is \(1+O(q^{3R})\), supported on multiples of \(3R\).
Only its multiples of \(24R\) can contribute. Thus through exponent
\(K<3R\), \(H_d\) agrees with \(H\) given by

\[
 H^8=P/q,\qquad
 H=W^2\sum_{a>0,\ a\ {\rm odd},\ 3\nmid a}q^{(a^2-1)/8}.
\]

For a prefix row combination \(A=\sum_e c_e\prod_{i=1}^J x_i^{e_i}\)
and a suffix monomial \(S\) the response is

\[
        [q^K](W/q)^{-K} H A S .
\]

Put \(M=3^{J+1}\). The suffix monomials have distinct orders
\(M\ell=0,M,\ldots,3R-M\). Each is \(q^{M\ell}\) times a unit in
\(q^M\). Keep just the columns \(0\le K-M\ell\le U\).
Since \((W/q)^{-K}=1+O(q^{3U})\), these columns are a triangular
system with diagonal one on the coefficients of \(HA\) through
degree \(U\) in residue class \(K\bmod M\). To prove the rank it
suffices to show that for any nonzero row combination at least
one of those coefficients survives. Distinct prefix monomials
have distinct leading orders, so \(A\ne0\).

## Why a single residue projection is injective here

Work over \(k_*=\overline{\mathbf F}_2\), and let \(\Pi_b\) keep
powers congruent to \(b\bmod M\) without renumbering them. Set
\(F=P A^8\), \(b=8K+1\). Then

\[
              \Pi_b F = q\,(\Pi_K(HA))^8 .
\]

The series \(F\) is nonzero, supported on powers 2 modulo 3, and
\(b=2\bmod3\). Take a primitive \(M\)-th root of unity \(\zeta\).
Since \(M\) is odd, the projection is
\(\sum_{\ell\bmod M}\zeta^{-b\ell} F(\zeta^\ell q)\).
The odd torsion field below contains all these translates. Its
automorphisms fixing \(k_*\) send \(\ell\) to \(u^2\ell\) for
every unit \(u\bmod M\). Thus the conjugates of \(\Pi_b F\)
include all \(\Pi_c F\) with \(c=2\bmod3\), since the squares of
units are exactly the units 1 modulo 3. Their sum is \(F\).
Consequently \(\Pi_b F\ne0\).

### The torsion field and its action

Write \(\Delta(q)=1/j(q)\), using the modular invariant in
characteristic two. Indeed \(E_4=1\bmod2\), so the usual
discriminant gives this reciprocal. The [theta formulas](proth_eta_field.md)
give, for a variable \(z\),

\[
 D=\Delta(z)+\Delta(z^9)=W(z)+W(z)^4,\quad
 \Delta(z)=D(1+W(z))^8,\quad
 \Delta(z^9)=DW(z)^8 .
\]

In particular \(W(z)=D+D^4+(\Delta(z^9)/D)^2\).

Take \(t=\Delta(q^M)\) and the elliptic curve
\(E:y^2+xy=x^3+t\) over \(k_*(t)\), with \(j(E)=1/t\).
Its special fiber at zero is split multiplicative. By Tate
uniformization its parameter is \(q^M\) at this place. Its
\(M\)-torsion has basis \(\zeta,q\) modulo powers of \(q^M\).
Let \(L=k_*(t,E[M])\subset k_*((q))\). Its Galois group is in
\({\rm SL}_2(\mathbb Z/M)\) by the Weil pairing, so the degree
\(D_L\) is at most \(M^3\).

For completeness the group contains all upper shears by
\(q\mapsto\zeta q\) at this place. It moves the first line
modulo three because the 3-division polynomial \(X^4+X^3+t\)
is irreducible over \(k_*(t)\). The map \(X\mapsto X^4+X^3\)
has degree four, and the four roots label the four torsion lines.
Take an element moving the first line. Its first column has unit
second coordinate. Multiply on the left by an upper shear to
make the first coordinate zero. Conjugating the
upper shears by the resulting matrix gives all lower shears.
These generate the full special linear group by elementary row
operations over the local ring.

For \(z=(\zeta^\ell q)^{3^i}\), \(0\le i\le J\), \(j(z)\) comes
from quotienting \(E\) by the cyclic subgroup generated by \(z\),
of order \(M/3^i\). The same holds for \(j(z^9)\) if
\(3^{i+2}\le M\). The remaining case is \(j(q^{3M})\), obtained by
quotienting by \(\mu_3\). The diagonal matrix
\({\rm diag}(u,u^{-1})\) takes the first kind of subgroup to the
one indexed by \(u^2\ell\) and fixes \(\mu_3\). The formula for
\(W\) then gives the claimed action on every translate.

### A bound on the first surviving coefficient

Each \(j(z)\) above has pole divisor of degree at most \(D_L\).
To see this for cyclic subgroups of order \(n\mid M\), use the
classical modular polynomial identity

\[
 \Phi_n(j(E),Y)=\prod_{C}(Y-j(E/C)).
\]

The identity reduces modulo two for odd \(n\), also directly from
the Tate expansions. It is monic and has degree \(\psi(n)\) in
each variable, where \(\psi(n)\) counts the cyclic subgroups.
At every place the maximum pole order among the coefficients
equals the sum of the pole orders of the roots, counting a
regular root as zero. This is multiplicativity of the polynomial
Gauss norm. The maximum is bounded by \(\psi(n)\) times the pole
order of \(j(E)\). Summing and using transitivity on the subgroups
gives the bound for every root.

The degree-12 polynomial for \(\Delta(z)\) in \(W(z)\) therefore
bounds the pole degree of \(W(z)\) by \(D_L/12\). Each translate
of \(F\) has a common pole bound for all the monomials in its sum,
of degree at most \((20+16J)D_L/12\). Summing over translates
bounds the pole degree of \(\Pi_b F\) by \((20+16J)M^4\).
The order in \(q\) is normalized on \(L\) because \(W(q)\in L\)
has order one. A nonzero function has equal zero and pole degrees.

The replay checks the inequalities using
\(3^{31867}>2^{50508}\) and \(3^{15601}<2^{24727}\).
These give \(R>2^{m+14}\), \(K<2R\), and

\[
       {\rm ord}_q\Pi_b F \le (20+16J)M^4 < 2^m=8U .
\]

The identity with \(HA\) now guarantees a surviving coefficient
inside the triangular window, proving full row rank.

## Checks

The replay independently pulls the order-minus-one residue through
the local Cartier transitions and compares it with direct trit
projections of the \(q\)-series. All 2,457 perturbations agreed.

| Depth | \(m\) | \(k\) | Perturbations | Ones |
|---:|---:|---:|---:|---:|
| 3 | 5 | 11 | 27 | 9 |
| 5 | 7 | 17 | 243 | 50 |
| 7 | 11 | 11 | 2,187 | 491 |

At \(m=21,d=23\) with the actual \(k=191897\), the short suffix
window gave ranks \(3,9,27,81,243,120\) across cuts one through six.
In each case the rank reached the smaller matrix dimension. One
low-priority single-threaded replay took 0.335 CPU seconds.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_scalar_cone.py
~~~
