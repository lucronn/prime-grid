# Extracting primitive dyadic roots from auxiliary power-residue symbols

On a prime in the [Proth list](paired_band.md), a predictor with
**60% alignment** using the symbol queries below exposes a primitive
root of unity of order \(2^{h+1}\) along a random evaluation with
probability at least \(0.2-2^{-6096326}\). Thus the [walk depths](proth_walk.md)
\(h=1,3,7\) give orders **4, 16 and 256**, respectively. This holds
separately on every coset where the predictor attains that score.
It allows 20 million adaptive symbol queries with order, algebra
dimension and input polynomial degree each at most 256. The extraction
uses the predictor's symbol routines and polynomial overhead in the
explicit query sizes. Its cost at prize size is unmeasured.
[Small independent checks](proth_oriented.py)

## The auxiliary field suggested by the modulus

Write \(v=1+6j\), \(T=5^{12}2^{m/2}\), \(m=332192752\). Then
\(n=1+vT^2\). When \(v\) is a square, \(T\sqrt v\) already squares
to \(-1\bmod n\). The [screened list](proth_rough.md) has 597 such
survivors. For nonsquare \(v\) let \(K=\mathbf Q(\sqrt{-v})\).
The element \(1+T\sqrt{-v}\) has norm \(n\). If \(n=p\) is prime,
the corresponding ideal gives the known reduction
\(\sqrt{-v}\mapsto -1/T\bmod p\). On adjoining \(i\), that prime
splits into two orientations because \(p\equiv1\bmod4\). For an
input from \(K\) that is a unit there, their quartic symbols multiply
to one. Selecting a single degree-one factor with its reduction of
\(i\) gives the depth-one root. The result below extends the
[Gaussian calculation](proth_twist.md)
to more general selections of factors and higher power-residue symbols.

## Query model and result

Let \(p\) be prime and \(W=2^h\) with \(h\ge1\), \(2W\mid p-1\).
For fixed \(c\ne0\), the label \(z=c t^W\) with \(t\) uniform in
\(\mathbf F_p^\times\) is uniform on the corresponding coset. The
walk reference transforms as \(R(c t^W)=R(c)\chi(t)\) for the Legendre
symbol \(\chi\). Thus a prediction \(L\) in \([-1,1]\) has alignment
\((1+|\mathbb E L\chi(t)|)/2\) after choosing the better orientation.

Allow \(u\) adaptive symbol queries. Each uses an order \(q\mid p-1\)
that is a power of two in \([2,Q]\), with \(Q\) the largest allowed
order. Its other data are

* a commutative \(\mathbf F_p\)-algebra \(A\) of dimension at most
  \(d\), with multiplication given explicitly, and an element \(J\)
  satisfying \(\Phi_q(J)=J^{q/2}+1=0\),
* numerator and denominator \(F,G\in A[z]\) of degree at most \(D\),
  each nonzero as a polynomial in every residue field.

In a local factor with residue field \(k\), decode
\((F(z)/G(z))^{(|k|-1)/q}\) as a power of the reduction of \(J\).
The query returns the sum of these exponents modulo \(q\), counting
each local factor with its length. Zeros and poles may return a special
response. This includes ordinary Legendre probes, residue extensions,
and products over selected ideals over \(p\) supplied in this form.
The predictor sees the label only through query answers. It may use
arbitrary advice and coins independent of the new label. Fixing them
fixes the query data on each path.

For the extraction procedure below, applied to each query description
along that evaluation, let \(H\) be the event of finding a residue
\(y\) with \(y^W=-1\bmod p\), equivalently of order \(2W\). Then
\[
 |\mathbb E L\chi(t)|\ \le\ \Pr(H)+
 \frac{Q^u M(\sqrt p+2)}{p-1},\qquad M=2WudD.                 \tag{1}
\]
For \(W\le128\), \(u\le20{,}000{,}000\), \(Q,d,D\le256\), we have
\(M<2^{49}\), \(Q^u\le 2^{160000000}\) and
\(\sqrt p>2^{166096376}\) on the list. Since
\((\sqrt p+2)/(p-1)<2/\sqrt p\), the second term is below
\(2^{-6096326}\). The result covers this explicit symbol model.
Other algorithms for rational quartic residuosity remain open here.

## Projecting the norms without choosing a root

Use the same letter \(J\) for its multiplication matrix, and let
\(M_F(z)\) denote multiplication by \(F(z)\). In the coefficient
ring \(\mathbf F_p[X]/\Phi_q(X)\) compute
\[
 E_X=q^{-1}\sum_{j=0}^{q-1}X^{-j}J^j,\qquad
 P_F(X,z)=\det(I-E_X+E_X M_F(z)).
\]
Define \(P_G\) likewise. For analysis choose a primitive \(q\)-th root
\(r\in\mathbf F_p\). At \(X=r^a\), \(a\) odd, the geometric sum
projects onto the \(r^a\)-eigenspace of \(J\). The eigenspaces span
the algebra because \(\Phi_q\) splits with simple roots. Each is
preserved by multiplication by \(F\). Thus \(P_F(r^a,z)\) is the
determinant on this eigenspace, with value one for dimension zero.
The sum of their degrees over odd \(a\bmod q\) is at most \(dD\).

On a local factor \(J\) equals the lift of its residue root \(r^a\),
by simplicity of the root. A composition series of that factor has
residue-field quotients, where the determinant is the finite-field
norm. Hence local norms occur with the correct multiplicities even
for nonreduced algebras. For \(x\in k^\times\),
\[
 x^{(|k|-1)/q}=N_{k/\mathbf F_p}(x)^{(p-1)/q}.
\]
Let \(\theta_q(x)\) be the complex \(q\)-th root with exponent given
by the discrete logarithm of \(x^{(p-1)/q}\) to base \(r\) in the
prime field. Decoding relative to \(r^a\) multiplies this exponent
by \(a^{-1}\bmod q\). The query response in complex form is therefore
\[
 \theta_q\!\left(\prod_{a\ {\rm odd}}
 \left(\frac{P_F(r^a,z)}{P_G(r^a,z)}\right)^{a^{-1}}\right).
                                                               \tag{2}
\]

## Extracting a root from unequal orders

Let \(v_a\) be the order at \(z=0\) of the ratio in (2) and put
\(S=\sum_a a^{-1}v_a\bmod q\). For \(q\le W\) we always have
\(WS=0\bmod q\). For \(q\ge2W\) the following procedure returns
a primitive \(2W\)-th root whenever \(WS\ne0\bmod q\).

Partition the roots of \(\Phi_q\) by the first nonvanishing coefficient
of \(P_F(X,z)\) in increasing powers of \(z\). This uses polynomial
gcds only. Starting with the whole modulus, take the gcd of the
remaining factor with each coefficient. The quotient is the new part
and the gcd is the next remaining factor. Refine this partition for
\(P_G\) and for both determinants after all substitutions \(X\mapsto X^b\)
with \(b\) odd modulo \(q\). Intersections use gcds again. This
computation uses only the formal coefficients.

If \(r^a,r^{ag}\) share a final part, \(v_{ab}=v_{agb}\) for every
odd \(b\). Reindexing the sum gives \(S=g^{-1}S\bmod q\).
Hence \(g-1\) is a multiple of \(q/\gcd(q,S)\), the additive order
of \(S\). When \(WS\ne0\), that order is a power of two strictly
larger than \(W\). Consequently \(g\equiv1\bmod 2W\) and every part
has exponents identical modulo \(2W\). Reducing
\[
                         X^{q/(2W)}
\]
modulo any such nonempty factor gives a **constant** \(y\) with
\(y^W=-1\). The extractor tries these reductions and checks the
result directly. For \(q=4\) and \(W=2\) this amounts to finding
a coefficient \(a+bX\) vanishing at just one of the two roots and
taking \(-a/b\).

Determinants over the coefficient ring admit division-free polynomial
algorithms. Dense degrees are bounded by \(dD\) in \(z\) and reduced
below \(q/2\) in \(X\). There are at most \(q/2\) nonempty factors
at any stage. This gives polynomial overhead in \(q,d,D,\log p\)
per visited query. A succinct input of exponential degree could make
the dense expansion expensive.

## Bounding the remaining predictions

Stop a prediction and return zero as soon as extraction succeeds,
before requesting that symbol. The change in correlation is at most
\(\Pr(H)\). On every continuing path each query satisfies \(WS=0\bmod q\).
Upon substitution \(z=c t^W\), its order at \(t=0\) is therefore
zero modulo \(q\).
Embed all characters into powers of one character of order \(Q\),
choosing compatible roots \(r\) for the analysis. The order of every
such term is then zero modulo \(Q\). Multiplication by \(\chi(t)\)
adds \(Q/2\), excluding a \(Q\)-th power.

Each path has at most \(M\) exceptional nonzero inputs from the zeros
and poles of its determinants. In the regular tree there are at most
\(Q^u\) leaves. The indicator of each regular outcome expands into
character powers with coefficient absolute sum one. In each resulting
term replace negative exponents by nonnegative representatives modulo
\(Q\), keeping the factor \(t^{Q/2}\). The resulting polynomial has
at most \(M+1\) distinct geometric roots including zero. The
multiplicative Weil bound gives at most \(M\sqrt p\) in absolute
value for the complete sum. Zero contributes zero. Omitting the
exceptional inputs costs at most \(M\) per regular path.

Every first exceptional input occurs at a node on some regular path,
so the union of these exceptions costs at most another \(Q^u M\).
Summing, normalizing by \(p-1\), and averaging over the fixed
randomness proves (1).

## Replay

At \(p=17,97\) and \(q=4,8,16\) the replay enumerated 552 binary
valuation profiles. It checked every power \(2\le W<q\) of two per
profile. Of 1,608 checks, 1,372 gave roots, including all 1,100
cases with \(WS\ne0\). At \(q=16\) the subset \(\{1,3\}\) has
\(S=12\) and both initial parts mix orientations. The refinement
still recovered a root of order four.

At \(p=257\), orders \(q=32,64,128,256\) supplied 14 more profiles.
For each power of two \(16\le B\le q\), choose exponents congruent
to 1, 3 or 5 modulo \(B\). Of 82 depth checks, all 62 with
\(WS\ne0\) gave the required root. For example, at \(q=256,B=16\)
the two initial parts each mix orientations. Refinement produced
eight factors of degree 16. Reducing \(X^{16}\) gave a root of
order 16 without splitting these factors further. At \(q=B=256\),
the parts refined to singletons and the replay recovered a root of
order 256.

The determinant check uses a five-dimensional algebra with modulus
\((Y-1)^2(Y-2)(Y^2-b)\) for a nonsquare \(b\). Direct residue-field
powers agreed on 137,968 specialized determinant values and 1,146
regular symbol products, with 52 exceptional labels. These include
the full order-256 case at \(p=257\). The small replay expands
five-by-five determinants by permutations and verifies the budget
exponent using integer arithmetic.

    rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_oriented.py
