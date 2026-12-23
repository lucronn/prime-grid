# Recovering tag bits at the two unary inputs

## Question and scope · 2026-12-19

Use the full [23-shift draw](prime_cube_certificate.md)
and the [two-summary problem](prime_cache_sums.md).
Test whether individual address bits can be split
between the two unary factors **before** matching,
even on an unweighted full tag mask. A split must
give the same address on every representation of
one label, including the pairs of representations
of a composite. Compare with the failed coloring
of those representations by a coordinate residue.
The final arithmetic must include an actual
coefficient acquisition.

There are three results. A binary phase separates
the addresses with a small explicit error or a
deterministic correction. A single coefficient
then suffices for up to six odd labels by a
power-sum construction. Alternatively a finite
recurrence recovers the centered moment using
only translated counts on the noncyclic interval.
All are mathematical estimates, with no physical
arithmetic benchmark in this note.

## A binary phase valid on every true representation

Write \(U=4x^2,\ V=3y^2,\ X=2^{332192808}\),
\(q=2^{23}\). The accepted denominators \(r_j\)
are distinct primes between \(2^{102}\) and
\(2^{103}\), \(P=\prod r_j<2^{2369}\), and
\(1\le b_j\le\lfloor r_j/2048\rfloor\).
Write \(d_j=m\Delta_j\) and \(N_e=A+\sum_j e_j d_j\).
The [rounded displacement identity](prime_cache_sums.md)
gives
\[
 \frac{N_e-A}{8X}
       =\sum_j\frac{e_j b_j}{r_j}-\frac{\sum_j e_ju_j}{8XP},
       \qquad 0\le\sum_j e_j u_j<2^{164585020+1513302}.
\]
For each linear bit \(\lambda\) choose \(0\le k_\lambda<P\)
by the simultaneous congruences
\[
          k_\lambda b_j=\lambda_j(r_j-1)/2\bmod r_j .
\]
A basis bit needs just the nonzero multiple of \(P/r_j\)
with the prescribed residue at \(r_j\). For every true
pair on tag \(e\) the difference of the phases
\[
     a_\lambda=k_\lambda U/(8X),\qquad
     b_\lambda'=k_\lambda(A-V)/(8X)
\]
is \((\lambda\cdot e)/2\) modulo one, plus an error
of magnitude at most
\[
               \sum_{j:\lambda_j e_j=1}\frac1{2r_j}
                  +\frac{\sum e_j u_j}{8X} <2^{-98}.       \tag{1}
\]
For a basis bit the first term is below \(2^{-103}\).

Use just \(s=2478\) leading fractional bits of
\(x/\sqrt X,\ y/\sqrt X,\ A/X\), rounding down before
squaring. Then the errors in the normalized \(U,V,A\)
are at most \(8,6,1\) times \(2^{-s}\), respectively.
The phase-difference error increases by less than
\(15\cdot2^{2369-s}/8<2^{-108}\). Products need fewer
than \(2s+2373\) bits before discarding high integral
parts. The rounded phases are denoted \(\hat a,\hat b'\).

Let \(B(t)=[\{t\}\ge1/2]\). Use a single independent
shift \(c\) uniform on the \(2^{102}\) equally spaced
points of the unit interval. For a basis bit \(j\) set
\[
        L_j(x)=B(\hat a_j+c),\qquad R_j(y)=B(\hat b'_j+c).
\]
By (1) the error from a whole or half turn is strictly
less than one grid spacing. There is at most one bad
shift at each of the two half-wave boundaries. This
proves
\[
        \Pr_c[L_j(x)+R_j(y)\ne e_j]\le 2^{-101}
\]
in binary arithmetic, for **each** actual record at
fixed grid and anchor. By the [unconditional record
mean](prime_cache_edges.md) the expected number of
records over the anchor is less than \(2^{23}\) at
every fixed accepted grid. The probability that
**any** address bit is wrong on **any** true record
is thus below \(23\cdot2^{23-101}<2^{-73}\). Reusing
the phases and shift for every subset costs this
allowance once. No record cap or independence of the
phase errors is required.

This permits the use of cheap additive binary weights
on matched endpoints. It does not assert that the two
endpoint lists can be generated cheaply. If applying
these weights within a cyclic product, require an
alias-free construction on the selected labels since
(1) is being used only on genuine equalities.

### No random dither on the uniform anchor

One can take \(c=0\) at a modest increase in the
error allowance, still without a record cap. Fix
the accepted grid and put \(D_0=\sqrt X\),
\(\eta=2^{-100}\). A wrong basis bit \(j\) requires
the true first-coordinate phase to be near a
half-wave boundary. In fact
\[
    |k_j(x/D_0)^2-n|<\eta
              \quad\text{for some integer }0\le n\le k_j .
\]
This follows by doubling the phase error from (1)
and the input truncation errors, including the
first phase's own truncation. As \(k_j\) is a
nonzero multiple of \(P/r_j\), it exceeds \(2^{2244}\).
On \(0\le x/D_0\le1\) the interval at zero has
length \(\sqrt{\eta/k_j}<\eta\). At \(n\ge1\)
the length is at most \(2\eta/\sqrt{k_j n}\).
Thus the normalized length is below \(5\eta\)
over at most \(2^{2370}\) intervals.

There are at most \(17W\) compatible residue pairs
modulo the odd wheel, by the [conic count](prime_cache_edges.md)
and \(2\prod_{p\ge5}(1-\chi_{-3}(p)/p)
 \le 2(m/\varphi(m))/3<17\), with the product only
over wheel primes. In each such pair the number of
odd \(x\)'s in the intervals is at most
\[
       5\eta D_0/(2W)+2^{2370}<3\eta D_0/W .
\]
For each fixed \(x\), at most four square-root
classes for \(y\) at the dyadic factor give at most
\(4(D_0/m+1)<5D_0/m\) choices by CRT. This counts
even points outside the actual elliptical shell.
Each allowed point determines at most one anchor
for the specified tag. The mean number of bad
records per tag and bit is therefore below
\[
       255\eta X/(mK)<2^{-84},
\]
using \(mK>X/256\). Summing over \(23q<2^{28}\)
gives probability below \(2^{-56}\) for any wrong
bit on the whole cube. The deterministic version
preserves all the displayed rounded-down probability
floors. It uses the anchor distribution in this
step, whereas random dithering bounds the per-record
error even at a fixed anchor.

### Exact version

For each bit take the two choices of shift zero and
\(1/4\). Select \(i_j(x)\in\{0,1\}\) so that
\(\hat a_j+i_j/4\) is at distance at least \(1/8\)
from the nearer half-wave boundary. One of the two
choices always works. With
\[
 L_j=B(\hat a_j+i_j/4),\quad R_{0j}=B(\hat b'_j),\qquad
 Q_j=B(\hat b'_j)+B(\hat b'_j+1/4)
\]
the identity on every true pair is
\[
                  e_j=L_j+R_{0j}+i_jQ_j .
\]
The same formula works for a general linear bit by
(1). A constant in an affine selector can go into
the first term.

To read parity and all address XORs in one product,
use a binary algebra with basis \(1,I_j,K_j\). Its
only nonzero products between positive-degree basis
elements are \(I_j^2=K_j\). Every triple of them
multiplies to zero, giving associativity. Attach
\[
 1+\sum_j(i_jI_j+L_jK_j),\qquad
 1+\sum_j(Q_jI_j+R_{0j}K_j)
\]
to the two respective inputs of the original norm
product. The constant part counts parity and the
\(K_j\) components read the desired bits. This costs
47 binary coordinates per ring element. For the
random-offset version simply attach \(1+\sum L_jK_j\)
and \(1+\sum R_jK_j\) with all pair products of the
\(K_j\)'s zero, using 24 binary coordinates.

For the adaptive affine half \(a+\lambda\cdot e=1\)
keep the **same full mask**. At nonzero \(\lambda\)
omit one address bit \(j_0\) with \(\lambda_{j_0}=1\).
Use the exact construction for the selector with
\(I=z,\ K=z^2\) in a second factor of the algebra
with \(z^3=0\). Use the other 22 coordinates in the
first factor. Multiply each unary weight by its
selector weight. The coefficient of \(z^2\) now
gives the parity and address XORs of the selected
labels. A selected address satisfies
\(e_{j_0}=1+a+\sum_{j\ne j_0}\lambda_je_j\), recovering
the missing XOR from the others and the parity.
The exact second ring has dimension \(3(1+44)=135\).
In the dithered variant compute the selector on the
left by \(a+\lambda\cdot L\) and on the right by
\(\lambda\cdot R\), using \(z^2=0\) and reading the
coefficient of \(z\). Its dimension is \(2(1+22)=46\).
A constant selector needs no second read. The
[two-query bound](prime_cache_sums.md) before the cap
is still above .56451382, even after the optional
\(2^{-73}\) debit. Both reads need the entire mask
in this implementation.

## One full-mask coefficient for a sparse address set

Identify binary addresses with \(F=\mathbb F_{2^{23}}\)
in a fixed binary basis. On the good dither event,
\(L(x)+R(y)=e\) in \(F\). First take
\[
        U_3(x)=(1,x,x^3,x^5)\in \mathbb F_2\oplus F^3 .
\]
Define multiplication by
\[
 (a,x,v,w)(b,y,u,z)=
 \big(ab,ay+bx,au+bv+x^2y+xy^2,
                      az+bw+x^4y+xy^4\big).
\]
This is a binary algebra of dimension 70. Squaring
and fourth powering are binary linear. A product
of three elements with zero constant vanishes, so
associativity follows. In particular
\(U_3(x)U_3(y)=U_3(x+y)\). The resulting single
unweighted-mask coefficient gives the four power
sums at exponents \(0,1,3,5\) of the odd labels.
Even labels cancel because all their genuine pairs
give exactly the same vector.

### Extension and decoding

For correction capacity \(t\) keep the binary constant
and the \(t\) field coordinates at odd indices
\(1,3,\ldots,2t-1\). Interpret each omitted even index
by \(A_{2j}=A_j^2\) for \(j>0\). Multiply by taking
the degree-truncated binomial product
\[
              C_n=\sum_{i=0}^n\binom ni A_i B_{n-i}
                       \quad (0\le n<2t).
\]
The full binomial product is associative by the
multinomial identity. In characteristic two the
terms at odd \(i\) vanish for \(n=2j\) and the
remaining binomial coefficients reduce to those
at \(j\). Since \(A_0,B_0\) are binary,
\(C_{2j}=C_j^2\) for \(j>0\). Thus the compressed
coordinates are closed and the dimension is \(1+23t\).
For \(U_t(x)=(1,x,x^3,\ldots,x^{2t-1})\) this gives
\(U_t(x)U_t(y)=U_t(x+y)\). For \(t=6\) the six odd
degrees have respectively \(2,4,4,8,4,8\) terms in
the multiplication, including the two binary scalar
products per degree. This gives at most 18 general
field multiplications plus additions, squarings and
binary masks per ring multiplication.

Let \(p_n\) denote the resulting sums including the
recovered even coordinates. For a set of \(z\le t\)
distinct odd addresses the \(t\)-square Hankel matrix
\((p_{i+j})_{0\le i,j<t}\) factors as \(V V^\top\)
with \(V_{i,e}=e^i\), using \(0^0=1\). It has rank
\(z\) since \(V\) has full column rank and \(V^\top\)
full row rank. The leading \(z\)-square minor is
nonsingular by Vandermonde. Solve
\[
          \sum_{j<z}c_jp_{i+j}=p_{i+z},\qquad 0\le i<z .
\]
Then \(T^z+\sum_{j<z} c_jT^j\) is exactly the monic
polynomial of the addresses. It includes zero when
present. For positive rank recover a root by testing
the 23 binary trace coordinates in turn. Intersect
the polynomial with the zero set of
\(\operatorname{Tr}(\alpha T)\) by polynomial gcd,
using a basis of \(\alpha\)'s and retaining a
nonconstant factor. The trace pairing is nondegenerate
since for \(u\ne0\) one can take \(\alpha=1/u\)
and \(\operatorname{Tr}(1)=1\). Thus at most 23
such cuts suffice, each using 22 modular polynomial
squarings and a gcd at degree at most \(t\). One
proposed address needs one proof and alternate replay.
At rank zero, an invalid recurrence or a failure to
isolate a field root, report no proposal. Larger
supports receive no success credit.

### Conditional floors and acquisition cost

Use Dirichlet GRH and no prior exclusions as in the
[arm moment calculation](prime_project_arms.md).
For the true prime count \(Z\) use the following
coefficients of \(\binom Zj,\ 1\le j\le6\) as
pointwise lower bounds for \(1\le Z\le t\).

| \(t\) | \(1\) | \(2\) | \(3\) | \(4\) | \(5\) | \(6\) | Binary dimensions | Net floor above |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 3 | 1 | −1 | 1 | −2 | 5 | −11 | 70 | .5754 |
| 4 | 1 | −1 | 1 | −1 | 0 | −1 | 93 | .5856 |
| 6 | 1 | −1 | 1 | −1 | 1 | −1 | 139 | .5905 |

For six the polynomial equals
\(1-\binom{Z-1}6\) at \(Z>0\). For four subtract
\(\binom Z5\). For three the polynomial agrees
through six, and above six it equals
\[
 7\binom Z7\left(-\frac6{Z-1}+\frac{15}{Z-2}
                                      -\frac{20}{Z-3}\right)<0.
\]
All three vanish at zero. For positive coefficients
use \(.8995^j/j!\), for negative ones \(.9^j/j!\),
by \(.8995<q p_-\le q p_+<.9\). Charge .000002
for the \(2^{-25}\) rates and falling-factorial
errors, using \(1-\prod_{i<j}(1-i/q)\le\binom j2/q\).
The entire exceptional-tuple debit is below .000068074
by the same full-cube \(S_6(0)-1\) bound, since the
coefficient magnitudes are at most \(2^j\) and the
signs have the required orientation.

Transfer the bounded event by at most
\(2+\cdots+(t+1)\le27\) rectangles per shift.
The total \(27\cdot23\sqrt2\,2^{-42}\) and original
sampler, distance and coupling charges fit \(2^{-30}\).
Subtract .002002 execution, .000000858 for possible
ordinary extra marks and \(2^{-73}\) for the endpoint
phase. This gives the conservative floors above
without an overflow allowance. The existing
17,026,668–18,361,533 seconds must cover the **one**
full-mask coefficient, input weights, arithmetic
and all checks. The ring dimensions do not price
the coefficient evaluation. Explicitly emitting
the independently filtered unary sources is still
prohibitively expensive by the [unary count](prime_cache_compat.md).
No hardware rate for an implicit ring-valued reader
has been demonstrated.

## A finite translation recurrence using count coefficients only

For a common tape \(f(N)\) of actual representation
counts set \(f(N)=0\) for \(N\le L\). The natural
choice is \(L=0\) since both norm terms are positive.
A second choice \(L=3X/4\) requires trimming the
product or changing the mask as described below.
Both agree at the requested labels. Write
\[
 \begin{split}
 T &=\sum_j d_j,\qquad \beta_e=\sum_j e_j d_j,\\
 R_{\mathcal B}(s)&=\sum_{e\in\mathcal B} f(A+s+\beta_e),\\
 C_{j,\mathcal B}(s)&=\sum_{e\in\mathcal B,\ e_j=1} f(A+s+\beta_e).
 \end{split}
\]
Here \(\mathcal B\) is any tag subset. Denote its
reflection in bit \(j\) by \(\mathcal B^j\). Separating
the two faces gives the exact adjacent relation
\[
 R_{\mathcal B}(s)=C_{j,\mathcal B}(s)+C_{j,\mathcal B^j}(s-d_j).
\]
Let \(M_j=\lceil(A+T-L)/d_j\rceil\). Iterating gives
\[
      C_{j,\mathcal B}(0)
           =\sum_{h=0}^{M_j-1}(-1)^h
              R_{\mathcal B^{hj}}(-h d_j),                 \tag{2}
\]
where the mask is reflected only on odd \(h\). The
remaining child is zero because its largest possible
argument is at most \(L\). This applies also over the
binary field for the XORs alone. Over the integers
it gives **all** bit counts and the first moment
\[
  \sum_{e\in\mathcal B} N_e f(N_e)=
     A R_{\mathcal B}(0)+\sum_j d_j C_{j,\mathcal B}(0).
\]
It eliminates the individual high carries completely.
For a full cube every translated mask is identical.
For an affine half a reflection either preserves the
mask or replaces it by its complement, so an earlier
full count and one half count at that translate
suffice. This uses the actual displacement when
choosing each lag, beyond the [hidden-shift cache
bound](prime_cache.md).

**What each probe requires.** With
\(F(z)=\sum_N f(N)z^N\), a probe at \(-u\) is
\[
       [z^{A+T-u}] F(z)
          \sum_{e\in\mathcal B}z^{T-\beta_e}.
\]
Every degree queried in (2) is greater than \(L\)
and at most \(A+T<7X/8\). With \(L=0\) one may
use the unweighted product of the two original
clipped unary sums. The formal coefficient
prescription remains valid when the translated
anchor would be negative. It can require a reader
over a larger interval than the physically sampled
anchor interval. A cyclic implementation has to
check the enlarged displacement bound. For example
the unreduced physical period \(8X\) is sufficient.
All powers of the displayed product are below
\(7X/4+23X/256<2X\).

To use \(L=3X/4\) one needs the part of the unary
product strictly above that lower cutoff, before
the mask multiplication. Alternatively intersect
the mask at each probe with
\(\beta_e>L-A+u\). Every surviving argument is
then in the original open band. This is an
additional threshold mask, usually not a cube.
A single sort in the increasing order of
\(h_e=\sum_j e_j(P/r_j)b_j\) suffices to handle all
the thresholds. These integers are distinct by
reduction modulo each \(r_j\) and their order
agrees with the actual displacements since the
errors in \(P\beta_e=8Xh_e-\sum_j e_j u_j\)
are smaller than \(8X\). At any threshold,
comparing the high integer first leaves at most
one near-boundary tag to check with the exact
offset. The sort can use \(q\) keys below
\(2^{2369}\), with 23-bit tags, under 2.34 GiB
packed. A comparison sort takes order \(q\log q\)
comparisons. Within a coordinate the active
suffix shrinks monotonically, so an incremental
mask update can drop at most \(q\) tags across
all probes for that coordinate. A reader that
rebuilds each mask must instead price that work
separately. Neither formulation gives a free trim
from already computed whole-product counts.

### Charge and distinctness of translations

Put \(n_j=\lfloor r_j/2048\rfloor\), and
\(Z_j=r_j/(2048 b_j)\), where each numerator is
uniform on \(1,\ldots,n_j\) independently given the
denominators. Then \(1\le Z_j<2^{92}\) and
\[
        d_j\ge X/(256 Z_j)-2m,\qquad
        A+T<217X/256+2m.
\]
Using \(m/X<2^{-166096861}\), for \(L=0\) the
number \(M_j-1\) is below \(217 Z_j+2^{-100}\).
For \(L=3X/4\) it is below \(25 Z_j+2^{-100}\).

Reject a grid if \(\sum_j Z_j>1024\).
For one coordinate
\(\Pr(Z_j>800)\le(1+2^{-91})/800\).
Set \(Y_j=Z_j[Z_j\le800]\). With
\(\alpha=r_j/2048\), sum the reciprocal and squared
reciprocal from \(h=\lceil\alpha/800\rceil\) through
\(n_j\). Comparison with integrals gives
\[
 \begin{split}
 EY_j&\le(1+2^{-91})(800/\alpha+\log800)<6.69,\\
 EY_j^2&\le 800^2/n_j+800(1+2^{-91})<801 .
 \end{split}
\]
By the union bound and one-sided Chebyshev, uniformly
at all accepted denominator tuples the rejection
probability is at most
\[
   23(1+2^{-91})/800+
   \frac{23\cdot801}{23\cdot801+870^2}<.05252 .
\]
Keep the ungated probability estimates and subtract
this entire loss. For these translated XORs the
[two-query floor](prime_cache_sums.md) before any
overflow allowance therefore remains above .51199.
There is no record cap when using (2) in binary.

Count the common center once. For the second half
its center parity is already known from the full
parity and the full XOR dotted with the selector.
One pivot coordinate can also be omitted. An upper
bound on all scalar probes over the two passes is
\(1+2\sum_j(M_j-1)\). By integrality this is at most
444,417 at the natural cutoff and 51,201 at the
trimmed cutoff. At equal prices even the slow
proof model allows just over 38 seconds per probe
at the first cap or 332 seconds at the second,
including all per-probe and shared acquisition
costs. A block of translated coefficients obtained
by one method could use a different cost model.

With the actual rounded law the nonzero translations
within the first pass are distinct. Indeed
\(h\Delta_j=h'\Delta_{j'}\) for \(j\ne j'\) would imply
\[
 \left|h b_j/r_j-h'b_{j'}/r_{j'}\right|
                        < (h+h')/(2048Y).
\]
Both multipliers are below \(2^{100}\) by the
unconditional estimates above. The left side is
nonzero by the prime denominators and at least
\(1/(r_jr_{j'})>2^{-206}\), while \(Y\ge2^{k+449}\)
with \(k=166096404\). This is impossible.

### Sharpness for one-sided translations of an arbitrary tape

Use the full mask and allow an arbitrary binary tape
on the relevant interval \((L,A+T]\). Index the tape
backwards from \(A+T\) and work modulo \(z^{A+T-L}\).
The scalar probe at \(-u\) has weight polynomial
\(z^u D(z)\), where \(D(z)=\prod_j(1+z^{d_j})\).
Its constant coefficient before the shift is one.
Thus all one-sided probes of distinct orders inside
this window form a triangular basis. The weight
of the bit-one face is \(D(z)/(1+z^{d_j})\), so
the unique expansion in that basis uses exactly
the geometric progression in (2). Restriction to
the common progression gives the same proof on
its rescaled index set.

For the full first XOR all the nonzero translates
and the common center are necessary in this
arbitrary-tape model. Even on any adaptive path,
an unqueried required basis coefficient can be
flipped while fixing all queried values. For the
scalar integer first moment the corresponding ratio
is \(A+\sum_j d_j/(1+z^{d_j})\), with alternating
coefficients, and its center is \(A+T\). There
are no cancellations on nonzero translates by
the distinctness proof. This statement concerns
a fixed backward parent-probe basis. It does not
preclude direct identities for actual arithmetic
coefficients or the two-sided use of boundary data.

The next test is to obtain a full-mask coefficient
of the phase-weighted unary product, or enough
translated counts together, without enumerating
the dense interval. The output dimensions and
probe counts alone do not establish an acquisition
cost.


