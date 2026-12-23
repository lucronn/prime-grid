# Sparse formulas for reversing the known power

For \(M=2^{20},\ H=2M,\ X=B^M,\ N=\Phi_{10}(X)\), suppose an
odd prime \(p\ne5\) divides \(B\) exactly once. All archived
four-factor bases have this property. Each contains four distinct
odd primes and at most one can equal 5. A prime input has a known
primitive \(H\)-th root \(B^5\). The [predicted endpoint](orientation.md)
is an odd power of it.

Consider a jump back by \(j\ge1\) squarings. With \(w=2^j\),
an odd positive \(a\), and \(G(B)\) a unit modulo \(N\), ask for
\[
 (F(B)/G(B))^w=B^{5a}\pmod N .
\]
Let \(t\) count the nonzero monomials across both polynomials,
and let \(C\) be the sum of the absolute values of their integer
coefficients. We allow arbitrary nonnegative exponents and
coefficients chosen separately for each candidate.

**No formula of this kind works if**
\[
 c=\frac{M}{(2w)^{t-1}}\ge1,\qquad 2C^w\le B^c.
\]
Since \(B>2^{79}\) throughout the archive, a sufficient bound is
\(C\le2^b,\ b=\lfloor(79c-1)/w\rfloor\). Some excluded cases are

| Squarings reversed | Total terms | Maximum \(b\) for this bound |
| ---: | ---: | ---: |
| 1 | 2 | 10,354,687 |
| 1 | 4 | 647,167 |
| 1 | 10 | 157 |
| 1 | 11 | 39 |
| 2 | 7 | 78 |
| 3 | 5 | 157 |
| 4 | 4 | 157 |
| 6 | 3 | 78 |
| 9 | 2 | 157 |

In particular ten signed 64-bit coefficients cannot produce even
the next square root. This bound weakens quickly with the jump
length. It leaves open a direct construction of the initial proof
witness and formulas outside these constraints.

## Shortening the span of all exponents at once

For each monomial of exponent \(e_i\), set \(h_i=we_i\) in the
numerator and \(h_i=we_i+5a\) in the denominator. Use the lattice
\[
 (d,r_2,\ldots,r_t),\qquad
 r_i=d(h_i-h_1)-wM q_i,\qquad q_1=r_1=0 ,
\]
with integral \(d,q_i\) and determinant \((wM)^{t-1}\).
Write \(S=\max_i r_i-\min_i r_i\).
The centrally symmetric compact convex body \(S+c|d|\le M\)
has volume \(2M^t/c=2^t(wM)^{t-1}\). In fact the section
\(S\le v\) has volume \(t v^{t-1}\) by conditioning on which of
the \(t\) coordinates is smallest, including the fixed zero.
Integrate at \(v=M-c|d|\). Minkowski's theorem applies at equality
by compactness. At \(d=0\) the only point possible is zero since
\(wM>M\). Hence there is a point with \(1\le d\le M\) and
\(S+cd\le M\).

## Lifting and excluding a zero norm

Take a primitive tenth root \(\zeta\), \(\beta^d=X/\zeta\),
\(K=\mathbf Q(\zeta,\beta)\), and write \(d=2^v\ell\) with \(\ell\)
odd. Put \(\eta=\beta^\ell/B^{M/2^v}\). This has order
\(10\cdot2^v\) since \(\eta^{2^v}=\zeta^{-1}\). The field
\(K_0=\mathbf Q(\eta)\) has degree \(4\cdot2^v\) and contains
\(\zeta\). Our \(p\) is unramified there. The valuation of
\(\beta^\ell=\eta B^{M/2^v}\) at a prime over \(p\) is
\(M/2^v\), coprime to \(\ell\). Thus the extension adjoining
\(\beta\) has degree \(\ell\) by ramification and
\([K:\mathbf Q]=4d\).

This full degree allows the specialization \(\zeta\mapsto X\),
\(\beta\mapsto1\bmod N\). The defining relations
\(\Phi_{10}(\zeta)=0,\ \beta^d=X/\zeta\) are monic and give the
full basis, and \(B\) is a unit modulo \(N\). Negative powers of
\(\beta\) are therefore allowed after inverting \(B\).

Let \(b_0^w=B\). Over \(K_0\) this has degree \(w\) by Eisenstein
at \(p\). Coprimality of \(w,\ell\) gives
\([K(b_0):K]=w\). In particular \(b_0^{5a}\) has degree \(w\)
over \(K\) because \(5a\) is odd.

Lift the terms to \(b_0^{h_i}\beta^{-q_i}\). Sum them with
their coefficients, subtracting denominator terms, and divide by
the monomial of least \(r_i\), say index \(l\). Each normalized
monomial is integral, since its \(wd\)-th power equals
\[
 B^{r_i-r_l}\zeta^{w(q_i-q_l)} .
\]
The lifted sum is nonzero. Before normalization it has the form
\(F'-b_0^{5a}G'\) with \(F',G'\in K\) and \(G'\ne0\) by its
unit specialization. Its relative norm after normalization is
\[
 \frac{(F')^w-B^{5a}(G')^w}{B^{h_l}\beta^{-wq_l}} .
\]
The denominator is invertible at the specialization. A predicted
match makes this integral relative norm specialize to zero, hence
its absolute norm is divisible by \(N\). This follows by applying
the specialization to its integral characteristic equation and
reading the constant term.

Every conjugate of the normalized sum has magnitude at most
\(C B^{S/(wd)}\). Its nonzero absolute norm has magnitude at most
\[
 C^{4wd}B^{4S}\le B^{4(cd+S)}/16^d
 \le X^4/16<N ,
\]
a contradiction. This argument uses the joint span of both sides
and the [earlier lattice method](../common-power/folded-lucas/lifts.md).

## Verification

For ten small combinations of \(M,w,t\), the [code](reverse.py)
enumerates the lift multipliers and checks the norm with the
resultant for \(\beta\). Its monic minimal polynomial is
\(T^{4d}-XT^{3d}+X^2T^{2d}-X^3T^d+X^4\).
All 80 bounded-coefficient trials had a positive absolute norm
below \(N\) and missed the congruence. Ten intentionally constructed
matches outside the bound gave norms divisible by \(N\).
The positive cases use earlier actual powers on independently
certified small primes. [Limits and checks](reverse.json)

    rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B reverse.py
