# Small carries in generalized Fermat factors · 2026-12-16

## Protocol

The previous [single-term obstruction](roots.md) leaves a two-term
question. In \(A=\mathbb Z[\zeta]\) for a primitive \(2d\)-th root
of unity \(\zeta\), write \(H^2=1+(x-\zeta)S\). Seek a nontrivial
root of 1 modulo \(x^d+1\) by finding an integral \(H\). This would
provide a factor through a gcd when evaluated at \(x\).

1. For fixed \(16\mid x\), predict that a signed two-term \(S\) on
   distinct odd indices survives the dyadic square test exactly when
   the constant term of \(\zeta S\) is 1. Enumerate the complete
   quartic square image modulo 16. Independently at degrees 16, 32 and
   64, decide the unit-square condition modulo 4 by solving for the
   remaining binary digits of a putative square root. Compare each
   sign and index pair. A disagreement requires investigation.
2. Test a stronger obstruction on both target intervals in
   [structure.md](structure.md). For any odd-supported signed carry
   the two vectors in the proof below should have all their integer
   minors forced to zero by divisibility and small size. Check the
   exact numerical inequalities before drawing conclusions. Reject
   this route if it excludes the entire signed range. Also test
   bounded coefficients and an out-of-range positive control.
3. Use the multiplying field norm and actual integer squares on
   tiny inputs as cross-checks. Reserve degree 8 and the binary
   confirmation data. There are no fitted parameters, ordered
   candidate selections, primality labels or extrapolated p-values.

## Which two terms survive locally?

Let \(d\ge4\) be a power of two, \(16\mid x\),
\(\theta=\zeta^2,\ e=d/2\), and \(T=\zeta S\). Multiplication by
\(\zeta\) sends two signed odd powers to two distinct signed powers
of \(\theta\) of indices from 0 to \(e-1\). All dyadic valuations
below refer to the unique prime over 2. The residue field has two
elements. The element \(1-T\) is a unit, so by Hensel's lemma
\(1-T+xS\) is a square locally exactly when \(1-T\) is.

If the constant coefficient of \(T\) is 1, the remaining term of
\(1-T\) is a signed power of \(\theta\), hence a square in the
larger field. The converse uses two elementary facts.

* For \(w\) a primitive \(2^a\)-th root with \(a\ge2\), let
  \(B=\mathbb Q_2(w)\subset F=\mathbb Q_2(\zeta)\).
  The only possible nontrivial quadratic subextension of \(F/B\)
  is \(B(\sqrt w)\), since \(F/B\) is cyclic. Thus an element of
  \(B\) square in \(F\) is a square or \(w\) times a square in \(B\).
* In the integral basis \(1,w,\ldots,w^{[B:\mathbb Q_2]-1}\), a square
  modulo 2 has only even powers. Multiplication by \(w\) makes them
  odd. Consequently all odd coefficients of the element must occur
  at indices of the same parity.

For \(1-T=1\pm\theta^j\pm\theta^k\), \(0<j<k<e\), remove the largest
common power of two from \(j,k\) by replacing \(\theta\) with a power
\(w\) of it. The constant and an odd index now violate the parity rule.
In the other case \(1-T=2\pm w^j\) with \(j\) odd after the same
reduction. It must equal \(wz^2\). When \([B:\mathbb Q_2]=2\),
write \(z=u+wv\) with \(u,v\in\mathbb Z_2\). In general take
\(u,v\in\mathbb Z_2[w^2]\). Comparing the odd part of
\(z^2=2w^{-1}\pm w^{j-1}\) gives \(uv=w^{-2}\). Then both \(u,v\)
are units and \(z\) reduces to zero in the residue field, contradicting
the fact that \(z^2\) is a unit.

Only \(2(e-1)\) of \(2e(e-1)\) patterns survive. For the narrow
family this leaves 4,194,302 patterns out of 8,796,088,827,904. These
are **patterns per candidate**, so the ratio gives no enrichment in
candidate selection. The [independent global proof](carry_global.md)
excludes every remaining pattern in both target intervals.

## Stronger obstruction for any number of odd-index terms

Let \(d\ge16\) be a power of two and \(2^s\mid x,\ 4\le x<2^{2s}\).
Allow any nonzero \(S\) supported on odd indices with integral
coefficients of magnitude at most \(h\). Define

\[
 a=\lfloor\log_2(h+1)\rfloor,\quad Q=2^{2s-a-2},\quad
 L=h\sqrt{d/2}.
\]

**Claim.** For even integral \(Q\), if \(16x L^4<Q^2\), the equation
\(H^2=1+(x-\zeta)S\) has no integral solution. The hypotheses hold
even for \(h=32\) on both project intervals. This works for each
candidate individually, however its coefficients are selected.

Write \(C=1-\zeta S\) and let \(\sigma\) send \(\zeta\) to \(-\zeta\).
Then \(\sigma C=C,\ \sigma S=-S\). If \(C=0\), applying \(\sigma\)
to \(H^2=xS\) gives \(\sigma H=\pm iH\), impossible since \(\sigma\)
fixes \(i\) and has order two. Otherwise set \(R=H\sigma H\). Then

\[
 R^2=C^2-x^2 S^2.
\]

Normalize \(v(2)=1\). We have \(v(C)<a+1\), since some nonzero
coefficient is bounded by \(h+1<2^{a+1}\) and divisibility by an
integer power of 2 is coefficientwise in the integral power basis.
At least one of \(R+C,R-C\) has valuation at most \(1+v(C)\), and
the sum of their valuations is at least \(2s\). Choosing a sign for
\(R\), we obtain \(R=C+QW\) with integral \(W\ne0\), hence

\[
 CW+(Q/2)W^2=-\frac{x^2}{2Q}S^2.
\]

The scalar on the right is an integer. Every two-by-two minor of
the two coefficient vectors \(CW,S^2\) is therefore divisible by \(Q/2\).

Use \(\|\cdot\|_2\) for the Euclidean norm of the power-basis
coefficients. Its square is the mean squared magnitude at the \(d\)
complex embeddings, by orthogonality of the odd powers of \(\zeta\).
At each embedding \(|R|^2\le |C|^2+x^2|S|^2\), giving

\[
 \|W\|_2\le\frac{2\|C\|_2+x\|S\|_2}{Q}
 \le\frac{2xL}{Q},\qquad
 \|C\|_2\le1+L\le2L .
\]

The coefficient of a product is a signed inner product, so
\(\|CW\|_\infty\le4xL^2/Q\) and \(\|S^2\|_\infty\le L^2\).
Every minor has magnitude at most \(8x L^4/Q<Q/2\) and must vanish.
Thus \(CW\) is a nonzero rational multiple of \(S^2\), and so is
\(W^2\) by the displayed identity. Dividing gives \(W/C\in\mathbb Q\)
and then \((S/C)^2\in\mathbb Q\).

This is impossible. The automorphism \(\tau\) sending
\(\zeta\mapsto\zeta^{1+d/2}\) satisfies \(\tau^2=\sigma\), since
\(d^2/4\) is a multiple of \(2d\). If \((S/C)^2\) were rational,
\(\tau\) would send \(S/C\) to itself or its negative. Its square
would fix this nonzero ratio, whereas \(\sigma(S/C)=-S/C\).

At \(s=40,d=2^{22},h=32\), the conservative check with \(x\)
replaced by \(2^{80}\) gives equality. The actual strict upper
limit on \(x\) supplies the strict inequality. For the wide family
there is substantial slack. In particular **every signed carry**
is excluded. Modulo 2 the defining equation forces all even-indexed
coefficients of \(S\) to be even, hence zero for signed carries.
Together with the prior coefficient bound, any nontrivial root of 1
must have \(\sum h_i^2\ge2x-3\). Indeed \(\|S\|_\infty\ge2\) and
\((x-1)\|S\|_\infty\le\sum h_i^2+1\).

## Reproduction and falsification checks

Run `python3 -B folded.py`. For degree four all 65,536 quartic
vectors modulo 16 give two passing sign patterns out of four. For
degrees 16, 32 and 64 the corresponding counts are **14/112, 30/480
and 62/1,984**. The latter checks solve the full square congruence
modulo 4. Given the low-half binary root \(U\), the remaining binary
roots are \(U+(1+J)W\) with \(J=\zeta^{d/2}\), \(\deg W<d/2\).
After subtracting \(U^2\) and dividing by 2, the required correction
is \((1+J)UW+JW^2\bmod2\), a binary linear map. Passing modulo 4
alone is generally only necessary. Here the sign classification
proves every passing pattern is locally square. A separate direct
convolution search over 25,229 binary lifts confirmed the degree-16
result, and a second mathematical review checked the general bound.

The quartic out-of-range example \(x=470832\) gives an actual square
identity with \(S=X-X^3\). The norm determinant and both proper
factors 221,140,097,953 and 222,226,778,209 were checked directly.
The size restriction matters. On an Apple M4 using Python 3.14.6,
the run took 0.28 s wall, 0.14 s CPU and 16.1 MiB peak RSS. The target
inequalities cost only a few integer operations. The method rejects
no candidates in either target interval, giving exactly 1× yield
before overhead. Retire the signed-carry search. Mixed-parity carries
with even coefficients of magnitude at least two remain outside the
general obstruction.
