# Arbitrary cyclic carries at two

## Protocol · 2026-12-16

Extend the [two-carry test](root_mixed.md) to
all prescribed carries for \(k,n\) odd,
\(m=2^a,\ a\ge1,\ n\ge2m\). Put
\(R_t=nt\bmod m\), \(\lambda_t=m(1-v_2H_t)+R_t\)
with minus infinity for a zero carry, and
\(s=\max\lambda_t\). For \(s>0\) predict local
solubility on the full 2-adic digit lattice exactly
when \(s\) is even and every odd-index
\(\lambda_t<s/2\). Include the all-even case.
The predicted number of distinct carry words
modulo four, counting integral cases by existence
of at least one lift, is \((3\cdot8^{m/2}+4)/7\).
The result should cover all odd \(d\).

Use a uniformizer \(\pi^m=2u\) with \(u\) an odd
unit. For \(d=3\bmod4\) try
\(\omega=1+\sum_{j=1}^a\pi^{m-m/2^j}\)
to approximate \(\sqrt d\) to valuation \(2m-1\).
Check each of the possible integral cases separately.
Compare all four odd residues of \(d\bmod8\)
with direct products in the algebra and with exact
enumeration of the image modulo four. At \(m=2,4\)
check every odd \(k\bmod4\), odd \(n\bmod m\)
with all gaps at least two. At \(m=8\) use one
such pair, and compute the complete image by
convolving the two square indicator functions over
the product of eight cyclic groups of order four.
Compare the transform method with literal pairs at
the smaller degrees. Check \(\omega\) to degree
64 for odd unit parameters 1, 3, 5 and 7. Construct
a lifted witness by iteration for each nonintegral
class at degree four, verifying to at least 12 bits
of additional 2-adic precision. Audit the target
counts and whether uniform guessing of carry words
is viable. No search labels or target coefficients.

## Exact local classification

Use the [folded identity](root_radix.md), put
\(u_t=2^{\lfloor nt/m\rfloor}\alpha^{-t}\) where
\(\alpha^m=k2^n\), and set
\[
 V=\frac{\alpha-1}{2k}\sum_{t=0}^{m-1} H_t u_t .
\]
The question is whether \(A_*^2-dB_*^2=V\) with both
coordinates in the \(\mathbb Z_2\)-span of the \(u_t\).
This allows arbitrary 2-adic digits. A global fraction
also needs bounded integer digits and a unit denominator
at \(N=k2^n-1\).

Choose \(a',b'\) with \(a'n-b'm=1\). Then
\(\pi=\alpha^{a'}2^{-b'}\) satisfies \(\pi^m=2k^{a'}\)
and \(\alpha=\pi^n k^{-b'}\). The polynomial for \(\pi\)
is Eisenstein at two. The local field is totally ramified
of degree \(m\), with valuation \(v(\pi)=1,\ v(2)=m\),
residue field \(\mathbb F_2\) and ring \(\mathcal O=\mathbb Z_2[\pi]\).
Each \(u_t\) is an odd rational unit times \(\pi^{-R_t}\).
The \(R_t\) permute \(0,\ldots,m-1\). Thus the digit
lattice is \(\pi^{1-m}\mathcal O\) and \(v(V)=-s\)
for a nonzero word, since the summands have distinct
valuations modulo \(m\).

**Result for \(s>0\).** The word works locally exactly
when \(s\) is even and
\[
                   \lambda_t<s/2 \quad(t\text{ odd}).
\]
The test is independent of the odd argument \(d\).
For the mixed magnitudes two and one this is
\(2R_i-R_j<m\). It also tests unrestricted numbers
of nonzero carries. The proof below uses \(n\ge m\).
For the residue counts we keep \(n\ge2m\) so the
outgoing terms all vanish modulo four.

**Approximate square.** For \(d=1\bmod4\) take
\(\omega=1\). For \(d=3\bmod4\) take
\[
   \omega=1+\sum_{j=1}^a\theta_j,\qquad
   \theta_j=\pi^{m-m/2^j},\qquad \theta_0=1.
\]
Then \(v(\omega^2-d)\ge2m-1\), with equality in
the second case. Indeed \(\theta_j^2=2k^{a'}\theta_{j-1}\).
The constant \(1+2k^{a'}-d\) is divisible by four.
Each \(2\theta_j\) except the last pairs with
\(\theta_{j+1}^2\) to valuation at least \(2m\).
All other cross terms have higher valuation, leaving
\(2\theta_a\) at \(2m-1\).

**Necessity.** Multiply the equation by \(\pi^{2m-2}\)
and call the resulting right side \(U\). Write
\(X=\pi^{m-1}A_*,\ Y=\pi^{m-1}B_*,\ Z=X-\omega Y\).
Then
\[
 U=Z^2+2\omega ZY+(\omega^2-d)Y^2 .
\]
If \(s=2m-1\) the right side would have negative
valuation despite integrality. Otherwise
\(v(U)=2m-2-s<2m-2\) forces \(v(Z)=v_0<m-1\)
and \(v(U)=2v_0\). Indeed \(v(Z)\ge m-1\) makes
all terms too divisible, and below that level
\(Z^2\) has strictly smallest valuation. Hence
\(s\) is even, \(v_0=m-1-s/2\) and
\(U=Z^2\bmod\pi^{m+v_0}\).

In the power basis the cross terms of this square
begin at valuation \(m+2v_0\) or above, and all
diagonal valuations are even. The factor
\(\alpha-1\) can be replaced by \(-1\) at this
precision since \(n+2v_0\ge m+v_0\).
Each carry term has valuation \(2m-2-\lambda_t\).
It is visible below \(m+v_0\) exactly when
\(\lambda_t\ge s/2\), and is odd in degree exactly
when \(t\) is odd. No two terms share a basis slot.
This proves necessity.

**Sufficiency.** For every visible term put
\(\pi^{(2m-2-\lambda_t)/2}\) in \(Z\) with coefficient
one and sum them. Odd rational unit factors make
no difference below \(m+v_0\), since each term
can first change at its valuation plus \(m\).
The same cross-term bound gives \(v(U-Z^2)\ge m+v_0\).
Solve
\[
 \omega Y+\frac{\omega^2-d}{2Z}Y^2=\frac{U-Z^2}{2Z}.
\]
The right side is integral, the linear coefficient a
unit, and the quadratic coefficient has valuation at
least \(m-1-v_0\ge1\). Reduction gives one simple
root, which lifts by Hensel's lemma. Recover
\(X=Z+\omega Y\). The prime-researcher agent independently
checked the threshold and the approximating square.

### Integral right sides

For \(s\le0\) the zero value is immediate. For nonzero
\(V\in\mathcal O\) the exact word may need more digits
than its reduction modulo four.

* If \(d=1\bmod8\), let \(r^2=d\) locally. The
  factors \(A_*+rB_*,A_*-rB_*\) differ by a multiple
  of \(\pi\). A negative valuation of either factor
  would give the same negative valuation for both.
  Hence they must be integral with identical residues.
  Conversely any such factor pair gives digits by
  half-sum and half-difference divided by \(r\).
  A unit \(V\) uses \(1,V\), and a value of valuation
  at least two uses \(\pi,V/\pi\). Exactly valuation
  one is excluded.
* If \(d=5\bmod8\), the quadratic extension is
  unramified, since the base is totally ramified and
  \(\mathbb Q_2(\sqrt d)\) is unramified. The valuation
  must be even. Every unit is a norm of a unit, and
  its preimage can be taken congruent to one modulo
  \(\pi\) by multiplying by a Teichmüller unit of
  norm one in the residue extension of order four.
  In the basis \(1,(1+\sqrt d)/2\) the second coefficient
  is then divisible by \(\pi\), exactly what is needed
  to put both coordinates in the digit lattice.
  Scaling by powers of \(\pi\) covers every even valuation.
* If \(d=3\bmod4\), \((\sqrt d-\omega)/\pi^{m-1}\)
  has Eisenstein polynomial, since its trace and norm
  both have valuation one. Its integral basis shows
  every integral quadratic-extension element has
  coordinates in the digit lattice. A field element
  of integral norm is integral by the unique extended
  valuation. Thus the usual field norm condition is
  sufficient here. Equivalently use the rational
  Hilbert symbol \((d,\operatorname{Nm}_{K_2/\mathbb Q_2}V)_2\)
  by the projection formula.

For example, start from \(H_0=2\) and add
\(H_t=4\) where \(R_t=m-1\). The two words are
identical modulo four. The first value is
\(1\bmod\pi^2\), and the second is \(1+\pi\bmod\pi^2\).
For \(d=3\bmod4\) the integral norm of a unit is
always one modulo \(\pi^2\). Indeed in the Eisenstein
basis above the trace and norm of the second basis
element are both \(\pi\bmod\pi^2\), so their two
contributions cancel for a unit. The first value
is attained by setting the first coordinate in
that basis to one and lifting the second from
zero. After dividing by \(\pi\) the derivative is
a unit. The second value is excluded.

## Exact number of residue words

For \(s>0\) write \(s=2r,\ 1\le r<m\). Each
\(\lambda_t\) depends only on \(H_t\bmod4\) above
zero. The levels \(m+R_t\) and \(R_t\) correspond
to an odd carry and to twice an odd carry. At even
indices the leading level is fixed, and all lower
even levels are free binary digits, giving \(2^r\)
choices. At odd indices only odd levels strictly
below \(r\) are free, giving \(2^{\lfloor r/2\rfloor}\).
Here an odd carry at a fixed slot leaves the second
bit free, which is included in the lower levels.
When \(s\le0\) the only residue words are zero and
the word with \(H_0=2\) alone. Both have a lift,
using zero coordinates or \(A_*=1,B_*=0\) and the
carries induced by that square. This counts classes
admitting a lift, without asserting that all higher
digits of those two classes work.

The total number of attainable words modulo four is
\[
  1+\sum_{r=0}^{m-1}2^{r+\lfloor r/2\rfloor}
  =1+3\frac{8^{m/2}-1}{7}=\frac{3\cdot8^{m/2}+4}{7}.
\]
Thus at \(m=2^{20}\) fewer than \(2^{-524289}\)
of the \(4^m\) raw words are attainable. Uniform
guessing of unconstrained words fails even at this
first local condition. Generating only admissible
words still leaves roughly \(2^{1572863}\) classes.
This is a size estimate for the residue search.
It imposes no upper bound on a constructive method
that chooses a particular word.

## Checks

Run `/usr/bin/time -l nice -n 15 python3 -B root_mixed_dyadic.py`.
The [finite check](root_mixed_dyadic.py) verified
96 approximate squares. The images at degrees
2, 4 and 8 contained respectively 4 of 16,
28 of 256 and 1,756 of 65,536 words. Convolving
the two square images over \((\mathbb Z/4)^m\)
agreed at all 266,368 tests with 266,368 separate
literal comparisons. The agent's independent binary
enumeration used the fact that a square modulo four
only depends on each digit's parity. Fourier values were rounded
only after checking error below \(10^{-5}\).
At \(m=4,n=9,k=1\) all 104 predicted nonintegral
classes across four arguments lifted through
48 additional binary uniformizer steps, using
2,344 corrections. This tests the local criterion
without invoking a target prime model. Apple M4,
Python 3.14.6 and NumPy used 0.18 CPU seconds,
0.20 wall seconds and 60,178,432 bytes peak RSS.
