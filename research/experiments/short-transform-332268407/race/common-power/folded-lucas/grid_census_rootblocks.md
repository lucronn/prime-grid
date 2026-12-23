# Can the second reverse Lucas step reuse two large blocks?

At the saved exponent \(p=332268407\), take a block of \(L=18,459,355\)
bits. Even if two blocks can be chosen arbitrarily for each input,
combining them in the 18 positions below cannot supply the next
[reverse Lucas root](grid_census_reverse_odds.md). The multipliers
in each position can be as large as \(2^{329595}\) in magnitude.

For example, with denominator 1, take one arbitrary block, reuse it
at any of the 18 positions with independent signs or multipliers,
and add independent corrections of that same bounded size. This is
the case \(t=1\) below. Two arbitrary blocks require representing the
denominator in the same two blocks. The argument leaves open other
representations, including unrestricted arithmetic on individual bits.

[Exact checks](grid_census_rootblocks.py) · [Recurrences](grid_census_rootrank.md) · [Symmetric products](grid_census_cosetroots.md)

## Precise statement

Let \(p=mL+\delta\) where \(m\ge18,\ m\equiv2\bmod4,\ 1\le\delta<m\)
and \(\gcd(m,\delta)=1\). Set
\(B=2^L,\ M=2^p-1=2^\delta B^m-1,\ \ell=m/2\).
Let \(a,b,c,d\) be integer polynomials of degree below \(m\) with all
coefficients bounded in magnitude by \(A\ge1\). Allow arbitrary
integers \(|s|,|t|\le B\). Define
\[
 P=a(B)s+b(B)t,\qquad Q=c(B)s+d(B)t,\qquad \gcd(Q,M)=1.
\]
Put
\[
 H_0=2m^2 A^2(3+2^{(\delta+1)/2})2^{3\delta},
 \qquad H_*=7!\,H_0^7 .
\]
If \(24H_*^4<B-1\), then for either sign \(\epsilon=\pm1\),
\[
 (P/Q)^2\ne 2+\epsilon\,2^{(p+1)/2}\pmod M .
\]
This covers both fixed branches even at a composite modulus. At a
prime modulus these exhaust the possibilities after two reverse
steps. A composite modulus can admit mixed choices of sign at
different prime divisors.

For \(A=2^w\) the following are inclusive bounds on \(w\). The uniform
column takes \(\delta=m-1\) and \(L=\lfloor332192807/m\rfloor\).
Every prime exponent at least 332,192,807 satisfies the coprimality
condition for these rows. The other columns use the actual remainders.

| \(m\) | Uniform \(w\) | \(w\) at 332,192,807 | \(w\) at 332,268,407 |
|---:|---:|---:|---:|
| 18 | 329,520 | 329,520 | 329,595 |
| 26 | 228,104 | 228,128 | 228,194 |
| 42 | 141,159 | 141,191 | 141,223 |
| 66 | 89,757 | 89,830 | 89,798 |
| 130 | 45,396 | 45,557 | 45,445 |
| 254 | 22,901 | 23,034 | 23,201 |
| 514 | 10,632 | 11,073 | 11,002 |
| 1,026 | 3,976 | 4,574 | 5,143 |
| 1,794 | 156 | 817 | 377 |

The bound on the left of the height condition scales as \(2^{56w}\).
Its even value precludes equality with \(B-1\), so a bit-length check
suffices. No prize-size residue is required.

## Proof

Write \(\pi=2^{1/m}\) and \(\alpha=\pi^{-\delta}\). Coprimality gives
\(\mathbb Q(\alpha)=\mathbb Q(\pi)\) by Bézout. The degree is \(m\)
since \(X^m-2\) is Eisenstein, including over \(\mathbb Q_2\).
Define
\[
 \theta(X)=2+\epsilon 2^{(\delta+1)/2}X^\ell,\qquad
 H(X,S,T)=(aS+bT)^2-\theta(X)(cS+dT)^2 .
\]
Then \(\theta(B)\) is the desired argument. At \(\alpha\),
\(\theta(\alpha)=2+\epsilon\pi^\ell\) has odd valuation \(\ell\)
under the normalization \(v_\pi(\pi)=1\), so it is a nonsquare.

For each polynomial \(R\) of degree below \(m\) form
\[
 H_R=2^{3\delta}\big(R H\bmod (X^m-2^{-\delta})\big).
\]
For a monomial \(R=X^i\), all three coefficients in \(S^2,ST,T^2\)
are integer polynomials in \(X\). The degree before reduction is
at most \(3m+\ell-3<4m\), so three wraps suffice. Each coefficient
polynomial has sum of absolute coefficients at most \(H_0\) by
multiplication of the original coefficient sums. Reduction only
shrinks this bound before the clearing factor. Substitution at \(B\)
respects the relation modulo \(M\) since 2 is invertible there.

Suppose a representation works. If \(ad-bc\) vanishes at \(\alpha\),
it vanishes modulo \(M\) at \(B\) by reduction. Thus \(aQ=cP\) and
\(bQ=dP\) there. Since \(Q\) is a unit, the coefficients of \(S^2\)
and \(T^2\) of \(H_1(B,S,T)\) both vanish modulo \(M\). Each has
absolute value at most \(H_0 B^{m-1}<M\), so vanishes over the integers.
An integer polynomial of coefficient height below \(B\) that vanishes
at \(B\) is zero by repeated reduction modulo \(B\). At \(\alpha\)
the nonsquare forces all four polynomials to vanish, contradicting
the unit condition by their degree. We may take the determinant to
be nonzero at \(\alpha\).

### Eliminating the two blocks

Impose vanishing of the \(X^{m-1}\) and \(X^{m-2}\) terms of each
of the three coefficient polynomials of \(H_R\). The six linear
constraints have rank \(r\le6\) over the rationals. Choose \(r\)
independent rows and a nonsingular pivot minor. For each free
column, Cramer's rule with the determinant as its free coordinate
gives an integer vector supported on at most \(r+1\) entries, each
bounded by \(r!H_0^r\). These form a rational basis of dimension
\(m-r\), with standard unit vectors when \(r=0\). For each basis
vector the three coefficient sums are at most \(H_*\).

At \(B,s,t\) every such form is divisible by \(M\), but has magnitude
at most \(3H_* B^{m-3}B^2<M\), hence equals zero. Since \(Q\) is
a unit, \((s,t)\ne(0,0)\). The homogeneous resultant of any two
forms therefore vanishes at \(B\), including when one block is zero.
The \(4\times4\) Sylvester determinant has sum of absolute coefficients
at most \(24H_*^4<B-1\). Thus the resultant is identically zero.

At \(\alpha\) each basis form becomes a nonzero scalar multiple of
the irreducible quadratic \(H(\alpha,S,T)\). Indeed \(R(\alpha)\ne0\)
by the degree bound. Each form is irreducible over \(\mathbb Q(X)\)
as a binary quadratic, since a square polynomial discriminant in
\(\mathbb Q(X)\) would be a polynomial square and specialize to a
square. The vanishing resultants force proportionality over
\(\mathbb Q(X)\). Divide one triple by the gcd of its entries to get
a primitive triple \(G\). Every basis form is a polynomial multiple
of \(G\), since any remaining denominator would divide all its entries.

If \(d_G\) is the largest degree of the entries of \(G\), the space
of multiples of degree at most \(m-3\) has dimension \(m-2-d_G\).
Evaluation at \(\alpha\) proves injectivity of \(R\mapsto H_R\).
Consequently \(m-6\le m-2-d_G\), giving \(d_G\le4\). The discriminant
\(D(X)\) of \(G\) has degree at most \(8<\ell\). Writing \(H_R=u_R G\)
and taking discriminants at \(\alpha\) now gives
\[
 D(\alpha)=\theta(\alpha)
 \left(\frac{2^{3\delta+1}R(\alpha)(ad-bc)(\alpha)}{u_R(\alpha)}\right)^2
 \ne0 .
\]

### The missing coefficient modulo 2

For any nonzero rational polynomial \(D\) of degree below \(\ell\),
the terms \(d_i\alpha^i\) have distinct valuations modulo \(m\),
given by \(m v_2(d_i)-\delta i\). Divide the sum by the power of
\(\pi\) at its unique smallest valuation. In the ring of integers
modulo \(2=\pi^m\), namely \(\mathbb F_2[\pi]/(\pi^m)\) by Eisenstein,
the resulting unit has **zero** coefficient at \(\pi^\ell\).
Indeed rational odd units reduce to 1, and two indices would have
to differ by \(\ell\bmod m\) for that term to occur, impossible for
indices from 0 through \(\ell-1\).

In contrast, normalizing \(\theta(\alpha)y^2\) for \(y\ne0\) gives
\((1+\pi^\ell)v^2\) modulo 2 for a unit \(v\). The square has constant
coefficient 1 and only even powers. Since \(\ell\) is odd, the
coefficient at \(\pi^\ell\) is **one**. This contradicts the
discriminant identity.

## Checks

The replay tested 860 coprime index pairs, including the boundary
where degree \(\ell\) permits the missing term. It tested 30 signed
instances at three exponents, of which 12 had singular determinants.
For the other 18 it checked 420 basis vectors and a nonzero resultant
per instance, independently computing the determinant at \(B\).

At \(p=23209\) Lucas–Lehmer supplied a true trace and verified the
prime control. Taking negatives and the complementary root gave all
four roots. For three nonsingular choices of the polynomials and each
root \(x\), the direct equation forces \(s=zt\bmod M\), with
\(z=(dx-b)/(a-cx)\) evaluated at \(B\). The script checks invertibility,
which also excludes \(t=0\) for a valid pair. A solution would give
\(|z/M-k/t|\le B/M\). The nearest fraction with denominator at most
\(B\) violates this bound in all 12 checks.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_census_rootblocks.py
~~~
