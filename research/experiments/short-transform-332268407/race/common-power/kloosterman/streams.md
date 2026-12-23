# Reusable coefficient tables for every group size

Use the eigenvalues \(v^j\sigma_j(v)\), \(j\ge1\), of the
[ordinary transfer](unit.md), including its external factor \(v\).
Put \(\sigma_0=1\), \(r=p-2\), \(D=2^K\), and
\(\Theta(v)=\sum_{b\ge0}v^{2^b}\). Arithmetic is over \(\mathbb F_2\).

The [shift law](shift.md) determines the first change in each unit.
The stronger congruence proved below determines an entire block.
For every power of two \(d\ge1\) and \(j\ge0\),
\[
 \sigma_{j+2d}=(1+v^d)\sigma_j\bmod v^{2d}.                    \tag{1}
\]
This gives a single table per mode, shared across **all** candidate
exponents and resolutions. In particular the even modes can use the
same table again as the resolution doubles.

## Extracting individual bits

Write \(j=am\) with \(a\) a power of two and \(m\) odd. Set
\[
 U_j=\sigma_j^{1/m},\qquad
 S_j(n)=[v^{an}]\Theta(v)\,U_j^{-n}\quad(n\ge1).
\]
The odd root exists uniquely, since raising to an odd power is an
automorphism of the units of constant term one. At precision \(b\)
one can invert \(m\) modulo any power of two at least \(b\).
By keeping even degrees and halving indices, \(S_j(2n)=S_j(n)\).

Let \(C_j(D,r)\) be the contribution of this mode to the zero-class
parity, excluding the separate artificial bit. It is zero if \(jr\ge D\).
Otherwise,
\[
 C_j(D,r)=[v^{D-jr}]\Theta(v)\,\sigma_j^r,\qquad
 \boxed{C_j(D,r)= S_j(D/a-mr) + [a>1]\,C_j(D/2,r).}           \tag{2}
\]
Indeed at \(n=D/a-mr\) the series in the table includes the extra
factor \(U_j^{-D/a}\). For \(a=1\) this is 1 modulo \(v^D\).
For \(a=2d>1\) iterate (1) from zero an odd number of times.
This gives \(U_j^{-1}=1+v^d\bmod v^{2d}\), since both inversion and
an odd root preserve that congruence. Hence
\(U_j^{-D/a}=1+v^{D/2}\bmod v^D\). The second term supplies the
contribution at half the resolution.

The result is \(B_0=1+\sum_{j<D/r} C_j(D,r)\).
When \(r<D\le2r\) this is simply \(1+S_1(D-r)\).
For general \(D\) the removal of the separate positive powers
\(\sigma_j^r\) makes it possible to reuse every table over many inputs.
The tables can be built by binary sections. For \(R=U_j^{-1}\)
put \(P=v^a\Theta\) initially. To compute the entries
\([v^{a(n+1)}]P R^n\), split \(n\) by parity. The even branch uses
\(\mathcal C_0(v^aP)\), the odd branch uses \(\mathcal C_0(PR)\),
and both keep \(R\) with index \(\lfloor n/2\rfloor\).
Here \(\mathcal C_0\) keeps even coefficients and halves exponents.
The formulas follow by pulling \(R^{2b}=R(v^2)^b\) through the section.

## Proving the stronger shift

Keep the zero-based \(L,W,D_v=\operatorname{diag}(v^i)\) and the
negative padding from the [triangular factorization](shift.md).
Use a finite interval \(0,\ldots,N-1\) with the first \(2d\) entries
representing negative indices, so the integer coordinate at position
\(i\) is \(i-2d\). Here \(L,W\) denote the padded factors. Write
\(T\) for the upshift on row vectors and \(Y\) for the downshift.
Pad as far to the right as needed, then take the coefficientwise limit.
For \(j\ge0\) use pivot \(k=2d+j-1\). Its eigenvalue is
\(\lambda=v^k\sigma_j\) in the limit. At \(j=0\) the row of \(L\)
at coordinate \(-1\) has only its diagonal, as do the entries to its
left in all later rows. The trailing block starts at \(-1\) with an
upper triangular split at zero, so this extra eigenvalue has unit 1.

### Reduction to a single matrix element

Moving the integer coordinates up by \(2d\) multiplies \(L\) on
the right by \(1+Y^d\), by the binomial formula for its rows.
The change in \(W\) starts at upper distance \(2d\), by the factor
\((\Theta(t)/t)^{2d}\). Use the normalized minor expansion from the
shift proof. A changed \(W\) entry costs at least \(2d\) orders,
so it can be discarded modulo \(v^{2d}\). Introduce a parameter
\(z\) by multiplying \(L\) by \(1+zY^d\). A term of degree \(b\)
in \(z\) in each normalized determinant coefficient costs at least
\(bd\) orders through its total lower distance. The simple-root
lift respects this bound, by recursive substitution or implicit
differentiation for the linear term and coefficient comparison
for higher terms. Thus only the constant and linear terms enter
at \(z=1\bmod v^{2d}\) in the unit part.

Rotate the factors to \(B=WD_vL\). The perturbation is
\(B(1+zY^d)\). For a left and a right eigenvector \(\ell,u\)
at the chosen slope, define
\(\langle F\rangle=\ell F u/(\ell u)\). Differentiating the simple
eigenvalue at \(z=0\) gives the relative change
\(\lambda'(0)/\lambda(0)=\langle Y^d\rangle\).
It remains to evaluate this to twice its leading precision.

### Localization and the leading term

Since \(B_{ij}\) is divisible by \(v^{\max(i,j)}\), both vectors
normalized to 1 at \(k\) have coordinate \(i\) divisible by
\(v^{|i-k|}\). To see this, substitute \(u_i=v^{|i-k|}u'_i\)
in the eigenvalue equation and divide row \(i\) by
\(v^{\max(i,k)}\). Below index \(k\), reduction gives the invertible
upper unit triangular equations with coefficients \(W_0=W\bmod v\)
up to column \(k\). Above index \(k\), only the term from \(k\)
and the right-hand diagonal remain after reduction. The same
argument for the transpose exchanges \(W_0\) and \(L^t\).
Deleting row and column \(k\) therefore leaves an invertible system
over the series ring, proving the divisibility. In particular
\[
 u'_i=(W_0^{-1})_{ik}\bmod v\ (i\le k),\qquad
 v^{k-i}\ell_i=(W_0)_{ki}\bmod v\ (i\ge k).
\]
Then \(\ell u=1\bmod v\), and either shift by \(b\) has expectation
of order at least \(b\). For \(1\le b\le k\) with ample right padding,
\[
 [v^b]\langle Y^b\rangle
  =(W_0Y^b W_0^{-1})_{kk}
  =[t^b](1+t)^{-b}.
\]
The substitution \(\Theta(t)\) in \(W_0\) has inverse \(t+t^2\),
so the conjugated shift multiplies by \((t+t^2)^{-b}\).
The bit \(\binom{2b-1}{b}\bmod2\) is one precisely at powers of two.

### Moving shifts through the two triangular factors

Put \(x=Y^2/(1+Y)\) and \(J=T+T^2\). Interpret \(J^{-2b}\) as
the Laurent series \(t^{-2b}(1+t)^{-2b}\) at zero, with each negative
monomial implemented by its downshift. For \(1\le b<d\),
\[
 \langle x^b\rangle=v^{2b}\langle J^{-2b}\rangle\bmod v^{2d}.       \tag{3}
\]
Indeed \(J^{-2b}W=W Y^{2b}\) on the integer line by substitution.
Next \(Y^{2b}D_v=v^{-2b}D_vY^{2b}\), and
\(Y^{2b}L=L x^b\) by the binomial row formula, expanded in downshifts.
Thus \(v^{2b}J^{-2b}B=Bx^b\) away from the boundaries.
At the lower cut only the first \(2b\) rows of the substitution
can differ. The missing entries of \(v^{2b}J^{-2b}B\) in column
\(i\) have order at least \(2b+i\), by upper triangularity of \(W\)
and the diagonal scaling before \(L\). Pairing with the localized
vectors and dividing by \(\lambda\) gives order at least \(k+1\ge2d\).
The upper cut only omits intermediate diagonal indices at least
\(N\), giving order at least \(N-k\) after division. This proves (3)
as \(N\) increases.

For \(d=1\) the leading-term calculation suffices. For \(d>1\),
successive squaring of \(Y^2=x(1+Y)\) gives
\[
 Y^d=\sum_{i=0}^{\log_2 d-1}x^{d-2^i} + Yx^{d-1}.
\]
The tail starts with \(Y^{2d-1}\), whose leading bit vanishes
because \(2d-1\) is not a power of two. In (3) at \(b=d-2^i\),
every nonconstant monomial of \(J^{-2b}\) has absolute displacement
at least \(2^{i+1}\). Its contribution has order at least
\(2b+2^{i+1}=2d\). The constant term is one precisely when
\(2b\) is a power of two, here only for \(b=d/2\). This leaves
\(\langle Y^d\rangle=v^d\bmod v^{2d}\), proving (1).

## Computation and limits

The [program](streams.py) lifts a left eigenvector normalized in
column \(j\), using the two possible parities of the row index to
multiply by \(E(x)\). In degree \(k\), columns above \(j\) use
earlier product coefficients. Below \(j\) the leading principal
matrix of \(E\) gives a binary triangular solve. Column \(j\)
then gives the new unit bit. The [record](streams.json) contains
113 tables with 38,829 bits at maximum resolution 1,024, and
546 checks of (1).

The [checker](check_streams.py) verifies 15 eigenvectors directly
by series multiplication, compares 64 units against a separate
right-vector algorithm, and checks all 38,829 table bits by ordinary
powers with FLINT. For 984 pairs of \(r,D\), it computes the parity
from positive powers without using (1) or (2). It compares 66 group
results to 46,318 integer factorizations, and 52 large-exponent
results to the earlier method. All agree. At the seven isolating
resolutions for \(p=11,13,15,17,19,21,23\), the bits are
\(0,1,0,1,1,0,0\). In the last case \(47\mid2^{23}-1\).
[Recorded checks](check_streams.json)

For \(D=2^h\), even a precomputed set of tables would require
\[
 \left\lfloor\frac{D-1}{r}\right\rfloor+
 \sum_{i=1}^{h}\left\lfloor\frac{D/2^i-1}{2r}\right\rfloor
\]
lookups by (2). At \(p=337223773\) the first term alone exceeds
\(2^{168611856}\). The [7-torsion method](torsion.md) uses a different
matrix and has its own precision bound. The present tables apply
to the ordinary matrix. Neither calculation gives a feasible search
time. Moreover at odd \(r<D\) the \(j=1\) lookup depends with
coefficient one on the bit of \(\sigma_1\) at degree \(D-r-1\)
when \(D-r>1\), by expanding the odd power against \(\Theta(v)\).
Truncating the unit at low order alone cannot determine that lookup.

Run both checks with python-flint from this directory.

    rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B streams.py
    rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B check_streams.py
