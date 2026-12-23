# Binary grids for all eight quadratic tests

Use the [screened progression](principal_onenorm.md)
\(n=1+k2^m,\ m=332192807,\ k=2+3t,\ 0\le t<2^{26}\).
The [eight adaptive tests](principal_quadratics.md) already remove the
forced squareclass and give eight independent characters on the allowed
residue classes. This independence concerns residue classes. The
distribution of the actual prime divisors remains a model assumption.

For any one of the selected tests, try to write the answer as a ratio
of two rows of signed binary chunks. Set
\[
 e_j=\lfloor mj/r\rfloor,\qquad P=\sum_{j=0}^{r-1}p_j2^{e_j},
 \qquad |p_j|\le 2^{64}-1 .
\]
Each row has independent coefficients. The choice of r may depend on
the candidate. Even the first test already has the following obstruction.
[Reproducible arithmetic checks](principal_norm_joint.py)

| Target | All grid lengths r excluded through | Minimum spacing in bits at that endpoint |
|---|---:|---:|
| \((P/Q)^2=-1\bmod n,\ Q\) a unit | 1,855,825 | 179 |
| \((P/Q)^2=-D\bmod n,\ Q\) a unit, any selected D | 1,805,395 | 184 |
| \(aP^2+bPQ+cQ^2=nR^2,\ R\ne0\), any selected form | 1,866,251 | 178 |
| Same with \(R=1\) | 2,129,441 | 156 |

Both exact equations also allow arbitrary indices \(j\ge0\) with at
most r occupied slots in each row. The bounds apply to these regular
grids. They give no running-time bound on producing unrestricted dense
coordinates. For comparison the [earlier arbitrary-shift bound](proth_chunks.md)
concerns a different family and permits independently chosen positions.

## Why the forced root is different

At \(B=2^{(m-1)/2}\) we have \(1+2kB^2=n\). Hence \(1/B\) represents
a square root of \(-2k\) even on composites. This is a two-slot answer
at \(r=2\). Every selected D has a different squareclass from \(2k\).

Indeed \(k2^m\) is never a proper power on the
[eligible list](proth_eta.md). The choice \(D=1\) is therefore excluded
as the forced class. Since \(2k\equiv1\bmod3\), neither 2 nor any
squarefree multiple of 3 can have its class. The remaining possibilities
are odd primes \(\ell\) from the panel. Equality would force the
squarefree part of k to be \(2\ell\). The panel swaps that \(\ell\)
out for 23 whenever this can happen, and uses 23 only on a swap.

Let \(m=sr+v\), with \(0\le v<r\), and put \(C=k2^v\).
For each selected D the polynomial
\[
                 G(Z)=Z^r+C
\]
is irreducible over \(E=\mathbf Q(\sqrt{-D})\).
Suppose a proper monic factor has degree \(0<d<r\) and product of
roots u. Then \(u^r=(-C)^d\), so
\(\mathrm{Norm}(u)^r=C^{2d}\). The gcd of r and all prime valuations
of C is one, since a common prime exponent would make
\(k2^m=C(2^s)^r\) a proper power. Taking valuations gives \(r\mid2d\).
Thus \(r=2d\) and \(\mathrm{Norm}(u)=C\).

Now \(u/\bar u\) is a root of unity in E. Among the selected D,
which exclude 3, the only possibilities are \(1,-1\), with \(i,-i\)
also possible for \(D=1\). The first two force C to be a square or
D times a square respectively. Both fail because r is even, so C has
the squareclass of \(2k\). For \(u/\bar u=\pm i\) the real and
imaginary parts of u have equal absolute values, giving twice a
square, also impossible. Taking the reciprocal polynomial proves
irreducibility of \(F(Z)=1+CZ^r\) over E as well.

## Grid multiplication

Use the [binary shift basis](principal_grid.md)
\(U_j=2^{\lfloor vj/r\rfloor}Z^j\), so \(U_j(2^s)=2^{e_j}\).
Then \(2U_iU_j\) is either \(U_{i+j}\) or \(2U_{i+j}\), and
\(2^v Z^r U_j=U_{j+r}\).
An integer row \(\sum h_j U_j\) with \(|h_j|<2^s\)
evaluating to zero must vanish identically. The lowest occupied
coefficient would have to be divisible by \(2^s\).

Write \(H=2^{64}-1\), and lift the rows to polynomials using this
basis. For a modular root, reduce \(2k(P^2+DQ^2)\) modulo F using
\(kU_{j+r}=-U_j\). The coefficient at a fixed index involves at
most r ordered pairs in each square, because one index determines
the other modulo r. The coefficient magnitudes are bounded by
\[
                         2k(1+D)r H^2.
\]
When this is below \(2^s\), the evaluated row has absolute value at
most \(2^m-1\). Indeed \(e_j\le m-(r-j)s\) for \(j<r\), so sum the
geometric bound with coefficient \(2^s-1\). The row is divisible by
n upon evaluation since \(F(2^s)=n\). It therefore vanishes, giving
\(F\mid P^2+DQ^2\) as polynomials. Irreducibility over E and
conjugation force F to divide both \(P+\sqrt{-D}Q\) and its conjugate.
As P and Q have degrees less than r, both vanish, contradicting the
unit denominator.

For an exact norm use \(2(aP^2+bPQ+cQ^2-FR^2)\) without reduction.
The coefficient bound is \(2(a+|b|+c+1+k)rH^2\), or
\(2((a+|b|+c)rH^2+1+k)\) for \(R=1\). Below \(2^s\) this gives an
exact polynomial identity. The quadratic form factors over E into
conjugate linear factors times a rational constant, since its
discriminant is \(-D\) or \(-4D\). Thus F occurs to even multiplicity
on the left and odd multiplicity on the right. This proves the
obstruction. The table uses \(k\le3\cdot2^{26}-1\), \(D\le69\),
and \(a+|b|+c\le33\) from the form library.

## Controls

Two primes and two composites at \((m,k)=(75,5),(79,44),(75,35),(79,26)\)
exercise both parities of k. Direct integer checks with r from 1 to 4
and coefficients in \(\{-1,0,1\}\) rejected every one of 229,728
unit-denominator root pairs and 20,146,500 nonzero-denominator norm
triples across the selected tests. Norms used a set of all possible
\(nR^2\) values. The replay separately compared folded squares with
direct modular squares. The forced class worked on all four inputs.
Outside the coefficient bound \(40961=31^2+(8+3\cdot2^6)^2\)
gives a positive control on the two-slot grid at \(m=13,k=5\).
No candidate was eliminated or proved prime by the grid obstruction.

    rtk proxy nice -n 19 uv run --offline --no-project --with python-flint==0.9.0 --python 3.12 python -B principal_norm_joint.py
