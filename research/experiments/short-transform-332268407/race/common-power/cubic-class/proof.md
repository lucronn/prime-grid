# The quadratic pairing from the principal ideal generator

Put \(X=3^L v^H=y^2\), with \(L>0\) even, \(H\ge2\) a power of 2,
\(v>1\) odd and coprime to 3. Write \(a=X-1,\ N=a^2+y^2,\ R=\sqrt N\).
Then \(X,N\equiv1\bmod8\). The [ideal construction](../cubic-geometry/proof.md)
gives \(I_v=(v,R-1)\) in \(\mathbb Z[R]\) and
\[
 I_v^H=(\xi),\qquad
 \xi=\frac{a+R}{(2X-1-2R)^L},\qquad
 \operatorname{Norm}(\xi)=-v^H .
\]
For prime \(N\), \(I_v\) must be principal by genus theory. This section
examines two ways to test that condition.

## Factor-local obstruction

If \(I_v=(b+cR)\) then \(b^2-Nc^2=\pm v\). Every prime \(q\mid N\)
is \(1\bmod4\) by the primitive representation \(N=a^2+y^2\).
Consequently \((v/q)=+1\) is necessary at **every** such prime.
One negative sign proves non-principality. Quadratic reciprocity gives
\((v/N)=(N/v)=1\) unconditionally, concealing pairs of negative signs.
For \(I_{v^{H/2}}\) with \(H\ge4\) even the individual symbols of its norm
are always positive.

The examples below use complete continued-fraction periods to check which
ideals are principal. The state \(S_d=(X-1,d)\) occurs on the principal
cycle exactly when \(I_d\) is principal. The forward implication follows
because a unimodular equivalence to \(R\) makes the lattice spanned by
\(d,R+X-1\) a scalar multiple of \(\mathbb Z[R]\). The reverse implication
is proved in the linked construction.

| \(X\) | \(v,H\) | primes where \(v\) is a nonresidue | \(I_v\) principal | \(I_{v^{H/2}}\) principal |
|---:|---:|---|---|---|
| 5625 | 5, 4 | 4657, 6793 | no | yes |
| 21609 | 7, 4 | none | yes | yes |
| 50625 | 5, 4 | none | yes | yes |
| 455625 | 5, 4 | 277297, 748633 | no | no |
| 439569 | 221, 2 | none | no | no |

The last example is squarefree with factors \(97,241,1129,7321\).
All four signs are positive and the 26,402-state cycle misses \(S_{221}\).
Thus even access to every sign would leave some nonprincipal ideals.

## An explicit pairing and its collapse

Assume \(I_v=(\beta)\). The element \(\epsilon=\xi/\beta^H\) is then
a unit of norm \(-1\). Its signs are positive and negative in the two
embeddings, so \(\delta=\epsilon R\) is totally positive of norm \(N\).
Its square class is explicitly
\[
 \delta_0=N+aR,\qquad
 \delta_0=\delta\left(\beta^{H/2}(2X-1-2R)^{L/2}\right)^2.
\]
In particular every residue symbol below can be studied without recovering
a generator. At both 2-adic embeddings \(\delta_0\equiv1\bmod8\) is a square.
At an odd prime \(r\nmid N\) where \(N\) is a nonsquare, the norm of
\(\delta_0\) to the residue field is \(Ny^2\), a nonsquare, so the quadratic
symbol in \(\mathbb F_{r^2}\) is fixed as well.

For **every** odd \(r\nmid N\) with \(s^2=N\bmod r\), choose either sign
of \(s\) with \(N+as\ne0\bmod r\). Put \(\pi=y+ia\) in \(\mathbb Z[i]\).
Then the rational and Gaussian residue symbols obey
\[
 \boxed{\quad
 \left(\frac{N+as}{r}\right)=
 \left(\frac{\pi}{r}\right)_4=
 \left(\frac{r}{\pi}\right)_4 .
 \quad}
\]
This identity holds even when \(N\) is composite and \(I_v\) is nonprincipal.

For a proof, the two nonzero values \(N\pm as\) have square product \(Ny^2\),
so the sign is immaterial when both are available. Choose \(s=y\) if
\(a=0\bmod r\), and \(s=a\) if \(y=0\bmod r\). Now
\[
 (N+as)(N+ys)=N(s+a+y)^2/2.
\]
Both factors are nonzero with this choice. Thus \(N+as\) has the same
quadratic symbol as \(2+2y/s\). Set \(z=(y+ia)/s\) in the Gaussian residue
ring. Its conjugate is \(z^{-1}\) and \(2+2y/s=(1+z)^2/z\).

* For \(r\equiv1\bmod4\) choose \(i\in\mathbb F_r\).
  In the two factors of the Gaussian ring modulo \(r\), the two choices
  of \(i\) are opposite. Their quartic symbols combine as
  \(((y+ia)/(y-ia))^{(r-1)/4}=z^{(r-1)/2}\) in this embedding, the
  required quadratic symbol.
* For \(r\equiv3\bmod4\), \(z^r=z^{-1}\) in \(\mathbb F_{r^2}\). The
  quartic symbol is \(z^{(r^2-1)/4}=z^{(r+1)/2}\), since \((r-1)/2\)
  is odd and \(z^{r+1}=1\). Also \(2+2y/s\) is the norm of \(1+z\),
  and \((1+z)^{r-1}=z^{-1}\). Its quadratic symbol is therefore
  \(z^{-(r+1)/2}=z^{(r+1)/2}\).

Gaussian quartic reciprocity gives the second equality. The primary
associates of \(r\) and \(\pi\) only require signs because \(a\) is even
and \(y\) is odd. The sign changes and reciprocity correction disappear
as both norms \(r^2,N\) are \(1\bmod8\).

## What still needs the long exponent

At every \(r\mid v\) use \(s=a\bmod r\). Multiplication with multiplicities
gives \((v/\pi)_4=(2/v)\). If \(N\) is prime this forces
\[
 v^{(N-1)/4}\equiv (2/v)\pmod N .
\]
The Euler check rejected all four small composites. For instance the
composite at \(X=21609\) has both ideals principal but
\(7^{(N-1)/4}\equiv198970606\bmod466927273\) instead of 1. Replacing
the Euler residue with the cheap quartic symbol loses this distinction.
The [size bounds](../leading-sparse/proof.md) imply a 332,192,808-bit
exponent \((N-1)/4\) in the prize-size sample, hence 332,192,807
sequential squarings by ordinary binary powering.

Run **check.py** with standard Python 3 to replay **result.json**.
The five controls include direct quartic symbols from the Gaussian factors
of \(\pi\), trial factorization, and full continued-fraction cycles. For the
94 large survivors, the code used only small modular arithmetic at 302 odd
auxiliary primes below 2000. All 14,773 split evaluations agreed, and
13,615 inert evaluations had the predicted nonsquare norm. These cheap
pairings give no extra eliminations. A way to detect an individual bad
factor-local sign without already knowing a factor remains open.
