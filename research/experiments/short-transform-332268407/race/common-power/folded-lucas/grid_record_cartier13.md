# How many odd-square rows survive binary decimation?

On the [shifted midpoint grid](grid_record_neighbor.md) put
\[
 p=110564921,\quad s=111062969,\quad P=2^p-1,\quad
 N=2^sP^2a^2-1.
\]
The binary series \(F(q)=\Delta(q)\Delta(q^{13})\bmod2\) gives
the parity \(\tau(N)/2\bmod2\) at index \(2N\) when
\((13/N)=-1\). This retains primes and some composites of the
form prime times a square. [Divisor criterion](grid_record_fold.md) ·
[Replay](grid_record_cartier13.py)

Reading the known \(s+1\) low bits of \(2N\) by splitting the two
unary series produces **\(2^{111062967}\)** matched rows. For the
whole resulting series, even arbitrary rational linear combinations
of the rows on each side still need that many pairwise products.
A separate finite rank bound applies when keeping the two indices
separate. Neither bound estimates the cost of extracting just one
coefficient by another method.

## The binary coefficient

Jacobi's triple product and Frobenius give
\[
 \Delta(q)=q\prod_{i\ge1}(1-q^i)^{24}
   \equiv\sum_{x>0\ {\rm odd}} q^{x^2}\pmod2.
\]
Hence \(F\) counts positive odd pairs \(x^2+13y^2=2N\) modulo two.
Here \(N=3\bmod4\), so any representation of \(2N\) has both
coordinates odd.

In \(K=\mathbf Q(\sqrt{-13})\) the ring of integers is
\(\mathcal O=\mathbf Z[\sqrt{-13}]\), of discriminant \(-52\).
There are two ideal classes. The Minkowski bound
\(2\sqrt{52}/\pi<5\) suffices since three is inert, two ramifies
as \(\mathfrak p_2^2\), and \(\mathfrak p_2\) is nonprincipal
because two is not represented. The units are \(\pm1\).
If an inert prime occurs in \(N\) to odd exponent, no representation
exists. There are then at least two such primes because
\((-13/N)=1\), so \(4\mid\tau(N)\).

Otherwise every ideal of norm \(N\) is nonprincipal since a norm
of an element cannot be three modulo four. Multiplication by
\(\mathfrak p_2\) makes each principal of norm \(2N\).
Every split prime of exponent \(e\) gives \(e+1\) choices, all other
factors one choice. The inert factors have odd divisor counts and
\(13\nmid N\). Pairing conjugates gives exactly half the number of
ideals as positive representations. The two parities agree.

## The unary rows and a finite minor

For \(L=2^k,\ k\ge3\), set \(M=L/8\). Define the sections
\[
 U_r(q)=\sum_{\substack{x>0\ {\rm odd}\\x^2=r\bmod L}}
                  q^{\lfloor x^2/L\rfloor},\qquad
 V_v(q)=\sum_{\substack{y>0\ {\rm odd}\\13y^2=v\bmod L}}
                  q^{\lfloor 13y^2/L\rfloor}.
\]
Use \(0\le r,v<L\). There are \(M\) compatible choices of each,
\(r=1\bmod8,\ v=5\bmod8\). These are exactly the attainable
classes since every integer one modulo eight is a square modulo
every power of two.

The branch needed at \(k=s+1\) has residue \(L-2\).
There is no carry from the low residues, so
\[
 \boxed{\displaystyle
 \sum_{i\ge0}[q^{Li+L-2}]F(q)\,z^i
        =\sum_{r=1\bmod8}U_r(z)V_{L-2-r}(z).}                 \tag{1}
\]
The final index is \(i=P^2a^2-1\).

If we keep the two indices of these products separate, the matrix
\(\sum_r [q^i]U_r\,[q^j]V_{L-2-r}\) has rank \(M\).
Every compatible \(r\) occurs at exactly one odd
\(L/4<x<L/2\). Indeed the four roots of an odd square modulo \(L\)
are related by negation and addition of \(L/2\).
At \(i=\lfloor x^2/L\rfloor\) the only odd square in that block is
\(x^2\), since both gaps to adjacent odd squares are at least \(L\).
The same holds for \(13y^2\) in its corresponding block.
These columns on each side exhibit a permutation minor, entirely
within \(i+j<14L/4\). This is below the record index even at
\(a=1\). Keeping the entire bivariate truncation therefore needs
at least \(M\) separable summands. This argument alone does not
control the cancellations on an antidiagonal.

## Even the univariate products are independent

All **\(M^2\)** products \(U_r(q)V_v(q)\) are linearly independent
over \(\mathbf F_2(q)\), even modulo rational functions.
The same assertion holds for the union of these products at all
depths \(k\ge3\). The proof isolates one product at a time using
primes in ray classes.

Clear denominators in a finite putative relation. At sufficiently
large \(n\) the coefficient relation is a sum of terms of the form
\[
                [q^{n+j}]U_r(q)V_v(q).
\]
This term counts representations with the specified low residues
of the integer \(2Q(n)\), where
\[
                      Q(n)=2^{k-1}(n+j)+(r+v)/2.              \tag{2}
\]
For two distinct affine forms in (2) the determinant of slope and
intercept is nonzero. Indeed the intercept is odd, so proportional
forms must have the same depth \(k\), then must be identical.

Fix one target term. For each distinct competing affine form
choose a different odd inert prime \(\ell\) avoiding all the
nonzero determinants. Such primes exist by Dirichlet's theorem.
Require the competing value to equal \(\ell\bmod\ell^2\).
This fixes \(n\bmod\ell^2\) and makes the target form a unit
there. Every competing form then fails the norm condition.

It remains to realize the target as a rational prime with exactly
the required coordinate classes. Choose an element
\(\alpha=x+y\sqrt{-13}\) with the two required square residues
modulo \(L\). Its norm has two-adic valuation one. At each chosen
inert \(\ell\) prescribe its norm modulo \(\ell^2\) to equal twice
the target value forced above. Every unit is possible because
the norm of the finite field extension is onto and a nonzero
coordinate permits lifting the norm one digit. Combine these
coordinate choices by the Chinese remainder theorem.

Put \(\mathfrak a=(\alpha)/\mathfrak p_2\).
This is an integral ideal coprime to the ray modulus
\(L\prod\ell^2\). By the prime ideal theorem in ray classes
there are arbitrarily large degree-one prime ideals
\(\mathfrak q\) in the class of \(\mathfrak a\).
Indeed the class has positive prime density and higher residue
degrees contribute zero density. Write
\(\mathfrak q=\mathfrak a(\gamma)\) with \(\gamma=1\)
locally modulo the ray modulus. Then \(\alpha'=\alpha\gamma\)
is integral, has the same coordinate residues as \(\alpha\),
and has norm \(2Q\) for a rational prime \(Q\).

The congruences make \(Q\) the target value in (2) at a large
integer \(n\) satisfying all the inert-prime conditions.
The only possible ideals of norm \(2Q\) are
\(\mathfrak p_2\mathfrak q\) and its conjugate. Their generators
are unique up to sign. Hence exactly one positive pair occurs,
isolating the desired term even among terms with identical
affine form. For that fixed form the two residues determine the
shift \(j\) as well. This proves independence.

In particular, a product of a rational linear combination of
\(U_r\)'s with one of \(V_v\)'s contributes a rank-one coefficient
matrix on these products. Independence makes this matrix expansion
unique, even after adding any rational function. The matrix in (1)
is a permutation matrix of rank \(M\), proving the claimed lower
bound on this type of product decomposition.

The \(2^{k-3}\) nonzero binary sections of \(F\) at depth \(k\)
are independent as well. Each residue six modulo eight uses a
disjoint nonempty set of products, with a factor of \(q\) when
there is a carry. The growing ranks exclude a fixed finite
collection of states for general binary section extraction.

## Retaining the shifted multiplier and character

One can also restrict the \(M\) matched products of (1) to indices
\[
             i=P^2(26n+m_0)-1
\]
where \(m_0\) is odd and \(Q=2^sP^2m_0-1\) is a nonsquare modulo
13. The resulting series in \(n\) are again independent over
\(\mathbf F_2(q)\). The same proof uses target primes
\(Q(n)=2^sP^2(26(n+j)+m_0)-1\). Avoid primes dividing the
slope when choosing the auxiliary inert primes.

For the target ray take the extra congruences on the norm modulo
twice this slope, \(2L\cdot13P^2\). At two one chooses \(y\)
in the desired class, then lifts \(x^2\) to
\(2Q(0)-13y^2\bmod 2L\), which is one modulo eight and has
the required residue modulo \(L\). At 13 the target \(2Q(0)\)
is a square since two and \(Q(0)\) are nonsquares. At primes
dividing \(P\), which is coprime to 26, the target norm is a unit.
For split primes the local norm is a product of two coordinates,
and for inert primes use the same lifting as above. This proves
the extra congruences are compatible.

The restriction retains the multiplier and a fixed character
class from the grid. The proof still varies \(26n+m_0\) in
a progression. It does not prescribe that value to be a square
or place the witness in the finite viewer list.

## Checks

The binary replay considered all products and three consecutive
shifts of each. It used the following numbers of initial coefficients.

| \(L\) | Products | Columns | Binary rank with three shifts |
|---:|---:|---:|---:|
| 32 | 16 | 64 | 48 |
| 64 | 64 | 256 | 192 |
| 128 | 256 | 1,024 | 768 |
| 256 | 1,024 | 4,096 | 3,072 |

The separate permutation-minor checks ran through \(L=65,536\).
On the scaled progression \(N=32\cdot7^2(26n+1)-1\), direct
enumeration and divisor counts agreed in the first 408 columns.
For each of eight matched rows and each of three offsets the
replay found a prime isolating that term, with the two competing
offsets blocked by inert primes.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_record_cartier13.py
~~~
