# Jacobi signs before the two-digit target

The [target](grid_affine_word_orientation.md) is a prescribed rotation
\(H^j\). Consider checking the signs of differences from *all* rotations
several squarings earlier. In the local prime model below, **all \(m\)
nonzero signs at one checkpoint are free for
\(\ell<h<K-\ell\)**, with \(\ell=\log_2 m\), even given the terminal
signs. On the [sieved grid](grid_affine_word_bands.md) this puts the
transition at 7 to 25 squarings. The zero signs admit a separate exact
test. It rejected 0 of 159 trial-division survivors in reduced controls.

The model preserves the modular shift relation, powers of three and
orientation at a prime. It allows the odd row part to grow beyond the
grid's size bound. A shortcut using the small row parts, the integer
identity of a candidate with a prime, or correlations across rows remains
open. The theorem concerns deterministic rejection from the indicated
signs. It gives no probability estimate for the finite grid.

## A single test for any zero

Write \(D=2^{24}\), \(s=16k\), \(b=2^e u\) with u odd,
\(K=eD+s\), \(n=1+2^K u^D\). Use
\[
 d=\gcd(D,s),\quad B=D/(2d),\quad w=s/d,\quad m=4d=2^\ell,
 \qquad t=b^B2^{(w-1)/2},\quad R=2t^2,
 \qquad H=t(R^{d/4}-R^{3d/4}).
\]
Here w is odd, \(H^2=R\) and \(H^{m/2}=-1\) modulo n. With the
odd j of the target criterion define
\[
 X_h=3^{(n-1)/(m2^h)}\bmod n,\qquad
 z(h,a)=\left(\frac{X_h-H^a}{n}\right),\qquad a\bmod m .
\]
At primes \(X_0=H^j\). At every label, including composites, the
Jacobi signs obey
\[
 z(h,a)z(h,a+m/2)=z(h-1,2a)
\]
by difference of squares. For any \(\ell<h_0\le L\le K-\ell\),
\[
 \exists h\in[h_0,L],\,a\quad z(h,a)=0
 \quad\Longleftrightarrow\quad
 \gcd(X_{h_0-\ell}-1,n)>1 .
\]
Indeed, \(X_h^m=X_{h-\ell}\), and repeated squaring carries a value
of 1 at a prime divisor forward to \(X_{h_0-\ell}\). Conversely, at
any prime divisor witnessing the gcd, the m powers of H exhaust the
m distinct roots of unity, so one matches \(X_{h_0}\). A prime label
has \(X_0\) of order m and cannot give a zero. Taking \(h_0=\ell+1\)
checks the entire earlier interval with \(X_1\), one square from the
target.

## What a local prime fixes

Fix the shift parameters, a compatible residue of b modulo 3, and an odd
residue \(u_0\bmod M\) where \(M=m2^L=2^A\). Assume \(L\ge2\) and
\(K\ge\max(A+1,\ell+\log_2 B)\). Use primes p satisfying

* \(p\equiv1+2^K u_0^D\bmod 2^{K+A}\),
* three is a quadratic nonresidue and two is a \(2B\)-th power modulo p,
* \(X_h=3^{(p-1)/(m2^h)}\bmod p\) and \(H=X_0^{j^{-1}\bmod m}\).

Use Legendre signs at p. Actual prime labels satisfy these conditions
with \(u_0=u\bmod M\). To see the power condition, let
\(S=H^{d/2}+H^{-d/2}\). Then \(S^2=2\) and \(H=tS=b^B S^w\).
H has a B-th root by the bound on K. Since w is odd, S has one too.

Conversely, for every such p choose b modulo p solving \(b^B=H/S^w\).
Both square roots of 2 have B-th roots since \(-1\) is a B-th power.
Then \(t=H/S,\ R=H^2\), and the original expression for H holds.
Also \(p\mid 1+2^s b^D\). Put \(v=(p-1)/2^K\). Quadratic reciprocity
gives \(p=5\bmod12\), so v is coprime to six. By CRT choose \(u=vq\)
with \(u=u_0\bmod M\) and \(b=2^e u\) having the required residues
modulo p and 3. Consequently
\[
 (n-1)/(p-1)=u^D/v\equiv1\bmod M .
\]
All original checkpoint exponents agree with the local exponents modulo
\(p-1\). This construction evaluates signs at p. The Jacobi signs of a
larger composite n can involve other primes.

## Which signs are possible

Let \(Y=X_L\), a primitive M-th root, and set
\[
 G=\{r\bmod M:r=1\bmod4\},\qquad
 \epsilon_r=\left(\frac{1-Y^r}{p}\right).
\]
Every assignment of these signs occurs for infinitely many local primes,
subject only to \(\prod_{r\in G}\epsilon_r=1\) when \(B>1\). A proof
follows below. For \(h\ge2\) each observation multiplies signs in one
residue class,
\[
 z(h,a)=
 \prod_{\substack{r\in G\\r=1-2^h j^{-1}a\bmod m2^h}}\epsilon_r .
\]
Indeed the product of \(1-Y^r\) over all those lifts equals
\(1-X_h^{1-2^h j^{-1}a}\), and powers of \(X_h\) and \(-1\) are
squares at p. The terminal signs \(\chi_p(1-X_0^r)\) for
\(r=1\bmod4\) modulo m are the products in classes modulo m.
These determine the signs of all nonzero differences of powers of H.
Negating an odd exponent leaves its sign unchanged. Even exponents
reduce to odd ones by splitting \(1-x^2=(1-x)(1+x)\) repeatedly.

* For \(2\le h\le\ell\), a single checkpoint reads \(2^h\) pieces
  of each of \(m/2^h\) terminal classes. Within each class the sole
  constraint is its product. With fewer than \(2^h\) distinct offsets
  the observed nonzero signs may be arbitrary. A whole class multiplies
  to \(z(0,2^h a)\), an identity also valid at composites.
* For \(h_0>\ell\), all m classes at \(h_0\) lie inside \(1\bmod 2m\).
  The terminal class \(1\bmod m\) still has unused signs to satisfy
  its product. Thus all m observations are free. Each subsequent level
  splits exactly the m/2 even-offset classes of the previous level in
  two, leaving one free choice per pair. Conditioned on the terminal
  signs, the interval has \(m+(L-h_0)m/2\) free bits. The pair
  equations already hold at composites.

## Realization of the signs

Take compatible complex roots of unity \(\zeta_a=\exp(2\pi i/a)\),
\(\zeta=\zeta_M\), and fields \(F=\mathbf Q(\zeta_{2^K})\),
\(C=\mathbf Q(\zeta_{2^{K+A}})\). The elements \(1-\zeta^r\),
\(r\in G\), have independent square classes over C. In fact the space
of binary relations is invariant under the regular action of the
2-group G, by lifting cyclotomic automorphisms. A nonzero invariant
subspace has a nonzero fixed vector by orbit counting. The sole
possibility is the all-ones vector. But
\[
 \prod_{r\in G}(1-\zeta^r)=1-i=\zeta_8^{-1}\sqrt2
\]
has no square root in C. Such a root would put \(2^{1/4}\) in an
abelian extension of the rationals, whereas \(\mathbf Q(2^{1/4})\)
is non-Galois.

Let E adjoin the square roots of these elements to F, and let
\(T=F(2^{1/(2B)})\). By square-class independence E has degree
\(2^{|G|}\) over F, with the same degree after extending scalars to C.
T has cyclic degree B over F and the same degree over C. Indeed the
automorphisms multiply the radical by B-th roots of unity, and a smaller
group for \(B>1\) would fix its \(B/2\)-th power \(2^{1/4}\).
For \(B>1\) the intersection of the elementary abelian and cyclic
extensions is exactly quadratic, generated by
\(\sqrt{1-i}=\zeta_{16}^{-1}2^{1/4}\). This holds over either base.
For \(B=1\) the cyclic extension is trivial. Hence ET is disjoint
from C over F by the degree formula.

Prescribe the cyclotomic automorphism of C with exponent
\(1+2^K u_0^D\), fix T, and act by the desired signs on the square
roots in E. The product constraint for \(B>1\) ensures agreement on
the intersection. Lastly adjoin \(3^{1/M}\), sending it to
\(\zeta\,3^{1/M}\). This is possible by Eisenstein at a prime over
3 since the previous fields are unramified away from 2. The composite
is Galois over the rationals. Conjugating the sign radicals only
permutes their radicands up to roots of unity whose square roots lie
in F, and all conjugates of the other radicals are present.

Chebotarev gives positive prime density for the conjugacy class. Choose
a prime above each p realizing the specified element. Reduction of its
action on \(3^{1/M}\) gives \(3^{(p-1)/M}=\zeta\bmod p\) in the
residue field. Thus three is a nonresidue. The fixed radical in T
gives the required root of two, and the Frobenius signs in E give
exactly the prescribed Legendre signs.

One may also take u squarefree in the lift. For any finite set of
primes \(r\ge5\), excluding \(p=1\bmod r^2\) multiplies the positive
density by \(\prod_r(1-1/(r(r-1)))\). The new cyclotomic fields are
disjoint from the previous field by disjoint finite ramification, since
the rationals have no nontrivial extension unramified at all finite
primes. The infinite product stays positive. For \(p\le x\), the
Brun–Titchmarsh bound summed over \(R<r\le x^{1/3}\) costs
\(O(x/(R\log x))\), and the larger squares cost \(O(x^{2/3})\)
by counting integers. Taking R large leaves infinitely many squarefree
v. Choose q prime outside the divisors of v in its invertible CRT
class by Dirichlet's theorem.

## Reduced controls

The [replay](grid_affine_word_characters.py) uses \(d=32,\ m=128\),
\(K=160,\ L=9\) with 320 local primes for each B. Each p has an exact
base-three Proth certificate. The code constructs b, verifies the shift
and exponent identities, and reads 32 terminal signs plus 128 at each
of levels 8 and 9. The affine ranks over the binary field are 224 at
\(B=1\) and 223 at \(B=2\), the two predicted maxima. Rank tests
check the linear constraints. The field argument supplies full sign
realization.

An independent run on 522 distinct integer labels uses sizes 32 and
64, shifts in multiples of eight through half the size, and squarefree
odd parts from 5 through 63 coprime to three with \(u<2^e\),
\(3\le e\le9\). Eleven labels pass the exact Proth criterion. The
two-level checks starting at \(K-\ell-2\) and \(\ell+1\) found
108 and 152 labels with zeros respectively. Both agreed with the
single test in every case. After trial division through \(2^{16}\),
159 labels remained and neither check rejected any of them.
