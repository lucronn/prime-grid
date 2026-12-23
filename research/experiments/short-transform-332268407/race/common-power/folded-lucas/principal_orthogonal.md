# Four small divisor-count residues from one quaternion equation

For the [4,798,553 surviving labels](principal_words.md), write
\(m=332192807,\ k=2+3t,\ n=1+k2^m,\ M=2k\). Put
\(Q(a,b,c,d)=a^2+b^2+3c^2+3d^2\) and \(T(b,c,d)=Q(0,b,c,d)\).
Choose one integral pure quaternion z of norm M. The same equation
\[
             Q(x)=N,\qquad xz=yx
\]
with integral x,y gives the four counts below. Count just x with
either a equal to 1 modulo 4 and b even, or c equal to 1 modulo 4
and d even. For every x there is at most one y. Denote this count by
\(D_z(N)\).

**All four comparisons together are equivalent to primality.**

| N | Required residue of \(D_z(N)\) | Modulus |
|---|---:|---:|
| \(n\) | 2 | 4,860,000 |
| \(n^2\) | 3 | 6,480,000 |
| \(n^3\) | 4 | 14,580,000 |
| \(n^4\) | 5 | 77,760,000 |

Alternatively \(D_z(n)\equiv2\bmod 2P\) alone suffices, where P is
the product of all primes below 9511. That modulus has 13,589 bits.
The [earlier two-coefficient test](principal_squaregap.md) avoids
higher powers of n and uses two fixed one-variable theta products.

The [single-norm calculation](principal_onenorm.md) now recovers
all four counts at the original index. On nine small parameter
cases the four separate binary-form sums took 56.8 ms per batch while
ordinary Proth testing averaged 1.03 microseconds per batch. At prize
size just enumerating x at the **first** norm requires at least n
iterations after symmetry reduction. No candidate was removed by this
calculation. [Executable checks](principal_orthogonal.py)

## Why the count is the number of divisors

Take the ring \(O=\mathbf Z[1,i,j,ij]\) with
\(i^2=-1,\ j^2=-3,\ ij=-ji\). Conjugation negates the last three
coordinates, and \(x\bar x=Q(x)\). The four units are \(\pm1,\pm i\).
For odd norm exactly one of the pairs (a,b) and (c,d) has opposite
parities. Left multiplication by i rotates both pairs. The two
residue conditions therefore select one representative per unit orbit.

At every prime \(p\ge5\) this order over \(\mathbf Z_p\) is the matrix
ring of order two. Take
\[
 i=\begin{pmatrix}0&1\\-1&0\end{pmatrix},\qquad
 j=\begin{pmatrix}r&s\\s&-r\end{pmatrix},\qquad r^2+s^2=-3.
\]
The two sets of squares and translates of negatives of squares each
have \((p+1)/2\) elements modulo p, so there is a solution, which is
nonsingular and lifts. The four basis matrices are independent modulo
p. Norm and conjugation become determinant and adjugate.

For \(N\) prime to six, x of norm N determines a subgroup
\(H=\ker x=\operatorname{im}\bar x\) of order N in
\((\mathbf Z/N)^2\), by local Smith form. Equal kernels imply
\(x'\bar x/N\) is integral of norm one. Conversely all left associates
give the same kernel.

Here is an elementary surjectivity argument. A rank-r Euclidean
lattice of Gram determinant G and shortest squared length h satisfies
\[
          G\ge h^r(3/4)^{r(r-1)/2}.
\]
Project off a shortest vector. A nearest lift adds at most \(h/4\)
to the squared length, so the projected minimum is at least \(3h/4\).
Iterate and multiply the squared lengths. The lattice of elements of O
killing a prescribed H modulo N has index \(N^2\), since each matrix
row must annihilate H. All norms are multiples of N, by diagonalizing
H locally. Its Gram determinant is \(9N^4\). The bound gives a nonzero
vector with norm below \(3N\). If its norm is \(2N\), reduction modulo
four forces a,b to have the same parity and c,d to have the same parity.
Then \((1-i)x/2\) is integral of norm N and still kills H, since N is odd.
This proves the correspondence and also gives \(4\sigma(N)\) elements
of norm N by counting index-N sublattices in two dimensions.

Now \(y=xz\bar x/N\) is integral exactly when \(zH\subset H\).
For each \(p^e\parallel N,\ N=n^j\), the eigenvalues of z are the two
distinct square roots of \(-M\) modulo \(p^e\). Indeed
\((M2^{(m-1)/2})^2\equiv-M\bmod n\), and the roots lift uniquely.
The two projections onto the eigenlines are polynomials in z.
An invariant subgroup of order \(p^e\) is the direct sum of
subgroups of orders \(p^a,p^{e-a}\) on those lines. There are
\(e+1\) choices. Multiplication over the primes proves
\[
                   D_z(n^j)=\tau(n^j).
\]
This also describes the rank of the [multiplication diffusion
matrix](proth_cm58wrapkernel.md) at the same integer.

## Choosing z and reducing dimension

Since \(M=1\bmod3\), T represents M. For a proof, over the 3-adic
integers take the square root of M. At odd primes other than three,
the nonsingular ternary form represents all residues with a nonzero
vector and lifts. For residue zero take the last coordinate one and
use that the binary form in the first two coordinates represents
every field element by intersection of translated square sets.
At two, the triples
\[
 (1,1,2),(1,0,0),(2,1,1),(0,1,0),
 (1,1,0),(1,2,0),(0,1,1),(1,1,1)
\]
give the eight residues in order. Adjusting an odd coordinate lifts
the solution, by the square criterion for odd 2-adic units.

By Hasse–Minkowski there is a rational vector of norm M. It lies
in an integral lattice locally equivalent to T everywhere. Indeed
at its finitely many denominator primes move the local lattice by
a rational-local isometry taking a local integral solution to the
given vector, then intersect the local lattices in the rational space.
Such a lattice has determinant nine. The projection bound above
gives minimum below three. The minimum cannot be two by reduction
modulo three. Split off the resulting unit vector. Rank one modulo
three forces the complementary Gram matrix to be divisible by three.
Dividing it by three gives a positive integral unimodular binary
lattice, which has a unit vector by the same bound. Thus the original
lattice is T.

The replay simply tries b and solves \(c^2+d^2=(M-b^2)/3\).
At k equal to 29 and 201326591 it found z equal to
\((0,2,-3,3)\) and \((0,4,-11561,749)\). These are small input
parameters. The large counts remain unknown.

For a fixed y of norm M and trace zero the solution space of
\(xz=yx\) is two-dimensional over the rationals, since right
multiplication by the centralizer of z generates it from any
nonzero solution. Thus one can use binary forms. An independent
way to obtain the same counts uses **all** proper primitive reduced
forms of discriminant \(-4M\). The sum of their representation
counts at \(n^j\) equals \(2\tau(n^j)\). Indeed every prime dividing
n splits in \(\mathbf Z[\sqrt{-M}]\) and avoids the conductor.
Each integral ideal of the given norm is invertible and contributes
two generators when paired with the representative of the inverse
ideal class, because \(M\ge4\) and the units are \(\pm1\). This
includes imprimitive representations. The replay uses
\((ax+ty)^2+My^2=aN\) for each form \([a,2t,b]\) with \(ab-t^2=M\).
Even for the principal form at \(n^4\) the direct loop runs through
\(\lfloor n^2/\sqrt M\rfloor+1\) nonnegative ordinates.

## Why those precisions suffice

Write \(n=\prod q_i^{e_i}\). On the sieved list \(\Omega=\sum e_i\)
is at most 9,770,377 because every prime factor exceeds \(2^{34}\).
For the four small residues define \(P_0(x)=\prod_i(1+e_i x)\).
Its value at j is the desired divisor count. All moduli are divisible
by 900. For \(\ell=2,3,5\), a passing input has all exponents 0 or
1 modulo \(\ell\), since any other value would give a forbidden root
at \(1\le j<\ell-1\). Exactly one is 1 by the valuation of
\(P_0(\ell-1)\). The [falling-factorial argument](proth_eta_pair_moduli.md)
now makes every derivative contribution above degree four vanish
modulo \(L=24\cdot30^4=19440000\). Interpolation gives
\[
 \Omega \equiv
 (-25+48P_0(1)-36P_0(2)+16P_0(3)-3P_0(4))/12 \pmod L.
\]
For each numerator weight c use modulus \(12L/\gcd(12L,c)\)
before the exact division. This gives precisely the four moduli
in the table. Passing forces \(\Omega=1\bmod L\), hence \(\Omega=1\).

For the single comparison let \(U=\tau(n)/2\). If \(U=1\bmod P\),
then U is odd and exactly one exponent is \(4a+1\), the others even.
Thus \(U=(2a+1)\prod_{i\ne *}(e_i+1)\). The sum of the factors minus
one each is at most \(\Omega-1\), and every nonunit factor is at least
9511 by coprimality. Since \(\log x/(x-1)\) decreases,
\[
 U\le9511^{\lceil(\Omega-1)/9510\rceil}
 \le9511^{1028}<P .
\]
The last inequality is checked with integers. This forces U to equal
one. The same argument on the [quadratic pool](proth_cm58wrapkernel.md)
uses the cutoff \(2^{29}\), \(b=10337\), and
\(10337^{1109}<\prod_{p<10337}p\). There the
[fixed binary product](proth_diffusion_fareypool.md) has coefficient
\(2\tau(n)\), giving a 14,799-bit modulus including the factor four.

## Independent orthogonal count

Let \(R(A)\) count pure vectors of norm A. Count pairs with
\(Q(x)=n,\ Q(y)=Mn,\ \langle x,y\rangle_Q=0\), without unit reduction.
Their number is
\[
 C(n,M)=4\sum_{d\mid n}d R(M(n/d)^2)=4n R(M)\tau(n).
\]
For the first equality fix \(c=\bar x y\), pure of norm \(Mn^2\).
Integrality of \(y=xc/n\) says \(\operatorname{im}c\subset\ker x\)
modulo n. At \(p^e\parallel n\), put \(t=\min(e,v_p(\text{content of }c))\).
The image is cyclic generated in a suitable basis by \(p^t(1,0)\).
Index-\(p^e\) lattices containing it have triangular bases
\((p^a,0),(b,p^{e-a})\) for \(0\le a\le t,\ 0\le b<p^a\).
Thus c has \(4\sigma(\gcd(n,\text{content of }c))\) preimages.
Summing gives the formula.

For the second equality, at \(p\ge5\) use
\[
 R(p^2A)=(p+1-({-A}/p))R(A)-pR(A/p^2)
\]
with the Legendre symbol and zero at a nonintegral argument.
Count \(\bar x z x\) for pure z of norm A and one x of norm p
per kernel line. Given w of norm \(p^2 A\), the inverse is
\(xw\bar x/p^2\). In a local basis with \(x=\operatorname{diag}(p,1)\)
up to invertible matrices, integrality requires the top left entry of
w divisible by p and the bottom left by \(p^2\). For w nonzero
modulo p its nilpotent reduction determines the unique kernel line.
In this basis the top right is a unit and the determinant supplies
the second factor p in the bottom left entry. For \(w=pw'\) the
line must be invariant under \(w'\bmod p\), giving \(1+({-A}/p)\)
choices unless \(p\mid w'\), when there are \(p+1\). Counting gives
the recurrence. Splitting at each prime of n now gives
\(R(Mu^2)=uR(M)\) for \(u\mid n\) by induction on prime powers.

Without choosing z the pair-count residues can be taken modulo
\(4R(M)\) times the respective moduli in the table because n is
coprime to each of those moduli. The code bounds \(R(M)\) by
7,705,728. There are at most 26,756 signed first coordinates prime
to three. The two-square theorem gives at most \(4\cdot72\)
representations per remainder. The exponent search bounds the
product of exponent-plus-one at primes 1 modulo four by assigning
the largest exponents first to the smallest such primes. This gives
at most 52 bits per pair-count residue.

## Replay

The checks covered 46,168,928 literal scalar products in 13 examples,
22,674 ternary recurrences, 83 fixed binary counts, 214 exponent
vectors including the 515-bit collision from the earlier work, and
36 binary coefficients at nine parameter cases. These include
two parameterizations of 257. The four comparisons agreed with
FLINT and base-three Proth on six prime cases and three composite cases.
All controls used small indices or known exponent vectors.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B principal_orthogonal.py
~~~
