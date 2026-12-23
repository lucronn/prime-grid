# Predicting an elliptic coordinate one doubling earlier

On the [fixed-sign grid](grid_parallel_pelldiskmiddenserectsign.md),
43 rational seeds cover all **6,508,953** positions. Small Jacobi
symbols predict exactly which of two order-four coordinates a prime
must reach at scalar \(X/4\). All 284 reduced projections and a
4,559-bit prime control agreed. This saves a single doubling against
the [order-two endpoint](grid_parallel_pelldiskmiddenserectsignbatch.md).
The seed now depends on both axes, with a cost to sharing work.

Going backward one further step would give a point of order eight.
Its required square root has Jacobi sign **+1 on every grid entry**,
including all the proven composites. Even at one favorable prime
a ratio of polynomials of degree seven in H with 10,382,586-bit
coefficients cannot give that coordinate. This limits building the
[eighth-root certificate](grid_parallel_pelldiskmiddenserectsigneighth.md)
by reversing the doubling path. The long projection remains open.

[Replay](grid_parallel_pelldiskmiddenserectsignseed.py)

## Rational seeds

Use \(H=B^{D/4},\ Y=H^2,\ X=H^4,\ N=X^2-X+1\) and put
\[
  \omega=X-1,\qquad S=Y+Y^{-1}=2Y-Y^3,\qquad S^2=3\bmod N.
\]
Let \(\epsilon=1\) if \(3\mid H\), and \(-1\) otherwise.
Write \(\chi\) for the Jacobi symbol modulo N. Take coprime a,b
with \(b>0\), and c satisfying
\[
 a^2-ab+b^2=c^2,\qquad \chi(b)=-\epsilon,\qquad
 \chi(a+b)=-1,\qquad \gcd(c,N)=1 .
\]
Put \(t=a/b,\ U=c/b,\ T=t+1,\ d=t^3+1=TU^2\),
\(P=(t,1)\) on \(d y^2=x^3+1\). Then
\(\chi(T)=\chi(d)=\epsilon\). Also
\(\chi(t+\omega)=\chi(b)\), since \(b^2N\equiv c^2\)
modulo \(a-b+bX\), with \(\gcd(a-b+bX,b)=1\).
Here and below reciprocity uses \(N=1\bmod8\).
At a prime N these are the signs in the
[halving argument](grid_parallel_pelldiskmiddenserectsignbatch.md#why-the-endpoint-is-exact).
Thus Frobenius is \(1+\omega X\), and \([X/2]P\) has x-coordinate X.
The sharper claim is
\[
       x([X/4]P)=\omega^2(\delta S-1),\qquad
       \delta=\epsilon\chi(U+T-S).
\]
This endpoint is sufficient on the grid, since doubling yields
the earlier test.

## Determining the sign by a pairing

Assume N prime. Write \(Q=[X/4]P\). Then \(2\omega Q=(-1,0)\).
The two candidate x-coordinates for \(\omega Q\) are \(-1\pm S\)
by the doubling formula. Let L have x-coordinate \(-1+S\).
It is rational since all of \(E[4]\) is rational, and \(2L=(-1,0)\).

Use the model \(v^2=u^3+d^3\) with \(u=dx,\ v=d^2y\).
The tangent at L passes through \((-d,0)\) with slope m satisfying
\(m^2=d(2S-3)\). The normalized function
\[
            f_L=\frac{(v-m(u+d))^2}{u+d}
\]
has divisor \(4[L]-4[O]\). Its reduced Tate pairing value
\(f_L(P)^{(N-1)/4}\) equals one exactly when \(\omega Q=\pm L\).

Indeed choose R with \(4R=P\). The Frobenius difference on R is
\(\omega Q\). In the function definition of the Weil pairing take
\(g^4=f_L\circ[4]\). The pulled-back divisor
\([4]^*([L]-[O])\) is principal since \(4L=O\), and normalizing
the leading coefficient of g at O to \(1/4\) makes g rational
over the base field. Then
\[
   f_L(P)^{(N-1)/4}=g(R+\omega Q)/g(R).
\]
As a character in the translation this is the Weil pairing with
L up to inversion, with kernel \(\langle L\rangle\) by
nondegeneracy. The elements of order four in the kernel are
exactly \(\pm L\).

Set \(V=m/U,\ W=T-S\). Direct substitution gives
\[
  f_L(P)=d^2(U-V)^2,\qquad U^2-V^2=W^2.
\]
Since \((U-V+W)^2=2(U-V)(U+W)\) and \(\chi(2)=1\), the
value is \(\epsilon\chi(U+W)\). The factors are nonzero since
\(V\ne0\) and \(W=0\) would make P itself a point of order four.
This proves the sign formula.

## Computing the signs with small inputs

Reduce \((a+b+c)/b=u/r\) to lowest terms with \(r>0\).
Put \(C=u^2-3r^2,\ J=rY^2-uY+r\). The identity
\[
     r^2N=J(rY^2+uY+r)+CY^2
\]
and \(\chi(Y)=1\) give
\[
       \delta=\epsilon\chi(r)
                    \left(\frac{C}{\operatorname{odd}(|J|)}\right).
\]
Indeed \(U+T-S=-J/(rY)\). For each odd prime dividing J, if
it divides r or Y it divides both, giving N one and C a nonzero
square modulo that prime. Otherwise divide by the unit squares
in the displayed identity and apply reciprocity.

On the grid \(J>0\), and the odd part of J agrees with that of
r modulo eight since Y contains a large power of two.
Hence the last symbol equals
\[
     \left(\frac{C}{\operatorname{odd}(r)}\right)
     \prod_{\substack{p\ {\rm odd}\\v_p(C)\ {\rm odd}}}
                           \left(\frac{rJ}{p}\right).
\]
The signs from reciprocity cancel pairwise, including the factors
from minus one and two. Evaluating each factor only requires
\(Y=(A(sq)^6)^{D/2}\) modulo a small prime.

For the grid enumeration the replay uses triples proportional to
\((j^2-2ij,j^2-i^2,j^2-ij+i^2)\) with \(1\le j\le369\),
\(|i|\le369\). It retains triples of size at most 250,000.
All primes in the three input integers are below the first possible
grid divisor. If \(p-1\mid6D\), then \(X=A^D\bmod p\) whenever
\(p\nmid sq\), and N is one otherwise. This supplies constant
positive symbols and a negative symbol at 257, which never divides
sq. Use these for b. In \(a+b\) allow one additional prime p to
odd exponent and take the first available negative symbol in
increasing p order, keeping a smallest c per twist and p.

| Twist sign | Seeds used | Positive orientation | Negative orientation |
|---|---:|---:|---:|
| −1 | 21 | 2,172,041 | 2,167,624 |
| +1 | 22 | 1,085,268 | 1,084,020 |

The replay compares the two Jacobi expressions to actual projective
multiplication on 15 small primes with even \(2\le H<100\), using
the first 60 reduced triples from the smaller parameter box of
radius 34. It finds 141 positive and 143 negative orientations.
At \(H=(7\cdot2^{15})^{32}\), seed \(3/8\) gives the negative
orientation, and base eleven proves primality independently by
Pocklington. Full-size orientations are conditional predictions.

## The next inverse step

Normalize by \(\omega\). If doubling u gives \(v=-1+\delta S\),
the identity
\[
  x(2P)-e=\frac{((u-e)^2-3e^2)^2}{4(u^3+1)}
           \quad(e^3=-1,\ x(P)=u)
\]
makes \((v+1)(v+\omega)\) a square. Reduction modulo
\(H^8-H^4+1\) gives exactly
\[
       (v+1)(v+\omega)=\frac{3H^6}{H^2+\delta}.
\]
The numerator is a square. Both denominators have Jacobi sign
one since \(N=1\bmod H^2\pm1\).

Over characteristic zero put \(H=\zeta_{24}\). For \(\delta=1\),
a square root of \(H^2+1\) in any cyclotomic field would put
\(\sqrt{H+H^{-1}}\) in another such field by adjoining
\(\sqrt H\). That real number has a nonreal conjugate, as
\(H+H^{-1}\) has a negative conjugate. This contradicts
abelianity, since every subfield of a cyclotomic field is Galois.
For \(\delta=-1\), substitute \(H^7\) for H, using
\(1+H^{14}=1-H^2\) and adjoining i. Thus no cyclotomic expression
can realize the lift by an identity.

For an individual prime grid entry, suppose the desired coordinate
is \(P(H)/Q(H)\) with degree at most seven, integer coefficients of
magnitude at most \(2^k\), and Q invertible at the entry. A possible
additional orientation factor \(\omega\) is allowed. Substitute
\(H=\zeta_{24}\) and homogenize the equation
\[
          u^4-4vu^3-8u-4v=0 .
\]
The resulting algebraic integer is nonzero by the preceding argument.
The homogenization introduces no solution at infinity or a pole of
doubling. Also Q cannot vanish at \(\zeta_{24}\) by degree.
Its absolute norm is divisible by N via specialization back to H.
In each of eight embeddings the absolute value is at most
\(32(8\cdot2^k)^4\), since \(|v|\le1+\sqrt3\).
Hence \(N\le2^{32k+136}\), impossible for \(k\le10,382,586\).
This covers different coefficients at every position, even for a
single successful branch. General modular root computations and
direct constructions bypassing the order-eight step remain open.
