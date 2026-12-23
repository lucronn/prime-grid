# Decoding an individual palindrome from one modular root

Use the [palindrome family](../palindrome/proof.md) with \(h\ge2\).
For one admissible signed index \(X\), put
\[
 U=2^{h+2},\qquad N=2^{2h+3}-X^2,\qquad
 T=-X/2^{h+1}\pmod N.
\]
We have \(T^2=2\bmod N\) and \(2+T\) is a unit, since
\((2+T)(2-T)=2\). For every positive \(g\) with \(g^2\mid N\),
write \(m=N/g^2\). The following sets are in bijection.

* Half-words with index \(X\) for which the last three coordinates
  of the full palindrome have gcd exactly \(g\).
* Roots \(\ell^2=-2-T\bmod m\) up to overall sign.

One direction takes gcds and a modular inverse. The other uses
a single **four-dimensional** lattice of determinant 128 in its
integral Gram metric, independent of \(h\). Given a root, exact
LLL with parameter \(19/20\) recovers the word. Unknown factors
of \(N\) can be left unfactored throughout this conversion.

The test \(g>1\) extracts a guaranteed square divisor. Two different
words in the same \((X,g)\) class give a proper factor of \(m\).
In the primitive class \(g=1\), one root is necessary for a prime
candidate. A prime has one sign pair of roots. A composite with
all its primes split can also supply roots. The cost of finding
a root for an independently selected index and proving uniqueness
is outside this decoder.

## Reversal preserves a gcd

Use \(Q=\operatorname{diag}(1,1,2,4)\), \(v_0=(1,1,1,1)^\top\),
and the matrices \(A_s,R\) in the palindrome proof.
For a word of length \(j\), let \(A\) be its product and \(A^*\)
the reversed product. Then
\[
 A^\top QA=2^j Q,\qquad A^*=R^{-1}A^\top R,\qquad
 Rv_0=8e_1,\qquad Re_1=Qv_0 .
\]
If \(Av_0\equiv a e_1\bmod g\) with \(g\) odd, \(a\) is a unit
by the norm identity. Thus \(A^\top e_1\equiv 2^j Qv_0/a\),
so \(A^*v_0\) too is a multiple of \(e_1\bmod g\). Reversing twice
gives the converse. Since all coordinates are odd, the entire
gcd of the last three coordinates is preserved. Hence cancellation
of the unrestricted words under reversal also holds with the
extra gcd test.

For a half-word \(A\) take \(v=Av_0=(a,b,c,d)^\top\),
\(C=(a-b)/2,\ D=((a+b)/2-c)/2\).
The full palindrome \(A^*v=A^*A v_0\) has first coordinate
\(X\). Its remaining
coordinates have gcd \(g\) with \(g^2\mid N\) by the norm identity.
For every odd \(q\mid N\),
\[
 A^*v\equiv X e_1\bmod q
 \quad\Longleftrightarrow\quad
 Rv\equiv (X/2^h) Qv=-2T Qv\bmod q .
\]
This uses the inverse of \(A^\top\) modulo \(q\).
Expanding the four entries, the conditions are precisely
\(C+Td\equiv c+TD\equiv0\bmod q\). The last two entries give
these equations directly, and substitution gives the first two.
Therefore we can work with just the half-word and compute
\[
 a_0=C+Td,\quad b_0=c+TD,\qquad
 \boxed{\displaystyle g=\gcd(N,a_0,b_0),\qquad
 \ell=-\frac{a_0/g}{b_0/g}\bmod m .} \tag{1}
\]
Indeed the norm equation for the half-word reduces modulo \(N\)
to \(a_0^2+(2+T)b_0^2=0\). After division by \(g^2\), any prime
of \(m\) dividing \(b_0/g\) would also divide \(a_0/g\),
contradicting the gcd. This proves (1) and the root equation.

## The lattice for the inverse map

Set \(t=\sqrt2\), \(K=\mathbf Q(t)\), \(L=K(\lambda)\) with
\(\lambda^2=-2-t\) and \(\beta=U+tX\). As in the palindrome
proof, \(\mathcal O_L=\mathbf Z[t]+\lambda\mathbf Z[t]\) has
class number one. For \(\alpha=C+td+\lambda(c+tD)\) write
\[
 N_{L/K}(\alpha)=Q_0+tY,\qquad
 Q_0=C^2+2d^2+2(c+D)^2+2D^2,\quad
 Y=2Cd+c^2+2D^2+4cD .
\]
Take the lattice of integral vectors \((C,d,c,D)\) satisfying
\[
 C\equiv0\bmod2,\qquad b_0\equiv0\bmod g,\qquad
 a_0+\ell b_0\equiv0\bmod N/g. \tag{2}
\]
Changing the representative of \(\ell\bmod m\) preserves (2).
The lattice index is \(2N\), by choosing \(d,D\) freely,
then \(c\) in a class modulo \(g\), and \(C\) in a class
modulo \(2N/g\).

For \(b\mid N\) let \(I_b=\ker(\mathcal O_K\to\mathbf Z/b)\)
under \(t\mapsto T\), of norm \(b\). Let \(J_\ell\) be the
kernel of \(\mathcal O_L\to\mathbf Z/m\) sending \(t\mapsto T\),
\(\lambda\mapsto\ell\). It has norm \(m\). The lattice is the ideal
\[
 \mathfrak a=(\lambda) I_g\mathcal O_L\, J_\ell .
\]
Indeed this product satisfies (2) by multiplication, using
\(t=T\bmod N\) for evaluations in \(\mathcal O_K\).
The factor \((\lambda)\) forces even \(C\) since \(t\) vanishes
in \(\mathcal O_L/(\lambda)=\mathbf F_2\).
The product has norm \(2g^2 m=2N\), proving equality by the index.

Each vector of the lattice has \(Q_0+tY\) divisible by \(\beta\)
in \(\mathcal O_K\). The reduction modulo \(N\) at \(t=T\)
is zero by squaring \(a_0/g\equiv-\ell b_0/g\bmod m\).
Also \(Q_0\) is even. The two corresponding ideals \(I_N,(t)\)
are coprime and their product equals \((\beta)\) since
\(U+TX\equiv0\bmod N\) and \(N_{K/\mathbf Q}(\beta)=2N\).
Take a generator \(\alpha_0\) of \(\mathfrak a\).
The quotient \(N_{L/K}(\alpha_0)/\beta\) is a totally positive
unit. Rescaling by a unit of \(\mathcal O_K\) gives relative norm
exactly \(\beta\), since all totally positive units are squares.
There are only two such generators, differing by sign.

This generator has gcd exactly \(g\). If an additional prime
\(q\) divided both \(a_0/g,b_0/g\) and \(m\), then
\((\alpha_0)\subset I_{gq}\mathcal O_L\).
Now \(I_{gq}=I_g I_q\) by evaluation and norms.
Cancel \(I_g\) to obtain \((\lambda) J_\ell\subset I_q\mathcal O_L\),
which is impossible since \(\lambda(\lambda-\ell)\) is in the
left side and its constant coefficient at \(t=T\) is the unit
\(-2-T\bmod q\). If the actual gcd were larger than \(g\),
its square would divide \(N\), so such a prime would exist.

Conjugation takes \(\ell\) to \(-\ell\). Overall sign and
conjugation select the required residues of \(d,c\bmod4\).
The [inverse word rule](../palindrome/proof.md) then recovers
exactly one word for this root pair, proving the bijection.

## Constant Gram determinant and exact LLL

Use the positive definite quadratic metric
\[
 G(\alpha)=\operatorname{Tr}_{K/\mathbf Q}
           \bigl(N_{L/K}(\alpha)/\beta\bigr)
          =(U Q_0-2X Y)/N .
\]
It is evaluated using only \(X,N,h\), without the unknown generator.
Writing any lattice element as \(\alpha=\alpha_0\eta\) identifies
\(G\) with \(\operatorname{Tr}_{K/\mathbf Q}N_{L/K}(\eta)=2Q_0(\eta)\).
The change of integer coordinates from \(c,D\) to \(c+D,D\)
is unimodular, giving Gram diagonal \(2,4,4,4\) and determinant
128. The unique shortest pair is \(\pm\alpha_0\).

There is also a formulation with no root supplied. On the full
integer lattice with \(C\) even, the single equation \(G=2\)
already specifies all representatives over \(X\) before imposing
the usual sign choices. Indeed it gives
\[
 (U/2)(Q_0-U)=X(Y-X).
\]
Since \(X\) is odd, \(Q_0-U=kX,\ Y-X=kU/2\) for an integer \(k\).
The quotient \((Q_0+tY)/\beta=1+k/t\) is positive at both real
embeddings. Hence \(|k|<\sqrt2\), and \(C\) even implies \(k\)
even. Thus \(k=0\). The unrestricted problem asks for a prescribed
quadratic value. Conditions (2) place the desired vector at the
minimum on a much smaller lattice.

In this lattice, size-reduced LLL with Lovasz parameter \(19/20\)
returns a shortest vector first. In rank \(n\) the squared length
of its first vector is at most
\[
 (7/10)^{-(n-1)/2}\det(G)^{1/n}
\]
by multiplying the consecutive Gram-Schmidt length inequalities.
For the rank-four diagonal above this is below 6, so the squared
length is 2 or 4. Any vector of length squared 4 is a signed
single coordinate in the 4-part. Projecting it away leaves
diagonal \(2,4,4\), and the size-reduction coefficients along it
are zero by integrality and the half bound. The same bound is
below 6 for this smaller diagonal and again for \(2,4\).
If a length squared 4 occurred before the length squared 2,
there would be an adjacent 4 followed by 2 with zero projection,
violating the Lovasz inequality. Thus the first vector suffices.

## Detecting collisions and checking the decoder

If \(\ell_1,\ell_2\) in a given class are distinct up to sign,
each prime power in \(m\) divides exactly one of
\(\ell_1-\ell_2,\ell_1+\ell_2\), since the roots and 2 are units.
The two gcds give coprime proper factors whose product is \(m\).
For example, at \(h=2,\ X=-3,\ N=119,\ g=1\), the words
\((-1,1),(1,-1)\) give 32 and 53. The gcds give 7 and 17.

[The exact implementation](check.py) enumerates all roots
independently at 89 indices across heights 2 to 6. The 95 choices
of index and square divisor gave 248 roots, matching 124 words,
118 primitive. It checked all 35 collision classes, verified
64 small inverse conversions, and decoded a height-64 word
using only the index and root with \(g=1\).
The small Python implementation uses exact rational arithmetic.
Its timings give no estimate for a prize-size reduction.

~~~sh
nice -n 19 python3 -B check.py
~~~
