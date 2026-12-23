# Algebraic covers of the Gaussian shift grid

Splitting the [four rotations](grid_affine_word_gaussian_grid.md) into
arithmetic progressions of shifts never gives a polynomial product
identity that eliminates a progression. This holds for every period,
including periods larger than the grid.

Take \(A=90107176919498753,\ B=2^{55}\) and
\(z=\sigma(r+is)\), where \(\sigma=\pm1\) and
\((r,s)=(A,B)\) or \((B,A)\). Its [proven prime norm](grid_affine_word_gaussian.md)
is \(P=9417377547035555689313636850860033\). Fix \(c\ge0,\ m\ge1\).
At \(h=c+mj\), the label is \(F(2^j)\) for
\[
F(T)=1+2^{c+1}\sigma rT^m+2^{2c}PT^{2m}.
\]
Its reciprocal is
\[
T^{2m}F(1/T)=(T^m+2^c z)(T^m+2^c\bar z).
\]
In \(\mathbb Z[i]\), \(z\) is prime because its norm is prime.
It cannot divide 2 since \(P\) is odd. Thus the first binomial
is Eisenstein at \(z\), and the other is Eisenstein at \(\bar z\).
The two monic irreducibles over \(\mathbb Q(i)\) are distinct since
\(s\ne0\). Complex conjugation interchanges them, so a rational
monic factor must contain both or neither. Taking reciprocals gives
irreducibility of \(F\) over \(\mathbb Q\).

Consequently even a fixed integer polynomial \(G\) of degree
\(1\le\deg G<2m\) can divide these labels by evaluation,
\(G(2^j)\mid F(2^j)\), at only finitely many j. Clearing denominators
in a Bézout identity for \(F,G\) gives \(U F+V G=C\) with
\(U,V\in\mathbb Z[T]\) and a fixed nonzero integer C.
Each such \(G(2^j)\) must divide C, whereas
\(|G(2^j)|\) tends to infinity. Constant divisors can still recur,
as in the grid's sieve modulo five.

As a check, FLINT confirmed the prime norm and irreducibility of all
312 polynomials for the four rotations, \(1\le m\le12\) and
\(0\le c<m\). The argument concerns polynomial identities. The
primality of each screened integer remains open.
