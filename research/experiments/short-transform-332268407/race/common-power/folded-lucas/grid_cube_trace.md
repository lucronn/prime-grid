# Two square-complement grids in one cubic character

The original [Witt transfer](grid_igusa_witt.md) uses
\(T_m=\operatorname{tr}((MN)^m M)\). Put \(d=2m+1\) and
\(V_d=\operatorname{tr}((MN)^d)\). Over the binary power series ring
there is an exact identity
\[
   \boxed{\quad T_m(W)^2=V_d(W)+(1+\tau(W)) V_d'(W) .\quad}
\]
Here \(\tau=\sum_{i\ge0} W^{2^i}\). This removes the extra
matrix insertion. It lets us recover the first accessible group
counts from **one eigenvalue**, without having to compute an
eigenvector on each side of the transfer.

[Full-scale grouped calculation](grid_cube_pole.md) ·
[Trace-power test](grid_cube_trace.py) ·
[Finite-field and class-number check](grid_cube_control.py)

## The unweighted trace

Let \(q=2^d,\ h=2q,\ Q=q^2\). Take \(a\ne0\) in the field of
\(Q\) elements, \(\chi(a)=a^{(Q-1)/3}\), and the ordinary curve
\(y^2+xy=x^3+a\). Write \(Z_a\) for its integer trace, \(\beta_a\)
for the odd root of \(X^2-Z_aX+Q\), and \(\ell_a=-\log(\beta_a)/4\).
Use the binary Artin–Hasse exponential \(\mathcal E\). Then
\[
                  V_d=\sum_a\chi(a)\mathcal E(W)^{\ell_a}.
\]
Indeed, apply the [source factorization](grid_igusa_witt.md#two-transfer-matrices)
in degree \(2d\). Summation over the nonzero field keeps exactly
the exponent \(2(Q-1)/3\bmod Q-1\), whose low-to-high bits are
\((01)^d\). The digit condition for a source exponent \(k\),
incoming carry \(j\) and outgoing carry \(i\) is
\(k=2i-j+\text{bit}\). These are precisely the two matrices
\(M,N\). The normalization \(W^{j-i}\) telescopes on closed paths.
Since the output word represents a nonzero residue, the required
cyclic carry is unique. Closing the paths gives the trace.

## Classifying the sum at each integer trace

Take \(Z=1\bmod4,\ |Z|<h\) and put
\[
           A=h-Z,\quad B=h+Z,\quad n=AB=4Q-Z^2.
\]
The factors \(A,B\) are positive odd and coprime. Write \(b(k)\)
for the number of divisor pairs of a nonsquare \(k\), modulo two.
The exact character sum at \(Z\) is one in the following two
disjoint cases and zero elsewhere, with \(x\) positive and odd.

| Condition | Complement with \(b=1\) | Trace |
|:---|:---|:---|
| \(B=x^2,\ 3\nmid x\) | \(4q-x^2\) | \(x^2-2q\) |
| \(A=3x^2\) | \(4q-3x^2\) | \(2q-3x^2\) |

To prove this, let \(H(n)\) be the sum of the class numbers of
the orders of discriminant \(-n/f^2\) over \(f^2\mid n\).
The ordinary Deuring count gives \(H(n)\) parameters at trace
\(Z\), with one for each nonzero \(j\)-invariant in the trace
class, since the quadratic twist has opposite trace. Here
\(n=7\bmod8\), so there are no extra-unit cases.
The noncubes occur equally often with each nontrivial character
value by squaring. These two character values sum to one. If \(J\)
denotes the number of noncubes, the sum is therefore
\(H(n)+J/2\bmod2\).

The 3-division polynomial is \(x^4+x^3+a\). Its rational roots
count Frobenius-stable lines in the two-dimensional 3-torsion.
Writing \(u=1/x\) gives \(a u^4+u=1\), whose left side is
linear over the four-element field. Its kernel has size one for
a noncube and four for a cube. Exactly one rational root thus
detects a noncube. Frobenius has determinant one modulo three.
For \(3\mid Z\) it has no eigenline. Otherwise it has a repeated
eigenvalue, with exactly one eigenline unless it is scalar.

Scalar action holds precisely when \((\pi-c)/3\) belongs to the
endomorphism ring for an integer \(c\). Indeed \(\pi-c\) then
kills the 3-torsion, equivalently it factors through multiplication
by three. Writing \(\pi\) in an integral basis starting with one,
this is equivalent to three dividing the index of
\(\mathbf Z[\pi]\) in that order. Hence
\[
 J=\begin{cases}
 0 & 3\mid Z,\\
 H(n)-H(n/9)&3\nmid Z,
 \end{cases}
\]
with a zero subtraction if nine does not divide \(n\).

Write \(n=d_0 s^2\) with \(d_0\) squarefree, \(d_0=7\bmod8\).
For a conductor \(u\mid s\) the class number is
\[
 h(-d_0)\prod_{p^j\parallel u} p^{j-1}(p-({-d_0}/p)).
\]
At primes other than three the sum over the local conductor
exponents is odd unless the prime divides \(d_0\) and its exponent
in \(s\) is odd. Genus theory gives 2-rank \(\omega(d_0)-1\).
Consequently \(H(n)\) is odd exactly when \(d_0=p\) is prime
and \(v_p(s)\) is even.

In \(J\) when \(3\nmid Z\) we have \(3\mid n\) and the conductor
at three is fixed at the full 3-part of \(s\). If \(3\nmid d_0\)
the local multiplier is even, with valuation one exactly when
\(d_0=2\bmod3\). If \(3\mid d_0\) the local multiplier is odd
and \(h(-d_0)/2\) must be odd. This requires \(d_0=3p\) by the
2-rank, with \(p=5\bmod8\). The ramified ideal above three is
nonprincipal since \(4\cdot3<3p\) rules out norm three. Its class
is the unique involution. It lies outside the squares exactly when
its nontrivial genus character \((3/p)=(p/3)\) is negative, which
is equivalent to \(v_2(h(-3p))=1\). Thus \(J/2\) is odd exactly
in the following cases, each with \(p=2\bmod3\) and \(v_p(s)\) even.

* \(d_0=p,\ 3\mid s\).
* \(d_0=3p\).

In the prime-kernel case the congruences \(A=3,B=1\bmod4\) force
\(B=x^2,\ A=p y^2\). Since \(A+B=4q=2\bmod3\), three dividing
\(B\) gives the cancellation of the two odd terms. If three
does not divide \(B\), it divides neither factor and only the
first term occurs. For \(d_0=3p\), exactly one factor contains
three. If both kernel primes were in \(A\), then \(B\) would be
a square equal to two modulo three. The congruences modulo four
therefore force \(A=3x^2,\ B=p y^2\). The parity requirement
on \(v_p(s)\) gives exactly the divisor-pair test of the table.

## Splitting the two families

The first family has \(\beta=\alpha^2\), where \(\alpha\) is the
odd root for trace \(x\) or \(-x\) over the field of size \(q\),
choosing the sign that makes the root one modulo four. For
\(d\ge3\) the trace itself is one modulo four. At \(d=1\)
the curve has trace \(-1\). This follows by squaring the two
roots of norm \(q\). Its exponents \(\ell\) are even, and its
contribution is \(T_m^2\) by the original class-number identity.
The second family has odd \(\ell\). Indeed for \(d\ge3\) its
trace is \(5\bmod8\) and the odd root has the same residue. At
\(d=1\) the two odd roots are \(1,5\bmod8\) in the first and
second families respectively, by substitution modulo eight.

Since \(\mathcal E'/\mathcal E=\tau/W\) and \(W=\tau(1+\tau)\),
the operator \(F\mapsto F+(1+\tau)F'\) keeps exactly the even
exponents in the character basis. This proves the identity.
In particular, if \(C\) retains even powers and divides their
degrees by two, then
\[
                       C(\tau V_d)=\tau T_m.
\]
For the odd exponents \(\tau\mathcal E^\ell=W(\mathcal E^\ell)'\)
has no even powers. For the even ones use \(C(\tau)=\tau\).
Thus every shifted probe can be read directly in the unweighted
trace by doubling both the shift and the requested index.

## Verification

The field replay enumerates the 279,615 nonzero parameters across
\(d=1,3,5,7,9\). All 682 integer traces matched independent
reduced-form counts for both \(H\) and \(J\). It also counted
3-division roots directly. There were 21 square hits, 17
triple-square hits and 10 cancellations. A separate calculation
of \(V_d\bmod W^{64}\) by matrix powering agreed with integer
factorization for odd \(d\) through 19. Among 343 and 255 parity
hits, respectively, there were 305 and 209 primes.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_cube_control.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_cube_trace.py
~~~
