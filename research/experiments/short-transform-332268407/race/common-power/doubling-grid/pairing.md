# Two fixed power tests for the entire halving chain

Use the [doubling family](proof.md) with \(t\equiv1\bmod6,\ m\ge1\).
Set \(d=2^m,\ F=4d\). All \(m\) required halvings at a prime divisor
can be checked with two \(d\)-th power characters. At \(m=11\), each
character has 2,048 possible values. Both bases come from one chain of
11 tangent computations. Evaluation of the characters is the expensive step.

## The two local characters

Work at \(q\mid N\). On \(D y^2=x^3+1\) with \(D=t^3+1\), set
\[
 P=(t,1),\quad T=4P,\quad R=\rho T,\quad \rho(x,y)=(wx,y).
\]
Here \(T,R\) form a basis of the rational \(d\)-torsion. Write the
oriented Frobenius as \(\eta_q=1+F(u_q+v_q\omega)\), and choose
any \(Q\) with \(dQ=P\). Its Frobenius difference is
\[
 C_q=(\eta_q-1)Q=u_qT+v_qR.
\]
For \(S=T,R\), take a function with divisor
\(\operatorname{div}(f_S)=d(S)-d(O)\). Use the degree-zero divisor
\((2P)-(P)\) for the evaluation
\[
 r_S=f_S(2P)/f_S(P).
\]
The orders of \(P,2P\) exceed \(d\), so these evaluations avoid all
zeros and poles of the Miller factors.

Put \(z=e_F(P,\rho P)\) for the Weil pairing with function in the
first argument. It has order \(F\) and \(e_d(T,R)=z^4\). The exact
residues are
\[
 \boxed{\qquad r_T^{(q-1)/d}=z^{4v_q},\qquad
 r_R^{(q-1)/d}=z^{-4u_q}\pmod q .\qquad}
\]
Indeed \([d]^*((S)-(O))\) is principal. Choose a rational function
\(g_S\) over the residue field with that divisor. Its \(d\)-th power
differs from \(f_S\circ[d]\) by a constant. Therefore
\(g_S(2Q)/g_S(Q)\) is a \(d\)-th root of \(r_S\). Taking its
Frobenius quotient gives \(e_d(S,2C_q)/e_d(S,C_q)=e_d(S,C_q)\),
as claimed. The pair of characters raised to \(2^{m-h}\) both equal
one exactly when \(P\) admits \(h\) rational halvings, \(1\le h\le m\).
In particular, taking higher powers of the original three differences
requires separate analysis. The two bases here depend on the entire chain.

## Sharing the tangent calculations

Write \(\ell_A\) for the tangent at \(A\) divided by the vertical at
\(2A\), using numerator \(y-y_A-\lambda_A(x-x_A)\). At order two take
just \(x-x_A\). The Miller recursion starts at 1 and updates its value
by \(f\gets f^2\ell_A,\ A\gets2A\). The direct computation uses two
chains with four site evaluations per round.

For the same bases a single chain at \(T\) with two sites suffices.
For \(B=P,\rho^{-1}P\), respectively, the formula is
\[
 \boxed{\displaystyle r_S=\frac{f_T(B)}{D\,\ell_B(T)^d}.}
\]
First rotate the second ratio using the isomorphism \(\rho^{-1}\),
which preserves the quotient of function values. Apply Weil reciprocity
to \(f_T,\ell_B\), noting their common pole at \(O\). With parameter
\(x/y\) there, \(x\) and \(y\) have leading coefficient \(D\).
The tangent quotient has leading coefficient 1 and the last vertical
has coefficient \(D\). Thus \(f_T\) has coefficient \(D\).
The tame symbols at \(T,B,2B,O\) give respectively
\(\ell_B(T)^{-d}, f_T(B)^2, f_T(2B)^{-1}, 1/D\).
Their product is one, proving the formula. All denominators are units
at every divisor. The same identity works modulo \(N\) by the rational
function identity on the smooth curve with these torsion sections,
or by lifting the prime-to-\(q\) torsion uniquely to the local ring.

## What a whole-number test can distinguish

If \(N\) is prime then \(F d\mid\pi-1\) in \(\mathbb Z[\omega]\).
Consequently
\[
 r_T^{(N-1)/d}=r_R^{(N-1)/d}=1\bmod N .
\]
Failure of either equality proves compositeness. The composite Euler
exponent uses \(N-1\), whereas the two local characters use \(q-1\).
Even having every required half locally is insufficient to prove primality.
At \(m=1,t=73\) the number
\[
 591221647595260253183267200273
 =241\cdot251372226481\cdot9759239879379313
\]
has the required half at all three primes. Both whole-number powers reject it.

Taking the product of the two local character coordinates across
prime factors loses all information. In fact \(d\mid F\) gives
\[
 \pi=\prod_{q^e\parallel N}\eta_q^e
 \equiv1+F\sum e(u_q+v_q\omega)\equiv1\bmod Fd.
\]
Hence **every character of the additive pair modulo \(d\)** has product
one, using the orientation of the pairing and counting multiplicities.
The [higher reciprocity proof](../doubling-quartic/proof.md) treats
the separate characters of \(t+1,t+w,t+w^2\) through order \(2^{m+1}\).

## Can the missing halves be written using known torsion?

There is an exact obstruction to a uniform rational formula. In
characteristic zero write \(K=\mathbb Q(\omega)\), \(k=m+2\) and take an
abscissa \(x_k\) above \((-\omega,0)\) of order \(2^k\). Use
\(v_2(2)=1\). Starting at the unit \(x_1=-\omega\), the doubling formula
forces \(0<v_2(x_k)<1\) for \(k\ge2\). A nonpositive valuation would
give a negative valuation after doubling and a valuation of at least
one would give at least two. Hence
\[
 v_2(x_{k-1})=4v_2(x_k)-2,\qquad
 v_2(x_k)=\frac{2(4^{k-1}-1)}{3\cdot4^{k-1}}.
\]
Its reduced denominator \(2^{2k-3}\) is the full degree of the monic
polynomial \(\pi_{k-2}\) over \(K\), since \(K\) is unramified at 2.
This proves irreducibility. For compatible choices put \(L_k=K(x_k)\).
All abscissas at that level lie in \(L_k\) since \(P,\rho P\) generate
the torsion and simultaneous negation fixes the abscissas. Thus
\([L_{k+h}:L_k]=4^h\). In particular any abscissa of an \(h\)-fold
half generates this entire relative extension.

For \(1\le h\le k\), adjoining all rational roots of unity still
leaves degree **\(2^h\)**. Indeed the tower is Galois over \(\mathbb Q\)
since all abscissas are present. Over \(K\) the action commutes with
\(\rho\), hence acts by a scalar of \(\mathbb Z[\omega]\) up to sign.
On the relative extension choose sign to give \(1+2^k\alpha\).
All \(\alpha\bmod 2^h\) occur by the degree, with additive composition.
Complex conjugation sends \(\alpha\) to \(\bar\alpha\).
The commutators include every \(\alpha-\bar\alpha\), a subgroup of size
\(2^h\) fixing every rational cyclotomic field. Conversely the Weil
pairing on the higher torsion supplies the \(2^{k+h}\)-th roots of
unity. Its transformation by the determinant is the norm
\(1+2^k\operatorname{Tr}(\alpha)\bmod2^{k+h}\), with surjective trace.
These roots account for the other factor of \(2^h\).

At \(h=11\), this leaves degree 2,048 even with all cyclotomic data.
The argument concerns algebraic formulas in the generic torsion field.
Specialized modular algorithms can use additional properties of the input.

## Controls and scale

The [replay](pairing.py) checks both implementations of the bases,
the two exact local exponents, and explicit square-root halving at
every level. The small controls comprise 37 inputs with 102 prime
components. The whole-number powers rejected all 31 composites and
accepted all six primes. A separate positive control with
\(q=3377699821191169,\ t=3121888725880351\) has order \(8192\) for
\(P\) and admits 12 successive halvings, exercising all 11 levels.

For each known divisor of a large input, compute \(N\bmod d(q-1)\)
by the polynomial recurrence to recover \((N-1)/d\bmod(q-1)\).
This evaluates the actual whole-number congruence reduced at that divisor.
Both powers separately failed at all 55 known divisors of 46 inputs.
These checks require a known factor and give no additional eliminations
among the 82 open inputs.

For the 128 inputs, interval arithmetic gives **338,809,237 to 338,824,602
squarings per power** by ordinary binary exponentiation. Even a single
power with only multiplications of the base has a formal addition-chain
lower bound of \(\lceil\log_2((N-1)/d)\rceil\), since each multiplication
can at most double the maximum exponent. This bound concerns evaluation
of that formal power. It leaves open methods that exploit the specific
ring or decide local residuosity in another way. [Recorded checks](pairing.json)

~~~sh
nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B pairing.py
~~~
