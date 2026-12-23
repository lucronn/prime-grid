# Divisor sums along the Mersenne sequence

The full values of \(\sigma(2^n-1)\) satisfy **no nontrivial linear
recurrence with polynomial coefficients** in characteristic zero,
even if the recurrence starts late or uses only odd exponents. The
proof uses just the indices \(2^n-1\). It also excludes a D-finite
logarithmic derivative of their generating function.

A single bit has a weaker obstruction. A polynomial recurrence for
any fixed bit over all exponents would force that bit to become
permanently zero. The argument leaves open a calculation specialized
to one exponent, a finite list, or prime exponents alone.
[Exact arithmetic replay](principal_mersenne_lambert.py)

## The primality comparison

Let \(M_n=2^n-1\), \(n\ge1\), and put
\[
 a_n=\frac{\sigma(M_n)}{M_n},\qquad
 b_n=\frac{\sigma(M_n)}{2^n}=(1-2^{-n})a_n.
\]
For \(n\ge2\), primality is equivalent to \(b_n=1\), since a composite
has a divisor in addition to 1 and itself. In the
[four-triangular-number identity](proth_eta_sigma.md), the same
numerator is the coefficient at \(2^{n-1}-1\) of
\((\sum_{j\ge0}q^{j(j+1)/2})^4\).

For every odd positive d write \(h_d=\operatorname{ord}_d(2)\),
with \(h_1=1\). Complementary divisors give
\[
 a_n=\sum_{d\mid M_n}\frac1d=\sum_{h_d\mid n}\frac1d,\qquad
 A(z)=\sum_{n\ge1}a_n z^n
     =\sum_{d\ \mathrm{odd}}\frac{z^{h_d}}{d(1-z^{h_d})}.
\]
Each coefficient is a finite sum. Absolute convergence for
\(|z|<1\) follows by comparison at \(|z|\) using
\(a_n\le1+\log M_n\). The generating function for \(b_n\) is
\(B(z)=A(z)-A(z/2)\).

## A summable majorant

For an integer \(X\ge2\), each d with \(h_d\le X\) divides
\(P_X=\prod_{j=1}^X(2^j-1)<2^{X^2}\). Consequently
\[
 \sum_{h_d\le X}\frac1d\le\frac{\sigma(P_X)}{P_X}
 \le\prod_{\ell\mid P_X,\ \ell\ \mathrm{prime}}(1-1/\ell)^{-1}.
\]
For an elementary bound, the log of this product is at most
\(\sum_{\ell\mid P_X}1/(\ell-1)\) over primes. Those above \(Y=X^2\)
contribute at most one, since there are fewer than \(X^2\) distinct
prime divisors. For the others, replacing \(1/(\ell-1)\) by
\(1/\ell\) costs at most \(\sum_{m\ge2}1/(m(m-1))=1\).
Set \(s=1+1/\log Y\). Then
\[
 \sum_{\ell\le Y,\ \ell\ \mathrm{prime}}\frac1\ell
 \le e\sum_{\ell\ \mathrm{prime}}\ell^{-s}
 \le e\log\zeta(s)\le e\log(1+\log Y).
\]
Thus the partial sum is bounded by \(e^2(1+2\log X)^e\).
Grouping orders in \(2^j<h_d\le2^{j+1}\) now gives
\(\sum_d1/(d h_d)<\infty\).

## Singularities at every root of unity

For a root \(\xi\) of order t and \(0<r<1\), the magnitude of
\((1-r)(r\xi)^h/(1-(r\xi)^h)\) is bounded by
\((1-r)r^h/(1-r^h)\le1/h\). The limit is \(1/h\) when \(t\mid h\)
and zero otherwise. Dominated convergence therefore gives
\[
 \lim_{r\uparrow1}(1-r)A(r\xi)
 =\lim_{r\uparrow1}(1-r)B(r\xi)
 =R_t=\sum_{t\mid h_d}\frac1{d h_d}
 \ \ge\ \frac1{t(2^t-1)}+\frac1{2t(2^t+1)}.
\]
The two terms use \(d=2^t-1\) and \(2^t+1\), of orders t and \(2t\).
For the second, the order divides \(2t\) and every proper divisor
is at most t. These are radial limits, with no assumption that a
singularity is isolated. For the series of comparison errors
\(B(z)-z/(1-z)\) the only change is \(R_1\mapsto R_1-1\ge1/6\).

At \(t=11\), the three divisors \(23,89,2047\) of order 11 alone
give \(R_{11}\ge113/(11\cdot2047)\). Including orders 22 and 33
raises the verified lower bound to **0.006187502**. The following
bounds use all orders through 36, rounded down.

| Root order t | Lower bound on \(R_t\) |
| ---: | ---: |
| 1 | 1.399887579 |
| 2 | 0.334019074 |
| 3 | 0.113349512 |
| 5 | 0.029858943 |
| 11 | 0.006187502 |
| 17 | 0.000001421 |

Roots of unity are dense, so the unit circle is a natural boundary
for all three series. This persists for A and B on any fixed
progression \(n\equiv c\bmod L\). For each d, admissible multiples
of \(h_d\) form either an empty set or a progression of step
\(m=\operatorname{lcm}(L,h_d)\). Take t coprime to L. The surviving
terms at \(\xi\) have \(t\mid m\), equivalently \(t\mid h_d\), so
their first admissible exponent also has phase one. Each contributes
\(1/(dm)\) and \(d=2^t-1\) always contributes by CRT. The original
majorant still applies by restriction to a subset of multiples.
Roots of orders coprime to L are dense. Compressing the progression
to consecutive indices preserves the obstruction, since substituting
\(z^L\) and multiplying by a monomial recovers the restricted series.

## Consequences for differential equations and recurrences

A polynomial-coefficient linear recurrence for the coefficients,
valid from any fixed index onward, yields a D-finite generating
function. Summing the recurrence against powers of z turns index
powers into powers of \(z\,d/dz\), leaving only a polynomial of
initial terms, removable by differentiation. A nontrivial linear
differential equation with polynomial coefficients permits analytic
continuation away from the finitely many zeros of its leading
coefficient. This contradicts the natural boundary. Rescaling
\(B(2z)\) gives the full integer divisor sums.

If \(F'/F\) were D-finite for one of these series F, continue that
logarithmic derivative from a regular interior point across a boundary
arc avoiding its finite exceptional set. Integrating the continued
branch locally and exponentiating continues F across the same arc,
also a contradiction. A zero at the origin can first be removed by
dividing by a monomial.

## A fixed bit

Let \(u_n=\lfloor\sigma(M_n)/2^k\rfloor\bmod2\) for fixed \(k\ge0\).
For \(n\ge2\) and \(n>k\) a one proves compositeness. At \(k=4\), the replay gives
\(\sigma(M_{11})=2160\) with bit one. Both the prime \(M_{13}\)
and the composite \(M_{23}=47\cdot178481\) have bit zero.

Suppose \(\sum_{j=0}^s P_j(n)u_{n+j}=0\) eventually, with polynomials
in characteristic zero, at least one nonzero. Each binary block of
length \(s+1\) gives one polynomial in n. Every block occurring
infinitely often gives the zero polynomial. After the finitely many
other blocks disappear, equating coefficients of a suitable power
of n gives a nontrivial constant-coefficient recurrence. The highest
shift is determined by the earlier bits. A finite set of possible
histories forces eventual periodicity.

Every class modulo any proposed period T contains arbitrarily large
indices with bit zero. Choose \(k+1\) odd primes \(\ell_i>T\)
successively. For each choose a prime \(q_i\) of odd multiplicity in
\(M_{\ell_i}\), possible since \(M_{\ell_i}\equiv7\bmod8\) is a
nonsquare. Its order is \(\ell_i\), so \(q_i>\ell_i\). Choose each
next \(\ell_i\) above all previous \(q_i\). By CRT impose the desired
class modulo T, \(n=0\bmod\ell_i\) and \(n=1\bmod q_i\) for all i.
Lifting the exponent gives
\[
 v_{q_i}(M_n)=v_{q_i}(M_{\ell_i})+v_{q_i}(n/\ell_i)
             =v_{q_i}(M_{\ell_i}).
\]
Each of these prime powers contributes an even factor to the divisor
sum, forcing \(2^{k+1}\mid\sigma(M_n)\). Hence an eventually periodic
bit must be eventually zero. Whether this bit has infinitely many
ones remains unresolved here. A recurrence with \(P_0(n)\ne0\)
throughout its range cannot include even one hit, by evaluating at
the last hit. The construction uses unrestricted exponents, including
composite exponents.

## Replay

The [Python replay](principal_mersenne_lambert.py) expanded prime
powers to obtain 877 distinct odd divisors through order 36. It found
each order by repeated doubling, expanded the Lambert terms using
exact fractions and checked all 36 coefficients against an independent
scan of divisor pairs. The exponents giving prime values were
2, 3, 5, 7, 13, 17, 19 and 31. The same rational weights give the
radial bounds above. One low-priority CPU thread suffices.

~~~sh
rtk proxy nice -n 19 python3 -B principal_mersenne_lambert.py
~~~
