# Removing all shorter ideal orders and testing the result

For an odd exponent index \(d\), write \(N_X=2^{d+2}-X^2\).
The [palindrome count](../palindrome/proof.md) and the
[order of an ideal](../palindrome/orders.md) admit a single filter
that removes **all** inherited indices. At the original prize exponent
it takes 32 group projections. Every prime value large enough for
the prize survives. A constructed 103,266,741-digit composite survives
the same rule at a nearby exponent, including trial division through
\(2^{20}\). We can compute the index of that hit in compact form,
because we start from its known prime factor.

## All orders at once

For each prime \(P\equiv7\bmod16\), let \(r(P)\) be the order of the
ideal above 2 in the field of discriminant \(-P\). If \(r(P)\mid e\),
write its generator at exponent \(e\) as \((X_e+v_e\sqrt{-P})/2\),
so \(X_e^2+P v_e^2=2^{e+2}\). Use the trace sign \(X_e\equiv5\bmod8\)
for odd \(e\ge3\). At \(e=1\) use \(-1\) for the only prime 7.
The sets \(S_e\) of odd raw counts contain the corresponding index
exactly when \(\nu_P(v_e)\) is even. At the two bottom levels the
sets are \(S_1=\{-1\}\) by convention and \(S_3=\{-3,5\}\) directly.

For \(m\) odd let \(L_{m,e}\) act by replacing each trace \(x\)
by \(D_m(x;2^e)\) and adding its weights modulo two.
Here \(D_m\) is the trace of the \(m\)-th power of the roots of
\(Z^2-xZ+2^e=0\). This preserves the trace sign for \(e\ge3\)
since \(D_m\equiv x^m\bmod8\). At \(e=1,x=-1\), the recurrence
\(D_{j+2}=-D_{j+1}-2D_j\) gives \(D_3=5,\ D_4=1\) and thereafter
the same alternating residues 5 and 1. Lifts compose by multiplying
their indices.

Let \(A_d\subset S_d\) consist of the hits with \(r(P)=d\). Then
\[
 \boxed{\quad
 T_d=\bigoplus_{m\mid d,\ m\ {\rm squarefree}} L_{m,d/m}(S_{d/m})
    =A_d\ \oplus\
    \bigoplus_{\substack{P\equiv7\bmod16\ {\rm prime},\ a\ge1\\
                        d=P^a r(P)}} [X_d(P)] . \quad}             \tag{1}
\]
The last sum is the ramification correction. Only prime divisors
of \(d\) need to be checked.

Indeed, let \(\alpha,\bar\alpha\) be the generator and its conjugate
at exponent \(r=r(P)\). Both are units at the ramified prime above
\(P\). Normalize its valuation so that \(P\) has valuation 2. The
difference \(\alpha-\bar\alpha\) has valuation \(1+2\nu_P(v_r)\).
Raising to a power coprime to \(P\) preserves this valuation. Raising
to the power \(P\) increases it by 2, by the binomial expansion since
\(P\ge7\). Thus
\[
 \nu_P(v_{rj})=\nu_P(v_r)+\nu_P(j).
\]
If \(d=ru\), the terms for this prime on the left of (1) are at the
same final trace. Their weights are the XOR of
\(1+\nu_P(v_r)+\nu_P(u/m)\) over squarefree \(m\mid u\). The constant
part survives only for \(u=1\). For \(u>1\), a prime factor of \(u\)
other than \(P\) pairs equal terms. For \(u=P^a\) the two valuations
differ by one, proving (1). As a check, \(d=7\) produces the correction
\(X=13\) even though \(2^9-13^2=7^3\) has even raw count.

For \(d=332192805=3\cdot5\cdot7^2\cdot137\cdot3299\), the only
possible correction prime is 7 with \(r(7)=1\), so the correction
vanishes. The 32-term transform yields \(A_d\) directly. Any prime
value with at least 100 million digits must have full order, since
a smaller order would give a representation with
\(P\le2^{d/3+2}\). At modulus 31 the exact-order projection has 18
odd classes. Each gives a different underlying prime, with no guarantee
that the prime itself reaches the size threshold.

There is also a parity formula for the whole set. At every odd \(e>1\)
the raw count is even in total, since there are \(2^{(e-1)/2}\)
half-words. Hence \(|T_d|\bmod2\) is the indicator of squarefree \(d\)
from the single bottom term. The parity of \(|A_d|\) follows from
(1). This can force a hit without determining its index.

## A full-size composite with a known exact order

Use
\[
 P=1000000000000000183,\qquad d=343044685=5\cdot6317\cdot10861 .
\]
The following construction defines \(X\) and \(v\) precisely without
requiring a file of hundreds of millions of digits.
Set \(\omega=(1+\sqrt{-P})/2,\ m=(P+1)/4\) and
\(I(a,r)=\langle a,\omega-r\rangle\). Let \((X+v\sqrt{-P})/2\)
generate \(I(2,0)^d\), with \(X\equiv5\bmod8\). The only units are
\(\pm1\), so the sign selects one generator.

[Ideal composition](ideals.py) found the first principal power by
baby steps and giant steps. Binary powering verifies the principal
result and the three nonprincipal reduced ideals at exponents
\(d/5,d/6317,d/10861\), with norms 146986621, 540745736, 101874113.
These certify \(r(P)=d\). All four primes in this construction are
checked by FLINT's proven primality predicate.

For each power maintain a basis
\((\beta,\gamma)=\lambda(a,\omega-r)\) of the **actual** ideal power.
Multiplication of two normalized ideals supplies four products
of basis elements. Integer column operations take these to a basis
\(g(c,\omega-t)\) by first taking a gcd of their \(\omega\)-coefficients,
then a gcd of the remaining rational entries. For reduction, center
\(|1-2t|\le c\) and put \(c'=(t^2-t+m)/c\). When \(c'<c\), use
\((\omega-t)(\omega+t-1)=-cc'\) to swap the basis to
\((\gamma,-\beta)\) and root \(1-t\), adjusting by integral multiples
to normalize the new root. The same integer combinations on the
actual basis propagate the unknown scalars.

[Verification](control.py) checks every resulting pair of rows.
For input norms \(a,b\) and output \(I(c,t)\), the computed basis
\(B,G\) on normalized inputs has index \(ab\), satisfies
\(cG=(\omega-t)B\), and \(B\bar B=abc\). Inclusion and the index
prove equality of lattices. The combinations therefore work modulo
any integer, even when a reduced ideal norm has no modular inverse.
At the final principal ideal the first element is the generator
up to sign.

Two addition chains, of 41 and 55 products, give the same signed
coordinates modulo 8 times the primorial through \(2^{20}\) times
\(P\) and the second prime below. An [independent implementation](replay.py)
recovers both coordinates at that modulus using Hensel lifting instead
of integer row operations. For a square, \(r\) lifts uniquely modulo
\(a^2\) since \(2r-1\) is a unit modulo \(a\). For a product with
\(I(2,0)\), the case of even \(a\) and odd \(r\) cancels a conjugate
pair above 2. Every other case selects the even root modulo \(2a\).
With rational content \(g\), the new first basis element is the product
of the two old ones divided by \(g\) before reduction. Each swap from
\(I(c,t)\) then multiplies it by \((\omega-t)/c\). Starting with the
modulus times all future denominators allows each division to be exact
and removes the same denominator from the working modulus. The two
methods also pass direct checks on small discriminants.

The multiplier \(v\) is coprime to
that modulus. In particular \(\nu_P(v)=0\). Certified real intervals
at 2,048 bits on both chains give
\[
 0.61696<\frac{Pv^2}{2^{d+2}}<0.61697 .
\]
Thus \(N_X=Pv^2\) has 103,266,741 digits, no prime factor through
1,048,576, and an odd count even after removing every lower order.
The known prime \(P\) has just 19 digits. This is a constructed
counterexample to using the screen as a proof. Its construction
gives no estimate of the false-positive rate. [Record](control.json)

## Can multiplying the exponent expose a particular prime?

If we multiply \(d\) by a trial prime \(Q\), the last sum in (1)
can change by exactly the term of interest. The primes of order
\(dQ\) also change. The following two prime multipliers demonstrate
the ambiguity for all eleven previously computed odd moduli:
\[
 Q=P,\quad Q'=1000057761421157623=P+3L,\qquad
 L=19253807052480 .
\]
Both are \(7\bmod16\). Powering the ideal above 2 at discriminant
\(-Q'\) to \(d\) gives a nonprincipal reduced ideal of norm 455921974.
No prime dividing \(d\) is 7 modulo 16. Thus (1) has exactly one
correction at \(dQ\) and none at \(dQ'\).

On each modulus \(\ell=3,5,7,9,11,13,17,19,23,29,31\), the two
transforms \(T_{dQ},T_{dQ'}\) agree term for term after projection.
To see this, split (1) according to whether the squarefree denominator
contains the multiplier.

* For a source exponent divisible by the multiplier, the normalized
  two-letter calculation uses the power \(\lfloor(e-1)/4\rfloor\)
  of its finite matrix. Modulo the annihilating polynomial, the powers
  of the variable eventually cycle. The code checks the cycle after
  the initial power of the variable dividing that polynomial. Both
  indices exceed this transient. The number \(L\) is a multiple of
  four times the cycle length, and of twice the order of 2 modulo
  \(\ell\), so the final unpaired letter and scale agree as well.
* For a source exponent independent of the multiplier, only the
  lifting power changes. The companion matrix of the Dickson
  recurrence is invertible modulo \(\ell\). For prime \(\ell\),
  its order divides \(\ell(\ell^2-1)\) by the split, quadratic and
  repeated-root cases. At modulus 9, an identity modulo 3 lifts to
  one modulo 9 after cubing, so the bound 72 divides \(9(9^2-1)\).
  All these periods divide \(L\).

This also works for any fixed list of odd moduli whose combined
period is coprime to \(P\), by choosing a new prime \(Q'\equiv P\)
modulo the combined period and 16, larger than \(2^{d+2}\), via
Dirichlet's theorem. Such a prime cannot have order \(d\). For the
explicit pair the equality was checked by direct evaluations on
both sides. At modulus 31 the common transform has 21 odd cells.
Correcting the first deletes cell 0, while the second has 21 genuine
odd cells. Even their true total parities differ. The projected
transforms alone cannot distinguish these two cases. Additional
arithmetic involving the individual multiplier can distinguish them.

[Projection code](projection.py) independently checks 143 small
instances by factoring every value and testing smaller ideal orders
through the norm equation. [Results](projection.json)

On four further heights, FLINT factorization of all 173,778 individual
values agreed with the projected result for every modulus. The exact
order counts were 2,257 at \(d=29\), 4,211 at 31, 7,939 at 33 and
14,955 at 35. This check uses the unique prime with odd multiplicity
when it exists, requires its multiplicity to be 1 modulo 4, then
rules out smaller orders by the norm equation.

Run from this directory with Python FLINT.

~~~sh
nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B control.py
nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B projection.py
~~~
