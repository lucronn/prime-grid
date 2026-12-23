# A deterministic cubic test for a family with sparse possible divisors

Let \(L\ge1,\ F=3^L,\ u\) be a positive odd integer with \(u^2+u<F\).
Set \(X=Fu\) and \(N=X^2-X+1\). Then

\[
 N\ \text{is prime}\quad\Longleftrightarrow\quad
 2^{(N-1)/3}\equiv-X\pmod N.
\]

The test uses a fixed base and one prescribed residue.

## Why the congruence proves primality

Every prime \(q\mid N\) exceeds 3, since \(N\) is odd and \(N\equiv1\bmod3\).
The identity \((-X)^2+(-X)+1=N\) shows that \(-X\) has order 3
modulo \(q\). If the test passes, the order of \(2\) divides \(N-1\) but
fails to divide \((N-1)/3\). Hence
\(v_3(\operatorname{ord}_q 2)=v_3(N-1)=L+v_3(u)\) and \(q\equiv1\bmod F\).

A composite \(N\) would factor as \((1+cF)(1+dF)\) for positive integers
\(c,d\). Expanding gives
\[
 c+d+cdF=u^2F-u.
\]
Thus \(cd\le u^2-1\) and \(c+d\le cd+1\le u^2\).
Yet \(c+d\equiv-u\bmod F\) requires \(c+d\ge F-u>u^2\), a contradiction.

## Why a prime gives the prescribed root

Suppose \(p=N\) is prime. Take a primitive third root of unity \(\omega\)
and work in \(\mathbb Z[\omega]\). The element \(\pi=X+\omega\) has norm \(p\).
Reduction modulo \(\pi\) sends \(\omega\) to \(-X\) in \(\mathbb F_p\).
For \(k=(p-1)/3\), define \(\chi(0)=0\) and choose \(\chi(z)\) on nonzero
arguments to be the unique complex cube root of unity reducing to \(z^k\).
This gives a multiplicative character of order 3. Consider the Jacobi sum
\[
 J=\sum_{z\in\mathbb F_p}\chi(z)\chi(1-z).
\]

Reduction modulo \(\pi\) gives the sum of \(z^k(1-z)^k\), which vanishes
since each power appearing has positive degree below \(p-1\).
Also \(J\overline J=p\). To see this, write
\(G(\eta)=\sum_x\eta(x)e^{2\pi ix/p}\) for a nontrivial character extended by zero.
Expanding \(|G(\eta)|^2\) and substituting \(x=ty\) for \(y\ne0\)
gives inner exponential sums of \(p-1\) for \(t=1\) and \(-1\) otherwise.
Since \(\sum_t\eta(t)=0\), this gives \(|G(\eta)|^2=p\).
Grouping pairs by \(x+y\) gives \(G(\chi)^2=J G(\chi^2)\), as the sum
for \(x+y=0\) vanishes by nontriviality of \(\chi^2\).
Taking absolute values proves the norm formula. Therefore \(J=\epsilon\pi\)
for a unit \(\epsilon\in\{\pm1,\pm\omega,\pm\omega^2\}\).

Because \((\omega-1)^2=-3\omega\), we have
\(\omega^j\equiv1+j(\omega-1)\bmod3\).
The character exponents in the nonzero summands of \(J\) total a multiple
of 3. Each of the two character arguments ranges over the nonzero field
elements except 1, and the full multiplicative group takes each character
value equally often. Thus \(J\equiv p-2\equiv-1\bmod3\).
Since \(\pi\equiv\omega\bmod3\) and the six units are distinct modulo 3,
we obtain \(J=-\omega^2(X+\omega)\).

Modulo 2 the involution \(z\leftrightarrow1-z\) cancels all terms except
the fixed point. Consequently \(J\equiv\chi(1/2)^2=\chi(2)\bmod2\).
The explicit expression for \(J\) reduces to \(\omega\) since \(X\) is odd.
The three cube roots of unity are distinct in
\(\mathbb Z[\omega]/(2)=\mathbb F_4\), so \(\chi(2)=\omega\).
Reduction modulo \(\pi\) gives \(2^k\equiv-X\bmod p\), as claimed.

## Restricting the possible trial divisors

Take \(D=2^s\) for \(s\ge2\), positive odd \(t,w\), \(b=3^t w^2\), and \(X=b^D\).
Then \(L=tD,\ u=w^{2D}\). Assume \(3^t>27w^4\), giving \(F>27u^2\),
which suffices for the cubic test and the prime-power bound below.

For any prime \(q\mid N\), the order of \(X\) is 6, hence that of \(b\)
is \(6D\), since \(D\) is a power of 2. Define
\[
 z=b^{D/2},\qquad
 g=3^{(t-1)/2}w(z+z^{-1})\pmod N,\qquad M=12D.
\]
Here \(z\) is invertible and \(z^2+z^{-2}=X+X^{-1}\equiv1\bmod N\),
so \(g^2\equiv b\bmod N\). It follows that \(g\) has order \(M\) modulo
each \(q\). Every possible trial divisor that is prime must satisfy
\(q\equiv1\bmod M\). This restriction holds even without the size assumption.

## What an orbit count would measure

We have \(g^M=b^{6D}=X^6\equiv1\bmod N\). Every nonzero residue has a
multiplication orbit of size \(M\). Indeed, \(xg^j\equiv x\bmod N\)
implies \(g^j\equiv1\) modulo any prime dividing \(N/\gcd(N,x)>1\).
Thus there are \(\varphi(N)/M\) orbits of units.

Since \(b\equiv3\bmod8\), lifting the exponent gives
\(v_2(X-1)=v_2(b-1)+v_2(b+1)+s-1=s+2=v_2(M)\).
Consequently \(K=(N-1)/M\) is odd. For prime \(N\) the unit orbit count
equals \(K\). With at least two distinct prime factors, \(\varphi(N)\)
is divisible by \(M^2\), so the count is even.

The size assumption excludes composite prime powers. The integer \(N\)
lies strictly between \((X-1)^2\) and \(X^2\). If \(N=q^e\) for a prime
\(q\) and \(e\ge3\), then \(q\equiv1\bmod3\), so
\(v_3(q-1)+v_3(e)=v_3(N-1)\ge L\). This gives \(q\ge1+F/e\).
Since \((1+F/e)^e\) increases with positive integer \(e\) by the binomial
expansion, we would have
\[
 N\ge(1+F/3)^3>F^3/27>F^2u^2>N.
\]
Thus the unit orbit count is odd exactly for primes in this subfamily.

Each interval \(jK+1,\ldots,(j+1)K\), \(0\le j<M\), contains precisely
\(\varphi(N)/M\) units. For any divisor \(d\mid N\), \(N/d\equiv1\bmod M\), so
\[
 \left\lfloor jK/d\right\rfloor=j(N/d-1)/M
 \qquad(0\le j\le M)
\]
by writing \(jK/d=j(N/d-1)/M+j(1-1/d)/M\). The count of multiples of
each \(d\) is therefore equal in all blocks. Inclusion-exclusion proves
the assertion. Computing this parity cheaply remains open. The root \(g\)
itself exists for composites as well.

## Reproducible checks and cost

Run **check.py** from this directory with Python 3.12 and python-flint.
The recorded output is in **result.json**.

- The cubic test agreed with FLINT on 1,005 inputs, including 117 primes.
- Fifteen small factorizations checked the order identities and orbit parity
  against the number of distinct prime factors, including cases outside the
  size condition. For \(N=6481\), enumeration checked all 135 orbits and
  counted units in every block.
- For \(s=19,\ t=149,\ D=524288,\ L=78118912\), the 128 odd \(w\) from
  1374619003989 to 1374619004243 give 100,000,001 decimal digits each.
  The bounds \((b-1)^{2D}<N<b^{2D}\) were checked at the extreme values
  with 192-bit Arb intervals. The lower bound follows from
  \((b-1)^D\le X-1\).
- Screening all 1,278 primes up to \(2^{36}\) congruent to 1 modulo
  6,291,456 eliminated 34 inputs. The output records one divisor for each.
  Six cases were cross-checked by powering modulo the product of the trial
  primes and taking a gcd. The [extended screen](../cubic-gain/proof.md)
  rejected 16 of those 94 inputs and left 78 through \(2^{46}\).

The first survivor has \(w=1374619003989\). The logarithm bounds give a
332,192,808-bit exponent \((N-1)/3\) throughout this sample. Ordinary
binary powering still takes 332,192,807 sequential modular squarings per
candidate, plus modular doublings. The sample measures small-factor screening
only. It establishes neither a full-size prime nor a reduction in the
estimated time to discovery.
