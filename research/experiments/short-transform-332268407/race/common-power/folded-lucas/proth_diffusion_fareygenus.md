# Limits of polynomial Jacobi signs for the first norm layers

Use the [quadratic pool](proth_diffusion_fareypool.md)
\(s=3073+6t,\ 0\le t<2^{26},\ S=2^u s,\ n=1+58S^2\),
with target \(U=166\,096\,403\). A fixed finite list of Jacobi
symbols \((F(S)/n)\) for integer polynomials \(F\), even combined
with fixed residue classes of \(u\) and a fixed trial sieve, admits
arbitrarily large exponents with all of any prescribed finite
number of initial raw and unitary parity layers zero, for every
signature attained at \(u\ge62\). Thus those features alone cannot
certify an odd low layer uniformly in this family. This result
concerns varying \(u\). It leaves open formulas specialized to a
single \(U\), increasing moduli and statistical forecasts.
[Replay](proth_diffusion_fareygenus.py)

## Counting the first layer

Write \(\chi_4(d)=(-1)^{(d-1)/2}\) for odd \(d\).
By the [phase calculation](proth_diffusion_fareyphase.md), layer
zero corresponds to odd \(c\) in \(d=g b^2+(58/g)c^2\),
\(g\in\{1,29\}\), \(b\) odd. Equivalently \(d\equiv3\bmod4\).
Both complementary divisors have this sign, and \(n\equiv17\bmod24\)
is nonsquare. The number of unordered pairs in the raw layer is
\[
 \frac{\tau(n)-\sum_{d\mid n}\chi_4(d)}4,\qquad
 \sum_{d\mid n}\chi_4(d)=
 \prod_{p^e\parallel n,\ p\equiv1\bmod4}(e+1)
 \prod_{p^e\parallel n,\ p\equiv3\bmod4}[2\mid e].
\]
In the unitary version one chooses a subset of the maximal prime
powers. If any such power has negative sign, half the subsets have
negative sign. Pairing complements gives odd parity exactly when
there are two maximal prime powers and both are three modulo four.

In particular, \(P\equiv1\bmod4\) prime with \(P\parallel n\)
and \(n/P\) nonsquare forces **both first parities to vanish**.
For the raw count, if any negative prime has odd exponent, at
least two do because \(n\equiv1\bmod4\). Along with \(P\) this
makes \(8\mid\tau(n)\) while the character sum vanishes.
Otherwise at least two positive primes have odd exponent, by the
nonsquare condition on \(n/P\). Their factors supply four, and
\(\prod_{p^e\parallel n,\ p\equiv3\bmod4}(e+1)-1\) is even.

## Reducing any fixed polynomial

For \(u\ge3\) one has \((58/n)=1\) by reciprocity since
\(n\equiv1\bmod8\) and \(n\equiv1\bmod29\).
Multiplying a degree \(k\) polynomial by \(58^{\lfloor k/2\rfloor}\)
and using \(58S^2\equiv-1\bmod n\) gives an integer linear
polynomial with the same symbol. If both coefficients vanish,
the symbol is zero. Otherwise write this polynomial as
\(h(a+bS)\), \(h>0,\ \gcd(a,b)=1\).
The content contributes \((n/h_{\rm odd})\), where the subscript
takes the odd part.

Set \(m=a+bS,\ D=b^2+58a^2,\ d=D_{\rm odd}\).
Because \(\gcd(b,m)=1\) and \(b^2n\equiv D\bmod m\), reciprocity
gives \((m/n)=(D/|m|)\) in Kronecker notation for \(m\ne0\).
An even \(m\) forces \(b\) odd, \(a\) even and \(D\equiv1\bmod8\),
so the powers of two in the denominator make no difference.
For signed \(m\) the resulting small-modulus formula is
\[
 \left(\frac{m}{n}\right)=
 \left(\frac{m}{d}\right)
 (-1)^{[d\equiv3\bmod4][m\equiv3\bmod4]+
       [2\mid D][m\bmod8\in\{3,5\}]} .
\]
Here \(4\nmid D\). When \(m=0\), primitivity forces \(b=\pm1\)
and \(D=n>1\), so the same formula gives zero. Thus only the
residues of \(S\) at the odd primes dividing \(hD\) are needed,
since \(S\equiv0\bmod8\). This includes symbol zeros. A fixed
rational function with invertible denominator reduces likewise by
multiplicativity.

## Preserving signatures while zeroing layers

Fix the label and an initial \(u_0\ge62\). At each step increase
\(u\) by a positive multiple of all of the following integers.

* The prescribed periods for \(u\).
* The orders of two at every odd signature prime and every odd
  trial prime through the fixed cutoff.
* The orders of two modulo \(p^{e+1}\) for each
  \(p^e\parallel n_{\rm old}\).

These conditions preserve the symbols, trial results and all old
prime valuations. Thus \(n_{\rm new}=n_{\rm old}M\) with \(M>1\)
coprime to \(n_{\rm old}\). The [Pell argument](proth_diffusion_fareypell.md)
proves \(M\) is nonsquare. Indeed if \(n=qr^2\) with \(q\) squarefree,
then \(2n-1+2rS\sqrt{58q}\) is the exact positive norm-one generator
for every \(u\ge62\) and \(s<2^{29}\) in the pool. A square \(M\)
would give two different generators of the same positive norm-one
group. Hence each step adds a prime with odd valuation.

To zero the first \(H\ge1\) layers, gather at least \(2^{H+1}\)
odd-valuation primes and take \(u\ge H+1\). For layer \(j<H\) use
the cyclic exponent \(\ell(p)\) of the phase calculation in
\(\mathbf F_2[X]/(X^{2^{j+2}}-1)\).
Each \(p^e\parallel n\) with \(e\) odd contributes a factor
vanishing at \(X=1\) to each product, respectively
\[
 \prod_{p^e\parallel n}\sum_{i=0}^e X^{i\ell(p)},\qquad
 \prod_{p^e\parallel n}(1+X^{e\ell(p)}).
\]
Both products are divisible by
\((X+1)^{2^{j+2}}=X^{2^{j+2}}-1\). In particular the coefficient
of \(X^{2^j}\) is zero in both cases, which by complementation
is the required pair parity. Further steps preserve the conclusion.
This is an existence proof. The periods in the construction can be
enormous and involve the old factors.

## Opposite answers at the same label

At \(t=56\,781\,186,\ s=340\,690\,189\), compare \(u=179\)
and \(U=166\,096\,403\). Both pass the sieve through \(2^{17}\)
and agree on exactly 359 low bits of \(n\). All 49 tests
\((a+bS\,/\,n)\) for \(-3\le a,b\le3\) agree, including
degenerate cases. More generally any reduced symbol whose odd
signature primes divide \(2^{166\,096\,224}-1\) agrees, because
the two \(S\)'s coincide at those primes.

* At \(u=179\) the 421-bit number factors as \(154\,579\) times a
  distinct prime. FLINT verifies both primes, each three modulo
  four. Both first parities are one.
* At \(U\) the prime \(P=145\,829\) is one modulo four.
  \(n\bmod P^2=130\,962P\) and \((Pn)^2\equiv-1\bmod5\).
  Thus \(n/P\) is nonsquare since \(Pn=P^2(n/P)\). Both first
  parities are zero.

The exploratory search combined opposite label residues by CRT
for pairs of primes between \(2^{17}\) and \(2^{18}\), checked
the small signs and then verified factors and sieve membership.

## Trial-factor check across the target pool

Intersecting the two progressions at \(P=145\,829\) with the
original sieve gives the following counts.

| First label | Hits before sieve | Survive sieve |
|---:|---:|---:|
| 42,490 | 460 | 130 |
| 53,705 | 460 | 132 |

All 262 survivors have \(P\parallel n\) and nonsquare cofactor
witnessed at a prime through 29. The replay checks each original
trial prime again on each survivor using the multiplier-29
polynomial and positive modular powers. These ordinary trial factors
exclude 262 of the original 19,616,945 labels. They can overlap
later sieves. No end-to-end acceleration follows from this count.
SHA-256 of the sorted indices as four-byte little-endian integers

~~~text
022bb42782f63d9fcbfc273ba07781860d85703505da1ed20a0af95593839cc6
~~~

The replay compared 12,500 direct polynomial symbols, including
202 zeros, and counted both layers on 192 small labels with
35 odd raw and 34 odd unitary results. The final low-priority
one-thread M4 run used 0.8212 internal CPU seconds, 2.12 elapsed
seconds, 1.14 user seconds, 0.16 system seconds and 50,610,176
peak resident bytes. Five exploratory collision searches used
0.1110, 0.2044, 0.0823, 0.7893 and 0.4227 internal CPU seconds,
plus additional diagnostics. GPU and Colab usage was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_fareygenus.py
~~~
