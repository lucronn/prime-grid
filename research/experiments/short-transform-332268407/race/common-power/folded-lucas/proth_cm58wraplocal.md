# What low binary digits reveal about the common power

Consider the [shared exponent construction](proth_cm58wraplcm.md),
with \(M=332192807,\ s_i=3073+6i,\ k_i=29s_i^2,\ n_i=1+2^M k_i\)
and \(0\le i<2^{26}\). Put
\[
 F(d)=\frac{1+3^{d2^{M-1}}}{2},\qquad
 D=29\left(\prod_{5\le p\le Y}p^{\lfloor\log_p(402656251)\rfloor}\right)^2
\]
with \(p\) prime. For selected live labels with \(k_i\mid D\),
the desired product \(G\) is the GCD of \(F(D)\) with the product
of those \(n_i\). The factor two removed from the power has no
effect on this odd GCD. [Replay](proth_cm58wraplocal.py)

| \(Y\) | Bits in \(D\) | Selected labels | \((F(D)-1)/2^M\bmod2^{64}\), hexadecimal |
|---:|---:|---:|---:|
| 71,341 | 264,771 | 4,968,938 | 081504986652fd11 |
| 169,657 | 547,541 | 5,923,746 | e0de874281237e21 |

**For either exponent**, no product or quotient of the form
\[
 \prod_{d\mid D}F(d)^{w_d},\qquad w_d\in\mathbb Z,\quad |w_d|\le2^{284},
 \tag{1}
\]
agrees in its low \(M+548000\) bits with **any** nonempty product
\(\prod_i(1+2^M b_i)\) of positive integer coefficients with
\(B=\sum_i b_i<2^{150}\). This includes every possible nonempty
\(G\), since the whole list has \(\sum k_i<2^{89}\). Even using
each integer coefficient below \(2^{63}\) once gives \(B<2^{125}\).
The statement includes any single cyclotomic component
\(\Phi_{2^M d}(3)\) for \(1<d\mid D\), by Möbius inversion.

## Formal lifting and exact collisions

Every prime divisor \(p\) of \(F(d)\) for odd \(d\) has the
order of 3 modulo \(p\) equal to \(2^M e\) with \(e\mid d\).
Therefore all divisors are in \(1+2^M\mathbb Z_2\). This is a
group of units. For **every** proposed \(G\) the quotient \(F(D)/G\)
has a unique compatible lift at every binary precision, with
the same congruence restriction. In the formal series ring,
\(\prod_i(1+b_i X)\) likewise has constant coefficient one and a
formal inverse. There is no failed lift witnessing a wrong subset.

At any finite precision \(M+t\), even requiring a remaining
ordinary prime cofactor congruent to one modulo \(2^M\)
leaves every subset possible under those local conditions alone.
Dirichlet's theorem gives arbitrarily large primes in the odd
residue class \(F(D)G^{-1}\bmod2^{M+t}\). This argument uses
only the congruences on the cofactor.

There are also collisions between genuine powers. For distinct
positive odd \(d,d'\), lifting the exponent gives
\[
 \nu_2(F(d)-F(d'))=M+\nu_2(d-d').
\]
Take \(D'=D\pm2^t>0,\ t\ge1\). Through \(t\le
\operatorname{bitlength}(D)-2\) a sign always preserves bit length.
Since \(\gcd(D,D')=1\), the GCD of the two powers after adding
one and dividing by two is precisely \(F(1)\), by the ordinary
GCD formula for odd powers plus one. Consequently the quotients
\(F(D)/F(1)\) and \(F(D')/F(1)\) are coprime despite sharing
\(M+t\) low bits. Among selected labels, hits whose order has
odd part greater than one disappear. This comparison changes
the odd exponent and can lose the premise \(k_i\mid D'\).

Alternatively keep \(D\) and vary the base \(x\). Impose
\(x=3\bmod 2^{t+2}\), preserving \(M+t\) low bits after division by
two. By the Chinese remainder theorem, simultaneously impose
\(x=3\bmod n_i\) at any desired subset of selected prime labels
and \(x=1\bmod n_i\) at the other selected primes. Every subset
occurs. Composite labels still give no factor by the order
argument in the shared exponent construction.

## Fixed-base, fixed-exponent certificate for (1)

Use the 2-adic logarithm and put
\[
 \lambda=\log(9)/8,\quad T=548000,\quad R=2^T .
\]
The 2-adic exponential for \(3^{d2^{M-1}}\) has argument
\(2^{M+1}d\lambda\). All terms of degree two and higher are
divisible by \(2^{2M+1}\), since \(\nu_2(j!)\le j-1\). Hence
\[
 F(d)\equiv 1+2^M d\lambda\pmod{2^{2M}},\qquad
 2^{-M}\log F(d)\equiv d\lambda\pmod{2^{M-1}}.
\]
Comparing (1) to the proposed sparse product through \(M+T\)
bits requires \(A\lambda=B\bmod R\), where
\[
 A=\sum_{d\mid D}w_dd,\qquad
 |A|\le2^{284}\sigma(D)\le2^{284}D(1+\ln D)<2^{547845}.
\]

Take \(u=\lambda^{-1}\bmod R\) in \([0,R)\), and
\[
 \begin{aligned}
 p&=705695137160481819666176536567358462342704954,\\
 q&=11792618603594185325120208563361647326656659957,\\
 e&=qu-pR .
 \end{aligned}
\]
The integer checks give \(q\) odd, \(\gcd(p,q)=1\),
\(2^{150}<q<2^{154}\), and \(|e|<2^{547846}\).
The necessary congruence forces \(qA-eB=0\bmod R\), but
\[
 |qA-eB|<2^{547999}+2^{547996}<R .
\]
Equality over the integers forces \(q\mid B\) because
\(\gcd(q,e)=1\), impossible for \(0<|B|<2^{150}\).

More generally, for integer polynomials \(P,Q\) in the \(F(d)\)
with \(P(\mathbf1)=Q(\mathbf1)=c\ne0\), a ratio recovering the
prefix must satisfy the same relation with
\[
 A=\sum_{d\mid D}d\,\partial_d(P-Q)(\mathbf1),\qquad B'=cB.
\]
This follows by expanding the cross-multiplied identity through
first order. The obstruction holds whenever \(|A|<2^{547845}\)
and \(0<|B'|<2^{150}\).

These results concern local lifting and direct reconstruction of
the sparse product by the specified expressions. They leave open
using odd-modulus information, singular ratios with a vanishing
denominator at \(\mathbf1\), other readouts or larger coefficients.
In fact \(F(1)\) generates the group of residues equal to one
modulo \(2^M\) at every finite binary precision, by
\(\nu_2(F(1)-1)=M\) and lifting the exponent. A sufficiently large
power can match any desired prefix once it is known.

## Independent verification

Two expansions give the same inverse to all 548,000 bits.
\[
 \lambda=\frac15\sum_{j\ge0}\frac{(16/25)^j}{2j+1}
         =5\sum_{j\ge0}\frac{(-80)^j}{j+1}.
\]
The first comes from the odd part of the logarithm series at
\(4/5\), since \((1+4/5)/(1-4/5)=9\). Its first 137,000 terms
suffice. The second uses \(\log(81)/16\) and a separate integer
summation with factorial denominator. For \(j\ge137005\),
\(4j-\lfloor\log_2(j+1)\rfloor\ge548003\).
The inverse as 68,500 little-endian bytes has SHA-256
~~~text
f414ba3f8c2cf775633dd3d16cc36d6731a014bdfb28bc4b90597ec72047968f
~~~

The replay checks both exponent hashes against the earlier
construction and 99 direct small-power or modular controls.
With \(M=127\) and the first twelve labels, let \(D\) be the LCM
of their \(k_i\). Both \(D\) and the chosen \(D'=D\pm2^{272}\)
have 274 bits. Their values of \(F\) agree for exactly 399 low
bits. The first GCD selects indices 8 and 11, verified by FLINT.
The second GCD and the GCD for \(F(1)\) are one. Varying the base
at fixed \(D\) realized all four subsets with the same 399 bits.

The final replay took 1.43254 internal CPU seconds, 3.56 elapsed,
and 69,222,400 peak resident bytes on one low-priority CPU thread.
Earlier trials were additional. GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint --with numpy --python 3.12 python -B proth_cm58wraplocal.py
~~~
