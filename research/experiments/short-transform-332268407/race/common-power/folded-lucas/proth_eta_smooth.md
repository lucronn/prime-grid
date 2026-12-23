# A shared smooth-order screen and two local quotient digits

The [first inverse interval](proth_eta_erasure.md) left 5,429,740
labels. A bounded search for primes with smooth \(q-1\) proves
**24 more composites**, all in the target prefix. This leaves
**5,429,716** labels overall and **5,265,094** in the prefix.
The [replay](proth_eta_smooth.py) derives the updated mask in memory.
The reduction is 0.000442% of the starting list.

## One order for all labels

Write \(m=332192807,\ h=2+3t,\ n=1+2^m h,\ 0\le t<2^{26}\).
Set \(E=\operatorname{lcm}(1,\ldots,47)=442720643463713815200\).
Since \(-h=2^{-m}\bmod n\),
\[
 \gcd(n,(-h)^E-1)=\gcd(n,2^{mE}-1).
\]
This is a common Pollard \(p-1\) exponent. We can recover some of
its factors without taking a power modulo any full-size input.

Enumerate the 178,187 even divisors \(2^{30}<d<2^{40}\) of \(2mE\).
Exactly 28,612 give a prime \(q=d+1\). If \(d\mid mE\), then
\(2^{mE}=1\bmod q\) by Fermat's theorem. Otherwise \(v_2(d)=6\)
since \(v_2(mE)=5\). Thus \(q=1\bmod8\), so \((2/q)=1\) and
\(2^{d/2}=1\bmod q\). Again \(2^{mE}=1\bmod q\).

Each \(q\) has at most one possible \(h\), the least positive
residue of \(-2^{-m}\bmod q\), because \(h<2^{28}<q\). Check the
residue modulo 3, the label range and the current mask. Every hit
has a proper prime divisor \(q<n\).

| Disjoint order condition | New labels |
|---|---:|
| \(d\mid E\) | 16 |
| \(d\mid mE,\ d\nmid E\) | 2 |
| \(d\mid 2mE,\ d\nmid mE\) | 6 |

The order of 2 can divide \(mE\) even for \(q-1\nmid 2mE\).
Such divisors and larger primes remain outside this enumeration.
The 40-bit bound applies only to the specified divisors.

## Verification modulo the square of each factor

For each hit compute
\[
 f=\frac{2^{mE}-1}{q},\qquad g=\frac{(-h)^E-1}{q},\qquad c=\frac nq
 \pmod q
\]
by reducing the numerators modulo \(q^2\) before division. The identity
\[
 (1+qf)(1+qg)=(1-n)^E\bmod q^2
 \quad\Longrightarrow\quad f+g=-Ec\bmod q
\]
checks the cofactor against the two quotient digits. All three
residues were nonzero for all 24 hits. In particular, each recorded
prime divides its label exactly once. For \(t=658143\), the factor
is \(1185532877\) and \((f,g,c)=(345956226,1058946500,585507450)\).
The largest factor is \(63661281217\) at \(t=58330355\).

The replay uses FLINT primality tests and \(h=q-(2^{d-m}\bmod q)\).
A separate in-memory check built
divisors by successive prime-power products and tested primality
by Miller–Rabin at bases \(2,3,5,7,11,13,17\), deterministic in
this range. It matched the prime count and every hit. Both direct
inversion and positive powering verified the factor congruences.

In increasing \(q\) order, the SHA-256 for little-endian records
of \(t,q\) in 32 and 64 bits is
`2548a49756dcc7bd8d783014299d1db73f8c9f4b68243a31fbfdff9e45d9606c`.
Appending \(f,g,c\) as three 64-bit fields to each record gives
`c741c701ebafb139ea5cb48d613f764d6b186e301a6d0927d7a5c48cbd4fa563`.
The updated mask from `smooth_mask()` has SHA-256
`f4633350133571c6e394c4d4d1f78388720d625c0b95856e1970dea2019943db`.

## What the dyadic digits reveal

For any odd base \(a\), put \(c_s=(a^{2^s}-1)/2^{s+2}\) for \(s\ge1\).
The first value is integral since \(a^2=1\bmod8\). Squaring gives
\(c_{s+1}=c_s+2^{s+1}c_s^2\). For \(2\le b\le m\),
\[
 \frac{a^{n-1}-1}{2^{m+2}n}=h c_{b-1}\bmod 2^b .
\]
Indeed \(c_m=c_{b-1}\bmod 2^b\), the linear term of
\((1+2^{m+2}c_m)^h\) suffices, and \(n=1\bmod 2^b\).
Division by the odd \(n\) is valid in the 2-adic integers even when
the rational quotient has a denominator.

At \(a=3,\ b=64\), one 129-bit modular power gives
\(c_{63}=12299856942547122749\bmod 2^{64}\) for the entire list.
Every prime in the progression \(n\bmod 2^{m+b}\) has the same
normalized digits for every odd base. Such primes exist by Dirichlet's
theorem, and the conclusion still holds on imposing \(n\bmod3\).
At 64 bits the factor is odd, so the digits even recover \(h\) in
the short multiplier range. They supply exactly a relabeling of that
known input. The matching primes need only lie in the larger
progression.

~~~sh
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_eta_smooth.py
~~~
