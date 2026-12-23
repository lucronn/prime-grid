# How much can simultaneous small orders certify?

I used 20 real cyclotomic fields together on a reduced batch of
14 [Pell labels](grid_pell_six.md). Four overlapping norms certified
the one prime, **1,826,475,293,413**. At prize size, I tested whether
any of the 33,554,432 labels could collect **33,554,432 bits of odd
order** by combining arbitrary prime powers up to \(2^{32}\).
The screen found no such position, with false clearance probability
below \(2^{-184}\) under independent uniform draws. A separate
deterministic argument limits the number of possible exceptions to
194. [Replay](grid_pell_normmixed.py)

## A collective certificate

Use \(N=1-44b^2+21296b^6,\ b=2^su\). For the reduced test take
\(s=0,\ u=1+10i,\ 0\le i<14\). Put
\[
 M=\prod_i N_i,\qquad D=\operatorname{lcm}_i(N_i^2-1).
\]
Use every prime \(17\le q\le320\) dividing D. For each of the traces
\(t=3,4\), let \(V_e(t)=z^e+z^{-e}\) with \(z+z^{-1}=t\). Compute
modulo M the integer
\[
 A_q=\prod_{t=3,4} F_q(V_{D/q^{v_q(D)}}(t)),\qquad
 F_q(x)=1+\sum_{j=1}^{(q-1)/2}V_j(x).
\]
This is the product of two real cyclotomic norms. In fact \(F_q\)
is the monic minimal polynomial of \(\zeta_q+\zeta_q^{-1}\), by
multiplying the geometric sum by \(z^{-(q-1)/2}\). The algorithm
uses \(V_{ab}=V_a\circ V_b\) to share the first exponentiation at
each trace. The common exponent removes all the selected prime powers
from D and is 868 bits, against 659 bits for M.

Keep a match at i when \(N_i\mid\gcd(M,A_q)\) and \(q\nmid N_i\).
Every prime p dividing such a label is \(\pm1\bmod q\). To see this,
take a root z of \(z^2-xz+1=0\) over \(\mathbf F_{p^2}\) at a zero x
of \(F_q\). The geometric sum forces z to have exact order q, since
\(p\ne q\). Frobenius either fixes it or inverts it. This implication
applies to a composite label even when distinct factors match different
traces. The chosen exponent helps obtain matches because at a prime
label the initial order divides \(N_i^2-1\), and an order containing q
exactly once becomes q. The test can miss primes in other batches.

At \(u=21\) the matches were \(17,89,109,313\), with signs \(-,+,+,+\).
Enumerating all 16 possible sign combinations modulo 51,619,021 gives
2,841,413 as the smallest allowed integer above one. Its square exceeds
the label, proving primality. FLINT independently found the same sole
prime. This uses [mixed-sign Lucas orders](principal_lucas_orders.md)
in an aggregate. Building the shared exponent still scales with the batch.

## A deterministic restriction on sharing

Let \(L_i\) be the odd part of
\(\gcd(N_i^2-1,\operatorname{lcm}(1,\ldots,2^{32}))\) on the actual grid.
This includes all odd orders for a prime label from any number of real
cyclotomic conductors with prime powers at most \(2^{32}\). It even
allows the signs at the different prime powers to vary independently.
For an element norm equal to the product of distinct grid positions,
a prime label occurs to exponent one. Indeed the ratio between any two
labels is below six and all prime divisors exceed six. At this prime the
residue degree of the field must divide the exponent, also for rational
elements. Unramified splitting in the real cyclotomic field again forces
the sign condition. Additional multipliers divisible by the prime label
can change its exponent.

Set \(X=22\cdot2^{2s},\ a=u_i^2,\ b=u_j^2,\ D_0(y)=(y^2-1)(y^3-y+1)\).
Then \(N_i^2-1=4XaD_0(Xa)\). For distinct i and j, the odd gcd of
\(N_i^2-1,N_j^2-1\) divides
\[
 11ab\operatorname{Res}_T(D_0(aT),D_0(bT)).
\]
Indeed the resultant is an integral polynomial combination of the two
polynomials, and the only odd factor in X is 11. It is nonzero since
distinct roots of \(D_0\) have no positive rational ratio. The cubic has
one irrational negative real root and two nonreal conjugates, and the
other roots are \(1,-1\).

Both a and b are below \(2^{61}\). The ten by ten Sylvester determinant
has at most \(10!\) terms, each homogeneous of degree 25 in a and b
(subtract the row shifts from the column indices). Coefficients in each
product are bounded by \(2^{10}\). Thus even the unrestricted shared
odd part is below \(2^{1683}\).

If k positions all satisfy \(L_i\ge 2^T\), the bit logarithm of their
LCM is at least \(kT-1683\binom{k}{2}\), by subtracting pairwise
overlaps. It is at most \(32\pi(2^{32})\) since each prime contributes
at most 32 bits. Taking the first k giving a contradiction yields

| T | Maximum such positions |
|---:|---:|
| 33,554,432 | 194 |
| 88,132,874 | 73 |
| 110,730,871 | 58 |

## Testing all positions for an exception

There are 6,542 primes through 65,536. Allow each one 32 bits including
all its powers in the LCM. Every larger prime can occur only once in
that LCM. If \(L_i\ge 2^{33554432}\), at least 1,042,034 of the
203,273,679 primes in \((65536,2^{32}]\) must divide \(N_i^2-1\).
Both prime counts are computed by a floor-quotient sieve.

Draw 32,768 primes independently with replacement by rejection from
uniform odd 32-bit words. For each q, solve \(N_i^2-1=0\bmod q\) in
u. Direct substitution checks every root and the degree of the gcd
with \(u^q-u\) checks completeness. Translating each root to an index
progression marks every matching position. The test clears the grid
if every position receives at most five marks.

At any position meeting the threshold, the hit count H is binomial
with success probability \(p\ge1042034/203273679\). Markov's inequality
applied to \(32^{-H}\) gives
\[
 \Pr(H\le5)\le 32^5(1-31p/32)^{32768}
 \le 2^{25}\exp(-31p\cdot32768/32).
\]
Even summing over \(2^{25}\) positions gives less than \(2^{-184}\).
The probability concerns the random screening procedure on fixed
integers and uses no assumption on prime density in the grid.

The first run marked 12,870 positions once and two positions twice.
The SHA-256 of the sampled primes as little-endian 32-bit words was

~~~text
aca175c21e0032af8a2f537c54504395cb9d3a852f0cd98079d366f110db6b8e
~~~

It used 3.04 CPU seconds. A fresh independent replay took 3.03 CPU
seconds and marked 14,048 positions once and five positions twice.
Its sample digest was

~~~text
88abd6113315149a2d5459d2ee85dedea1f2de80e3cf5519eb600c03536cf3af
~~~

This checks the supply of small odd orders. Larger prime powers, the
[large dyadic field](grid_pell_normlift.md), and proofs requiring much
less combined order remain separate possibilities.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_pell_normmixed.py
~~~
