# Two complete sums and one binary alternating-run probe

Let \(p\ge5\) be prime and \(M=2^p-1\). The [quarter score](principal_mersenne_quarter.md)
gives the following half-interval sum, with zero sine contributing zero,
\[
 H(u)=\sum_{x=1}^{(M-1)/2}\operatorname{sgn}\sin(2\pi ux^2/M)
     =\sum_{d\mid M,\ d\equiv7\bmod8}(u/d)h(-d).
\]
Here \((u/d)\) is the Jacobi symbol for a unit u modulo M.
There is an exact test using H alone. A uniformly random unit passes
with probability \(2^{1-\omega(M)}\), where \(\omega\) counts distinct prime divisors.
The particular choice \(u=-3\) detects exactly the M with a divisor
prime congruent to two modulo three. Both conclusions allow repeated factors.

The test still needs complete sums. Its direct rotation implementation
reads up to \((M-1)/(2p)\) words, which is exponential in p.
The larger guaranteed absolute gap of the [six-sum score](principal_mersenne_quarter.md)
requires its additional terms. [Replay](principal_mersenne_cyclic_probe.py)

## Two-sum test

Form
\[
 X(u)=H(1)-(u/M)H(u)=
   \sum_{d\mid M,\ d\equiv7\bmod8}\big(1-(u/(M/d))\big)h(-d).
\]
Every term is nonnegative. A prime always gives zero. For zero at a
composite, each prime \(q\equiv1\bmod8\) dividing M must have
\((u/q)=1\), by taking \(d=M/q\). Any two distinct prime divisors
\(q,r\equiv7\bmod8\) must have equal symbols, by taking \(d=M/(qr)\).
Conversely these conditions suffice, because \(M/d\equiv1\bmod8\)
contains an even number of primes in class seven counted with multiplicity.
Since \(M\equiv7\bmod8\), there is at least one class-seven prime.
Of the \(2^{\omega(M)}\) equally likely sign patterns precisely two pass.
A composite M cannot be a prime power. Even exponents fail modulo eight,
and if \(M=v^e\) with odd \(e>1\), then \((v^e+1)/(v+1)>1\) is odd
and divides a power of two. Thus a random unit rejects every composite
with probability at least one half. A sampled nonunit with nontrivial
gcd already certifies compositeness.

By quadratic reciprocity \((-3/d)=(d/3)\), and \(M\equiv1\bmod3\).
Consequently
\[
 B=X(-3)/2=(H(1)+H(3))/2
   =\sum_{d\mid M,\ d\equiv23\bmod24}h(-d).
\]
A factor q equal to two modulo three gives a term at \(d=q\) if
\(q\equiv7\bmod8\), or \(d=M/q\) if \(q\equiv1\bmod8\).
The converse follows by factoring any contributing d.

The lowest bit can be read from alternating runs alone. An odd-length
alternating prefix contributes one mod two irrespective of the preceding
bit. Grouping such positions by maximal alternating blocks gives
\[
 B\bmod2=\sum_{\text{words}}\sum_{\text{blocks of length }L}
               \lceil L/2\rceil\bmod2
 =\sum_{\substack{q^e\parallel M\\q\equiv23\bmod24}}
               \lceil e/2\rceil\bmod2 .
\]
For the last equality, genus theory for odd negative discriminants gives
2-rank \(\omega(d)-1\) for the proper class group of discriminant \(-d\).
Thus only prime powers can contribute an odd class number. A power
equal to 23 modulo 24 has odd exponent and prime base in that class.
At p equal to 23 this bit is one even though the [first variable
quarter bit](principal_mersenne_quarter_lags.md) is zero.

## Complete cyclic evaluation

Take one representative of each nonzero orbit of x under multiplication
by \(\pm2^i\) and let \(y=x^2\bmod M\). Skip zero y. Every such orbit
has size \(2p\) and squaring permutes the p rotations up to sign.
Write \(w(y)\) for the popcount in p bits. The contributions to H(1) and B are
\[
 p-2w(y),\qquad p-w(y)-w(3y\bmod M).
\]
The latter can also be computed directly from alternating runs, with
no modular multiplication by a second multiplier. Read y from most
significant bit to least, cyclically. At position i write \(b_i\) for
the bit and \(A_i\) for the parity of the length of the alternating
prefix starting there, stopping just before the first repeat. Each
such prefix is finite because p is odd. Then the contribution to B is
\[
 \sum_{i=0}^{p-1}(-1)^{b_i}A_{i+1}.
\]
Indeed, put \(t=[2^i y]_M/M\), so its fractional expansion repeats
the word starting at i. The signs of \(\sin(2\pi t)\) and
\(\sin(6\pi t)\) agree precisely when \(\{2t\}<1/3\) or
\(\{2t\}>2/3\). Comparing the tail to the alternating expansions of
one and two thirds gives exactly \(A_{i+1}=1\).

The mask recursion \(A_i=1\oplus ((b_i\oplus b_{i+1})A_{i+1})\)
can be composed in parallel by doubling the span. All unresolved
positions vanish after \(\lceil\log_2 p\rceil\) stages. The two-popcount
version remains simpler when modular shift-and-add is available.

The ordinary quarter score also has a shifted sine form. Write
\(F(c)=\sum_{x\bmod M}\operatorname{sgn}\sin(2\pi(x^2+c)/M)\).
Then \(F(2^{p-2})=-1-4\Delta\), because \(2^{p-2}=(M+1)/4\).
The only possible endpoint discrepancy is \(4x^2=-1\bmod M\),
impossible since a prime divisor equals three modulo four.

## A second one-sum congruence

The class number \(h(-M)\) is divisible by \(p-2\). In the quadratic
order of discriminant \(-M\), 2 splits into coprime invertible prime
ideals. The element \((1+\sqrt{-M})/2\) has norm \(2^{p-2}\) and trace
one, hence generates the \((p-2)\)-th power of one prime above two.
A generator of a smaller positive power would have norm at most
\(2^{p-3}<M/4\), forcing it to be a rational integer. Such an integer
has equal valuations at the two primes, which is impossible.
Thus the ideal class has order \(p-2\). In particular
\[
 H(1)\equiv\sum_{d\mid M,\ d<M,\ d\equiv7\bmod8} h(-d)
                   \pmod{p-2}.
\]
A nonzero residue rejects M. The replay checks the modulus directly by
reduced forms through p equal to 31. For the rest of the table it uses
the proved congruence to omit the full discriminant. As an example,
\(M_{37}=223\cdot616318177\) passes the fixed ternary probe, while
\(h(-223)=7\) makes the second test reject it.

| p | H(1) modulo p−2 | B |
|---:|---:|---:|
| 11 | 3 | 3 |
| 23 | 5 | 5 |
| 29 | 20 | 1,787 |
| 37 | 7 | 0 |
| 41 | 21 | 99 |
| 43 | 37 | 154 |

These are all composite labels for prime exponents from 5 through 43.
The replay checks 62 local sign patterns, including eight additional
moduli. It compares ordinary popcounts, parallel alternating masks,
literal half-interval counting and class numbers for every prime
exponent from 5 through 23. At p equal to 23 there are 182,361 words
and \(H(1)=1559\). It checks the shifted sine identity for all odd
exponents from 3 through 17.

## A guaranteed contribution at the screened exponents

For the [16,944 verified divisors](principal_mersenne_quarter.md)
of the form \(q=26p+1\equiv23\bmod24\), the score B is at least 305.
The primes 2 and 3 split in discriminant \(-q\). Take one prime ideal
above each and consider products of their classes with signed exponents
\((a,b)\) satisfying \(4\cdot4^{|a|}9^{|b|}<8724150111\le q\).
The replay counts 305 such pairs. If two were equal as classes, the
difference exponents would give a principal integral ideal after
replacing negative powers by positive powers of the conjugate ideals.
Its norm would be \(2^{|a-c|}3^{|b-d|}<q/4\). A generator would have
to be rational, contradicting unequal valuations at a conjugate pair.
Thus \(h(-q)\ge305\). The replay checks all pairwise norm bounds and
the first three explicit divisors. This is a lower bound using already
verified divisors. The full scores at prize size remain unevaluated.

~~~sh
rtk proxy nice -n 19 env OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B principal_mersenne_cyclic_probe.py
~~~
