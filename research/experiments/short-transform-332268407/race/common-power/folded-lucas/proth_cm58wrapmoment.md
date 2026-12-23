# Three approximate counts can screen an entire size interval

For any subset of either multiplier band below, **three
positive counts to 5% relative error** suffice to decide whether
the subset contains a prime. A second calculation on the entire
pool recovers the locations of up to twelve primes from valuations
and 345 low bits of odd parts. Neither calculation requires naming
or weighting the individual candidates inside the count.

Computing the counts economically remains open. The first method
found the correct 37 primes among 64 small numbers starting without
factors, in 5.712 CPU ms versus 0.037 ms for Proth. The
[bit-length variant](proth_cm58wrapbitlength.md) reduces the three
evaluations to one estimate of the size of a related count.
[Replay](proth_cm58wrapmoment.py)

## Counting the common idempotents

Let \(P\) be the product of any chosen labels, \(d\ge1\), and
\(g=\gcd(P,x_1,\ldots,x_d)\) for a tuple of residues modulo \(P\).
There are \(2^{\omega(g)}\) solutions of \(y^2=y\bmod g\), counting
one solution for \(g=1\). This follows by independent choices of
zero or one on each maximal prime power. Define
\[
 W_d(T)=\sum_{x\bmod P} T^{\omega(g)}
       =\prod_{p^a\parallel P}p^{d(a-1)}(p^d-1+T).
\]
Here \(x\) ranges over all \(d\)-tuples. To get the product,
at each prime there are \(p^{d(a-1)}\) tuples all of whose
entries are multiples of \(p\). When \(T=2^b\) the weight is
the number of ordered lists of \(b\) idempotents modulo \(g\).

For a calculation starting without factors, list the divisors of
\(P\) by a sweep to its square root. For each divisor \(g\) in
decreasing order subtract the sizes of previously counted classes
at multiples of \(g\) from \((P/g)^d\). The number of idempotents
is the number of divisors \(v\mid g\) with \(\gcd(v,g/v)=1\).
The replay uses this method on individual coprime moduli, then
multiplies their counting polynomials to obtain the group counts.

## Real estimates with a margin

Use the [current pool](proth_cm58wrapkernel.md) with
\(n_i=1+k_i2^M,\ k_i=29(3073+6i)^2,\ M=332192807\).
There are \(N=11186716\) live labels, all prime factors greater
than \(B=948967414>2^{29}\). For \(l=28,46\) group multipliers
in \([2^l,2^{l+18})\). Let
\[
 L=2^{3(M+l)},\quad T=2^{27}L,\quad U=2^{54}L,\qquad
 R=\frac{W_3(T)^2}{W_3(L)W_3(U)} .
\]
Each distinct prime contributes
\(f(z)=(z+T)^2/((z+L)(z+U))\), \(z=p^3-1\). This is at most
one, decreasing to its minimum at \(T\) then increasing. A prime
label gives \(L\le z\le U\), so
\[
 R\le f(L)=f(U)=\frac{(1+2^{27})^2}{2(1+2^{54})}.
\]

For a composite label, split it into two factors each exceeding
\(B\), so each factor is at most \(n_i/B\). In either group the
sum of cubes of the distinct primes is at most the cube of their
product. Thus \(\sum_{p\mid n_i}p^3\le2(n_i/B)^3\). Since
\(1-f(z)\le z/L\), in a group with no primes
\[
                  R\ge1-2N\,2^{-33}.
\]
With arbitrary independent or correlated errors of at most 5%
per count, the computed ratio is below 0.611 for a prime present
and above 0.816 for none. The decision threshold is 0.7.

## A second readout using valuations

The labels need only be distinct for this version. Use
\(W_1\) and write \(v(z)=\nu_2(z)\). A prime label is private
since a different label divisible by it would have quotient
\(1\bmod 2^M\) smaller than \(2^M\). For every proper prime
divisor of a label, \(r=v(p-1)\le\lfloor(M+63)/2\rfloor\).
Indeed both \(p\) and its cofactor are one modulo
\(2^{\min(r,M)}\) and their product is less than \(2^{M+63}\).

Set \(D=345\) and use the reference \(T_0=2^{M-D}\). At this
reference and every \(T\) divisible by \(2^M\), each proper
prime contributes the same valuation and the same odd part
modulo \(2^D\), since \(M-D-r\ge D\). Each prime label contributes
valuation \(M-D\) at the reference with odd part \(1\bmod2^D\).
At \(T=2^M\) its valuation is \(M+1\) since \(k_i=5\bmod8\).
Therefore the exact number of primes is
\[
 h=\frac{v(W_1(2^M))-v(W_1(T_0))}{D+1}.
\]
When \(1\le h\le12\), let \(y_i=(k_i-5)/8\). Evaluate at
\(T_j=(8j-5)2^M\) for \(1\le j\le h\). For each prime label
the local factor is \(2^{M+3}(j+y_i)\). Thus
\[
 \frac{W_1(T_j)}{W_1(T_0)\,2^{h(D+3)}}
  \equiv F(j)=\prod_{i:\,n_i\ {\rm prime}}(j+y_i)\pmod{2^D}.
\]
Cancel powers of two before inverting odd denominators. The
quotient has nonnegative valuation. At most \(h+2\) evaluations
of the same polynomial suffice. For larger \(h\) the count is
still exact.

Subtract \(X^h\) and use Lagrange interpolation on \(1,\ldots,h\).
Each denominator divides \((h-1)!\) up to sign, so the maximum
loss is \(\nu_2(11!)=8\) bits. To split the roots recursively
substitute \(2X+b\) for each possible next low bit \(b\).
The common valuation of the polynomial coefficients increases
by the number of roots with that bit in the current branch.
For each such linear factor the substitution contributes exactly
one power of two and a new monic linear factor. Every other
factor reduces to the constant one modulo two. Products of
nonzero polynomials over the binary field are nonzero. Remove
the common power and recurse on branches with positive loss.
The worst total loss in 28 levels is \(28h\le336\), leaving
at least one bit.

Each recovered \(-y_i\bmod2^{28}\) determines
\(s_i^2=(3073+6i)^2\bmod2^{31}\) since 29 is odd. For odd
\(s,s'\) exactly one of \(s-s',s+s'\) has valuation one
when they differ. For equal squares modulo \(2^{31}\) the
other must be divisible by \(2^{30}\). The admissible values
are positive and smaller than \(2^{29}\), so \(s=s'\).
The replay lifts the square roots one bit at a time and
retains the sole valid index.

## Cost and checks

The [uniform row bound](proth_cm58wrapkernel.md) gives
\(\sum_{p\mid P}1/p<1.14\). A uniform triple has
\(\Pr(g>1)\le\sum_{p\mid P}p^{-3}<1.266\cdot10^{-18}\).
Unless one of the triples encounters a nonunit the three direct
sample averages all return one after normalizing by \(P^3\).
The resulting ratio always misses any primes. The 345-bit
calculation separately needs the valuations themselves.
For the full live list, every valuation input above is divisible
by at least \(2^N\), since every label contributes a distinct
prime. Reading a fixed 345-bit suffix would give all zeros.

* Direct tuple counting, the divisor sweep and the prime product
  agreed in 436 checks including prime powers.
* With a sieve through 64 on five reduced exponents, the 64-label
  test used 111 group decisions. It used the smaller interval
  \(64\le k<256\), with exponents spaced by 3 in the three
  evaluations. All decisions agreed with Proth and FLINT.
* At exponent 67, 16 selected inputs met the actual factor cutoff.
  All 510 nonempty subsets within the two bands were classified
  correctly. Factoring and evaluating both groups took a median
  87.295 ms, against 0.193 ms to test all inputs by Proth.
* At exponent 791, 13 Proth primes and two composites sharing
  37 checked each count from zero to thirteen. The proper prime
  factors here have \(v(p-1)=2\), sufficient for this smaller
  exponent. A further 48 planted sets used a background term
  exactly at the precision boundary. An independent check used
  51 planted sets including a pair differing first in bit 28.
  These tests supply the prime factors or simulated count values
  to exercise the decoder.
* A separate implementation also checked 45 literal tuple cases
  and the eight extreme combinations of the three 5% errors.
  The full replay used 2.223 internal CPU seconds, 2.71 seconds
  elapsed and 76,070,912 peak resident bytes. Development and
  independent controls were additional. No GPU or Colab was used.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_cm58wrapmoment.py
~~~

