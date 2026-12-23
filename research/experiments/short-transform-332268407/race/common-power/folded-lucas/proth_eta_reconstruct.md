# Reconstructing all detections from one canonical binomial residue

In a [harmonic screening stage](proth_eta_harmonic.md), the low
\(2\ell\) bits of one **canonical** binomial residue recover every
detected prime together as a product, provided that product fits
in \(\ell\) bits. Each rejected label can then be identified without
factoring the product. For the completed [30-to-31-bit interval](proth_eta_band31.md)
the required low block is **1,362,183 bytes** for all 178,659 factors.

The screen needs the low bits *after* reduction modulo the squared
batch product. Obtaining them efficiently is open. This differs
from taking [dyadic endpoints](proth_dyadic.md) of an unreduced
rational expression. [Replay](proth_eta_reconstruct.py)

## The fraction in the canonical residue

Let \(P\) be the product of any nonempty subset of pairwise coprime
candidates \(n_t=1+2^m h_t\) with no prime factor through \(2^a\).
Put \(Y=2^b\) for \(a<b<2a\). Define
\[
 C=\binom{P^2-1}{Y}\bmod P^2,\qquad 0\le C<P^2 .
\]
The harmonic congruence is \(C=1-P^2H_Y\bmod P^2\), where
\(H_j=\sum_{i=1}^j 1/i\). For each \(p\mid P\) the denominator
of \(H_Y\) contains at most one factor of \(p\). For \(p\le Y\)
put
\[
         r_p=H_{\lfloor Y/p\rfloor}\bmod p,\quad 0\le r_p<p.
\]
Since \(pH_Y=r_p\bmod p\), the denominator of
\(H_Y-\sum_{p\mid P,\ p\le Y}r_p/p\) is coprime to \(P\).
Multiplication by \(P^2\) therefore removes this difference in
the modular calculation. In particular \(C=1\bmod P\), so \(C\ge1\)
and the exact reduced fraction is
\[
 \boxed{\frac{C-1}{P^2}=\frac uv=
       \left\{-\sum_{p\mid P,\ p\le Y}\frac{r_p}{p}\right\},\qquad
        v=\prod_{\substack{p\mid P,\ p\le Y\\r_p\ne0}}p.}
\]
Braces denote fractional part. Each nonzero summand has a distinct
prime denominator, which survives addition and subtraction of an
integer. Thus repeated factors of \(P\) contribute just once and
\(0\le u<v\), including \(0/1\) when there are no detections.
The harmonic stage's original conditions on missed primes still
apply if a residue \(r_p\) can vanish.

## Exactly two low bits per denominator bit suffice

Suppose \(v<2^\ell=D\) and \(M=D^2\). As \(v\) is odd we can read
\[
             x=(C-1)P^{-2}\bmod M=uv^{-1}\bmod M .
\]
For \(2\ell\le m\) the multiplier \(P^{-2}\) is 1 modulo \(M\).
When more precision is needed, the extra input is \(P\bmod M\).
For example through \(2m\) bits this is \(1+2^m\sum h_t\bmod M\).

If \(x=0\) return \(0/1\). Otherwise write
\(xv-u=kM\). The fraction \(k/v\) is reduced by coprimality of
\(u,v\) and lies strictly between \((x-1)/M\) and \(x/M\).
Two distinct rationals with positive denominators below \(D\)
are separated by more than \(1/M\). Hence \(k/v\) is the unique
closest rational with denominator below \(D\) to
\((2x-1)/(2M)\). A bounded-denominator continued fraction recovers
it and \(u=xv-kM\). The replay uses integer arithmetic throughout.

The width is sharp for general fractions with these bounds. For
\(D=2^\ell\ge16\) the two reduced fractions
\[
      \frac{3D/4-1}{D-1},\qquad \frac{D/4-3}{D-3}
\]
have cross determinant \(D^2/2\). Their odd denominators imply
both fractions are reduced and have identical low \(2\ell-1\) bits.
Specific stage outputs satisfy additional arithmetic constraints.

## Recovering the labels

For the existing progression put
\[
          z=(-2-2^{-m})/3\bmod v.
\]
For \(v>1\), label \(t\) is rejected exactly when
\(\gcd(v,z-t)>1\). This gcd is the product of all its detected
prime factors. Indeed, \(p\mid v\) divides \(n_t\) exactly when
\(z=t\bmod p\). The factors are shared by no other label. For an
affine multiplier \(h_t=h_0+ct\) use \(z=(-h_0-2^{-m})/c\)
when \(c\) is a unit modulo \(v\). This covers both
[fresh counter layouts](proth_eta_random_start.md).

Scanning costs one gcd per label at the denominator width.
Alternatively a group of labels \(I\) can be tested at once by
\(\gcd(v,\prod_{t\in I}(z-t))\). Recurse on a split using the
resulting divisor for one side and the complementary divisor for
the other. The product can be evaluated modulo the current divisor.
For a full consecutive range of length \(K\), group into blocks of
\(k=\lceil\sqrt K\rceil\). Evaluate
\(\prod_{i=0}^{k-1}(X-i)\) at \(z\) minus each complete block's
start by a product and remainder tree, then handle the partial block
directly. The tree uses monic polynomial divisions valid over the
composite residue ring. This needs \(O(\mathcal M(k)\log k)\)
ring operations per range, with \(\mathcal M(k)\) the cost of
multiplying degree-\(k\) polynomials. Gaps in the selected list can
stay in the ranges if primes dividing \(v\) hit only their own
position in the entire raw progression, as here. Neither evaluation
method assumes an inexpensive large-integer gcd.

## Checking a tentative height

An underestimated height can give a plausible wrong fraction.
For a permitted failure probability, obtain one further reduction
of **the same integer \(C\)** at a prime \(q\) chosen independently
after fixing the candidate fraction \(u'/v'\). Test
\[
           v'(C-1)=u'P^2\bmod q.
\]
This uses \(P\bmod q\), available by multiplying the short reductions
of the inputs with a shared \(2^m\bmod q\). Computing the original
binomial modulo \(q\) directly would omit the quotient removed
when forming \(C\).

For \(\ell\le332192835\) and at most \(2^{27}\) eligible inputs
of at most 332,192,835 bits each, an erroneous comparison has nonzero
integer difference of absolute value below \(2^\ell P^2\), with
fewer than \(2^{57}\) bits. Fewer than \(2^{50}\) distinct prime
divisors can lie in \([2^{182},2^{192})\). There are more than
\(2^{184}\) primes in this interval. Indeed, take \(X=2^{192}\).
The central binomial coefficient is at least \(2^X/(X+1)\) and
each prime contributes at most 192 bits, by the factorial valuation
formula. Subtract at most \(2^{182}\) smaller primes. Uniform prime
sampling by rejection therefore bounds erroneous acceptance by
\(2^{-134}\) per check. Failure to reconstruct or verify can trigger
more precision or smaller batches. The calculation assumes exact
oracle replies and independence of the fresh check prime.

## Sizing the 31-to-34-bit stage

The new interval is \(2^{31}<p\le2^{34}\), with
\(w_p=\log_2 p\). Write \(S=\sum_p w_p/p\). On each dyadic interval
\(d<p\le2d\), the product of primes divides \(\binom{2d}d\le4^d\).
Hence \(S\le6\). The sum of the weights of the detected primes
equals \(\log_2 v\).

**Existing labels, conditional estimate.** Under independent uniform
root choices at the new primes, a prime hits the selected
\(N=5,262,516\) positions with probability \(N/p\).
Thus the expected weight is at most \(6N\) and the variance at most
\(34\cdot6N\). For \(\ell=32,000,000\) and \(x=\ell-6N\),
Bernstein's inequality gives an overflow probability at most
\[
             \exp\big(-x^2/(68(6N+x/3))\big)<e^{-83}.
\]
This gives an **8,000,000-byte** estimate under that model.

**Fresh inputs, bound over the seed.** The [608-stage plan](proth_eta_harmonic.md)
uses \(s=2,602,664\) uniform bits and \(L=2^{27}\) raw positions.
Let \(V=\prod_{5\le p\le2^{31}}(1-1/p)\) over primes and \(\mu=LV\).
The reciprocal product including 2 and 3 contains the harmonic sum
through \(2^{31}\) in its Euler expansion. Thus
\(\mu\le3L/(31\log2)<300L/(31\cdot69)\).

Count the new-prime weight \(Z\) at **all** raw positions that pass
the 31-bit sieve. This dominates the selected weight.
In the complete CRT model let \(X\) be the number passing that sieve.
The [pair bound](proth_eta_random_start.md) gives
\(\mathbb E X=\mu,\ \mathbb E X^2\le\mu^2+\mu\).
Given the earlier residues, each new prime independently hits one
of those positions with probability \(X/p\), since \(p>L\).
Therefore the conditional mean of \(Z\) is \(SX\) and conditional
variance at most \(34SX\). In particular
\[
                \mathbb E[(Z-S\mu)^2]\le(34S+S^2)\mu\le240\mu.
\]

The actual seed changes this bound by less than 1. In the first and
second moments expand \(Z\) over positions and new primes. The
[order-63 and 64 brackets](proth_eta_random_start.md) for simultaneous
survival of one or two raw positions also work with specified hits
at one or two new primes. For distinct new primes \(p,q\) the CRT
bracket width is below \(2^{-103}/(pq)\), and each seed truncation
error is bounded by \(65\cdot2^{32\cdot64-s}<2^{-103}/(pq)\).
Thus the probability error is below \(\delta/(pq)\) for
\(\delta=2^{-100}\). For one prime use \(\delta/p\). Two different
positions cannot hit the same new prime.
Summing the errors in the centered second moment costs at most
\(\delta(L^2 S^2+34LS+2S^2\mu L)<1\).

At \(\ell=144,000,000\) this yields
\[
        \Pr[\log_2 v\ge\ell]\le
        (240\mu+1)/(\ell-6\mu)^2<4.685\cdot10^{-6}.
\]
This gives **36,000,000 bytes** and uses no prime-density assumption.
It covers the first stage only. Both sizes describe the requested
output and exclude the cost of computing it and decoding the labels.

## Controls

The replay enumerates 17,662 reduced fractions at small bounds and
125 one-bit-short collisions. It forms the actual binomial at 448
small batches, including 832 detected labels and 38 occurrences of
a repeated detected prime. Trial division, reconstruction and gcd
readout agree. The product's low word is one in 324 of these batches.

In the [31-bit archive](proth_eta_band31.md) each of the 178,659
distinct recorded primes has \(r_p=1\). Their product has exactly
5,448,732 bits. A sample with 64 hit labels, including all 25
three-factor cases, and 64 clean labels uses 153 primes and 1,167
bytes. The replay synthesizes the canonical low bits from these
known factors, recovers the 4,667-bit denominator and reproduces
each selected label's factor product. The fixed control prime
\(2^{192}-2^{64}-1\) checks the arithmetic only.

~~~sh
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_eta_reconstruct.py
~~~
