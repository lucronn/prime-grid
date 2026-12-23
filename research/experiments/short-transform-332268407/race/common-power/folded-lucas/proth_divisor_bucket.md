# Two small residues from power maps on reduced fractions

Two integers of 125 bits each would suffice to select a prime among
6,100,000 candidates with a modeled probability of at least **50.1114%**.
They are residues of counts, one on each of two disjoint groups. The
formula works with arbitrary repeated prime factors. Its use to identify
primes depends on the [divisor assumptions](proth_divisor_channels.md).
I computed the two **input** residues and verified the decoder. The two
output counts still need a fast algorithm. The [replay](proth_divisor_bucket.py)
enumerates the sums only on small examples.

## One gcd and a short power per term

Let \(P\) be any positive integer and \(p\) an odd prime not dividing it.
For \(0\le x<P\), write \(h=\gcd(x,P), d=P/h\) and set
\[
  f(x)=h[(x/h)^p]_d,\qquad
  D=\prod_{r^a\parallel P,\ p\mid r-1}r^a,\qquad C=P/D,
\]
where \(r\) ranges over primes and brackets give the least nonnegative
residue. Take the residue modulo 1 to be zero. Equivalently raise the
numerator of the reduced fraction \(x/P\) to power \(p\), keep its
denominator, and take the fractional part.

There is an ordinary polynomial identity over \(\mathbf F_p\)
\[
  \sum_{0\le x<P}X^{f(x)}
   = 1+X^D+\cdots+X^{P-D}.
\]
Indeed, on the stratum of gcd \(h\) the map is a group homomorphism
on the units modulo \(d\). It permutes them if \(d\) contains no prime
\(r\equiv1\bmod p\). Otherwise its nonempty fibers have size divisible
by \(p\), by the local cyclic unit group at that odd prime. The surviving
strata are precisely those with \(d\mid C\), or equivalently \(D\mid h\).
This proof includes repeated factors in \(P\) and the term at zero.

For \(1<t\le p\) coprime to \(P\), define
\[
 Z_t=\#\{0\le x<P:t\mid f(x)\}\pmod p .
\]
The alternative interval test \(t f(x)<P\) gives the same answer.
Among \(0,D,\ldots,(C-1)D\) either condition holds
\(\lceil C/t\rceil\) times. Since \(C\equiv P\bmod p\) and \(t\nmid C\),
\[
  C\bmod t=[P+t(1-Z_t)]_p,\qquad
  D\bmod t=[P(C\bmod t)^{-1}]_t.
\]
The first equality uses that the answer is between 1 and \(t-1\).
For \(t=p\) the count also gives the next digit, since
\(Z_p=1+\lfloor C/p\rfloor\bmod p\).

## Two input products without expanding them

Use \(m=332192816,\ B=2^m,\ q=134217773,\ t=q^3\) and
the [specified factors](proth_divisor_order.md). Each input is
\(n_j=1+B h_j\) with \(h_j\equiv(1+q)^j\bmod t\). In each row below
take the first 3,050,000 [survivors](proth_divisor_band.md) of the
specified classes in increasing label order. Let \(P\) be their
product and \(p\) their common multiplier prime. Then \(P\equiv1\bmod p\)
and \(q\nmid P\).

| Label mod 8 | \(p\) | Last label | \(P\bmod q^3\) |
|---|---|---:|---:|
| 1, 3, 5 | \(p_0\) | 47,083,531 | 1869649367183155210255461 |
| 2, 6, 7 | \(p_1\) | 47,098,503 | 961487043245519720061606 |

For \(L\) labels let \(s=\sum j,\ z=\sum j^2,\ u=B/(1+B)\bmod t\).
The binomial expansion gives
\[
 P\equiv (1+B)^L\left(1+qu s+
 q^2\left(u(z-s)/2+u^2(s^2-z)/2\right)\right)\pmod{q^3}.
\]
Both direct sums of the labels and a separate calculation using bit
and bit-pair counts gave the displayed residues. Each dense product
would exceed 126.64 TB. Its residue takes 82 bits at most.

When no proper prime divisor is 1 modulo its group's \(p\), \(D\)
is the product of the prime labels. The [order decoder](proth_divisor_order.py)
recovers the count from \(D\bmod q\) because \(1+B\) has order
134,217,772 modulo \(q\). For one or two hits the next two digits
give the labels. For more hits the decoder can flag that group.
Any selected label needs a Proth proof and independent verification.

Under the [shared-residue model](proth_divisor_band.md), the lower
bound for any hit across both groups is 0.5130118240. Subtract twice
the difference of the upper bound for any hit and lower bound for one
or two hits in a single group. This charges at most 0.0118976350 for
overflow. The [proper-divisor model](proth_divisor_channels.md)
charges less than \(4.629\cdot10^{-23}\) more for an interfering
factor. This bound uses no independence between groups. The
27,022,998-second allowance gives about **4.43 seconds per label**.
Directly summing \(P\) terms would exceed that allowance even for
one candidate.

## Checks and limits

I also used a distinct map which acts by \(x^p\) on each local unit and
leaves each local nonunit unchanged. The local nonunits on a split
prime power \(r^a\) survive once each, so this map replaces \(D\) by
its radical. The maps agree on the answer when all split factors occur
once, as they do for the prime labels under the divisor assumption.
The local map can be evaluated by CRT using
\(\gcd(x^{2^k},P)\) for \(2^k\) at least every prime multiplicity.

The replay compared 453,832 inputs across 1,247 moduli and anchor
choices, including eight with repeated split factors. It checked 5,684
pairs of bucket counts and 252 next-digit identities. Using raw
\(x^p\bmod P\) failed the reduced-fraction histogram in 460 examples.
An independent implementation checked another 439,729 inputs.
For the actual groups, 520 tests with supplied hit sets checked the
count and the applicable position decoder. The replay took about
0.9 low-priority CPU seconds, excluding any prize-size count.

    rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --with numpy --python 3.12 python -B proth_divisor_bucket.py
