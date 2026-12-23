# One pair of roots for 34,934 primes

A single product in a quadratic ring and a modular inverse
recover both label classes for every split prime in
\((2^{17},2^{20}]\) using a remainder tree. On the
[quadratic pool](proth_diffusion_fareypool.md), the resulting sieve
proved **2,940,706 additional numbers composite**. Including earlier
results, 50,438,655 have a verified small factor and 16,670,209
remain unresolved. Direct root computation was faster on this range.
[Replay](proth_diffusion_fareybelt.py)

## The product

Set \(u=166\,096\,403\), \(s_i=3073+6i\), \(0\le i<2^{26}\),
\(n_i=1+58(2^u s_i)^2\). Each [coarse slope](proth_diffusion_fareycoset.md)
from a small divisor picks out a label progression. To combine
the progressions, take integers \(29\le X<Y\le8X\),
\(w^2=-58\) and compute
\[
 A+Cw=\prod (gb+cw),\qquad D=A^2+58C^2=\prod gd.
\]
Run over \(g=1,29\), positive odd \(b\) and positive \(c\) with
\(X<d=gb^2+(58/g)c^2\le Y\). Include nonprimitive rows.
Strip all prime factors through \(X\) from \(D\) by repeated
gcd and exact division, starting with the primorial through \(X\).
After each division, the square of the removed gcd suffices as the
next filter since the remaining small prime support can only shrink.

The remainder \(V\) is the squarefree product of exactly the primes
\(X<p\le Y\) with \((-58/p)=1\). To see why, a prime \(p>X\)
dividing a term must divide \(d\). The odd quotient \(d/p<8\)
can only be 1, 3, 5 or 7. The last three are inert. Indeed
\(-58\) is a nonsquare modulo each, so divisibility by any of
them forces it to divide both coordinates and hence its square
to divide \(d\). Thus \(d=p\). Conversely the
[determinant-58 representation](proth_diffusion_fareypool.md)
gives each split prime one positive row. At a prime its pair of
roots fixes the row up to sign. This also proves squarefreeness.

At any \(p\mid V\), if either \(A\) or \(C\) vanishes then both
vanish, contradicting \(p^2\nmid D\). Consequently
\[
 z=\frac{C}{A\,2^u}\pmod V,\qquad
 1+58\cdot4^u z^2=0\bmod V,\qquad
 i_\pm=\frac{\pm z-3073}{6}\pmod V .
\]
Here \(V=1\) just means there are no hits. Pass \(V,i_+,i_-\)
down a tree of products of the ordinary \(d\)'s by taking
remainders. At a leaf, \(V\bmod d=0\) holds exactly for the
desired primes. Every composite row has a small prime absent
from \(V\). The corresponding two residues give every label
divisible by that prime. In particular the method uses one
modular power of two and one inverse over the whole interval.

## Actual exclusions

Start with the [earlier mask](proth_diffusion_fareycoset.md),
which already accounts for 145,829, 154,579 and the thin primes.
The raw column counts every incident pair before any exclusions.
The new column removes duplicates and all earlier hits.

| Upper bound | Norm rows | Split primes | Raw | New | Unresolved | Root CPU seconds |
|---:|---:|---:|---:|---:|---:|---:|
| \(2^{18}\) | 13,473 | 5,378 | 3,836,599 | 1,089,819 | 18,521,096 | 0.0590 |
| \(2^{19}\) | 26,964 | 10,160 | 3,617,440 | 971,960 | 17,549,136 | 0.1630 |
| \(2^{20}\) | 53,981 | 19,396 | 3,454,464 | 878,927 | 16,670,209 | 0.3287 |

These three runs used the preceding endpoint as the next lower
bound. Applying their progressions and counting survivors took
0.1931, 0.1980 and 0.1835 CPU seconds respectively. The single
merged product reproduced all pairs with 94,418 rows, a 2,022,328-bit
norm and a 662,113-bit surviving product. Building, solving and
recovering took 0.1066, 0.2517 and 0.1894 CPU seconds. The merged
0.5477 seconds is 2.40 times the 0.2284 seconds for independent
per-prime tests and modular square roots. Applying the direct
progressions and counting survivors took 0.2316 seconds.

The replay checked 35 short intervals containing a total of 2,426
split-prime occurrences, including empty and single-row cases.
The first development run missed single-leaf intervals. Reducing
the modulus at the root corrected all four failures. At full size
both calculations agree on every prime and both starts, independently
checked in the original formula. A separate Eratosthenes sieve using
roots of \(-58\) and positive powers reproduced all three counts
and this SHA-256 of the 67,108,864 bytes in label order, one for
unresolved and zero for excluded.

~~~text
ca0a3384111a1a4b32d40e94c2bdf5137038f37ca2b56863d045613fdcf8f034
~~~

## Cost to go further

Let \(\Theta(z)=2\sum_{p\le z,\,(-58/p)=1}\log p\).
For \(Y=2X\), \(\log V=(\Theta(2X)-\Theta(X))/2\).
The [explicit progression bound](proth_diffusion_fareybalance.md)
gives \(\log V\ge X(1-2.1/\log X)/2\) for \(X\ge8\cdot10^9\).
At a final interval ending at \(2^K\), \(K\ge64\), this already
forces more than \(2^{K-2}\) bits for \(V\) alone. Even the
shortest conditional screen studied there needs \(K=34\,000\,000\).
Retire explicit construction of this product for deep screening.

Using the [provisional supply](proth_diffusion_fareypool.md) of
1.78825 primes uniformly and independently spread over the unresolved
pool gives \(p=1.0727220\cdot10^{-7}\) per test. At fixed modeled
supply, the new counts change the direct 50% test budget from
7,601,426 to **6,461,573**. Allowing 2,300,000 T4 seconds each
and one repeat plus 1,000 setup seconds gives about **471,259
T4-years** for this family. Twelve random attempts give about
0.000129%. Reaching 50% in twelve independent equal-odds tests
would require \((1-2^{-1/12})/p\approx523\,208\) times the
per-test prime probability. Both supply and proof speed are
uncertain. The Mersenne comparison remains 110,663 T4-years.

The one-thread low-priority M4 replay took 4.4597 internal CPU
seconds, 5.35 elapsed and 170,344,448 peak resident bytes.
This includes reconstructing the earlier mask twice, the first
time in 1.1448 CPU seconds. The independent rebuild took 1.6706
internal CPU seconds, 1.77 elapsed and 110,018,560 peak bytes.
Development runs were additional. GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_fareybelt.py
~~~
