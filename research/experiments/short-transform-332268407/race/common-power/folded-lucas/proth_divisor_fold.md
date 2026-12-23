# A 3,407-bit residue of the gcd would locate four prime inputs

One residue modulo a product of **200 primes below \(2^{32}\)**
recovers all the prime positions in the [divisor family](proth_divisor_count.md)
if there are at most four. The projected quantity is the **gcd itself**.
I computed the residues of both arguments of the [implicit gcd](proth_divisor_gcd.md)
at the prize exponent and checked them two ways. Taking a gcd after
that reduction gives an impossible answer for one explicit choice
of residue classes. The missing calculation is getting the small
residue of the true gcd without expanding its inputs.
[Program and independent arithmetic checks](proth_divisor_fold.py)

## A short inverse of the common shift

Write \(m=332192808,\ B=2^m\) and \(W\) for the product of the 27
primes. Take \(s=792,\ T=2^s\), so
\[
       m+s=332193600=2^6\,3^2\,5^2\,17\,23\,59.
\]
Enumerate its 504 divisors \(d\). Keep every distinct prime
\(p=2id+1\) for \(1\le i\le20\) satisfying \(2^d\equiv1\bmod p\).
There are 200 such primes. Their product \(K\) has 3,407 bits,
and \(BT\equiv1\bmod K\). In particular this uses only small
arithmetic to specify the modulus. The SHA-256 of \(K\), encoded
in 426 bytes big-endian, is

    f1449386ecaaafc6e999a2e19009bd7ff9d4463b86bc25950a814ae623548fda

Let \(D=\prod(1+Bh)\) over the prime inputs, with count \(r\le4\).
Then
\[
       T^4D\equiv T^{4-r}\prod_h(T+h) \pmod K .
\]
Since \(W<2^{178}\), the expression on the right is at most
\((T+W)^4<2T^4<K\). Its polynomial coefficients are bounded by
\(\binom4j W^j<T\). Therefore the least nonnegative residue gives
the coefficients by reading base-\(T\) digits. Factor the resulting
monic quartic, discard zero roots, and negate the others to recover
the multipliers. Reject malformed outputs and verify any selected
number by the ordinary Proth congruence and independent confirmation.

This applies to the [pooled denominator](proth_denominator.md)
exactly or to the randomized gcd on its success event. Above four
primes, wraparound can give ambiguous results. The [independent
density model](proth_divisor_odds.md) puts 81.45% probability on
one through four primes in this family. The probability concerns
the population and assumes no computational time limit.

## Calculation at the true exponent

Use \(N=BW,\ A=(3^{N/2}+1)/2,\ F(a)=a^{N+1}-a\), and the
46-term sum
\[
 L=\sum_{i=0}^{22}\big[Z^iF(X+i)+Z^{i+23}F(Y+i)\big].
\]
For each prime in \(K\), compute \(N/2\bmod(p-1)\) with one small
power of 2. For \(F\), use the positive exponent \(1+(N\bmod(p-1))\)
so zero bases work as well. Evaluate the weighted sum locally and
combine by CRT. The replay also used the single period
\(\operatorname{lcm}_{p\mid K}(p-1)\) with a positive representative
of \(N/2\), direct powers modulo \(K\), and Horner evaluation.
Both agree at all three tested seed triples, including
\((11,107,59)\) with every weight active.

| \((X,Y,Z)\bmod K\) | \(A\bmod K\), low 64 bits | \(L\bmod K\), low 64 bits | \(\gcd(A\bmod K,L\bmod K)\) |
|---|---|---|---:|
| \((2,0,0)\) | 3c96ef737ab4d637 | 4762536ecf238cf9 | 1 |
| \((3,0,0)\) | 3c96ef737ab4d637 | e4d51b955c3d6005 | 3 |

In the second case \(3T^4<K\) has top digit 3, whereas any correct
projection with at most four primes has top digit 1. Moreover the
swapped procedure gives opposite existence decisions on the two
rows. The true answer is the same for both families of random
draws except for a small probability of spurious factors.

To see why the chosen residues retain the probability guarantee,
replace each uniform input \(x\) of the progression proof by
\(c+Kx\), with any prescribed \(0\le c<K\). Draw each \(x\) over
its full original range, allowing up to 3,407 additional bits for
the resulting input. At every \(q\mid A\)
the step \(K\) is invertible, including modulo \(q^2\), since
\(q>B>K\). When the sampling interval has length \(H\), each
residue has mass at most \(1/q+1/H\), and for \(q>H\) the \(H\)
values are distinct. These were the only properties needed for
the shift and weighting seeds. The progression still uses consecutive
offsets after choosing the starting value. Hence for **each**
prescribed triple the true gcd equals \(D\) with probability
above \(1-2^{-88}\). This also avoids relying on an atypical single
draw such as an actual zero weight.

The search for \(K\) and both argument checks took 0.16 seconds
in one low-priority single-thread replay. The arithmetic evaluates
the inputs to the gcd. It supplies no prime label at the prize scale.

## Recovery checks

At full spacing, 60 synthetic sets containing zero through four
labels gave the original sets from their 200 projected output
residues. No primality was assumed or inferred for the planted labels.

Two additional tests performed the actual pooled gcd before reducing
it. With \(h\mid133\) and \(m=3300,3308\), the modulus
\(2^{m+792}-1\) gives the same inverse shift. The first family gave
no primes. The second returned \(h=133\). Direct base-3 Proth tests
on all eight numbers agreed, as did FLINT probable-prime checks.
The positive control is \(1+133\cdot2^{3308}\).

    rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_divisor_fold.py
