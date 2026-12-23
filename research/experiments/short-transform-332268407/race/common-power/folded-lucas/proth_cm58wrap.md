# Extracting the two ends of a cyclic subset sum

## Protocol before scoring

Let \(n=1+58(2^u(3073+6i))^2\). Use the ordinary binary polynomial
\[
          Q_n(X)=\prod_{\substack{1\le j<n\\ j\ne n-3}}(1+X^j).
\]
The XOR of the coefficients at \(1+wn\) is the prime bit for
these inputs. Reflection changes residue 1 to residue 2.
Test whether a short, exactly evaluated part of this sum can
predict the full answer. First check the identity, the reflection
and the expansion against explicit polynomial multiplication.

Use the two ends for \(0\le w\le14\), meaning the ordinary
coefficients at \(wn+1,wn+2\). The primary rank is the likelihood
ratio of the [six-step mask model](proth_diffusion_fareyboxneural.md)
given the 24 signs at \(w=3,\ldots,14\), in order of increasing
\(w\) and then residue. Keep the same architecture and training
schedule. Use seed 2026121803. Compare the top twelve per exponent
with matched uniform sampling, a random permutation, and that
permutation after extending the sieve from \(2^{17}\) to \(2^{18}\).
Also measure the direct XOR over all thirty end coefficients,
including the first three pairs, as a binary prediction against
the full label. Use equality of signs 0 and 9 for a separate
planted training control. The inputs to each model are the signs
alone. Use 4,096 raw indices at each exponent.

| Block | Inclusive range of \(u\) | First index |
| --- | --- | ---: |
| Train | 51–66 | 6,196,981 |
| Test | 123–142 | 16,314,311 |
| Replication | 211–230 | 41,315,303 |

Freeze both ranking digests before evaluating either held-out
block by Proth, with FLINT spot checks and checks of all selected
labels. Require at least 1.5 times the uniform expectation, upper
tail at most 0.01, bootstrap 95% lower endpoint above one, and
more primes than the deeper sieve expectation in **both** blocks
to advance this model. The direct XOR diagnostic reports a
contingency table for each block. [Replay](proth_cm58wrap.py)

## Results

The two tests selected **33 primes against 36.76 expected**. The
replication gave fewer hits than the first model predicted relative
to the baseline. Neither met the advancement threshold. A
[second grouping](proth_cm58wrapbatch.md) evaluates a complete
part of the sum simultaneously at the actual prize exponent.

| Quantity | Test | Replication |
| --- | ---: | ---: |
| Bit lengths | 305–343 | 484–522 |
| Survivors | 24,023 | 24,001 |
| Primes | 2,219 | 1,461 |
| Hits in 240 picks | 24 | 9 |
| Uniform expectation | 22.159 | 14.604 |
| Central 95% uniform range | 14–31 | 8–22 |
| Lift, exponent bootstrap 95% interval | 1.083 [0.676, 1.539] | 0.616 [0.341, 0.902] |
| Upper tail | 0.3716 | 0.9595 |
| Random permutation hits | 30 | 13 |
| Deeper sieve hits | 31 | 14 |
| Deeper sieve expectation | 23.454 | 15.474 |
| Planted hits | 240 | 240 |
| Partial XOR one, primes | 1,093 of 2,219 | 734 of 1,461 |
| Partial XOR one, composites | 10,897 of 21,804 | 11,334 of 22,540 |

Training used 19,261 examples with 3,406 primes. The uniform law
is a convolution of the hypergeometric counts at each exponent.

There is also an exact ambiguity. At \(u=147\), the index
**8,397,179 is composite** and **8,411,088 is prime**. Both have
352 bits and no prime divisor through \(2^{25}\). The complete
30-bit input for both, including the first three pairs, is

~~~text
110000010100110100100110010100
~~~

A later search found this pair after examining 10,750 sieved
positions. The [independent check](proth_cm58wrap_check.py)
reconstructed the same bits using full periods up to 1,441,440,
verified the sieve and checked both labels with Proth and FLINT.
So even exact recovery of these inputs leaves different possible
answers within a single reduced exponent.

## The cyclic coefficient

Take \(n=17\bmod24,\ n\ge17\), and work over the binary field.
Set \(W=(n-5)/4\). The [primitive projector](cyclic_sign.md)
gives the following variant appropriate to this residue class.
\[
 [X^1](Q_n\bmod (X^n-1))=[\omega(n)=1]
       =\sum_{w=0}^W\sum_{r=1}^2 [X^{wn+r}]Q_n.
\]
Here \(\omega(n)\) counts distinct prime factors. A proper power
is impossible on our Proth family. Indeed \(n=2\bmod3\) rules out
squares. If \(n=a^e\) for odd \(e>1\), the odd geometric quotient
forces \(2^{2u+1}\mid a-1\), contradicting \(a<2^{2u+1}\).

For any nonprimitive \(n\)-th root the product vanishes, since
its order divides \(n\) and cannot be the missing \(n-3\). At
a primitive root \(z\) the complete product equals \(n=1\) in
the field by differentiating \(X^n-1\) at one. Thus the desired
coefficient is the sum of \(z^2/(1+z^3)\) over primitive roots.
The two terms at \(z,z^{-1}\) sum to \(1/(1+z+z^{-1})\).
This is the logarithmic derivative of the folded cyclotomic
polynomial at one. The [two integer evaluations](proth_cm58classlift.md)
give one exactly for prime powers. Finally the degree is
\((2W+1)n+3\). Complementing a subset sends the terms with
\(w>W\) and residue 1 to those with \(w\le W\) and residue 2.

## Exact early coefficients

Write \(D_b=\prod_{j=1}^b(1+X^j)\), \(E=D_\infty\), and
\(F_b=E/D_b\) as formal series. The finite-product correction is
\[
 Q_n=E\sum_{a,b\ge0}X^{a(n-3)+bn}/D_b.
\]
This follows by geometric expansion of the omitted factor and
partitioning the parts at least \(n\) by their number \(b\).
When \(w\le W\) we have \((w+1)(n-3)>wn+2\). Therefore
\[
 [X^{wn+r}]Q_n=
 \sum_{m+a+b=w}[X^{mn+3a+r}]F_b,\qquad r=1,2.                 \tag{1}
\]
All summation indices are nonnegative.

The pentagonal theorem reduces each term to an interval of
\(j\) with \(P(j)=j(3j-1)/2\le t=mn+3a+r\), weighted by
\([X^{t-P(j)}]1/D_b\). The two bounds use the integer square
root of \(24t+1\). For \(b=0\) test whether \(24t+1\) is a square.

For \(b>0\), the reciprocal series is an XOR of short periodic
rows. The multiplicity of a primitive odd-order \(d\)-th root
in \(D_b\) is \(e_d=\sum_{j\le b,\ d\mid j}2^{\nu_2(j)}\).
The corresponding partial fraction has denominator dividing
\(1+X^{P_d}\) with \(P_d=d\,2^{\lceil\log_2 e_d\rceil}\).
All proper fractions with that denominator are periodic from
the start. Solving a binary linear system on the first
\(\sum_d P_d\) coefficients suffices, since clearing their
common denominator bounds the numerator degree below this sum.
Redundant periods dividing another period can be dropped.

On one row of period \(P_d\), the pentagonal argument repeats
after \(2P_d\) steps, so a prefix XOR repeats after \(4P_d\).
The short method used 56 rows with 768 entries total and maximum
period 32 across \(1\le b\le14\). Each agreed with the ordinary
restricted partition recurrence for 4,096 entries. Explicit
multiplication and reflection checked 1,440 end coefficients
and the complete cyclic decisions for 48 inputs from 65 to 1,193.

## Replay

The hashes cover the protocol through its replay link with final
newline, the model script and the two frozen lists. The single
low-priority thread run took 8.766 internal CPU seconds and 9.23
elapsed seconds with 100,614,144 peak resident bytes. The additional
collision search took 0.795 CPU seconds and its independent replay
0.178 CPU seconds. The pilots and preliminary control checks were
additional. No Colab or GPU use.

~~~text
876e9de0c5463cb0773c199ec468dcfa82924a420c437bc0f0ded05f2b856fd4
49b4ad8086c11239e4475df82f9c2000af1682b41f67936188346774fff232ae
82324765db93eafac195a390fc76dc3a52fd06d9f4024f57140319aaa39d09b1
39a2f58bea95c073d23a46dd40e15066be0b902aa0a871dea54ea9577cdba6eb
~~~

~~~sh
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_cm58wrap.py
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_cm58wrap_check.py
~~~
