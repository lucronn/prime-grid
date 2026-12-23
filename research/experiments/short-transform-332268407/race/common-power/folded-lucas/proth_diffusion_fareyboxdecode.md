# Recovering factor locations after multiplying by a noisy probe

A small lattice found all three deliberately planted positions
among \(2^{26}\) labels at a **reduced exponent**. Multiplicative
noise preserved the positions and a dimension-eight calculation
located them in 576 of 576 checks. These were three factors
reused with 192 different noise pairs. Additive noise preserved
zero. For 12 of the 576 checks, the gcd returned the whole input.
A product can only pass on prime factors of its constituents at
the same label. This limits the use of the method for discovery.
[Replay](proth_diffusion_fareyboxdecode.py)

## A certificate for all large hits

Take the [shared norm reduction](proth_diffusion_fareyboxsign.md)
for a primitive pair \(a,b\). Write \(g_i=\gcd(m,c+i)\),
\(0\le i<N,\ X=\lfloor N/2\rfloor,\ C=(c+X)\bmod m\).
At \(x=i-X\) we have \(g_i\mid x+C\). This permits univariate
small-root reduction on **one shared modulus** \(m\) across
all labels. The algorithm takes \(c,m,N\) and two small integers
\(d>k\ge1\). It needs no factorization.

Use the coefficient vectors of
\[
 m^{k-j}(x+C)^j\quad(0\le j<k),\qquad
 x^{j-k}(x+C)^k\quad(k\le j<d)
\]
with column \(j\) scaled by \(X^j\). The determinant is
\(m^{k(k+1)/2}X^{d(d-1)/2}\). Reduce with LLL. Choose the
output row with the smallest sum of absolute entries, denoted
by \(B\), and divide out the column scales to get \(H\).
Verify that the coefficient of \(z^j\) in \(H(z-C)\) is a
multiple of \(m^{k-j}\) for \(0\le j<k\). This check proves
\[
                 g_i^k\mid H(i-X),\qquad |H(i-X)|\le B .
\]
When \(g_i^k>B\), the integer value must vanish. Find all
integer roots, keep those in range and recompute the gcd at
each. This returns every hit above the computed threshold
\(\lfloor B^{1/k}\rfloor\). Correctness at that threshold
is independent of LLL quality. There is no completeness
claim below it.

For an LLL basis with \(\delta-\eta^2\ge1/4\), successive
squared Gram–Schmidt lengths decrease by at most a factor
of four per step. Thus the first Euclidean length is at most
\(4^{(d-1)/4}\) times the determinant to power \(1/d\).
Converting to the sum norm gives
\[
 B\le \sqrt d\,4^{(d-1)/4}
     m^{k(k+1)/(2d)} X^{(d-1)/2}.
\]
For \(d=8,k=1,\ X=2^{25},\ m<2^{874}\) this is below
\(2^{201.75}\). Every planted factor exceeds \(2^{203}\).
The replay also checks the actual row bound directly.

## What kind of noise preserves a hit?

Represent the pair by \(b+a\sqrt{-58}\). For a second pair
\(v,w\) the unnormalized product has coordinates
\[
                 a'=aw+bv,\qquad b'=bw-58av.
\]
At each label \(S_i=2^u(3073+6i),\ n_i=1+58S_i^2\),
\[
 S_i(a'+b'S_i)\equiv(a+bS_i)(v+wS_i)\pmod {n_i}.
\]
As \(S_i\) is a unit, any prime factor hit after multiplication
already hits at least one constituent at this index. Dividing
out the common content can only remove hits. When this content
is a unit, the support is exactly the union. The statement
applies inductively even if the next pair depends on earlier
answers. In particular a long sequence of small-norm steps
cannot generate a prime hit larger than every input norm.
Conjugation can change the orientation of a hit and needs
to be counted as a distinct input when used.

For additive perturbations, if the same prime \(q\) divides
the original and perturbed probe at a label, it must divide
\(v+wS_i\), hence \(r=58v^2+w^2\). Nonzero noise with \(r<q\)
always loses that hit. This is the two-coordinate case of
the [separation bound](proth_diffusion_fareyboxnoise.md).

## Controls and timings

With seed 2026121834, direct enumeration over 384 small
intervals gave 101,489 positions, 125 hits above the certified
threshold and 608 nonunit gcds at or below it. All recovered
lists agreed with direct gcds. Of these groups, 120 had a
recovered gcd divisible by the square of the first prime.

For the planted example take \(u=90\) and indices 52, 33,554,945,
66,811,062. At these positions \(S_i=1\bmod59\). Divide
\(1-S_i\sqrt{-58}\) by \(1-\sqrt{-58}\) to get
\[
 a_i=(1-S_i)/59,\quad b_i=(1+58S_i)/59,\quad
 q_i=b_i^2+58a_i^2=n_i/59 .
\]
The replay proves the three \(q_i\) prime with FLINT and
checks the norm of the mixed probe equals their product.
The bit lengths are 204, 236 and 238. This deliberately uses
known proper factors to exercise the recovery algorithm.

| Probe | \(k,d\) | Cutoff bits | Hits above cutoff | CPU ms |
|---|---:|---:|---:|---:|
| Reduced, 676-bit norm | 1, 8 | 76 | 3 | 0.669 |
| Reduced, 676-bit norm | 2, 16 | 76 | 3 | 7.462 |
| Prize size, 183-bit norm | 1, 4 | 83 | 0 | 0.112 |
| Prize size, 183-bit norm | 2, 8 | 78 | 0 | 0.525 |

Generation and primality checks for the reduced fixture took
38.658 ms separately. The [full product calculation](proth_diffusion_fareyboxsign.md)
also gives a combined Jacobi sign and finds every size of hit.
It took 287.815 ms and 64.442 ms on the two respective fixtures.
At the actual exponent the twelve known hits are only 25–33 bits.
Using the six individual prime norms instead, dimension two
recovered three isolated positions. Directly reducing \(-c\)
modulo each prime gives all twelve hits by arithmetic progression.

Now mix the reduced probe with 32 primitive random pairs at
each width, seed 2026121835, choosing \(w\) odd and \(r\)
coprime to the three \(q_i\) and to 29. The new norm is
\(m=r\prod_i q_i\). For \(k=1,d=4\) the polynomial
\(r\prod_i(x-(i-X))\) belongs to the lattice because
substitution at \(-C\) gives a multiple of \(m\). Its scaled
sum norm is at most \(R=r\prod_i(X+|i-X|)\). With
\(\delta-\eta^2\ge1/2\), the first LLL vector has Euclidean
length at most \(2^{3/2}\) times the shortest Euclidean length,
by the Gram–Schmidt inequalities. Hence \(B\le 8R\) is a
conservative sufficient bound.

| Noise bits per coordinate | \(q_i>8R\) | Located, \(d=4\) | Located, \(d=8\) | Whole input, \(d=8\) | Additive retained |
|---:|---:|---:|---:|---:|---:|
| 16 | 96 | 96 | 96 | 0 | 0 |
| 40 | 96 | 96 | 96 | 6 | 0 |
| 56 | 96 | 96 | 96 | 0 | 0 |
| 64 | 64 | 68 | 96 | 3 | 0 |
| 72 | 64 | 64 | 96 | 3 | 0 |
| 96 | 0 | 0 | 96 | 0 | 0 |

Direct modular evaluation confirmed 564 proper gcds and 12
whole inputs. In the latter cases the noise also supplied 59.
An independent implementation reconstructed the offset by CRT
and used rows \(m,x^j-(-C)^j\) for \(j=1,\ldots,d-1\).
It reproduced both totals of 420 and 576 and the same whole
inputs in 0.447068 CPU seconds, 0.71 elapsed and 32,342,016
peak resident bytes.

The primary low-priority single-thread M4 replay took 0.642524
internal CPU seconds, 1.01 elapsed and 83,902,464 peak resident
bytes. Development and independent checks were additional.
GPU and Colab use was zero. The useful input still missing is
a cheap way to produce a probe that already captures unknown
large divisors on this interval.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_fareyboxdecode.py
~~~
