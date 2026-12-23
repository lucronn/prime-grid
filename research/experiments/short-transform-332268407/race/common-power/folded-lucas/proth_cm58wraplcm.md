# Forcing every prime into a single GCD

A common odd exponent of **547,541 bits** covers 5,923,746 of
the [12,819,098 live inputs](proth_cm58wrapguide.md). One base-three
power modulo their product would extract the product of the prime
inputs, with no need to know a trial factor or compute the
[two counts](proth_cm58wrapcounts.md). The result can be decoded
by a polynomial of degree at most eight when there are at most
eight prime labels.

The power is prohibitively expensive in this representation.
The modulus would take over **245 TB** in binary.
Writing it once per squaring at 320 GB/s would
take about **8,097 years** before accounting for arithmetic.
[Reproduction](proth_cm58wraplcm.py)

## A common power instead of uniform sampling

Write \(M=332192807,\ s_i=3073+6i,\ k_i=29s_i^2,\ n_i=1+k_i2^M\).
The largest \(s_i\) is \(S=402656251\). Select live indices \(i\)
with every prime divisor of \(s_i\) at most \(Y\). The integers
\(s_i\) are coprime to six. Define
\[
 L_Y=\prod_{5\le p\le Y,\ p\ {\rm prime}}p^{\lfloor\log_p S\rfloor},
 \quad D=29 L_Y^2,\quad A=\prod_{i\ {\rm selected}} n_i,
 \quad E=D2^{M-1}.
\]
Then \(D/k_i\) is an odd integer for every selected index.
For any integer \(x\),
\[
 \gcd(A,1+x^E)=
 \prod_{\substack{p\ {\rm selected\ prime\ label}\\(x/p)=-1}}p .
\]
Indeed \(x^E=-1\bmod p\) forces the multiplicative order to
have two-part \(2^M\). So \(p=1\bmod2^M\). If \(p\mid n_i\)
the cofactor is also one modulo \(2^M\) and is smaller than
\(2^M\), so equals one. The prime belongs to one label only.
Conversely at a prime label, Euler's criterion gives the claimed
sign since \(E=(p-1)(D/k_i)/2\).

All selected primes are 5 modulo 12. Taking **\(x=3\)** forces
every prime to occur in the GCD. This is the common multiple
version of the [transferable witness](proth_diffusion_fareysharing.md).
It eliminates the per-label powers after the first shared chain
in the [interval product](proth_diffusion_fareyintervalproduct.md)
at the cost of restricting the multipliers and lengthening the chain.

## Sparse product recovery

Write \(G=\gcd(A,1+3^E)\) and let \(r\) count the primes.
Then
\[
 G=\sum_{j=0}^r e_j 2^{Mj},
 \quad \prod_{\rm prime\ labels}(X-k_i)=
 \sum_{j=0}^r(-1)^j e_j X^{r-j}.
\]
Here \(e_j\) are elementary symmetric functions. For \(r>0\),
\(\sum e_j=\prod(1+k_i)<2^{63r}\). Through \(r=8\) the
coefficients therefore occupy at most 504 bits apiece, with no
carries between digits. If \(G\ge2^{9M}\), skip the decoder.
Otherwise \(r=\lfloor(\operatorname{bitlength}(G)-1)/M\rfloor\).
Read the low \(63r\) bits starting at each \(Mj\) for \(r>0\).
Factor the polynomial over the integers, then invert
\(k_i=29(3073+6i)^2\). The empty case gives \(G=1\).
The recovered labels have ordinary individual Proth proofs.
The sparse structure applies to the answer. Intermediate modular
powers may fill the modulus.

## Sizing the subset at the actual exponent

Remove the small prime powers in \(s_i\) by division along the
arithmetic progressions \(i=-3073/6\bmod p^a\) for primes
\(5\le p\le\lfloor\sqrt S\rfloor=20066\). The remaining
cofactor is one or a single larger prime. Tabulate that residual
over the live mask with an overflow bin above \(2^{20}\).
Individual factorizations verified every 4,096th survivor per chunk.
An independent odd segmented sieve through 402,656,251 instead
removed indices with \(s_i=bp,\ p>Y,\ b=p\bmod6\). Because
\(Y^2>S\), each index is removed at most once. It found 7,850,160
and 6,895,352 live indices outside the two selected subsets.
Multiplying odd primorials without the factor three at successive
integer root bounds of \(S\) reproduced the two exponent lengths.
The independent check took 3.10 CPU seconds.

| \(Y\) | Selected indices |
|---:|---:|
| 20,066 | 3,428,628 |
| 32,768 | 4,045,319 |
| 65,536 | 4,870,743 |
| 71,341 | 4,968,938 |
| 131,072 | 5,647,858 |
| 169,657 | 5,923,746 |
| 262,144 | 6,378,779 |
| 524,288 | 7,072,787 |
| 1,048,576 | 7,730,264 |

With \(N=12819098,\ p=\lambda/N\) and \(a\) selected indices,
the equal-probability independent model gives the following
probability of \(1\le r\le8\) by summing the binomial probabilities.

| Bound | Bits in \(D\) | \(\lambda=1.5\) | \(\lambda=1.78825\) | \(\lambda=2.2\) |
|---:|---:|---:|---:|---:|
| 71,341 | 264,771 | 44.09017% | 50.00071% | 57.37645% |
| 169,657 | 547,541 | 50.00038% | 56.23586% | 63.81855% |

Both rows increase in \(p\) on this range. Differentiating gives
\(a(1-p)^{a-1}(1-\binom{a-1}{8}(p/(1-p))^8)\), positive since
\((a-1)p/(1-p)<1.02\). For the central and low means, respectively,
the preceding cutoffs selected 4,968,767 and 5,923,671, fewer than
the 4,968,837 and 5,923,681 needed even for one or more primes.
These are minimum cutoffs within this particular nested family
under the model. Whether actual primes favor or avoid smooth
multipliers is unknown.

## Complete reduced tests and limitations

The small tests formed the actual product modulus, used the exact
LCM of the odd multipliers in each interval and took one GCD
after the power. FLINT and separate base-three Proth tests gave
identical answers. The four intervals include 178 label visits,
with an overlapping prefix at \(M=311\). Times measure the
power, GCD and recovery versus separate Proth tests. Product
and LCM setup were excluded.

| \(M\) | Indices | Prime indices | Shared CPU ms | Separate CPU ms |
|---:|---|---|---:|---:|
| 127 | 0–11 | 8, 11 | 1.120 | 0.106 |
| 311 | 0–11 | none | 2.536 | 0.287 |
| 311 | 0–63 | 52 | 96.207 | 1.558 |
| 679 | 69–158 | 69, 158 | 683.787 | 13.236 |

Another 320 synthetic products at spacing 509 tested recovery
through eight and rejection at nine. The two full-size odd
exponents, the census and the traffic bound were computed.
The full-size modular power and its GCD remain unevaluated.
The dense traffic bound uses \(a(M+28)(M-1)/8\) bytes of
writes, with no reads, no transfers for the odd exponent and
free multiplication. It is specific to an explicit full-width
state after each squaring.

The final replay took 3.980 internal CPU seconds, 6.48 elapsed,
202,162,176 peak resident bytes and one low-priority CPU thread.
Pilot runs were additional. GPU and Colab use was zero. Hashes
cover the residual histogram as little-endian signed 64-bit counts,
then the two odd exponents as minimal little-endian byte strings
in increasing cutoff order.

~~~text
54f2b159ecc6209f1af75adc3215187344b522c48aa8138b148f3850e156dddd
2ace2b73ab69b1fb045086ba6b208cc338de52ab68cb77fc1e1a73ed1e60ab39
5cad8ad5dda4b37b44f9a51346d03c7f11240f3651c9bcd6b69357c3a6e3727a
~~~

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_cm58wraplcm.py
~~~

