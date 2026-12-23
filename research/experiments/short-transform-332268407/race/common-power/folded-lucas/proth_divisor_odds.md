# Local density for the 27-prime divisor family

**42,475,524 of 134,217,728 inputs** survive every trial prime through
509. A model with independent prime indicators then gives a mean of
2.06674 primes and an **87.34% chance of at least one**. A second
model allows some dependence through shared residues. Both estimates
assume a prime density for the survivors. The count of survivors is
exact. [Replay](proth_divisor_odds.py) · [Two-window count](proth_divisor_count.md)

Set \(m=332\,192\,808\), \(B=2^m\), and \(n_h=1+Bh\) for \(h\mid W\).
The 178-bit integer \(W\) is the product of the first 27 primes
congruent to 1 modulo 6,
\[
\begin{gathered}
7,13,19,31,37,43,61,67,73,79,97,103,109,127,\\
139,151,157,163,181,193,199,211,223,229,241,271,277 .
\end{gathered}
\]
Every \(n_h\) is 17 modulo 24. The empty subset gives \(1+B\),
divisible by 97 and 257. The nonempty inputs range from 100,000,001
to 100,000,053 decimal digits, using
\(m\log_{10}2+\log_{10}h\) at \(h=7,W\). The endpoint logarithms
are about 100,000,000.397 and 100,000,052.858. Adding one to \(Bh\)
leaves each digit count intact.

## Counting all small-prime exclusions together

Split the factors into groups of 13 and 14, giving 8,192 row products
\(a\) and 16,384 column products \(c\). Each \(h=ac\) appears once.
For a trial prime \(q\ge5\), bucket the columns by \(c\bmod q\), one
bit per column. If \(q\mid a\), the whole row passes. Otherwise the
single forbidden bucket is
\[
                 c\equiv-2^{-m}a^{-1}\pmod q .
\]
Clear the corresponding bits from each live row. The matrix takes
16 MiB of raw bits. All the modular powers use small moduli.

For an independent check, start with one divisor at residue 1 modulo
\(M\). For every factor \(p\) of \(W\), each old count at \(r\)
contributes to both \(r\) and \(pr\bmod M\). For \(M=q\) this verifies
the separate hit count \(D_q\) of each prime in the bit sieve. Using
\(M=5\cdot7\cdot11\cdot13\cdot17=85\,085\) also reproduces the joint
count through 17 by summing the final counts where
\(\gcd(1+Br,M)=1\).

| Cutoff \(z\) | Exact survivors \(S_z\) | Product of separate pass rates, times \(2^{27}\) | Modeled mean primes |
|---:|---:|---:|---:|
| 3 | 134,217,728 | 134,217,728 | 1.74870 |
| 17 | 74,613,118 | 74,612,819 | 1.79499 |
| 97 | 54,688,974 | 54,690,808 | 1.97404 |
| 277 | 46,882,437 | 46,884,206 | 2.06730 |
| 509 | 42,475,524 | 42,477,351 | 2.06674 |

The third column uses \(\prod_{q\le z}(1-D_q/2^{27})\).
For any factor \(q\) of \(W\), half the subsets contain it and
automatically pass its trial. Above 277 all divisors of \(W\) are
units modulo every trial prime. Assuming uniform unit residues at
those primes and multiplying their separate rates predicts
\(S_{277}\prod_{277<q\le509}(1-1/(q-1))=42\,475\,860.0\).
The actual count is 336 lower.

## Prime density after screening

For a random integer the local pass rate through \(z\) is
\(D(z)=\prod_{q\le z}(1-1/q)\), with \(q\) prime. Assume that after
these measured local effects, a survivor has the same prime density
as a random integer of comparable size conditioned to pass the sieve.
Use the common rate
\[
             p_z=\frac1{D(z)m\log 2},\qquad
             \lambda_z=S_zp_z .
\]
At 509 the baseline pass rate is 0.08925588568 and the conditional
rate is \(4.865724\cdot10^{-8}\). Replacing \(m\) by the upper
log-size bound \(m+178\) moves the mean from 2.06674166 to
2.06674056. The model uncertainty is much larger than this variation.

Assuming independent prime indicators gives a binomial count with
probability \(1-(1-p_z)^{S_z}\) of a positive result. At 509 the
modeled probability of one or two primes is 53.20%, and of one
through four is 81.45%. Halving the rate drops the probability of
any prime to 64.42%.

## Dependence between related inputs

Pair \(h\) with \(ph\) for every divisor \(h\mid W/p\). At the 509
cutoff the exact counts show that joint survival depends on \(p\).
The independence column multiplies the two marginal counts and
divides by \(2^{26}\).

| \(p\) | Survive without \(p\) | Survive with \(p\) | Both survive | Independence |
|---:|---:|---:|---:|---:|
| 7 | 19,304,001 | 23,171,523 | 5,761,635 | 6,665,336 |
| 211 | 21,184,923 | 21,290,601 | 9,510,100 | 6,721,016 |

For example, \(211\equiv1\bmod35\), so the two candidates agree
modulo both 5 and 7. The sieve already accounts for these particular
dependencies. The remaining uncertainty concerns larger primes.

One sensitivity model gives all survivors a **shared** uniform
nonzero residue for \(B\bmod q\) at each further prime \(q>509\),
independent across primes. Apply a finite range of these filters whose
combined marginal pass probability is at least the assumed rate \(p\).
Independently thin the remaining positions to reach that marginal.
The resulting indicators allow shared exclusions. This models the
unknown arithmetic beyond the cutoff. The actual residues of \(2^m\)
are fixed.

At each such prime the two forbidden residues for \(B\) coincide
exactly when \(q\mid h-h'\). Distinct forbidden residues give a
joint pass rate \(1-2/(q-1)\), below the product of marginal rates.
A coincidence increases that product by a factor
\((q-1)/(q-2)\le509/508\). There are at most 19 coincidences since
\(0<|h-h'|<2^{178}<510^{20}\). The replay checks all nonzero residues
for \(h=29\,143\) and \(h'=4\,855\,687\) at 521 and 523, which give
one and two forbidden residues respectively.

Thus in this model each joint success probability is at most
\(Rp^2\), where \(R=(509/508)^{19}<1.038072\). More generally the
next calculation requires just this pair bound and the common rate.
For an integer count \(X\ge0\) and any positive integer \(k\),
\[
 \mathbf1_{X>0}\ge\frac{X(2k+1-X)}{k(k+1)}
\]
because \((X-k)(X-k-1)\ge0\) and the right side vanishes at zero.
With \(N=S_{509}\) this gives
\[
 \Pr(X>0)\ge\frac{2kNp-RN(N-1)p^2}{k(k+1)} .
\]
Taking \(p=4.8657\cdot10^{-8}\) and \(k=3\) gives **66.38%** as a
conditional lower bound. At half that rate with \(k=2\) the bound
is **50.41%**. The argument supplies no guarantee on the actual
prime count or the time to evaluate the Bernoulli windows.

    rtk proxy nice -n 19 python3 -B proth_divisor_odds.py
