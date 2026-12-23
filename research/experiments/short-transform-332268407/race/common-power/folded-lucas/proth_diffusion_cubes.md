# Can diffusion rank differences of consecutive cubes?

On 46,434 small candidates surviving trial division, the highest scores selected **219 primes against 226.39 expected** for uniform sampling. On numbers over 100 million digits the corresponding test selected **9,688 survivors of a deeper sieve against 9,702.61 expected**. Primality of the remaining large candidates is unknown.

The shared sieve identified 6,840,166 distinct prize-size composites in 2.85 CPU seconds. Diffusion added 0.13 seconds for ranking. A separate subgroup calculation reproduced the counts, rankings at the cutoff, and degree extremes. The results support using the shared arithmetic for early factor checks. The expensive prime search still lies ahead. [Replay](proth_diffusion_cubes.py)

## Constructing the sample

Take \(m=3^{13}=1{,}594{,}323\), \(r=76\), \(x=2^r pv\), and
\[
 A=3^{(m-1)/2}x^m,\qquad N_\sigma=3A^2+\sigma 3A+1,\quad \sigma=\pm1 .
\]
The two numbers are \((A+1)^3-A^3\) and \(A^3-(A-1)^3\).
Use primes \(32768\le p<65536\) and odd \(8192\le v<16384\) coprime to three.
Each \(s=pv\) identifies its unique large prime since \(v\) is smaller than every p.
Both signs together give distinct numbers since A is even and \(3t(t+1)+1\) increases with positive t.
Arb interval evaluation gives **100,588,641 to 102,507,193 digits**.

### Exact factor screen

Put \(D=6m\). The product \(N_+N_-=z^2-z+1\), where \(z=(3x^2)^m=3A^2\).
Any prime divisor q exceeds three and gives z order six. Since m is a power of three, \(3x^2\) has order D modulo q. Thus test only primes \(q=1+Dk\).
There are 30 through \(2^{31}\) and 237 through \(2^{34}\).

For each q set \(K=3^{(m-1)/2}2^{rm}\bmod q\). Each sign has two targets
\[
   (pv)^m=(-3\sigma\pm\sqrt{-3})/(6K)\pmod q.
\]
All four are m-th powers. For each quadratic root a in the A coordinate, \(3a^2\) has order six, so
\((a/K)^{6k}=(-1)^k/(3/q)=1\) by quadratic reciprocity, where the denominator is a Legendre symbol.
This is the membership test in the image of the power map.

Store all v in buckets keyed by \(v^m\), with one bit per v. For each p multiply the targets by \(p^{-m}\) and mark whole buckets. If \(p=q\) both candidates are 1 modulo q. At full size this shares 5,760 modular powers across 8,271,900 pairs per trial prime. A separate implementation used discrete logs in the subgroup of order \(6k\). Direct substitution also checked 512 signed inputs through the full cutoff.

| Cutoff | Factor incidences | Distinct composites | Remaining |
|---|---:|---:|---:|
| \(2^{31}\) | 6,915,697 | 5,856,675 | 10,687,125 |
| \(2^{34}\) | 8,513,481 | 6,840,166 | 9,703,634 |

The second stage removed 9.20% of the earlier survivors. Since every prime survives, this concentrates any primes in that group by a factor of 1.1014. The corresponding [earlier Proth sieve](proth_eta_band34.md) removed 8.81% in the same interval of factor sizes.

### Diffusion rule and evaluation

At a fixed sign let \(F(p,v)\) denote the earlier survival indicator. Evolve F on the product of two complete graphs. Independently keep each coordinate with probability one half and otherwise redraw it uniformly, including its current value. This is the heat kernel at time \(\ln 2\) for the generator \((P_p-I)+(P_v-I)\), where each P averages over its coordinate.
The new value is one quarter of the sum of F, its row mean, its column mean and its global mean.
On survivors with a fixed sign, rank by decreasing row mean plus column mean. Break ties by smaller p and then smaller v.

At prize size use \(2^{31}\) for the early mask, select the top 0.1% rounded down per sign, and measure survival through \(2^{34}\). The program freezes the picks before computing the second mask. The aggregate survivor counts were already known when designing this test.
The SHA-256 of the zero-based row-major indices, minus then plus, little-endian uint32, in replay order is
**3596d9520098f40eeb3cbecfeea4c6f4f8760274f36941bfd39d29ce716241be**.

For true prime labels use m = 3, \(37\le r\le60\), primes in \([129,512)\), odd v in \([1,128)\) coprime to three, and the first 30 eligible trial primes through 1,117. Take the top tenth rounded down in each of the 48 sign and exponent groups. The 136,224 raw numbers yield 46,434 survivors including 2,273 primes. The replay checks all early masks by gcd with the product of trial primes, all labels with the proof below and a FLINT probable-prime check, and all selections with FLINT's proving routine.

| Endpoint | Selected | Hits | Uniform mean | Uniform SD | Ratio |
|---|---:|---:|---:|---:|---:|
| Small, proven prime | 4,624 | 219 | 226.39 | 13.92 | 0.96735 |
| Large, survives deeper sieve | 10,686 | 9,688 | 9,702.61 | 29.87 | 0.99849 |

The uniform comparison sums means and variances for independent sampling without replacement within each group. The large result consists of 4,815 minus and 4,873 plus survivors from 5,343 selections each.

### Primality proof

Write \(B=2^{rm}\), \(C=3^{(m-1)/2}(pv)^m\), so \(A=BC\).
In both experiments \(B>3C^2+3C+1\). At full size \(pv<2^{30}\), so \(3C^2<2^{62m}\).
For odd N in this family, a witness
\[
    a^{(N-1)/2}=-1\bmod N
\]
proves primality. Indeed \(v_2(N-1)=rm\), hence the order of a modulo every prime factor is divisible by B.
In any composite split \(N=(1+Bu)(1+Bv')\) with positive integers \(u,v'\),
\[
 u+v'=\sigma3C+Bt,\qquad uv'=3C^2-t
\]
for integral t. Negative t makes the sum negative. Positive t contradicts \(u+v'\le uv'+1\). At zero the minus sign gives a negative sum and the plus sign a negative discriminant. This excludes every composite split.
For a prime, Euler's criterion supplies the witness for any base with Jacobi symbol \(-1\). The long exponentiation still needs to be computed.

## How much can sampling help, even with an ideal starting point?

These bounds use the actual survivor masks and hold for **any** placement of primes among them. They apply to specified sampling rules. The deterministic ranking above is measured separately.

| Sign | Survivors | Live cells per row | Live cells per column |
|---|---:|---:|---:|
| Minus | 4,852,025 | 1,509–1,681 | 1,684–1,854 |
| Plus | 4,851,609 | 1,520–1,697 | 1,692–1,869 |

* Draw proportionally to the diffused survival score on the final mask. Allow arbitrary diffusion times on each coordinate and free sign choice. On live cells the score is a nonnegative mixture of a constant and the two degrees. For each degree vector d, the total weight over cells is \(d\cdot d\). Relative to uniform sampling among all \(L=9{,}703{,}634\) survivors, the mass of any cell increases by at most the maximum of \(L\max d/(d\cdot d)\) and \(L/L_\sigma\), where \(L_\sigma\) counts the sign. This gives **under 2.12×** on the initial draw.
* Start anywhere, even with perfect information, and finish with two alternating coordinate redraws. Fix the sign and order before the two draws. Each redraw is uniform among live completions, allowing the current coordinate. The final cell is taken directly. For any given output there is a unique intermediate cell. Its row and column degrees determine the two choice counts. If up to t previous tests were removed, at most t deletions touch that row or column combined since the intersection itself is live. For minima \(d\le e\) their degree product is at least \((d-t)e\). Each output therefore gains at most \((L-t)/((d-t)e)\) over uniform sampling among remaining cells. For \(0\le t\le12\) this is **under 3.85×** even with free sign choice. With uniform comparison within the selected sign the caps are 1.925× and 1.902×. Ranking multiple proposed endpoints, conditioning on the final draws, or directly testing a chosen center changes the sampling rule.

## Adaptive searches with hidden factors

The following separate model asks how much information earlier factor reports might transmit through shared residue classes. It assumes one independent uniform multiplier \(c_q\) in each \(\mathbb F_q^*\) above \(2^{34}\), common to all labels for that q. Replace \(s=pv\) by \(c_qs\) for that test. Keep the real early mask. Fix any finite upper cutoff. Success in this model means escaping these randomized divisibility tests. The real integers have fixed multipliers equal to one, so the following estimates are model results only. [Bound and exhaustive check](proth_diffusion_cubes_model.py)

Let \(R=2m=\varphi(D)\). For a label i each eligible q has a forbidden set \(S_i(q)\) of R shifts by the root test above. Its prior probability of rejection is \(a_q=R/(q-1)=1/(3k)\). Write \(p_0=\prod_q(1-a_q)\).

An adaptive policy learns the entire vector of divisibility results for every label it queries. Freeze the policy's randomness. Each possible history restricts each shift independently to those values consistent with the replies. The next unqueried label is then fixed. If all previous labels missed q and their forbidden sets are disjoint from the new one, the remaining shifts still include the whole forbidden set for the new label. Conditional survival at q can only decrease. Otherwise the ratio to prior survival is at most \(1/(1-a_q)\).

Use \(B_0=2^{43}\), \(X=2^b>B_0\), \(K_0=\lfloor(X-1)/D\rfloor\). Charge every q through X the full log ratio, bounded by \(1/(3k-1)\).

* Through \(B_0\) the sum above \(2^{34}\) is at most 0.229614 by enumeration, rounding each term upward in units of \(2^{-64}\).
* Write \(\pi_D(t)\) for the number of eligible primes up to t. Above \(B_0\) through X, partial summation of \(1/q\) with the Brun–Titchmarsh bound \(\pi_D(t)\le2t/(R\ln(t/D))\) gives a log cost at most
\[
 \frac{B_0}{B_0-1-R}
 \left(\frac{2}{\ln(X/D)}+2\ln\frac{\ln(X/D)}{\ln(B_0/D)}
                -\frac{R\pi_D(B_0)}{B_0}\right).
\]
Here \(\pi_D(B_0)=95{,}718\).
* Above X, overlapping forbidden sets for distinct multipliers imply \(q\mid s_i^D-s_j^D\) since the ratio of corresponding A roots raised to the sixth power is one. Opposite signs at identical s have disjoint sets. For at most h distinct other multipliers, the product of absolute nonzero differences is bounded by \(2^{30Dh}\), as every \(s<2^{30}\). Thus at most \(30Dh/b\) such primes can exceed X. Their total log cost is at most \(30Dh/[b(3K_0+2)]\).
* For q above X hit by any earlier label, upper-bound the remaining ratio product by replacing the indicator of earlier hits with the indicator of a hit anywhere in the L labels. The latter indicators are independent over q. Each has probability at most \(L/(3k)\) by a union bound. Taking expectations bounds the log of the expected product by
\[
  \sum_{k>K_0} L/[3k(3k-1)]\le L/(6K_0).
\]
This expectation step follows the history-dependent posterior bound, so it includes adaptive choices.

Combining the four terms, the unconditional survival probability of each fresh pick is below \(2.944p_0\) for the first 13 positions (\(h=12,b=51\)). Even using the entire pool as the cap on prior distinct multipliers (\(h=8{,}271{,}900,b=71\)) gives less than \(7.87p_0\). A policy that stops early can be extended with arbitrary fresh picks for a union bound.

For a scaled check, enumerate all 46,656 possible shift vectors at q = 19, 37, 73 for m = 3, x = 5, 7, 11 and both signs. Pick the remaining label of highest conditional survival probability at each step. Across 511 histories, the conditional calculations match the exhaustive counts. The six pick positions have 23,760, 30,510, 35,397, 23,625, 18,576 and 10,692 successes.

## Additional checks on related candidates

For a primitive cube root of unity \(\omega\), the cube differences are norms of \(1+\sigma(1-\omega)A\). Five examples from the related family \(\operatorname{Norm}(1+\omega^j(c+\omega)^m)\) also gave explicit factors. These counts are separate from the diffusion sample.

| c | m | j | Digits | Prime factor q | Root w modulo q |
|---:|---:|---:|---:|---:|---:|
| 3 | 129,140,163 | 1 | 109,136,099 | 3,874,204,891 | 2,094,712,797 |
| 3 | 129,140,163 | 2 | 109,136,099 | 144,895,262,887 | 44,474,092,006 |
| 3 | 120,932,352 | 1 | 102,199,694 | 725,594,113 | 362,773,728 |
| 3 | 136,048,896 | 1 | 114,974,656 | 189,380,063,233 | 166,431,639,004 |
| 200,001 | 9,437,184 | 2 | 100,053,612 | 169,869,313 | 131,369,883 |

For each row \(w^2+w+1=1+w^j(c+w)^m=0\bmod q\). An independent integer check with \(\ell=c^2-c+1\) gives \(1+\ell^m+T_m=0\bmod q\) from
\(T_0=-1\), \(T_1=-c-1\) for \(j=1\) or \(2-c\) for \(j=2\), and \(T_{n+2}=(2c-1)T_{n+1}-\ell T_n\). The two bounds \(\ell^m+1\pm2\sqrt{\ell^m}\) gave identical decimal lengths in Arb.

## Reproduction

Run each script from this directory. The main replay took 6.17 CPU seconds including validation and the model took 0.24. Both used one low-priority local thread.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_diffusion_cubes.py
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint==0.9.0 --python 3.12 python -B proth_diffusion_cubes_model.py
~~~
