# One base for the ternary grid and a limit on compressing the shared power

The deeper screen proved **1,293,918 additional candidates composite**. It leaves **10,324,926** positions of unknown primality. A single power of **2,275** can identify every prime in any subset. All 1,470 individual checks and seven small pooled tests agreed with FLINT. The direct pooled implementation lost to individual tests on the larger controls.

On the modeled 50% prefix, even a common fraction with a variable numerator and denominator needs at least **89.8 years of writes** on a successful run under the storage assumptions below. The bound measures one specific way to carry the shared power. Extracting only the final prime positions remains open.

[Replay](grid_parallel_pellseed.py) · [Grid and earlier sieve](grid_parallel_pellternary.md) · [Density controls](grid_parallel_pellrate.md) · [Bernoulli approximation](grid_parallel_pelllambert.md)

## What the deeper sieve eliminated

Use \(s=332192932,\ R=2^s,\ t=67108863,\ N_j=1+R3^j\) for \(1\le j\le t\). The labels range from 100,000,038 to 132,019,102 digits.

| Screen | Remaining | Extra eliminations |
|---|---:|---:|
| All primes through 65,536 | 11,618,844 | |
| All primes through 262,144 | 10,329,678 | 1,289,166 |
| Six further progressions | 10,324,926 | 4,752 |

For every trial prime \(p>3\), the [sieve](grid_parallel_pellternary.py) starts with \(3R\bmod p\), doubles the table length by shifting already computed entries and checks a whole period. The number of strikes over \(p-1\) positions is independently determined by \(d=\operatorname{ord}_p(3)\). It is \((p-1)/d\) when \((-R)^d=1\bmod p\), and zero otherwise. Each nonempty progression passed separate checks of its first residue and period. On one low-priority CPU thread the full screen through 262,144 took about five seconds.

The six further divisors arose while looking for exact controls on the pooled squaring sequence. The replay checks primality of each divisor, the exact period, the sample position and each newly removed label by direct substitution.

| Divisor | Example j | Period | Additional eliminations in this order |
|---:|---:|---:|---:|
| 746,497 | 26,988 | 23,328 | 1,357 |
| 1,179,649 | 552,136 | 589,824 | 39 |
| 1,492,993 | 238,728 | 746,496 | 41 |
| 270,271 | 593 | 12,870 | 2,355 |
| 1,990,657 | 21,188 | 31,104 | 950 |
| 8,503,057 | 5,972,772 | 1,062,882 | 10 |

A separate C++ check generated the initial multiplier by binary powering and walked each cycle by multiplying by three until the starting residue returned. The SHA-256 digests matched at both cutoffs. Bit zero corresponds to position one.

~~~text
262144   561a0bac8c4a79b8b43f6e02d63c2e441a83bea6d962d736176d1bfc69597eb3
extended 7f4170925ee7ccb8f04da72c06704985cf6b499985850c314fb1b0b9f8613f6e
~~~

Using the [independent density model](grid_parallel_pellternary.md#experiments-and-cost) at the uniform cutoff 262,144 gives a multiplier of 22.2243300 and a 57.89% chance of a prime somewhere on the entire row. The 50% prefix ends at \(H=52{,}258{,}292\), with 8,043,589 individual tests and 3,005,148,013,033,991 binary squarings. The prior 65,536 cutoff took 9,047,767 modeled tests. These are model calculations before the six additional progressions. On [224 smaller rows](grid_parallel_pellrate.md), 120 contained a prime against 122.53 modeled. These controls cannot establish the probability for this particular row.

## One exact power for every subset

More generally take \(s\ge28,\ s=4\bmod24\) and \(1\le j\le h\le s/2\). For any selected subset let Q be its product or least common multiple. Put
\[
 g=2275=5^2\cdot7\cdot13,\qquad
 E=2^{s-2}3^h,\qquad Y=g^E\bmod Q.
\]
Then
\[
 G=\gcd\big(Q,(Y+1)(Y^2+1)\big)
     =\prod_{j\ \mathrm{selected},\ N_j\ \mathrm{prime}}N_j.
\]
Every prime divisor q contributing to G sees either \(Y=-1\) or \(Y^2=-1\). Thus the order of g at q is divisible by \(2^{s-1}\). Its label is one modulo \(2^{s-1}\), so if q were a proper divisor both factors would exceed or equal \(1+2^{s-1}\). This contradicts \(R3^{s/2}+1<(1+2^{s-1})^2\). A prime label divides no other label, since it would divide a nonzero difference of powers of three smaller than itself.

To prove that every prime appears, first reduce the 12 possible classes using \(2^{24}=3^{12}=1\bmod455\).

| j modulo 12 | Test at a prime \(p=N_j\) |
|---|---|
| 1, 7 | Divisible by 7 |
| 2, 6, 10 | Divisible by 5 |
| 0, 3, 5, 9, 11 | \((91/p)=-1\), hence \(g^{(p-1)/2}=-1\bmod p\) |
| 4, 8 | \((5/p)=-1\) and \(91^{(p-1)/4}=1\bmod p\), hence \(g^{(p-1)/4}=-1\bmod p\) |

The two quadratic characters follow by reciprocity since \(p=1\bmod4\). For the fourth-power claim set \(y=2^{s/2}3^{j/2}\) and \(\pi=1+iy\). This is a primary Gaussian prime of norm p. The primary factors of \(-91\) are \(-7,3+2i,3-2i\). In quartic reciprocity the signs are positive because \((p-1)/4\) is even. The same condition gives \((-1/\pi)_4=1\).

Compute \(\pi^{12}\bmod7\) in the quadratic field and \(\pi^3\bmod13\) at \(i=5,8\), respectively. The entries below are exponents of the imaginary unit i. Their sums are zero modulo four, giving the required quartic symbol 1.

| j modulo 12 | y modulo 91 | At −7 | At \(3+2i\) | At \(3-2i\) |
|---:|---:|---:|---:|---:|
| 4 | 36 | 2 | 2 | 0 |
| 8 | 51 | 3 | 0 | 1 |

Multiplication of either exponent by the odd number \(3^{h-j}\) preserves the minus sign. This proves the pooled formula. It also gives one individual primality test with the choice of quarter or half exponent fixed by j. For the product readout,
\[
 \left\lfloor (G-1)/R\right\rfloor\bmod R
        =\sum_{j\ \mathrm{prime\ position}}3^j.
\]
All higher terms carry \(R^2\), and the sum is below R. Its base-three digits identify every hit.

## Small exact comparisons

For \(s=28,52,\ldots,484\) and \(j\le s/2\), FLINT and the two possible endpoints agreed at all 1,470 labels coprime to 455, giving 27 half-exponent primes, seven quarter-exponent primes and 1,436 composites. The prime cases cover all seven allowed classes. Requiring a nontrivial quarter power on the first 24 actual primes eliminated **every smaller positive base**. The last competitor, 1,561, failed at \(s=340,j=53\). This minimality applies to the stated family and test.

Across the first seven rows, the pooled product agreed with individual primality for all 196 labels, including when multiplying E by three and five. The table gives median CPU microseconds over three runs with the product inputs prepared. The direct and split controls use base 91 on odd positions and 5 on even positions. The replay checks every Jacobi sign. The split control uses one power per base on its own group.

| s | Positions | Prime | Individual | Two groups | One group |
|---:|---:|---:|---:|---:|---:|
| 28 | 7 | 2 | 4 | 4 | 3 |
| 52 | 14 | 2 | 19 | 16 | 22 |
| 76 | 21 | 1 | 44 | 64 | 114 |
| 100 | 28 | 1 | 88 | 222 | 395 |
| 124 | 35 | 1 | 150 | 664 | 907 |
| 148 | 42 | 4 | 233 | 1,343 | 2,120 |
| 172 | 49 | 1 | 362 | 2,709 | 3,766 |

## A lower bound on the common modulus

Use the 262,144-screened prefix through H, before the six extra progressions. Write \(\Lambda\) for its least common multiple. Restrict temporarily to the 5,426,923 positions in the suffix from \(17{,}000{,}001\) through H. Let \(D=35{,}258{,}291\) be the span and P their product. The sum of \(\lfloor\log_2(N_j-1)\rfloor\) is 2,100,654,894,226,234. The replay verifies all floors by interval arithmetic and one integer ratio.

For a prime power \(q^a\), let b count the suffix labels divisible by it. All b positions fall into one residue class modulo \(d=\operatorname{ord}_{q^a}(3)\) when \(b>0\). The excess multiplicity beyond the least common multiple at this layer is \(\max(0,b-1)\le\lfloor D/d\rfloor\). That is exactly how many factors \(3^r-1\), \(1\le r\le D\), are divisible by \(q^a\). Sum over a to obtain
\[
 \frac{P}{\operatorname{lcm}(\mathrm{suffix})}\mid\prod_{r=1}^D(3^r-1),
 \qquad
 \log_2\Lambda>2100654894226234-\frac{D(D+1)}2\log_2 3.
\]
The shorter suffix reduces the quadratic overlap penalty. In particular \(\log_2\Lambda-1>L=1{,}115{,}484{,}110{,}583{,}536\). A common dense residue needs over **139.43 decimal TB**. Writing it once per final squaring at 320 GB/s would take over **4,589 years**. Splitting the same labels into dense pools preserves this lower bound on their combined widths.

## Could a much smaller fraction carry each step?

Let \(X_i=g^{3^H2^i}\bmod\Lambda\). At every step allow any reduced signed rational \(a_i/b_i\) with \(a_i=X_i b_i\bmod\Lambda\) and denominator coprime to \(\Lambda\). Define \(h_i=\log_2\max(|a_i|,|b_i|)\). Each transition satisfies
\[
 h_{i+1}=2h_i\qquad\text{or}\qquad 2h_i+h_{i+1}\ge L .
\]
Indeed \(a_i^2 b_{i+1}-a_{i+1} b_i^2\) is divisible by \(\Lambda\). If it vanishes, reduced fractions square exactly. Otherwise its magnitude is at least \(\Lambda\) and at most \(2^{1+2h_i+h_{i+1}}\).

At \(17\le i\le s-2\), \(X_i\) is one modulo the first three divisors in the extra table, whose predecessors divide \(2^{17}3^{12}\). At 270,271 it cannot be one, since \(270270=54\cdot5005\), \(\gcd(5005,6)=1\), and \(g^{54}=254854\bmod270271\). Thus \(a_i-b_i\) is a nonzero multiple of the product of the first three divisors, forcing \(h_i\ge59\).

Choose \(k=45\), so \(59\cdot2^k\ge L\). Each window of k heights obeys
\[
 h_i+\sum_{r=i}^{i+k-1}h_r\ge L.
\]
If all transitions double, the left side is \(2^k h_i\). Otherwise, through the first failure to double at step m, the sum including the extra initial term is \(2h_m\). The next height supplies the rest. Summing overlapping windows over n values gives \(\sum h_i\ge(n-k+1)L/(k+1)\). At some step \(h_i\ge L/3\), since a whole window below that threshold would double throughout.

* Writing even the larger component in dense binary at each step costs over 99.78 years at 320 GB/s. One component exceeds 46.47 TB at some step.
* Suppose instead each step is given by a rational function of \(3^j\) with integer coefficients below R in magnitude, degree at most d and invertible denominators at all labels. Substituting \(3^j=-1/R\bmod N_j\) and multiplying top and bottom by \(R^d\) gives a common fraction with height below \((d+1)s+1\). If there are extraneous common factors, reduction only decreases this height. At some step the degree must reach at least 1,119,313. This bound allows sparse high-degree expressions.

After the six progressions have been removed, the four auxiliary divisors no longer apply. Deleting at most 4,752 labels reduces the log bound by less than \(4752\cdot438557964\), leaving \(L'=1{,}113{,}400{,}083{,}138{,}608\). **If the remaining prefix contains a prime**, its order at base g has two-part at least \(2^{s-1}\). For \(0\le i\le s-3\), \(X_i\) is then neither zero nor either sign of one at that prime. This forces \(h_i\ge1\). With \(k=50\) the same window argument gives **89.83 years** for writing dense rational components. These bounds concern explicit intermediate states. An algorithm computing a terminal signal directly could have different costs.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pellseed.py
~~~
