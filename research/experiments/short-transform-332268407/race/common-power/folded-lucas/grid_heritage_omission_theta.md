# Does the 2,310 spacing reduce the number of expensive tests?

On **19,660,800 new pairs**, screening the destination through 2,657 gave **59.190% primes**. Requiring a prime 2,310 away gave **59.132%**. Building small divisibility rules into the prize-size numbers increases the fraction that survives a sieve. For the three progressions below, a position conditioned on survival through 4,096 has essentially the same prime probability in each, about **one in 15.51 million** in the fresh experiment.

A shared square count can encode enough information to locate a prime in at most 26 parity queries. Producing even one such answer by the tested sweep is prohibitive. The short answer alone gives no reduction in search time.

[Viewer](<../../../../../../Explore Prime Grid.html>) · [Earlier sample](grid_heritage_inverse.md) · [Arithmetic and replay](grid_heritage_omission_theta.py) · [Direct search projection](grid_census.md)

## Recount on both sides of the center

The installed scanner again checked 9,818,625 placements from displayed ↘ diagonal 31,881. The winner at width 150 was diagonal 34,191 with 30,702 upper, six central and 29,471 lower matches. The center crosses the fold. The other 60,173 pairs have gap \(2310=2\cdot3\cdot5\cdot7\cdot11\). Shared divisibility by those primes explains the high raw overlap. [Address formula and independent shift prediction](grid_census_diagonal.md)

I extended \(1+32768i\pm z\) to the paired destination \(1+32768i\pm(z+2310)\) with the same sign, \(-886\le z\le-737\). All 600 endpoint progressions have distinct residues. Sieving each progression to the square root of the largest value reproduced the earlier sample and gave the following new counts. Independent FLINT tests on the eligible pairs matched both signs separately.

| Row indices | Destinations passing 2,657 | Prime destinations | Prime sources among eligible | Both prime | Matched mean | Reference SD |
|---|---:|---:|---:|---:|---:|---:|
| 458,753–524,288 | 1,405,869 | 836,431 | 280,895 | 167,103 | 167,162.48 | 229.76 |
| 524,289–589,824 | 1,406,078 | 832,260 | 280,073 | 165,614 | 165,790.23 | 229.74 |

The reference randomly re-pairs the eligible endpoints within each sign, offset and 256-row block. The new count is 0.77 reference standard deviations below the mean. Screening the destination through 6,553 instead kept 1,266,401, including all 832,260 primes, or **65.719%**. This measures yield per surviving position on integers around 17–19 billion. The operations have different costs.

## A paired experiment on prize-size numbers

Use \(N=332192810,\ X=2^N,\ H=2^{N+44}\). For the fixed control take the saved [216,697 certified primes](grid_radial_seed.md#full-size-run), their product Q, and the first \(T=32768\) primes \(p_i\equiv5\bmod8\) in file order. Set \(q_i=Q/p_i\), \(L=N-\operatorname{bits}(\min_i q_i)=221340436,\ K=2^L\). Use 1,024 rows and
\[
 K\le x<2K,\qquad n_i=1+2m q_i(2x+1),\qquad A=2mQ(2x+1).
\]
The candidate is \(5\bmod8\) and \(p_i n_i=A+p_i\). For each m all 33,554,432 labels exceed X and are below \(16mX<H\).

| m | Product of primes through | Passed through 4,096 | Excluded |
|---:|---:|---:|---:|
| 2 | 2 | 4,435,370 | 29,119,062 |
| 2,310 | 11 | 10,883,464 | 22,670,968 |
| 6,469,693,230 | 29 | 14,317,343 | 19,237,089 |

For each row draw r modulo the odd primorial P through 4,096 using Python Random with seed 2310. Use the least \(x\ge K\) satisfying \(m(2x+1)=2(2r+1)\bmod P/(m/2)\). Every trial prime h dividing m sees only 1. At the other primes a strike is exactly \(p_i=-4Q(2r+1)\bmod h\). This couples all three grids so the sets of passing coordinates are nested. The x values are distinct within each grid. Different columns cannot duplicate a label since equality implies \(p_j(2x_r+1)=p_i(2x_s+1)\), with \(|x_r-x_s|<P\) and \(2^{512}P<K\).

A second implementation reconstructed Q modulo P from the certificate bytes and used integer remainders and linked lists of row indices for each prime. All three 4,194,304-byte masks agreed with the packed NumPy calculation. The replay checks their SHA-256 digests and performs direct gcd checks on sampled positions. The table measures small-divisor exclusions only.

## Why the advantage cancels

For the probability calculation use **fresh independent rows**, each x uniform in \([K,2K)\). Take 216,697 independent uniform 512-bit primes equal to 5 modulo 8, abort on duplicates and use the first T columns. The fixed controls above used different sampling. The [prime pool estimate](grid_circle_vaughan.md) on the eight eligible reduced classes modulo 120 gives a pool above \(0.99\cdot2^{511}/(4\cdot512\log 2)\). Thus the duplicate probability is below \(2^{-419}\), and the probability of a specified squarefree \(d>1\) dividing a successful \(q_i\) is at most \(d^{-0.85}\) by the placement count in the [step estimate](grid_radial_seed.md#distribution-of-the-product). Here \(L\ge221244458\) and \(q_i^3>H\).

Apply the [one-scale discrepancy calculation](grid_radial_seed.md#discrepancy-on-the-920562-scales) to \(2m,4m\) at each column. All six moduli are at most 25,878,772,920 and divide the cited common multiple. Charge \(6T2^{-59}+2^{-419}<2^{-40}\) for any discrepancy above \(2^{-100}\) or duplicate. Fix a good ordered list of factors, including the selected columns. The independent x draws now give independent rows. On the interval with endpoints \(1+2m q_i(2K-1)\) and \(1+2m q_i(4K-1)\), open on the left, subtract the prime-log counts for 1 modulo \(4m q_i\) from those for 1 modulo \(2m q_i\). The main term is the interval length divided by \(\varphi(4m q_i)\). The endpoints sum to less than four times the length, which exceeds X. The [small-modulus estimate](grid_radial_smooth_pnt.md) and the two endpoint discrepancies cost at most \(12\cdot2^{-143}+6\cdot2^{44-100}<2^{-45}\) in relative error. Thus for \(C=m/\varphi(m)\) the prime probability is between
\[
 a=\frac{C(1-2^{-45})}{\log H},\qquad
 u=\frac{C(1+2^{-45})(1+2^{-492})}{(N-1)\log 2}.
\]

Let \(W=2P,\ D=W/\varphi(W)\). Every trial prime outside m strikes one residue, so the probability of surviving is \(C/D\) with absolute error at most \(W/K<2^{-500}\). Every prime survives. Dividing the prime bounds by the survival bounds cancels C. For all three scales the reciprocal probability lies between **15,509,460 and 15,509,463**. This concerns a specified position conditional on its own survival. Ranking positions by other data and fixed candidate lists require separate analyses.

## Two bits for detection and 24 for location

Drop positions with \(p_i\mid n_i\) and those struck through 4,096. The first exclusion is safe because \(n_i>p_i\). Over the binary field let \(\Delta(z)=\sum_{j>0,\ j\ {\rm odd}}z^{j^2}\). At eligible positions
\[
 [z^{A+p_i}]\Delta^{17}=[z^{n_i}]\Delta^5=\tau(n_i)/2\bmod 2.
\]
The left side counts positive odd \(X',Y'\) with \(X'^2+16Y'^2=p_i n_i\), since taking the sixteenth power multiplies exponents by 16. Write \(p_i=b^2+4c^2\) and \(n_i=d^2+4e^2\) with positive odd coordinates. For each representation of \(n_i\), Gaussian multiplication with the two conjugates of \(b+2ci\) gives imaginary parts \(2(be\pm cd)\) up to sign. Exactly one is 4 modulo 8. Unique factorization recovers the representation by removing the unique Gaussian factor over \(p_i\) up to associates and conjugation. The odd real coordinate fixes the orientation and there are no axis cases since \(p_i\nmid n_i\). This gives the first equality. The [two-square count](grid_radial_theta_batch.md#the-coefficient) gives the second, including zero when two or more inert primes have odd multiplicity.

A prime always gives a mark. For any subset S of positions take \(B\ge\max_{r,i}(A_r+p_i)\). Its parity is the coefficient at B of
\[
 \Delta^{17}\sum_{(r,i)\in S}z^{B-A_r-p_i}.
\]
Keep multiplicities. Read one parity for each half of the rows. An odd half has \(2^{24}\) positions before filtering. One parity per bisection finds a mark, even with several hits. Two even halves can conceal primes.

At the largest m, two columns in the same row have coincident roots outside \(mQ\) only at primes dividing \(p_i-p_j\). The difference is below \(2^{511}\). Filling with primes starting at 31 gives product weight \(J=\prod h/(h-1)<1.701174\), with 409 the first prime beyond the size bound. With \(U=2^{110600000}\) the [Selberg pair bound](grid_reciprocal_wide.md#sieve-the-random-shift) loses primes dividing \(mQ\) in both harmonic variables and collision primes in one. The joint prime probability is at most
\[
 b=\frac{2 C^2(1+2^{-492})^2J}{\log^2 U}+\frac{U^2(1+\log U)^2}{K}.
\]
For a row containing j primes the odd indicator is at least \(j-j(j-1)\). Its expectation is between \(s=Ta-T(T-1)b\) and \(Tu<1/2\). Row independence gives probability at least \(1-((1+(1-2s)^{512})/2)^2>0.50478666\) that at least one half has odd prime count.

A marked composite has the form \(r d^2\) with r prime and \(d>4096\). For \(d\le2^{100}\) the prime r is in one reduced class modulo \(4m q_i\) on an interval of length \(4m q_i K/d^2\). Use [Brun–Titchmarsh](https://doi.org/10.1112/S0025579300004708) and sum \(1/d^2\). For larger d use one residue of x per \(d^2\) whenever possible. The per-position charge is at most
\[
 \frac{2C(1+2^{-492})}{4096(221244458-200)\log 2}
       +2^{-100}+\sqrt H/K .
\]
Across the grid this costs less than 0.000676411. After the bad-step charge and a \(216696\cdot2^{-511}\) miss allowance for one [order witness](grid_radial_order_tree.md#certificate), the fresh success lower bound exceeds **50.411% if the queries and proof can be completed**. This probability has no time budget attached.

## Producing the answer

On 3,120 coprime small cases the shared odd-square count agreed with the divisor rule, retaining 476 primes and 132 composites. The control skipped 144 multiples of their own omitted prime. After complete square removal, bisection on groups of 12 certified 192 primes and cancellation hid primes in 45 additional groups. On 64 rows with three columns at spacing 2,310 the Python sweep visited 2,593,625 odd ordinates. It took 338 ms versus 0.038 ms for FLINT to test the 192 supplied labels directly, medians of three single-thread runs. These are implementation timings at up to 32 bits.

Even arbitrary modular square filters have a limit for this sweep. Consider a true prime label and write \(M=p_i n_i=A+p_i\). Let the odd moduli used have lcm \(V\le\sqrt A/8\), and allow arbitrary powers of two. For every odd \(y\le\sqrt A/4\), \(M-16y^2\) is 1 modulo 8, hence a square at every power of two. At an odd prime \(h\mid V\) different from \(p_i\), M is a unit because \(n_i>V\). The quadratic character sum over y is \(-\chi_h(-1)\), by counting the solutions of a difference of squares with nonzero constant. At most two residues give zero. Hence at least \((h-3)/2\) give a nonzero square, with at least one also at 3. At \(p_i\) every nonzero y works since \(-1\) is a square. All these residues lift through every prime power.

The fraction at each odd prime exceeds or equals \(1/5\), and above \(2^{20}\) exceeds \(2^{-1.00001}\). There are fewer than \(2^{19}\) smaller odd primes and at most \(166096683/20\) larger ones dividing V. By the Chinese remainder theorem the combined fraction among odd residues exceeds \(2^{-9523000}\). Counting full periods of \(2V\) gives more than **\(2^{156500000}\)** surviving y values on a prime label. Enumerating the survivors individually is infeasible. Methods that sum whole regions need a separate cost analysis. The existing [tangent-block sweep](grid_circle_arcs.md) still takes a number of blocks on the scale of the cube root of M.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_heritage_omission_theta.py
~~~
