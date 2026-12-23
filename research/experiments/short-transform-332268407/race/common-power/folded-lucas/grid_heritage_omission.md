# One Euler exponent for 216,697 candidates

Omitting a different 512-bit prime from a product in each column lets **every column use exactly the same exponent**. A second construction shares the long squarings across all rows. The full-width implementation is too expensive. On a reduced grid with labels up to 602 bits, 48 individual powers took 2.13 ms, sharing within rows took 3.87 ms and combining the rows took 34.09 ms.

On the fixed prize-size grid, two independent screens through 4,096 excluded **76,275,405 of 87,762,285 distinct candidates**. The remaining **11,486,880** have unknown primality. The fixed grid uses the [certificates from the 573 Prime Grid matches](grid_radial_seed.md). [Arithmetic, screening and timing replay](grid_heritage_omission.py)

| Columns × rows | Fresh draw, probability above if completed | Expected years of dense writes for a full pass, above | One-year chance below with uniform order |
|---|---:|---:|---:|
| 216,697 × 405 | 50.03714419% | 6,951 | 0.0481% |
| 8,192 × 9,775 | 50.00179421% | 6,507 | 0.0180% |

The table describes fresh random experiments. It grants free trial division through **150 million**, removal of duplicates and shared divisors, and the final proof. The time columns charge one full-width write per long multiplication at 320 GB/s for 365 days. The last column allows stopping on success. The upper bounds apply to this implementation and ordering. They leave open methods for reading the result without maintaining the combined residue.

## Construction and error-free exclusions

Use \(N=332192810,\ X=2^N,\ H=2^{N+44}\). Draw the [certified step](grid_radial_seed.md#distribution-of-the-product) \(Q=\prod_{i=1}^{216697}p_i\) with the original fallback and abort on duplicates. Use the first T primes in draw order for the columns, where T is one of the two widths in the table. Define
\[
 q_i=Q/p_i,\quad d=\operatorname{bits}(\min_i q_i),\quad L=N-d,\quad K=2^L .
\]
For a uniform 89-bit prime v, uniform z modulo K and R independent uniform tickets \(0\le t_r<v\) sampled with replacement, set
\[
 x_r=K+((z+t_r)v^{-1}\bmod K),\qquad n_{ri}=1+2q_i x_r .
\]
Here \(221244458\le L\le221461153\), the ratio of the largest to the smallest step is below two, and \(X<n_{ri}<8X\). The labels have 100,000,001 or 100,000,002 digits. All \(q_i^3\ge2^{332194968}>H\).

At a small prime h the sieve removes column i of row r exactly when \(p_i=-2Qx_r\bmod h\). Coalesce repeated numbers, then drop both members of every distinct pair sharing a divisor greater than one. A prime label dividing another would force their ratio to be a positive integer below eight and one modulo \(2Q/\operatorname{lcm}(p_i,p_j)\). Only equality is possible.

## One exponent per row and one chain across rows

In row r use exponent \(vQx_r\). Its ratio to \((n_{ri}-1)/2\) is the odd number \(vp_i\). Euler's criterion at every prime label requires
\[
 2^{vQx_r}\equiv(-1)^{(n_{ri}^2-1)/8}\pmod{n_{ri}}.
\]
The product of the retained labels in a row serves as one modulus. Reducing the common result gives every row decision. A standalone row can omit v.

For a group spanning rows, write \(vx_r=b_rK+z+t_r\) with \(v-1\le b_r\le2v-1\). Compute the wrap as \(-(z+t_r)K^{-1}\bmod v\), replacing \(v-1\) by \(-1\) if \(z+t_r\ge K\) and that residue occurs. Add v to the wrap to get \(b_r\). Form two Chinese remainder words taking the respective values \(2^{b_r}\) and \(2^{t_r}\) at the row products. Start at the first word. Read exactly L bits of z from high to low, squaring and shifting left by the current bit. The exponent at row r after j bits is \(2^j b_r+\lfloor z/2^{L-j}\rfloor\). Multiply by the second word and raise the result to Q. This gives the required power simultaneously at all labels. Grouping is arbitrary after the coprimality checks.

Verify the first Euler pass by the [order and discriminant proof](grid_radial_order_tree.md#certificate) with the 216,696 factors of \(q_i\) and one fresh uniform nonzero base modulo the label. Count a proof failure as a lost draw. A prime misses the full order with probability at most \(216696\cdot2^{-511}\).

## Evidence at both scales

The fixed run uses the recorded Q, \(L=221340436,\ v=2^{89}-1\), and Python's Random seeded with 2310 for z and the 405 tickets. The tickets are distinct. Equality between columns i and j would imply \(p_jx_r=p_ix_s\), so \(z/K\) would lie within \(2^{601}/K\) of a rational with denominator below \(2^{511}\). The nearest such rational to the first 1,200 fractional bits was farther than \(2^{-1199}\). This certifies distinctness of all positions.

| Last trial prime | Survivors |
|---:|---:|
| 67 | 22,102,745 |
| 719 | 14,471,278 |
| 4,093 | 11,486,880 |

The replay packs 405 row flags into 51 bytes per column, low bit first, one for survival. It computes column residues by dot products of 32-bit limbs with exact integer sums below \(2^{53}\). On one run the screen, setup and 9,744 direct wheel comparisons took 10.58 single-thread CPU seconds. An independent integer implementation multiplied the archived primes modulo the odd wheel, reconstructed row values modulo the wheel by division modulo v times the wheel, and used linked lists of row indices at each residue. It reproduced the entire 11,051,547-byte mask. Its SHA-256 was c6335c29ded0ed423df58d035b9338c365ad43e83fe2e67f37b494ad0f49091e.

For 24 small grids, including duplicate tickets and the negative wrap, the combined chain matched direct integer exponentiation on all 1,402 retained entries. All 595 prime entries passed and received proofs. FLINT classified every original label independently. The three larger controls each started with 256 entries. All six prime entries passed and received proofs. The timing medians use five rotations and include the product and address work for the shared methods. They exclude the common filtering and final proofs. The joined implementation uses a Python loop for the L squarings and GMP for the arithmetic.

| Maximum bits | Retained | Primes | Individual Euler ms | Row ms | Joined ms |
|---:|---:|---:|---:|---:|---:|
| 163 | 42 | 2 | 0.158 | 0.182 | 1.327 |
| 322 | 48 | 3 | 0.618 | 0.837 | 7.953 |
| 602 | 48 | 1 | 2.133 | 3.870 | 34.091 |

## Fresh-draw bound

For each fixed index i the other 216,696 factors have the original independent distribution before duplicate abort. The [step discrepancy calculation](grid_radial_seed.md#discrepancy-on-the-920562-scales) applies with the same upper height and the same divisor inclusion estimate because the number of factors decreased. Its one-scale expectation is below \(2^{-159}\). Charge \(T2^{-59}+2^{-419}\) for any discrepancy above \(2^{-100}\) at scale two or any duplicate. Condition on the remaining Q values. The estimate is uniform in the endpoints, so choosing K after seeing Q is permitted.

For uniform \(K\le x<2K\), use the interval from \(1+2q_i(K-1)\) exclusive through \(1+2q_i(2K-1)\) inclusive. Its length is at least X. The sum of the endpoints divided by the length is below four. The [prime-log argument](grid_reciprocal_flat.md#one-independently-translated-row) has relative error at most \(0.2/((N-1)\log 2)^2+2^{-55}<2^{-45}\). The prime probability lies between
\[
 a=\frac{2(1-2^{-45})}{\log H},\qquad
 u=\frac{2(1+2^{-45})(1+2^{-492})}{(N-1)\log2}.
\]

For two columns, exclude primes dividing \(2Q\) from the sieve. Other primes forbid two residues unless they divide \(p_i-p_j\), in which case they forbid one. Put \(J=\max_{i\ne j}\prod_{h\mid p_i-p_j,\ h\text{ odd prime}} h/(h-1)\). The difference is below \(2^{511}\). Filling with the smallest odd primes first bounds J by the product through 379, below 5.33057. Adding 383 would exceed the size limit. With \(U=2^{110600000}\) the [Selberg harmonic bound](grid_reciprocal_wide.md#sieve-the-random-shift) gives the pair upper bound
\[
 B_2=\frac{8J(1+2^{-492})^2}{\log^2 U}+
 \frac{U^2(1+\log U)^2}{K}.
\]
Indeed both harmonic variables lose primes dividing \(2Q\), and just one loses the odd collision primes. Thus one row has a hit with probability at least \(h=Ta-\binom{T}{2}B_2\), and at most \(Tu\).

For any function of x the [shared-denominator calculation](grid_reciprocal_star_bounds.md#averaging-over-the-common-choices) bounds the variance of its ticket average over v and z by \(\lambda\) times the uniform variance. Every v is invertible modulo K. Counting 89-bit primes per wrap and using \(L+89<222000000\) gives
\[
 \lambda\le\frac{222000000(1+\pi^2/4)\,89\log2}{88\cdot0.99\cdot2^{88}}
 <1.762\cdot10^{-18}.
\]
Apply this to the row-hit indicator. Conditional on v and z the rows are independent. The second derivative of \(1-(1-x)^R\) is at least \(-R(R-1)\), so the success lower bound before step and proof losses is
\[
 1-(1-h)^R-\binom R2\lambda Tu .
\]

### Composite Euler passes

Adapt the [fixed-base proof](grid_sphere_liftorder.md#uniform-error-bound-for-a-fresh-draw) to the multiplier \(vp_i\). A pass implies \(2^{2vQx}=1\bmod n\). Charge \(2^{-511}+1/K\) for \(p_i\mid n\), so n is coprime to all of Q. Set \(S=\sqrt H,\ D=2^{2^{22}},\ J_0=2^{601},\ A=1+\log S\).

* For a divisor \(D\le b\le S\), if the order of two modulo b shares a prime f with Q, some prime divisor of b is one modulo f. Charge \(216697(A+S/K)2^{-511}\).
* Otherwise the order r divides \(2vx\). At \(r\ge J_0\), \(r/\gcd(r,2v)\ge2^{511}\), giving the charge \(A2^{-511}\). For smaller r the cited divisor sum gives \(2^{601+9600-2^{22}/128}\) since \(256(J_0^{1/128}-1)<9600\log 2\). The two cases together add a rounding charge of \(S/K\).
* With no divisor in the interval, a passing composite is \(n=ap\) with \(1<a<D\) and p prime above S. Then \(p\mid 2^{vp_i(a-1)}-1\). Counting possibilities by bit length costs at most \(2^{601}D^2/K\).

These charges summed over all raw positions are below \(2^{-440}\). This controls the chance that stopping on a composite prevents discovery. The final proof is deterministic on acceptance.

## Cost even with free exclusions

After coalescing and exclusions, a group of k labels needs more than kN bits in its product. The explicit joined chain performs at least \(L+\lfloor\log_2 Q\rfloor\ge N+510\) long updates since \(Q=(\min q_i)\max_{i\le T}p_i\). This also lower-bounds the row method. One full write per update at [320 GB/s](https://www.nvidia.com/en-us/data-center/tesla-t4/) permits at most **731 labels** in a year, even with arbitrary partitioning.

Here are the details controlling exclusions. Write \(M=TR,\ Y=150000000,\ P_Y=\prod_{p\le Y}p,\ \epsilon=2^{-4800000}\). The [wheel bounds](grid_reciprocal_wide.md#draw-and-size-bounds) give \(P_Y/K<\epsilon\). Set
\[
 \ell=\frac{2}{e^\gamma\log Y(1+0.2/\log^2Y)}-\epsilon,\quad
 u_s=\frac{2}{e^\gamma\log Y(1-0.2/\log^2Y)}+\epsilon .
\]
A single position survives with probability between these limits since two never strikes. Within a row the joint survival probability is at most \(Ju_s^2+\epsilon\). Each odd prime with coincident roots raises the independent product by \(p/(p-1)\), and distinct roots lower it. The second moment of the fraction surviving in one row is at most \(b=u_s/T+Ju_s^2+\epsilon\).

For \(Y\le Z\le2^{35}\), consider survivors also free of primes through Z. This extra restriction is for the estimate alone. A same-row collision at a prime above Z requires that prime to divide \(p_i-p_j\). At most 18 such primes divide a difference. At each the probability of passing the Y screen and being divisible is at most \(u_s/Z+\epsilon\) by counting classes modulo \(pP_Y\). Charge
\[
 d_1(Z)=18(T-1)(u_s/Z+\epsilon).
\]
For different rows let \(a_i(p)\) be the uniform probability of surviving through Y and being divisible by p. The joint probability for columns i,j is at most \(a_i(p)a_j(p)+\lambda\sqrt{a_i(p)a_j(p)}\) by conditional independence and the variance bound. For \(Z<p\le 2^{64}\), use \(a_i(p)\le u_s/p+\epsilon\). Above that, use \(2^{-64}+1/K\). Also \(\sum_{p>Y}a_i(p)<22\) since the sum up to K is at most \(\log(P_K/\varphi(P_K))+1\), and at most one larger prime divides a label. With \(\delta(x)=0.05/\log^2 x\), partial summation of the [theta bounds](https://arxiv.org/pdf/1002.0442) gives \(\sum_{p>Z}1/p^2\le(1+3\delta(Z))/(Z\log Z)\). Thus the expected fraction lost to cross-row collisions above Z, including duplicates, is at most
\[
 d_2(Z)=(M-T)\left[
 \frac{(u_s+2^{64}\epsilon)^2(1+3\delta(Z))}{Z\log Z}
 +22(2^{-64}+1/K+\lambda)\right].
\]
For \(Z=Y\), the expected retained count is at least \(M(\ell-d_1(Y)-d_2(Y))\). It exceeds 5,085,891 and 4,760,841 respectively. This yields the full-pass write estimates.

### Early stopping in uniform random order

Let A be the fraction of one row free of primes through Z and sharing no prime above Z with any other label in that row. By partial summation and a union bound its mean is at least
\[
 m=\ell-u_s\left[(1+\delta(Y))\log(\log Z/\log Y)+2\delta(Y)/\log Y\right]
 -Z\epsilon-d_1(Z).
\]
Its second moment is at most b. Conditional on Q, the ticket average of \(e^{-tA}\) has mean at most \(1-tm+t^2b/2\) and variance at most \(\lambda/4\). For \(s=10^{-5}\), Chebyshev followed by the exponential Markov inequality bounds the probability that the average A across rows is below c by
\[
 \eta=\lambda/(4s^2)+\left[e^{tc}(1-tm+t^2b/2+s)\right]^R.
\]
Outside that event at least cM labels remain before charging cross-row losses. For a given grid let f be the chance of choosing a prime in the first 731 positions of a uniform permutation of retained labels. Then \(cMf\) is at most the cross-row loss plus 731 times the number of prime positions. Taking expectations gives
\[
 \Pr(\text{discovery within budget})\le
 \eta + (d_2(Z)+731u)/c + 2^{-40}.
\]
The last term covers bad steps. Use \((Z,c,t)=(2^{33},0.018,1.58)\) for the first plan and \((2^{35},0.0375,0.37)\) for the second. The upper bounds are deliberately generous. They provide a stopping rule for pursuing dense shared powers as a shortcut.

## What can a grid ranking learn?

For either plan, take a fresh draw and let a selector see Q and its factors, v, all tickets, every residue of every candidate through the trial prime cutoff y, and the first and last e bits of each candidate padded to \(N+3\) bits. The selector may use arbitrary scoring, visual comparisons, training data independent of the draw, and the success or failure of each previous choice. Each nomination costs one choice. This calculation concerns that information model. The free pairwise elimination in the uniform-order table is a separate experiment.

| y | Bits at each end | Chance in 731 choices below | Choices necessary for 50%, at least |
|---:|---:|---:|---:|
| 4,096 | 0 | 0.014165% | 2,580,384 |
| 4,194,304 | 0 | 0.026644% | 1,371,820 |
| 4,194,304 | 100,000,000 | 0.377304% | 96,872 |
| 150,000,000 | 0 | 1.471333% | 24,842 |

Here residues refer to all trial primes at most y. For example the first row covers any ranking based on the entire set of masks computed in the fixed run, when applied to a fresh draw. These upper bounds allow any handling of the shared row exponent. The number 731 is used to compare with the dense write budget.

Charge \(z\ge K-v\) as a loss and reveal the additional residue \(z\bmod vP_y2^e\). Since all \(z+t_r<K\) on the remaining draws, each wrap is fixed by that residue. Stepping z by \(vP_y2^e\) adds \(P_y2^e\) to every x. Thus the low bits and trial residues are fixed, and the high bits are monotone. The entire collection of high bits cuts each such progression into at most \(1+M2^e<2^{28+e}\) intervals. With \(w\) an upper bound for the bit length of \(P_y\), set
\[
 h=221244458-w-89-2e-28-64 .
\]
The fraction of starts in intervals shorter than \(2^h\) is below \(2^{-64}\) by counting intervals. Together with the initial loss this costs less than \(2^{-63}\). The computation uses the exact primorial bit lengths 5,811 and 6,048,106 for the first two cutoffs, and the theta upper bound of 216,434,786 bits for 150 million.

On any remaining interval z is uniform given the disclosure. The list of nominations assuming all failures is fixed after conditioning on the selector's coins. Every first success has to occur in that list. Each nomination ranges over a progression of stride \(2q_iP_y2^e\), smaller than X by the bit bounds. A nonreduced progression cannot contain a prime. On a reduced one, [Brun–Titchmarsh](https://doi.org/10.1112/S0025579300004708) and the [primorial ratio bound](https://arxiv.org/pdf/1002.0442) bound the probability per choice by
\[
 \rho=\frac{2e^\gamma \log y\,(1+0.2/\log^2 y)(1+2^{-492})}{h\log 2}.
\]
For b choices use \(b\rho+2^{-63}\). This calculation needs no average discrepancy assumption on Q. On a reduced 20-position grid the replay verified the common step, all fixed residues and monotone high bits over 65,529 starts in 3,240 disclosure classes.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_heritage_omission.py
~~~
