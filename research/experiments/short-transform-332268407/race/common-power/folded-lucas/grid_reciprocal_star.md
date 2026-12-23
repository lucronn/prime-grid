# Sharing powers across 5.5 million prime candidates

A fresh randomized version of the [translated prime grid](grid_reciprocal_template.md) can use **three shared powers** and per-position exponent corrections of at most **77 bits**. On the first 959 accepted rows the probability of a prime with a successful screen and certificate exceeds **50.0185858%** before sampling. Computing those powers on the combined moduli is still prohibitive. For the dense implementation at 320 GB/s, even adaptive selection based on the entire small-prime screen and previous pass or fail answers gives a one-year success probability below **0.752%** under the model below.

A full-size replay prepared 5,500,000 distinct numbers with over 100 million digits each in compressed form. Their primality is unknown. In a separate 256-position search we found and independently certified **two 626-digit primes**. The performance tests below show why sharing powers in this way falls short of the prize goal. [Sampling proof](grid_reciprocal_star_bounds.md) · [Fixed draw](grid_reciprocal_star_draw.py) · [Power and cost checks](grid_reciprocal_star_power.py)

## A common denominator and a compact screen

Use the [step sampler](grid_radial_seed.md#distribution-of-the-product) producing q from 216,697 distinct certified 512-bit primes. Write
\[
 X=2^N,\quad N=332192810,\quad H=2^{N+44},\quad
 T=5000,\quad P=\prod_{p\le150000000}p,\quad
W=2^sP\operatorname{lcm}(1,\ldots,T),\quad Y=150000000.
\]
Choose the least nonnegative s with \(qW\ge 2^{23}X\). Sample one uniform 64-bit prime v, one uniform z modulo W, then up to 50,000 independent offsets t in \([0,v)\). The whole row has
\[
 c=(z+t)v^{-1}\bmod W,\qquad n_d=1+q(c+W/d),\qquad 1\le d\le T.
\]
Take the least nonnegative representative for c. Accept the row if \(\gcd(1+qc,W)=1\). Every prime through 150 million divides every \(W/d\), so a single forbidden residue per prime screens all 5,000 positions at once. With \(U=-z-vq^{-1}\bmod W\), drop t exactly when \(t=U\bmod p\) for some \(p\mid P\). U is uniform conditional on q and v.

The acceptance law under this common v and z is controlled by averaging squared Fourier multipliers. The [sampling calculation](grid_reciprocal_star_bounds.md) includes rejected proposals, correlations between the remaining rows and exhaustion of the cap. It also gives a lower bound above **50.00747%** for one or two prime positions among 1,100 accepted rows, the event sufficient for the [complex decoder](grid_reciprocal_template.md#a-single-correlation).

Recording one z, v and 1,100 accepted offsets takes at most 27,691,392 bytes with the indicated fixed widths. Recording 1,100 independent c values would take up to 30,450,841,713 bytes. Both counts exclude q and its proofs. These sizes concern sampling data.

### Full-length replay

The reproducible control uses the hash-checked [saved step](grid_radial_walk.py), \(s=4945900\) and seed 1,317,041 from the first [ten-prime column](grid_reciprocal_ten.md). The code specifies U by its residues for all 8,444,396 primes through 150 million, plus a lift. Specifically, if \(0\le U_0<P\) solves these congruences then \(U=U_0+P\cdot\text{lift}\). This specifies the giant labels without constructing them individually. The fresh-draw probability bounds apply to random inputs. The reproducible control uses a fixed pseudorandom stream.

For odd p and a forbidden residue r in \([0,p)\), the test uses unsigned 64-bit arithmetic
\[
 ((t-r)p^{-1}\bmod 2^{64})\le \left\lfloor (2^{64}-1-r)/p\right\rfloor.
\]
Indeed the unique solution of \(pk=t-r\bmod2^{64}\) lies in that range exactly when \(r+pk=t\) as integers. For 2 use parity. Reject a failed offset immediately and keep surviving offsets in original order. [C++ screen](grid_reciprocal_star_sieve.cpp) · [Boundary and direct-gcd checks](grid_reciprocal_star_sieve.py)

| Quantity | Result |
|---|---:|
| Common denominator v | 9,415,805,680,645,231,613 |
| Proposals | 50,000 |
| Prime and offset comparisons | 13,139,018,962 |
| Accepted proposals | 1,455 |
| Proposal producing row 959 | 32,690 |
| Proposal producing row 1,100 | 37,651 |
| Native screen CPU seconds on one thread | 3.754 |

An independent C++ calculation using high products and ordinary remainders reproduced the whole 50,000-bit mask, both stopping indices and the number of comparisons. SHA-256 of the packed mask with the first proposal in the low bit is 535be13667baa95a930263cd0a9841c66d1921c443d3ca0143de97f1219baf03. The first 1,100 accepted t are distinct. Equality of two labels forces \(c_i=c_j\bmod P\), hence \(t_i=t_j\bmod P\). Since \(P>v\), the offsets must be equal. Within a row all \(W/d\) are distinct.

## Three powers and a short correction

Let r denote one prime factor of q. For a batch, let M be any positive multiple of every label in it. Write
\[
 vc=z+t+\ell W,\qquad -1\le\ell\le v-1 .
\]
The exact wrap is \(-(z+t)W^{-1}\bmod v\), replacing \(v-1\) by \(-1\) if \(z+t\ge W\) and this residue is \(v-1\). The test uses one base a. Compute
\[
 U_a=a^{q/r}\bmod M,\qquad A=U_a^z\bmod M,\qquad B=U_a^W\bmod M .
\]
For each position reduce to its own modulus and compute
\[
 x=U_a^{td}A^d B^{v+\ell d}\bmod n_d
    =a^{vd(n_d-1)/r}\bmod n_d .
\]
The largest of \(td,d,v+\ell d\) is less than \(5001\cdot2^{64}<2^{77}\). The last exponent is positive even at the negative wrap. Keep the position if \(x^r=1\bmod n_d\) and \(\gcd(x-1,n_d)=1\). After selection use the [full deterministic order proof](grid_reciprocal_cuts.md). An order-q witness can be generated by the same formula with multiplier 1 in place of \(q/r\), giving \(a^{vd(n_d-1)/q}\bmod n_d\).

For a prime position, \(vd\) is coprime to q. A uniform nonzero base misses the r condition with probability \(1/r\) and misses some required factor of q with probability at most \(216697/2^{511}\). One common base chosen uniformly in \([0,H)\) gives at most \(1+n/H<1+2^{-19}\) times the uniform mass to any residue. Include the zero residue. The union bound over all 250 million raw positions is less than \(2^{-465}\). Alternatively an independent witness may be drawn at final verification.

For a composite to pass, every prime divisor must be 1 modulo r because the order of x at that prime is r. Some such divisor p must be at most \(\sqrt H\). Before screening, each raw c is uniform modulo W, so \(p\mid n_d\) has probability at most \(1/p+1/W\) for \(p\nmid q\) and zero for \(p\mid q\). Summing over all integers \(p=1+jr\) in the range and all raw positions costs at most
\[
 50000T\left((1+\tfrac12\log H)2^{-511}
      +2^{(N+44)/2-511-221243969}\right)<2^{-456}.
\]
This is an unconditional error charge over the random screen. Subtracting both charges from the prefix bound leaves the probability stated above for a completed search and proof.

## Checks on actual labels

Two independently verified 512-bit factors from the saved step give a scaled q. For \(W=2^{700}P_{251}\operatorname{lcm}(1,\ldots,16)\), take the first 16 accepted rows of 16 positions in the recorded replay. Using base two and blocks of two, the shared calculation found exactly the following primes. The other 254 positions failed the direct Fermat test. The two order proofs, the six links in the factor certificates and both hashes were independently checked using Python integer arithmetic. Hash input is ordinary decimal without a newline.

| Rank | Offset | d | Bits | Decimal SHA-256 |
|---:|---:|---:|---:|---|
| 31 | 4,899,180,060,527,454,126 | 15 | 2,077 | ab97f60d34c2d5841887d41422655451910cb104e6cf06e9bd5e205c3bebd601 |
| 174 | 7,229,732,380,290,870,180 | 14 | 2,078 | 7b310fabc27c59126b617ae743b6396e4474f464a61e2d0141a3dbe5cd04b96c |

The shared screen took 1.14 CPU seconds and the direct Fermat control 0.31 seconds in one run. The final order checks were separate. A smaller replay tested all corrections and proofs on 6,092 positions including repeated labels and 12 negative wraps. There were 1,163 primes. The initial base selected 1,150 primes and zero composites. Independent retries certified the other 13 primes. These small factors have much higher miss rates than 512-bit factors.

To isolate the cost of the combined modulus, compare identical exponent targets using direct powering or the shared formula. These five-run medians include product formation and short corrections for the grouped method. They exclude the final r power and proof.

| Maximum label bits | Count | Separate ms | Shared ms |
|---:|---:|---:|---:|
| 122 | 8 | 0.033 | 0.081 |
| 409 | 8 | 0.187 | 1.356 |
| 1,562 | 8 | 4.712 | 41.139 |
| 1,562 | 32 | 18.572 | 308.721 |

A control evaluating 128 exponents at one auxiliary 607-bit modulus took 82.24 ms separately and 3.05 ms shared. The actual prime search has different moduli for different candidates.

## Can small adaptive batches fit in a year?

Consider ordinary binary powering for \(q/r\) followed by W on each batch's dense common modulus. Each chain step reads and writes a full packed residue. Grant free candidate generation, trial screening, arithmetic, corrections and final proofs. At 320 GB/s for 365 days, traffic alone bounds the number of labels that can be covered. The two chains have at least \(D=331975622\) squarings combined from their bit lengths. In a single row the 5,000 labels are pairwise coprime, so a full row requires over 207 GB per dense residue and 13.65 years of traffic. At full product width the 959-row prefix costs over 13,099 years. The next bound allows using least common multiples.

Give the selector q, v, every offset, the complete small-prime mask and \(z\bmod J\) for a fixed divisor \(P\mid J\mid W\) with \(W/J\ge2^b\). It may choose batches based on this information, independent random coins and the results of completed tests. Only pass or fail is returned. The batch is paid for before the answers. The bound concerns this feedback model, excluding intermediate residues, timing, wrap counts and other access to the unknown lift.

### Any individual pass, including composite passes

Conditional on that information before feedback, c is uniform over \(K=W/J\) lifts separated by J. Each candidate is in an arithmetic progression of K positions with step \(qJ\). Put \(Z=2^{b/2-18}\). All primes up to Z except those dividing \(qJ\) and those congruent to 1 modulo r must be absent at any pass. There is one forbidden residue per such prime. The [Selberg upper weights](grid_reciprocal_wide.md#sieve-the-random-shift) therefore give
\[
 \Pr(\text{pass})\le 1/G+Z^2/K,\qquad
 G=\sum_{f\le Z,\ f\ {\rm squarefree,\ allowed}}\prod_{p\mid f}1/(p-1)
\]
where allowed means supported on the sieving primes. The error counts at most \(Z^2\) lcm pairs with one residue each. Grouping the restricted harmonic sum by the radical of its index shows that G dominates it. Restoring the omitted prime powers in the unrestricted sum costs at most
\[
 \frac{qJ}{\varphi(qJ)}
 \prod_{\substack{p\le Z\\p=1\bmod r}}\frac{p}{p-1}
 \le 33.54966(1+2^{-492})\exp((1+\log Z)/r).
\]
Here \(J/\varphi(J)=P/\varphi(P)\) and the exponential follows by summing \(1/(jr)\). For the b values below, the two extra factors have product below \(1+2^{-479}\). Since the unrestricted harmonic sum through Z is at least \(\log Z\), the pass probability is at most
\[
       h_b=\frac{33.54966(1+2^{-479})}{(b/2-18)\log 2}+2^{-36}.
\]

### Overlap in the least common multiple

Deduplicate identical addresses \((t,d)\). For two labels with different offsets put \(\Delta=(t_j-t_i)v^{-1}\bmod W\). Then \(c_j=c_i+\Delta-wW\) with \(w=0,1\) on two intervals. A shared prime power divides the nonzero integer
\[
                   D_w=\Delta-wW+W/d-W/e,\qquad |D_w|<2W .
\]
Nonvanishing follows by reduction modulo P, using the distinct offsets. All shared prime factors exceed Y and are coprime to \(qW\). For \(p^a\mid D_w\) the probability that the lift lies in branch w and the first label is divisible by \(p^a\) is at most \(\eta_w/p^a+1/K\), where \(\eta_w\) is the fraction of the K lifts in that interval. Sum the base-two logarithmic contributions with \(\eta_0+\eta_1=1\). For \(b\ge71500\) this bounds the expected log-gcd by
\[
      (221460667+1)(1/Y+2\cdot2^{-71500})<1.476405\ \text{bits}.
\]
With identical offsets and different d the gcd is one. The difference in log width between the product and the lcm is at most the sum of pair log-gcds, by considering the multiplicity of each prime separately. For the distinct full prefix this predicts less than 1.066% loss in expectation over the lift.

### Adaptive choices

Fix the selector's random coins and inspect the first 370 distinct choices on the path where every answer so far is negative. They are determined before the lift is known. If that path ends earlier, only its existing choices count. To pay for all 370, even with arbitrary overlapping batches, the lcm of these labels must have log width at most
\[
 \left\lfloor\frac{8\cdot320\cdot10^9\cdot365\cdot86400}{2D}\right\rfloor+8\cdot370 .
\]
The allowance covers rounding each contributing batch down to a whole number of bytes, assigning each address to its first batch. Markov's inequality on the pair loss bounds the chance that 370 fit by \(0.000076480\). Any earlier first pass is covered by a union bound on at most 369 positions. Thus \(369h_b\) plus the width tail bounds success. The replay uses unrounded values.

| Lower bound b on log₂ of the number of lifts | One-year success upper bound |
|---:|---:|
| 4,801,969, revealing the full primorial screen | 0.751530% |
| 1,000,000 | 3.5799% |
| 100,000 | 35.7412% |
| 71,500 | 49.9918% |

These bounds concern fresh uniform lifts. They leave open a method exploiting the full translation, an algorithm that reads a scalar without maintaining dense residues, or a different search family. The [cube-root summatory approach](grid_reciprocal_divisor.md) avoids the combined modulus but still requires an exponential number of operations.

## Replay

The sampler proof, the reduced sieve validation, the full small-divisor screen and the shared power tests use the following commands from this folder. The screen builds its temporary executable using clang++.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_reciprocal_star_bounds.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_reciprocal_star_sieve.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_reciprocal_star_draw.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_reciprocal_star_power.py
~~~
