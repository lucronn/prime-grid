# Early signed cycles on the million-candidate grid

**134,733 positions remain unresolved.** Of the previous 201,647 candidates, trial division through two million removed 66,908. An exact calculation of the first 512 signed cycle traces removed six further candidates. The 825 exclusions from the [diagonal study](grid_parallel_predict.md) are already included in the ordinary sieve.

A separate calculation on a much wider Proth progression places limits on using these early observations as prime selectors. Even with free access to all the indicated mixed traces through length \(2^{512}\), the chance of a prime in 14 uniform draws from the survivors is under **0.04974%** on that progression. This bound concerns the wide progression. The finite product grid above has a measured exclusion count.

[Survivor mask](grid_parallel_traces.bits) · [Trace computation and proof checks](grid_parallel_traces.py) · [Independent ordinary sieve](grid_parallel_trace_control.cpp) · [Prime certificate](grid_parallel_quotient.md#grid-and-proof-of-primality)

## An exact rejection signal

On the product grid take \(m=332192810,\ u_x=1+6x,\ v_y=402653185+6y,\ h=u_xv_y,\ n=1+2^mh\), with \(0\le x,y<1024\). For a unit a modulo n, multiplication on residues paired under sign gives the signed permutation \(P_a e_j=e_{aj}\) with \(e_{-j}=-e_j\) on \(1\le j\le(n-1)/2\). A signed trace counts the returns with a plus sign minus those with a minus sign. Counting solutions to \((a^t\mp1)j=0\bmod n\) gives
\[
 2\operatorname{tr}(P_a^t)=\gcd(a^t-1,n)-\gcd(a^t+1,n).
\]
The gcds are coprime because n is odd. The trace vanishes exactly when \(\gcd(a^{2t}-1,n)=1\).

At a prime, \(n=17\bmod24\) gives \((3/n)=-1,\ (2/n)=1\). Thus any \(a=3\cdot2^j\) has order with two-part \(2^m\), and every trace with \(0<t<2^{m-1}\) vanishes. This also forces the corresponding coefficients of \(\det(I-zP_a)\) to vanish via the logarithmic derivative in characteristic zero. The [terminal determinant](proth_divisor_signed.md) yields a primality decision, while a zero prefix leaves the decision open.

## Computing the simultaneous prefix

For base 3 take \(S=\operatorname{lcm}_{1\le t\le512}(9^t-1)\). Remove all powers of primes through 16,411 since the input positions have already passed that screen. Keep the incremental lcm factors in 277 blocks. Their product has 248,586 bits. The blocks can share divisors.

Form the integer polynomial \(F(z)=\prod_x(1+u_xz)\) of degree 1,024 once. For each block b evaluate F at all \(2^m v_y\bmod b\) by modular multipoint evaluation. A unit answer clears a whole column for this block. Otherwise check each entry of that column against the gcd. For each position recombine the full blocks that had a hit and take one gcd with the candidate. Skipped blocks are coprime to that candidate, so this recovers all multiplicities needed by every t. The replay directly verifies both signed gcds for the first nonzero trace of each rejected survivor.

| Prefix through t | Rejections among 201,647 | Additional after the 825 diagonal and control exclusions |
|---:|---:|---:|
| 32 | 51 | 29 |
| 64 | 127 | 105 |
| 128 | 272 | 242 |
| 256 | 489 | 459 |
| 512 | 909 | 868 |

The earliest hit had \(t=14,\ p=16493,\ 3^{14}=-1\bmod p\) and trace \(-8246\). The independent sieve solved each modular progression directly with one row-inverse pass per prime. It scanned prime orders separately, using \(\operatorname{ord}_p(9)\mid(p-1)/2\). This accounted for 902 of the 909 hits using primes through two million.

The other seven positions each have a prime witness above two million. ID 303161 also has the smaller divisor 41,611. The other six survived the entire ordinary screen.

| ID | First t | Prime divisor | Trace |
|---:|---:|---:|---:|
| 303161 | 413 | 7,842,871 | −3,921,435 |
| 351920 | 479 | 7,167,757 | −3,583,878 |
| 471157 | 407 | 18,354,073 | 9,177,036 |
| 485630 | 93 | 3,058,399 | −1,529,199 |
| 558132 | 183 | 279,666,823 | −139,833,411 |
| 890164 | 252 | 2,153,089 | −1,076,544 |
| 918526 | 465 | 4,307,761 | 2,153,880 |

The only [square multiplier](grid_parallel_roottower.md), at (148,116), has divisor 685,169. The ordinary control took about 1.2 CPU seconds on one low-priority core. The 512-trace calculation took about 15.1 CPU seconds including setup, reloading the previous masks and checking the hits. The exact trace branch is a poor trade at this cutoff. In smaller checks 448 signed traces from explicit permutations agreed with the gcd formula. The polynomial procedure agreed with individual tests on all 4,096 labels of a separate grid.

The mask is 131,072 bytes. Position \(i=1024x+y\) survives exactly when bit \(i\bmod8\) of byte \(\lfloor i/8\rfloor\) is set, counting from the low bit. Its SHA-256 is
0a101e860496d4e33026acba2576076dbfbf2510da1f690c2a18e88e358a7f78.

Under the earlier independent random-integer model conditional on trial division, the estimated prime probability per trial rises from roughly \(7.51\cdot10^{-8}\) to \(1.12\cdot10^{-7}\). The modeled median falls from 9.23 million to 6.18 million trials on similarly screened batches. This is a heuristic comparison between two cutoffs. Screening known composites out of an existing batch cannot change which primes it contains.

## A limit on even very long prefixes

To measure how far the idea could scale without assuming random prime locations, use the following **separate** interval. Every number here has 100,000,001 digits and a deterministic Proth test. Write
\[
 m=166096410,\quad W=2^m,\quad h_0=2^{166096400}+3,\quad
 h=h_0+6k,\quad n=1+Wh,\quad 0\le k<2^{166096397}.
\]
In particular \(h=1\bmod6\), \(h<W\), and again \(n=17\bmod24\). We may fix any bits outside a contiguous free block of L bits of k. This gives \(H=2^L\) terms of one progression of step \(q=6W2^a\), where a is the position of the block's lowest bit.

Consider a rejection rule whose survivors include all the positions coprime to some nonzero integer G after free screening through \(z=2^{D+64}\). It is enough that \(\log_2 |G|\le2^D\). This condition holds for a collection of divisibility rejections by taking G to be the product of the indicated integers. Trial division through z is granted even at cutoffs far beyond the budget. Draw uniformly from the survivors. The bound below permits a fresh rule or a fresh fixed-bit choice before each draw, with the stated limits for every conditional distribution.

* **One prefix.** For the first 512 traces at base 3 the original lcm has 253,126 bits. Take \(D=18\).
* **All shifted bases.** Give away every trace through \(T=2^b\) at every \(3\cdot2^j,\ 0\le j<m\), with \(b<m-1\). The product of their power differences has log size at most \(m(m+3)T^2\), since \(\sum_{t=1}^T2t=T(T+1)\). Use \(D=2b+55\).
* **Mixed powers.** Allow \(3^t2^r\) for every \(1\le t\le T,\ |r|\le(m-1)t,\ 2^{v_2(t)}\mid r\). The signed trace of each multiplication is zero at primes. Indeed after taking out the common power of two in the exponents the remaining base is a nonsquare. Clear negative shifts by moving powers of two into the denominator. There are at most \(2mt\) pairs for a given t, with log size of the absolute difference of the two squares at most \(2t(m+1)\) per pair. Use \(D=3b+57\).

All primes in the progression have the same zero transcript for these observations. Uniform sampling based solely on a weight assigned to that transcript has no higher hit rate than keeping only those with all zeros. A separate ranking using other label data changes the sampling rule.

## Extension to arithmetic tests

The following cases concern screens that reject on a proper gcd \(1<g<n\). All intermediate gcd probes and attempted inversions count. They allow modular addition, subtraction, multiplication and division by units, with inputs h, k and fixed rational constants. Modulo n substitute
\[
 h=-1/W,\qquad k=-(1+Wh_0)/(6W).
\]
Both denominators are units on the progression. Work with integer numerator and denominator pairs at this substitution. A nonzero component contributes its absolute value to G. Zero components have the same zero value on all positions with valid preceding operations. Consequently a position coprime to G never supplies a proper gcd on this path. Trying to invert a zero is a failed operation that supplies gcd n. Ordinary integer division, reading arbitrary digits of modular outputs as new full-width constants and rejecting on unrelated criteria require their own analysis.

* **Fixed probes.** Give the inputs up to \(2^{29}\) bits per component, including the two substitutions. Every operation on rational pairs at most doubles the previous maximum component bit length and adds one. At depth s both components are below \(2^{s+30}\) bits each. The union of \(2^{128}\) such probes, counting guards and both components per probe, fits \(D=s+159\).

* **Arbitrary choice of expressions.** Use a fixed catalog of up to \(2^{65}\) inputs, including h, k, all unsigned 64-bit words and all shifts \(2^j\) through the candidate bit width. For the following count input widths are at most 332,192,850 bits. Permit every connected arithmetic circuit with at most \(s\le4096\) binary gates. The choice can depend on the label because G covers the entire catalog. In a circuit with g gates at least \(g-1\) of the \(2g\) operand slots link to prior gates. Allow \(4^g\) operation lists and \(2^{2g}\) slot masks. The maximal number of fillings per mask is at most \((2^{65})^{g+1}4096^{g-1}\). Summing through s gives fewer than \(2^{81s+66}\) outputs, including single inputs for \(s\ge1\). Charging each pair of components conservatively gives \(D=82s+100\).

## Uniform draw bounds

Write \(V=\prod_{p\le z}(1-1/p)^{-1}\). By the explicit Mertens bound we use \(V\le U=e^\gamma(\log z+0.2/\log z)\). The primes 2 and 3 never strike. Each other prime removes one residue and every squarefree intersection has its expected count up to an error of one by the Chinese remainder theorem. Odd Bonferroni truncation through 69 terms by subset size gives a lower bound for survival. Comparing with the next even truncation loses at most the elementary symmetric sum of degree 70 in the reciprocals, hence at most \(\log(U/3)^{70}/70!\). There are at most \(70z^{69}\) rounding errors. Primes above z in G cost at most \(2^D(H/z+1)\) more positions. If \(L>69(D+64)+200\), a lower bound on the surviving fraction is therefore
\[
 \rho=3/U-\frac{(\log(U/3))^{70}}{70!}-70\,2^{69(D+64)-L}-2^{-63}.
\]
The Brun–Titchmarsh inequality on an interval of length qH bounds the prime count by \(6H/\log H\), since \(q/\varphi(q)=3\). Thus \(p=6/(\rho L\log 2)\) bounds the hit probability of a uniform draw from the surviving positions. The chance in r draws is at most \(1-(1-p)^r\) when each fresh draw obeys the same conditional bound. This uses no assumption on which of the labels are prime. [Dusart, Theorem 6.12](https://arxiv.org/pdf/1002.0442#page=11) · [Montgomery and Vaughan](https://doi.org/10.1112/S0025579300004708)

| Granted screen | D | Upper chance in 14 draws | Necessary draws for 50% |
|---|---:|---:|---:|
| Base 3, first 512 traces | 18 | 0.002463% | 394,125 |
| All shifted bases through \(2^{512}\) | 1,079 | 0.03432% | 28,277 |
| All mixed powers through \(2^{512}\) | 1,593 | 0.04974% | 19,505 |
| Fixed probes, depth 512 | 671 | 0.02207% | 43,973 |
| Fixed probes, depth 3,019 | 3,178 | 0.09730% | 9,969 |
| Every catalog circuit of up to 512 gates | 42,084 | 1.259% | 767 |
| Every catalog circuit of up to 3,019 gates | 247,658 | 7.187% | 131 |
| Arbitrary G with log size through \(2^{1000000}\) | 1,000,000 | 26.18% | 32 |

These rows use all 166,096,397 free bits. Even allowing the choice of every index bit except any one contiguous million-bit block, the mixed-power row requires at least 118 uniform draws. On the full progression the 14-draw bound stays below one half through \(D=2252304\). The next integer crosses this particular upper bound. This supplies a necessary budget in this model. It gives no construction attaining that probability.

## Replay

Run from this directory on macOS. The command also compiles the ordinary sieve in a temporary directory and compares the final mask byte for byte. To recreate the mask if absent, append the flag --export.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_traces.py
~~~
