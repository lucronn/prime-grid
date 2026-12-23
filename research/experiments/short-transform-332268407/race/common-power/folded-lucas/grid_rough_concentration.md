# The independent-draw 50% budget using 4,096 odd walks

A total of **79,801,519 raw labels** on the [full progression](grid_select_fourier.md#full-interval)
suffices to reach 50% using 4,096 short arithmetic progressions modulo M.
Only ten-wise independence between progressions is needed. The
guarantee exceeds **0.500000001038**, including the exceptional step
and witness allowances. Eight independent progressions suffice with
106,997 extra labels. The count measures proposed positions, including
easy composites and possible repeats between progressions.
[Replay](grid_rough_concentration.py) · [Independent-draw baseline](grid_rough_paths.md#counting-abandoned-walks)

The result uses only the density estimate for the marked set of prime
indices. With this information alone and binary hit feedback, one
fewer label fails to guarantee 50% on some marked set of the same size.
Exploiting additional structure of the actual prime locations could
change the budget. The cost of discovering which labels are prime
remains open.

## Negative correlation in aggregate at every length

Let \(M=2^D\) and take an arbitrary subset S of density p.
For \(1\le L\le M\) draw a uniform a modulo M and an independent
uniform odd b. Count hits H at
\[
 k_i=a+bi\bmod M,\qquad 0\le i<L .
\]
Every position is uniform. A walk never repeats an index. Write
\(u_h\) for the mean square of the densities of S in the \(2^h\)
classes modulo \(2^h\). Then \(u_0=p^2,\ u_D=p\) and
\(\Delta_h=u_h-u_{h-1}\ge0\) by averaging the two children of each class.

For \(i\ne j\) with \(d=\nu_2(i-j)\), the difference of the sampled
positions is uniform among residues with that valuation, independently
of the first position. Two independent uniforms conditioned on matching
modulo \(2^d\) have joint hit probability \(u_d\), and match at the next
level with probability one half. Thus the probability of hitting both
at exact valuation d is \(2u_d-u_{d+1}\).

Let \(N_h\) count ordered pairs of distinct walk indices equal modulo
\(2^h\). Summing the exact probabilities and collecting coefficients,
\[
 \mathbb E[H(H-1)]=
 \sum_{d=0}^{D-1}(N_d-N_{d+1})(2u_d-u_{d+1})
 =L(L-1)p^2+\sum_{h=1}^D(2N_h-N_{h-1})\Delta_h .
\]
Each parent with j indices splits into children of sizes
\(\lfloor j/2\rfloor,\lceil j/2\rceil\) because the indices are consecutive.
Its contribution to \(2N_h-N_{h-1}\) is \(-2\lfloor j/2\rfloor\).
Hence for **all lengths**, including unequal nonpowers of two,
\[
 \Pr(H>0)\ \ge\ \mathbb E[H-\tbinom H2]\
 \ge Lp-\tbinom L2p^2 .
\]
The same conclusion holds for any set of indices balanced at every
split in this sense.

One walk can still lose to independent draws. For marks
\(\{10,22,24,44,47,51,52\}\) modulo 64 and length six, 1,020 of
2,048 walks hit, giving 49.8046875%. Six independent trials give
\(1-(57/64)^6=50.0921007\%\). The example repeats unchanged by
marking these same classes in any larger power of two.

## Splitting the budget

Use \(N=332192810\), and the good-step density interval
\[
 p_-=\frac{2(1-2^{-47})}{(N+1)\log2}\le p\le
 p_+=\frac{2(1+2^{-47})}{N\log2}.
\]
Here the full label is \(n_0+2qk\). For K walks and T raw labels,
use lengths \(L_i\) equal to \(\lfloor T/K\rfloor\) or one larger,
with the longer length used \(T\bmod K\) times. Each walk only
requires repeated addition and reduction of its index after choosing
a and b. At the listed lengths \(L_i p_+<1\), so the lower bound
is increasing in p. Independent walks have total success probability
at least
\[
 1-\prod_{i=1}^K\left(1-L_i p_-+\tbinom{L_i}2p_-^2\right).
\]
For small \(u=L_i p_-\), each miss bound is at most
\(1-u+u^2/2=e^{-u}+O(u^3)\), giving error of order \(K^{-2}\)
at fixed total expected hits. The table also deducts \(2^{-38}\)
for the step and \(2^{-490}\) for a fresh order witness at a prime.

| Independent walks | Sufficient raw labels | Excess over independent draws |
|---:|---:|---:|
| 2 | 82,065,456 | 2,263,937 |
| 4 | 80,264,675 | 463,156 |
| 8 | 79,908,516 | 106,997 |
| 16 | 79,827,331 | 25,812 |
| 64 | 79,803,092 | 1,573 |
| 256 | 79,801,616 | 97 |
| 1,024 | 79,801,525 | 6 |
| 2,048 | 79,801,520 | 1 |
| 4,096 | 79,801,519 | 0 |

### Using fewer random bits

Choose 3,247 walks of length 19,483 and 849 of length 19,482.
Let the event of any hit in walk i have probability \(v_i\).
Ten-wise independence means exactly the same intersection sums
through order ten as in the independent model. The even Bonferroni
sum through ten lower-bounds the union, and the independent sum
through eleven upper-bounds the independent union. The loss from
the independent guarantee is therefore at most
\[
 \sum_{|A|=11}\prod_{i\in A}v_i
 \le (\sum_i v_i)^{11}/11!
 \le (Tp_+)^{11}/11! <4.446\cdot10^{-10}.
\]
The independent lower bound before other deductions exceeds
0.50000000148635. Subtracting the unrounded error, step and witness
allowances gives the opening guarantee.

Use the field with 4,096 elements represented modulo
\(x^{12}+x^6+x^4+x+1\) over the binary field. For each of
\(\lceil(2D-1)/12\rceil\) symbol positions draw a fresh polynomial
of degree at most nine with ten independent uniform field coefficients.
Evaluate at the 4,096 distinct elements, using the value at symbol
position j and element i as the j-th 12-bit word for walk i.
Any ten elements give independent outputs by invertibility of the
Vandermonde matrix. Concatenate, take the first D bits for a, and
twice the next \(D-1\) bits plus one for b. Uniform random input for
all walks costs at most \(20D+100\) bits. With \(D\le221460642\)
the exact ceiling from the field packing is 4,429,212,840 bits.
This excludes choosing q and the proof base. It quantifies randomness,
leaving evaluation time and the subsequent search as separate costs.

## Converse for an unknown marked set

Fix M and a marked count s with \(s/M\) in the stated interval.
Draw the marked set uniformly among all sets of that size. Fix any
algorithm's random coins, simulate a transcript of all misses, and
take its distinct queries there. Up to the first hit the same queries
occur on the real path. Repeating a query cannot increase the hit
probability. For \(J=79801518\) queries the average success is at most
\[
 1-\prod_{i=0}^{J-1}(1-s/(M-i))
 \le 1-(1-p_+/(1-2^{-100}))^J <0.499999999841 ,
\]
since \(M\ge2^{221243944}\). Averaging over the coins leaves at least
one fixed marked set with success below half. The argument assumes
only membership feedback and applies to arbitrary unknown marked sets.

## Reduced checks

Every one of the 256 marked sets modulo eight was tested at every
length and every walk. All 2,048 pair identities agreed exactly.
For the [16,384-position reduced progression](grid_select_fourier.md#small-checks),
FLINT and separate order certificates gave 1,987 primes. A cyclic bit
mask and an independent count from the gaps between sorted marks
under inverse odd steps agreed on all 134,217,728 parameter pairs
at each length one through eight.

| Length | Exact hitting walks | Hit rate | Two-term lower bound | Independent draws |
|---:|---:|---:|---:|---:|
| 4 | 54,135,422 | 40.3340% | 39.6859% | 40.3778% |
| 5 | 63,777,578 | 47.5180% | 45.9304% | 47.6086% |
| 6 | 72,247,704 | 53.8287% | 50.7040% | 53.9624% |
| 8 | 86,186,180 | 64.2137% | 55.8389% | 64.4519% |

The replay also generated all 4,096 walk parameters at \(D=14\),
confirmed the field polynomial is irreducible and independently
verified each 97th field evaluation with FLINT polynomial arithmetic.
The probability calculations use 192-bit interval arithmetic.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_rough_concentration.py
~~~
