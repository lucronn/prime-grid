# A Proth coefficient with a shorter built-in prime screen

One binary linear solve produced a **46,374-bit coefficient** excluding
every prime through **65,536** for every allowed input. The ordinary
product of the primes from 5 through that cutoff has 94,024 bits.
This saves 50.68% of the coefficient bits. It improves the fraction
surviving that screen by a factor of **1.0674** compared with the
ordinary product under the same bit cap.

On two panels of 32,768 labels per family the compressed method gave
**8.919% primes per full test** after both methods screened through
65,536. The ordinary product gave **8.941%**. The first panel's
advantage reversed on the second. The dense construction
has an 8.91 TB matrix at a cutoff of 150 million. The [earlier split
wheel](grid_parallel_sqtheta.md) already reaches 153 million on a
different family with cheaper setup.
[Reproduction script](grid_full_family.py)

## The free diagonal

Take the primes \(5\le p_i\le Y\). Choose
\[
 K=\prod_i p_i^{x_i},\qquad x_i\in\{0,1\},\qquad
 n=1+2^e Kt^2,\qquad (t,6)=1,\quad t>0 .
\]
One t gives one label. There is no weighting by choices of roots.
Choose \(e\ge3\) with parity \(\sum_j x_j[p_j\equiv2\bmod3]\).
Then \(2^e K\equiv1\bmod3\) and \(n\equiv17\bmod24\).

Write \(\ell_i(u)=0\) for a nonzero square modulo \(p_i\) and one
for a nonsquare. For \(i\ne j\) set
\[
 A_{ij}=\ell_i(p_j)+\ell_i(2)[p_j\equiv2\bmod3],\qquad
 b_i=1+\ell_i(-1)
 \quad\text{in }\mathbf F_2 .
\]
Solve \(Ax=b\) with the diagonal to be chosen. If \(x_i=0\), row i
gives \(\ell_i(-2^eK)=1\), so the equation for \(t^2\) has no solution
modulo \(p_i\). If \(x_i=1\), then n is already one modulo \(p_i\).
This explains why both choices of the diagonal entry are safe.

Process rows and columns in the same chosen order and eliminate below
each pivot. At the moment row i reaches its pivot, changing its
original diagonal toggles that pivot. The earlier eliminations used
only earlier columns of that row and earlier pivot rows. Thus set the
current pivot to one and continue. Back substitution always works.
The replay packs nine pivots into each elimination table and verifies
every exclusion independently with GMP Legendre symbols.

Different orders can give different K. The construction guarantees
a solution with K dividing the ordinary product. The measured fraction
of bits saved depends on the solution. The ascending order through
65,536 selected 3,220 of 6,540 primes in 0.99 CPU seconds on one run,
including the independent check.

## Prime proof and reduced counts

Choose \(Kt^2<2^e\). The proof is the deterministic equivalence
\[
 n\text{ prime}\quad\Longleftrightarrow\quad 3^{(n-1)/2}=-1\bmod n .
\]
At a prime, three is a nonsquare by the residue of n. Conversely
the order of three at every prime divisor of a passing label is
divisible by \(2^e\), so two prime divisors counting multiplicity
would give \(n>2^{2e}\), impossible here.

At the 119-bit cap the ordinary prefix ends at 97. For the compressed
case use the smallest K among 96 seeded permutations through 251,
selected solely by its size. It is
\(359581119739996341494993418695\), with 99 bits. For each interval
\([l,h)\) set \(e=320-\operatorname{bitlength}(K(h-1)^2)\), subtracting
one if necessary to obtain the required parity. Test all t coprime to
six. FLINT cross-checked every 512th decision with its primality test
and every survivor through 65,536 with its probable-prime test.

| t interval | Labels per family | Ordinary e | Compressed e | Ordinary primes | Compressed primes |
|---|---:|---:|---:|---:|---:|
| 4,096 to 16,383 | 4,096 | 172 | 193 | 141 | 185 |
| 32,768 to 131,071 | 32,768 | 166 | 187 | 1,233 | 1,541 |
| 131,072 to 229,375 | 32,768 | 166 | 185 | 1,252 | 1,477 |

### Matched screens

The replay checks each label against the product of primes through
each cutoff. All primes above survived. The last column divides the
compressed prime fraction by the ordinary fraction among survivors.

| Raw labels each | Cutoff | Ordinary primes / survivors | Compressed primes / survivors | Ratio |
|---:|---:|---:|---:|---:|
| 4,096 | 251 | 141 / 3,435 (4.105%) | 185 / 4,096 (4.517%) | 1.1003 |
| 4,096 | 4,096 | 141 / 2,321 (6.075%) | 185 / 2,802 (6.602%) | 1.0868 |
| 4,096 | 65,536 | 141 / 1,706 (8.265%) | 185 / 2,129 (8.690%) | 1.0514 |
| 32,768 | 251 | 1,233 / 27,452 (4.491%) | 1,541 / 32,768 (4.703%) | 1.0470 |
| 32,768 | 4,096 | 1,233 / 18,589 (6.633%) | 1,541 / 22,470 (6.858%) | 1.0339 |
| 32,768 | 65,536 | 1,233 / 13,849 (8.903%) | 1,541 / 16,906 (9.115%) | 1.0238 |

On the first 32,768-label panel the raw 1.2498 ratio falls to at most 1.0471
per full test across these screens. At 65,536 the compressed family
saves 2.33% of the full tests per prime. For an end-to-end check at
4,096, each run built the coefficient and primorial, generated all
32,768 labels, screened each and ran the proof only on survivors.
The compressed setup included all 96 permutations. Median CPU time over
three runs was 0.295676 s ordinary and 0.383018 s compressed, for
0.9648 times the ordinary throughput. A repeat gave 0.306034 s and
0.402073 s, a throughput ratio of 0.9513. Amortizing setup over a
larger run changes that comparison. Prize-size throughput remains unmeasured.

### Fresh interval

I froze both coefficients and used the next 32,768 admissible values
of t with the same exponent rule. The inputs are disjoint because t
is positive and odd and K is fixed in each family. The two K values
are distinct and squarefree, so the families also have disjoint labels.

| Screen through | Ordinary primes / survivors | Compressed primes / survivors |
|---:|---:|---:|
| 251 | 1,252 / 27,464 (4.559%) | 1,477 / 32,768 (4.507%) |
| 4,096 | 1,252 / 18,601 (6.731%) | 1,477 / 22,515 (6.560%) |
| 65,536 | 1,252 / 13,943 (8.979%) | 1,477 / 16,932 (8.723%) |

Pooling the two equal panels at 65,536 gives 2,485 / 27,792 ordinary
and 3,018 / 33,838 compressed. The ratio of primes per full test is
0.99749. At 4,096 the pooled ratio is 1.00404. The shorter coefficient
provides a built-in screen. These trials give no reproducible speedup
once the ordinary labels get the same screening.

## How much does the extra screen buy?

Under a bit cap let \(K_0\) be the largest ordinary primorial prefix
from five, with exponent parity \(e_0\) chosen by the same rule.
For each prime through Y where \((-2^{e_0}K_0/p)=1\), two residues of t
are excluded. At the others there are none. Thus the ratio of accepted
input counts over complete periods is exactly
\[
 \prod_{\substack{5\le p\le Y\\(-2^{e_0}K_0/p)=1}} (1-2/p)^{-1}.
\]
This measures **screen survivors**. It supplies no estimate of the
prime fraction among survivors.

| Cap in bits | Ordinary endpoint | Compressed endpoint | Additional two-root primes avoided | Survivor ratio |
|---:|---:|---:|---:|---:|
| 119 | 97 | 251 | 14 | 1.19358727 |
| 46,374 | 32,381 | 65,536 | 1,524 | 1.06740346 |

For a prize-size arithmetic check, the second compressed K and
\(2^{200000}\le t<2^{200001}\) permit \(e=331746439\). The lower bit
bound gives \(n>2^{332192811}>10^{100000000}\), and the proof inequality
holds throughout. For \(K_0\) choose e by the same lower bit bound
and parity. The complete period including six is below \(2^{94027}\).
The two densities over that t interval therefore differ from their
complete-period values by less than \(2^{-105973}\) each. The replay
uses bit lengths only at this scale.

The [150-million cutoff](grid_order_new_theta36_screenyield.md) has
8,444,396 primes. Storing the dense binary augmented matrix for its
8,444,394 primes above three takes at least 8,913,474,808,954 bytes,
before the tables and working memory. This cost applies to the dense
implementation. Given the small gain in survivors and the existing
larger wheel, scaling this implementation offers little benefit.

```sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_full_family.py
```
