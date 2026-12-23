# Can a successful neighboring prime test guide the next pick?

A nearby label passing every trial prime can help another label when
their forbidden residues coincide. I allowed an adaptive selector to
see **every individual strike bit** on each queried label. On a reduced
two-smooth rectangle, the optimal strategy gained **10.04%** in the
chance that its next, previously unqueried position survived. The
improvement came entirely from shared forbidden residues.

For the [prize rectangle](grid_parallel_pelldiskmiddenserectmore.md),
the corresponding expected survival gain after **14 adaptive reports
is below 0.295%** in the independent-residue model. Even after consulting
all other positions the gain factor is below 1.703. This includes
histories chosen after earlier results, including histories of misses.

I also constructed a separate randomized family of 5,592,406 Proth
labels, each with 100,033,147 to 100,033,161 digits. There the complete
sequence of earlier strike reports gives **zero expected improvement**
on the next unseen label. A bound for actual primes under the stated
observation rule puts the chance of success in 14 tests below 0.001067%.

[Replay](grid_parallel_pelldiskmiddenserectcondition.py) ·
[Earlier collision-free address experiment](grid_radial_box.md#a-bound-for-adaptive-neighbor-searches) ·
[Earlier fixed difference-product bound](grid_return_density.md#local-density-comparison)

## An adaptive bound that allows collisions

Set \(Z=2^{24}\), \(u_{ij}=16^i81^j\), \(0\le i,j<8192\) and
\(D=2^{166096406}3^{104795165}\). Choose any fixed screened subset
of at most 6,494,721 positions, including any further thinning.
Consider the shifted family \(1+D u_{ij}t\). Let t be uniform
independently modulo each member of any finite set of fresh primes
\(p>Z\). One can preserve the earlier screen by fixing t to one
at all previous trial primes and omitting them from this set.
The statements concern this random continuation. The original
prize rectangle uses the fixed value \(t=1\).

At p the forbidden value of t is \(-1/(D u_{ij})\). The selector
chooses up to H distinct labels based on all previous answers and
private randomness. Each answer states which fresh primes divide that
label. Then it chooses one unseen target. A weaker report, such as
only whether the label passed, is covered by ignoring information.
The baseline probability for a fixed target is
\(S=\prod_p(1-1/p)\).

After any history let \(r_p\) count distinct forbidden residues already
queried at p. Define
\[
 W_p=\begin{cases}
 1 & \text{a query was struck at p},\\
 1-1/(p-r_p) & \text{otherwise}.
 \end{cases}
\]
If no strike has occurred, a new residue hits with probability
\(1/(p-r_p)\). Writing \(d=p-r_p\), the expected next value of
\(W_p\) is
\(1/d+(1-1/d)(1-1/(d-1))=1-1/d\).
Repeated residues and already resolved primes leave it fixed. Here
\(H+1<Z\), so the denominators are positive.

Conditional on a full history, possible residues still form a product
set because every observed answer is a separate equality or inequality
at each p. This remains true for adaptive choices after fixing the
selector's own randomness. Thus \(W=\prod_p W_p\) is a martingale.
At any stopping time bounded by H, \(\mathbb E W=S\).

A target coinciding with a known strike fails. Otherwise its conditional
survival at a resolved prime is one. At an unresolved prime it is
\(W_p\), except when its forbidden residue was already excluded by a
query. In that case the gain over \(W_p\) is
\[
 \frac{p-r_p}{p-r_p-1}\le\frac{p-H}{p-H-1}.
\]
For the target multiplier u and queried multipliers \(v_1,\ldots,v_h\),
such a collision requires p to divide
\[
 J=\prod_{j=1}^h |u-v_j|,\qquad
 \log J\le H\,4\cdot8191\log6.
\]
A uniform upper bound B on the product of the gain factors at these
primes now gives \(\Pr(\text{selected target survives})\le BS\).
The martingale accounts for all the other primes, including the
information from negative reports. The bound averages over the
random continuation and covers a policy that always makes a final
selection. Abstention can only reduce unconditional success.

### Quantitative ceilings

There are at most \((\log J)/\log Z\) possible collision primes. Each
adds at most \(1/(Z-H)\) to the log gain. This gives

| Reports H | Upper bound on expected survival divided by S |
|---:|---:|
| 1 | 1.000211 |
| 14 | 1.002950 |
| 128 | 1.027290 |
| 6,494,720 | 1.702359 |

For the last row take \(X=400{,}000{,}000{,}000\). The bound
\(\theta(X)\ge X(1-0.05/\log^2 X)\) and
\(\theta(Z)\le Z\log Z\) give
\(\theta(X)-\theta(Z)>381{,}273{,}883{,}630>\log J\).
The gain factors decrease with p, so their product is bounded by
taking every prime in \((Z,X]\). Write
\(C(x)=\prod_{p\le x}(1-1/p)^{-1}\). The identity
\[
 \frac{p-H}{p-H-1}=\frac{p}{p-1}
 \left(1+\frac{H}{p(p-H-1)}\right)
\]
and partial summation give
\[
 B\le\frac{C(X)}{C(Z)}
 \exp\left(\frac{1.51012H}{(Z-H-1)\log Z}\right).
\]
Indeed \(\sum_{p>Z}p^{-2}=-\pi(Z)/Z^2+2\int_Z^\infty\pi(t)t^{-3}dt
<1.51012/(Z\log Z)\) by the bounds
\(t/\log t<\pi(t)<1.25506t/\log t\).
The replay uses \(C(x)/(e^\gamma\log x)=1\pm0.2/\log^2 x\) as
an interval at both endpoints.
[Rosser and Schoenfeld](https://doi.org/10.1215/ijm/1255631807) ·
[Dusart, Theorems 5.2 and 6.12](https://arxiv.org/pdf/1002.0442)

### A neighborhood with exactly zero expected gain

Inside any six-column by five-row patch, divide a pair of multipliers
by their gcd. The remaining values are \(a^4,b^4\), where
\(a,b\le2^5 3^4=2592\). Each of \(|a-b|,a+b,a^2+b^2\) is below Z.
Thus no fresh prime can divide their difference, so all queried
residues and the final target are distinct at every p. The conditional
survival equals W and the unconditional survival equals S exactly.
For h given previous labels that all passed the fresh sieve,
the conditional survival is \(\prod_p(1-1/(p-h))\), strictly below
the baseline when h and the prime set are nonempty. A prime
certificate includes information beyond trial survival.

## A simultaneous-congruence family at prize size

Let \(Y=2^{25},\ P_b=\prod_{p\le b} p,\ T=P_Y/P_Z,\ L=2^{117000000}\).
Choose \(U\) uniformly in \([0,T)\) and \(V\) independently and uniformly
in \([L,2L)\), both integral. Put
\[
 c\in\{1,5\},\quad cP_Z/6=1\bmod3,\qquad
 z=(P_Z/6)\,[6(U+TV)+c],\qquad
 n_r=1+2^{166900000}zr^2
\]
for \(1\le r\le2^{23},\ 3\nmid r\). The 5,592,406 values are distinct
and 17 modulo 24. All avoid every prime through Z.
The replay computes the 48,402,920-bit length of \(P_Y\).
Since \(LP_Y\le z<2LP_Y\), all labels meet the digit bounds and
\(zr^2<2^{166900000}\). The base-three Proth test
\(3^{(n_r-1)/2}=-1\bmod n_r\) is exact. Necessity follows from
quadratic reciprocity. Sufficiency follows because the order of three
at every prime divisor must contain the full power of two in \(n_r-1\),
which exceeds \(\sqrt{n_r}\).

At primes \(Z<p\le Y\), U supplies independent uniform residues.
Distinct r and s have distinct squares since both \(|r-s|\) and
\(r+s\) are below p. Thus the entire family has the zero-gain property
above for every adaptive ordering, with no residue-law assumption.

### What the residue data can reveal about actual primes

Grant a selector even the entire U. Keep V hidden except for yes/no
primality outcomes at the positions it chooses. For fixed U and r,
varying V places \(n_r\) in a progression of step
\(Q=2^{166900000}r^2P_Y\) over L consecutive terms. Its only step
primes are those through Y. If the progression has a common divisor
with Q, no term can be prime since each exceeds Q. Otherwise the
Brun–Titchmarsh inequality bounds the prime probability by
\[
 \frac{2Q}{\varphi(Q)\log L}=\frac{2C(Y)}{\log L}
 <7.61650\cdot10^{-7}.
\]
This uses an interval of length QL. On the all-failure path, U and
the selector's private randomness specify its first 14 choices. A
first success must be at one of them. The union bound gives
**less than 0.001067%** probability of at least one prime.
This restriction on available observations matters. Computing
additional functions of V, including inspecting the full candidate
integers, goes beyond this experiment.
[Montgomery and Vaughan](https://doi.org/10.1112/S0025579300004708)

## Exhaustive small experiment

Take fresh primes 17, 19, 23 and 29. There are 215,441 joint residue
assignments. At each state the replay compares the best unseen target
against every possible next query. Each query partitions the possible
residues by its four strike bits. Summing optimal child counts gives
the exact expected number of successes on the parent set of assignments.
A separate forward replay follows the winning policy on all 215,441
integers U, testing the label congruences directly. The neutral
martingale counts at the leaves sum to 177,408 for every policy tested.

| Maximum reports | Square family wins | Two-smooth grid wins |
|---:|---:|---:|
| 0 | 177,408 | 177,408 |
| 1 | 177,408 | 188,892 |
| 2 | 177,408 | 195,228 |
| 3 | 177,408 | 195,228 |
| 5 | 177,408 | 195,228 |

The square example uses \(Z=13,\ Y=29,\ V=1\), exponent 40 and
\(r=1,2,4,5,7,8\). The replay verified all five positive all-pass
conditioning counts. On every 541st lift, 2,394 base-three tests
matched FLINT, including 244 primes. The two-smooth example uses
\(1+2^{22}3^{13}(1+P_{13}U)16^i81^j\) on three columns and two rows.
At most five reports generated 23,583 decision states for the squares
and 18,290 for the rectangle. The full replay used 0.71 CPU seconds
on one low-priority thread.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskmiddenserectcondition.py
~~~
