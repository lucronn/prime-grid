# Can a near miss at one trial prime predict the next result?

The learned ranking picked **29,406** labels clear through \(2^{40}\) against a random-selection mean of **29,372**. On a separate smaller-degree calculation with proved prime labels it picked **246 primes** against a mean of **270**. A direct ranking by closeness to a hit picked 29,418 and 281 respectively.

The [full-grid write budget](grid_heritage_window.md) permits at most 1,878,397 tests under its assumptions. Reducing the modeled 3,232,021 tests to this count calls for about **1.72 times** the prime rate. The observed enrichments provide little reason to prioritize these rankings.

[Replay](grid_heritage_signal.py) · [Screened grid](grid_heritage_window.bits) · [Construction](grid_heritage_density.md)

## What the ranks use

For \(41974809\le t<50363417\), set

\[
W=273992304024574539740328983693440,\qquad B=Wt^2,\qquad N=1+B^D.
\]

An active trial prime has \(q=1+2Dj\) and \((W/q)=(-1)^j\). If \(q\nmid t\) then
\[
 Z_q=-B^D\bmod q,\qquad Z_q^j=1.
\]
The order \(r_q\) of \(Z_q\) divides j. Order one gives a proved composite in the tests below. After excluding these, a small order means many powers of \(Z_q\) still land at one. Record \(r_q=0\) when \(q\mid t\).

* The direct score is \(-\sum_{q:r_q>0}1/r_q\). It favors labels with fewer close calls.
* The learned score uses each pair \((q,r_q)\) as a category. If P is the training positive rate, and a and b count training positives and negatives in that category, add \(\log((a+256P)/(b+256(1-P)))\) to the score. The 256 prior observations temper small categories.

In each experiment use seed 2,310 to sample without replacement in each half of the interval. Learn only on the lower half, then rank the upper half once. Pick the highest-scoring fraction \(1878397/6450191\), rounding the count down. The comparison below uses the mean and standard deviation of an equally sized uniform sample without replacement from the same held-out labels. The deviations describe the rankings on these panels.

| Positive outcome | Held out | Positive | Picks | Random mean ± SD | Direct | Learned |
|---|---:|---:|---:|---:|---:|---:|
| Clear through \(2^{40}\) | 125,647 | 100,861 | 36,590 | 29,372.00 ± 64.08 | 29,418 | 29,406 |
| Proved prime at degree 2 | 16,250 | 927 | 4,732 | 269.94 ± 13.43 | 281 | 246 |

At \(D=2^{21}\) the sample started with 131,072 labels per half. All 30 order features used primes through \(2^{32}\). Of 251,387 labels clear at that cutoff, the training side had 100,954 positives out of 125,740. The remaining outcomes came from the [saved trial screen](grid_heritage_window.md). Primality of the large survivors is unresolved.

For a separate check sample 32,768 multipliers per half from the actual \(2^{40}\) survivors and form \(1+(Wt^2)^2\). These smaller numbers use the same B. The 44 active primes through 1,024 left 32,462 labels. The training half had 886 primes in 16,212 labels. For all **1,813** primes the replay supplies a Pocklington proof. The known part \(W^2\mid N-1\) exceeds \(\sqrt N\). For each prime \(p\mid W\) the replay finds a base a with
\[
 a^{N-1}=1\bmod N,\qquad \gcd(a^{(N-1)/p}-1,N)=1.
\]
Different p may use different bases. Rejections use GMP compositeness results or direct Fermat failures. FLINT checks every 512th label independently. Both experiments together took 1.48 CPU seconds on one low-priority thread.

## A common limiting density for every multiplier

Fix any positive integer d. Among active primes with \(d\mid j\), consider the projected test
\[
 P_d=Z_q^{j/d}=(-1)^{j/d} B^{(q-1)/(2d)}\pmod q .
\]
Every true hit must give \(P_d=1\). For every t in the grid, the **limiting fraction of these primes with \(P_d=1\) is exactly \(1/d\)**. The result holds even on any fixed compatible arithmetic progression of primes of positive density. For any finite set of such projections with all \(d_i\mid j\), take \(d=\operatorname{lcm}_i d_i\). Then \(P_{d_i}=P_d^{d/d_i}\), giving the same joint distribution of the match indicators for every t.

To see this, refine the progression into residue classes modulo an L divisible by \(4Dd\), \(4W\) and its original modulus. Each class of primes under consideration fixes \(j\bmod 2d\), the quadratic sign and the automorphism of \(F=\mathbb Q(\zeta_L)\). This field contains \(\sqrt W\) by the quadratic field conductor formula. Put \(\alpha=B^{1/(2d)}>0\), \(E=F(\alpha)\). Since \(\alpha^d=t\sqrt W\) and the roots of unity are in F, \(E/F\) is Galois of degree \(m\mid d\). Its automorphisms multiply \(\alpha\) by a group of m roots of unity, so \(\alpha^m\in F\).

The odd part of W is squarefree and exceeds every t. Some odd prime therefore divides B exactly once. If \(m<d\), then \(X^{2d/m}-B\) is Eisenstein at this prime and has degree greater than two. Its positive real root \(\alpha^m\) generates a real field missing the nonreal conjugates. This contradicts every subfield of an abelian extension of the rationals being Galois. Hence \(m=d\).

The field E is Galois over the rationals. For one fixed prime class above, write its d Frobenius lifts on \(\alpha\) as \(\alpha\mapsto\zeta_{2d}^k\alpha\). They give every exponent of the parity fixed by \((-1)^k=(W/q)=(-1)^j\), once each. Reduction at a prime of E above q identifies \(B^{(q-1)/(2d)}\) with \(\zeta_{2d}^k\). Multiplication by \((-1)^{j/d}\) gives each d-th root once. Exactly one lift yields the identity. This condition is invariant under conjugation since changing the prime above q changes the root of unity by a unit power. The Chebotarev density theorem gives the claimed ratio after omitting finitely many ramified primes.

This argument requires fixed d as q grows. The full hit test takes \(d=j=(q-1)/(2D)\), which grows with q. The density statement gives neither a finite-interval error bound nor a prime probability for the actual survivors.

## Replay

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_heritage_signal.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_heritage_signal.py --reduced
~~~
