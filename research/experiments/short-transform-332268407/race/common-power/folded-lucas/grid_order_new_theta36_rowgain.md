# A deeper screen with two common affine starts

Using **159,776,768 raw positions**, a screen through \(2^{40}\)
followed by at most **3,237,000** long tests and one final proof gives
a success bound above **50.00225%**. At \(2^{46}\) the cap drops to
**2,815,200**. These calculations use the [fresh certified step](grid_order_new_theta36_screenyield.md)
and include the chance of failure during setup. The latter cap is
40.86% below the 4,759,883 independent tests needed after screening
through 150 million.

The [version without wraps](grid_order_new_theta36_rowjump.md) reports
only the cells a trial prime can strike, with a new calculation for
correlations between rows. This saves individual row checks at the
cost of a slightly larger long-test budget.

The [earlier deep screen](grid_affine_depth.md) gave sufficient caps
of 3,250,000 and 2,820,000 at these same two depths on a single
68,719,476,736-position line. The new grid needs 430 times fewer raw
positions, at the cost of more small calculations per trial prime.
Even with free screening, the full \(2^{46}\) schedule charges over
3,848 T4-years in dense writes alone. The calculation concerns the
budget for a 50% chance before the draw. Its cutoffs and caps have
not been run at prize size. [Interval and reduced replay](grid_order_new_theta36_rowgain.py)

| Rows m | Columns L | Screen through | Cap r | Success above | Dense write years above |
|---:|---:|---:|---:|---:|---:|
| 512 | 318,000 | \(2^{37}\) | 3,570,000 | 50.13061% | 4,879 |
| 256 | 645,000 | \(2^{38}\) | 3,525,000 | 50.03484% | 4,818 |
| 256 | 645,000 | \(2^{40}\) | 3,350,000 | 50.03564% | 4,579 |
| 16,384 | 9,752 | \(2^{40}\) | 3,237,000 | 50.00225% | 4,424 |
| 64 | 2,930,000 | \(2^{46}\) | 3,305,000 | 50.02294% | 4,517 |
| 16,384 | 9,752 | \(2^{46}\) | 2,815,200 | 50.00533% | 3,848 |
| 16,384 | 9,752 | \(2^{50}\) | 2,590,000 | 50.00428% | 3,540 |

## How rows share the screen

Write \(N=332192810,\ X=2^N,\ T=2^{61}-1\) with T prime.
Take either step plan in the [independent sampler](grid_order_new_theta36_screenyield.md#choosing-the-progression).
Set \(D=\lceil X/q\rceil\) and let K be the largest power of T
at most \(X/q\). Then \(K>2^{221243885}\) and \(qK>X/2^{61}\).
Draw z and v independently and uniformly modulo K. Draw m independent
indices \(0\le t<T\) with replacement. For each such index use
\[
 w_t=\lfloor(z+tv)/K\rfloor,\quad u_t=z+tv-w_tK,\qquad
 n_{t,j}=1+q(D+u_t+j),\quad 0\le j<L .
\]
All labels lie in \((X,3X)\) and have 100,000,001 digits. The wrap
count \(0\le w_t\le t\) is computed only once per row.

For each prime p through the chosen cutoff Y, reduce
\(-q^{-1}-D-z,\ v,\ K\) modulo p once for the entire grid.
All prime divisors of q exceed Y. The single excluded column residue
in row t is
\[
       j=-q^{-1}-D-z-tv+w_tK\bmod p .
\]
Thus two products of at most 61-bit and 50-bit operands give the
row correction. A streamed pass needs a bit per raw position, about
19.05 MiB for the 16,384-row choice, plus prime and arithmetic buffers.
The straightforward pass still takes \(m\pi(Y)\) row updates.
For example, the [theta estimate](grid_reciprocal_flat.md#bounding-the-benefit-of-small-prime-screening)
implies more than \(3.6\cdot10^{16}\) updates at 16,384 rows and
\(Y=2^{46}\). The smaller row counts trade off this work against
extra tests. The table charges \(rN(N-1)\) bits for a full binary
Euler schedule with one dense write per square, at 320 GB/s and
365 days a year. It excludes early stopping, setup and verification.

Pool all survivors, counting repeated positions separately. When
more than r survive, draw r positions uniformly without replacement.
Apply the base-two Euler screen to the chosen positions until the
first pass. Try one [order and discriminant proof](grid_order_new_theta36_reuse.md#one-leaf-per-distinct-prime)
there, with an independent uniform base. Any failure ends the run.

## Probability that one row has a prime

Condition on a good q. Each \(u_t\) is uniform modulo K. The two
endpoints for a fixed column lie in \([X/2,3X]\) and differ by qK.
In the [prime weight calculation](grid_order_new_theta36_screenyield.md#main-prime-probability),
replace the interval length by qK. This gives relative error at most
\[
  6\cdot2^{61-143}+2\cdot2^{44+61-160}<2^{-53}.
\]
Using \(q/\varphi(q)<1+2^{-492}\), the prime probability lies between
\(a_-=a(1-2^{-26})\) and \(a_+=a(1+2^{-52})\), for \(a=1/(N\log 2)\).

For two columns separated by g, odd g gives zero joint probability
by parity. For even g the [window Selberg estimate](grid_circle_windows.md#probability-that-a-window-works)
applies with \(Q=q,\ Z=2^{110620000}\). Indeed each prime outside q
forbids one class of the start when it divides g, two otherwise.
The bound is
\[
 \frac{2(q/\varphi(q))^2}{\log^2 Z}\prod_{p\mid g}\frac p{p-1}
       +\frac{Z^2(1+\log Z)^2}{K}.
\]
For even g take out the factor two and expand the product on odd
primes as a sum of \(1/\varphi(d)\) over odd squarefree divisors d.
At most \(L^2/(2d)\) ordered distinct pairs have gap divisible by
2d. Hence the average factor, normalized by all \(L^2\) pairs, is
at most \(\prod_{p>2}(1+1/(p(p-1)))<1.295743\). The replay uses
primes through 100,000 and a telescoping tail. Thus for the prime
count P in one row,
\[
 E[P(P-1)]<24(La)^2,\qquad
 \Pr(P>0)\ge La_- -12(La)^2=h .
\]

## Dependence from the two shared integers

For different fixed indices t and s the determinant \(s-t\) is a
unit modulo K, so \((z,v)\mapsto(u_t,u_s)\) is a bijection.
For any function f of a single start, write
\(F(z,v)=T^{-1}\sum_{t<T} f(u_t)\). It has mean \(E f\) and
variance \(\operatorname{Var}(f)/T\) by pairwise independence.
Given z and v the m row draws are independent, even with repetitions.

Apply this to the indicator of a row with a prime. Its variance is
at most \(La_+\). The function \(1-(1-x)^m\) is increasing on
\([0,1]\) and has second derivative at least \(-m(m-1)\). Taylor's
inequality at \(E f\) gives the probability of a hit before trimming
at least
\[
       1-(1-h)^m-\binom m2 La_+/T .
\]

## Trimming a crowded grid

Let \(V=\prod_{p\le Y}(1-1/p)\). The ideal complete-period survivor
count in a row has mean LV and variance at most LV. For a pair
at gap g the joint probability is zero for odd g. For even g it is
\[
 2V^2\prod_{2<p\le Y}\frac{p(p-2)}{(p-1)^2}
                    \left(1+\frac{[p\mid g]}{p-2}\right).
\]
Expanding and counting pairs with gap divisible by 2d as before
replaces each bracket \([p\mid g]\) by \(1/p\) in the upper bound.
Each local product then equals one. As in the
[fixed-stride variance proof](grid_affine_sanity.md#survivor-count-at-fixed-b),
the first two moments on the real interval follow by inclusion and
exclusion through orders 255 and 256. Per event the error is below
\(10^{256}/256!+257\cdot2^{51\cdot256}/K<2^{-820}\), since the
sum of exclusion probabilities is below \(2\log(1/V)<10\).

For S the combined survivor count, set
\(\lambda=mL/C_-+2^{-700}\), where \(C_-\) is the
[Mertens lower bound](grid_reciprocal_flat.md#bounding-the-benefit-of-small-prime-screening)
on \(1/V\). The error allowance covers the first and second moments
since \(mL<2\cdot10^8\). The shared-start identity for the row count
gives \(E S\le\lambda\) and
\(\operatorname{Var} S\le\lambda(1+(m-1)/T)\).

When at least one prime is present, losing every prime by trimming
requires dropping a specific one. This costs at most
\((S-r)_+/r\) conditionally. Since \(r>\lambda\),
\((S-r)_+\le(S-E S)^2/(4(r-E S))\) by completing the square.
The table therefore subtracts just
\[
             \frac{\lambda(1+(m-1)/T)}{4r(r-\lambda)}
\]
from the pre-trim bound. The [Euler false-pass argument](grid_sphere_liftorder.md#uniform-error-bound-for-a-fresh-draw)
uses the same \(1/d+1/K\) residue bound on every raw label.
The initial replay omitted the 8,000-bit allowance for the
small-order divisor sum. Its corrected term per label is
\(2^{576+8000-32768}=2^{-24192}\). Including this correction and
the 61-bit interval loss, the false-pass union bound over 200 million
labels is below \(1.718\cdot10^{-138}<2^{-450}\). All seven schedules
still clear 50% after charging the combined \(2^{-41}\) allowance
for that error, seed failure, exceptional steps and the
single final witness, using the independent sampler's estimates.

## Checks

On \(K=5^2\) all 625 start pairs verified the variance identity
for prime indicators and survivor counts. The exact chance of at
least one hit in seven sampled rows was \(48166588/48828125\).
On 65,536 reduced 181-bit positions, including deliberately repeated
rows and slopes 0, 1 and \(K-1\), every screen bit agreed with an
independent primorial gcd. Of 5,593 surviving occurrences, 497 were
prime according to FLINT. All 497 passed Euler and received proofs.
The single-thread screen alone took 3.48 ms in this small control.

### Sampling without replacement

For \(q=11,\ X=128,\ T=3,\ K=9,\ D=12\) take two rows of four
positions. For each screen the replay enumerated all 729 equally
likely choices of z, v and the two row indices, including repetitions.
It used direct trial division for primality and enumerated every
subset of \(\min(r,S)\) surviving occurrences. With P primes among S
survivors and \(k=\min(r,S)\), the share of subsets containing no
prime was exactly \(\binom{S-P}k/\binom Sk\) on every grid. The
average weights all grids equally. Before trimming, the
chance of a prime was \(148/243\) for both screens.

| Screen through | Cap | Subsets counted | Chance after trimming | Loss | Variance bound on loss |
|---:|---:|---:|---:|---:|---:|
| 3 | 3 | 1,134 | 146/243 | 2/243 | 4/27 |
| 7 | 2 | 1,311 | 415/729 | 29/729 | 22/27 |

In 128 seeded draws using the same reduced 181-bit parameters as
above, each fresh grid had three rows of 36 positions and a cap of
nine tests after screening through 997. Of 82 grids containing at
least one prime, two lost all primes during trimming. The replay
sampled without replacement on the 54 oversized grids. In 673 Euler
tests it nominated 80 positions. Each was the first selected prime
according to FLINT and all 80 received proofs. These draws test the
policy and stopping rule at reduced size.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_order_new_theta36_rowgain.py
~~~
