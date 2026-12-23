# Can random inputs shorten the shared Proth calculation?

The initial power can be shortened from 332,192,806 to **83,065,262**
squarings per input to the power map. At the shorter length the
high-coverage test needs \(2^{124563790}\) random inputs. A degree
bound limits other attempts to replace this long power with many
short random comparisons. These limits concern the computations
specified below.

[Replay](grid_proth_draws.py) · [Deterministic version](grid_proth_chirp.md) · [Two sums and a resultant](grid_proth_cross.md)

## A test for the entire batch

Take any nonempty subset of the [4,798,678 screened Proth labels](proth_eta_band34.md)
\(N=1+h2^m,\ m=332192807,\ h=2+3t<3\cdot 2^{26}\).
Write P for its product. These labels have no prime divisors through
\(2^{34}\) and are pairwise coprime, since a shared odd prime would
divide the difference between two multipliers.
The [divisor exclusion](grid_proth_oddchannels.md#applying-the-first-implication-at-prize-size)
shows that for a composite label no prime q dividing it is
1 modulo \(2^{83065263}\). Choose
\[
 83065262\le s\le m-1,\quad e=m+28-s,\quad L=2^{\lfloor e/2\rfloor},
 \qquad B=\begin{cases}12L&e\text{ even},\\16L&e\text{ odd}.\end{cases}
\]
Sample B independent integers \(y_i\) uniformly in \([0,R)\) with
\(R=2^{m+36}\). Share the same draws across the whole batch. Define
\[
 u_i=y_i^{2^s}\bmod P,\quad
 C=\gcd\left(P,\prod_{i<j}(u_i+u_j)\right),\qquad
 G=C/\gcd\left(C,\left(\prod_i y_i\right)^{2^{24}}\right).
\]
For every composite component q the nonzero \(u_i\) have odd order
modulo q, since \(2^{s+1}\nmid q-1\). If a pair sums to zero there,
both entries are zero. The second gcd removes that prime completely
as its multiplicity in P is less than \((m+28)/34<2^{24}\).
Thus G contains **only prime labels**. A genuine prime can be lost
if any draw is zero there or if no two powers are opposite.

## High coverage

At a prime label p, a uniform nonzero input maps to a uniform member
of a group of even cardinality
\(K=(p-1)/2^s<3\cdot 2^{e-2}\), partitioned into opposite pairs.
Each actual draw contains a uniform nonzero part of mass at least
\(\lfloor R/p\rfloor(p-1)/R\ge 1-p/R-1/p>255/256\).
The chance of any zero is at most \(B(1/p+1/R)<B2^{-m}\).

To bound the chance of no opposite pair, replace B by an independent
Poisson count M of mean \(255B/256\). The miss probability decreases
with the count. Chebyshev gives \(\Pr(M>B)\le65280/B<1/2\).
Consequently twice the Poisson miss probability bounds the miss rate
at fixed B. Discard the draws outside the uniform part and thin further
to mean \(u=127B/128\), possible because \((255/256)^2>127/128\).
Each class then has an independent Poisson count of mean \(v=u/K\).
The resulting bound is
\[
 2(2e^{-v}-e^{-2v})^{K/2}
 \le 2\exp\!\left(-\frac{u^2}{2(K+2u)}\right).
\]
Indeed the derivative of \(v-\log(2-e^{-v})\) is at least
\(2v/(1+2v)\) using \(e^{-v}\le1/(1+v)\). Integrating from zero
gives a lower bound of \(v^2/(1+2v)\).

With \(L\ge2^{14}\) the exponent exceeds 94.32 for even e and
83.89 for odd e. Also \(B\le2^{124563790}\). Taking the union bound
over all eligible labels, the probability of **any loss is below
\(2^{-96}\)**. This probability is over the independent integer draws.
The [50% batch estimate](proth_eta_one.md#cost-of-the-missing-step)
is a separate heuristic about the number of prime labels.

## Why shorter powers cost more

A draw reduced modulo p has maximum point mass
\(\lceil R/p\rceil/R\le(257/256)/p\). For any one pair, fixing
the first draw leaves a nonzero polynomial of degree \(2^s\)
in the second. Thus the probability of retaining p is at most
\[
 \binom B2\frac{257\cdot 2^s}{256p}.
\]
Even a 50% retention chance at this one prime requires
\(B>2^{(m-s)/2}\). At the shortest power this exceeds
\(2^{124563772}\). The exact formula for the product has total
degree \(\binom B2 2^s\), between \(2^{m+33}\) and \(2^{m+35}\)
for the stated sizes. Combining comparisons into a resultant
preserves that formal degree.

### A limit for other randomized polynomial tests

More generally, let a test extract p by finding a polynomial in
the independent draws that vanishes modulo p. Require that each
polynomial tested is **nonzero as a formal polynomial modulo p**.
The probability that any test succeeds is at most
\[
 \frac{257}{256p}\sum_j \deg F_j .
\]
The bound follows from the multivariate polynomial zero estimate
with the maximum point mass above. For example, induct on the
variables by bounding the chance that the leading coefficient
vanishes, then counting roots in the last variable. For tests
chosen adaptively from earlier yes/no answers about vanishing at
this same p, use the list on the path with all negative answers.
The polynomial choices on this path must be independent of the
draws except through those answers.

In particular let j count binary arithmetic gates applied to raw
variables and constants, with one possible report per gate. Addition,
subtraction and multiplication give degree at most \(2^j\).
A circuit of T gates therefore succeeds with probability below
\((257/256)2^{T-m}\), since \(p>2^{m+1}\). To reach even half
probability at a known prime requires \(T\ge m-1\) in this model.
The same conclusion holds for just the multiplication count when
each multiplication produces at most one report and intervening
additions give no further reports.

For the [modeled 3,840,000-label batch](proth_eta_one.md), assume
every charged gate writes a full residue modulo P. At 320 GB/s,
27,022,998 seconds permit at most 54,231 writes, giving a probability
below \(2^{-332138575}\) at any one prime. Even the shortest single
power would require over 1,312 years of writes. A method using an
identity whose coefficients all vanish at a prime, a different
acceptance rule, or a compressed representation requires its own
analysis. The [deterministic powers](grid_proth_chirp.md) use no
random input and have a separate depth bound.

## Experiments

On small inputs, 15,600 label checks compared the direct pair
product, the resultant of even and odd parts of a polynomial,
and an independent lookup of opposite values modulo each prime.
The three outputs agreed. Of 2,625 positive instances, 613 survived
the intentionally small sets of 4, 8 or 16 draws, which included
forced zeros. The second gcd removed every spurious composite
contribution, changing 808 batches. Exhaustive enumeration of
149,960 tuples checked the miss probability recurrence. If j
distinct values have appeared without opposites, there are j
allowed repeats and \(K-2j\) fresh values.

For 16 labels at \(m=15\), the three larger trials retained all
four primes. Median times are over three repetitions with the same
draws. The direct Proth checks took about 6 microseconds together.

| Squarings per draw | Draws | Pair method |
|---:|---:|---:|
| 14 | 128 | 4.017 ms |
| 12 | 256 | 14.393 ms |
| 10 | 512 | 56.182 ms |

With 64 draws at 14 squarings, computing the pair product using
the reduced polynomial and integer resultant took 3.112 ms against
1.086 ms for the pair loop. For a separate check at the full
exponent, I sampled every 109th record in the known 31-to-34-bit
exclusions. With 12 fixed small unit bases the product was nonzero
in all 13,368 component tests on 4,454 distinct composite labels.
This used supplied q to reduce the exponent modulo \(q-1\).

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_proth_draws.py
~~~
