# Can a few shared powers identify every prime on the rectangle?

Dropping the denominator of the [two-checkpoint calculation](grid_parallel_pelldiskmiddenserectbin.md)
admits two small primes into the answer on the actual grid. Checking
their positions separately ruled out **345 more composites**, leaving
**8,881,216** of 67,108,864 entries. A replacement using one gcd passed
2,719 reduced tests. On the 12 by 12 example it took 30 times as long
as separate tests.

I also checked whether a short signed sum of powers could replace
the long calculation. A polynomial enforcing all of the required
cyclotomic zeros on the screened grid and nonzero at one needs at least
\(2^{3936}3^{712}>2^{5064}\) nonzero terms after expansion. Factoring
the polynomial makes its description short. The construction below
uses 5,462 factors and still needs almost the full powering depth.

[Replay](grid_parallel_pelldiskmiddenserectsparse.py) ·
[Input mask](grid_parallel_pelldiskmiddenserectdeep.md) ·
[Base-five witness](grid_parallel_pelldiskmiddenserectangle.md#why-five-suffices)

## Where the false matches occur

Put \(A=166096406,\ B=104795165,\ S=8192,\ D=2^A3^B\).
Each label is \(n_{ij}=1+D16^i81^j\), with \(0\le i,j<S\).
Let M be the product of the 8,881,561 labels surviving the prior
screen. For \(a_*=A+4(S-1),\ b_*=B+4(S-1)\), consider
\[
       \gcd(M,5^{2^{a_*}3^{b_*}}-1).
\]
This contains every prime label by Fermat's theorem. Both smaller
primes below also divide it since their predecessors divide the
exponent. In fact both already divide \(5^{D/6}-1\).

| Prime p | \(p-1\) | Previously unresolved entries divisible by p |
|---:|---:|---:|
| 786,433 | \(2^{18}3\) | 203 |
| 102,036,673 | \(2^6 3^{13}\) | 142 |

These sets are disjoint. The two passes compared \(16^i\) with
\(-D^{-1}81^{-j}\) and \(16^{-i}\) with \(-D81^j\) respectively.
They agreed at every cell, and direct modular powers verified every
exclusion. This identifies two false factors in the product. It
does not claim the entire composite labels pass a primality test.
The new mask has the following SHA-256 in the prior row order.

~~~text
eac089324ff591f6ed2049610bc302d0e3a812d32f13436854cedc7d9b32fe7e
~~~

## A one-gcd replacement

On **every** label, proper divisors greater than one are excluded
from \(1\bmod U\) for both \(U=2^A\) and \(U=3^B\). The
[fractional-part test](grid_parallel_pelldiskmiddenserectbin.md#one-exclusion-on-all-positions)
applies to either U. The replay checked \(U^3>2^{48}(n-1)\)
and \(U>2^{48}\). A proper split would require the fractional part
of \((n-1)/U^2\) below \(2^{-47}\). For each U start with the
first 90,149 fractional bits of \((D/U)/U\), then multiply by 81
per row. No row contained a run of 40 identical bits in its first
\(4(S-1)+40\) positions. Column shifts by \(4i\) therefore leave
a fraction between \(2^{-40}\) and \(1-2^{-40}\) before the omitted
tail, whose effect is less than \(2^{-48}\).

Take \(X=5^{D/6},\ L=4S-3\), and write
\[
 F(Z)=
 \prod_{3\mid A+4i}(1+Z^{16^i3^L})
 \prod_{3\mid B+4j}(1+Z^{81^j2^L}+Z^{2\cdot81^j2^L}).
\]
For M from any subset, \(\gcd(M,F(X))\) is exactly its prime product.
At a prime label X has order \(2^{4i+1}3^{4j+1}\). The first kind
of factor vanishes precisely in its column and the second precisely
in its row. Every prime label belongs to exactly one selected row
or column by the [7 and 13 tests](grid_parallel_pelldiskmiddenserectrate.md#arithmetic-dependence-and-the-next-trial-interval).

Conversely if a prime p dividing M divides a binomial factor,
the order of five modulo p has binary part \(2^{A+4i}\).
A trinomial factor forces ternary part \(3^{B+4j}\), since p
exceeds three. The proper-divisor exclusions force p to be an
entire prime label and prevent it from dividing another label.
Thus every contributing prime occurs just once.

Each axis selects 2,731 indices. The expanded product has exactly
\(6^{2731}\) terms. After reduction modulo \(2^L\), an exponent
determines the binary choices by multiplication by the inverse of
\(3^L\), since \(\sum_i16^i<2^L\). Modulo \(3^L\) it determines
the ternary choices in the same way, using \(2\sum_j81^j<3^L\).
In the implementation two running powers avoid this expansion.

## How short can another signed sum be?

Consider an integer polynomial P in \(Z=5^f\), for a positive f
with \(v_2(f)<A,\ v_3(f)<B\). At a prime label the order of Z is
\[
 2^{r_i}3^{s_j},\qquad
 r_i=A+4i-v_2(f),\quad s_j=B+4j-v_3(f).
\]
Require **formal** vanishing at a primitive complex root of this
order for every unresolved cell, equivalently divisibility by the
corresponding cyclotomic polynomial. This suffices to preserve every
possible prime. The bound concerns this formal construction. A
numerical identity specific to the residue of five at the actual
primes could use other information.

Group the terms of P by the residue of their exponent modulo
\(2^{r_0-1}3^{s_0-1}\). Require that some group have nonzero
coefficient sum. This holds for \(P(1)\ne0\). It is necessary for
an exact gcd on the previous 8,881,561 labels even without that
condition. Otherwise \(P(5^f)\) vanishes modulo 786,433 because the
order of \(5^f\) there divides this grouping modulus. On the new
mask we retain the nonzero group condition explicitly.

For a cell \((i,j)\), fix any prefix of the low \(r_i-1\) binary
and \(s_j-1\) ternary digits of the exponents. Let \(C_{ab}\)
sum the coefficients in each of the two by three next-digit bins.
At a required zero,
\[
                    C_{0b}-C_{1b}\quad\text{is independent of b}.
\]
Indeed integer coefficients force vanishing at all primitive roots.
By CRT their characters are all products of primitive binary and
ternary characters. The primitive characters on each axis span
the functions summing to zero across the next digit at each fixed
prefix. They have this property by a geometric sum and their number
equals the dimension. Testing their products against the coefficients
gives the stated identity by taking a difference on both axes.

Let \(B_{ij}\) bound the number of terms needed inside a prefix
with nonzero sum. Set \(B_{Sj}=B_{iS}=1\). With
\(R=B_{i+1,j},\ T=B_{i,j+1}\), use the backwards recurrence
\[
 B_{ij}=
 \begin{cases}
 \max(R,T,\min(2R,3T)) &\text{if the cell is required},\\
 \max(R,T) &\text{otherwise}.
 \end{cases}
\]
A nonzero sum survives in at least one finer prefix on either axis.
This gives R and T even with gaps between digit positions. Also
\(B_{ij}\le2R\) by induction, since \(T\le2B_{i+1,j+1}\le2R\).

At a required cell, if both binary row sums are nonzero, the
prefix costs at least \(2R\). Otherwise the common difference is
nonzero. Every ternary column with nonzero sum costs at least T.
In a column summing to zero both entries must be nonzero, so it
costs at least \(2B_{i+1,j+1}\ge T\). The three columns then cost
at least \(3T\). This argument allows negative coefficients and
arbitrary cancellation.

On both survivor masks this gives
\(B_{00}=2^{3936}3^{712}\). Even if several polynomial probes share
the coverage, their product obeys the same bound when it satisfies
the nonzero group condition. With at most 256 terms per probe this
requires at least 634 probes. A quotient cancelling common zeros,
as in the two-checkpoint test, falls outside this condition.

There is a separate degree cost. For each required cell,
\(f\deg P\ge f\varphi(2^{r_i}3^{s_j})\ge(n_{ij}-1)/3\).
Producing Z by multiplication starting at five and then P by
polynomial arithmetic therefore takes total multiplication depth
at least \(\log_2((n_{ij}-1)/3)\). Each layer at most doubles
the degree. This applies to a power stage followed by evaluation
from that scalar. The support bound alone makes no circuit claim.

## Controls and timings

The replay processes the full mask one antidiagonal at a time.
It represents \(2^u3^v\) by \(10^{12}u+1584962500721v\).
Interval logarithms and all 8,192 possible positive differences
in v certify that this preserves every comparison. Direct integer
recurrences agreed on 324 random masks. For orders 6, 12, 18 and
36, polynomial remainders modulo five checked the support bound
on all 7,841 normalized inputs with at most three terms and nonzero
total in \(\mathbf F_5[X]/(X^{36}-1)\), translating and scaling
one term to one.

The one-gcd construction agreed with FLINT and separate tests
on 464 reduced grids covering 2,719 entries including 136 prime
occurrences and five grids with multiple hits. For \(A=162,B=105\)
and the two-checkpoint parameter \(v=95\), each timed grid contained
one prime. Median CPU milliseconds across six rotated rounds were

| Side | One gcd | Two checkpoints | Separate |
|---:|---:|---:|---:|
| 4 | 1.828 | 1.419 | 0.308 |
| 8 | 21.151 | 16.126 | 1.115 |
| 12 | 80.154 | 55.357 | 2.668 |

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskmiddenserectsparse.py
~~~
