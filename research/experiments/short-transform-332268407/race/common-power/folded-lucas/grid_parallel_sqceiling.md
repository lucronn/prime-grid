# What the spacing tests can tell a prime-candidate ranking

On the [6,805,915 survivors](grid_parallel_sqreplicate.md), the
[divisor selector](grid_parallel_sqselect.md) uses projected hit
tests of widths dividing 360. Suppose we turn these tests around
and score the large candidates using **any combination of the
projected hit indicators**. At least **13,041 candidates** share
the same indicators as each survivor, counting the survivor itself.

Grant a selector the true prime counts of the classes below, let
it choose classes adaptively, and break ties uniformly among untested
members of the chosen class. If the whole pool contains a single
prime, the best possible success probability in 14 tests is bounded
by **0.107354%** rounded. To reach 50% in 14 tests would require
at least **630 actual primes** in the pool, even under the most
favorable placement. The actual prime count is unknown.

This bound applies to the specified projections and tie rule.
The position itself, neighboring patterns, and additional arithmetic
can distinguish members of the same class. For example, after adding
three further prime factors to the projection width, 118 classes
have only one member. The calculation places no bound on unrestricted
prediction from the full numerical inputs.

[Offline replay](grid_parallel_sqceiling.py) · [Divisor spacing measurements](grid_parallel_sqreplicate.md)

## Why the classes stay together

Write \(H=83,048,203,\ k=\lfloor r(\log_2 3-1)/2\rfloor,\ v=H-r-2k\).
Set \(x=2r+1,\ z=k-(H+1)/2\). Then \(2v+1=-x-4z\).
The [primitive screen](grid_parallel_sqprimitive.md) ensures
\(\gcd(x,z)=1\).

For a trial prime p the [line condition](grid_parallel_sqlines.md) is
\[
  a^r b^k=t,\qquad a=81/16,\quad b=1/256,\quad t=-1/(36\cdot16^H).
\]
Let D be the order of the generated subgroup and assume t belongs
to it. Otherwise there are no hits. For each \(w\mid\gcd(D,M)\),
the projected hit asks whether
\[
 \left(a^rb^k/t\right)^{D/w}
       =\left(-(9/4)^x b^z\right)^{D/w}=1\bmod p.
\]
Use \(M=360\) initially. Two positions are grouped when
\[
                      xz'-zx'=0\bmod M .
\]
For each prime power dividing M, primitivity makes this equality
equivalent to the pairs differing by a common unit multiplier u
modulo that power. Combine the units by CRT. Since x and \(x'\) are
odd, the multiplier can be lifted at two to satisfy
\(x'=ux\bmod 2M\) while preserving \(z'=uz\bmod M\).
Now \(9/4\) has order dividing \(2D\), b has order dividing D and u
is odd. The second projected value equals the first raised to u.
Both have order dividing w, coprime to u. Thus **every possible
projected hit decision agrees within a class**, even if the selector
can choose arbitrary trial primes, widths and combinations.

For each prime power \(q=p^j\) dividing M exactly, store \(z/x\bmod q\)
if x is a unit. Otherwise store \(x/z\bmod q\) with a separate tag.
The second coordinate then has \(q/p\) possibilities.
At two only the first case occurs. For 360 this gives at most
\(8\cdot12\cdot6=576\) classes. The table uses the actual saved mask.

| Features | Occupied classes | Minimum size m | Median size | Maximum size |
|---|---:|---:|---:|---:|
| Projected, \(M=360\) | 292 | 13,041 | 24,300.5 | 33,051 |
| Also 7, \(M=2,520\) | 2,296 | 1,425 | 3,053 | 4,365 |
| Also 11, \(M=27,720\) | 26,951 | 64 | 260 | 554 |
| Also 13, \(M=360,360\) | 349,277 | 1 | 20 | 233 |
| Full pair \((r,k)\bmod360\) | 56,064 | 50 | 125 | 201 |

The last row gives the two residues directly, extra information
beyond their projected hit indicators. At \(M=360,360\), 773,929
positions belong to classes of size 14 or less. Small class size
alone provides no evidence of primality.

## Exact bounds for a short list

Let the actual total number of primes be K, and suppose \(B\le m\).
After j misses any next class has at least \(m-j\) untested members
and at most K primes. Multiplying the conditional miss probabilities
gives the bound
\[
   \Pr(\text{success in B tests})\le
   F(m,K,B)=1-\frac{\binom{m-K}B}{\binom mB},
\]
with zero numerator if \(m-K<B\). The bound is sharp for unrestricted
placements of K marks by putting as many as possible into a smallest
class. This argument also applies to a fixed tie order averaged over
uniformly permuted assignments within each class. The arithmetic
primality labels themselves are fixed.

With one mark under the within-class permutation model, even the
correct 360-class and another eight binary answers about its location
allow success in 14 tests with probability at most
\(14\cdot 256/13,041<27.49\%\). On a history of misses there are at
most 256 possible binary transcripts. The union of the corresponding
test lists covers at most 3,584 locations. This counts eight auxiliary
bits in total. A feature recorded on every position can carry much
more information.

For the whole pool of size n, uniform testing without replacement
gives \(F(n,K,B)\). At positive K the lift is at most \(n/m\).
Indeed, for \(c\ge\max(K,B)\), grouping by first success gives
\[
 c F(c,K,B)= K\sum_{j=0}^{B-1}
               \frac{\binom{c-K}j}{\binom{c-1}j}.
\]
Each ratio increases weakly with c by its product formula.
When \(K>m\) use \(nF(n,K,B)\ge K\).

| Projection M | Per-budget lift ceiling | K needed for 50% in 10 tests | In 14 | In 20 |
|---|---:|---:|---:|---:|
| 360 | 521.89× | 874 | 630 | 444 |
| 2,520 | 4,776.09× | 96 | 69 | 49 |
| 27,720 | 106,342.43× | 4 | 3 | 2 |
| Full residue pair mod 360 | 136,118.30× | 4 | 3 | 2 |

For the 50% test-count comparison, write \(K_*(m,B)\) for the
smallest K permitting \(F(m,K,B)\ge1/2\). Let \(T(n,K)\) be the
minimum uniform test budget giving \(F(n,K,T)\ge1/2\).
As T decreases with K, any selector reaching 50% by budget B
satisfies
\[
                  T(n,K)/B\le T(n,K_*(m,B))/B.
\]
The replay checks each integer B from 10 through 20 using exact
binomial coefficients. The largest ratios over these budgets are
**539.6×** at \(M=360\), **4,909.91×** rounded at 2,520 and
**108,284.6×** at 27,720. These compare numbers of tests within
the same grid, assuming free scoring. They do not supply measured
device times or a comparison with the Mersenne archive.

## Checks

The replay loaded the checksum-verified survivor mask and used
the [enclosing floor sums](grid_parallel_sqshort.md) to certify the
integer slope calculation. It checked the cross product of every
member against its representative at each of the four moduli.
For \(p=70,070,401,\ D=1,459,800\), direct modular powers verified
the projected decisions at all 24 widths dividing 360 on the 56,064
occupied residue pairs, 1,345,536 checks. A single low-priority
run took 0.77 CPU seconds and performed no new trial interval scan.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_sqceiling.py
~~~
