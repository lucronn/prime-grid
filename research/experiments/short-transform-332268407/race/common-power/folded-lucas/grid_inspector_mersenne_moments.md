# The exact moment order for a linear Mersenne decision

A single aggregate of the [dyadic projection](grid_inspector_mersenne_dyadic.md)
can decide the prime bit. I tested whether a short expansion near
\(X=1\), or features depending on just a few address bits at a time,
can do this. For \(K=2^h,\ h\ge5\), on the formal subgroup columns
with signed residues one modulo eight, the sharp requirements are

* highest coefficient index at least **\(K-9\)** in powers of \(X+1\),
* Boolean degree at least **\(h-1\)** in the h address bits.

One linear functional achieves both simultaneously. At the inspector
exponent this still means degree 83,606,099. The bounds concern exact
linear identities on the indicated family. They allow implicit
evaluation of a high moment, and leave algorithms using relations
specific to the actual inputs open. [Offline replay](grid_inspector_mersenne_moments.py)

## Formal columns and moments

Take \(h<p\), \(M=2^p-1\), and \(L=K/8\). For an odd step g with
\(g=\pm1\bmod8\), write d for the odd residue of \(-1/g\bmod2K\).
Define
\[
 S_g(X)=\sum_{i=0}^{d-1}X^{ig}\pmod{X^K+1}.
\]
This includes every [subgroup column](grid_inspector_mersenne_subset.md#full-density-versus-vanishing-density)
of the correctly folded row with step \(g=M/d\). Changing d by a
multiple of \(2K\) adds complete periods in pairs, which cancel.
The target on a column is \([g=\pm1\bmod K]\), equivalent to the
same condition on d. With \(h=\lceil p/4\rceil\) and p prime above
11, the XOR of the targets gives Mersenne primality.

Write \(X=1+Y\) and work modulo \(Y^K\). A moment of index m means
\([Y^m]S_g(1+Y)\). On address a, its weight is
\(\binom a m\bmod2=\prod_{i:\,m_i=1}a_i\) in binary digits by Lucas'
theorem. These monomials form the unique multilinear basis for all
binary functions on h bits. Thus the degree of a linear combination
of moments as an address weight is the maximum popcount among its
selected indices.

As a series the column is \((1+X^{gd})/(1+X^g)\).
Before cancelling the factor Y use precision \(Y^{K+1}\). Since
\(gd=-1\bmod 2K\) the numerator is \(Y/(1+Y)\) to this precision.
Replacing g by \(-g\) adds \(Y/(1+Y)\) to the quotient, and replacing
g by \(g+K\) adds \(Y^{K-1}\). The latter follows since the two
denominators differ by \(X^g Y^K\) and both start with Y. It suffices
to treat \(g=1+8t,\ 0\le t<L\) and impose both invariances.

## A triangular expansion

Set \(V_t=(1+Y^8)^t+1\). Expanding the denominator gives
\[
 S_{1+8t}(1+Y)=\frac1{1+Y}
    +\sum_{n\ge1}Y^{-n}(1+Y)^{n-1}V_t^n .
\]
For \(1\le j<L\) let \(B_j\) be the XOR of these columns over
all submasks t of j, including zero. Their common first term cancels.
For each set bit b of n, the term \(V_t^{2^b}\) chooses a nonzero
submask \(r_b\) of t with exponent \(8\cdot2^b r_b\).
The XOR over t retains exactly choices whose bitwise OR is j, since
every other choice occurs an even number of times. Therefore
\[
 \sum_b 2^b r_b\ \ge\ j+n-\operatorname{wt}(n).
\]
Indeed \(\sum r_b\ge j\) and each \(r_b\ge1\). The term at n starts
at degree at least \(8j+7n-8\operatorname{wt}(n)\).
At \(n=1\) the unique contribution is \(Y^{8j-1}\). All larger n
have strictly higher order. The subset sums are triangular with
first nonzero entry at \(8j-1\).

At \(j=L-1\) there is an exact identity
\[
                 B_{L-1}=Y^{K-9}+Y^{K-3}+Y^{K-1}.
\]
For \(n=2\) the only choice starts at \(16j-2\ge K\). For \(n=3\)
only \(r_1=1,\ r_0=j-1\) attains the minimum, contributing
\(Y^{K-3}(1+Y)^2\). An extra unit in the weighted sum costs eight
degrees. For \(n\ge4\), \(7n-8\operatorname{wt}(n)\ge19\)
by checking 4 through 7 and then using
\(\operatorname{wt}(n)\le(n+1)/2\).

## Necessity and construction

The desired functional takes value one on every \(B_j\), since only
\(t=0\) has the target class. Its coefficient at \(K-1\) must vanish
by the lift change. The last identity forces it to select exactly
one of \(K-9,K-3\). Both have popcount \(h-1\). In particular the
bound also holds for any proposed local sum whose terms depend on
at most \(h-2\) address bits each.

Conversely, choose coefficients at \(8j-1\) in descending order,
starting at \(j=L-1\). Set each one to give value one on \(B_j\).
Triangularity preserves all earlier decisions. Add the moment at
index one if an odd number of these coefficients were selected.
This cancels the effect of \(Y/(1+Y)\), so the sign change is free.
Finally add moment zero to give one on \(S_1=1/(1+Y)\).
The added moments leave every \(B_j\) unchanged. Inverting the
subset sums gives zero on every other t since each positive j has
an even number of submasks. All indices stay at or below \(K-9\)
and their popcounts at or below \(h-1\).

## Experiment

The replay builds the formal columns by literal modular addressing.
It changes variables using binary subset sums and independently checks
the answer with the cyclic inverse from the prefix calculation. All
4,092 comparisons passed across h from 3 through 12, including both
signs and both lifts. It also gave the FLINT decision in 42 tests on
actual folded rows with odd exponents from 5 through 17.

| h | Selected moments | Highest index | Degree | Setup, CPU ms |
|---:|---:|---:|---:|---:|
| 8 | 23 | 247 | 7 | 0.47 |
| 9 | 39 | 503 | 8 | 1.79 |
| 10 | 77 | 1,015 | 9 | 7.67 |
| 11 | 141 | 2,039 | 10 | 34.81 |
| 12 | 271 | 4,087 | 11 | 209.89 |

The entire low-priority replay used 1.33 CPU seconds. The explicit
setup stores \(K/8\) columns of K bits. At \(p=334424399\) that
requires \(2^{167212197}\) bits of dense data. Even a single full
column exceeds the [one-year budget](grid_inspector_mersenne_budget.md).
Retire this table and the low-degree linear approximation as routes
to an exact decision.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_inspector_mersenne_moments.py
~~~
