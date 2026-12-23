# Locating a disk candidate with at most 24 parity answers

The [disk grid](grid_parallel_pelldisk.md) has 8,334,407 trial survivors.
A random half followed by a binary search can identify a prime with a
conditional probability of at least **52.44%** under the 5% moment
assumptions below. This requires the exact parity of a sum for any
requested subset. Computing even one such sum affordably at prize size
remains open. A selected number still needs an [independent proof](grid_parallel_pelldiskproof.md).

The [replay](grid_parallel_pelldiskmask.py) tested the selection rule on
65,812 binary patterns and checked 8,430 exact answers on reduced disks.
The probability estimate uses the [prime-count model](grid_parallel_pelldiskodds.md#sensitivity-to-the-count-model).
It excludes the time to compute the answers and produce a certificate.

## One masked binary coefficient

Use \(m=332192808,\ k=m-4,\ U=2^k,\ V=2^{27}U\).
For the [rectangular cover](grid_parallel_pelldisk.md#geometry-and-the-shifted-constant)
take the binary product
\[
 F(Z)=\sum_i
 \left(\sum_{0<x<h_iL} Z^{(x^2-1)/240}\right)
 \left(\sum_{iL\le y<(i+1)L} Z^{(y^2-16)/240}\right)
 \pmod{Z^V-1}.
\]
Both factors use only integral exponents. Given a mask of indices
\(S\), read
\[
 [Z^c]\ F(Z)\sum_{t\in S}Z^{-Ut},
 \qquad c=(K+2^m-17)/240.
\]
Each pair counted has norm \(K+(1+15t')2^m\) for
\(t'=t\bmod 2^{27}\). Positivity forces \(t'\ge0\), and the verified
overhang exclusions force \(t'<71582789<2^{27}\). Hence \(t'=t\).
This is the parity of the marks in S. The fixed product can be shared
across all masks. Its full modulus has \(2^{332192831}\) slots.
The bit budget measures output and says nothing about the time needed
to evaluate that coefficient.

## A random half and a fresh order

Pad the [trial survivors](grid_parallel_pelldisk.py) C with 54,201
dummy zeros to make \(B=2^{23}\) leaves. Omit dummies in every sum.

1. Ask the parity of a uniformly random half. If odd, start the search in that half.
2. If even, independently shuffle **all** B leaves and start the search at the root.
3. At each split ask the left child's parity. Go left if odd and right otherwise.
   At the final leaf attempt the proof if the index is real.

The two paths use 23 or 24 answers respectively. Once the active group
has odd parity, the search always retains an odd group. This guarantees
a mark when the total count is odd and allows recovery even when the
first answer and the total are both even.

## Exact probability of missing all marks

Fix the marked positions. Write n for their count and \(e_B(n)\) for
the probability that the first answer is even. For odd n this is \(1/2\).
For \(n=2j\) the coefficient of \(z^n\) in
\((1-z)^{B/2}(1+z)^{B/2}\) gives the even-minus-odd count, so
\[
 e_B(2j)=\frac12\left(1+(-1)^j\binom{B/2}j/\binom B{2j}\right).
\]

In the independently shuffled tree an unsuccessful search must have
gone right at every split. The rightmost leaf is then unmarked.
For even n, adding a mark at that leaf preserves all queried parities.
Removing it reverses this construction for every odd set of size \(n+1\)
that ends at the rightmost leaf. At odd counts the algorithm always
chooses the unique odd child. Swapping children anywhere in the tree
preserves this rule, and such swaps act transitively on leaves.
Exactly \(1/B\) of the odd sets therefore end at that specific leaf.
Dividing by \(\binom Bn\) gives the failure probability on the fresh tree.

Combining the two independent draws, the overall failure probability
is zero for odd n and for even n equals
\[
 e_B(n)\frac{\binom B{n+1}}{B\binom Bn}
 =e_B(n)\frac{B-n}{B(n+1)} .
\]
For \(n=0\) this is one, and for \(n=B\) it is zero. At interior even
counts the absolute bias \( |2e_B(n)-1|\) is at most \(1/(B-1)\).
The ratio of successive bias magnitudes is
\((2j+1)/(B-2j-1)\), so the maximum is at the two endpoints.
Thus at positive even n the miss probability is at most \(1/(2(n+1))\).
For example, with exactly two prime marks and no composite marks,
success is at least \(5/6\).

## A conditional lower estimate

Let X be the number of prime labels in C. Assume
\(\mu=E X\) lies in \([0.91678477,1.50019326]\), and
\(E[(X)_k]\) differs from \(\mu^k\) by at most
\(\epsilon\mu^k\) for \(2\le k\le d\), where \((X)_k\) denotes a
falling factorial. Also assume each label in C has probability at most
\(1/(p(p-1))\) of divisibility by \(p^2\) for each prime \(p>T=71582789\).
The [square allowance](grid_parallel_pelldiskodds.md#large-squares-and-the-resulting-estimate)
restricted to C is 0.008192877 rounded up. Outside this event every
raw mark in C is prime, since any composite mark has a nontrivial
square divisor. The calculation uses ideal prime parities first, then
subtracts the allowance without conditioning the distribution of X.

The success bound for n ideal marks can be written
\[
 1-\tfrac12[n=0]-\tfrac14\int_{-1}^1 t^n\,dt.
\]
For even \(d=6,8\), a polynomial lower bound is
\[
 P_d(n)=\sum_{k=1}^d(-1)^{k+1}
 \left(\tfrac12+\frac{2^{k-1}}{k+1}\right)\binom nk.
\]
Indeed, replace \((1-x)^n\) by
\(S_d(n,x)=\sum_{k=0}^d(-x)^k\binom nk\) at \(x=1\) and under
the integral with \(x=1-t\). For \(n\le d\) the expressions agree.
For \(n>d\) Taylor's remainder gives \(S_d(n,x)\ge(1-x)^n\)
on \([0,1]\). On \([1,2]\), expansion about one gives
\[
 S_d(n,x)=\sum_{j=0}^d \binom nj\binom{n-j-1}{d-j}(x-1)^j
 \ge 1\ge(1-x)^n.
\]
This follows by summing the alternating partial binomial coefficients
at each power of \(x-1\).

For \(E P_d(X)\), take the lower allowed moment in each positive
term and the upper in each negative term, keeping the exact mean.
The replay uses exact fractions and the smallest Bernstein coefficient
on the stated mean interval. Both degrees use the degree-eight basis.
The following percentages round down after the square allowance.

| Moment tolerance | Through order 6 | Through order 8 |
|---:|---:|---:|
| 5% | 52.37368% | 52.44176% |
| 6% | 51.60766% | 51.67464% |
| 7% | 49.86026% | 50.90753% |
| 8% | 46.97933% | 48.62105% |

These assumptions remain unverified at prize size. They concern
uncertainty about the fixed integers in this particular grid.

## Controls

The replay checked every marked subset at sizes 2, 4, 8 and 16
and counted the balanced first answers separately. All 65,812 subsets
agreed with the failure count for the fresh order.

For a direct coefficient test it used \(m=12,\ H=1024,\ D=128\),
with K running over \(1\bmod240\) below \(2^{12}\). The extra position
at \(h=1036\) had a verified inert prime divisor of exponent one
through 256 on six grids. These gave 414 distinct labels, including
113 primes. Each grid reused the same binary product of length
\(2^{15}\). All individual coefficients agreed with direct counts of
positive representations. Screening through 256 makes every surviving
mark a prime in these controls since \(256^3\) exceeds all labels.

On six grids with 256 random selections each, all 8,430 masked
answers agreed with the parity of the FLINT prime set. The search
returned a prime in 1,529 of 1,536 trials. These high-density examples
test the search procedure. They cannot estimate prize-size odds.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskmask.py
~~~
