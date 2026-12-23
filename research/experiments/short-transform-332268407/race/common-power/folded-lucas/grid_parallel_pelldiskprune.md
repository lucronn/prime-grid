# Checking the grid signal and computing the marks directly

On 1,228,800 new pairs the shift of 2,310 produced **8,607 overlaps
against 8,612.90 expected** after matching. The direct calculation below
reproduced the [matrix outputs](grid_parallel_pelldiskendpoint.md)
at every shared position and ran faster on the reduced controls.
The ordinary progression sieve beat both implementations.

At the actual prize parameters, 83,048,212 of 166,096,418 possible
scales can be discarded exactly. Their combined series lengths account
for less than \(2^{-166096410}\) of the total in this implementation.
Scale zero alone needs a coefficient index exceeding \(2^{332192831}\).
The cost of evaluating that coefficient economically remains open.

[Calculation and benchmark](grid_parallel_pelldiskprune.py) ·
[Normalized series](grid_parallel_pelldisklog.md) ·
[Paired matrix row](grid_parallel_pelldiskrow.md) ·
[Lambert coefficient bounds](grid_parallel_pelldisklambdaR.md)

## What the diagonal predicts

The [installed viewer](<../../../../../../Explore Prime Grid.html>)
scanned 9,818,625 placements from falling diagonal 31,881 and returned a
band of width 150 shifted by 2,310. Independent counts were 30,702 above
the center, six crossing the fold and 29,471 below. The same-side total
60,173 exceeded the matched expectation 60,143.25 by 0.33 reference
standard deviations. The [residue model](grid_census_diagonal.md#why-the-scanner-favors-2310)
selects 2,310 from the spacing and visible length alone. It is a multiple
of every prime through 11.

I froze the band and shift, extended the viewer formula to progression
indices 4,640,769 through 4,644,864 and used the existing
[holdout routine](grid_census_diagonal.py). It matched on diagonal,
sign and 256-index block, using the observed prime counts on each side.
The progression sieve and direct FLINT checks agreed at every endpoint.

| Pairs included | Pairs | Prime sources | Prime destinations | Both prime | Matched mean | Reference SD |
|---|---:|---:|---:|---:|---:|---:|
| All | 1,228,800 | 47,352 | 47,603 | 8,607 | 3,668.17 | 55.83 |
| Both clear divisors through 719 | 41,583 | 18,910 | 18,929 | 8,607 | 8,612.90 | 49.12 |

The observed-to-expected ratio fell from 2.3464 to 0.9993. The screened
difference was −0.12 reference standard deviations. This gives no
evidence for ranking candidates by the offset after screening.

## One product at each scale

Use the [odd-square formula](grid_parallel_pelldisklog.md#compressing-the-marks)
over the binary field. Set \(P=B/8,\ d=(K-1)/8\),
\(N_l=K+Bl,\ \psi(z)=\sum_{n\ge0}z^{n(n+1)/2}\) and
\(\Delta=z\psi^8\). For each \(j\ge0\) write \(e=4^j,\ F=8e\).
Define \(p_{j,l}\) to be the parity of the number of representations
\[
 N_l=a^2+F b^2,\qquad a,b>0\text{ odd}.
\]
At \(l=1+15t\), the XOR over j is the required raw mark. The parity
identity for these nonsquare labels follows by writing the second
coordinate in \(x^2+2y^2\) as \(2^{j+1}b\). It includes every prime
and can also mark composites having a square divisor.

In the inverse coordinate \(\Psi(\Delta(z))=\psi(z)\), set
\[
 Y_{j,l}=[u^{d+Pl-e}]\Psi(u)^K,
\]
taking negative indices to give zero. Since \(z\Delta'/\Delta=1\),
coefficient substitution gives
\[
 Y_{j,l}=[z^{d+Pl-e}]\psi^{1+F-8Pl}
        =\sum_{k=0}^l p_{j,k}\,[z^{l-k}]\psi^{-8l}.
\]
Here \([z^{d+Pk-e}]\psi^{1+F}=p_{j,k}\) by the triangular-number
identity and Frobenius. The inverse relation is
\(\sum_l p_{j,l}z^l=\sum_l Y_{j,l}\Delta(z)^l\).
Ruling out a scale for **all** \(0\le l<2^{30}\) thus eliminates
its contributions even before the final substitution.

The timed code evaluates the product directly. Put
\(S=\min(P,F)\) and \(d-e=Su+r,\ 0\le r<S\). With
\(\Lambda_{S,r}\) retaining coefficients at \(r+Si\) and
renumbering them to i, the answer is
\[
 p_{j,l}=[z^{u+(P/S)l}]\big(\Lambda_{S,r}\psi(z)\big)\psi(z^{F/S}).
\]
For the first factor enumerate the two positive progressions of odd a
satisfying \(a^2=1+8r\bmod 8S\), with step \(4S\). The second
factor uses shifts by \((F/S)(b^2-1)/8\). One packed product supplies
all requested indices at this scale.

For a separate check the code computes the inverse coefficients
\([u^i]\Psi^K\) by binary recursion. For
\(H_A(G)_i=[z^i]G\psi^{A-8i}\), the child at \(i=2k+c\) uses
\(\Lambda_{2,c}(G\psi^{A\bmod2})\) and exponent
\(\lfloor A/2\rfloor-4c\). Starting at \(G=1,\ A=K\) gives the
claimed coefficients. On 788 small labels, all 5,002 scale bits agreed
among this inverse calculation followed by substitution, the direct
product and enumeration of \(N_l=a^2+8c^2\) grouped by the power of
two dividing c.

## Full-size cutoff

Take the [fixed grid](grid_parallel_pelldisk.py) with
\(m=332192808,\ q=330095656,\ B=2^m,\ K=1+2^qZ\), Z odd with
\(0<Z<2^{m-q}\). For \(0\le l<2^{30}\) we have
\(v_2(N_l-1)=q\) and \(N_l<2^{2R}\) with \(R=166096419\).
The size bound gives \(0\le j\le R-2\).

Suppose \(j\ge83048206\) and write \(s=2j+3\), so \(F=2^s\).
Allow a signed a chosen to be 1 modulo 4. Then
\(a^2\equiv1\bmod 2^{\min(s,q)}\) forces
\(a\equiv1\bmod 2^{\min(s,q)-1}\). If \(s>R\), the bound
\(|a|<2^R\) forces \(a=1\), impossible since s is odd and q even.
There remain only \(s=166096415,166096417,166096419\).
Writing \(a=1+2^{s-1}v\) gives \(-32\le v\le31\) and
\[
 b^2+v+2^{s-2}v^2=(Z+2^{m-q}l)2^{q-s}.
\]
Thus \(b<2^{83048212}\) and \(b^2\equiv-v\bmod 2^n\) for
\(n=83048244\), less than both \(s-2\) and \(q-s\).
Since b is odd, \(v\equiv-1\bmod8\).

For \(v=-25,-9,-1\), the bound forces \(b=\sqrt{-v}\). This
gives \(v_2(N_l-1)=2s-2>q\). For the other five possibilities the
replay lifts an inverse square root of \(-v\) by Newton iteration,
multiplies by \(-v\), reduces modulo \(2^{n-1}\) and takes the smaller
of the two signs. It verifies each result by squaring modulo \(2^n\).
For any two odd roots the product of their sum and difference is a
multiple of \(2^n\), and one factor has valuation exactly one.
Every positive root is at least the smaller sign representative.

| v | Bits in least root | SHA-256 prefix, unsigned little-endian |
|---:|---:|---|
| −17 | 83,048,238 | 9a40026ce610d01c |
| 7 | 83,048,240 | 52d9986541a02461 |
| 15 | 83,048,241 | 25a7a7002248bfb6 |
| 23 | 83,048,241 | 0df2132753c30584 |
| 31 | 83,048,242 | 4187de677eb74434 |

Every least root exceeds the bound on b. This leaves 83,048,206
possible scales. The calculation used the actual Z and five root
checks shared by all 1,073,741,824 values of l.

## How much work the cutoff saves

For \(l_* = 1+15(71582789-1)=1073741821\), set \(D=d+Pl_*\).
The prefix length at scale j is
\(W_j=\max(0,1+\lfloor(D-4^j)/S\rfloor)\). For \(F\le P\),
\(W_j\le2^{2R-6-2j}\). There are 16 remaining scales with
\(F>P\), each needing at most \(2^{30}\) terms. Consequently
\[
 \sum_{j\ge83048206} W_j
 \le (4/3)2^{166096420}+2^{34}<2^{166096421},\qquad
 W_0>2^{332192831}.
\]
The discarded share of the total prefix lengths is below
\(2^{-166096410}\). This compares lengths for this representation.
Other algorithms may access only selected coefficients.

## Measured controls

Times are median CPU milliseconds over three runs on a low-priority
thread. Each line uses the same labels \(K+B(1+15t)\) for all methods.
The [endpoint benchmark](grid_parallel_pelldiskendpoint.py) keeps its
internal linear-solve residual check and uses the fastest measured block
from \(8,16,\ldots,B\). Independent circle counts and FLINT primality
checks are outside the timings. The direct and matrix columns compute
raw marks. The progression sieve also computes square-divisor flags.

| B | K | Labels | Marks | Primes | Best matrix ms | Direct ms | Sieve ms |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 16 | 1 | 128 | 62 | 56 | 1.270 | 0.150 | 0.029 |
| 256 | 1 | 64 | 24 | 22 | 17.720 | 0.115 | 0.075 |
| 256 | 241 | 64 | 24 | 23 | 17.786 | 0.119 | 0.067 |
| 4,096 | 3,841 | 64 | 21 | 19 | — | 0.819 | 0.234 |
| 65,536 | 61,441 | 64 | 12 | 10 | — | 40.328 | 0.880 |

The endpoint replay has a precision limit of 8,192 and supports the
first three rows. The direct marks matched all 256 shared positions
and all 384 independent circle comparisons. The rows contain 143 marks
including all 130 prime occurrences. After deduplication, 133 of 363
integers were marked, including all 120 primes and 13 composites.
Removing marks with square divisors reproduced every FLINT primality result. Omitting
scale zero lost 10 of 19 primes on the fourth row, starting at 7,937,
and 4 of 10 on the fifth, starting at 3,076,097.

The [conditional selection bound](grid_parallel_pelldiskfull.md)
requires exact marks, assumptions on the first four prime-count moments
and a large-square allowance. The [direct Mersenne projection](grid_census.md)
remains about 165,479 T4-years for a modeled 50% chance.
Neither benchmark establishes a prize-scale discovery speedup.

## Replay

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskprune.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u - <<'PY'
from grid_census_diagonal import holdout, predict_shift, recount, scan
source = 31880
assert predict_shift(source) == 2310
best = scan("down", source, max_span=150)
assert best == {"span": 150, "count": 60179, "from": source, "to": 34190}
assert recount(source, 2310) == 60179
_, screened = holdout(source, 4_640_769, 4_644_864, check_direct=True)
assert screened.hits == 8607 and round(screened.expected, 6) == 8612.904671
PY
~~~
