# One binary word scan for many Mersenne widths

One pass over 4,194,304 words recovered the six prime labels and two
composites in a batch of eight. It took 315 ms on one CPU thread.
Lucas–Lehmer took 8.22 µs per batch. Reusing identical words can save
less than a quarter of visits even with free processing at every other
width. A compressed version using exact binary matrix products needs
**at least \(2^{73}\) coordinates** on any archived batch containing
a composite with a nonzero tag. Outputting independent answers adds
their width requirements at a common digit cut.
[Replay](grid_census_sharedwidths.py) · [Census](grid_census.md) ·
[Earlier single-label rank argument](unit_rank.md)

## A shared parity

Let P be the largest in a set of distinct odd prime exponents. On
the same \(P-1\) bits, with \(M_p=2^p-1\), define
\[
 A_p(x)=[x<2^{p-1}]\,[\gcd(x,M_p)>1],\qquad
 F(x)=\bigoplus_p w_p A_p(x)
\]
for arbitrary binary vector tags \(w_p\). Include zero. In the low
half, every pair of units \(x,M_p-x\) contributes exactly one unit.
Since the half has even size, the XOR of the flags is
\(\varphi(M_p)/2\bmod2\). A prime label gives one since
\(M_p\equiv3\bmod4\). A composite gives zero since it has at least
two distinct prime divisors. An even power fails modulo eight, while
an odd power \(a^e\) with \(e>1\) would give an odd divisor
\((a^e+1)/(a+1)>1\) of \(2^p\). Thus
\[
  \bigoplus_{0\le x<2^{P-1}}F(x)
           =\bigoplus_{p:\ M_p\ {\rm prime}}w_p .
\]
One-hot tags give the full hit set. A parity bit can cancel at two
hits. The reduced batch itself has six hits and parity zero.

In each range between successive cutoffs, one gcd with the product
of active labels tests whether any flag is set. Only a positive word
needs individual checks. Even if those checks and the bigger gcd were
free, the ratio of separate visits to shared visits satisfies
\[
   \sum_p 2^{p-P}\ <\ 1+1/4+1/16+\cdots=4/3.
\]
With gap g from the top to the second exponent, the excess above one
is below \(2^{1-g}\). For the whole archive \(g=164\), so this excess
is below \(2^{-163}\).

## Lower bound for a compressed pass

Suppose a high-bit-first product of binary matrices gives \(F(x)\)
for each word. Matrices may depend on the position and the batch.
The final vector can use any linear output map. Summing the paired
digit matrices at each step would give the answer without visiting
each word. At a cut before the last \(\log_2 H\) bits, the matrix
with rows i and columns \((j,\ell)\) containing \(F(iH+j)_\ell\),
\(0\le j<H\), factors through the state coordinates at that cut.

Assume every prime divisor of a composite label exceeds \(2^B\),
with \(B\ge3\), and set \(H=2^{B-3}\). Let R be the binary rank of
the tags on composite labels. Then the width is at least **\(HR\)**.
For just one output bit the same bound applies in reverse digit order
by transposing the cut.

First consider one composite label p. Its rows in
\([2^{p-3},2^{p-1})\) give a full rank H submatrix of the nonunit
flags. This interval is aligned to H since \(M_p>2^{2B}\).
Write \(q<r\) for the two largest distinct prime divisors and D
for the product of the remaining distinct primes, or one. Starting
at the first row i in the interval satisfying \(iH=1\bmod D\),
take \(q+r\) rows with step D. They fit, since
\[
     HD(q+r)<Dqr/4\le M_p/4<3\cdot2^{p-3}.
\]
The initial displacement is at most \(D-1\) rows. Every suffix
avoids the primes in D because \(1\le 1+j\le H\).

Suppose some nonempty subset S of suffix columns sums to zero. For
each selected row, either of q and r can hit at most one suffix.
Consequently the event that q hits S must agree with the event that
r hits S. As functions of the row counter these events have periods
q and r. Comparing counters t and \(t+r\) for \(0\le t<q\) makes
the first event invariant under adding r modulo q. It would be
constant, yet occurs \(|S|\) times per period since \(DH\) is a
unit at q. This contradiction proves full rank.

Next choose pivot tags greedily in descending order of composite
exponents, retaining each tag independent of its predecessors.
For each pivot p choose a linear functional taking its tag to one and
all larger composite tags to zero. Form H projected columns, one for
each suffix, using this functional. On the rows just constructed for p,
all smaller labels vanish by the cutoff, and every prime label vanishes
away from zero. The projection therefore isolates \(A_p\). On rows for
any larger pivot it is identically zero. The projected columns form a
block triangular matrix with H independent columns per diagonal block.
This proves the bound for simultaneous vector outputs.

## Implications for the archive

Reconstructing all 2,329,806 records gave trial depths 76 through 88.
Assume those trial screens are complete. The last column prices one
explicit state transfer with one bit per coordinate at 320 GB/s and
365 days per year. It excludes all other work.

| Output | Assumption | Minimum width | Transfer years |
|---|---|---:|---:|
| One parity bit | At least one composite | \(2^{73}\) | 116.99 |
| Distinct nonzero tags | At most one prime | \(22\cdot2^{73}\) | 2,573.75 |
| One bit per exponent | At most one prime | \(2329805\cdot2^{73}\) | 272,560,354 |

The address bound uses \(2^R-1\) as the maximum number of distinct
nonzero tags in a space of rank R. These are conditional costs for
explicit per-word linear scans. A direct formula for the final XOR,
implicit representations of state, and nonlinear digit transfers
require separate analysis.

## Reduced checks

For \(p=3,5,7,11,13,17,19,23\), direct counts were
1, 1, 1, 56, 1, 1, 1 and 89,264. The shared pass needed 12,944 extra
checks on top of its 4,194,304 word visits. Separate lists visited
4,527,188 words in 288 ms. FLINT and Lucas–Lehmer agreed on every
position. The Lucas–Lehmer time averages 1,000 batches.

At \(H=1,2,4,8,16,32,64\), binary elimination gave the following ranks.
Both composite labels pass the direct unit checks through 16, giving
the stated theorem at \(H=2\). Larger widths here are empirical.

| Tags | R | Observed ranks |
|---|---:|---|
| Constant one | 1 | 1, 2, 4, 8, 16, 32, 64 |
| Addresses 1 through 8 | 2 | 2, 4, 8, 16, 32, 58, 75 |
| One-hot addresses | 2 | 3, 5, 9, 17, 33, 58, 75 |

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_census_sharedwidths.py
~~~
