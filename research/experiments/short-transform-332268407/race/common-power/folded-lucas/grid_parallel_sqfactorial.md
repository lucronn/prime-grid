# A 23-bit count from eleven consecutive gcds

An exact scalar modulo **7,983,360** counts all primes among the
[6,796,368 surviving positions](grid_parallel_sqrotate.md).
A second scalar locates a single prime by its ordinal in the mask.
A signed sum using at most eleven gcds per label and position achieves
this. The remaining problem is to evaluate the sum efficiently. The
direct computation walks a full period of the product of the labels.

The [replay](grid_parallel_sqfactorial.py) checked the count against
FLINT on 191 reduced balanced labels including 12 primes. It evaluated
four complete small product periods and computed the initial contributions
of the actual grid. The width drops from 17 in the earlier
[nested-window construction](grid_parallel_sqscalar.md) to 11 here.
The two constructions have different computational costs per position.

## A signed summand

Let \(N\) be any balanced label and \(t=\omega(N)\) its number of
distinct prime divisors. Every such divisor is 1 modulo 12. The
[proper-power exclusion](grid_parallel_sqselect.md) gives
\(t=1\) exactly at primes. For \(0\le x<N\), set
\[
 d_i=\gcd(x-i,N),\quad 0\le i<11 .
\]
Look for a j from 1 to 11 such that
\[
        d_0>d_1>\cdots>d_{j-1}>1,\qquad \prod_{i<j}d_i=N .
\]
If found, return \(f_N(x)=(-1)^{j-1}(j-1)!\). Otherwise return zero.
The test stops at the first failed inequality or at product N.

The gcds are pairwise coprime because a common prime would divide a
nonzero difference at most ten. If their product is N, each maximal
prime power is assigned entirely to one offset. For any partition of
these t prime powers into j nonempty groups, order the groups by
strictly decreasing product. Assign residue i to every prime power in
group i. The Chinese remainder theorem gives a unique x, and all
accepted x arise this way. Thus exactly \(S(t,j)\) residues contribute
at length j, where S is a Stirling number of the second kind.

For any admissible maximum width K, the full signed sum is
\[
 F_K(t)=\sum_{j=1}^K(-1)^{j-1}(j-1)!\,S(t,j)
       =\begin{cases}
            1 & t=1,\\
            (-1)^{K-1}K!\,S(t-1,K) & t>1 .
         \end{cases}
\]
Substitute \(S(t,j)=jS(t-1,j)+S(t-1,j-1)\). All adjacent terms
cancel except the two ends. An independent finite-difference expression
is \(\sum_{j=1}^K(-1)^{j-1}\binom Kj j^{t-1}\). The replay compared
the integer expressions for \(1\le t\le100\).

Set \(m=11!/5=7,983,360\). Every composite contributes zero modulo m.
Every prime contributes one. This gives an unambiguous count through
the entire current pool using 23 bits.

## A common period

For a selection of labels \(N_i\) put \(P=\prod_i N_i\). Each is a
unit modulo \(m=2^8 3^4\cdot5\cdot7\cdot11\). For integer weights \(a_i\)
compute
\[
 B(a)=\sum_{0\le x<P}\ \sum_i
       (P^{-1}N_i a_i\bmod m)\ f_{N_i}(x\bmod N_i)\pmod m.
\]
Each local period occurs \(P/N_i\) times, canceling the normalization
even when labels have common factors. Consequently
\[
                   B(a)=\sum_{i:N_i\ {\rm prime}}a_i\bmod m.
\]
Weights one give the exact count. If it is one, use 1-based ordinals
as weights to recover the prime location. If it exceeds one, a subset
count permits bisection. The [direct power test](grid_parallel_sqgenerate.md)
remains available for independent proof of any selected candidate.

For the restricted class of linear combinations of window populations
\(j^t\) or partition counts \(S(t,j)\) through width K, width 11 is
minimal for a unit prime signal modulo an integer larger than 6,796,368
with zero composite signals for every \(t=2,\ldots,K+1\).
Even rational weights giving integer outputs satisfy the recurrence
with characteristic polynomial \(\prod_{j=1}^K(X-j)\). Applied at
\(t=1\), this forces the modulus to divide \(K!\). Since \(10!=3,628,800\),
width ten cannot meet those conditions. Different nonlinear tests and
combinations of smaller batches fall outside this argument.

## Actual prefix and controls

For x positive below 11 the first gcd is one. For \(11\le x<N\),
a nonzero contribution requires \(N\mid\binom{x}{11}\), since
\(11!\) is a unit modulo N. Thus \(x^{11}\ge11!\,N\).
All candidate numbers exceed \(10^{100000002}\). Through
\(x=10^{9090909}\) the only nonzero summand occurs at zero, where
each label contributes one before weighting.

| Quantity | Residue modulo m |
|---|---:|
| P | 3,939,841 |
| Inverse of P | 6,428,161 |
| Count prefix after normalization | 1,363,536 |
| Ordinal prefix after normalization | 1,542,312 |

These prefix values depend only on the labels themselves. The remaining
terms determine the prime count. Each label is one modulo \(2^83^4\),
and its residue modulo \(5\cdot7\cdot11\) depends on r and v modulo
15. One computation aggregated the 225 classes. An independent pass
used slope \(116282759/397573379\), whose sum of rounded floors matched
401,504,583,003,561, and reduced \(U=3^r2^v\) modulo 385 before
combining the two residues by CRT. All four words agreed.

Direct enumeration on 746,497 gave one nonzero summand and total one
in 0.092 CPU seconds. The composite 3,779,137 gave two nonzero summands
and total zero in 0.500 seconds. The repeated-factor example
\(13^2\cdot17\) gave two and total zero. The product of four distinct
primes \(13\cdot17\cdot19\cdot23\) gave 15 and total zero. Four
whole-period checks included overlapping labels and both choices of
weights. For the 191 larger controls the program used known
factorizations to compute the partition counts.

## Why a short linear recurrence fails

Reduce the summand modulo two, allowed since m is even. For the count
all normalization weights are odd. Apart from the trivial term \(x=0\),
only the two-block partitions remain. Each local prime-power coordinate
is zero or one. In CRT frequency coordinates the finite Fourier transform
is therefore a nonzero multilinear polynomial, with a distinct monomial
for each surviving residue. After removing the zero-position contribution
the polynomial stays nonzero at every composite with at least two
distinct prime divisors.

Restrict to primitive frequencies of order N in the algebraic closure
of the binary field. Each coordinate for \(p^e\parallel N\) ranges over
\(\varphi(p^e)\) distinct primitive roots. On a Cartesian product of
sets of sizes \(s_i\), a nonzero multilinear polynomial is nonzero in at
least \(\prod_i(s_i-1)\) places. Induct on the variables using a nonzero
coefficient polynomial and at most one zero of a nonzero linear
polynomial. The lower bound on the fraction of occupied frequencies is
therefore
\[
 \prod_{p^e\parallel N}\frac{\varphi(p^e)-1}{p^e}
 \ \ge\ 1-2\sum_{p\mid N}\frac1p\ >\ 0.9215.
\]

The last inequality uses fewer than 12,746,814 distinct prime factors
since each exceeds 70 million and \(N<2^{332192826}\). The replay sums
upward-rounded reciprocals for all 6,017,308 prime pixels congruent to
one modulo twelve between 70 million and 536,838,145. It charges each
remaining slot the reciprocal of the last pixel rounded upward. This
maximizes the bound even when actual factors skip some smaller primes.

Distinct labels cannot divide one another. Their ratio is below 256
and any nontrivial quotient would have a prime factor above 70 million.
Thus each primitive frequency belongs to just one label in the common
period, and its repetition factor is odd. The full count summand has
binary cyclic rank greater than \(0.9215\sum_i N_i\). After removing
all trivial terms the analogous bound holds over composite labels.
The replay checked the local rank bound by polynomial gcds on four
small examples. This excludes short ordinary binary recurrences for
these summands. Direct evaluation of the single sum remains open.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_sqfactorial.py
~~~
