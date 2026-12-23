# Removing known Mersenne primes from a larger Mersenne number

The [saved GIMPS list](../../ll-prefix/primes.html.gz) gives **812 distinct residual candidates** with more than 100 million digits, over all composite parent exponents. Only 51 have at most 200 million digits. The smallest is
\[
 C=\frac{2^{356932187}-1}{(2^{17}-1)(2^{20996011}-1)},
 \qquad 101,126,861\text{ digits}.
\]
These are candidate formulas. Every one passes a base-two strong probable-prime test automatically. Their primality remains unresolved by this calculation. [Replay](grid_knownresidual.py) · [GIMPS prime list](https://www.mersenne.org/primes/)

For a candidate C I also checked every listed prime against both \(C-1\) and \(C+1\). Even including every multiplicity and the whole power of two, this known part is less than \(C^{0.00006}\) on each side of every candidate. In particular the listed primes alone cannot meet the usual square-root Pocklington bound.

## Why the list is finite

Write \(M_n=2^n-1\). Only removal of primes \(M_r\) from the list of 52 is considered here, for composite n. The [earlier archive study](grid_reuse_inventory.md) considers parents at prime exponents and other divisors. If any known prime is left in the quotient, the quotient cannot be a new prime. Therefore take out all copies and call the residue \(R_n\). A listed prime divides \(M_n\) exactly when \(r\mid n\), because the order of two is r. Its multiplicity is \(1+\nu_{M_r}(n/r)\) by lifting the exponent.

There is an elementary way to rule out all n having at least three prime factors counted with multiplicity. Such n have a proper divisor \(d=pq\ne6\) for primes \(p\le q\). Take a repeated prime twice when possible, and otherwise choose two of the odd primes. At this d, \(R_d>1\). To check this, even if both \(M_p,M_q\) are listed the product removed for \(p<q\) is at most \(M_p M_q\), with one additional \(M_p\) possible only at \(q=M_p\). For \(p\ge3,\ q\ge5\), \(2p+q<pq\), so this product is smaller than \(M_d\). For \(p=2,\ q\ge5\) the quotient is at least \((2^q+1)/3\). For \(p=q\) at most \(M_p\) comes out.

For \(n\ge64\) with at least three prime factors counted with multiplicity,
\[
 \sum_{r\mid n,\ r\ \mathrm{prime}}r\ \le\ n/3+2 .
\]
A prime power satisfies this directly. With two distinct primes \(r<s\), \(n\ge r^2s\), giving the inequality immediately for \(r=2\) or \(r\ge3\). With three distinct primes, the ratio of their sum to their product is maximized at \(2,3,5\) and equals \(1/3\). Adding more primes only decreases that ratio. The product of the extra copies removed by lifting divides n. Consequently
\[
 \log_2 R_n>n-1-(n/3+2)-\log_2 n>n/2 .
\]
But \(R_d\mid R_n\) and \(1<R_d<2^d\le2^{n/2}\). This rules out a residual prime. Smaller n are irrelevant to the digit cutoff.

For \(n=pq\) itself, omitting either constituent exponent from the list leaves the corresponding \(M_p\) or \(M_q\) in the residual, coprime to all the removed primes. It is a proper divisor by the same size comparison. Thus only the 1,378 unordered pairs of the 52 listed exponents, allowing repetition, need to be considered. The extra copies occur only at
\((2,3),(3,7),(5,31),(7,127)\), all below the cutoff. The 812 qualifying formulas are therefore
\[
 C=\begin{cases}
 M_{pq}/(M_p M_q)& p<q,\\
 M_{p^2}/M_p& p=q.
 \end{cases}
\]
Twenty-nine use a square exponent. Interval arithmetic evaluates the digit counts using
\(\log_2 M_n=n+\log_2(1-2^{-n})\).

| p | q | Parent exponent | Residual digits |
|---:|---:|---:|---:|
| 17 | 20,996,011 | 356,932,187 | 101,126,861 |
| 7 | 57,885,161 | 405,196,127 | 104,551,017 |
| 3,217 | 110,503 | 355,488,151 | 106,978,364 |
| 13 | 30,402,457 | 395,231,941 | 109,824,615 |
| 4,253 | 86,243 | 366,791,479 | 110,387,996 |

## Automatic base-two passes and the known part of each neighbor

At any prime divisor of C the order of two divides pq. All primes of order p or q have already been removed, so the order is pq. In particular different parent exponents give coprime residuals. Every qualifying pq is odd. Thus every prime divisor is one modulo \(2pq\), and so is C. The odd part of \(C-1\) is a multiple of pq, and two raised to that odd part is already one modulo C. This is the first pass condition of the strong test. The guaranteed lower bound \(2pq+1\) on a divisor falls far short of \(\sqrt C\) in all 812 cases.

For \(r\notin\{p,q\}\), comparing C with \(\pm1\bmod M_r\) amounts to comparing \(M_{pq}\) with the signed denominator. Expand both as signed sums of powers of two and move negative terms across the equality. Reduce the exponents modulo r and merge duplicate powers by carrying cyclically. The all-ones set and empty set both represent zero. For \(r=p\), first cancel \(M_p\). The resulting geometric sum is q modulo \(M_p\), leaving \(M_q\) in the denominator only when \(p\ne q\). Exchange p and q for the remaining case.

The largest r giving any match is 107. At each match the replay substitutes the original numerator and denominator modulo successive powers of the matching prime, then subtracts the denominator valuation. The two-adic valuations of \(C-1,C+1\) are \(1,p\) when \(p<q\), by expanding \(M_{pq}\mp M_pM_q\). They are \(p,1\) when \(p=q\) by the geometric sum. Using \(\log_2 M_r<r\), the largest upper fractions of \(\log_2 C\) supplied by this method are 0.000050408 for the minus side and 0.000046086 for the plus side.

## Estimated payoff and checks

As a sensitivity calculation, assign each residual of binary logarithm L the rough-number rate \(e^\gamma b/L\) for screening through \(2^b\). This is a heuristic for a fixed cyclotomic family. The sum of the rates bounds the chance of any hit within that model even without independence.

| Assumed screening | Sum of rates as a percentage |
|---|---:|
| Order alone, \(b=\log_2(2pq)\) | 0.001147% |
| Grant all 128-bit checks free | 0.004784% |
| Grant all 2,048-bit checks free | 0.07655% |

A common b would have to exceed 1,337,720 for the sum to reach one half. The generated candidates received only the order and neighbor checks at full scale.

The offline replay verifies the archived list digest and tests all 1,696 composite exponents through 2,000 by direct division and FLINT primality checks. Eighteen residuals were prime, including 337 from \(n=21\) after removing two copies of 7 and one of 127. In the odd pair family, 43 composite residuals passed the strong base-two test. Direct small integer calculations also agreed on the neighbor divisibility and multiplicities.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_knownresidual.py
~~~
