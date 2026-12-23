# When shifted prime patterns predict divisibility

Among **230,136** small candidates screened through 257, selecting the
top tenth by shared divisibility patterns found **1,376 primes**
against **1,168.21** for uniform sampling. Screening through the same
4,096 limit as the pattern calculation first, then ranking the remaining
candidates, gave **1,176 primes against 1,168.22**, a difference of
0.25 reference standard deviations.

For the [generalized Fermat quartets](../../quartets/through44-summary.json)
a bound on the same 64 auxiliary polynomials gives at most **1.000127×**
additional local survival after the recorded 44-bit screen. Even granting
that full gain in the heuristic below leaves **2,939,240** independent
tests for 50%. The [replay](grid_parallel_sqdensity.py) took 6.78 CPU
seconds on one low-priority local thread.

## A pattern that works on small inputs

Take \(x=2^s k\), \(s=17,19,20\), odd \(1\le k<2^s\) coprime to three.
The 567,979 values of \(T(x)=x^8+1\) are distinct since \(v_2(x)=s\).
They are Proth numbers with \(k^8<2^{8s}\), and are five modulo twelve.
Thus \(3^{(T-1)/2}=-1\bmod T\) is equivalent to primality by Proth's
theorem and quadratic reciprocity. Every prime divisor is one modulo 16.
Direct gcds checked the sieve, and the exact decisions on survivors
agreed with FLINT's probable-prime test.

Use 64 neighbors \(G_h(X)=(X+h)^4+1\), with nonzero even
\(-64\le h\le64\). After screening T through 257, form a 64-bit
pattern for each prime \(257<q\le4096,\ q=1\bmod16\). Bit h records
whether q divides \(G_h(x)\). For each pattern at q, enumerate all
base residues giving it and record the fraction avoiding \(q\mid T\).
The score is the product of these fractions over q. The root sets
had 102 overlap incidences counting each shift separately.
Computing this table already requires knowing the forbidden target
residues at q, so one can also screen the targets directly.

For each s split the k range at \(2^{s-1}\). Keep the highest scoring
tenth rounded down in each half with seeded random tiebreaks. The
probability model takes the residues as independent and uniform at
the different q. It forecasts survival by the score and prime density
among survivors by
\[
                \frac{\prod_{p\le4096}p/(p-1)}{8\log x}.
\]
Here p ranges over all primes. This omits the uncomputed local
correction beyond 4,096 and uses \(8\log x\) for \(\log T\).
The uniform column uses the actual success rate within each half.

| Measurement | Eligible | Picks | Uniform hits | Model hits | Actual hits |
|---|---:|---:|---:|---:|---:|
| Survive through 4,096 | 230,136 | 23,010 | 15,934.91 | 18,480.58 | 18,478 |
| Prime after the 257 screen | 230,136 | 23,010 | 1,168.21 | 1,325.53 | 1,376 |
| Prime after the 4,096 screen | 159,374 | 15,935 | 1,168.22 | 1,142.98 | 1,176 |

There were 11,684 proven primes in the whole sample. The counts in
the final row by s were 111, 383 and 682 against uniform means 98.83,
363.33 and 706.06. The last, largest sample was added after seeing the
positive residuals on the first two. Independent uniform samples without
replacement in the six groups give reference SD 31.21 in total. At an
equal number of picks, drawing uniformly from the directly screened
pool has a higher observed prime rate than the earlier top tenth
(7.33% versus 5.98%).

## A bound for general polynomial observations

Let \(T=X^D+1\), D a power of two, and \(B>D\). Model the unknown
residues \(x_q\) for any finite list of primes \(q>B\) as independent
and uniform in the respective fields. Observe divisibility flags
\(q\mid G_i(x_q)\) for integer polynomials \(G_i\) coprime to T over
the rationals. Each query may depend on earlier answers and independent
coins. Freeze the coins and fix a complete transcript. For each
distinct polynomial used, suppose
\[
 \log_2\|G_i\|_1\le H_i,\qquad
 \sum_{q\text{ reporting a hit on }G_i} \log_2 q\le V_i .
\]
The norm sums absolute coefficients. For an observed transcript of
an actual x with \(G_i(x)\ne0\), taking \(V_i\ge\log_2|G_i(x)|\)
suffices. The ratio of conditional to prior probability of escaping
all the tested target divisors is at most
\[
       \exp\left(\frac{D\sum_i(H_i+V_i)}
                        {(B-D)\log_2 B}\right).
\]

Indeed the fixed answers restrict the possible residues separately,
preserving independence. At q suppose the target has \(r\le D\) roots.
A positive answer permits at most the gain \(q/(q-r)\), of log at
most \(D/(B-D)\). There are at most \(\sum_i V_i/\log_2 B\)
such primes. When every answer at q is negative, let c count
target roots removed by the union of queried helper roots. The
remaining support has size at most q and includes \(r-c\) forbidden
roots. Thus the survival ratio is at most
\(1+c/(q-r)\), of log at most \(c/(B-D)\).

For one helper G the number of common roots modulo q is bounded
by \(v_q(\operatorname{Res}(T,G))\). Multiplication by G on
\(\mathbf Z[X]/T\) has this resultant as determinant up to sign.
Its nullity modulo q is at least the common-root count by the
quotient onto the distinct common linear factors. Smith normal
form gives divisibility of the determinant by q to that nullity.
Since every complex root of T has absolute value one,
\[
  1\le |\operatorname{Res}(T,G)|
     =\prod_{\zeta^D=-1}|G(\zeta)|\le\|G\|_1^D .
\]
Consequently \(\sum_q c\log_2 q\le D\sum_i H_i\). Combining the
two estimates proves the bound. The replay checked the resultant
divisibilities for every shift and every q used in the small score.

This handles both shared roots and positive answers, extending the
[disjoint lower-level calculation](grid_external_reuse.md). The bound
is per transcript in a local model. For a finite set of actual bases,
the same integer determines all residues and a complete factor report
can contain additional information about that integer.

## Prize-size application

Use the recorded quartet bases \(x<2^{83}\), \(D=2^{22}\),
\(B=2^{44}\). Their distinct odd prime axes each have odd part
smaller than the corresponding power of two. This gives distinct
bases and the same base-three Proth proof as above.
The smallest candidate exceeds \(10^{100048064}\).
The archived mask contained 5,262,410 positions open at that cutoff.
Subsequent screens of subsets can remove more.

Take the same shifts with \(G_h(X)=(X+h)^d+1\) at one d below D.
Coprimality holds by irreducibility of the cyclotomic T and the
degree bound. We can use \(H_h=7d+1\) and \(V_h=84d+1\). For scale,
take a per-test baseline \(p=e^\gamma\log(B)/(100048064\log 10)\),
about \(2.358\cdot10^{-7}\), by the
[archived density heuristic](../../quartets/odds/odds.py).
Grant the whole local survival gain as a prime-probability multiplier
R and take \(\lceil-\log(2)/\log(1-pR)\rceil\) attempts.

| Helpers | Upper R rounded up | Modeled tests for half |
|---|---:|---:|
| None | 1 | 2,939,613 |
| 64 of degree 4 | 1.000127 | 2,939,240 |
| 64 of degree 16 | 1.000506 | 2,938,127 |
| 64 of degree 256 | 1.008113 | 2,915,958 |

As a separate empirical control use all four-axis combinations
among the first 40 axes. The replay verified every recorded divisor
in this subset by powering and checked the full 44-bit ledger digest.
Among 64,287 survivors at 40 bits, rank by how many shifted fourth
powers plus one pass trial division through 257. These small primes
cannot divide the large target. The best 6,428 positions had **5,830**
survivors at 44 bits against **5,853.26** expected, reference SD
21.70. The full subset had 58,539 survivors. This measures passage
through the later screen. Large-candidate primality remains open.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_sqdensity.py
~~~
