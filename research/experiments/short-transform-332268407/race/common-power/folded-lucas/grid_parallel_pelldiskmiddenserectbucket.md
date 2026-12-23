# Squaring and cubing connect every pair of coarse cells

For every [screened grid label](grid_parallel_pelldiskmiddenserectcatalog.md)
n, try keeping a few high bits of the fraction x/n and a few low bits
of x at each step of the [base-five test](grid_parallel_pelldiskmiddenserectangle.md#why-five-suffices).
Even **77,113,000 bits** split this way leave every cell connected
to every other cell under both squaring and cubing. A filter that
retains all possible cell transitions cannot eliminate a single
candidate. The same problem persists for short blocks of powers.

The [replay](grid_parallel_pelldiskmiddenserectbucket.py) checked
the bounds by interval arithmetic, tested 70,414 complete sums on
small prime powers and ran 36 projected walks on nine smaller labels.
All seven composites survived at each of four resolutions.

## The projected walk

Start at 5, square \(a-1\) times and cube \(b-1\) times for
\(n=1+2^a3^b\). The final residue must be the specific
[sixth root w](grid_parallel_pelldiskmiddenserecttwist.md#choosing-the-two-marked-residues)
when n is prime. For \(0\le x<n\), a cell records
\[
            (\lfloor Hx/n\rfloor,\ x\bmod L)
\]
with H and L powers of two and \(HL\le 2^k\). Each cell is an arithmetic
progression of stride L coprime to n, containing at least
\(n/(HL)-2\ge n/2^{k+1}\) residues at the sizes below.
The source and destination may use different choices.

For \(x\mapsto x^D\bmod n\) draw an edge from X to Y if **any**
unit in X lands in Y. At each step keep the entire set of reachable
cells. This is a rigorous rejection test if the target cell ever
becomes unreachable at the final step. A diffusion version assigns
uniform mass within each source cell among its units and propagates
the resulting cell probabilities.

Let \(X^*\) be the units of X. The relative error in this transition
probability from the value for a uniform residue is
\[
 E=\left|\frac{\#\{x\in X^*:x^D\bmod n\in Y\}}{|X^*||Y|/n}-1\right|.
\]
For the table below **\(E<2^{-250}\)** for every pair. Thus the graph
is complete. Every mixture of the rows also satisfies the same bound
at each destination. With 64 bits per cell and \(D=2,3\), the relative
error is below \(2^{-154227000}\). These claims concern a process
that forgets which unit supplied the edge. A method retaining
dependencies between steps can behave differently.

| Largest D allowed | Total bits k per cell | Lower bound on \(-\log_2 E\) |
|---:|---:|---:|
| 2 | 83,047,000 | 254 |
| 3 | 77,113,000 | 1,723 |
| 6 | 69,270,000 | 644 |
| 16 | 59,865,000 | 1,948 |
| 81 | 45,536,000 | 624 |
| 729 | 26,632,000 | 1,785 |
| 4,096 | 11,847,000 | 831 |
| 8,192 | 5,912,000 | 1,687 |
| 15,552 | 424,000 | 1,898 |

Here \(D\ge2\). For example, grouping thirteen squarings gives
\(D=8192\), so even that transition covers all destinations up to
5,912,000 bits.

## Bound for a single step

Write \(e_n(t)=\exp(2\pi i t/n)\). For \(h\ne0\bmod n\) and any r,
\[
 \left|\sum_{x\in(\mathbb Z/n)^\times}e_n(hx^D+rx)\right|
 \le (D-1+2^{-14})^{\omega(n)}\sqrt{n\gcd(h,n)}.
\]
To verify this, factor the sum by the Chinese remainder theorem.
All primes \(p\mid n\) exceed \(2^{28}\) by the
[full sieve](grid_parallel_pelldiskmiddenserectshear.md).
At \(p^e\) remove the largest common power \(p^s\) dividing
\(p^e,h,r\), multiplying the reduced sum by \(p^s\) if \(s<e\).
If \(s=e\), use the trivial bound \(p^e\). Otherwise put \(m=e-s\)
and let f be the reduced polynomial.

* At \(m=1\), the Weil bound for a complete additive polynomial sum
  gives \((D-1)\sqrt p\) when the leading term survives, since
  \(D<p\). A nonconstant linear sum vanishes. Omitting zero adds at
  most one to the bound.
* At \(m=2t\ge2\), split x as \(u+p^t v\). The inner sum vanishes
  unless \(f'(u)=0\bmod p^t\). There are at most \(D-1\) such unit
  classes u. Indeed a stationary unit requires both coefficients
  to be units, and \(f''(u)\) is then a unit as well. Each simple
  root lifts uniquely. The inner sum costs at most \(p^t\).
* At \(m=2t+1\ge3\) use \(x=u+p^t(v+pz)\) with u modulo \(p^t\),
  v modulo p and z modulo \(p^t\). Summing z again forces
  \(f'(u)=0\bmod p^t\) and gives \(p^t\). The remaining sum in v
  is a quadratic Gauss sum of magnitude \(\sqrt p\), with nonzero
  quadratic coefficient \(f''(u)/2\).

Since \(p^{e+s}\le p^e\gcd(h,p^e)\), multiplying the bounds proves
the claim even for repeated prime factors.

For an arithmetic progression X of unit stride modulo n (the stride
is invertible), let \(\widehat X(r)=\sum_{x\in X} e_n(-rx)\).
The geometric series gives
\[
 \sum_r|\widehat X(r)|\le n(2+\log n),\qquad
 \sum_{h\ne0}|\widehat Y(h)|\sqrt{\gcd(h,n)}
 \le n(1+\log n)\sum_{d\mid n}d^{-1/2}.
\]
Indeed after multiplying the frequency by the stride, its least
absolute representative j gives the bound \(n/(2|j|)\) off zero.
This change preserves its gcd with n. Bound the square root of the
gcd by \(\sum_{d\mid n,\,d\mid j}\sqrt d\) and sum the harmonic
series over positive and negative multiples of each d.

Fourier inversion in both cells gives the exact main term
\(|X^*||Y|/n\) from \(h=0\). The remaining absolute error in the
count is bounded by
\[
 \sqrt n\,(D-1+2^{-14})^{\omega(n)}
 (2+\log n)^2\prod_{p\mid n}(1-p^{-1/2})^{-1}.
\]
At the endpoints \(2^{332192809}<n<2^{332277508}\), so
\(\omega(n)<11867054,\ 2+\log n<2^{28}\) and the product is below
\(2^{1046}\). The fraction of nonunits in X is at most
\(\omega(n)(2^{-28}+1/|X|)<0.05\) by counting multiples in the
progression. The main term therefore exceeds \(n/2^{2k+3}\).
Substitution gives the table using
\[
 -\log_2 E >
 \tfrac{332192809}{2}-2k-3-56-1046
 -11867054\log_2(D-1+2^{-14}).
\]

## Direct experiments

For the nine labels take \((a,b)=(4,3),(8,3),(6,5),(4,7),(12,3),
(10,5),(8,7),(6,9),(16,3)\). FLINT and the exact final residue
agreed on two primes. Split the bits equally between H and L,
enumerate all unit transitions and propagate the support.

| Bits | Labels with all square edges | Labels with all cube edges | Composites rejected |
|---:|---:|---:|---:|
| 4 | 8 | 8 | 0 of 7 |
| 6 | 6 | 5 | 0 of 7 |
| 8 | 2 | 2 | 0 of 7 |
| 10 | 0 | 0 | 0 of 7 |

For \(15553=103\cdot151\) there are 4,036 square edges and 3,988
cube edges out of 4,096 at six bits. A separate reverse enumeration
from \(w=7669\) found every possible initial cell through twelve
bits, then none at fourteen or sixteen bits. At fourteen bits the
cell already identifies each residue uniquely since \(128^2>15553\).

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskmiddenserectbucket.py
~~~
