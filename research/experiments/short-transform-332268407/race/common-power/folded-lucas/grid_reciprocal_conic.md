# Searching both coordinates of the prime grid

The [affine grid](grid_reciprocal_strip_sieve.md) gives 5,000 labels in a row with the same residues at millions of known primes. I used those shared residues to skip most of the square coordinates in the [binary prime locator](grid_reciprocal_strip_theta.md). On two reduced rows the filter cut **184,585,431 possible coordinates to 706,070**. The complete Python reading took **797 ms**, against **3.54 ms** for direct FLINT primality checks.

The same calculation at 100 million digits is still infeasible. In the first saved row alone, even a short part of the first square search has more than \(2^{157253058}\) possible x values after all these filters. The [direction bound](grid_reciprocal_conic_angles.md) extends the problem to every primitive integer scan direction, including both diagonals. It also allows testing all powers of the grid primes. The viable research question for this representation is how to sum contributions without enumerating surviving coordinates.

## The two lists

Use \(n=A+Rd,\ 1\le d\le T,\ R=qW,\ W=\prod_{p\le y}p\) and \(0<A<R,\ (A,R)=1\). Compute the parity of the representation counts of \(x^2+c y^2=n\) for \(c=4,2,-2\), with odd x and the [column rules](grid_reciprocal_conic_columns.md). In particular the two signed forms use odd y, the negative form requires \(x>2y\), and the coefficient-four form needs a correction for \(n=x^2,\ x=3\bmod4\).

For every odd \(p\mid R\) require both local tests
\[
 (A-x^2)/c\text{ is a square modulo }p,\qquad
 A-cy^2\text{ is a square modulo }p.
\]
Zero is a square. Each test concerns one coordinate alone. Index each coordinate by \(1+hj\), with h equal to one or two as required, so \(0\le j<L\). The bounds for \(n_* = A+RT\) are \(x^2\le n_*\) in the positive forms, \(x^2<2n_*\) in the negative form, and \(|c|y^2<n_*\).

Choose a subproduct D of the odd primes dividing R. At each of its primes let \(S_p\) be the allowed residues of j. With
\(e_p=(D/p)(D/p)^{-1}_{\bmod p}\),
every legal j modulo D is uniquely a sum of one \(e_p s_p\) per p with \(s_p\in S_p\). Partition the primes between two lists, assigning each new factor to the shorter list. Each list contains all its partial sums reduced modulo D.

Sort the larger list. For an entry a in the smaller list and \(L<D\), find b by two binary searches per interval
\[
 b\in[-a,L-a)\quad\text{or}\quad b\in[D-a,D+L-a).
\]
These cover exactly zero or one wrap. For \(L\ge D\), emit every lift in range. Apply remaining local tests only to the emitted coordinates. Index the x values by \(x^2\bmod R\). Look up \(A-cy^2\bmod R\) for each y. For a match the exact d follows by subtraction and division. After the range and cone checks, toggle that address. Handling the axis separately includes an upper endpoint square exactly. This yields two 23-bit field readings by a backward pass over the flags. [Implementation](grid_reciprocal_conic.py)

## Checks and timing

For 480 rows of four columns, omitting zero, one or three prime factors in the initial lists gave 219,631 coordinates before the odd-y refinement. With that refinement the three choices agree on **180,554** coordinates, 1,934 positive pairs and the words **4,261,378** and **2,567,074**. The original [independent signed-square method](grid_reciprocal_strip_theta.py) returned identical flags. A second 3,072-label control exercised 12 axis corrections. Direct residue tests agreed on 48,150 emitted coordinates across wrap and omission cases.

For the larger comparisons take R as the product of primes through the indicated cutoff and q as the product of its primes from 17 up. Use the two [corner numbers](grid_twin_rectangles.md) modulo \(R/q\), advancing each to the next admissible start as needed. The timing is the median of three single-thread runs and includes building both lists, filtering and reading the two field words. Direct checks use the same labels. A separate exact divisor calculation checked every flag.

| Cutoff | Positions | Coordinates before | After | Primes | Extra marks | Read CPU ms | Direct CPU ms |
|---|---:|---:|---:|---:|---:|---:|---:|
| 29 | 8 | 1,035,979 | 7,794 | 2 | 0 | 67.315 | 0.014 |
| 29 | 10,000 | 33,152,522 | 250,064 | 2,105 | 19 | 333.564 | 3.560 |
| 31 | 10,000 | 184,585,431 | 706,070 | 1,967 | 14 | 797.370 | 3.541 |

The audit replay of the 31-cutoff case reproduced every count. Three-run medians were 964.572 ms for the Python reading and 3.450 ms for FLINT, a cost ratio of about 280 on these reduced inputs. The ratio depends on the implementations and input size.

With eight labels, readings 136 and 2,097,664 decoded ranks 3 and 7. The order-and-discriminant verifier certified **25,158,769,099** at base 2 and **25,089,397,097** at base 3. The two 10,000-position controls have many hits, outside the two-address decoder's range. The full experiment's probability bound assumes one or two prime positions and zero extra marks. [Decoder](grid_reciprocal_binary.md) · [Probability calculation](grid_reciprocal_strip_theta.md#what-the-read-would-give)

## Size at the target

Let \(N=332192810\) and \(k=\omega(R/2)\) between 8,837,669 and 8,848,279. The saved count is 8,843,347. Omit \(s=17400\) of the 512-bit factors of q during list creation, then apply their tests after the two interval lookups. This deliberately exchanges additional checks for shorter partial lists.

For each prime the allowed count \(C_p\le(p+3)/2\). Since \(\prod_{p\mid R/2}(1+3/p)<34^3<2^{16}\), the product of the two list sizes is below
\[
  2^{N+27-511s-(k-s)+16}.
\]
The greedy algorithm keeps the larger list within \(2^{512}\) times the smaller by induction. Each list therefore has fewer than \(2^{157240848}\) entries. The local tables themselves have at most \(2^{512}\) entries each. These estimates price a symbolic extrapolation. The executable builds actual lists only on reduced grids.

Each full coordinate length lies between \(2^{166096400}\) and \(2^{166096430}\). By the [uniform character-sum estimate](grid_reciprocal_conic_bounds.md) the number of emitted interval pairs is below \(2^{166096430-(k-s)+17}\). Across 1,100 rows and six coordinate lists per row, this is below \(2^{157276191}\). The final join can use sorted residues. For each x there is at most one positive y per possible d, with only \(O(T)\) possible d even counting out-of-range matches, by the coordinate bounds. Sorting, local tests and exact arithmetic add polynomial factors. In comparison, the [earlier join modulo q alone](grid_reciprocal_strip_theta.md#cost-of-the-residue-join) visits more than \(2^{221243955}\) pairs. Both sizes exceed the available computation by enormous margins.

## A bound on an actual saved row

Use the first selected offset **169,849,032**, the recorded q and the two hash-checked streams of slopes and forbidden residues. For the first \(L=2^{166096402}\) positive odd x, let B count those admitted by all odd primes in \(R\). These x lie below \(2^{N/2}/4\). Only the residue \(A\bmod p=qu(t-R_{\rm root})\bmod p\) is needed. Write
\[
 \log_2 B=\log_2 L-k+
 \sum_{p\mid R/2}\log_2\left(1+\frac{1-\chi_p(-c)+\chi_p(A)}p\right)
 +\log_2(1+\varepsilon).
\]
The count proof gives \(|\varepsilon|<2^{-21000000}\). The replay evaluated 96,468 exact signs of A through 1,250,000 using a remainder tree. For 8,530,182 further wheel primes, the sign of \(-c\) comes from the class modulo eight. Allow either sign for A. With \(-1\le v\le3\) the difference between \(\log(1+v/p)\) and \(v/p\) lies in \([-5/p^2,0]\) in this tail. Bound the reciprocal sum with integer floors at scale \(2^{52}\). Corrections for q and the discrepancy together cost less than \(2^{-480}\) in natural logs.

| c | Lower bound for \(\log_2 B\) | Upper bound |
|---:|---:|---:|
| 4 | 157,253,058.6307 | 157,253,059.4807 |
| 2 | 157,253,057.9464 | 157,253,058.7965 |
| −2 | 157,253,058.7755 | 157,253,059.6256 |

This estimates local coordinate counts only. The prime flags of the 5,500,000 saved positions are unknown. [Saved-row calculation](grid_reciprocal_conic_saved.py)

## Replay

Run in the lab directory with Python 3.12, python-flint 0.9.0, NumPy 2.5.5 and assertions enabled.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_reciprocal_conic.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_reciprocal_conic_saved.py
~~~
