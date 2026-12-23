# Shifted quadratic bases after conventional sieving

## Frozen comparison · 2026-12-21

Can the local root counts of a polynomial in a base parameter predict prime
yield after the corresponding small divisors have already been removed?
The [replay](gfn_quadratic_panel.py) uses one score, one primary cutoff and
two disjoint panels, both ranked before either was labeled. No parameters
were fitted. Larger exponents are reserved for a different hypothesis.

For \(L=2^j\), put \(D=t^2+c,\ B=2^sD,\ N=B^L+1\). Each row has fixed
odd \(t\) and each column has fixed even \(c\). Use all the indicated
values in steps of two. Drop multiples of three and perfect powers of
\(D\) as common design restrictions. All 6,144 values of \(D\) in each
panel are distinct. The panels also have disjoint ranges of \(D\), \(B\)
and \(N\).

| Panel | \(j\) | \(s\) | \(t\) | \(c\) | Eligible | \(k<32\) survivors | \(k<256\) | \(k<512\) |
| --- | ---: | ---: | --- | --- | ---: | ---: | ---: | ---: |
| A | 3 | 21 | 887–1077 | 2–128 | 4,063 | 1,461 | 1,157 | 1,074 |
| B | 4 | 22 | 1313–1503 | 130–256 | 4,128 | 2,448 | 1,944 | 1,783 |

Every prime divisor \(q\) of \(N\) is odd. The order of \(B\) is \(2L\)
modulo \(q\), so \(q=1+2Lk\). The conventional sieve **tests each actual
base** for \(B^L=-1\bmod q\) at every prime with \(1\le k\) below the
stated limit. All these primes are smaller than every candidate.

The feature instead **counts full residue classes** of possible \(t\)
independently of which rows survive. For each prime in \(32\le k<256\),
the \(L\) roots \(z^L=-1\bmod q\) have disjoint preimages. With
\(\chi_q(0)=0\) and \(\chi_q\) the quadratic character, calculate

\[
 r_c(q)=\sum_{z^L=-1}\left(1+\chi_q(2^{-s}z-c)\right),\qquad
 S(c)=\sum_q\log\frac{q-r_c(q)}{q-L}.
\]

This compares the fraction avoiding a root over the full period with the
fraction for an unrestricted base. It models local survival. The primary
experiment tests whether ranking by that survival score retains predictive
power **conditional on already surviving those very primes**. The early
arm sees the same score before screening the band. Its comparison can
reflect ordinary factor rejection. The deeper control uses the actual
additional divisibility tests.

The polynomial family has no generic factor from this substitution.
For \(\zeta\) a primitive \(2L\)-th root, the norm from
\(\mathbb Q(\zeta)\) of \(2^{-s}\zeta-c\) is
\((1+(2^sc)^L)/2^{sL}\). Its numerator lies strictly between consecutive
squares starting at \(((2^sc)^{L/2})^2\), and its denominator is a square.
Thus the element has no square root in that field. A root \(t\) of
\(2^s(t^2+c)=\zeta\) generates a field containing \(\zeta\), of degree
\(2L\) over the rationals. This proves irreducibility of the degree-\(2L\)
composition for these positive offsets.

## Ranking, controls and rejection rule

Use NumPy PCG64 seeded with \(202612210538+j\). Draw one \(96\times64\)
array of uniforms in row-major order. Within each \(t\) row rank by
decreasing \(S(c)\), breaking ties by increasing uniform. The random
controls rank by these same uniforms alone. The four masks in hash order are

1. Early ranking after \(k<32\), taking the floor of half that row.
2. Primary ranking after \(k<256\), taking the floor of half that row.
3. Random ranking after \(k<256\), using the primary row quotas.
4. Random ranking after \(k<512\), using the primary row quotas.

Every deeper row has enough candidates. Label all early survivors. Since
\(D\) is odd and \(D<2^s\), \(N=1+D^L2^{sL}\) is Proth. Also
\(N\equiv5\bmod12\), so a prime necessarily has
\(3^{(N-1)/2}\equiv-1\bmod N\) by quadratic reciprocity and Euler's
criterion. Proth's theorem proves the converse. GMP checks every label,
and Python integer modular exponentiation repeats every positive verdict.
All positives survived the deepest sieve.

For row \(i\), write \(n_i,p_i,h_i\) for primary survivors, prime count
and quota. The primary lift is observed hits divided by
\(\sum_i h_i p_i/n_i\). Continue each panel's random stream for 4,095
within-row shuffled-label trials using independent hypergeometric counts.
The one-sided p-value includes the observed trial in numerator and
denominator and counts ties as exceedances. Next draw 4,095 multinomial
resamples of the 96 rows and then 4,095 of the 64 columns. For each
paired draw, weight every prime cell by its row multiplicity times its
column multiplicity. Divide the weighted selected hits by the sum of the
same prime weights times \(h_i/n_i\). Use the 2.5% and 97.5% quantiles.
This interval describes sensitivity to repeated rows and offsets with the
selection fixed. The shuffle assumes within-row exchangeability.

Require **both panels** to give lift at least 1.10, shuffle \(p<.025\),
two-axis lower endpoint above 1, and at least as many hits as the deeper
random control. Only the primary ranking is tested for a gain. The .025
threshold allows two panel checks at the .05 level. The project has tried
many other ideas, so a passing result would need fresh confirmation.

## Measured result

| Panel | Primes | Early hits / tests | Primary hits / tests | Matched random hits | Deeper random hits | Expected primary hits | Primary lift | Shuffle p | Two-axis interval |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| A | 75 | 38 / 706 | 38 / 552 | 40 | 40 | 35.63308 | 1.06642 | .33057 | .621–1.525 |
| B | 67 | 32 / 1,199 | 31 / 950 | 38 | 39 | 32.91444 | .94184 | .72070 | .486–1.429 |

Primary recall was 38/75 and 31/67, missing 37 and 36 proved primes.
Early lifts were 1.04722 and .97838. Both panels failed every primary
gate. The wide intervals allow modest effects in either direction.
The score ranges were [−.03938, .03592] and [−.01947, .01482].
Exhaustive enumeration over the whole period agreed with the character
count at both endpoint offsets for all 55 and 51 scored primes, giving
212 checks. Python verified all 142 positives. These checks validate
arithmetic. An independent reproduction of the ranking protocol would
add a separate check of the analysis.

One M4 replay measured the following CPU seconds. The scores include
the period checks, the sieve covers all three depths, ranking covers all
four masks, and training cost is zero. Selected timings include candidate
assembly, the Proth test and positive replay. Arms share tests, so their
timings overlap.

| Panel | Generate | Scores | Sieve | Rank | All early labels | Of which replay | Primary labels | Matched random labels | Deeper random labels |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| A | .01972 | .04298 | .00421 | .00106 | .02942 | .00867 | .01207 | .01230 | .01230 |
| B | .00161 | .08643 | .00526 | .00108 | .22974 | .06271 | .09346 | .09990 | .10094 |

The complete replay including imports, resampling and bounds took .69 CPU
seconds and .71 wall seconds, peak RSS 76,513,280 bytes. The initial pilot
took .82 CPU seconds and .91 wall seconds, peak RSS 76,087,296 bytes.
These are host measurements at small sizes. No device or cloud work was
used. Credit **0% saving, 1.00×** in the discovery model. The existing
[joint exposure schedule](gfn_warp_variants.md#price-sensitivity-after-the-failed-stability-check)
projects 112,353.623 T4-years at earlier paired rates or 125,907.976 at
later paired rates for .500088250031 modeled odds, including retries,
proof and independent verification. These estimates assume deeper supply
and an extrapolated prime rate. The pilot produced zero target-size tests.

## Supply bound for one integer polynomial

Use the whole [shift-four rectangle](gfn_shift_four.md), with
\(B_{\min}=16\cdot237377\cdot219468\) and
\(B_{\max}=16\cdot247389\cdot228725\). The span
\(\Delta=B_{\max}-B_{\min}=71,798,297,424\) includes every selected base.

Suppose \(P\in\mathbb Z[X]\) of degree \(d\ge2\) attains \(M\ge d+1\)
distinct values in that interval at integer arguments. Choose one argument
for each value and sort them. Take the arguments at zero-based ranks
\(0,g,2g,\ldots,dg\), with \(g=\lfloor(M-1)/d\rfloor\).
The denominator at rank \(ig\) in the leading coefficient formula from
Lagrange interpolation has absolute value at least \(g^d i!(d-i)!\).
Subtracting the interval midpoint from every value preserves the leading
coefficient \(a\). Consequently

\[
 1\le |a|\le\frac{\Delta}{2g^d}\sum_{i=0}^d\frac1{i!(d-i)!}
   =\frac{2^{d-1}\Delta}{d!\,g^d},\qquad
 M\le d\left(1+\left\lfloor(2^{d-1}\Delta/d!)^{1/d}\right\rfloor\right).
\]

The first excluded degree is 19, since \(19!>2^{18}\Delta\) and
\(d!/2^{d-1}\) increases thereafter. A single quadratic supplies at most
535,906 distinct bases, a cubic at most 10,893, even before screening.
The reference uses 1,570,382 paid tests. The bound applies separately to
each polynomial with integer coefficients and at least \(d+1\) distinct
outputs. Multiple polynomials can cover more bases, and the argument
places no such degree limit on isolated outputs or rational coefficients.

## Conditional sensitivity of the untested Euler tail

This additional calculation concerns a different set of primes from the
panel feature. At the [quarter-band endpoint](gfn_quarter_band.md)
\(T=5\cdot2^{81}\) and \(L=2^{23}\), compare the Euler products over
**primes above** \(T\) for \(F=P^L+1\) and \(F_0=X^L+1\).
Assume \(F\) is irreducible over \(\mathbb Q\) and GRH for the Dedekind
zeta functions in the [tail bound](polynomial.md#conditional-bound).
The following extrapolation is separate from the ranking decision.

For any \(d+1\) of the integer arguments above, let their span be \(X\).
The first divided difference of a polynomial with integer coefficients
is integral. Applying this to the two endpoints with distinct values gives
\(X\le\Delta\). Also each interpolation denominator has a factor at least
\(X/2\), obtained by deleting the farther endpoint. Among the remaining
\(d\) nodes the current node has rank \(i\) or \(i-1\), so each reduced
rank occurs at most twice as the original rank \(i\) varies. Thus the sum
of inverse absolute denominators is at most
\((2/X)\cdot2\cdot2^{d-1}/(d-1)!\). Apply the midpoint argument again to
get \(X\le\min(\Delta,\lfloor2^d\Delta/(d-1)!\rfloor)\).
Translate the least argument to zero. Each Lagrange numerator has sum of
absolute coefficients at most \((1+X)^d\) by multiplication of its linear
factors. The translated polynomial has coefficient height at most

\[
 H=\left\lfloor B_{\max}(1+X)^d2^d/d!\right\rfloor .
\]

Translation preserves all full-period root counts. Put
\(K=\mathbb Q(\zeta_{2L})\), \(E=K(\alpha)\), \(P(\alpha)=\zeta_{2L}\).
The degrees over \(\mathbb Q\) are \(L\) and \(n=dL\).
For \(G=P-\zeta_{2L}\), the integral lattice construction in
[polynomial.md](polynomial.md#conditional-bound) works over the integers
of \(K\) as well. In detail, its basis is \(1\) and
\(a\alpha^i+a_{d-1}\alpha^{i-1}+\cdots+a_{d-i+1}\alpha\)
for \(1\le i<d\). At finite places with \(|\alpha|>1\), the relation
\(G(\alpha)=0\) rewrites each expression using only nonpositive powers.
The triangular basis change gives relative lattice discriminant
\(\operatorname{disc}G\), divisible by the relative field discriminant.
Each complex embedding bounds the absolute resultant of \(G,G'\) by
\([d(d+1)(H+1)]^{2d-1}\) by Hadamard. Since this resultant equals
\(\pm a\operatorname{disc}G\), take

\[
 J=L(2d-1)\log[d(d+1)(H+1)],\qquad D=n\log L+J.
\]

Here \(D\) bounds the log absolute field discriminant by the tower formula,
using \(|\operatorname{disc}K|=L^L\). Outside 2 and the primes dividing
the norm of the resultant, \(a\) is a unit and the local power basis is
maximal and separable. A degree-one prime of \(E\) must lie over one in
\(K\), hence corresponds exactly to a root of \(P(x)=z\) at one of the
roots \(z^L=-1\) in the prime field. This accounts for every root of
\(F\) once. The exceptional primes above \(T\) therefore have total log
at most \(J\). For \(F_0\) take \(n=L,\ D=L\log L,\ J=0\).

Apply the cited bound on \(|\log C_F(T)|\), where
\(C_F(T)=\prod_{q>T}(1-r_F(q)/q)/(1-1/q)\), to both polynomials and
add the log bounds. The 180-bit Arb calculation over \(2\le d\le18\)
gives \(C_F(T)/C_{F_0}(T)<1.007924176\), with the largest upper bound
at degree 14. For quadratics the ratio is below 1.000482913. These are
conditional limits on this Euler factor alone. Translating the factor
to an actual prime yield on a sparse finite set would require both a
prime-count model and a correction for the actual survivor fraction.
The next informative test would isolate a predicted discrepancy between
full-period and finite-interval survival on a fresh, equally screened
panel before paying for further labels.

## Reproduction

Use Python 3.12.11, NumPy 2.5.5, python-flint 0.9.0 and gmpy2 2.3.2.
With those packages available in the local uv cache, run

~~~sh
/usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --with gmpy2==2.3.2 --python 3.12 python -B gfn_quadratic_panel.py
~~~

SHA-256 of the four stacked masks, C-order Boolean bytes of shape
\((4,96,64)\), in panel order

~~~text
8b8141ee52292ee4d6672bdde1096d9c98a990401a8babb64bcf6a0c55439b1b
b5861f2f29fa97753cf5be127f61b87cb46f7fea75495374c930550d2ed024eb
~~~

## Independent replay and exact shuffle tails

The [second implementation](gfn_quadratic_replay.py) builds
the perfect-power exclusions by enumeration, checks primality
of the small moduli by trial division, enumerates **every**
parameter residue at every scored modulus and offset, and
compares the integer products \(\prod(q-r_c)\) directly.
The denominator is common to the columns. It constructs each
whole candidate for the sieve and uses the first odd witness
from five with Jacobi symbol different from +1. A zero symbol
gives a proper divisor here. A negative symbol makes the
Proth check necessary as well as sufficient.

Both four-mask hashes, all three counts of survivors and
the four prime totals matched in each panel. For a row,
the polynomial
\[
 \sum_j {p_i\choose j}{n_i-p_i\choose h_i-j}z^j
\]
counts subsets of size \(h_i\) by hits. Multiply across
rows and divide the sum of coefficients at and above the
observed total by the value at one. The exact one-sided
probabilities under the row shuffle, rounded, are
**.327707345552 and .725307639446**. This removes Monte
Carlo error in the p-values while preserving the same
exchangeability assumption. Both decisions stand.

Use the reproduction command above with
~~~text
gfn_quadratic_replay.py
~~~
in place of the original script. The final replay reused
a 32-bit period buffer and took .55 CPU / .56 wall
seconds, peak RSS 46,891,008 bytes. The first replay
used .54 / .56 seconds and peaked at 284,688,384 bytes.
Both gave identical arithmetic and decisions.
