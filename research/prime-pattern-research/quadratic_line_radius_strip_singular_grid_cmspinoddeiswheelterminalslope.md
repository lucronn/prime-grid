# Finite tests of the joint traces and slope polynomials

## Protocol · 2026-12-19

Test the proposed [joint trace formulas](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelterminaltrace.md)
against independently enumerated signed square classes and direct
positive pairs. Work over the binary field. For the two-class rotation
use every odd \(c,d\bmod 2m\) with \(c=d\bmod4\), both high bits,
\(m=4,8,16,32\), ordinary degree through 4,095. Check both
directions of the single-anchor formula with powers two, four
and eight. Compare to the joint second and fourth powers.
Drop the correction terms. Check separately how much of the
correction at power two survives at \(c^2+6d^2\bmod4m\).

At \(P=4,8,\ldots,128\), enumerate all positive odd pairs
\(r,z\) with \(r^2+6z^2\le 7+24\cdot2047\) and \(3\nmid r\).
Group by \(r/z=\pm\rho\bmod P\). Set \(x=q^{24}\) and
\(E=\prod_{j\ge1}(1+x^j)\). Test that every series after
removing \(q^7\) has a polynomial expansion in
\(x^j E^{7+24j}\) with **exact** largest index
\(d_P=(P^2-16)/48\). Solve by increasing leading pivots only
through that index. Reject on any subsequent mismatch through
2,047, or if the children fail to sum to the parent. Compare
to keeping just the shifted lower-level polynomial from the
largest-degree branch. Count the terms in each polynomial and
their union and check the complete unweighted sum. As an
exploratory check, measure ranks of these same polynomials
on successive dyadic selectors \(N=D-1\bmod 2D\) for
\(D=16,64,256\). Check slopes hit by prime norms in the
finite range by direct trial division. This is a test of
universal formulas. Even high rank over every address can
coexist with a cheap sum at a single target. No speed or
probability improvement is inferred from a fit.

## Results

The [finite replay](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelterminalslope.py) used the signed
square sections from the [earlier tower](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelmixedtower.py).
The 1,360 mixed orientations, 680 companion cases and
8,160 single-anchor instances agreed with the
[trace proof](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelterminaltrace.md). Removing the
mixed correction changed 14,544 bits. Even in the targeted
class \(c^2+6d^2\bmod4m\), 3,636 correction bits survive
over the 680 pairs, since \(X_1D_Y\) cancels the matching
cross term. Dropping the fourth-power correction changed
18,480 bits. Removing the additional higher-power terms
changed 34,560 bits.

The polynomial check grouped positive pairs through 49,135.
The basis starts at \(E^7=\Phi E^4\) and successive rows
multiply by \(x\Phi(x^8)\), with \(\Phi=E^3\). Only the
leading \(d_P+1\) positions of each series determine the
polynomial. There were 116,499 later bits and zero
disagreements. Parent sums, total sum one, the exact degree
and full unrestricted rank all agreed. The last column counts
errors over the entire truncated series when retaining only
the shifted smaller-period branch, including at seed degrees.

| \(P\) | Degree | Min–max terms | Total terms | Distinct exponents | Later bits | Errors with only top branch |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 4 | 0 | 1–1 | 1 | 1 | 2,047 | 0 |
| 8 | 1 | 1–2 | 3 | 2 | 4,092 | 745 |
| 16 | 5 | 2–4 | 11 | 5 | 8,168 | 2,327 |
| 32 | 21 | 3–9 | 53 | 15 | 16,208 | 5,679 |
| 64 | 85 | 5–32 | 341 | 53 | 31,392 | 8,891 |
| 128 | 341 | 8–112 | 2,459 | 201 | 54,592 | 6,713 |

Here each pair of entries is the binary rank on the indicated
norm progression and the number of columns with a unit pivot
from a prime, by elementary trial division. These are prefixes
of the series at \(7\bmod24\). The smallest range of retained
addresses can lose rank even though the complete series are
independent.

| \(P\) | \(D=16\) | \(D=64\) | \(D=256\) |
| ---: | ---: | ---: | ---: |
| 4 | 1 / 1 | 1 / 1 | 1 / 1 |
| 8 | 2 / 2 | 2 / 2 | 2 / 2 |
| 16 | 4 / 4 | 4 / 4 | 4 / 4 |
| 32 | 8 / 8 | 8 / 8 | 8 / 6 |
| 64 | 16 / 16 | 16 / 16 | 16 / 6 |
| 128 | 32 / 32 | 32 / 25 | 21 / 7 |

The [prime pivot argument](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelterminalpivot.md)
proves independence on the infinite progression, and gives
actual band pivots under the stated ray-field GRH over a
finite range of periods. Under that stronger hypothesis, on
the 172-start plan no pre-draw slope selection retaining at
most 66 percent in slot-weighted total on every path can
reach half odds. This conclusion allows arbitrary changes to
the chosen subset using information from the previous draws.
It leaves open joint evaluation and information particular
to a newly drawn norm.

The short sequence of minimum weights suggested the
[fixed rational slope test](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelterminalfib.md). It uses an
independent rotation to prove the recurrence and reserved
larger periods for exact checks.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelterminalslope.py
~~~

Apple M4, Python 3.14.6. The run used .33 CPU seconds,
.35 wall seconds and 38,174,720 bytes peak RSS. These
results do not price a production query.
