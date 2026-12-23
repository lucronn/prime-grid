# Testing the first usable scale on a short Hecke orbit

## Protocol · 2026-12-19

The [first five dyadic levels](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryhecke.md)
suggest that the optimal largest Hecke index is either
\(L_0=1+24\lceil J^2/7\rceil\) or \(L_0+24\).
The [dual formula](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarydual.md)
bounds it by \(8J^2+17\) and predicts a whole block of
forced polynomial coefficients. Test the one-step guess
at \(J=32\), using a different construction of the entire
dual space. Verify that its earlier optima agree through
16. Check every predicted forced coefficient and the
explicit inverse Euler multiplier. Reject a single wrong
coefficient or a first scale above the proposed threshold.

Use the generators \(A=T_7,C=T_{13}\) on \(\Phi=AH_J\).
Generate \(A^{2i}C^{2j}\Phi\) by the monomial recurrence
at seven and direct truncated series followed by polynomial
recovery at thirteen. The degree bound permits recovery after
each individual operation. Verify that the proper descendants
all miss the predicted block. Find the largest possible
order of \(\Phi+\sum_{i+j>0} e_{ij}A^{2i}C^{2j}\Phi\)
by elimination in ascending \(q\)-order. Compare to the
earlier direct coefficient certificates. Compute the
inverse Euler coefficients independently from partition
parity, including the proposed exponent 17, and check
the predicted pairing on every orbit generator. Compare
against dropping the factor of exponent sixteen.

For direct checks through \(J=16\) use the actual
Hecke coefficient formula with all divisor corrections
at the prescribed weights. For each \(n=7\bmod24\)
through \(7+24J^2\) require the target bit and the
whole forced block of \(T_nH_J\), including all zero
cases. Use trial division for the target. At \(J=32\)
limit this more expensive direct comparison to the first
24 indices. Do not construct the giant series required
for a literal scan at larger periods.

## Why this computes the full optimum

The dual elements in the [transpose argument](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryhecke.md)
are exactly
\[
        \Phi+\operatorname{span}
                  \{A^{2i}C^{2j}\Phi:i+j>0\}.                \tag{1}
\]
In one direction, each \(T_n\) at \(n=7\bmod24\) has the
form \(A(c_n+V_n(A^2,C^2))\) from the
[dual proof](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarydual.md), with
\(c_n=[q^n]X^7\). In the other direction use the
prime-power recurrence to expand \(A^{2i+1}C^{2j}\) as
a sum of \(T_n\) with \(n=7\bmod24\). The pairing with
\(X^7\) is one exactly at \(i=j=0\). Some of these \(n\)
can exceed \(7+24J^2\). On the entire output polynomial
space their coefficient functionals are linear combinations
of the first \(J^2+1\) by triangularity. Applying these
combinations to the target and to **every** \(T_LH_J\)
preserves both the normalization and the series in (1),
by transposition. This justifies using all the words.

An individual \(C\) step needs only the input series
through thirteen times the output cap. The possible
output powers have the opposite residue between one and
thirteen, so eliminate their lowest terms successively.
Use \(A\) directly in its monomial basis. Stop a chain on
its first zero. Every operator lowers height. This finite
calculation avoids ever raising seven or thirteen to the
long word length as an actual coefficient index.

In the final binary elimination place the proper words
in ascending pivot order in the \(q\) coordinate. Cancel
leading terms of \(\Phi\) as long as that pivot exists.
The first surviving exponent cannot be eliminated, since
any nonzero combination of pivot rows starts at the
earliest pivot it uses. This gives the maximum in (1)
and therefore the exact minimum largest scale.

## Cost of the explicit witness

Write \(D_J=(J^2+2)/3\) and \(a(z)=E(z)^{-17}\).
The explicit formula uses each \(1+24t\) with
\(a_{D_J-t}=1\). It cannot stay bounded in length.
Indeed \(a(z)E(z)^{24}=E(z)^7\). The second factor
on the left has exponents \(s^2-1\) with positive odd
\(s\), so at most \(\sqrt{U+1}\) entries through \(U\).
On the right every prime \(7\bmod24\) through \(7+24U\)
gives a one, by the ordinary norm representation.
Consequently
\[
 \#\{k\le U:a_k=1\}\ \ge\
           \frac{\pi(7+24U;24,7)}{\sqrt{U+1}}.
\]
Take \(U=D_J-\lceil J^2/7\rceil\). By the prime number
theorem in the fixed progression this already gives
\(\gg J/\log J\) terms **above the necessary input
threshold** in the specific witness, for large dyadic
\(J\). This is a lower for that formula alone.

For this witness each of those terms has the
[private-address bound](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryrough.md) when
\(8J^2+17<2^{111490500}\). The only place that proof
needed a largest scale was to exclude another scale
\(L'=Ld^2\) at the same norm. For \(d>1\) prime to six,
\(d\ge5\), and \(25(7+24J^2)/7>8J^2+17\), excluding it
for every scale above the threshold at once. This still
concerns an explicit list of ordinary coefficients.

## Measurements

The [orbit and direct replay](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryorbit.py)
gave the following counts. Rank includes \(\Phi\).
Weight is the number of dilations in the inverse Euler
formula. The last column counts incorrect generator
pairings on replacing \(E^{-17}\) by \(E^{-1}\).

| \(J\) | Nonzero words | Rank | Lower | Exact optimum | Weight | Wrong kernel |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 2 | 2 | 25 | 25 | 2 | 0 |
| 2 | 4 | 3 | 25 | 49 | 2 | 0 |
| 4 | 9 | 5 | 73 | 73 | 6 | 0 |
| 8 | 25 | 11 | 241 | 265 | 14 | 7 |
| 16 | 81 | 27 | 889 | 889 | 50 | 29 |
| 32 | 289 | 82 | 3,529 | 3,529 | 177 | 130 |

All 410 nonzero words had the predicted upper block
and the prescribed pairing. The six direct checks
covered 370 indices, of which 177 were zero, including
9,305 individual common-divisor corrections. The
previous first-span values agreed and the reserved
32 case attained the lower exactly. This leaves the
general one-step claim open. The inverse formula uses
more scales than the optimized finite witnesses at
several levels. Fewer scales do not give a cost for
evaluating the resulting square sums.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryorbit.py
~~~

Apple M4 and Python 3.14.6, 1.00 CPU second, 1.05 wall
seconds, peak RSS 49,135,616 bytes. The finite dual
method uses the earlier series primitives. The direct
comparison uses the separate integer divisor count
for the target and the literal Hecke formula.
