# One dyadic product for each of 23 replies

Use independent [screened cubes](quadratic_line_radius_strip_cube.md)
with \(n=2^{20}\), \(m=2^{11}\) and the original \(Q=PH\). The shorter
schedule takes eight groups with widths
\[
                 (2,2,1,1/2,1/4,1/8,1/16,1/32)n .
\]
The control takes nine with widths \(2^{23-j}\), \(1\le j\le9\).
Ask the parity of the whole group. At the first odd answer descend
by querying the left half and retaining the odd half. If all group
answers are zero the attempt fails. For width \(2^b\) in position
\(j\), the worst path is \(j+b\le23\).

## Cofactor and literal coefficient

The [original period](quadratic_line_radius_strip_repair.md) makes
all positive differences below \(n\) units modulo \(H\). Write
\(i=i_0+nu\), \(0\le i_0<n\). Use the cofactor digit
\[
 a+b_H i_0+\sum_{d=20}^{b-1}c_d i_d \pmod H
\]
with \(i_d\) the binary digits of \(i\) and all coefficients independent
uniform. Two positions with different \(u\) have a unit difference
\(\pm1\) in some extra column. With equal \(u\) use the difference
in \(i_0\). Together with the intercept this proves pairwise uniformity,
including zero steps. The full data at \(q\mid P\) still depend only on
the low eleven bits. Preserve the original local rejection law.

Combine the intercepts into \(A_0\) and each bit's shifts into \(B_d\)
by CRT. A current aligned interval fixes the upper bits, adding their
shifts to \(A_0\) to give \(A'\), and leaves the low \(l\) free. Its answer
on the [signed marker tape](quadratic_line_radius_strip_mask.md) is
\[
 [Z^{A'}]C(Z)\prod_{d<l}(1+Z^{-B_d})\pmod{Z^Q-1}
\]
over the binary field. A repeated slot contributes with multiplicity.
One odd reply suffices for recovery regardless of the number of marks.
Reconstruct the final signed argument, check the prize core, prove by
the quarter exponent and replay independently.

## Uniform floor and schedule comparison

Retain the assumed prime fraction \(.87/2^{23}\) on the original core.
The [rounded bounds](quadratic_line_radius_strip_flats.md) give
\(t=n\rho\in[.141285,1.183]\), conditional ceiling \(nU<2.884\)
and distinct-vertex defect at most .0000077. In width \(fn\), each
vertex occurs \(fn/m\) times. The same-vertex fraction of ordered
distinct pairs is at most \(1/m\), so the combined defect is below
\(\theta=.0005\) for every width. For \(K\) true hits,
\([K\ {\rm odd}]\ge K-K(K-1)\) gives the floor
\[
 h_f=\max(0,ft-f^2t[(1-\theta)t+2.884\theta]).
\]
By independent groups the success floor is \(1-\prod_f(1-h_f)\)
less the debit for every planned group, including the tail.

Split at each interior zero \(t=(1/f-2.884\theta)/(1-\theta)\).
On a piece a failure factor is one or \(g=1-Bt+At^2\), with
\(A=(1-\theta)f^2,\ B=f(1-2.884\theta f)\). Where active,
\[
 g^2(\log g)''=2A-B^2+2At(B-At)>0 .
\]
Thus the maximum failure product occurs at an endpoint. Both schedules
have their minimum at \(t=.99905752876\ldots\).

The [exact replay](quadratic_line_radius_strip_pure.py) also compares
dyadic widths from \(m\) up to the reply caps. Sort them decreasingly.
Increasing a width up to \(n/2\) always helps within the dyadic choices,
since \((1/2+1/4)[(1-\theta)t+2.884\theta]<1\).
Fill positions four onward to their caps and enumerate the first three.
Seven groups give at most .488193 after the common debit under this
certificate. At eight, only the displayed schedule and the version
doubling the first width pass. Halving any one tail width fails even
before charges. Thus the displayed choice minimizes slots among eight
groups certified by this bound.

## Costs

Allow six 55-byte local attempts at each of 1,937,662 primes per group,
each failing with probability at most \(1/256+2^{-128}\). Give every
cofactor coefficient one 4,331,363-byte rejection block. As in the cube
calculation, couple to unlimited sampling, then deduct exhaustion and
all composite and edge costs. The shared debit .000522 covers both.

| Quantity | Eight | Nine |
| --- | ---: | ---: |
| Success floor, rounded down | .503656607072 | .511275578756 |
| Actual total debit upper bound | .00038872745 | .00051998758 |
| Exhaustion upper bound | \(5.51\,10^{-8}\) | \(6.20\,10^{-8}\) |
| Cofactor draws | 18 | 21 |
| Expected random bytes, upper | 933,879,231 | 1,053,862,657 |
| Maximum random bytes | 5,193,392,214 | 5,845,814,763 |
| Planned slots | 6,258,688 | 8,372,224 |
| Visits including descent, upper | 6,291,455 | 8,388,607 |
| Seconds available per reply | 799,248–895,871 | 799,156–895,779 |
| Seconds per visit at cap | 2.921–3.275 | 2.191–2.456 |

The 365-day projection reserves 75 days for setup, sampling, validation
and retries, 1 ms per planned slot and two 25.722–38.582 day deterministic
paths for proof and independent replay. Acquisition at these prices and
the assumed density remain unverified. The replay checked all 120 position
pairs with \(n=4,H=5\) on 625 coefficient draws. It used .03 CPU seconds,
.04 wall seconds and 17,137,664 bytes peak RSS on the M4.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_pure.py
~~~
