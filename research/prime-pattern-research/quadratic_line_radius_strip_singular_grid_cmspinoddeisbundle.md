# Sharing one twisted coefficient across independent grids

## Protocol · 2026-12-19

The [wheel law](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheel.md) supplies an identical
binomial factor for every root at fixed \(s,b\) and
field point. Shift its endpoint lists into one target
coefficient. Compare concatenating the tags with one
random weight per grid using a common evaluation point.
Test a set bit of the combined word on the smaller half
of the grid indices, infer its sibling, and then descend
the selected physical grid. Give worst-case read and
endpoint counts, including the cost of each long input.
Check whether unbalanced trees can improve the latter.

The pilot inequality with 59 independent grids of
shape \(s=16,b=8\) gives a floor above .5033 with
one eight-bit root and 31 one-bit calls when using
concatenated tags. For the new search use independent
grid multipliers. Charge every composite and every
proof exception on **all** grids, even on unvisited
branches. Use the [same pair upper](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelpair.md),
GRH prime supply, joint .002 read debit and losses for
each rank and endpoint enclosure. First reach .505
before the implementation debits, then require .503.
Test whether 27 calls suffice by changing the width.
Use the same registered \(s,b\) range, caps 59, 256
and 4,096 grids and root words of 1, 2, 4, 8, 16
and 50 bits. Minimize calls, then independent inputs
in grids, then the upper on endpoint monomials summed
across the path, then prefer larger probability floor.
Also minimize that endpoint upper directly for eight
bits. Price the separate root and branch workloads.
Check at least the best eight-bit plan by independent
arithmetic. Do not infer timing from query count.

For the combined-coefficient replay use the full
wheel at \(k=6,d=3,s=2,b=1,M=7\). At seed 35191
take 80 batches of 2, 3, 5, 8 and 13 grids in cyclic
order. Include repeated inputs on purpose, zero and
unit twists, random field points, random per-grid
multipliers and all eight coordinates over the field
of order 256. Compare the literal shifted coefficient
including all endpoint additions against a direct
power sum of the ideal marks on each branch visited.
On selected identical grids compare cancellation
with equal multipliers against independent ones.
Try dropping the translation offsets. Reject a claimed
identity on one disagreement. Use small local inputs
only. This is an arithmetic test with no fitted ranking.

## Combined constant term

For \(n\) independent [wheel starts](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheel.md)
write \(\alpha_g=y_{0g}/2-1,\ \beta_g=(x_{0g}-1)/4\).
Choose one uniform \(a\in\mathbb F_{2^{50}}\) and
independent uniform \(c_g\) in that field. For any
subset \(J\) of the draws use
\[
 [U^0V^0]\,F(U,V)D_0(a,V)
   \sum_{g\in J}c_g U^{-\alpha_g}V^{-\beta_g}E_g(a,U,V),
\]
where \(E_g,D_0\) are the [endpoint and binomial
factors](quadratic_line_radius_strip_singular_grid_cmspinoddeiswindow.md) with the new common strides.
The shifts move the requested coefficient of each
summand to the origin. This requires only one copy of
the original \(F=G(U,V)G(U^3,V^{-3})\) and one common
binomial product. The result is exactly
\(\sum_{g\in J}c_g P_g(a)\) on the original odd-tag
polynomials. Duplicates can occur in independent draws.
The index \(g\) distinguishes visits throughout.

For the full root, if any \(P_g\) is nonzero, fix
one such index independently of the field coins.
The chance that its evaluation vanishes is at most
\((2^m-1)/2^{50}\), \(m=s+b+1\). Otherwise its
multiplier makes the sum uniform even conditioning
on all other multipliers. Thus a \(w\)-bit response
is nonzero with probability at least
\[
        \rho=(1-2^{-w})(1-(2^m-1)/2^{50}).
\]
One can instead concatenate tags \(g2^m+u\), using
\(c_g=c\,a^{g2^m}\). This saves \(50(n-1)\) seed
bits but replaces \(2^m-1\) in the loss by
\(n2^m-1\). Both choices preserve the same \(D_0\).

Select a set bit of a nonzero answer. Query it on
the smaller half of \(J\) and take that half if one,
otherwise the complement. After at most
\(\lceil\log_2 n\rceil\) calls retain its multiplier
and make the \(m\) original height and address
queries. A query that includes \(k\) grid lists
decreases the active count by at least \(k\).
Always following the larger child attains equality,
so the exact maximum after the pooled root through
grid isolation is \(n-1\) list appearances, for any
such binary tree. The physical descent uses at most
\(B-1\) rows during height selection and \(s+1\)
during address selection. Thus the root has at most
\(4nB\) endpoint terms, and the full path has at
most \(4(2nB+s)\). This counts repeated uses of
an input even when its list is cached.

Use the [same \(H,f,e\)](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheel.md) as for one
draw. Independent grids give a prime somewhere
with probability at least \(1-(1-H)^n\). Charge any
false mark or exceptional prime on any grid, including
unvisited branches. On the remaining event the
chosen bit locates a prime if the root word is nonzero.
A conservative floor is
\[
   \rho\{1-(1-H)^n-n(f+e)\}
       -.002-n(2^{-99}+2^{-128}).
\]
No within-grid independence is used. The [replay](quadratic_line_radius_strip_singular_grid_cmspinoddeisbundle.py)
skips to the continuous crossing with the false
marks omitted and checks the preceding integer
by outward-rounded arithmetic. All tested crossings
use the .505 threshold before implementation losses.

## Prices

| Root bits | Cap | \(s,b\) | Grids | Calls | Peak endpoint terms | Path endpoint terms | Conditional floor, down |
|---:|---:|---|---:|---:|---:|---:|---:|
| 2 | 256 | 14,4 | 186 | 28 | 11,904 | 23,864 | .50302312 |
| 2 | 4,096 | 13,3 | 463 | 27 | 14,816 | 29,684 | .50313538 |
| 4 | 256 or 4,096 | 13,4 | 183 | 27 | 11,712 | 23,476 | .50306662 |
| 8 | 59 | 19,5 | 59 | 32 | 7,552 | 15,180 | .50319918 |
| 8 | 256 or 4,096 | 15,3 | 118 | **27** | 3,776 | 7,612 | .50390898 |
| 16 | 59 | 20,4 | 59 | 32 | 3,776 | 7,632 | .50493255 |
| 16 | 256 or 4,096 | 14,4 | 117 | 27 | 7,488 | 15,032 | .50330764 |
| 50 | 59 | 20,4 | 59 | 32 | 3,776 | 7,632 | .50494028 |
| 50 | 256 or 4,096 | 14,4 | 117 | 27 | 7,488 | 15,032 | .50331535 |

A single one-bit root cannot meet .505 by this
bound. Two and four bits fail at cap 59. The
original \(s=16,b=8\) shape at 59 grids gives
.50337495 with 32 calls and 120,896 endpoint
terms. Minimizing endpoint count directly for
eight bits gives \(s=20,b=1,n=68\), 30 calls,
544 peak terms and 1,168 in all, with .50422305.
These workloads illustrate how cost can change
even at similar read counts.

The 27-call eight-bit result returns 34 bits
and takes 26,135,914,568 independent input bits.
Its 118 draws each require the full wheel setup
and long oriented root. The eight-bit constant
term, seven grid subset calls and 19 physical
child calls together must fit 180.70372–203.84772
T4-days after the same reserve, setup, proof and
independent replay. Equal cost would allow
578,251–652,312 seconds per call. The first read
alone includes all 118 shifts. Every endpoint
shift, intermediate, retry and validation remains
chargeable. There is no production timing.

**Rank refinement after the sweep.** All 256
upper slice counts at the 118-grid choice lie
between 123,248 and 130,158. Hence every grid
has fewer than \(2^{17}\) selected tags. Bisect
a contiguous list of retained physical slots
in row and signed address order. Its intersection
with each original signed interval is still an
interval apart from holes at three, where the
coefficient vanishes. Keep the original field
powers and \(D_0\) while adjusting the endpoints.
This needs at most 17 physical calls after the
seven grid decisions, or **25 calls** with the
root. It may touch all eight rows at each stage.
A rank list does not need to be materialized:
count eligible residues in each interval and
select their endpoints by division by three.
This refinement leaves the probability unchanged
and lies outside the registered prefix sweep.

## Replay and independent price

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_singular_grid_cmspinoddeisbundle.py
~~~

Across 80 batches with duplicate starts the
literal shifted coefficient agreed with 3,880
direct sums, with 281 bit descents and 13 zero
roots. Equal multipliers cancelled the duplicated
pair each time. Independent weights detected the
pair 49 times. Applying the first shift to every
grid changed 55 roots. The following 55-place
arithmetic with the looser inert upper and degree
loss \(2^{-31}\) gives .50095463 at 117 draws
and .50390897 at 118 draws. The two replays
and independent check together used 1.82 M4 CPU
seconds, 1.88 summed wall, 34,390,016 bytes peak RSS.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B - <<'PY'
from decimal import Decimal as D, getcontext, ROUND_CEILING, ROUND_FLOOR
getcontext().prec=55
K, q, bands = 166490646, 2**15, 8
sieve = 2*(D('1.197660572')/(D('.6232')*D('.6931')/2*51899960))**2
split = inert = D(1)
seen = 0
for p in range(5,65537,2):
    if any(p % v == 0 for v in range(3,int(p**.5)+1,2)):
        continue
    if p%8 in (1,7):
        split *= (1-D(1)/p)**2
    elif p<=1024:
        inert *= 1-D(1)/p**2
    else:
        continue
    seen += 1
delta = split*inert
print("Wheel factors, densities",seen,float(delta),float(split))
sizes = [0]*256
for j in range(2048):
    lo = D(1)/4+3*D(j)/8192
    hi = lo+3*D(1)/8192
    inside = (q*max(D(0),2*lo**2-1).sqrt()).to_integral_value(rounding=ROUND_FLOOR)
    outside = (q*min(hi,(2*hi**2-D('.125')).sqrt())).to_integral_value(rounding=ROUND_CEILING)
    sizes[j%256] += 2*((2*int(outside-inside)+2)//3)
pair = sieve*(D(65537)/65536/split)**2*sum(m*(m-1) for m in sizes)/256+D(2)**-256
first = (1-D(2)**-256)*7*(q*bands)/(8*K*D('.693147181')*delta)
late = 7*D(q*bands)*D('.00000354')/(4*(2*K-325)*D('.693147180')*delta)+D(2)**-96
r = 1+int(pair/first)
hit = (2*r*first-pair)/(r*(r+1))
print("Range, r, first, pair, hit, late",min(sizes),max(sizes),r,*map(float,(first,pair,hit,late)))
rho = (1-D(2)**-8)*(1-D(2)**-31)
for n in (117,118):
    loss = D('.002')+n*(D(2)**-99+D(2)**-128)
    floor = rho*(1-(1-hit)**n-n*(late+D(2)**-220))-loss
    print(n,float(floor))
    assert (floor>D('.503')) == (n==118)
PY
~~~
