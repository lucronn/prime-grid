# Full signed 32-bit cells via the transient at two heights

## Protocol · 2026-12-19

The smallest mask from the previous ordinary
transfer left eight parents. Use the [transient
relation](quadratic_line_radius_strip_singular_grid_transient.md)
on the trivial cubic character with the physical
sign fixed. At width \(W=2^{29},s=W/4\), heights
\(n=2k+1\) and \(n+2s\), predict
\[
 C_{k+s}(i)=C_k(i)+C_k(i+s)
\]
for whole signed words, \(k+s\ge7W/8+2\).
The lower row repeats across displacement \(2s\).
Use a stronger cutoff only if proved. The goal
is an odd collection of complete cells at depth
32 with **no ignored intervening bits**, all
heights above the size limit and below \(2W\).
Require a genuine improvement over combining
the old 31-bit answers. Price only the subset
for which a proof path is available.

* Try paired bases 61 and 73, or 59 and 71.
  Each pair agrees modulo twelve. For each
  \(d\), \(q\) prime with \(q\ne7\bmod24\),
  use \(dq\) and prime \(dq+2s\), choosing
  \(q\) so every earlier \(k\) clears the
  cutoff. Cross-check all four square classes
  indexed by \(0,s,2s,3s\) via direct small
  traces at two and signs at three. Recover
  parities after deleting **all** proper lifts.
  Compare with the previously known split into
  31-bit parents. Require a fresh constraint
  on their unknown children despite allowing
  every permutation and every projection from
  the ordinary transfer.
* Count marks on **all** small seeds with
  \(w^2=1\bmod2^{30}\) by complete factorization
  at each base. Determine which choices of
  \(q\bmod24\) give an odd answer using the
  late minus-one cell and the two earlier
  cells including minus one. Prefer the first
  listed pair if both work. Scan up to 30,000
  integers from the minimum allowed by
  \(2L+4096\) and the transient cutoff. Require
  five distinct quadruples with positive size
  margins in all four families before taking
  an in-band conclusion. If neither pair works,
  record the reason before changing offsets.
* Use tiny direct signed recurrences and the
  exact-order correction with all early sign
  flips. Preserve the digit and proof burden,
  no high powers or cloud.

## Obtaining the six complete cells

At height \(n=2k+1\) take \(N=2^{n+2}-w^2>0\),
\(w>0,\ (w,6)=1\). Use \(\chi(w)=+1\) on \(\pm1\bmod12\)
and \(-1\) otherwise. The coefficient at \(i\) counts
\(\tau(N)/2\bmod2\) in the entire class
\(w^2=9^i\bmod8W\) for a fixed sign. An ordinary
mark can be a prime times a nontrivial square.

Put \(K=k+s,\ s=W/4\). The [two-height proof](quadratic_line_radius_strip_singular_grid_transient.md)
gives \(U_K=(Y^s+Y^{2s})U_k\) at width \(W\) as soon
as \(K\ge W/2+1\). At \(K\ge3W/4+1\), \(U_k\) is
divisible by \(z^{W/2}=1+Y^{2s}\) by the signed
moment order. Its two halves therefore agree, so
\[
 U_K(i)=U_k(i-s)+U_k(i-2s)=U_k(i+s)+U_k(i).
\]
The protocol used the stricter \(K\ge7W/8+2\).
Use \(i=0\) and \(G=2s=268435456\). For each of
\(d=61,73\), take the two early cells at \(dq\)
and one late cell at \(dq+G\). The six raw parities
sum to zero. At each base choose physical sign
\(\rho(d)y,\ \rho(m)=(-1)^{\lfloor m/4\rfloor}\),
where \(y=\pm1\) is the common source sign.

For the [exact-order correction](quadratic_line_radius_strip_singular_grid_order.md),
the lift from one has square nine modulo 16 throughout
and misses all selected classes. At the prime late
heights that is the only proper lift. At \(dq\) the
other two proper slices come from \(d,q\), disjoint
in the query because their intersection has order one.
All three prime multipliers avoid seven modulo 24, so
the mark is preserved. At the precision used here
odd powering multiplies the square exponent by the
multiplier, while the trace recurrence modulo 12
multiplies the sign by \(\rho\). Both bases are one
modulo four. Thus the \(q\)-source at \(0,s\) and sign
\(y\) is identical on both sides and cancels exactly.

All remaining contributions come from the two small
\(d\)-rows. Since \(9^s=1+2^{30}\bmod2^{32}\), enumerate
\(w^2=1\bmod2^{30}\) there and write \(w^2=9^{sj}\)
at full precision, \(0\le j<4\). A marked seed contributes
when \(jq=0,1\bmod4\), to \(y=\chi(w)\rho(q)\rho(d)\).
The table gives the surviving pairs after parity reduction.

| \(d\) | Positions | Marks | Odd \((j,\chi)\) |
| ---: | ---: | ---: | --- |
| 61 | 7 | 1 | \(1-\) |
| 73 | 483 | 38 | \(0-,0+,1-,1+,2+,3+\) |
| 59 | 3 | 1 | \(0+\) |
| 71 | 242 | 14 | \(0-,0+,1+,3+\) |

The 59 and 71 alternative gives an even answer for all
admissible residues \(5,11,17,23\bmod24\). The 61 and
73 pair gives a single odd source sign, respectively
\(+,-,-\) at \(1,13,19\bmod24\). The odd query contains
all intervening bits in each of its six cells. It is
additional information even with all smaller dyadic
parents and the old ordinary transfer given. In that
formal data, adding \(z^{W-1}=\sum_{i<W}Y^i\) to a
single late channel preserves every proper lower width
and every earlier truncation bound since \(K<W-1\) here,
but flips the requested late coefficient. The new
transient identity forbids that change.

## Actual heights and cost

Starting at 11,001,454 the first 20,158 integers gave
five prime triples \(q,61q+G,73q+G\) with the specified
residues. Each row gives one odd exact-order collection.

| \(q\) | \(61q\) | \(61q+G\) | \(73q\) | \(73q+G\) | Signs at 61,73 |
| ---: | ---: | ---: | ---: | ---: | --- |
| 11006761 | 671412421 | 939847877 | 803493553 | 1071929009 | −,+ |
| 11007901 | 671481961 | 939917417 | 803576773 | 1072012229 | +,− |
| 11018377 | 672120997 | 940556453 | 804341521 | 1072776977 | −,+ |
| 11020621 | 672257881 | 940693337 | 804505333 | 1072940789 | +,− |
| 11021611 | 672318271 | 940753727 | 804577603 | 1073013059 | +,− |

At \(L=332192807\), the four ranges have respective
margins \(2n_{\min}-n_{\max}+2-2L\) of 6,120,959,
274,556,415, 138,023,891 and 406,459,347 bits.
This leaves at least one whole collection in band.
Combining the two shifted ranges still gives margin
142,297,083. At most one label per resulting group can
fall below \(2^L\) by the near-root argument. Thus
**at least two** of the five collections are intact.
All heights are distinct and exceed 477,775,663. Every
forced mark has a distinct prime core above \(2^{54}\).

For fixed sign, even one allowed progression of \(w\)
has spacing at most \(12\cdot2^{31}\), and both signed
representatives of the square class occur. The first
range alone gives more than \(2^{335706176}\) positions
per cell. The price below applies to the [sparse subtype](quadratic_line_radius_strip_singular_grid_sparseproof.md)
inside **index zero** at \(W_{\rm sparse}=1024\).
The positive and negative signs each include three
tags. No sparse position in the index \(s\) cell can
meet the deeper square-one condition.

| Base | Height offset | Projected proof and replay in T4-days | Days left after 75 reserve |
| ---: | ---: | ---: | ---: |
| 61 | 0 | 104.12–119.68 | 170.32–185.88 |
| 61 | 268435456 | 145.69–167.46 | 122.54–144.31 |
| 73 | 0 | 124.60–143.22 | 146.78–165.40 |
| 73 | 268435456 | 166.17–191.01 | 98.99–123.83 |

These use \(2(2k+20000)\) operations of each kind
at the largest \(k\) of each range, 6.6899224 ms per
square equivalent and 0–1 ms per linear operation.
The fixed rate at larger sizes is optimistic. Neither
the identity nor the seed prices locate a position,
remove a square cofactor or imply higher prime yield.

## Replays

The [main replay](quadratic_line_radius_strip_singular_grid_step32.py) verified
5,824 small signed cells at widths 32, 64 and 128.
Omitting the shift failed on 2,828. It also checked the
four square bins and both signs under both trace maps.
The [independent check](quadratic_line_radius_strip_singular_grid_step32_check.py)
used trial division for the prime progression, a direct
modulo-12 recurrence, and the integer offset of the square
from one in units of \(2^{30}\). It recovered the same
five triples and all 39 marked seeds at 61 and 73 as
Lucas-certified primes. No marked composite occurred
on these two seed lists.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_singular_grid_step32.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_singular_grid_step32_check.py
~~~

The seed probe, primary run and grouped-margin replay
used .58, 1.06 and .98 M4 CPU seconds, 2.74 summed
wall seconds and peak RSS 49,545,216 bytes. The
independent check including its probe used .37 CPU,
.40 wall seconds and peak RSS 28,901,376 bytes.
