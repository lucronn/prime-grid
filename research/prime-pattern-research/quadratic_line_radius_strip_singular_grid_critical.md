# Computing an entire critical signed row from a small one

## Protocol · 2026-12-19

Use the fixed-sign uncolored [shift law](quadratic_line_radius_strip_singular_grid_transient.md).
Predict that, for \(W=2^{s-3}\ge16\) and
\(0<c<W/4\), the two signed words at \(k=W-c\)
are **two copies each** of the corresponding
words at width \(W/2\), \(k'=W/2-c\).
Apply the identity twice at the original width
before reducing the modulus. At fixed \(c\)
this could recover every raw signed dyadic
class without computing the long row.

* Use the exponent \(i\) with \(9^i=w^2\bmod8W\).
  Compare the projected uncolored update with
  exact path enumeration through \(k=14\) and a
  separate mod-nine update at small widths.
  Check all positive \(c<W/4\) at widths
  16 through 128 and fresh 256 and 512.
  Include the wrong displacement and test the
  first failure outside the stated domain.
* Extract all \(1\le c\le127\) at
  \(W=2^{29},2^{30}\) from width 256.
  Require prime \(n=2k+1\) by trial division
  for exact-order claims. Count every odd signed
  square cell, subtracting the actual proper
  height-one lift. Record all signs with odd
  \(w^2=1\bmod8W\) and the number where
  \(n+2\) is also prime. Seek two or more
  prime heights with a forced minus-one class
  at 32 bits. Prove an in-band count and price
  both depths using the sparse proof, keeping
  only the heights supported by the price.
* Challenge descent from a **single** odd signed
  cell to the seven complete endpoints at \(s=k\).
  Test every such minus-one class on every
  selected prime height. Keep every unresolved
  endpoint. Require a simple divisor and
  nonsquare cofactor through the existing small
  wheel to certify absence of ordinary marks.
  Reject unconditional preservation on any
  wholly in-band counterexample. No large powers,
  subsampling, accelerator or fitted model.

## Collapse and exact-order correction

At width \(W=4s\), apply the [uncolored transient law](quadratic_line_radius_strip_singular_grid_transient.md)
at \(K=W-c\) and \(K-s\). For \(0<c<W/4\) both
parameters are at least \(W/2+1\). Working modulo
\(z^W=Y^W+1,\ z=Y+1\), the product of the two multipliers is
\[
 (Y^s+Y^{2s})^2=1+Y^{W/2}=z^{W/2}.
\]
It kills multiples of \(z^{W/2}\), so it needs only
the earlier word modulo \(z^{W/2}\). The square exponent
coordinate is compatible on reduction. Hence for either
physical sign the full word at \(W-c\) is two copies of
the half-width word at \(W/2-c\). For \(1\le c\le127\)
this reaches width 256, since the last application is
at 512. The [independent proof](quadratic_line_radius_strip_singular_grid_critical_check.md)
strengthens the range to \(3c<W\) by improving the signed
error on the terminal image. This stronger range was
derived after the finite tests.

At \(n=2(W-c)+1\) prime, delete the sole proper trace
lift, from height one. It has core seven, retains its
mark since \(n>7\), and has square nine modulo 16.
If the repeated raw words have combined weight \(h\)
and the cell of the lift has bit \(e\), the exact-order
weight is \(h+1-2e\). Determine \(e\) from the trace
\(V_n(1,2)\) modulo \(12\cdot256\). Only the repeated
cell index modulo 256 and the physical sign are needed.
The first attempt used modulus 1024, which did not carry
the residue at three and failed the sign assertion.
The corrected run and the independent arithmetic agree.

## Results and challenge to descent

The [primary replay](quadratic_line_radius_strip_singular_grid_critical.py) used the
scale \(c_{\rm tree}\), base nine, and the sign from odd
path bits. Direct integer paths agreed through \(k=14\)
and the three-color update agreed through width 64.
For widths 16, 32, 64, 128, 256 and 512, doubling passed
all 246 interior comparisons, with 246 failures using
the wrong height. The first failures outside the protocol
range were at \(c=6,11,22,43,86,171\), respectively.
The [second replay](quadratic_line_radius_strip_singular_grid_critical_check.py) uses
scale \(b_{\rm tree}\), base five and the terminal residues
at three. It independently recovered the two large counts
including the actual trace correction. The prime heights
were checked by trial division.

| Square precision | Prime heights | Odd exact-order signed cells | Odd signed square-one cells | Heights among these | Also prime \(n+2\), by cell |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 32 bits | 11 | 5,804,916,735 | 10 | 7 | 2 |
| 33 bits | 12 | 12,448,694,274 | 13 | 10 | 0 |

The odd square-one offsets and signs at 32 bits were
\(18^\pm,42^+,53^-,54^\pm,68^\pm,87^+,102^+\).
Only \(54^\pm\) gave \(n+2\) prime. At 33 bits they
were \(1^-,31^+,35^-,43^\pm,50^-,53^-,76^+,86^\pm,113^-,125^\pm\).
The margins \(2n_{\min}-n_{\max}+2-2L\) are 409,355,841
and 1,483,097,539 at \(L=332192807\). The [near-root
bound](quadratic_line_radius_strip_singular_grid_order.md)
permits at most one off-size position in each group.
Thus at least nine and twelve of the signed square-one
cells respectively are wholly in band and odd. More
generally subtracting one from each full count gives
a lower bound on the number of distinct in-band marked
cores, by uniqueness at fixed height and exact order.
These labels may include nontrivial squares.

For each selected sign intersect with \(w^2=1\bmod2^k\).
Before the sign, the seven possible positive addresses
are \(w=t2^{k-1}\pm1,\ 0\le t\le5,\ (w,6)=1\), retaining
only positive values. They exhaust the range since
\(w<2^{k+1}\sqrt2\). The [endpoint witness](quadratic_line_radius_strip_singular_grid_quartet.py)
finds \(p\le2^{16}\) of valuation one and an auxiliary
prime \(\ell\le257\) at which \(pN\) is a nonsquare.
This proves that \(N/p\) is not a square, hence the
ordinary mark vanishes. An unsuccessful check leaves
the address open.

| Bits | Addresses checked | Open | Completely empty signed lists | Offsets and signs of those lists |
| ---: | ---: | ---: | ---: | --- |
| 32 | 34 | 8 | 3 | \(18^+,68^+,87^+\) |
| 33 | 47 | 7 | 8 | \(1^-,31^+,43^+,76^+,86^\pm,125^\pm\) |

At least **two** and **seven** empty lists respectively
come from entirely in-band odd individual cells. This
disproves direct descent even after isolating a single
signed coarse cell. It leaves open intermediate depths
and the larger [sparse family](quadratic_line_radius_strip_singular_grid_sparseproof.md).
At \(W_{\rm sparse}=1024\) the proof plus replay budget
for a prime found in that family uses \(2(2k+20000)\)
square equivalents and as many linear operations. At the
largest heights this projects to 166.28–191.14 and
332.56–382.27 T4-days, respectively, even holding the
6.6899224 ms square price fixed and varying linear work
from 0 to 1 ms. The 33-bit case exceeds the year after
the 75-day reserve. Neither estimate buys localization.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_singular_grid_critical.py
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_critical_check.py
~~~

The failed and corrected primary runs used .36 and
1.04 M4 CPU seconds, 1.44 summed wall seconds and peak
RSS 39,518,208 bytes. The independent run used .18 CPU,
.19 wall seconds and peak RSS 21,250,048 bytes.
