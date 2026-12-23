# Fifteen-term squares using scalar and quadratic evaluations

## Protocol before testing the maps · December 21, 2026

The [quadratic inventory](gfn_discovery_odd_check.md) found
a 12-field, 15-term alternative with a product allowance of
7.25 / 9.4444 ordinary products per field word at the two
wide prices. That comparison gave both linear maps for free.
Price a signed \(3\times5\) transform in the 15-term algebra.

A design pilot found that the largest twelve narrow fields
with \(p=-1\bmod 15\) have only 357.2774 product bits,
below the ideal minimum 357.7642. Admit also \(p=11\bmod15\)
when two is a fifth power. Freeze the largest twelve at
\(p\le1103626241,\ p=1\bmod 2^{18}\). The pilot found
358.3845 bits. Require verified roots, all mixed quadratic
coordinates, the guard inventory and a separate supply check.

* Test all 15 unit and 105 pair vectors per field, the two
  signed extremes, 15 cyclic shifts of a mixed extreme and
  32 random vectors with Random(202612220419). Compare the
  encoded square to multiplication modulo \(z^{15}-2\)
  and every forward evaluation to a separate direct sum.
  Check the inverse and root scaling, and reject a missing
  twist, cubic sign and fifth-root sign. Count all constant
  products for both directions, including each sine map.
* Price these maps and the quadratic squares against the
  [common product tariff](gfn_discovery_odd_price.md) at both
  wide prices. Charge unfused twists, a separate fused carry
  estimate if available, and the screen penalties at the
  qualifying exponent. Quantify remaining range corrections
  and additions. Treat the product proxy as a gate for
  further analysis only. Use one low-priority M4 thread,
  no device work and no target primality labels.

## Follow-up after the modular replay

All twelve fields passed the 169-vector panel. The fused
result could save 2.73% / 4.43% in the product model.
Challenge the gain before further device development.

* At k = 19 use the [strip sensitivity](gfn_discovery_odd_price.md#equal-odds-sensitivity)
  at both densities and prices. Grant the entire compatible
  fraction \(8/15\) as the per-position cost. Compare with
  the actual seed-work ratio \(23856/15364\) times that
  fraction and with twice as fast compatible positions.
  Check the threshold for any gain at either fixed or
  optimized depth, and a per-word break-even penalty at
  the nominal compatible fee. Keep these extrapolations
  conditional on the stated laws.
* Check whether the same product count can use centered
  signed words in every terminal operation. Bound input
  additions, subtractions, fixed multiplies, the exceptional
  triple and the two wide products per quadratic. Compute
  the addition work for a concrete, always-recentered path.
  Compare with the old terminal as a sensitivity. Include
  the cost of inserting and removing the twist at both
  boundaries. An unpriced conversion, infeasible screen
  or failed arithmetic check prevents a time credit.
