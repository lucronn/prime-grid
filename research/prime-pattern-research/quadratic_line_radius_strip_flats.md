# Twenty-five binary replies using affine subspaces

## Construction · 2026-12-18

Use five independent [screened cubes](quadratic_line_radius_strip_cube.md)
with \(n=2^{20},m=2^{11}\). Assume the same lower core prime fraction
\(.87/2^{23}\). Target a half-odds floor after all debits. Compare six,
eleven and twelve detection bits. For index \(i\) use its 20 binary digits.
Each row asks for the parity of the markers on a set of array-index pairs.

* Rows 1–3 are the coordinates of the XOR of the five period-seven
  [detection words](quadratic_line_radius_strip_bits.md). In each array use
  tags \(a\beta^i\), with independent uniform nonzero \(a\) in the field
  modulo \(x^3+x+1\) and \(\beta=x\).
* For rows 4–6 the five participation masks, low bit first, are
  \(5,3,2,1,1\). Each participating array supplies a random affine
  hyperplane of indices.
* For each row \(j=7,\ldots,12\), arrays four and five each supply a
  random affine subspace of codimension \(j-4\). All subspaces are
  independent. Use uniform full-rank binary equations and uniform offsets.

Stop at the first odd row. Its size is at most \(2^{25-j}\). Indeed the
first three rows each have at most \(20(\lfloor n/7\rfloor+1)\) taps,
the next three have \(2n,n,n/2\), and the rest attain the indicated cap.
Ask the parity of the smaller half and retain the odd half until one
position remains. This takes at most \(25-j\) more replies. Count positions
with multiplicities, even for repeated signed labels. Reconstruct the
chosen slot, check the core, prove by the quarter power and repeat independently.

For the fixed signed tape, impose \(L i=c\) by taking the coefficient of
\(\prod e_r\) with each \(e_r^2=0\) in the ordinary cube mask with factors
\[
 \prod_r(1+(1+c_r)e_r)
 \prod_{d=0}^{19}\left(1+w^{-b_d}\prod_r(1+L_{rd}e_r)\right).
\]
Indeed the selected term receives \(\prod_r(1+c_r+(Li)_r)\).
Use the same cyclic period and start as the cube. One can descend by
array, then by free index bits. For periodic rows split by rank in
array-index order, decomposing each index interval into dyadic pieces.

## Probability calculation

First use true flags. In one array let \(K\) count them and write
\(z=n\rho\in[.141285,1.183]\). Use the cube upper bound
\(U=.00000275\), different-vertex pair cap \(J=\rho(\rho+.0000077(U-\rho))\)
and same-vertex cap \(U\rho\). Sum these caps over all pairs to get \(B\),
and over equal-tag pairs to get \(C\). The latter use balanced counts
modulo seven globally and within each vertex since \(m\) is a unit modulo
seven. The [rational replay](quadratic_line_radius_strip_flats.py) checks
the rounded constants, including a total debit of .000326.

For each Walsh character of rows 4 onward and each array, put
\(t=\prod_i t_i,\ t_i=1-2f_i\), over its active subspaces of fractions
\(f_i\). This is the expected sign at one site. At two different sites it is
\(u=\prod_i(t_i^2-(1-t_i^2)/(n-1))\) by affine transitivity on ordered
distinct pairs. Thus \(|u-t^2|\le1/(n-1)\). A half set gives this directly.
Otherwise all factors are nonnegative and telescoping bounds the error by
\((1-t^2)/(n-1)\).

For a zero or nonzero character on rows 1–3, respectively, bound the
expected sign by \(L(t)\) or \(A(t)\) plus \(B/(n-1)\).
\[
 L(t)=1-(1-t)z+(1-t)^2 B,\qquad
 A(t)=1-(1+t/7)z+[1+(2t-t^2)/7]B+8t^2 C/7 .
\]
To see this, charge one minus the sign. A singleton costs \(g=1-t\)
or \(1+t/7\), since the nonzero low character averages to \(-1/7\)
on any nonzero word. A pair costs \(1-u\) for the zero character or
equal tags, and \(1+u/7\) otherwise. Replacing \(u\) by \(t^2\) costs at
most the stated error in expectation. For the zero character apply
\([Y\ \mathrm{odd}]\ge Y-2\binom Y2\) to the count selected by the XOR
of the active masks. For the nonzero character subtract from \(gK\)
the sum over pairs of \(2g\) minus their replacement cost. Each such
subtraction is at least \(g\), so the result is nonpositive for \(K\ge3\).

For \(z\le.16\) actual means are positive by \(1-2z>0\). Both displayed
bounds decrease or stay constant since \(0\le C'\le B'<.161\).
At the low endpoint average
\((\prod L+7\prod A)/8\) over the high characters. Independence and
Walsh inversion give an upper bound on the all-zero chance after adding
\(5B(.16)/(n-1)\), by telescoping factors in \([0,1]\).
Above .16 use only the low rows. Their individual word hit probability
is at least \(h=z-B-C\) by counting singletons and unequal pairs.
Take the lesser endpoint of this concave quadratic. The zero probability
is at most \((1+7\max(1/7,1-8h/7)^5)/8\).

After debits the low-range floors for 6, 11 and 12 rows are .49869921,
.50000187 and **.50001875**. The high-range floor is .52161834.
The calculation assumes the prime density, with no independence assumption
on triples of flags within an array.

## Cost and replay

Draw each field multiplier by rejecting the incomplete block modulo seven
in 16 random bytes. For each of 19 subspaces allow nine draws, packing
\(21s\) bits for codimension \(s\). Rank failure per draw is below
\(2^{s-20}\le2^{-12}\). The extra cap is 1,871 bytes and failure below
\(2^{-100}\). Couple to unrestricted draws and charge this alongside
the cube sampler, composite and edge losses. Including preparation of
the cubes, the random-byte cap is 3,240,457,801. The mean is below
578,262,187 bytes, with fewer than 9,726,304 expected local attempts.

Splitting a row of size \(v\) adds at most \(v-1\) taps, so all prefixes
and descent cost at most 13,182,123 taps over 5,242,880 positions.
With 75 reserve days, 1 ms per position and two 25.722–38.582 day proof
paths the available mean is 735,348–824,242 seconds per parity, or
1.394–1.563 seconds per tap at the cap. Actual acquisition time is open.
No learned model or accelerator run entered this check.

The replay also checks all 50 nonempty proper affine subspaces in three
binary dimensions by size and pair signs. It used .06 CPU seconds,
.08 wall seconds and 15,892,480 bytes RSS.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_flats.py
~~~
