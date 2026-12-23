# Overlapping child masks after subtracting all parent data

## Protocol · 2026-12-19

Test whether combining the [folded relations](quadratic_line_radius_strip_singular_grid_fold.md)
on the same unknowns recovers one individual
32-bit quartet. Give every method all 31-bit
parent parities, each orientation, all odd
index substitutions and all masks from the
available precision, including non-dyadic
Pascal cuts. Grant the whole ordinary line
as an optimistic comparison. Separate an
identity valid for these formal equations
from claims about the actual arithmetic labels.

* For an \(R\)-parent word with precision \(t\)
  on its high plane, predict exact rank
  \(\lfloor t/\Delta\rfloor\) for all equations
  supported on a single residue modulo any
  dyadic \(\Delta\mid R\), after eliminating
  every other parent. Test each \(t\) through
  width 16 and fresh 32 and 64 by Gaussian
  elimination. Compare odd substitutions and
  translates on full masks, and tensor lifts
  to smaller residue blocks. Reject on one
  failure. Test the incorrectly optimistic
  rank from simply restricting a basis.
* Use the five \(q\)'s from the original
  \(61,67\) quartets at \(R=2^{28}\).
  Predict the original eight parents have
  rank one after all overlaps. On the enlarged
  set of sixteen multiples of \(2^{24}\), predict
  **three** independent checks, one more than
  the disjoint folds. Compute every resulting
  nonzero right-hand side from the actual
  complete seed lists, including lower-order
  trace deletion. Check intersections with
  permutations, tag changes, all orientations
  and direct small words. Test whether an
  individual parent can be recovered or the
  number of marks forced is increased.
* Compare with the independent negative
  [endpoint controls](quadratic_line_radius_strip_singular_grid_quartet.md).
  Explicitly price the correction, supply and
  remaining ambiguity. Use one low-priority
  process and only small integer residues.

## Rank on a prescribed support

Put \(Y=1+z\), \(R=2^r\). Write \(C_i,D_i\) for the
early and late raw coefficients at width \(2R\) in one
normalized signed channel. The [fold proof](quadratic_line_radius_strip_singular_grid_fold.md)
gives
\[
 H_i=C_i+D_{i+R}=C_{i+R}+D_i,\qquad
 z^t\mid\sum_{i<R} H_i Y^i,\qquad
 t=\min(R/2,k-1-R).
\]
These are precisely the checks with masks in the span of
\(M_j(i)=\binom ij\bmod2,\ 0\le j<t\). Odd powering and
translations preserve the ideal since \(Y^a+1\) has order
one for odd \(a\) and \(Y^b\) is a unit. A carry across
the half-width just interchanges the two orientations.

Let \(\Delta\mid R\) and keep \(i=b\bmod\Delta\). Every
mask **supported** there is the low-bit indicator for \(b\)
times a unique linear combination of \(M_j(\lfloor i/\Delta\rfloor)\).
Indeed Lucas turns \(M_j\) into the monomial on the set bits
of \(j\), giving a basis. The indicator is a product of low
bits or their complements and has leading index \(\Delta-1\).
For each compressed monomial the largest resulting index is
\((j+1)\Delta-1\), with coefficient one. The leading indices
cannot cancel. Keeping them below \(t\) gives exactly
\(\lfloor t/\Delta\rfloor\) independent checks after eliminating
the unwanted parents. Simply restricting all masks to the
requested positions would set unknown terms outside them to zero.

At \(R=4,8,16,32,64\), elimination verified all 10,788 ranks.
Restriction gave 10,024 wrong ranks. All 5,456 substitution
checks agreed. At \(R=16,32,64\) the six raw channels passed
4,200 individual moment comparisons. The next moment failed
152 times.

## Applying the checks to the same children

Use \(R=2^{28},\ \Delta=2^{24}\) and the five multipliers
of the [61 and 67 quartets](quadratic_line_radius_strip_singular_grid_quartet.md).
For each base \(d\) take indices \(d\Delta j\bmod 2R\) and
\(d\Delta(j+16)\) at heights \(dq,dq+R/2\) respectively.
Use tags \(x_d(y),25x_d(y)\). Here \(0\le j<16\) and
\(y\) is one of the six source tags. The common precision is
set by \(k=(61q-1)/2\). It gives one check on the old eight
even parents and three on all sixteen. In compressed coordinates
the three masks are the constant and the low two individual bits.

For either orientation the unknown lift from \(q\) appears
twice in the same normalized bin, since the dyadic square
exponent multiplies by \(d\) and the trace gives \(x_d(y)\).
The height-one lift misses every bin modulo 16. At the two
shifted prime heights this is the only proper lift. What remains
to subtract is the lift from each \(d\) by \(q\). Odd powering
forces \(w^2=1\bmod 8\Delta\) on these seeds. Complete
factorization gave 5 marks on 61 positions at 61, and 47 on
483 at 67. Evaluate the two traces modulo \(9\cdot16R\),
invert the tag and index maps, and XOR the resulting lists.
This supplies the right sides for all masks. The high of
the two bit checks, the extra one beyond two disjoint folds,
was odd for 14 of the 30 tag and multiplier pairs.

Let \(x_j\) be the first orientation after this correction
and \(p_j\) the known parent parity. The other orientation is
\(x_j+p_j\) in the binary field. For each mask sum and value
of \(x_0\) retain the least integer cost
\(\sum_j(x_j+(x_j\mathbin{\rm XOR}p_j))\) in a dynamic
program over the sixteen positions. Both choices of \(x_0\)
were feasible in all 30 cases. In 25 the minimum costs differed.
The summed unconstrained minimum was **200**, exactly the
number of odd parents, including 130 on the original eight.
The old fixed orientations each again gave 17 odd answers.
The three possible losses at the size cutoff therefore leave
at least 197 disjoint odd parent collections in band. The
extra equation increases the rank without increasing this
lower bound on the number of distinct marked cores.

Even granting the full ordinary component, the independent
truncation errors still allow the perturbation
\[
 Y^i z^{3R/2}=Y^i(1+Y^{R/2})(1+Y^R)
\]
on one early tag. It preserves every lower parent, and its
order exceeds the early transient precisions here, including
the unsigned one. It flips the two child choices at parents
\(i,i+R/2\). Thus the truncation constraints alone permit
both answers at the requested parent. This is a statement about
the available linear data. The [coupled transient law](quadratic_line_radius_strip_singular_grid_transient.md)
adds information beyond independent truncation errors.

The correction used 544 small positions. Every 32-bit cell
still contains more than \(2^{332467746}\) possible positions,
and the [empty endpoint controls](quadratic_line_radius_strip_singular_grid_quartet.md)
rule out unconditional descent. At index zero the more restrictive
[sparse proof](quadratic_line_radius_strip_singular_grid_sparseproof.md)
would cost 102.97–133.94 T4-days including replay across the four
height ranges, assuming the same square price throughout.
A method to find a prime in that subset remains open.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_singular_grid_mesh.py
~~~

The [replay](quadratic_line_radius_strip_singular_grid_mesh.py) used .56 M4 CPU
seconds, .60 wall seconds and 49,512,448 bytes peak RSS.
