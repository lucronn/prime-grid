# Half-scaled odd rows in the eight-term square

## Local arithmetic check · December 21, 2026

The [alternating transform](gfn_skip_layers.md) finishes each
sibling octet modulo \(X^8-w\) or \(X^8+w\). Every off-diagonal
pair contributes twice. A diagonal has even degree even after
wrapping by eight. Thus every term of rows 1, 3, 5 and 7 has
a factor of two. Form these rows by taking each unordered pair
once, then apply the same signed Montgomery finish. In the
negative sibling keep the output half fold on the four even
rows only. Keep all sixteen input half folds.

For odd row k this gives \(C_k/(2R)\) in the field, with
\(C_k\) the ordinary coefficient and \(R=2^{32}\). The
two sibling results have the same scale for each k. Every
remaining butterfly pairs degrees separated by a multiple
of eight. Thus all subsequent linear combinations preserve
the scale. In the final inverse column multiply the
[two scaled constants](gfn_skip_root_lift.md) by two in
the field for odd degrees only. Re-encode the resulting
constants with nearest rounding. The two output halves have
the same parity, given by the low bit of the physical output
index. This argument applies to the mathematical residue.
The final signed representative can change.

## Range certificate

Let x be the folded input bound from the [signed range
check](gfn_skip_layers.md#signed-range-certificate) and set
\(z=\lfloor(qR/2+x\lfloor q/2\rfloor)/R\rfloor\).
Each row k has \(k+1\) ordinary ordered terms and \(7-k\)
wrapped terms. For odd k, the magnitude of every partial
accumulator is bounded by

\[
 B_k=((k+1)x^2+(7-k)xz)/2.
\]

The correction in the signed finish has magnitude at most
\(R/2\), giving the raw bound
\(T_k=\lfloor(B_k+qR/2)/R\rfloor\). Thus either the raw
sum or difference has magnitude at most \(2T_k\). The
[replay](gfn_skip_middle_cut.py) computes these maxima over
all eleven fields. The even rows use the original recurrence.

| Rows | Partial magnitude | Raw magnitude | Join magnitude |
| --- | ---: | ---: | ---: |
| Even | 2,799,295,414,575,930,081 | 1,203,574,873 | 1,770,330,202 |
| Odd | 1,383,247,522,218,197,601 | 873,875,531 | 1,747,751,062 |

Both joins stay below \(2^{31}\), qualifying for the same
next-layer bound. The final scaled constants need their own
carry and signed range verification.

## Checks and cost

* Over 132 field and root combinations, 5,016 pairs of
  sibling inputs passed 80,256 literal ordered coefficient
  checks and 40,128 signed join checks.
* A two-level inverse with delayed compensation recovered
  all 4,224 coefficients of 132 direct 32-term squares
  modulo \(X^{32}+1\). Removing the compensation damaged
  the odd rows in every square.
* With full-scale products and the negative output fold
  omitted, all eight rows have explicit overflow witnesses
  at \(q=1{,}103{,}626{,}241,\ w=356{,}961{,}072\). The
  [witness pairs](gfn_skip_middle_cut.py) are legal inputs
  to the local final split. The smallest overflowing sum
  among those eight is 2,175,688,315.

Across the siblings this removes 32 uses of a doubled
operand. Counting each distinct doubled input once reduces
seven to six per sibling, since only x6 loses all doubled
uses. Four fewer output half folds at three operations
each and two fewer doubles give a nominal 14 operations
per middle thread. At 45,056 warp visits this projects
630,784 fewer issue visits before compiler scheduling and
the extra inverse constant selection. Native instruction
counts, occupancy, the full signed exit and elapsed savings
require separate checks.
