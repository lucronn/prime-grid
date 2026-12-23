# Interior rounding tables for the single-word carry

## Protocol before the new replay · December 21, 2026

The [compact slope](gfn_scale_projection.md) approximates
a floor argument within 4/65536 over the whole strip.
The [overwide examples](gfn_scale_projection_exit.md) use
draws at the edge of the interval. Test independent uniform
midpoints \(U=(j+1/2)/L\), \(L=2^b\), b from 8 through 13.
Use integer 16-bit thresholds, including on refresh.
The objective is to let the private compact plan handle
every step, including the last, while preserving the
original checkpoint format, arithmetic and fault budget.

* Require a rigorous bound below \(2\cdot10^{-11}\)
  per attempt including \(2^{20}+683\) states, both
  directions and all positions. Use \(Q/C^2\ge10953\)
  for the primary 13-bit test. Require an independent
  calculation. For smaller b report the first passing
  integer lower bound on the ratio up to 21,216 under
  the same sufficient test. A preliminary independent
  binomial calculation with a geometric tail indicated
  b=13 might pass at a risk near \(8.1\cdot10^{-12}\).
  Use a separate positive-part second moment calculation
  with a fixed 100-unit offset from the threshold. Include
  a direct Bernstein comparison at the primary point.
  Test finite grids exhaustively on a small instance,
  including both signs and all legal ambiguous outcomes.
* Additionally pair the coordinates at distance \(2^{20}\)
  using the high bits of a uniform 16-bit word and its
  byte swap. The high bytes are independent while the
  low bits overlap. Only distinct pairs use independent
  draws. Test whether the 2 MiB source is supportable on
  the whole strip or requires a restriction. Charge the
  two fixed groups and all cross terms separately. Require
  exact physical marginal counts, a full-width mapping
  check and a control with perfectly correlated draws.
  Raw entropy or table reductions alone earn zero time credit.
* On the compiled [connected fixture](gfn_projection_chain.cpp)
  change the final step of the compact arm to use its
  private carry. Compare every state against integers and
  require the original range, export and redraw, on
  both physical bases. Include the five selected overwide
  or refresh-wrap inputs, two signed inverse conventions,
  fresh independent midpoint and paired draws, full-width
  radix at reduced lengths 32 and 256, 33 mixed and 32
  plain steps and adverse inputs. Run a damaged endpoint
  control. Carry out the tests on one low-priority CPU
  thread without a device allocation. Measure the limit
  of the extra saving from changing the final step against
  the protected transition counts.


## Addition after the first trajectory check

The original multi-step test observed 28 unequal intermediate
digit vectors but zero unequal exits. All trajectories
finished, and the assertion requiring an unequal exit failed.
Retain the original cases and seeds. Add a separate panel at
13 bits, with a singleton first slice, a fresh midpoint
table and a two-step continuation, for all 16 monomials
and both multipliers on each physical input and draw scheme.
The [forced witnesses](gfn_projection_witness.md#ties) at
t=6 and t=2 already have draw one equal to 4 modulo 8.
Require different first exits with both signs of inverse
representatives on both grids. Verify their serialized
exports, continuation and integer residue equivalence.
Use Random(20261221640) for these extra restarts.


## Interior draws close the signed exit

Let \(d=1/L\). Quantize a 16-bit word to the center of
its top b bits. At b=13 the possible stored integers are
4, 12, ..., 65,532. Thus \(d/2\ge4/65536\). Use the
[one-word bound](gfn_scale_projection.md#choosing-the-common-denominator)
on the entire strip, the geometric tail included. It gives
\(|e|< d/2\) for the error in an exact inverse coordinate y.
The smaller [refresh error](gfn_pair_boundary.py) also fits.
With \(r=\{y\}\), the possible residuals are

\[
 w=r-\lfloor r+U+e\rfloor \in \{r,r-1\}.
\]

At zero fraction the floor is always zero. Hence
\(|w|<1\) and the integer output \((CI-S)w\) has magnitude
strictly below \(C+1\), thus at most C. This works on every
clean compact step. The former export cap exceeds C, and
the original two-bit refresh is safe. No wider checkpoint
or extra final square is required. The assumption on the
carry is the unmultiplied clean lift guard \(|c|<.495Q\).
The next calculation bounds the probability of first loss
of this guard for inputs frozen before drawing.

### Independent pairs

Write Y for w at zero error. The chance of subtracting
one is the nearest multiple of d to r, so
\(|EY|\le d/2\) and \(E(Y)_+,E(-Y)_+\le(1+d/2)^2/4\)
by maximizing \(r(1-r+d/2)\) and its reflection.
Only one draw can admit two answers, and the change
from Y then has a fixed sign. Call this event I and
let M be the maximum allowed absolute residual.
If \(r\ge1/2\), the larger square \(r^2\) is possible
only for \(j<L(1-r)\), with probability at most
\(1-r+d\). For \(r\le1/2\) the corresponding probability
is at most \(r+d\). Completing the square gives
\(EM^2\le s=1/4+d^2\).

For independent coordinates i and j and either sign,
let \(X=\max \sigma w_iw_j\), maximizing over the
permitted choices for the realized individual draws.
This is an envelope even for table-dependent errors.
The ideal signed product has expectation at most
\(d^2/4\) in magnitude. Each one-change term adds
at most \(d(1+d/2)^2/4\) in expectation. The product
of the two changes adds at most \(d^2\). Consequently

\[
 |EX|\le \mu=d/2+3d^2,\qquad E X^2\le s^2 .
\]

The ideal choice is included, so the negative side is
covered too. Each unordered off-diagonal pair occurs
twice. For independent draws remove at most two diagonals
at cost 2. Pad to \(m=n/2\) centered summands with upper
bound \(b_*=2(1+\mu)\) and variance \(v=4s^2\) each.

### One seed shared by two coordinates

At length \(n=2^{21}\) use one independent 16-bit seed
per group \(\{i,i+n/2\}\). Take the first draw from
the word and the second from its byte swap, quantizing
after the swap. The two high bytes are independent.
Each draw has exactly the same marginal as before. The
seed storage is **2 MiB**. Using the table in packed
form requires reconstructing each draw at its use site.
Expanding up front saves entropy but takes 4 MiB of
expanded storage.

For a fixed output coefficient k, the convolution
reflection induces \(i\mapsto k-i\bmod(n/2)\) on groups.
At most two fixed groups are removed at conservative
cost 8. Each remaining orbit involves two distinct
independent seeds and contributes two unordered pairs,
each counted twice. Different orbits are independent.

For two ideal choices Y and Y' within one group,
replacing each threshold by the coarse high byte changes
a value only in one of 256 bins. The coarse means have
magnitude at most \(1/256\). Therefore
\(|E YY'|\le c=2/256+1/256^2\). For an intergroup
product put \(P=\sigma Y_iY_j\). Then
\(|X-P|\le I_i M_j+M_i I_j\), since a change at one
coordinate has magnitude at most one. In the two products
of the same orbit expand

\[
 X_1 X_2-P_1 P_2=(X_1-P_1)X_2+P_1(X_2-P_2).
\]

Each of the four error terms is at most \(ds\) in
expectation by independence between groups, \(E I_i M_{i'}
\le d\) in one group and Cauchy–Schwarz in the other.
The ideal term is at most \(c^2\) by factoring across
groups. Thus use \(m=n/4,\ b_*=4(1+\mu)\) and
\(v=8(s^2+c^2+4ds)\) for the centered orbit sums.
This argument avoids multiplying marginal probabilities
within the same seed.

### A sharper tail bound

With \(\rho=Q/C^2\), set
\(T=.495\rho-f-n\mu-10^{-10}\), where f is 2 or 8.
The last allowance exceeds \(n(2/C+1/C^2)\) from
incoming residuals. For the independent 13-bit table
at 10,953 the direct Bernstein union bound is
\(5.709\cdot10^{-11}\), above the allocation.

For any centered summand bounded above by B with
variance at most v, take \(a=v/B\). Compare to the
variable with support \(-a,B\) and probability
\(p=a/(B+a)\) at B. For any real t the expectation
of \((x-t)_+^2\) is bounded above by that of this
two-point variable. For \(t\le-a\), use the quadratic
\((x-t)^2\). For \(-a<t<B\), use
\((B-t)^2(x+a)^2/(B+a)^2\). It majorizes the positive
part for \(x\le B\) and both quadratics agree with it
at the two support points. For \(t\ge B\) use zero.
Since each quadratic has nonnegative leading coefficient,
the first two moments suffice. Condition on all other
summands and replace one at a time using independence.

For \(B=b_*, J\sim\operatorname{Binomial}(m,p)\), the
per-attempt tail is therefore at most

\[
 \frac{2n(2^{20}+683)}{100^2}
 E\big[(B+a)J-ma-T+100\big]_+^2 .
\]

The [interval replay](gfn_midpoint_guard.py) encloses
the first positive binomial mass using log-gamma at
192-bit precision, sums 512 terms by positive recurrence,
then bounds the rest by a quadratic times a geometric
series using the next ratio. Discarding the remaining
positive terms gives a lower bound on this particular
comparison. The comparison decreases with T. The range
starts at 10,953, with every preceding integer in range
failing the same sufficient test at each narrower cutoff.

| Bits | Independent ratio floor | Risk upper | Paired ratio floor | Risk upper |
| ---: | ---: | ---: | ---: | ---: |
| 13 | 10,953 | 7.615e−12 | 10,953 | 1.962e−11 |
| 12 | 11,115 | 1.984e−11 | 11,221 | 1.989e−11 |
| 11 | 11,634 | 1.993e−11 | 11,761 | 1.988e−11 |
| 10 | 12,678 | 1.983e−11 | 12,845 | 1.995e−11 |
| 9 | 14,783 | 1.987e−11 | 15,032 | 1.985e−11 |
| 8 | 19,066 | 1.995e−11 | 19,476 | 1.989e−11 |

Both designs meet the \(2\cdot10^{-11}\) allocation
over the whole strip at 13 bits. Choose precision from
the base before drawing. Shift four supports 11 and
shift one 9 bits. An independent integer replay used
a relative mass of \(2^{180}\), 3,400 terms to the left
and 1,024 to the right, floor/ceiling arithmetic and
geometric remainders. It reproduced all paired cutoffs
and gave \(1.9611866130154\cdot10^{-11}\) at the
primary floor. The independent design also passed
a separate coarser geometric test below
\(8.041\cdot10^{-12}\) at the primary floor.
The union covers the counterfactual clean trajectory
conditional on the frozen start. It requires independent
seeds across groups and fresh sampling after each new
protected start. Existing recovery and fault assumptions
continue to apply.

### Connected compact exits

The [compiled checks](gfn_midpoint_chain.py) applied the
one-word plan even on the final square. Each step passed
the old exporter, every decoded digit stayed at most C
in absolute value and every residue matched the independent
integer recurrence. Direct field convolutions retain the
production inverse normalization on rings of length 32
and 256. The additional first-step exits used both
representatives and both table schemes on the two bases.
All 16 forced outcomes had different but equivalent
digits and continued after redraw. In total 3,256 compact
and 3,256 original steps, 3,232 validated export images,
1,616 redraws, 54 unequal step images and 26 unequal
exit images passed. All ten original unsafe controls
failed the range check using zero draws as expected.

The seeded tests validate arithmetic. The probability at the \(10^{-11}\) level comes from the proof. Run the two Python
files above with the [existing environment](gfn_ring_probe.md#resources-and-reproduction)
and no arguments. The guard replay took 3.01 M4 CPU /
3.73 wall seconds, peak 79,429,632 bytes, including
2,312,488 finite signed pair outcomes, exact marginal
counts and six reflection checks at physical length.
The connected runs took 14.59 / 16.46 and 15.00 / 16.74,
peak 139,591,680 bytes. No GPU was used in these checks.

The [protected count](gfn_ring_materialization.md#conditional-cost-at-matched-odds)
makes the final-step benefit alone less than one T4-year
at the paired operation proxy. The principal timing
question is the cost of applying the compact arithmetic
throughout the trajectory. Its theoretical gain and
the 2 MiB seed representation get zero timing credit
pending measurement.
