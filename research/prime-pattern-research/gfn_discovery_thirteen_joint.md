# Joint trit and fifth-root forms in the thirteen-field transform

## Protocol before the matrix and circuit checks · December 21, 2026

The [previous literal core](gfn_discovery_thirteen_volume.md)
requires 27 constants and 57 additions per eight coordinates.
Use the existing four-difference projection and DC links,
thirteen fields, mixed-radix proof and pricing. Two independent
proposals arrived before testing. Work offline with one
low-priority thread, no new screening or reserved outcomes.

* On the basis \(1,\lambda,\omega,\lambda\omega\), with
  \(\lambda^2=1-\lambda\), \(\omega^2=-1-\omega\), test a
  symmetric eight-product circuit on small integer rows.
  Independently count all eligible spans on the 40 signed
  primitive rows of length four modulo common sign.
  A preliminary search gave 21 rank-eight spans and a
  seven-addition evaluation. Require a rational identity
  for all four moments plus direct checks in all fields.
  Apply the map to both fifth-root halves before the outer
  three-term split. Check the straight-line addition count
  in both directions. Prefer a cheaper circuit if a shorter
  one passes the same tests.
* In the actual fields the two roots of \(\lambda^2+\lambda-1\)
  are distinct. Test separating them before the remaining
  degree-two pairs and test the combined change of basis
  with the last negative binary axis \(Y^2=-1\). For the
  latter use the length-four Walsh transforms of
  \(2a-b, Db, I(2c-d),IDd\), where \(D^2=5,\ I^2=-1\).
  Compare the visible input, constant and transpose charges
  at the original price of six additions per fixed product.
  Include the individual negative-axis split among controls.
* Verify the new maps on all functional basis vectors, random
  inputs, transposes and mutated scales with seed 20261221993.
  Check the actual signed central matrices and direct Fourier
  outputs across (7,11), (11,31), (5,31) and (13,11), all
  thirteen fields and every sign. Check the two-negative
  binary rotation independently. Recount all 729 sectors
  and retain the old circuit wherever cheaper.
* Check ranges under signed 32-bit arithmetic. Account for
  added folds explicitly on a declared schedule and test the
  host primitives under undefined-behavior checks and in
  virtual PTX when a plan saves arithmetic. Compare equivalent
  outputs and treat any extra boundary requirements separately.
  Price the optimized depth, fixed depth, original and charged
  control dots, halo and centering. Derive new constraints
  where the previous tensor bound no longer applies. Reject
  the current schedule if its necessary corrections erase
  the margin. No device speed or revised odds from a local
  circuit alone.

## Range and price protocol before compiling

Trace the six forward circuits directly and transpose the recorded
operations by accumulating contributions in reverse order. Try a
seventh schedule for the joint core, dividing the four Walsh inputs
by D and compensating in the diagonal. For the main schedule use a
common range envelope across the thirteen primes. Start with centered
inputs and require signed-word exits. Before an addition exceeds the
word limit, fold the operand giving the largest bound reduction first.
Reuse reduced values. Propagate bounds separately per field. Require
that all range checks pass even on the most expensive control.
Flag the cost of requiring separately centered exits. Compare
component matches under UBSan and virtual SM75 kernels with the same
data layout, reusing the established Montgomery constants. Test unit
vectors, signed endpoints, deterministic random rows and damaged
diagonals. Check fixed product sites, branch, call and local storage
use and global bytes. Store no compiler intermediates.

For the explicit centered-input schedule, pay the extra central
input precision on just the k = 3 sectors in A and transposed B,
the previous binary centering minimum, and internal folds at one
product each. Give the alternative of half a product per fold as
a sensitivity. Include both directions and the 1,024-wide stripe
halo. For the fused comparison retain the final butterflies and
k < 3 constraints, test the unsplit Q via its maximum minor and
the convex section bound, and sum four corresponding joint rows
to retain the strip on 2a−b. Check the word-wrap hypotheses.
Give all other corrections the previous five-choice price floor.
Compare against both control prices and recheck the optimized
depth by grid. A negative gap under favorable assumptions calls
for an actual range schedule in the full graph before credit.

The original normalization control compared a correct image to
four times itself. Replace it with the independent idempotent
formula for the joint diagonal, including explicit point rows.
Check the omitted quarter at the coefficient and image levels.
The scaled variant needs a factor of five on the diagonal.

## Refinement before the aggregate replay

For an unsplit quartet take four independent Q rows of maximal
determinant, their counterparts in the other half and the four
pair sums. Use the exact two-dimensional strip area 3/4 in these
coordinates. For joint blocks keep the pre-Walsh words
\((2a-b,b,2c-d,d)\). Also bound the four equal-branch sums on
the two remaining tensor axes using the selector bound
\(\prod_{\ell}(1+(\ell-1)/2)\) on the row norm of LE. The
unscaled circuit exposes \(2a-b\) and the scaled one exposes b.
Use the looser common inflation of a row norm of twelve.
Test both the original dictionary/joint and the cheapest
legal pair according to each declared fold fee. Include the
original schedule under the same greedy rule for comparison.

## Before checking all reduction placements

The best measured placement still loses 4,519.271 projected
years at one product per fold. Check whether changing just
the placement can rescue any of the seven traced circuits.
In the absolute interval proof after any shift fold on this
bank the cap is at least \(L=\min(\lfloor p/2\rfloor,2^{29})\).
The same holds on inputs, products and separate centerings.
Even the smallest L exceeds one fifth of the allowed maximum.
Across the bank a tree of five terms needs a reduction at
a proper internal addition. Four terms suffice on the largest
field. Generate these local constraints from the original
traces, allowing full reuse of all reductions, and pack
disjoint constraints for a verifiable lower bound. If needed,
branch on small components to minimize the cut count in
this relaxation. Reprice at unit and half-unit costs. Apply
the result only to these fixed graphs and absolute interval
rules. Tighter joint range proofs, changed graphs and native
fusion have separate costs.

### Additional check before solving the largest-field constraints

Disjoint constraints exclude the collection at the main prices.
At half-price with 3.5 extra control sums the per-field bound
still leaves room. For the actual common schedule, only the
largest field is needed. Each cut then has at most two members.
Solve the minimum vertex cover after singleton elimination,
verify the resulting abstract masses and compare with independent
path counts of at least 25, 21 and 62 on the dictionary, lambda
and scaled graphs. Reprice the common schedule at both fees.
Apply the result only when all fields use the same graph and
reduction locations.

## Decision and baseline replay

Keep the parity plan. The new identities save **2.314328%** of
the previous thirteen-field arithmetic price before paying for
range corrections. The best compiled component pair costs
**103,282.647 modeled T4-years** after charging its internal
reductions and optimistic minima for surrounding corrections.
This exceeds the matching optimized parity estimate by
4,519.271 years. Even an optimal choice of locations for the
reductions in the seven fixed circuits loses at the main prices
under the symmetric absolute interval rules below.

The [discrete parity replay](gfn_discovery_parity_depth.py)
recovered the 3,692,511 survivors at 41 bits, the 1,740,000
conditional mean assumption, 1,619,814 primaries and 3,226,561
retry grants. At 80.773 bits it gives a 50.008871% nominal
delivery score, 98,766.185452 T4-years for the pilot budget
and 98,730.007362 for integration. Take the larger budget,
12.227099% below the historical 112,524.691365. At 95% of the
assumed prime density the same quota scores 48.240565%.
These estimates depend on extrapolated rates, supply and
prime density. Actual full-length throughput, proof and
independent verification remain to be demonstrated.

## Exact central forms

Write Q for the eight by four matrix evaluating a quartet
\((x,y,z,t)\) at

\[
 (x,z,u,v,w-t,w+y,v+y,u+t),\qquad
 u=y+z,\quad v=x+t,\quad w=x-z .
\]

The [exact search](gfn_discovery_thirteen_dictionary.py) used
the 40 signed ternary rows up to overall sign. Subtract the
four moment coordinates of each symmetric row square using
the corresponding functional matrix. The remaining six
entries are its image modulo the required moment subspace.
An independent set of eight squares containing that subspace
projects to rank four. Enumerating independent four-row bases
gave 90,960 bases, 65 distinct spans with at least eight rows
and 21 supplying rank eight. All 21 had eight rows, two of
them with two direct coordinates. An independent enumeration
matched these counts. This search covers the declared finite
row dictionary.

For each moment vector m the integer solution W in the search
satisfies \(Q^{\mathsf T}\operatorname{diag}(Wm)Q=H(m)\).
The evaluation uses seven sums and its transpose eleven.
For the octet use Q on both halves and add the eight pairs,
then apply 24 fixed diagonal products and the transpose.
The resulting 22 + 38 sums and 24 products cost 102 units,
down from 109.5. Independent checks covered all 512 octet
entries over the eight unit moments.

The [joint check](gfn_discovery_thirteen_joint.py) separates
the signs \(\tau,\sigma\) of \(I^2=-1\) and \(D^2=5\).
Write \(\lambda_\sigma=(-1+\sigma D)/2\). For four aligned
coordinates the Walsh outputs are

\[
 2\{a+\lambda_\sigma b+\tau I(c+\lambda_\sigma d)\}.
\]

A scaled variant uses \(1/D\) times those outputs. In the
first form the Walsh inputs are \(2a-b,Db,I(2c-d),IDd\).
In the second they are \((2a-b)/D,b,I(2c-d)/D,Id\).
Use the precomputed constants ID or I/D. Each circuit needs
twelve products and 48 sums in either direction outside the
four remaining two-pair forms. Those add 36 products and 60
sums, giving 60 products and 156 sums in total.

An independent diagonal comes from the idempotent

\[
 e_{\sigma,\tau}=
 \frac{\lambda-\lambda_{-\sigma}}{\sigma D}
 \frac{1+Y/(\tau I)}2 .
\]

On \(m=1,\omega,\zeta,\omega\zeta\) take the functional at
\(e_{\sigma,\tau}m\) times 1/4, or 5/4 on the scaled path.
For branch moments \((a,b,c,d)\) take the pairs
\((a-c,b-d), ((\lambda_\sigma-1)c-a,(\lambda_\sigma-1)d-b),
(c,d)\). Map each pair \((u,v)\) to \((u-v,-u-2v,v)\).
A first implementation of this independent check omitted the
subtraction in its first coordinate. The third unit moment
detected the error. With the corrected formula it agrees with
the tall linear solves on all fields. This replaces the weak
nonzero-image check in the initial test.

The final run checked 1,508 functional maps, 296,192 matrix
entries and detected 520 omitted-quarter mutations. The
reassembled signed transforms checked 412,776 central entries,
520 octets per alternative and 52 paired blocks per alternative
on the unscaled paths, matching 9,308 direct frequencies.
The separate two-negative-axis check matched 52 cores in
the 2 by 6 by 5 signed ring. The scaled variant had its own
functional, point-row and host checks.

## Word ranges and compiled components

The [schedule generator](gfn_discovery_thirteen_schedule.py)
records each addition, subtraction and constant product, then
transposes the recorded edges in reverse order. Contributions
are accumulated when visiting the parent. Let \(V=2^{32}\).
Start at \(\lfloor p/2\rfloor\). Add absolute caps on either
sum or difference. A fixed product of an input bounded by M
has cap \(\lfloor (V+M)p/(2V)\rfloor\). Where a sum might
overflow, reduce one operand by
\(p\lfloor(x+2^{29})/2^{30}\rfloor\), maximizing the drop
in the largest cap. Check both ends and both sides of each
discontinuity. Reuse the reduced operand thereafter. Each
sum including the one preceding a reduction must fit a word.

| Circuit | Products | Sums | Internal folds | Extra folds before optional centering | PTX sites | Read / write bytes |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Original octet | 27 | 57 | 27 | 0 | 416 | 248 / 32 |
| Q octet | 24 | 60 | 32 | 0 | 421 | 224 / 32 |
| Lambda octet | 26 | 54 | 24 | 0 | 370 | 176 / 32 |
| Separate negative split | 70 | 146 | 78 | 8 | 1,032 | 496 / 64 |
| Negative split with Q | 64 | 152 | 84 | 6 | 1,022 | 448 / 64 |
| Joint | 60 | 156 | 68 | 0 | 904 | 352 / 64 |
| Scaled joint | 60 | 156 | 64 | 0 | 880 | 352 / 64 |

The table requires signed-word outputs. The optional column
counts reductions needed to get below \(3p/2\) before any
center operation. An independent integer replay agreed on the
32, 24, 68 and 64 main fold counts. The half-word Montgomery
calculation and the nearest-product reference agreed on every
tested multiplication. Host C++ with Clang undefined-behavior
checks matched 52,416 normal output words in 4,056 blocks,
plus 1,144 deliberately damaged words in 91 further blocks.
Every damaged block differed from the required result.
Virtual SM75 assembly used twice the fixed product count in
signed high multiplications. All seven kernels passed branch,
local-storage, call and global access checks. Each lane loads
its varying diagonal and uses per-field parameters for shared
scalars. The table measures isolated static code and bytes.
Device instruction selection, spills, coalescing, full
transform, carry and elapsed GPU time are open.

## Minimum reductions under the absolute interval rules

Set \(L=\min(\lfloor p/2\rfloor,2^{29})\). Every input,
product and reduced value has certified cap at least L
under these rules. In particular the fold leaves −L intact.
Measure each of these by one unit and propagate addition of
units through both signs. The resulting mass times L is a
lower bound on the propagated cap. At most four units fit for
twelve fields, and at most three for p = 1,095,704,609.

The [cut calculation](gfn_discovery_thirteen_cuts.py) expands
each sum backwards into every possible addition tree with
one more leaf than the capacity. Each tree needs at least one
reduced internal node strictly below the root. A reduction
after the root is too late. Repeated edges count separately
when measuring mass and share a single reduction choice.
Remove redundant supersets and pack disjoint constraints.
The resulting count bounds even field-specific placements.

For the common schedule a three-unit limit suffices to force
constraints of size one and two. After forced vertices are
removed, solve the remaining vertex cover by connected
components. A leaf can use its neighbor in an optimum. At any
other vertex take the cheaper of selecting the vertex and
selecting all its neighbors. Replay the resulting placements
with unit masses. These minima apply to the relaxed masses.
The real interval caps can require more reductions.

| Circuit | Disjoint, four units | Disjoint, three units | Exact minimum, three units |
| --- | ---: | ---: | ---: |
| Original octet | 10 | 19 | 24 |
| Q octet | 12 | 21 | 25 |
| Lambda octet | 10 | 18 | 21 |
| Separate negative split | 36 | 56 | 68 |
| Negative split with Q | 38 | 60 | 72 |
| Joint | 33 | 56 | 66 |
| Scaled joint | 32 | 50 | 62 |

An independent path-count argument gave the same 25, 21
and 62 lower bounds for the leading common circuits. As a
simpler check for the scaled joint at four units, take the
grand sums of the four branches. Each contains 16 atomic
terms for a total of 64, with room for 16. A reduction
can remove at most three terms. A shared Walsh pair occurs
twice but has only two terms and can save at most two
overall. This forces 16 forward reductions. On the return,
select one complete Walsh sum per coordinate group. The
only shared partial sums on these paths combine two diagonal
terms and occur twice. The same argument forces another 16.
Correlated intervals, wrap-aware sums and changing the
arithmetic graph require different bounds.

## Costs and separate boundary assumptions

The [cost replay](gfn_discovery_thirteen_joint_cost.py)
reproduced the 729 sectors with 16,506 octets and 17,472
paired blocks per direction, field and frequency. Replacing
the two old forms with Q and joint removes 224,238 fixed
products and adds 224,238 sums per copy. The 104 copies
save 58,301,880 units from 2,519,170,864. The [prior tariff](gfn_discovery_thirteen_corrections.md#what-the-price-can-absorb)
charges three units per fixed product and half per sum.
At the new gross price the break-even correction allowance
is 12.343994 sums per field word.

**Centered inputs.** Keep the original 16.714358854 bits
for four additive regions including the centered inverse exit.
For the two entries to the new cores narrow the output words
from width V to p on 411,600 out of 465,465 coordinates.
The increase is

\[
 \frac{411600}{465465\cdot13}\sum_p
 \sum_{M\in\{11059200,5529600\}}
 \log_2\frac{V+M}{p+M}=3.679214215 .
\]

Divide the total by \(\log_2 5\) and add the separate half
sum for forward binary centering. This gives 9.283033856 sums
per word before the internal folds. The upstream bounds end
at the centered inputs. Charge internal folds separately,
then 457 halo strips of 1,428 units. The best compiled pair
has 157,492,608 internal folds per square and can afford
only 0.198368 units per fold at central prices.

**Fused inputs.** Use the [earlier section argument](gfn_discovery_thirteen_volume.md#centered-sections-and-an-elementary-recursion)
for the final binary butterflies and k below three. Replace
the k = 3 strips. Four Q rows \((u,v,w-t,w+y)\) have
absolute determinant three, maximal among its four-row
minors. Take these four in both halves and the corresponding
sums. In those coordinates the four pairs have unit-width
area 3/4 each. The octet volume is at most
\((3/4)^4/9=9/256\).

For the joint input quartet require the four words
\((2a-b,b,2c-d,d)\). The four quartets together have
determinant \(2^8\). Sum corresponding strips over the four
Walsh branches using the same opposite products. The
weighted terms cancel and division by four after fixing
the integer offset retains the two-pair tensor strips on
\(2a-b\), or b when scaled. This gives joint volume at most
\((21/64)/2^8\). The three other coordinates per quartet
use simple word intervals.

A row of LE selects at most one projection row from each
source sector. For each zero axis it keeps zero or follows
the unique positive extension. Nonzero axes stay fixed.
The coefficients of E have magnitude at most one. Summing
the source dimensions bounds the row norm by
\(\prod_{\ell}(1+(\ell-1)/2)=16128\).
Including the forward binary pair and P, or the inverse
Walsh matrix, gives norms M of 2,064,384 and 516,096.
The worst cancellation test \(4(1+12M)<\min p\) holds.
Replace the old enlarged side by \(V+6M\) on Q, and by
\(V+3M\) on twelve joint coordinates and \(V+12M\) on four.
The added bits are 1.609131097 in total. The fused comparison
therefore charges 7.891497584 sums per word and the halo,
with all overlapping corrections represented by that floor.

## Matched comparison

The fixed column is the change at 80.773 bits against the
discrete parity plan. Optimized gaps compare to 98,763.375910
T4-years with the same continuous relaxation anchored at
the half-depth budget. The dots column additionally prices
3.5 sums on each control field word. A separate 0.001-bit
grid reproduced every optimized total within 0.001 year.

| Scenario | Fixed gap | Optimized total | Optimized gap | Dots gap |
| --- | ---: | ---: | ---: | ---: |
| Q and joint, raw arithmetic | −1,168.809 | 93,411.047 | −5,352.329 | −6,653.918 |
| Fused floor with halo | +2,178.268 | 96,856.781 | −1,906.595 | −3,258.156 |
| Centered before internal folds | +2,764.464 | 97,460.026 | −1,303.350 | −2,663.660 |
| Separate old forms, unit folds | +11,340.767 | 106,278.257 | +7,514.882 | +6,026.685 |
| Q and joint, unit folds | +8,977.614 | 103,849.809 | +5,086.433 | +3,633.455 |
| Lambda and scaled joint, unit folds | +8,425.845 | 103,282.647 | +4,519.271 | +3,074.518 |
| Lambda and scaled joint, half folds | +5,684.785 | 100,464.281 | +1,700.905 | +297.025 |
| Field-specific bound, unit folds | +5,634.470 | 100,412.534 | +1,649.158 | +246.028 |
| Field-specific bound, half folds | +4,199.467 | 98,936.479 | +173.103 | −1,208.620 |
| Common bound, unit folds | +8,120.083 | 102,968.331 | +4,204.955 | +2,764.761 |
| Common bound, half folds | +5,472.150 | 100,245.591 | +1,482.215 | +81.506 |

The fully priced internal lambda and scaled pair optimizes
near 78.576978 bits with a reciprocal-depth proxy of 1,665,084
primaries. The [broader supply analysis](gfn_discovery_thirteen_corrections.md#shortfall-at-the-quoted-quota)
covered 1,667,243 at its stated assumptions. It gives no
measured prime yield. For the fused floor the corresponding
figures are 78.485862 bits and 1,667,017 primaries.
No placement of the specified common reductions clears the
price test even in the half-fold, extra-dot sensitivity.
The field-specific bound leaves that sensitivity open.
The fused floor leaves a possible margin that requires a
working construction. The next test should exploit dependence
between signed sums or carry redundant words through a product
and price all required recovery and data movement.

## Reproduction and resources

Run the linked dictionary, joint, schedule, joint cost and
parity depth Python files in that order using the existing
[offline environment](gfn_discovery_survival.md#reproduction-and-resources)
with assertions enabled, one low-priority thread, Python 3.12,
python-flint 0.9.0, gmpy2 2.3.2 and NumPy 2.5.5. The cost
script runs the cut checks. The compiler test uses the project
Clang host flags and LLVM 22 PTX front end. The five final M4
runs used 0.25, 2.05, 3.01, 1.51 and 8.77 CPU seconds,
16.31 wall seconds in total, peak RSS 277,331,968 bytes.
The 42-bit holdout stayed sealed. GPU and Colab spend was zero.
