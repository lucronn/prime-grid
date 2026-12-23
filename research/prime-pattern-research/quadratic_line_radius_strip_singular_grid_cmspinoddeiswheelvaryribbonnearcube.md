# A single 48-bit coefficient for a cube with 24 short shifts

## Protocol · 2026-12-19

Keep the [common wheel and one intercept](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearband.md)
and use all \(2^{24}\) binary words as addresses.
Add each chosen shift once. Test whether averaging
over one common anchor allows replacing every shift
by a short rational grid without paying separately
for each of the \(2^{24}\) slots or high moments.
The target is an exact finite product of 24 binomials
times the ordinary theta series. Preserve the sign
and all tag powers. Compare its success lower bound
to the two translated arms and the same proof price.

* Require uniform first, second, fourth and fifth
  joint prime estimates for linearly independent
  augmented address vectors of lengths up to five.
  Check determinant and adjugate bounds by every
  binary square matrix of order through four after
  complementing columns. Verify the lattice index
  in small examples including determinant two and
  three. Use the pointwise degree-five lower bound
  for one or two visits, debit each dependent case
  explicitly and test its parallelogram refinement.
  Verify the exact dependent counts in dimensions
  two through four by a separate closure computation.
  Compare with an independent count of the possible
  supports of a minimal five-term relation. Check
  all 65,536 masks of a four-dimensional cube,
  including all collisions. Use geometric tags in
  the original binary index. Reject on any
  incorrect pointwise inequality.
* Verify the half-cube translation bound with
  every pair of Boolean masks on a small cyclic
  index. Compare actual probe words on toy cubes
  with a direct ordinary theta count, repeated
  offsets and a signed low part. Use exponents
  five and seven first, then nine and eleven.
  Try dropping the carry correction and forgetting
  the order reversal as controls. Test an inert
  square dilation even when a label already contains
  the inert prime.
* Apply the prime-researcher estimates at the
  physical parameters, checking all rounding costs
  and rare-event charges separately. Keep the same
  75 days, two hours and proof paths as on the
  two-arm schedule. Charge the new 24 grid draws,
  all coefficient and lookup work, memory, retries
  and verification. Use small integers and one
  low-priority core, with no production search.

## Extra controls frozen before replay

The first cube replay checked the translated middle
for 486 starts and the support orientation on separate
small theta tapes. In the second replay, check the
exact target and each individual term of the translated
product with nonnegative low parts. Compare the two
coordinate supports of its mask with the subset sums
of high offsets modulo the square product. Check both
distinct and repeated prime denominators, including
the nonzero numerator tuple \((1,2,3,4)\), and retain
all collisions. A repeated component when the high
residues are distinct rejects the claimed rank.
Check the adjugate bound by every invertible set of
binary rows through order four and verify the exact
logarithmic and probability margins used below.

## Uniform cube and exact pointwise lower bound

Keep the [affine progression](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearband.md)
\(A_0+m v\) with \(m=2DW,\ D=2^{k-2047},\
k=166096404,\ X=2^{2k}\), and \(W\) the odd primorial
through 1,129. For one uniform anchor \(a< K=2^{k+300}\)
and 24 independent shifts initially uniform below
\(Y=2^{k+180}\), query
\[
  N_e=A_0+m(a+\textstyle\sum e_j\Delta_j),\qquad
  I(e)=\sum_j 2^j e_j,\quad 0\le j<24.
\]
Use \(n=2^{24}\) occurrences and \(Z\) genuine prime
visits. All labels have exactly 100 million digits
and satisfy the same wheel and trace requirements.
Every slot has over \(2^{k+275}\) proof-ready prime
anchors under Dirichlet GRH. This applies at *every*
fixed setting of the shifts.

For \(p=m/(\varphi(m)\log X)\) and
\(\epsilon=2^{-25}\), the [lattice and endpoint
calculation](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearbox.md) gives relative error below
\(\epsilon\) around \(p^r\) for any jointly prime
event on \(r\le5\) affinely independent vertices,
under Dirichlet GRH. The exact calculation uses
\(p\), retaining bounds on \(\log 2\). The lattice
index is at most three. All its prime factors divide
the wheel, so the index cancels in the box sum.
The hypothesis concerns uniform integer shifts.
We transfer the **event** to the grid after bounding
it for this law.

Let \(B_4\) be the number of parallelograms of prime
visits. The [pointwise inequality and circuit
count](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcubemoment.md) give
\[
  [1\le Z\le2]\ \ge\ Z-\binom Z2+2\binom Z4
                       -5\binom Z5+2(Z-5)B_4 .
\]
The dependent four-sets and five-sets containing a
four-circuit or a minimal five-circuit number
\[
 \begin{split}
 D_4&=592227298548121600,\\
 D_{54}&=9935922939929128284979200,\\
 D_{55}&=784692030546598952960 .
 \end{split}
\]
Each dependent five-set contains four independent
vertices, so charge at most \((1+\epsilon)p^4\)
for its all-prime event. Put \(I_4=\binom n4-D_4\)
and \(I_5=\binom n5-D_{54}-D_{55}\). The lower is
\[
 \begin{split}
 &(1-\epsilon)(np+2I_4p^4)\\
 &\quad -(1+\epsilon)\left\{\binom n2p^2+5I_5p^5+
                    (3D_{54}+5D_{55})p^4\right\}
                         >.52835792603 .
 \end{split}
\]
The coefficient three follows by collecting the
\(B_4\) terms. The uncorrected lower, dropping the
positive part on dependent four-sets, gives .5281799223.

## Transferred law, execution and cost

Draw 24 independent [389-bit grid descriptions](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcubeshift.md).
Each has \(q_j=r_j^2\) for a uniform inert prime
\(2^{102}<r_j<2^{103}\), a uniform \(b_j<q_j\),
and \(u_j<2^{80}\) uniform and independent. Set
\(\Delta_j=\lfloor b_jY/q_j\rfloor+u_j\).
At any split into two half-cubes one side depends
on \(a\), the other on \(a+\Delta_j\). A uniform
real-frequency discrepancy below \(2^{-68}\) then
controls the correlation by Parseval on \(2K\).
The event \(1\le Z\le2\) changes in probability by
less than \(2^{-62}\) in all 24 replacements.
Claiming transfer for an arbitrary function of the
seed would be invalid.

Every slot remains uniform in its own translated
interval of \(K\) anchors. Use the [ordinary
square-tail bound](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearband.md) on each such interval.
Subtract .00028 for any extra ordinary mark, .002002
for the assumed execution loss and \(2^{-50}\)
for the transfer, sampling caps and distance loss
combined. With \(w_0\) already discovered labels
the conditional success floor exceeds
\[
                  .52607592603-nw_0/K .
\]
The plain bound gives .5258979223 before prior
exclusions. The comparison at equal slot count
is .51646626 for the two translated arms. These are
different conservative guarantees, not measurements
of a change in prime density.

Use the [same trace-four price](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearband.md) on the
original decoded label, including independent replay.
All 24 draws, validation, one 48-bit coefficient,
memory, retries and setup overruns must fit
**16,720,764–18,381,740 T4 seconds** after both
proof paths, 75 reserve days and two setup hours.
The accepted descriptions and anchor use 166,106,040
bits or 20,763,255 bytes. Direct independent testing
on this wheel still costs 1,338,376–1,671,808 modeled
T4-years for half odds. The actual coefficient has
no demonstrated acquisition time.

## What the mask itself costs

Use the [translated formula (5)](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcubeshift.md).
The high and low parts of \(Q\Delta_j\) are
\(YH_j+L_j\) with \(Q=\prod q_j\),
\(H_j=(Q/q_j)b_j\), \(L_j=Q u_j-(Q/q_j)(b_jY\bmod q_j)\).
The numerator is
\[
        \prod_{j=0}^{23}
         (T^{YH_j+L_j^+}+z^{2^j}T^{L_j^-})
\]
with \(L_j=L_j^+-L_j^-\). Tagging the second
term yields \(z^{I(e)}\) on slot \(e\). In the
untranslated replay we also use the reverse
orientation \(\prod(1+z^{2^j}T^{\Delta_j})\) in
the original progression index, reading the
coefficient at \(a+\sum\Delta_j\). This gives
\(z^{n-1-I(e)}\), so invert the recovered index
accordingly. Both use the [norm-one decoder](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearband.md).
Only supports through two, with no false marks,
receive success credit.

Except with probability below \(2^{-166}\), the
high subset sums are all distinct modulo \(Q\).
For a signed difference, condition on one of its
participating denominators and all other draws.
The map \(b_j\mapsto (Q/q_j)b_j\bmod Q\) is
injective. Union bound over fewer than \(2^{38}\)
differences, allowing repeated primes. Further
\(L_j=-YH_j\bmod Q\) and \(Y\) is a unit there.
The corresponding low sums are then distinct too.
Each low part is below \(2^{5029}\). Therefore the
matrix of numerator coefficients, indexed by the
low and high parts on either side of **any cut
through the 166,091,555 shared middle bits**, is
a weighted partial permutation. It has rank exactly
\(2^{24}\) over the output field on this event.
This counts separated terms of the specified mask
before contraction with the series. It leaves open
a different mask whose extra terms all vanish on
the target series.

## Exact controls

~~~sh
uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcube.py
~~~

The [replay](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcube.py) counted 835, 100 and
five invertible unordered four-row bases of indices
one, two and three. Dimensions two, three and four
gave exceptional counts \((1,0,0),(12,48,8)\) and
\((100,1200,160)\). The cofactor enumeration found
20 full-support relation types. All 65,536 prime
masks passed the inequality, with 6,785 equalities
and 56,043 strict increases over the uncorrected
polynomial. Independence gave an incorrect value
on 46,440 of 65,536 cyclic translation pairs.

All 128 tagged words agreed across 2,048 visits,
185 already divisible by the inert prime 11.
Forgetting orientation changed 115 words. In the
expanded middle test 438 of 492 anchors needed
a carry correction to avoid splitting the middle.
Of 164 grid settings, 142 had repeated high residues.
All 22 with distinct residues gave full minors,
including five with repeated denominator primes.
The rank test motivates [completing the mask only
on unused coefficients](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearbridge.md).
