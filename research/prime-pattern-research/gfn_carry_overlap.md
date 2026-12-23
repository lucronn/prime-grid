# Can successive squares share a transformed field under one rounding table?

## Protocol before evaluation · December 21, 2026

Continue the [whole-field question](gfn_skip_scale_split.md#scaled-invariant)
with the same 14-bit midpoint at a coordinate on both steps.
The [prior dictionary bound](gfn_axis_convolution.md) had a fresh
recipient. Here allow each input digit to reveal information
about the next one through the shared draw. Preserve both
projection errors, signed wrap, actual fields and scaled state.

* For the exact incoming and outgoing inverse fractions r,s
  define \(G=\sum_i\min(|s_i-r_i|,s_i,1-s_i)\). Predict that
  \(G\ge512\) makes the probability of even one complete
  match below \(2^{-60}\) across both price lists individually.
  Allow \(2^{64}\) predetermined suggestions per T field per
  step including transformed copies of the incoming square.
  If \(G/n\ge1/32\), predict a bound below \(2^{-2000}\)
  even with arbitrary repairs in up to n/256 output locations.
  Require a conditional proof with table-dependent rounding
  errors and free checking, storage and repair. Reject the
  bound if any allowed event or arithmetic check contradicts it.
* Enumerate pairs of thresholds on two finite grids with
  errors. Cross-check exact draw counts by literal enumeration.
  On small honest squares test the upper envelope against every
  table, including the possibility of near-tie choices. Test
  arbitrary one-coordinate omissions. Include a planted example
  where an independent-draw assumption fails. Show separately
  why assuming a typical trajectory for every step would fail.
* Use the [timing inputs](gfn_grid_t4.py), the selected W
  components, scaled exponents and scalar powering from three.
  Use shift four at n = 64, 128 as development, 256, 512 for
  confirmation, then shift one at the same four sizes for
  transfer. Check 12 consecutive input-output pairs starting
  with the first reduction of the unscaled power. Test
  \(G/n\ge1/32\) on every pair and record all misses.
  These are arithmetic controls, with no training, public
  prime labels or selection of candidates. No inference of
  physical coverage from passing the scaled checks.
* Single priority-19 Apple M4 thread, no device work. Retain
  the matched screen, proof, incidents, replay and audit.
  Price the incidence needed for a one percent net reduction
  assuming free reuse, and grant no measured speedup without
  an independently verified timing.

### Follow-up after the scaled panel

All 96 scaled pairs passed. The toy square test had zero
exact distance-one hits. Also damage the first suggested
field entry by one, recheck every toy table and require a
strictly positive number of one-repair hits in this control.

Test the **physical** first powers with n = \(2^{21}\)
at output prefix positions 20 through 27 on both timing
inputs, counting the leading one as position one. These
are true growth-phase powers before reduction. Use only
the low 4,096 radix-C digits for a deterministic lower
bound on G. Check this estimator against exact small
instances. Predict \(G\ge512\) on every selected adjacent
pair. Reject a single miss and record the lowest bound
and the counts of multipliers. Include the sparse first
pair as an explicit negative control. Keep coverage of
later positions after modular wrap as a separate question.

## Result

The two successive states can use exactly the **same**
midpoint table. At the physical length the probability of
any complete T-field copy in the specified menu over all
qualifying clean steps is below \(2^{-64}\) when \(G\ge512\).
For \(G/n\ge1/32\) it is below \(2^{-2844}\) even allowing
8,192 freely chosen output coordinates to be replaced.
All 16 selected physical growth-phase pairs passed the
first condition using just 4,096 low digits. The second
condition held on 96 scaled pairs after reduction. Its
coverage on physical post-reduction powers remains open.

## Information left after observing a rounded input

Use \(n=2^{21}, C=B^4, M=C^n+1, H=C-X\) in the ring
with \(X^n=-1\). Write Y and Z for the ordinary integers
representing the two true [scaled states](gfn_skip_scale_split.md#scaled-invariant).
As in the [inverse-coordinate derivation](gfn_axis_convolution.md#from-digits-to-a-weighted-bernoulli-sum),
set
\[
 r_i=(Y C^{n-1-i}\bmod M)/M,\qquad
 s_i=(Z C^{n-1-i}\bmod M)/M.
\]
There are fixed integer vectors b and d with consecutive
emitted words \(x=b-Hu,\ e=d-Hv\). Each coordinate uses
one uniform midpoint \(U_i=(j_i+1/2)/\ell,\ \ell=16384\)
for both states, independently across coordinates.
\[
 u_i=\lfloor r_i+U_i+\delta_i\rfloor,\qquad
 v_i=\lfloor s_i+U_i+\eta_i\rfloor.
\]
The [guarded projections](gfn_skip_scale_split.md#short-projections-and-unique-lift)
give \(|\delta_i|,|\eta_i|\le2.457\cdot10^{-8}\).
The errors can depend on every draw and all prior uses.
The bits are binary because the errors are below the
distance from the extreme midpoints to the endpoints.

For a prime q in T, \(S\ne0\bmod q\) and H is invertible
because \(2n\nmid q-1\). A specified field image of e fixes
v uniquely if a solution exists. This includes a proposed
copy \(a x^2/S\) after any known invertible linear change
of coordinates. More generally, grant any deterministic
suggestion as a function of the whole rounded input x.
Its rule can use the true trajectory and the history before
the table is drawn. Other information from this table is
limited to the choice of rule from the counted menu.

Let \(P_i(j,k)\) be the fraction of its midpoint indices
admitting input bit j and output bit k simultaneously for
some allowed errors. These are overlapping weights when
both choices are allowed at a tie. For fixed u there is at
most one successful v. Union over possible input vectors,
using independence only of the original coordinate draws,
gives
\[
 \Pr(\text{match})\le
 \sum_u\prod_i\max_k P_i(u_i,k)
 =\prod_i f_i,\qquad
 f_i=\sum_{j=0}^1\max_{k=0,1}P_i(j,k).
\]
The maximizer can vary with u at every coordinate. This
argument works even if actual tie decisions depend on the
entire table. It avoids conditioning on earlier steps
having succeeded with this table.

For continuous draws and zero errors, if \(r\le s\), the
three nonzero masses are \(1-s,s-r,r\) in cells 00, 01,
11, so the cost of predicting the output bit from the input
is \(\min(1-s,s-r)\). If \(r>s\) it is
\(\min(s,r-s)\). In either case the lost mass equals
\(g_i=\min(|s_i-r_i|,s_i,1-s_i)\). On the zero-error
midpoint grid replace each threshold probability by its
nearest multiple of \(1/\ell\), taking ties upward for
the one bit. This changes g by at most \(1/\ell\).
At most one draw per threshold may be ambiguous. Adding
an input choice at one draw increases the sum of the two
row maxima by at most \(1/\ell\). Adding an output choice
at another draw has the same bound. If both events occur
at the same draw, each row maximum increases by at most
\(1/\ell\) in total. Thus
\[
 \prod_i f_i\le \prod_i(1-g_i+3/\ell)
 \le \exp(-G+384),\qquad G=\sum_i g_i .
\]
An independent-draw estimate can fail dramatically. At
\(r=s=1/2\) with four midpoint values and error bound .1,
the bits agree for every draw. Four independent pairs
of draws would give probability \(1/16\) for all four
bits to agree. This control uses the identity suggestion.

### Missing coordinates and campaign union

Allow K field coordinates to be filled arbitrarily.
Fix their positions. Since the output map from v to
field words is an invertible affine map over the field,
the other \(n-K\) coordinates fix a rank \(n-K\) system.
Choosing the K free binary variables leaves at most
one assignment to the pivot variables. Thus each input
has at most \(2^K\) compatible output vectors, and the
union over omitted coordinates costs at most
\(\binom nK 2^K\). This covers a smaller repair set
by padding it to K. Coordinates here are individual
field words, including any fixed invertible transform
layout, each with one field element.

Use the [larger campaign cap](gfn_axis_convolution.md#counting-all-attempts)
of 529,148,558,888,699 primary and retry step slots,
below \(2^{51}\). At the start of each independent table
draw, include every possible clean position in the
charged transition before a first failure. The mathematical
states are then fixed. A union over those slots avoids an
independence assumption between successive positions.
Allow five field choices and \(2^{64}\) rules per field,
including any available shifts, scalar choices and candidate
corrections within that menu. With \(\log 2<.7\) the
whole-field bound in bits is at least
\(\lfloor(512-384)/.7\rfloor-118=64\).
For \(K=n/256=8192\) use
\(\binom nK\le(e n/K)^K<2^{10K}\).
At \(G\ge n/32\) the bound is at least
\(\lfloor(65536-384)/.7\rfloor-118-11K=2844\) bits.
This covers the stated independently sampled table model.
A changed rounding policy, direct side information from
other uses of the same table beyond the counted menu,
or a cheaper transform of the correction requires a
separate calculation.

## Arithmetic controls

The [replay](gfn_carry_overlap.py) computes the two
endpoints for each bit's admissible interval by integer
division. The simultaneous support counts are the four
intersection lengths. Direct enumeration agreed for
5,696 threshold pairs. Omitting both ambiguity and grid
rounding failed on 4,890 pairs. At \(n=4,\ C=6,\ S=5\)
in the field of 17 elements, all four roots of \(X^4+1\)
give the invertible evaluation. For eight scalar inputs
and both multipliers all 4,096 tables were exhausted with
all legal choices of near ties. There were 2,884 ambiguous
tables and 576 permitting a complete copy. No further
table permitted exactly one repair. Perturbing the
first prediction by one gave 576 distance-one hits.
The full and partial upper envelopes passed, and direct
negacyclic squares matched pointwise squares.

### After reduction at scaled lengths

Use the [timing policy](gfn_grid_t4.py) to obtain W
and \(D^{4n}/W\) with \(B=2^s D\). Exact modular
squares and optional triplings follow the exponent bits.
Check the last power by direct modular exponentiation.
Every fraction numerator is computed by starting at the
scaled state and multiplying by C modulo M in reverse
position order. Use 12 consecutive pairs with first
input at the first reduction of the unscaled power.

| Shift | n | First reduction | Tripled | Minimum G/n | Passed |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 4 | 64 | 14 | 6 | .1379335 | 12 |
| 4 | 128 | 15 | 4 | .1467266 | 12 |
| 4 | 256 | 15 | 8 | .1566483 | 12 |
| 4 | 512 | 16 | 8 | .1555514 | 12 |
| 1 | 64 | 14 | 5 | .1379247 | 12 |
| 1 | 128 | 14 | 5 | .1489391 | 12 |
| 1 | 256 | 15 | 5 | .1577767 | 12 |
| 1 | 512 | 16 | 7 | .1547685 | 12 |

These are deterministic panels of related powers. The
scaled tests check the density premise only. At the first
sparse powers \(3S,9S\), the \(1/32\) criterion failed
at every tested length.

### Physical prefixes before wrap

For the positions selected in the follow-up, the exponent
prefix p is below \(2^{27}\), so \(Y=S3^p\) is positive,
odd and below \(2^{186+2^{28}}<C^n\). The true adjacent
power similarly fits. For the ordinary radix-C digit
\(d_i(Y)\), the exact identity
\[
 r_i=\frac{(Y\bmod C^{i+1})-Y/M}{C^{i+1}}
\]
follows from \(C^n=M-1\). The low residue is positive
since Y is odd and C even. Thus
\(d_i(Y)/C\le r_i<(d_i(Y)+1)/C\) for i at least one
when the still lower digits are nonzero. At i zero
the fraction can lie slightly below that interval.
In all cases the difference of the two fractional
errors of Y and Z at a given index has magnitude at
most \(1/C\). Indeed their lower residues are both
integers in \([0,C^i-1]\), and the difference of
Y/M and Z/M is strictly between minus one and one.
Consequently the first 4,096 digits alone give
\[
 G\ge\frac1C\sum_{i<4096}
 \max\{0,\min(|d_i(Z)-d_i(Y)|,d_i(Z),C-d_i(Z))-1\}.
\]
Check this bound on 2,700 exact small pairs. On the
physical inputs use the enclosed [leading bits](gfn_grid_t4.py)
and compute residues modulo \(C^{4096}\), extracting
only these digits by balanced divisions.

| Shift | Tripled | Lower bounds rounded down for output positions 20–27 |
| ---: | ---: | --- |
| 4 | 5 | 751, 686, 689, 679, 690, 672, 690, 678 |
| 1 | 2 | 784, 685, 677, 694, 678, 693, 677, 691 |

For the first adjacent sparse power \(Z=9S\) or \(27S\),
the first two coordinates contribute at most two and
the rest at most \(Z/(C^2(C-1))<1\). Thus universal
coverage fails. The tested physical prefixes establish
the whole-field premise if the specified table is used
there. They say little about later coverage, when growth
has wrapped and low radix digits alone require reduction.

## Costs and reproduction

Use the [one-thread offline command](gfn_wave_bisect_price.md#reproduction)
with gfn_carry_overlap.py. The scaled and complete runs took
1.03 and 1.50 CPU seconds, 1.29 and 1.80 elapsed. Total
2.53 CPU seconds on Apple M4, peak RSS 76,578,816 bytes,
no GPU or cloud use. The low-digit comparison is a research
check. A production test would pay for any added selection,
storage, matching and correction work.

Keep the [serial comparison](gfn_skip_weave.md#campaign-sensitivity),
112,524.879600 / 113,642.206628 T4-years at conditional
50.008836246% / 50.008867697% discovery and proof odds.
Both lists retain their sieves, setup, retries, verification,
independent powers, certificate and audit. Even recovering
all step time on a hit requires 1.04947% / 1.04928%
coverage for one percent net. If one field saves one
eleventh of step time, required coverage rises to
11.54420% / 11.54207%. Neither incidence nor device
savings are established. Credited gain 0%, speedup 1×.
The next test is to price producing a structured nonzero
correction when neither a full copy nor a sparse repair
is available.
