# Eligibility followed by a separate ranking

## Protocol · 2026-12-20

Keep the [two packet draws](prime_norm_half_lottery_runs.md),
the [screen](prime_norm_half_lottery_sharing.md) through
\(2^{22}+1\), the 3.8 million caps, one proposal, both proof
paths, the [additive observations](prime_norm_half_lottery_weights.md)
and all charges. Allow a threshold for each position followed
by highest score among those passing, with the scores, thresholds
and priority order fixed by the allowed initial data. Allow
dependence within every block and between the two stages.
No label fitting. The primary test is a uniform upper bound
on choosing a prime across the two packets, with .50 the
rejection threshold even if acquisition is free.

* Start with a random mask and a tournament on the resulting
  subset. Compare multiplying an upper eligibility by all
  opponent factors with adding the excess above a soft
  eligibility **once** outside that product. Use the same
  mask probabilities for all proposed winners. Transfer each
  expanded term with its full joint frequency cost. Try
  groups of two through six, at least 25 per gate, with the
  available 360, 420 and 312 allowances. Start with equal
  allocations, then minimize the explicit analytic error in
  the two gate budgets. Compare the separate product estimate,
  a shared correction and a product with a worst-case error.
* Test two improvements separately. For explicit periods,
  remove all positions already forced composite through
  \(2^{24}\) in the disclosed transcript before grouping.
  Price their original mean count and the remaining unit
  density, using explicit product bounds. For any transcript,
  test conditional independence of the two local success
  events and unconditional independence of their **bounds**
  using only each draw's own original count. Challenge both
  steps with data-dependent choices, aborts, common coins,
  unequal progression lengths and the possibility of overlap.
  Compare a false independence assumption about unconditional
  winners with exact finite counts.
* Controls before using the bound at full scale. Compare direct
  averaging over all masks against the product formula on
  groups of up to six. Check all binary orientations through
  four with sparse, empty and full masks and arbitrary ties.
  Include a sharp failure for using a unit edge coefficient
  on the uncorrected product when the inputs only satisfy
  the separate polygon and gate bounds. Use small grids of
  signed eligibility and priority margins with agreements,
  reversals, ties and perfect dependence. Try to replace the
  two decisions with one fixed linear combination and exhibit
  any incompatible inequalities. On the overlapping-period
  panel use common residues and a shifted control. Verify
  actual prime outcomes on a tiny progression, comparing
  before and after dropping forced composites and retaining
  the original caps. Check interval constants separately
  from floating-point regression panels.
* Check the deep positive-sieve calculation. Test whether
  a short fixed list for an unrestricted second stage could
  fit the bounds. Report hypothesis costs and discovery effect
  for both paths. Preserve failed bounds as such, without
  inferring an enrichment or a discovery from an upper bound.

### Refinement before running the controls

The first algebraic bound is close to .50 even before moving
the known unit exclusions. Test a stronger reduction. Partition
at most 128 initial survivors into rectangles by the first
offending residual block for each position, revealing the
entire residue of each named block. In the remaining blocks
each rectangle just forbids some divisibility events. Price
the conditional characteristic functions by inclusion and
exclusion **before** the centered expansion. Freeze the
residues on any extra dirtied blocks in a term and use the
old prefix bound on the rest. Take order 800, sum the
absolute masses and bound the remainder independently
on the physical and reference distributions. Test the
variance change, normalization and every arithmetic margin.
Use up to seven gates per expanded term for this improvement.
Sum the resulting group charges over the partition. For an
adaptive initial transcript, test cancellation by weighting
the raw independent residue law with the unit restriction
on each queried prime. Test the product of two such weights
on the two anchors as well as the separate means.

Try two finalists for unrestricted follow-up. Compare a union
of two different additive maxima with the highest two from
one ranking. For the latter smooth the number of losses in
each row of a random tournament. Use the upper bound of three
on the count of vertices with at most one loss, then try
coupling to the true transitive order and paying for changed
edges. Check a three-cycle, exact ties and a deliberately
false assumption that soft outcomes maintain transitivity.
Check the 128-position grouping and partial terminal blocks.
Test all eligible sizes with at most seven gates and require
the final correction and rounding to fit a .50 ceiling.
Tiny panels only. Use exact prime labels and complete CRT
products when checking identities of the reference, including
shared failures, prime powers, empty masks and partial words.
Check signed inclusion and exclusion on nonconstant functions.

## Result

Two separately chosen additive scores can share the same
residues. Using one for eligibility and another to rank
eligible positions still fails the shallow target. Each
entry below bounds the probability of at least one true
prime among the indicated finalists **across both packets**
under Dirichlet GRH. Acquisition and follow-up on the
finalists are granted for free. Rounded upward.

| Residual observations | Eligible maximum | Maximum | Two separate maxima | First two of one ranking |
|---|---:|---:|---:|---:|
| Original \(2^{40}\) blocks | .318692 | .215513 | .404903 | .377329 |
| Explicit periods with \(\sum q\le2^{66}\) | **.331294** | **.221367** | **.415076** | **.385312** |
| Initial 33-million-bit lcm and \(2^{42}\) blocks | .351298 | .231332 | .432277 | .405985 |

Use the [previous observation models](prime_norm_half_lottery_weights.md)
with moduli through \(2^{64}\), real additive tables per
position, arbitrary correlation inside a block, fixed tie
priorities and independent prior coins. Both rankings in the
third column must be fixed by the initial data and fit the
common observations. The fourth column uses one ranking
without a separate eligibility threshold. An arbitrary final
computation can select from the stated list. Additional
adaptive computations that create different finalists require
a new bound.

Use the [same physical draws](prime_norm_half_lottery_runs.md).
Each packet has \(N=1024\cdot32767\) distinct slots. The
packets may overlap. At each fixed slope the label at position
\(i\) is \(N_i(0)+6\cdot2^d a\), with the two and three
conditions, zero prior exclusions and uniform \(0\le a<K\).
Keep the [screen](prime_norm_half_lottery_sharing.md) from
five through \(2^{22}+1\), its product \(W\), density
\(.11<\delta=\varphi(W)/W<.110454\), and abort if either
screen count exceeds 3.8 million. The screen count always
precedes the extra deletions below.

## A shared eligibility mask

Fix a local group of \(r\) positions. At each eligibility
test let \(A_i\) be the true decision. Let \(g_i,h_i\)
be the [upper and shifted gates](prime_norm_half_lottery_weights.md)
at budget \(b\). For the ranking comparison let \(x_{ij}\)
be the upper gate for \(i\) beating \(j\) at budget \(t\),
with opposite signs for the two directions. Set \(K_{ij}=
x_{ij}+x_{ji}-1\). Use the same gates for all potential prime
positions in this group. All cutoffs use the current common
independent residue distribution as specified below. Write
\(C=\sqrt{2\pi}\). The established estimates give
\[
  0\le h_i\le1,\quad g_i\ge A_i,\quad
  g_i-h_i\ge0,\quad h_i<.006\ \text{if }A_i=0,\qquad
  E(g_i-h_i)\le1.5C/b,\quad E K_{ij}\le C/t.
\]
The inequalities include exact lattice inversion and fixed
decisions. Let
\[
 R_i=\prod_{j\ne i}(1-h_j+h_j x_{ij}),\qquad
 \lambda=.994^{1-r},\qquad F_i=\lambda h_iR_i+g_i-h_i .
\]
A winner beats every eligible opponent, so each factor in
\(R_i\) is at least one against an eligible opponent and at
least .994 against any other. Thus \(F_i\ge g_i\ge1\) on
the winning event and \(F_i\ge0\) everywhere.

With the data fixed, include each position independently
with probability \(h_i\) in an auxiliary random subset.
Then \(\sum_i h_iR_i\) is the expected sum of the upper
row products on that subset. The [opposing-pair inequality](prime_norm_half_lottery_weights.md)
applies to every subset of at most eight positions, including
the empty one by the zero bound. Hence
\[
 \sum_i h_iR_i\le 1+\sum_{i<j}h_i h_j K_{ij}.
\]
The per-position charge is therefore at most
\[
 A=\frac{\lambda}{r}
       +C\left(\frac{1.5}{b}+\frac{\lambda(r-1)}{2t}\right),
       \qquad rb+(r-1)t\le B.                                  \tag{1}
\]
The product before taking expectation needs all \(r\)
eligibility tests and \(r-1\) ranking comparisons. The
standalone correction needs only one gate at a time. With
\(s=\sqrt{1.5r}+(r-1)\sqrt{\lambda/2}\), the minimizing
budgets are \(b=B\sqrt{1.5/r}/s,\ t=B\sqrt{\lambda/2}/s\).
At \(B=360,r=4\) these are about 48.029 and 55.962.

### Why charging the correction once matters

Using \(\lambda g_i R_i\) instead requires bounding the
correction multiplied by \(R_i\). Charging up to
\(1.2^{r-1}\) gives a weaker result. Even the unit coefficient
on the edge excess can fail on the relaxed polygon. At two
positions take \(h_1=h_2=1,\ g_1=1+c,\ g_2=1,\ x_{12}=1+c,
x_{21}=c\) for \(c=1/5\). The sum before scaling exceeds
\(1+\sum(g_i-h_i)+K_{12}\) by \(c^2\). This witness tests
the separate inequalities, without requiring simultaneous
realization by actual gate values.

Before the new residue argument, use \(D<1.664295\) and
the previous expected screen count. Or use the disclosure
through \(y=2^{24}\) already included in the dense model.
A true prime winner still wins after removing forced
composites, holding the scores and priorities fixed. By
[the product inequalities](quadratic_line_radius_strip_square_budget.md),
the new expected surviving fraction is below .10145 up
to the negligible progression endpoint. The full inverse
price is at most
\[
 \frac{1.782\log x}{3}
  \left(1+\frac1{2\log^2 x}\right)
  \exp\!\left(\frac{2^{66}}{x(x-1)}\right),\quad x=2^{36}.
\]
Multiply this by the new expected count plus \(r-1\)
positions of padding and by \(p_+ A\). The two local
probabilities combine as in the packet calculation below.

| Estimate at \(B=360\) | Group | Union bound | Both packets | Both with disclosure through \(2^{24}\) |
|---|---:|---:|---:|---:|
| Multiply by worst row | 3 | .651713 | .545531 | .508966 |
| Add correction and scale it too | 4 | .585949 | .500115 | .465732 |
| Scale only the masked term, equal budgets | 4 | .585122 | .499530 | .465176 |
| Equation (1), optimized | 4 | .583878 | .498650 | .464341 |

These preliminary bounds still pay for many divisibility
restrictions after the initial observations.

## Recovering the cost of every tested unit

Write the initial cell as \(a=a_0+Lh,\ W\mid L\), with
the [allowed transcript](prime_norm_half_lottery_tails.md).
Let \(D_L\) be the product of \(p/(p-1)\) over prime
divisors of \(L\) above the screen, and \(D_R\) the
corresponding product on residual blocks outside \(6L\).
Take \(D_L D_R\le D_*\) with the respective bounds
2.138976, 1.664295 or 2.141680 from the
[earlier prices](prime_norm_half_lottery_weights.md).
Delete positions forced composite by \(L\). Partition the
others into chunks of at most 128. For every position in a
chunk, record the first residual block where it fails to be
a unit, or record that it survives. Reveal the full residue
of every named block. The records partition the reference
space. These extra records are for the analysis only.

Each nonempty record describes a Cartesian product. On named
blocks the values are fixed. On each other block require
that the positions with later or absent first failures
all pass there. No other test applies. Keep just the residual
survivors and partition them into groups using this record.
A genuine prime survives and its rank can only improve by
deleting competitors. The proof also permits a rule that
already discards the nonunits before ranking, keeping the
preassigned tables. Changing the tables using other chunks'
failure records would invalidate this step.

Write \(U\) for independent uniform block residues. Let
\(U_i\) condition these residues on all required units at
position \(i\). On a record \(R\) where \(i\) survives,
\[
        U_i(R)=D_R U(R),\qquad U_i(\cdot\mid R)=U(\cdot\mid R).
                                                                    \tag{2}
\]
In this expression the subscript on \(D_R\) refers to all
residual blocks. It is constant across the partition.
The common law in (2) is a product, so choose all phase
cutoffs and gates under that law. The following verification
is needed because the physical prime law is only known on
small sets of blocks.

### Transfer with the record in place

On the shallow path under Dirichlet GRH let \(\mathcal P_i\)
be the actual prime-conditioned law in the initial cell.
Use \(\mathcal P_i\) versus \(U_i\). For the deep positive
sieve comparison use the normalized square versus \(U\).
In either case, condition first on the exact named residues.
For the remaining blocks let dirty mean violating the local
requirement of the record. Under the reference before these
remaining requirements let \(\alpha_\ell\) be the dirty
probability. Even with the unit restriction at \(i\),
\[
   \max\alpha_\ell\le 256/2^{22},\qquad
   \mu=\sum_\ell\alpha_\ell\le128\log D_R<98,\qquad
   \prod_\ell(1-\alpha_\ell)>e^{-99}.
\]
Each block contains at most two new prime factors. For each
factor there is one excluded class for each tested position.
The test at \(i\) is required on every unassigned block in
a surviving record. If its failure probability is \(\beta\)
inside a raw dirty event of probability \(\alpha\), the
conditional dirty probability is
\((\alpha-\beta)/(1-\beta)\le\alpha\). Use
\(1/p\le-\log(1-1/p)\) for the sum.

Consider the joint phase \(v=\prod_\ell v_\ell\) for a
product of gates. Apply inclusion and exclusion to the
remaining clean condition **on the whole phase**, taking
orders zero through 799. For \(j\) actual dirty blocks
the absolute error is at most \(\binom{j}{800}\), by the
alternating binomial identity and \(|v|=1\). The reference
mean of that bound is at most
\((98e/800)^{800}<2^{-1260}\). The physical mean has the
same bound up to the low-order arithmetic error. Every term
in either sum can be split into exact residue assignments
on the specified dirty blocks. The total absolute reference
mass of the signed expansion is at most
\(\prod(1+\alpha_\ell)\le e^{98}\).

For each such assignment use the
[centered prefix transfer](prime_norm_half_lottery_weights.md)
on the free blocks, centering at their unrestricted reference
means for this term. All fixed symbols contribute phases of
modulus one. The joint variance on the final clean law was
at most \(B^2\). Releasing the clean requirement on a block
adds at most \(4\alpha_\ell\) to its phase variance, by
centering at the clean mean and using diameter two. Freezing
any block removes its variance. Thus \(V\le B^2+392\) in
every term, independent of the number of extra frozen blocks.

| \(B\) | Retained degree | Prior arithmetic margin in bits | Remaining bits | Prefix norm saving in bits, down |
|---:|---:|---:|---:|---:|
| 420 | 220,000 | 776,668 | 657,880 | 3,060 |
| 360 | 160,000 | 1,444,942 | 1,326,154 | 2,029 |
| 312 | 120,000 | 285,302 | 166,514 | 1,489 |

The remaining margin charges \(64(128+800)\) bits for the
extra moduli, the same again for normalization and four
rounding bits. A nonempty unit-compatible assignment has
reference probability at least \(2^{-64(128+800)}\). The
[arithmetic discrepancy](prime_norm_half_lottery_votes.md)
for that assignment jointly with any centered term therefore
bounds both its relative mass error and the conditional
moment discrepancy after normalization. This also handles
the order-800 remainder. Summing the relative errors uses
the reference masses of the assignments. No inverse
probability of the full partition appears.

At retained degree \(d_0\) the saving
\((d_0-V)^2/(4d_0\log 2)\) exceeds 1,480 bits. Pay 46 bits
for the two prefix sums and constants. Including both signed
mass and clean normalization leaves more than
\(1480-46-197/\log 2>1149\) bits. Both remainders after
normalizing leave more than \(1260-2-99/\log 2>1115\)
bits. Consequently the unnormalized discrepancy for the
phase on each record is below \(2^{-1100}\) times its
reference probability. The same estimate for the constant
phase controls normalization. This ordering avoids multiplying
the sieve tail by the absolute coefficient sum of the
centered expansion.

The [finite Fourier norms](prime_norm_half_lottery_weights.md)
cost at most \(7\cdot116\) bits for any product used below.
Integrate, then charge the uniform truncation below
\(2^{-120}\) per gate on the bounded product. For (1) at
\(r=4\) there are at most \(3^3+2\) expanded terms. For
the other rules below there are at most eight row products
and seven incident corrections. All transfer and rounding
costs fit \(2^{-70}\) per position. Summing records uses
their probabilities, even when many positions fail together.

### Summing within a packet

Let \(S\) be the original screen count, \(S_L\) the count
after \(L\), and \(Z=D_L S_L\). In a chunk of \(m\)
positions, the expected number of residual survivors under
\(U\) is exactly \(m/D_R\). Use the same group charge for
each full group, padding one terminal group with at most
\(r-1\) artificial losers. A prime at \(i\) has initial
probability at most \(p_+D_L/\delta\) under Dirichlet GRH,
where \(p_+=1.30289\cdot10^{-8}\). Sum the conditional
row bounds by (2). The factor \(D_R\) cancels on the real
positions. Only padding pays the full combined price.

With \(a=A+2^{-70}\) an upper envelope for the probability
of a prime local finalist in a packet is
\[
   b=\mathbf1_{\{S\le3800000\}}\frac{p_+ a}{\delta}
          \left[ Z+D_*(r-1)(S/128+1)\right].                 \tag{3}
\]
Use twice the charge for two distinct initially specified
rankings. The cap and \(Z\le D_* S\) give \(0\le b<1\)
for every choice used in the final table.

### Combining the packets with adaptive initial data

Conditional on all slopes, coins and initial transcript,
the two physical anchors are independent uniform on their
respective progressions. A local finalist event only uses
that packet's residual anchor. Thus the probability of any
prime finalist is at most \(b_1+b_2-b_1b_2\) on that cell.
The global decision can use both packets. A required local
win must still exist. No unconditional independence assumption
on the winners is valid in general.

To average (3), first use independent ideal uniform residues
on both anchors. One can use a finite common multiple of all
possible initial moduli at fixed slopes and coins. A leaf has
mass \(1/(L_1 L_2)\). Under the finite words each factor
differs relatively by at most \(L_j/K\), so the final
nonnegative bounded expectation changes by less than
\(2^{-100}\). All permitted progressions have positive
length. The least anchor has \(166096762\) bits and the
largest initial lcm costs at most 33 million bits.

For a fixed slot, tilt the ideal law on that anchor by
requiring the label to be a unit at every new prime that
could be queried beyond \(W\). The affine coefficient
\(6\cdot2^d\) is invertible there. On each leaf the density
of this law relative to the original, for the extra primes,
is precisely \(D_L\) times its new unit indicator. Indeed
each unqueried prime integrates to one, also when the
queries depend on replies from the other packet. A higher
power of the same prime adds no further charge. The tilt
does not affect the residues at \(W\). Consequently
\[
             E[Z\mid W\text{ replies, slopes, coins}]=S.
\]
Tilting the two anchors at a pair of slots gives the
conditional product identity \(E[Z_1 Z_2]=S_1 S_2\)
under the same conditioning. Equivalently the two weighted
counts are martingales and revealing one anchor at a time
preserves their product mean.

Average (3) and its cross-product first with these identities.
The resulting envelopes depend only on the separate screen
counts. Those counts are independent over the original ideal
draws, even if a later adaptive transcript couples their
decisions. Removing the cap indicator when bounding each
mean and using \(E S=N\delta\) gives
\[
 u=p_+a\left[N+D_*(r-1)\left(N/128+1/.11\right)\right],
 \qquad \Pr(\text{success})\le1-(1-u)^2+2^{-100}.           \tag{4}
\]
The upper bound uses \(u<1\). The preliminary fixed-screen
comparisons instead take their one-packet means directly
with the corresponding fixed density and unit price.
The two-packet gain does not apply if a local ranking
consults the other packet's unsummarized residual anchor.

## Two different kinds of shortlist

For a single maximum take the previous polygon charge
\[
         A_{\rm max}=1/r+E_r,\qquad E_r=C(r-1)^2/(2B).
\]
Every pair uses budget \(B/(r-1)\). Two separately
specified maxima use \(2(A_{\rm max}+2^{-70})\) in (3).
Even if their initial transcripts are incompatible one
can sum the two already combined single-maximum bounds.
This gives at most .431026, .442734 and .462664 across
the three models for two such choices.

For the first two of one ranking, use the central soft
comparison \(p_{ij}=(1+H(x))/2\) instead of the upper gate.
At fixed data orient each pair independently according to
these probabilities. Let \(T_i\) be the probability that
\(i\) suffers at most one loss. It is a sum of products of
\(r-1\) gates, for zero losses and each possible single
loss. An edge disagrees with the true transitive order with
probability at most \(K_{ij}/2\). Hence
\[
 \mathbf1_{\{i\text{ in true first two}\}}
        \le T_i+\tfrac12\sum_{j\ne i}K_{ij}.
\]
Any tournament has at most three vertices with at most
one loss. For \(k\) such vertices the internal losses alone
number \(k(k-1)/2\le k\). A directed triangle attains
three. A second bound starts with the true transitive
orientation. Flipping an edge can increase the number of
vertices with at most one loss by at most one since only
one endpoint's loss count decreases. Thus
\[
 \sum_i T_i\le \min\left(3,2+\tfrac12\sum_{i<j}K_{ij}\right).
\]
Including the incident corrections gives
\(A_{\rm two}=\min(3/r+E_r,2/r+1.5E_r)\).
The better coupled result uses six positions in every
model. The uncoupled three-vertex bound alone gives
.444250, .452728 and .475437 respectively.

For eligibility and ranking, the groups have four positions.
For the maximum and separate maxima they have six, five
and five respectively. For the combined rule, only one
eligible maximum is covered. Taking two after an eligibility
test or changing an additive model after seeing its first
winner requires an additional comparison.

## The deeper path

The [positive sieve](prime_norm_half_lottery_votes.md)
omits all primes of the observations. Its bound for the
marginal at \(z=2^l\) is \(3D_L D_R/(\delta l\log 2)\)
up to the endpoint error. Its reference is \(U\) directly,
so the same cancellation uses \(m/D_R\) on each chunk.
It has over 7.5 million or 12 million bits of arithmetic
margin before the new charges at the original levels
52 million and 50 million. Even before padding the two-stage
union expressions exceed 2.12 and 2.33. They give only
the trivial probability bound.

For a limit of this calculation, give the dense estimate
every possible advantage within its current price formula.
Set \(D=1\), remove padding, ignore the initial transcript
and let \(l\) reach \(166096762/2\). Independently allow
\(B\) up to \(\sqrt{166096762/(2\cdot68)}\), using the
same 68 bits per order and retaining degree at least \(B^2\).
These two extreme budgets cannot be taken together in the
actual comparison. The convex expression \(1/r+E_r\)
has its integer minimum at eight for that budget, by checking
seven and nine. Even granting that formula beyond its
proven size range, the optimized expression for one maximum
is .18057057 or more. The resulting two-packet union
expression is at least .631507, and the formal packet
combination still gives .531806 or more. This diagnoses
a limitation of this sufficient bound. The deeper selector's
actual success remains unresolved.

## Replay and costs

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_half_lottery_eligibility.py
~~~

* The [replay](prime_norm_half_lottery_eligibility.py) checked
  5,418 binary orientation and mask cases, with ten orientations
  having three near winners. All 3,267 signed panels matched
  direct mask averages and both row bounds. They included
  15 empty, 120 single-eligible and 3,243 tied rankings.
  Adding the two margins changed 1,082 winners. With adverse
  ties, making \((0,0)\) beat \((-1,2)\) requires eligibility
  weight above two at unit rank weight, while making \((0,1)\)
  beat \((2,0)\) requires it below one half. Equal eligibility
  requires a positive rank weight. No one such linear combination
  implements the general rule.
* On the [overlapping period words](prime_norm_half_lottery_tails.md)
  all 6,006 starts agreed with the grouped calculation.
  Shifting only the period-fourteen observation changed 1,532
  choices. The exact CRT panel used 25,025 starts, six labels
  each and blocks 25, 7, 11 and 13. It produced 2,108 Cartesian
  records, 7,150 starts with shared failures and 30 empty
  survivor lists. All 86,400 survivors gave the stated unit
  cancellation. Deletion preserved every one of 17,739
  first- or second-place prime-hit events. Recomputing a toy
  cap after deletion changed 15,971 decisions. The finite
  signed remainder passed 36 full or partial word checks.
* On 11,025 paired starts the separate and joint tilted means
  agreed exactly. With shared data controlling the decision
  there were 1,225 and 735 individual successes and 245
  joint successes, three times the independent prediction.
  Three prime-power controls passed. The first run used
  default Arb precision for the initial constants. Repeating
  with 96 bits from initialization and including the sixth
  feasible product group gave the same rounded results. Two
  prime-researchers independently checked the mask algebra,
  conditional errors, tilted averages and shortlist bounds.
* Two low-priority single-thread runs used **2.34 M4 CPU
  seconds**, 2.54 summed wall seconds and 64,634,880 bytes
  peak RSS. Other tiny arithmetic checks were untimed.
  No GPU or cloud use. There was no training, predictive
  holdout consumption, measured enrichment or actual prime
  discovery at the target size.

Keep the [original proof prices](prime_norm_half_lottery_strands.md)
with depth \(110731001\) or \(166096019\). Conditional on
Dirichlet GRH, before the caps each slot and slope has over
\(2^{221461753}\) or \(2^{166096735}\) proof-eligible starts.
Charge 110,730,897 or 83,048,388 input bytes at 16–80 seconds
per started 41,524,201 bytes, 10,800 seconds setup, four
.001-second actions per slot, final selection and output,
75 reserve days, one deterministic proof and one independent
replay. Each proof path uses 553,654,609 or 498,289,591
squares at .0066899224 seconds and 996,578,221 or 830,483,167
linear steps at 0–.001 seconds. This leaves
15,375,589–17,368,916 or 16,448,608–18,109,703 seconds for
the screen, every residue, tables, scoring and follow-up,
memory, retries and handoff. A second full proof attempt
would incur its own costs. All shallow bounds already allow
perfect final selection. The [direct pilot model](prime_near_precision.md)
still gives 139,017–159,354 years for 50% on one M4 thread
and one T4 with independent final survivors, proof and replay.

The December 20 [EFF listing](https://www.eff.org/awards/coop)
and [rules](https://www.eff.org/awards/coop/rules) checks
apply. The $150,000 tier requires a distinct prime of at
least 100 million digits, earliest verifiable UTC deterministic
proof, open reproducible methods and code, timings and
hardware, unrestricted redistribution, independent checking
and an EFF-approved refereed publication and citation.

## Next experiment

The deep bottleneck is the frequency cost of multiplying
many comparisons. Test a multiscale expansion of a decision
on many gates. Replace low-frequency gates by finer ones
on successively smaller sets of comparisons, keeping each
expanded term within the joint phase budget. Seek a bound
on the leftover when several margins are near their cutoffs
together. Compare perfectly correlated margins, disjoint
rare errors and intermediate clusters. Charge any separate
conditioning by its true arithmetic price. Test on the
first positive in a fixed order before moving to the maximum.
A deeper exclusion needs a numerical ceiling below .50 at
a simultaneous feasible positive-sieve level and phase budget.
A positive selection proposal needs evidence of actual
prime enrichment and a full acquisition price.
