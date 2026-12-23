# Why the reversed grid score works on small rows

A small prime striking the source at a fixed address can force
the target at the same address to avoid that prime. Ranking by
this effect gave **4,411** two-pick wins on 14,848 miniature
rows against **4,189.85** expected for random pairs. Screening
the target itself through the same cutoff gave **6,704** wins.
An [independent replication](prime_norm_window_sampler_offsetcheck.md)
gave a smaller gain of 3.03% over random with a paired interval
including zero.

The effect becomes very small at the prize size. Under Dirichlet
GRH, a ranking that sees the indicated shifted cubic row of 64
columns through \(2^{64}\) has expected prime yield at most
**1.00000521 times** the corresponding fixed-site conditional
rate times its expected list length, plus \(2^{-80}\) per draw.
A complete shifted row of 16,384 has a factor of **1.000336**.
The observations and distribution matter to both bounds.

## Rule and measurements

In the [one-bit transfer experiment](prime_norm_window_sampler_flip.md)
a target differs from its source by \(mD2^j\) up to sign.
If \(p\) does not divide this displacement, the two zero residues
are distinct. For a uniform residue, the source-hit probability
is \(1/p\). Conditional on the target avoiding the prime, it is
\(1/(p-1)\). Hence the ratios for a hit and blank are
\[
 \frac{p}{p-1},\qquad \frac{p(p-2)}{(p-1)^2}.
\]
In the independent-residue comparison the product of the blank
ratios over primes from 23 through 251 is .98979794524. Dropping
a common positive multiplier gives the ranking score
\[
 S_i=\sum_{\substack{23\le p\le251,\ p\text{ prime}\\
                       \text{source hit at }i}}\ln\frac{p-1}{p-2}.
\]
Choose the two highest eligible positions, with one random order
per center to break ties. Apply that pair to each of its targets.
The formulas explain why reversing the earlier preference can help.

Fix the rule on fresh miniature centers at depths 9, 11 and 13,
with 3, 10 and 16 quotient bits respectively. Use the earlier
progressions, PCG64 seed \(219000000+a\) at depth \(a\), 512
centers and offsets 8,192 through 40,959. The first experiment
used offsets below 8,192. All source and target labels are
distinct, with a common eligibility mask through 19 per center.
Freeze the pair before checking prime status. Compare to the
first two early survivors and the first two target survivors
through 251 in the same tie order.

| Depth | Rows | Ranked | Random | Conditional random mean | SD | Direct target |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 9 | 1,536 | 580 | 546 | 554.675 | 18.545 | 848 |
| 11 | 5,120 | 1,664 | 1,542 | 1,539.498 | 31.920 | 2,496 |
| 13 | 8,192 | 2,167 | 2,070 | 2,095.680 | 38.504 | 3,360 |

At each eligible column pack the target primality flags across
all toggles into one word. Enumerate all unordered pairs of
columns and count the set bits in their union. This gives the
distribution of wins from a single uniform pair shared across
that center. The conditional random mean across centers is
4,189.85223 and SD 53.34245. The ranked result is 1.05278 times
that mean. An exact upper bound on the probability that independent
uniform pairs equal or exceed its win count is .000219135.
For \(a=15/14\) the [replay](prime_norm_window_sampler_offsets.py)
multiplies the rational averages of \(a^{\text{wins}}\) over
pairs at each center and divides by \(a^{4411}\). This is a
randomization comparison on this fixed sample.

All 950,272 target labels received FLINT primality checks.
Source construction through ranking, including blanks, took
.016491, .003722 and .003718 CPU seconds at the three depths in
one replay. Generating and checking all target rows, the direct
control and the pair reference took .042376, .116914 and
.192021 more. The independent depth-twelve replication used
599,040 other targets and exact integer score products. It
measured 2,656 wins against 2,577.79 expected, with 4,111 from
the direct target screen. The paired 95% descriptive interval
for the gain over random ran from −.052 to +1.723 percentage
points. These are small-grid effects.

## What the physical selector may observe

Use the [768-segment population](prime_norm_window_sampler_thin.md),
\(N=12582912,\ w=16384,\ K=2^{219000000},\ H=332192840\).
The unshifted and single-column arguments also apply to the
[affine rows](prime_norm_window_sampler_rails.md) on this layout.
Fix every input except the initial intercept \(x\), including
all displacements, independent training and random coins.
Reveal every intercept wrap and 200,000 leading and trailing
bits of \(x\) in total. Within a wrap interval each label has
form \(A_i+mx\). The relevant observations are those used to
decide that an individual address belongs to the list, including
any ranking and comparisons. They may differ by address. For
binary proof feedback use the list on the all-failure path.

Grant \(x\) modulo every prime between the original wheel
and \(2^g\), which gives the entire grid's strike data there.
For each remaining prime through \(2^h\) the observer has up
to \(w_*\) distinguished residues of \(x\). A reply is the
exact matching residue, if any, or a blank. The observer can
thus compute every hit, including repeats, among those positions.
Include the target's own residue through \(2^t\). Use one of
the following observation sets.

* **Unshifted row.** Use \(g=25,\ t=32,\ h=64\), up to 16,384
  distinguished residues per prime. Exclude the target residue
  above \(2^{32}\). For a unit-step row this allows all other
  positions through the last cutoff because their gaps are
  nonzero and less than the wheel. A fixed catalog of up to
  \(2^{1024}\) such sets can be used adaptively as detailed below.
* **Copies of one position.** Use \(g=22,\ t=27\). Also grant
  \(\lfloor x/D\rfloor\) for the [full displacement product](prime_norm_window_sampler_flip.md)
  \(D=\prod_{2^{20}<p\le2^{27}}p\). At the same position use
  any 64 toggles of the indicated 26,776,000 quotient bits
  through \(h=4096\), or one toggle through \(h=131072\).
  These choices can be adaptive. There are fewer than \(2^{25}\)
  possible digits per choice. Through \(2^{27}\) all their
  reports at that position are identical. Above that cutoff
  their target residues are disjoint from the original one.
* **One shifted cubic row.** Again use \(g=22,\ t=27\) and
  the quotient. Give a complete fixed 64-column window containing
  the target, or its whole row, through \(h=64\) on one chosen
  toggle. The window is fixed independently of the coefficients.
  The shift can be chosen using the public data. All earlier
  reports through \(2^{27}\) coincide with the target row's
  corresponding reports. At higher primes other columns of
  the shifted row can coincide with the target residue.
  The estimate below accounts for these coincidences.

In both shifted cases exclude the incomplete final quotient block
and every wrap boundary within one block length, charging the
[one-bit exception](prime_norm_window_sampler_flip.md) below
\(2^{-460}\). One may equivalently analyze the formal signed
displacements on the entire box and charge disagreements once.
The sign of a displacement is known from the quotient. Reveal the
entire public catalog within each side-information cell before
querying it. For adaptive selection assign the completed path to
one deterministic covering catalog entry. Finish its other queries
for free and replay the selection to check that assignment. In
the common independent law the consistent assignments are disjoint.

## Comparing the two laws

Use the [finite progression comparison](prime_norm_window_sampler_local.md)
under Dirichlet GRH. Once a side cell is fixed, let the subsequent
residues in the reference law be independent uniforms for \(x\).
For the prime reference law exclude the one target residue at
each prime. A side cell fixing a nonunit target has zero prime
contribution. For a unit cell the upper density factor before
later observations is \(1/[V_g(H-34)\ln2]\), where \(V_g\) is
the actual product of \(1-1/p\) through \(2^g\).

To justify that factor for signed calculations, use the common
integral of \(1/\ln(A_i+mx)\) on the cell's interval in every
prime count, as in equation (2) of the progression comparison.
Keep it until the signed expansion has been summed. Its normalized
upper bound follows from the log lower endpoint. Cell steps
have only the early prime support and powers of two. The quotient
splits into intervals. The cost of replacing cell lengths divided
by the step with exact cell counts is at most one per cell.
Every further consistent set of prescribed residues has endpoint
error at most \(2^{H/2+30}\) in the prime count. The ordinary
count has error at most one.

For either law \(T\) counts primes with nonblank replies.
Its independent mean is bounded by
\[
 M=w_*(1+2^{-g})\ln\frac{h\ln2+1/(2h\ln2)}
                              {g\ln2-1/(2g\ln2)}
\]
from the [Euler product estimates](prime_norm_window_sampler_occupancy.md).
For each completed catalog entry write the output event as a
function \(f(B)\in[0,1]\) of the set \(B\) of labeled positive
replies, extending it to inconsistent assignments. Truncate its
subset expansion just before order \(k\). The approximation is
\[
 \sum_{\substack{J\subseteq B\\|J|<k}}
                 \sum_{U\subseteq J}(-1)^{|J|-|U|} f(U).
\]
For \(|B|<k\) this is exact. Otherwise the coefficient of a
given \(f(U)\) for \(|U|=l<k\) has absolute value at most
\(\binom{|B|-l}{k-l}\) by the alternating binomial sum.
Including the true value, the error is at most \(2^k\binom Tk\).
This positive polynomial can also be transferred by the same
endpoint comparison. Its independent mean is at most
\((2eM/k)^k\). Upper bound the tail \(T\ge k\) the same way.

For \(2^c\) catalog entries the absolute coefficient sum of the
truncation and error envelope costs at most
\(2^{c+3}(2e\,2^h w_*/k)^k\). Each monomial has at most \(k\)
primes. The side-cell count uses ten wrap bits, 200,000 outer
bits and either 47,000,000 bits at \(g=25\) or
\(4706284+31063213\) at \(g=22\). The first product bound follows
by Jensen, with upper 46,924,197 bits. The second uses the
dyadic lower sum for \(\log_2 D\), equal to 187,936,788.
In particular the entire quotient is covered. The [replay](prime_norm_window_sampler_offsets.py)
checks all five parameter rows including
\(113000000+\text{side bits}+kh<H-34\) for the progression
moduli. After charging the cells, catalog and coefficients
against \(219000000-H/2-30\), more than 100,000 bits remain.
For the small-error column below the rounded values are upper
bounds on \(\log_2(2^c(2eM/k)^k)\).

| Observed data | \(w_*\) | \(k\) | \(c\) | Log error | Relative upper |
| --- | ---: | ---: | ---: | ---: | ---: |
| Unshifted row | 16,384 | 87,000 | 1,024 | −3,529 | 1.00002036 |
| Copies to 4,096 | 64 | 4,000 | 1,600 | −2,946 | 1.00002991 |
| Copy to 131,072 | 1 | 125 | 25 | −150 | 1.00000104 |
| Shifted 64 columns | 64 | 720 | 25 | −659 | 1.00000521 |
| Shifted full row | 16,384 | 101,000 | 25 | −8,393 | 1.00033544 |

Through \(2^t\) the density ratio for a reply is at most
\(p/(p-1)\). Above that cutoff a blank is less likely in the
prime law whenever the tested residues exclude the target,
and a positive has ratio at most \(p/(p-1)\).
For the first three rows the later ratio is therefore at most
\(\exp(k/2^t)\) on the retained records.

## Charging possible alignments of other columns

For a fixed digit and either sign the shifted position in the
same column cannot share the original target's hit at \(p>2^{27}\).
For another column, freeze all coefficients except the segment's
linear coefficient. This coefficient is uniform on the whole
box, and the difference in column indices is a unit modulo every
such prime. Thus at most \(w_*\) possible linear-coefficient
residues per prime give any coincidence. Average this estimate
before exposing the coefficients. At \(l\) distinct primes, the
CRT count is at most twice the product of the local fractions,
since \(64l<219000000\). If \(B\) counts primes with any
coincidence, this gives
\[
 \Pr(B\ge u)\le 2(M'/(u-l))^l,\quad
 M'=w_*\ln\frac{64\ln2+1/(128\ln2)}
                        {27\ln2-1/(54\ln2)} .
\]
Use the factorial moment \(\binom{B}l\). Sum over both signs,
\(N\) targets and at most \(2^{25}\) digits. At fixed good cells
also bound the prime reference event \(T\ge v\) by
\(2^{25}(M/(v-l))^l\) over the catalogs. Use
\((l,u,v)=(128,325,360)\) on 64 columns and
\((1024,20000,25000)\) on the whole row. The former exception
is below \(2^{-150}\) and the latter below \(2^{-128}\) in both
cases. A possibly favorable blank can occur only at one of the
\(u\) coincident primes. Thus the later likelihood factor here
is at most \(\exp((u+v)/2^{27})\). This argument uses the cubic
population's random linear coefficient.

## Consequence for selection

Let \(F_i\) be the event of nominating a given position and let
\(\Lambda\) denote the later likelihood factor. The two comparisons
give the following bound after summing over addresses:
\[
 \Pr(\text{any nominated prime})
 \le \frac{\Lambda\sum_i\Pr(F_i)}{V_t(H-34)\ln2}+2^{-80}.
\]
Indeed the worst catalog truncation error is below \(2^{-150}\)
per target per comparison, the additional tail below \(2^{-128}\),
and \(N<2^{24}\). The allowance covers the sums and exceptional
cells. The fixed-site rate conditional on survival through \(2^t\)
is at least \((1-2^{-100})/(V_t H\ln2)\) by the
[progression](quadratic_line_radius_strip_grh.md) and
[early survival](prime_norm_window_sampler_occupancy.md) estimates.
Taking the ratio gives the last column. It compares expected
yield at equal direct screening depth, with the additive error
retained. It excludes rules obtaining extra direct information
about the target or comparing unrestricted late data globally.

For two proposals the first row gives an upper probability
of .000000343496. The shifted full row gives .000000290035.
Even perfect computation of these features falls far short of
the required half odds. The replay also verified 17,017 small
residue assignments, 81 adaptive paths and 9,207 truncation
controls. A separate calculation reproduced all three
noncoincidence thresholds and the progression size budgets.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_sampler_offsets.py
~~~
