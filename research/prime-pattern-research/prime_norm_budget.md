# Probe counts for the ordinary norm tree

## Law and conditioning · 2026-12-19

Use the [full reverse two-band construction](prime_scalar_bands.md).
Write \(H=332192840=2k,\ X=2^H,\ K=2^{k+400},\
J=K/2^{32},\ l=2^{21}-1\).
A fixed slope has \(s=m\Delta-t\). The slope variable has
\(J/8\) consecutive choices in an arithmetic progression of
step seven. The raw anchors are \(A=A_0+ma,\ 0\le a<K\).
Here \(2^{k-457}\le m<2^{k-456}\), with every prime through
\(l+1\) and the \(l\) extra inert guards. At each slope draw
independent anchors, capping each rejection sampler at 64 tries.
The acceptance probability exceeds .803. Every interior label
is a unit at every prime of \(m\).

The [tree](prime_norm_tree.md) uses the count of **all** positive
odd norm representations. Counts and costs below do not require
Dirichlet GRH. The prime-supply and discovery inputs later do.

## How many points can occur?

Put \(\chi=\chi_{-3}\) and
\[
 \mu=L(1,\chi)\prod_{p\mid m}(1-\chi(p)/p)
     =\frac{\pi}{2\sqrt3}\prod_{p\mid m,\ p\ge5}(1-\chi(p)/p).
\]
The [old outward product](prime_cache_edges.md) through \(2^{20}\)
is below one including the prefactor. Each added factor is at
most \(p/(p-1)\). Divide the [full upper wheel ratio](prime_shared_inverse.md)
by the [Rosser–Schoenfeld lower bound](quadratic_line_radius_strip_square_budget.md)
on the old one to obtain \(\mu<1.174727\).

For each \(N=A+i s\) with fixed \(s,i\), the
[Eisenstein count](quadratic_line_radius_strip_riesel.md) gives
\[
 r(N)=\tfrac12\sum_{u\mid N}\chi(u)
       =\sum_{u^2<N}\chi(u)[u\mid N].
\]
Here \(N=1\bmod3\) is a nonsquare. On an intersection of failed
guards the anchor variable occupies one residue modulo a product
\(g\) of guard primes. Combine coincident failures at a prime,
and omit incompatible intersections. Each \(u\) with a hit is
prime to \(m\). Its cutoff is a suffix of the anchor interval,
and the two residue conditions give one class modulo \(gu\).
The count divided by \(K\) differs from the suffix fraction
times \(1/(gu)\) by at most \(1/K\). The total rounding error
over all \(u\) is at most \(2^{-400}\).

Swap the suffix fractions back to an average over all anchors.
For each anchor the sum of \(\chi(u)/u\) through \(\sqrt N\)
on units of \(m\) differs from \(\mu\) by at most
\(2^{\omega(m)+1}/\sqrt N\). This follows by inclusion and
exclusion over the prime support of \(m\) and partial summation
of the character, whose partial sums have absolute value at most
one. Use \(\omega(m)<2^{22},\sqrt N>2^{k-14}\).
Thus each intersection contributes \(\mu/g\) with absolute
error at most \(2\cdot2^{-400}\) before conditioning.

The counts are nonnegative, so Bonferroni through orders 14 and
15 brackets the accepted expectation before division. The guard
mass is below .22. Summing errors over at most
\(\sum_{j=0}^{15}\binom{2l}{j}\) intersections, including the
density remainder \(.22^{15}/15!\), and dividing by .803 gives
a conditional error below \(2^{-65}\) per slot. The directed
calculation gives **less than 2,463,579 expected points per read**
at every fixed slope. Use \(E_0=2467000\) throughout for slack.
The chance of overflowing the count ring on any one read is at
most \(E_0/2^{61}\).

## Points from distinct slots in the same node

For level \(b\le64\), either an odd \(x\) class modulo \(2^b\)
or an exponent class \(e=(x^2-1)/24\bmod2^{b-1}\) has local
fraction \(2^{1-b}\). For the latter use the four roots modulo
\(2^{b+2}\) proved in the [tree note](prime_norm_tree.md).

For any \(i<j\) write \(z=a+i\Delta\). Enlarge its range to the
whole interval of at most \(K+lJ\) choices. Then let \(\Delta\)
range independently over all \(J/8\) choices. At a fixed \(z\)
the second label progression has step \(M=7(j-i)m\), with the
same prime support as \(m\). Both progressions stay positive
and below \(X\) even after the enlargement, because the shift
is at most \(lmJ<X/2^{67}\) and the [original upper edge](prime_row_shared.md)
is below \(511X/512\). All local targets remain units.

For completeness, the [ellipse count](prime_cache_edges.md)
applies at both step sizes. For a shell of \(T\) progression
positions with step \(M\), its area in the positive quadrant is
\(\pi MT/(8\sqrt3)\). At the two-power part each odd \(x\)
has four \(y\)'s for a target seven modulo eight. At three the
number of pairs modulo three is six. At every other odd prime
it is \(p-\chi(p)\). All odd-prime lifts multiply counts by
\(p\) per extra power because the conic is nonsingular there.
Thus the main count divided by \(T\) is \(\mu\), or
\(2^{1-b}\mu\) when restricting to the chosen node.

Tiles of side \(2^{k-200}\) suffice. Either step is below
\(2^{k-432}\), the shell area exceeds \(2^{2k-94}\), and the
axes and monotone arcs touch fewer than \(64\cdot2^{200}\)
tiles. In each tile the multiplicity of every residue pair is
within relative \(4\cdot2^{-232}\) of the area ratio. Counting
whole tiles also at the boundary gives relative error below
\(2^{-90}\), even for the restricted bin, because the same
residue set is used in every tile.

First count the unrestricted first-slot points across all \(z\).
Each fixes the bin for the second count along \(\Delta\).
Divide the resulting upper bound by \(K(J/8)\) and then by
.803 for the single accepted draw. For the number \(V_b\)
of unordered point pairs from **different** slots in the same
bin this yields
\[
 E V_b\le\binom l2(1+2^{-11})(1+2^{-90})^2
         \mu^2\,2^{1-b}/.803 < 1.725\cdot2^{42-b}=:V_b^*.
\]
This averages over the original slope. It needs no independence
among slots or representations. For several reads at that same
slope use linearity and a union bound. Points on the same label
may repeat in a bin without harming its recovered parity.

## Requests and budget

At level \(b\) the expected number of nodes requiring a split is
bounded by
\[
 I_b=\min\left(2^{b-1}, E_0/3,\
           E_0/(2^{21}+1)+V_b^*/2\right).
\]
Each split contains at least three points. Unless oversized,
it is mixed and contains at least two cross-slot pairs. At a
terminal node charge any mixing, even where the two-point shortcut
would resolve it. Start with every node at level \(b_0\), using
one child query per split after that. At terminal level \(B\)
the mean count and the mean sum of relative progression lengths
are bounded by
\[
 W=2^{b_0-1}+\sum_{b=b_0}^{B-1} I_b,\qquad
 W_{\rm rel}=1+\sum_{b=b_0}^{B-1}2^{-b}I_b .
\]
The second expression measures work if an input shrinks exactly
as \(1/2^{b-1}\). This is the shortened cyclic stride. For the
unary lists it is the leading density term, with a bounded
endpoint error per progression.

At depth 64 the expected number of requests is below 3,597,688
per read for all tested starts through level 21. Resolving only
zero and one gives a looser bound of 53,904,152. The weighted
upper decreases from 11.661 whole-list equivalents at the root
to 1.661 starting at level 21, which uses \(2^{20}\) initial
queries. At that level each shortened exponent range is smaller
by a factor \(2^{20}\). This is a comparison of upper bounds.

Use the [accepted prime rates](prime_scalar_bands.md) under
Dirichlet GRH with
\(u=.26347447784,\ v=.26347593000,\ c=.06941920653,\
\epsilon=.000000156412\).
The supply exceeds \(2^{k+374}\) prime anchors per slot at every
slope. With \(q\) attempted reads, capacity \(a=1,2\) and a
total cap \(L_*\) on the number of queries, a lower bound is
\[
 (u-c/a)\sum_{j=0}^{q-1}(1-v)^j
 -q(\epsilon+E_0/2^{61}+V_B^*)-.002002-2^{-60}
 -qW/L_* .                                                   \tag{1}
\]
Use the [common-slope stopping law](prime_row_shared.md).
For the last term, pre-sample all reads even when a proof
would stop early and apply Markov to their total. In the ideal
tree stop at depth \(B\) even on an ambiguous input. Couple
execution to it until the first error. All rates charge zero
prior exclusions. The sampler failure for 12 reads is below
\(12(1-.803)^{64}<2^{-140}\), and the proof-distance error
still fits the remaining \(2^{-60}\) allowance. Assume the
inherited .002002 absolute execution loss covers the entire run,
including the enlarged schedule. Only one deterministic proof
and one independent signed replay are attempted.

With .012 allocated to the cap, the [rational calculation](prime_norm_budget.py)
gives the following lower bounds, rounded down.

| Last level | Four singleton reads | Three pair reads |
| ---: | ---: | ---: |
| 50 | .47882756 | .48713595 |
| 54 | .50409611 | .50608737 |
| 56 | .50535954 | .50703494 |
| 64 | .50577904 | .50734956 |

The full bitmap permits the stronger capacity-two bound on any
read count, because every set of one or two marks can be read.
Choose \(L_*\) by dividing \(qW\) by the available slack in
(1) above .502 before its final term, rounding the result up.
Among 3 through 12 reads and the four depths, **six reads at
depth 64** give the smallest sufficient cap, **95,662,144**
queries. This uses less than .22564962 of probability for the workload
tail, a conservative estimate of the cap cost. Seven reads
require 96,060,056 queries by the same method.

Allow 553,315,605 squares and 774,438,373 linear operations per
proof path at .0066899224 projected T4 seconds per square and
zero to .001 per linear operation. After both paths, 75 reserve
days, two setup hours, 12–60 seconds for proof inputs and one
additional hour for bitmap handling there are
**16,092,986–17,641,911 seconds**. This permits an average of
**168.22–184.41 ms per query** at the cap, including acquisition,
all extra setup, CRT, retries, memory and validation. Pack the
six rejection sequences and shared slope into at most 7,993,409,459
random bytes, generated progressively. The cap corresponds to
2,295,891,456 bytes of reply payload at three 64-bit words each.
One slot bitmap is 256 KiB. A depth-first traversal needs only
one waiting sibling per level, besides the query implementation.

## Cost of the implemented reader

The reduced reader scans the separate unary inputs. Even at
level 64 this is prohibitive. For \(x,y\le2^{k-2}\) the raw
values satisfy both clips. Each \(e\) class admits at least one
progression modulo \(3\cdot8L\) after requiring \(3\nmid x\),
and each \(f\) class one modulo \(32L\), with \(L=2^{b-1}\).
Thus each shortened list has more than \(2^{k-b-7}\) entries.
Folding at stride \(R/L\) merges at most \(l\) terms in each
residue on either side, since each original exponent occurs
once. Their count remains nonzero modulo \(2^{61}\). Even
after folding there are more than \(2^{166096328}\) nonempty
groups per operand at the shortest tested stride. At one bit
per group and 320 GB/s this exceeds \(2^{166096261}\) years.
The bound concerns visiting those input groups explicitly.
The query budget requires a different way to obtain the three
particular output coefficients. No physical reader is priced.
