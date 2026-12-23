# Consecutive transitions in short-fraction dictionaries

## Protocol · December 21, 2026

Use the [same screened inputs, physical paths and eight saved
draws](gfn_discovery_batch_frontier.md) throughout. Change only
the accounting for a pair of successive projective updates.
Predict a peak floor above 600 distinct entries on either quota
at the synchronized boundary. Test this by counting first exits
from globally reachable fractions. Check monotone integer
profiles up to peak ten and a deliberately nonmonotone control.
Check local projective scaling, the three-lane example and the
seven-step obstruction. Reject the bound on any contradiction.

For staggered starts predict a stronger occurrence floor than
the previous 11,018,573,576 / 11,215,518,926 using the **last**
defect of each marked window. Test a weighted even/odd bound
first, then refine by assigning weights according to projective
height. Require all edge inequalities to hold in exact arithmetic
for both bits and every height class. Report only certified
bounds. Keep the same one-sided sampling event, the same
183,520,000 cutoff and the same cost assumptions. No new
draws, labels, training or hardware runs. Use single-threaded
local scalar arithmetic.

## Projective heights and local equality

Use \(L=2^{23}\), \(K=\mathbb Q(\zeta_{2L})\), \(B=16xy\)
and \(N_B=B^L+1\). Keep all hypotheses of the
[three-lane bound](gfn_discovery_batch_frontier.md#a-sharp-three-lane-capacity).
In particular the ideals \(I_B=(\zeta-B)\) of norm \(N_B\)
are pairwise coprime on this screened grid. Each entry is
a nonzero fraction \(A/C\) with integral power-basis arrays
of length L and coefficient magnitudes below \(2^{40}\).
Each lane must have a valid representation with unit
denominator. Group equal projective values at a layer, even
if different representatives work on different lanes.

For any integral representative define its content ideal
\(D=(A,C)\), the sum of the two principal ideals. Use the
base-two projective height
\[
 h(A/C)=\frac{1}{L}\left(\sum_\sigma
 \log_2\sqrt{|\sigma A|^2+|\sigma C|^2}
 -\log_2\operatorname{Norm}D\right).
\]
The sum uses all L embeddings. Common scaling cancels by
the product formula, including when a representative has
nonunit denominator. Parseval and the geometric mean give
\(h<52\) since the mean squared pair norm is below
\(2L\cdot2^{80}=2^{104}\).

For distinct projective values \(\beta=A/C,\ \gamma=P/Q\)
that reduce equally at m distinct supplied bases, write
\(\Delta=AQ-PC\). The ideal \((\Delta)\) is divisible by
\((A,C)(P,Q)\prod_B I_B\). Indeed, at each prime ideal
first divide out the two local common valuations. The
remaining primitive pairs differ from any other primitive
representatives by local units. Equality in the quotient
then supplies the full additional valuation of the lane
ideal. This also works at prime powers. A raw determinant
alone can count spurious coincidences. For instance the
pairs \((7,7),(26,1)\) have determinant \(-175\) but
primitive determinant \(-25\), giving no equality modulo 7.

At each embedding the determinant is bounded by the product
of the Euclidean lengths. Taking norms and dividing out the
two contents gives, for \(m>0\),
\[
 39.59m < m\log_2 B_{\min}
 < L^{-1}\sum_B \log_2 N_B \le h(\beta)+h(\gamma),
 \qquad B_{\min}=16\cdot52097788600.
\]
The arithmetic uses \(B_{\min}^{100}>2^{3959}\) and
\(3^{200}<2^{317}\). Squaring a pair squares its content
ideal and changes its Euclidean length from u to a value
between \(u^2/\sqrt2\) and \(u^2\). Scaling one coordinate
by three raises height by at most \(\log_2 3\), since the
finite correction can only decrease. Scaling the other
coordinate gives the inverse change projectively. Hence
for \(f_b(\alpha)=3^b\alpha^2,\ b\in\{0,1\}\),
\[
 2h(\alpha)-\tfrac12-b\log_2 3
 \le h(f_b(\alpha))\le 2h(\alpha)+b\log_2 3 .
\]

A defective update from \(\alpha\) to \(\beta\) means
\(\beta\ne f_b(\alpha)\) in K, with equality on every
using lane. For a fixed bit and pair it admits at most
three lanes because \(3\cdot52+1.585<4\cdot39.59\).
If \(f_b(\alpha)\) itself has a short representative, the
bound drops to two since \(104<3\cdot39.59\). If that
exact child has a further exact short child, then its
height is below \((52+0.5+1.585)/2=27.0425\). The
bound drops to one since \(52+27.0425<2\cdot39.59\).
These comparisons use global values, even if the exact
children appear only in the paths of other lanes.

## First exits on the fixed seven-bit word

At the final mixed bit followed by six plain squares the
word is 64. The [two valuations above three](gfn_discovery_batch_frontier.md#seven-consecutive-global-transitions)
rule out seven global updates for any nonzero starting
value in a short dictionary. Let \(P_0\) contain all
initial projective entries and set \(P_{i+1}\) to the
intersection of \(f_{b_i}(P_i)\) with the next dictionary.
Ignore local use restrictions in forming these sets.
Write \(p_i=|P_i|\). A fixed bit gives one successor, so
\(G\ge p_0\ge\dots\ge p_6\ge p_7=p_8=0\), where G is
the largest layer size and \(p_8\) is padding.

Every lane has a first transition from \(P_i\) to a
target outside \(P_{i+1}\). This transition is defective.
At least \(p_{i+1}\) sources have an exact short child and
at least \(p_{i+2}\) have two exact steps. For each outside
target their combined capacity is at most
\(3p_i-p_{i+1}-p_{i+2}\), allowing additional losses from
mergers for free. The number M of distinct lanes satisfies
\[
 M\le\sum_{i=0}^6(3p_i-p_{i+1}-p_{i+2})(G-p_{i+1})
 \le 4G^2 .
\]
To prove the second inequality raise \(p_0\) to G. With
\(d=p_1-p_2\), expansion gives
\[
 3G^2-d(G-d)+\sum_{j=3}^6
 \left[p_j(G-p_j)-2p_j(p_{j-1}-p_j)\right].
\]
Each summand is at most \(G^2/4\). The relaxation attains
equality for \(p_1=\dots=p_6=G/2\) and even G. Dropping
monotonicity fails at \(G=1,\ p=(1,0,1,0,0,0,0)\), where
the displayed sum before expansion is five.

For 1,562,424 / 1,578,221 jobs, the synchronized peak thus
rises from 273 / 275 to **625 / 629**. In dense signed
41-bit pairs this takes 53,739,520,000 / 54,083,452,928
bytes, against 199 pairs fitting in 16 GiB. This applies
to the seven-bit junction itself, independently of any
shortcut around the first few mixed steps. Streaming and
compressed or implicit dictionaries require separate costs.

## Last defects with staggered starts

Keep the [same eight exponent observations](gfn_discovery_batch_frontier.md#physical-activity-and-simultaneous-confidence)
and sampling law. On the original one-sided 95% confidence
event the 3,600,000 screened inputs contain at most
1,124,438 rows failing the cutoff. Every filled list of
the stated sizes then contains a core of R = 437,986 /
453,783 rows with at least \(T=183520000\) marked starts
each. The same event supports both lists and all the
deterministic refinements below. There is no additional
sampling or selection of a new cutoff.

Keep just these R rows. Starts may be staggered but steps
are contiguous on each lane. At each time t let \(A_t\)
be the number of marked eight-step windows beginning there.
The first three bits of a marked word are nonconstant,
so its value lies in [32,223]. The valuation obstruction
requires at least one defect. Assign each such window to
its **last** defect, at edge \(j=0,\ldots,7\). Its target
has \(r=7-j\) exact successors along that lane. Iterating
the lower height inequality implies a strict target bound
\[
 H_r=2.085+(52-2.085)2^{-r}.
\]
If source and target have upper height bounds u and v,
the two bits together charge at most
\[
 c(u,v)=\sum_{b=0}^1
 \left\lfloor\frac{2u+1.585b+v}{39.59}\right\rfloor
\]
distinct lanes per pair in one window. This overcounts
some cases, which is safe for a lower bound on work.

### Height-independent weighting

Writing \(g_i\) for total distinct values at layer i, we
obtain \(A_t\le\sum_{j=0}^7 c_jg_{t+j}g_{t+j+1}\), where
\(c_j=c(52,H_{7-j})\) gives \(4,4,4,4,4,5,6,6\).
Assign the nine positions weights
\[
 (1,4,1,4,1,4,5/4,24/5,5/4).
\]
Adjacent products give exactly \(c_j\). Let \(E_t,O_t\)
be the weighted sums of the corresponding even and odd
positions. Their product includes all these adjacent
terms. Since \(A_t\le R\), Cauchy–Schwarz gives
\[
 RT\le\sum_t A_t\le\sqrt R\sum_t\sqrt{E_tO_t}
 \le \sqrt{R(11/2)(84/5)}\sum_i g_i .
\]
The occurrence floors become 12,635,066,422 / 12,860,904,873.

### Sharing a height class between neighboring edges

An entry serving as target and later source keeps its
projective height. Split each layer into A for heights
at most 8.325, B for the interval (8.325,27.043], and
C above 27.043. For \(j\le4\) the required target lies
in A since \(H_3<8.325\). A source in A would give no
lanes, since \(3\cdot8.325+1.585<39.59\). A source
in B has at most two lanes over both bits. At \(j\le6\)
the target cannot be in C since \(H_1<27.043\).

Take \(k=123/70\). Give each occurrence a weight depending
on its class and position inside the window.

| Class | 0 | 1–5 each | 6 | 7 | 8 | Sum |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| A | 0 | 4/k | 4/k | 4/k | 4/3 | 708/41 |
| B | k/2 | k/2 | 5/k | 6/k | 2 | 116507/8610 |
| C | k | k | k | 3 | 2 | 173/10 |

For every adjacent pair of classes with upper endpoints
u and v, their weight product is at least
\(c(u,\min(v,H_{7-j}))\) whenever the target class
is possible. The [checker](gfn_discovery_batch_pairs.py)
verifies all 72 inequalities using rational arithmetic.
For instance at edge five the target in B has height
below \(H_2=14.56375\), so a C source gives at most
five lanes and the corresponding product is \(k(5/k)=5\).
At edge seven two C entries give \(3\cdot2=6\).

Again \(A_t\le E_t O_t\), now summing occurrences with
the class-specific weights. Every occurrence is charged
at most \(173/10\) across all positions, because its
class is intrinsic. The arithmetic-geometric mean bound
then yields
\[
 RT\le\frac{\sqrt R}{2}\sum_t(E_t+O_t)
 \le\frac{173\sqrt R}{20}\sum_i g_i,
 \qquad \boxed{\sum_i g_i\ge \frac{20T\sqrt R}{173}}.
\]

## Costs and reproduction

| Jobs | Layer-entry floor | T4-years at borrowed rate | One-year break-even ms | Single write years |
| ---: | ---: | ---: | ---: | ---: |
| 1,562,424 | 14,040,979,571 | 2.883197488 | 2.247535497 | .119552105 |
| 1,578,221 | 14,291,947,233 | 2.934731594 | 2.208068606 | .121688973 |

The [borrowed price](gfn_branch_roaming.md#result) is
6.48008869930816857 ms per layer-entry occurrence. A
single dense write uses 85,983,232 bytes at 320 GB/s.
These are separate sensitivities granting all other
costs for free. The occurrence bound counts use within
a layer even when an earlier value is cached. Hardware
costs, delivery, independent validation of the sampling
receipts and the price transfer remain open. The model
charges every selected power on the full list. It does
not address early stopping, arbitrary pauses, powering
recodings or skipping stretches of the literal updates.

Credit 0% elapsed saving and 1×. The [complete matched
campaign](gfn_skip_weave.md#campaign-sensitivity) remains
112,524.879600 / 113,642.206628 T4-years at 50.008836246% /
50.008867697% modeled probability of discovery and proof.
This includes generation, screening, transport, recovery,
retries, deterministic proof, independent replay and audit.
The measured supply is 3,129,803 through 46 bits. Deeper
supply, density and throughput remain projections. This
combinatorial test used no ranking features, training,
inference or prime labels. The next decisive test is an
explicit schedule carrying the required projective values
across layers at less than the break-even cost, including
routing and recovery of each lane.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B gfn_discovery_batch_pairs.py
~~~

A local M4 run used .10 CPU / .11 elapsed seconds, maximum
resident set 18,792,448 bytes. It checked 43,757 monotone
profiles, 729 partial deterministic graphs, the fixed and
192 marked words, the local projective controls, the
three-lane substitutions and all typed edge inequalities.
No GPU, cloud use or new physical samples.
