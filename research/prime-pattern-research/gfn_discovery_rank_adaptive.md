# Can a sequence of private observations change the ranking?

## Protocol before the pivot census · December 21, 2026

Extend the [separate message comparison](gfn_discovery_rank_messages.md)
to a decoder choosing which odd seed to visit next and what to ask
based on all previous answers. Each seed gets one turn and up to
one GiB. Permit stopping, order changes, arbitrary prefix-dependent
encoding and all the prior binary outcome feedback. Keep the
same physical candidate pool, costs, pre-existing sieve and ideal
independent hidden table. No target labels or target powers.

For a fixed r-set of rows consider an intermediate law. Simulate
ordinary independent answers up to the first use of a seed in
a still constrained row. Erase the incident constraints when
resampling this response and leave the rest on unvisited seeds.
Charge KL of the response jointly with the remaining raw columns
by the sum of response drift, mutual information and remaining
law drift. Index replacements by a charged first encounter.
Sum over first encounters using Cauchy and compare to charging
every row the maximum weight. Check that unvisited columns
have the required product law at the point of comparison.

Use an exact bound on the worst pivot cost for each physical row.
At pivot j the other coordinates exclude at most the gcd of their
positive exponents divided by k. To count exceptional rows without
building the full grid, count products whose odd exponent vectors
have exactly one nonzero entry modulo each d from 2 through 10.
Use the two fixed 2,400-element axes. Charge even duplicates,
discarded perfect powers and pre-screen failures in the exception
total. Compare sparse counts with direct small enumeration, include
repeated seeds and show why unit cost cannot be assumed everywhere.

Preserve the uniform 1,500,000-to-quota tier and the odd 13-term
truncation. Require the weighted bound to exclude a .5% cut in
the product order at one GiB per seed for both densities. Check
whether this larger observation class can still exclude a .35%
cut and whether it improves on the original separate-message
estimate. Test a finite adaptive decoder with prefix-dependent
orders and answers. Include a bad control allowing a joint answer.
Use one low-priority M4 thread offline. Count the capacity of every
possible transmission including lengths. Request an independent
derivation or inversion before using any new threshold.

## Result for the adaptive decoder

On the same [conditional physical-grid model](gfn_discovery_rank_messages.md#result-with-separate-observations),
matching the product order requires at least **1,557,824 /
1,573,763 tests** at one GiB per visit. The budgets are
1,562,424 / 1,578,221. This excludes a .35% cut in either
case. Taking the true multiplicities into account strengthens
the earlier numerical bound even though more policies are
allowed. The new inequality also holds for fixed encoders.

The decoder can ask for a different function of each seed's
whole sequence, choose the order adaptively and stop at will.
Append unused visits with constant responses. Condition on
independent policy randomness, prescribe misses and pad the
slate as in the earlier calculation. Each seed speaks once.
Its only inputs are its own sequence, the public data and
the earlier transcript. Count lengths, delays and silence
against the alphabet. Revealing the complete earlier sequences
to later encoders would change this model. Keep the independent
hidden columns and terminal coins, all finite cutoffs, exact
79-bit floors, public signs, inventory bounds and archived
sampling events. The 3,129,803 survivors through 46 bits
remain the hard ceiling on the wider inventory. The following
bounds concern mathematical hits on capped lists.

## Removing conditions in the order of observation

Fix an r-set S of eligible rows. Compare the law of the
transcript given their joint success with its ordinary law.
The independent terminal coins cancel from the conditioning.
For each unvisited set retain just the rows in S whose support
has never been visited. A visit is charged when it meets a
retained row. Every path has at most r charges.

Define law \(P_i\) by running the ordinary independent inputs
through i charged visits, then drawing the unvisited inputs
conditional on the retained rows and finishing the protocol.
Use the ordinary law if fewer than i visits are charged.
Thus \(P_0\) is the original conditioned experiment and
\(P_r\) is the control. Between charges, seeds outside every
retained row have the ordinary independent law. Consequently
\(P_{i-1}\) and \(P_i\) agree on the prefix before charge i,
including the identity of the next pivot. This prefix has its
ordinary distribution. Conditioning on a fixed ordinary prefix
leaves all unused inputs independent. A stopped or exhausted
path has zero remaining cost.

Let j be the next pivot, X its raw sequence, Y all other
unvisited sequences and M the pivot's answer. Let T be the
a retained rows incident to j. Write Q for conditioning on
all currently retained rows and R for conditioning only on
those outside T. Under R, X is independent of Y and ordinary.
The continuation uses only M and Y given the prefix. The
conditional KL charge is bounded by
\[
 D(Q_{M,Y}\Vert R_M R_Y)
   = I_Q(M;Y)+D(Q_M\Vert R_M)+D(Q_Y\Vert R_Y).
\]
This comparison pays for any change to the **unobserved**
coordinates as well as the visible message.

Every odd coefficient is at most ten by the two axis
multiplicity bounds. For a row l define
\(g_l=\max_{j\in S_l}\gcd(v_{lh}:h\in S_l,\ h\ne j)\)
on its odd support \(S_l\) of at least two seeds. Put
\(G=\sum_{l\in T}g_l\).
At k, fixing the pivot leaves at most \(g_l/k\) probability
of the row's excluded congruence, by the image size of the
other coefficients in the cyclic group. Retained constraints
outside T are independent of the pivot. For every pivot value
the full surviving Y fraction is at least \(1-10r/k\).
Changing the pivot can remove at most \(G/k\) of the original
Y space. The [one-column and product-channel bounds](gfn_discovery_channels_audit.md#relative-entropy-and-joint-messages)
give
\[
 I_Q(M;Y)\le G b\log2/(K-10r),\qquad
 D(Q_M\Vert R_M)\le G^2/[4(K-10r-1)].
\]
For the last term fix Y already surviving the rows outside T.
The surviving pivot fraction is between \(1-10a/k\) and 1.
The same variance bound for its normalized likelihood gives
\(D(Q_Y\Vert R_Y)\le(10a)^2/[4(K-10r-1)]\).
The denominator uses the integral bound for the sum of inverse
squares from \(K=13\cdot2^{56}\) onward.

Let \(d_i\) be the expected conditional charge under the
ordinary prefix law. By data processing it bounds
\(D(P_{i-1}\Vert P_i)\). These expectations can all be taken
on **one ordinary transcript** since their prefixes are ordinary.
There the batches partition S. With \(G\le10a\), \(\sum a=r\),
and \(s=\sum_i\sqrt{d_i}\),
\[
 s^2\le r\sum_i d_i
 \le h_S=r\left(\frac{b\log2}{K-10r}\sum_{l\in S}g_l+
                   \frac{50r^2}{K-10r-1}\right).
\]
The relative entropy of the endpoints need not satisfy a
triangle inequality.

For the inclusion event write \(p_i=P_i(S\text{ included})\),
\(p=p_r,\ v(x)=x(1-x)\). The [binary estimate](gfn_discovery_rank_messages.md#a-weighted-comparison-for-nearly-full-lists)
bounds a step by \(\sqrt{2d_i v(p_i)}+d_i/3\).
Since \(v\) is 1-Lipschitz, this implies
\(\sqrt{v(p_{i-1})}\le\sqrt{v(p_i)}+\sqrt{d_i/2}\)
by squaring the right side. Summing the step bounds in reverse
order yields
\[
 |p_0-p|\le\sqrt{2v(p)}s+s^2/2-\sum_i d_i/6
 \le\sqrt{2v(p)h_S}+(1/2-1/(6r))h_S .
\]
Summing the Pinsker bounds also gives \(\sqrt{h_S/2}\).
This is a bound on every fixed subset event before averaging
over the lists.

## Counting the nonunit cases without expanding the grid

For primitive v and pivot j let g be the gcd after deleting j.
If \(d>1\) divides g then exactly one coordinate of v is
nonzero modulo d. Otherwise d would divide every coefficient.
Charge \(g-1=\sum_{d\mid g,d>1}\varphi(d)\) at a maximizing j.
Use every pair on the [original 2,400 by 2,400 axes](gfn_shift_four.md#inventory-and-the-shared-calculation)
as an upper bound, including repeated presentations, omitted
powers and all screened products. A primitive vector (1,4)
still gives four possible solutions after deleting the first
coordinate at k=12. A universal unit charge would miss them.

For each d match left signatures to negated right signatures
of odd multiplicities modulo d. Remove one nonzero entry and
look up the remainder on the other side to count a difference
present on just one side. For a difference present on both
sides join on the removed coordinate and the remainder.
Subtract identical signatures once per nonzero coordinate.
This counts Hamming distance one.

| d | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Pairs | 7,037 | 406 | 95 | 11 | 18 | 1 | 0 | 1 | 0 |
| Totient | 1 | 2 | 2 | 4 | 2 | 6 | 4 | 6 | 4 |

Hence \(\sum_l(g_l-1)\le8131\) for every eligible subset.
A separate native enumerator factored the axes, matched both
digests and checked all 5,760,000 pairs. It reproduced the
nine counts. There were 7,433 marked pairs, 7,419 of them
primitive with exact total excess 8,076 and largest g seven.
Use the larger sparse bound throughout.

## Averaging and prices

Use \(z_S,\eta,I_r,X_r=X_+\) and clamped \(A_*\) from the
[weighted calculation](gfn_discovery_rank_messages.md#a-weighted-comparison-for-nearly-full-lists).
Set \(X_0=1\). A row's weight is at most \(e^{H_+/2}\).
Removing each exceptional row from a subset containing it and
then allowing all remaining subsets gives
\[
 E\sum_{|S|=r}z_S h_S
 \le Y_r=r\left[
 \frac{b\log2}{K-10r}(rX_r+8131e^{H_+/2}X_{r-1})
 +\frac{50r^2 X_r}{K-10r-1}\right].
\]
The crude control replaces the parenthesis by \(10rX_r\).
The weighted sum of \(v(p)\) is bounded by \(A(1-A/X)\)
by Cauchy, hence by \(A_*(1-A_*/X_r)\). Applying Cauchy to
the event estimate above bounds the order-r contribution by
\[
 I_r\eta^r\min\left\{
 \sqrt{X_rY_r/2},\
 \sqrt{2Y_r A_*(1-A_*/X_r)}+(1/2-1/(6r))Y_r
 \right\}.
\]
Keep the earlier odd 13-term remainder, uniform 1,500,000 to Q
allowance and public-list costs. Penalties are rounded upward.

| Density | Per seed | Charge ten | Sparse penalty | Absolute 50% | Match product order | Maximum cut |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 128 KiB | .000002994 | .000000950 | 1,527,969 | 1,558,248 | .267278% |
| .99 | 128 KiB | .000002938 | .000000932 | 1,543,413 | 1,574,183 | .255858% |
| 1 | 1 GiB | .000271054 | .000085905 | 1,527,594 | 1,557,824 | .294415% |
| .99 | 1 GiB | .000265910 | .000084275 | 1,543,042 | 1,573,763 | .282470% |

Charging ten uniformly leaves a .353490% nominal cut open
at one GiB, missing the .35% gate. The physical count passes.
At 90% of each quota, re-evaluating the selection bounds at
that size gives a 47.171014% / 47.170832% gross upper limit
and at least 3.039210 / 3.042971 percentage points of loss
against the working order. The independent researcher obtained
the same one-GiB primary counts with the looser original
remainder and \(Y_r/2\) linear charge. A joint calculation of
a row's survival can bypass this result. At moduli 1024 through
2046, with one row excluding \(x+y=0\), the full survival
probability is \(1023/2046=1/2\). One unrestricted joint bit
can report it, shifting its probability by 1/2, beyond the
corresponding single-visit bound.

## Reproduction and finite checks

Run [the adaptive driver](gfn_discovery_rank_adaptive.py) with
the [same single-thread prefix](gfn_discovery_rank_messages.md#reproduction-and-limits).
The 192-bit interval calculation checks both neighbors of every
crossing. Direct comparisons cover 6,859 triples of binary laws,
duplicate signatures, both support directions and nonunit pivots.
The four-seed experiment enumerates all 20,736 assignments modulo
12 with exclusions \(x+2y=0,\ y+z=0,\ z+w=0\).
The first parity report determines whether w or z goes next,
so two or three charged visits occur. The later questions use
previous answers. The full-law variation was 1/22. With y and
z responses modulo three and four, the final charge vanished
because the excluded pairs cover every joint class equally.
Using modulus three for both gives three positive KL changes
of .00413794, .00006937 and .00080783. This finite check
exercises both branches. The numerical extrapolation uses the
large-k inequalities above.

All three parent M4 runs including the failed nonzero-charge
control used 3.78 CPU / 5.30 elapsed seconds, peak 77,365,248
bytes. Independent enumeration and arithmetic took .32 / .43,
peak 52,051,968 bytes. No new prime labels or cloud work.
No elapsed saving, 1×. The [bounded-retry comparison](gfn_wave_grant_limit.md#result)
retains **112,535.807783 / 113,653.136004 T4-years** including
generation, screening, retries, proof, independent replay and
audit. Next consider observations using multiple seeds together
or a reduction in the expense of each private power.
