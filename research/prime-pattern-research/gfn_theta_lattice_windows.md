# Rectangular windows on the arithmetic-progression grid

## Protocol before pricing · December 21, 2026

Use the [new lattice census](gfn_theta_lattice.md) at the
40-bit information set, 2,053 by 2,970 positions and
3,974,106 survivors with 1,834 through 2,043 per row.
Apply the signed-column assumptions with multiplicity at
most two at \(q=1+2^{22}k\), \(k\ge2^{18}\). Keep the
[window rules](gfn_theta_row_windows.md) and compare at
nominal and .99. Require .500087571661 net after signed
comparison, square risk, execution and bounded draws,
with 22 replies and a single nomination.

* Test an affine baseline at \(\sum u_i^2\le.002T\)
  with all slopes up to sign and with dyadic slopes.
  Use the first two moments of a random union. Include
  a limitation on disjoint contiguous blocks with 420
  successive rows each of mean .002, adjusting to 425
  rows if the nominal minimum requires it.
* Test **deterministic nonwrapping intervals** with
  h = 1,024 and the remaining descending powers followed
  by an implicit singleton. Omit only the last five rows.
  First assign a cap c to every row and maximize group
  concentration by filling the biggest blocks first.
  Test c = .00045, .0005 and \(2043\cdot1.2/M\).
  Find the largest c at millionth resolution. Compare
  to an adversary nearly saturating the cap.
* Try a much coarser grouped law. Charge the omitted
  mass plus half the sum of squared block means to
  the logarithm of the all-even probability. Predict
  that a normalized sum of squares .36, against about
  1/3 under uniform means, and at most .005 omitted
  mean suffice at both densities. Try a common cap
  on the deviation of cumulative masses only at the
  twelve selected endpoints. Check exact small controls
  and include costs in physical visits. No cloud, GPU,
  training or target tests. Budget one M4 CPU second.

## Follow-up before formal checks

The binary64 planning calculation at 425 occupied rows
already rules out disjoint arcs. Try a stronger obstruction
at .99 by using 421 consecutive rows at .002, total .842.
Permit arbitrary adaptive binary replies after the first
interval parity in an eleven-reply row selection rule.
For each fixed seed charge the zero event and every
singleton error. Use the extra singleton errors beyond
five to pay for missing points in a 1,024-arc of rows
that cannot be returned on the even branch. Charge all
two- and four-mark errors contained in that arc. Check
this geometry by exhaustive small sets of branch outputs,
including a wrap and holes. Reject if the extra-charge
coefficient has the wrong sign or the .99 upper with
the gate and square allowance reaches .50.

A second planning calculation suggests two cumulative
checkpoints suffice when the omitted mass is bounded.
Assume absolute deviations from proportional cumulative
mass at most .02 at 1,024 and 1,536, and at most .005
omitted. Compare three checkpoints with a symmetric
.005 deviation at 1,024, 1,536 and 2,048, including
without an extra omission bound. As an extension test
all twelve checkpoints with the same deviation and a
finite optimization over flat intervals of the monotone
cumulative mass sequence. Check the exact vertex rule
on scaled bounds. Require a failed analogous relaxation
when the first checkpoint alone is retained.

## Full-width rectangles and success probability

Let n = 2,053, w = 2,970 and M = 3,974,106. Use the
[shift-80 grid](gfn_theta_lattice.md) and its verified
zeros. Write \(u_i\) for the sum of conditional prime
marginals on row i and assume
\[
 t=\frac{M\,40\,(1.781072417990197)\rho}{333192839}
 \le T=\sum_i u_i\le1.2 .
\]
The lower means at nominal and .99 are .84973862
and .84124123. In a fixed or randomized order take
the disjoint groups \(h,512,256,\ldots,2,1,1\),
\(h\le1024\). On the all-even path pay for eleven
whole-width questions and take the last row implicitly.
On the first odd answer use binary descent to one odd
row within the same eleven replies. Then split the
survivor count at its median, always asking for the
physically shorter y interval including screened zeros.
At most 2,043 live cells require eleven further replies.
The [physical length induction](gfn_theta_row_windows.md#regular-masks-on-both-axes)
bounds all y visits by w minus one. Thus the total is at
most 22 replies and \((h+1024)w-1\) visits. For the
fixed order every question is an ordinary rectangle with
unit index steps and no wrap in either coordinate.

Under independent replacement, any block of mass z
has even probability at most \(f(z)=(1+e^{-2z})/2\).
The expected parity sign is the product of individual
\(1-2\pi\) at cell marginals \(\pi\). With all marginals
at most one half use \(1-2\pi\le e^{-2\pi}\). One larger
marginal makes the sign expectation nonpositive. Two
give a product bounded above by \((T-1)^2\le.04<e^{-2.4}\).
Three are impossible. Charge all twelve blocks even as
failure. Use the [whole-event comparison](gfn_theta_reply_audit.md#cost-of-changing-the-gate-law)
with the conservative pair multiplicity two, independent
terminal thinning and fresh signed columns beyond 40 bits.
The sum of \(1/(k-1)^2\) over \(k\ge2^{18}\) is at most
\(1/262142\) by integration. Deduct
\[
 B=.0040042001+\frac{2(1.2)^2}{262141}
    +\frac M{2^{22}\cdot262143}
    +\frac{2053\cdot1026}{2^{128}}+10^{-34}
    <.004018801 .
\]
These terms charge execution, hybrid comparison,
[modeled square lifts](gfn_theta_strip.md#conditional-risk-and-price),
one bounded draw rejecting the incomplete multiple,
and a guard on the 60-digit calculations. The fixed
layouts also pay the small draw allowance for comparison.
The reserve threshold is .500087571661.

## Affine order at the original row second moment

Suppose \(\sum_i u_i^2\le.002T\). The order is
\(i\mapsto a i+b\bmod n\) with uniform b and a uniform
choice of d nonzero slopes distinct up to sign. Here n
is prime and two has order 2,052, so its first 1,026
powers give all sign classes. There is no dummy row.

Use the [union calculation](gfn_theta_row_windows.md#a-single-progression-at-the-original-concentration).
For a fixed k-position union, the row mass Z has mean
\(kT/n\). Opposite slopes give the same variance by
reversing the ordered pairs in the row autocorrelation.
Averaging over all slopes gives the uniform-subset
variance by pairwise uniformity. Nonnegativity then gives
\[
 \operatorname{Var} Z\le
 \frac{1026}{d}\frac{k(n-k)}{n(n-1)}
 \left(.002\cdot1.2-\frac{1.2^2}{n}\right).
\]
The parenthesis maximizes \(.002T-T^2/n\) on the
allowed range. Expand the product of the twelve f
bounds into 4,096 equally weighted union exponentials.
The union size is uniform on 0 through 1,023 plus two
independent fair bits weighted by 1 and h. For each k
use \(E e^{-2Z}\le e^{-2kt/n}+C(kt/n)\operatorname{Var}Z\)
where \(C(z)=[1-(1+2z)e^{-2z}]/z^2,\ C(0)=2\), by the
[Taylor bound](gfn_theta_row_windows.md#probability-calculation).

| d | h | Nominal net | .99 net | .99 at h minus one | Visits |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1,026 | 936 | .503113485512 | .500098294859 | .499969241066 | 5,821,199 |
| 64 | 978 | .503162798641 | .500131107708 | .500002910622 | 5,945,939 |
| 32 | 1,022 | .503242275213 | .500196057777 | .500068296624 | 6,076,619 |

The displayed h values are the first passing the .99
bound by enumeration. At nominal density the first
passing lengths are 913, 955 and 998 respectively.
With 16 classes this certificate fails throughout,
reaching .489509192687 at .99 and full h. The restricted
choices can use inverses of 1 through d. The inverse
of c selects indices whose multiples by c belong to one
cyclic interval. Advancing a physical index by one
advances the multiple by c, giving at most c cyclic runs.
Taking d powers of two also satisfies the variance bound.

## Fixed contiguous intervals under extra hypotheses

Use natural x order and h = 1,024. The layout omits
the last five rows and costs at most 6,082,559 visits.
The following are alternative assumptions on the prime
means. The sieve count alone establishes none of them.

### Block energy and caps

Let the twelve block means be \(z_j\) with sum W.
If \(T-W\le.005\) and \(\sum z_j^2\le.36W^2\), the
independent miss probability is at most
\[
 \prod_j f(z_j)\le \exp(-W+.18W^2)
 \le \exp(-(t-.005)+.18(t-.005)^2).
\]
This follows by integrating \(\tanh z\le z\) to bound
\(\log\cosh z\) and using monotonicity up to 1.2.
Proportional row means have ratio close to one third.
The net floors are **.507421506626 / .504517569849**.

For a pointwise cap \(u_i\le c\), allow the omitted rows
their full capacity and fill the largest blocks first
until mass \(t-(n-h-1024)c\) is used. The resulting
vector majorizes any allocation of this mass subject to
the capacities. Since \(\log f\) is decreasing and convex
this maximizes the miss bound, also covering larger T.
The cap restricts the possible T to at most nc.

| Cap | Nominal net | .99 net |
| --- | ---: | ---: |
| .00045 | .504878644668 | .500842729004 |
| .0005 | .492379686844 | .488405089933 |
| \(2043\cdot1.2/M\) | .466688882989 | .463113146249 |

At millionth resolution the largest passing caps are
.000467 and .000452. At .00045, shortening h to 1,019
gives **.504248201484 / .500207104794** in 6,067,709
visits. At h = 1,018 the .99 floor drops to .500079636355.
At .0005 with full h put one possible mark per row, fill
the omitted rows then the largest blocks, putting rate c
on each used row apart from a final remainder. The exact
independent success is below .496534 / .492558 even with
flawless execution. On an all-even transcript the implicit
singleton is necessarily empty in this example.

### A few cumulative checkpoints

Write \(F(s)=\sum_{i<s}u_i\). At each listed endpoint
require \(|F(s)-sT/n|\le\delta\). Use either the three
endpoints 1,024, 1,536 and 2,048 or all twelve successive
block endpoints. With omitted mass at most .005 the last
.02 constraint is automatic, leaving two active checkpoints
in the three-endpoint version.

| Endpoints | \(\delta\) | Omitted limit | Nominal net | .99 net | Largest passing .99 \(\delta\) on .001 grid |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 3 | .005 | implied | .504764667167 | .501852934745 | .008 |
| 3 | .02 | .005 | .503658266806 | .500744893920 | .024 |
| 12 | .005 | implied | .511011483114 | .508004227974 | .016 |
| 12 | .02 | .005 | .508803612325 | .505792699589 | .042 |

Merge groups between successive checkpoints. Every block
even implies every merged group even. Scaling all masses
by \(t/T\) preserves the constraints and increases the
product of f bounds. Thus fix cumulative masses in the
nondecreasing sequence of boxes
\([st/n-\delta,st/n+\delta]\cap[0,t]\), intersecting the
last with \([t-.005,t]\) when applicable. The sum of
\(\log f\) of successive differences is convex, so a
maximum occurs at a vertex. Every maximal flat run at a
vertex is pinned to a box endpoint, since otherwise a
small shift in either direction is feasible. Dynamic
programming over the union of endpoints suffices. At each
value x retain the largest preceding weight at \(y\le x\)
after multiplying by \(f(x-y)\).

Knowing only the first checkpoint and the omitted
mass exactly at proportional values fails even under
the original row second moment. Put \(z=1024t/n\)
in each of the first two groups, spread uniformly with
one possible mark per row. Put the rest in the five
omitted rows, also uniformly. Success is exactly
\[
 1-\prod_{b\in\{1024,512\}}\frac{1+(1-2z/b)^b}{2}
 < .490071\ \text{at nominal},\qquad <.487462\ \text{at .99}.
\]

## Obstruction for every contiguous first parity query

At .99 an adaptive row decoder under just the stated
second moment can fail even if only its **first** question
must be contiguous. Give it a cyclic interval I for the
first full-row parity, then ten arbitrary binary replies
and a single nominated row. The subsequent y stage may
find any prime in that row. The decoder may randomize
independently of the hidden means.

Fix its seed. Let \(B_0,B_1\) be all rows it can nominate
on the even and odd branches. Each has size at most
1,024. The number of certainly missed singleton rows is
\[
 e=|I\setminus B_1|+|I^c\setminus B_0|\ge n-2048=5 .
\]
All configurations of two or four marks solely in
\(S=I\setminus B_0\) are missed as well. Take J to be
the 1,024-arc beginning where I begins, extending or
truncating it. Then \(|J\setminus S|\le e-5\). Indeed
if \(b=|I^c\setminus B_0|\) then
\(|I\cap B_0|\le |I|-1029+b\). Add
\(\max(0,1024-|I|)\) for extension and use
\(|I\setminus B_1|\ge\max(0,|I|-1024)\).

Hide a patch of m = 421 consecutive rows by a uniform
rotation. In each patch row place one independent possible
mark of probability \(p=.002\) at a live cell, zero
elsewhere. This gives \(T=.842\) and equality in the
second moment limit. Put \(q=1-p\). Each missed singleton
charges \(L=(pm/n)q^{m-1}\). Every hole of J costs at most
\[
 \frac{pm}{n}\frac{1-(1-2p)^{m-1}}2 < L
\]
in the two- and four-mark charges, since the hole must be
marked and the other marks must be odd in number. The
extra \(e-5\) singleton losses cover all such holes.

For an arc of length b the mean number of k-subsets of
patch rows inside it is
\[
 A_k(m,b)=\frac1n\sum_{j=k-1}^{\min(m,b)-1}
 \binom{j-1}{k-2}(b-j)(m-j).
\]
The span j gives \(b-j\) extreme pairs and \(m-j\) patch
starts covering both, since \(m+b\le n\). Interior
positions account for the binomial coefficient. The
averaged failure probability is at least
\[
 q^m+5L+\sum_{k\in\{2,4\}}p^k q^{m-k} A_k(m,1024).
\]
The pair charge .065764852614 alone leaves an upper
bound of .502865741347. The four-mark charge .003363712781
lowers success to **below .499502028566**. Adding the
gate and square allowances in the favorable direction
still gives **below .499516629462** with flawless
execution. This holds for every seed in the rotation
average, hence some fixed patch defeats the randomized
rule. The independent terminal example also allows one
fresh signed column by rescaling the enabled terminals
by \(1/(1-1/k)\). The argument concerns the row selection
interface. A joint decoder that can choose a different
row using later y replies has a different output budget.

The [disjoint-arc bound](gfn_theta_row_windows.md#an-obstruction-for-disjoint-single-arcs)
at m = 425 applies at both rate floors. With total selected
size s and the two largest allowed arcs of sizes \(b_1,b_2\)
charge \(q^{ms/n}+p^2q^{m-2}\sum_{i=1}^2 A_2(m,b_i)\).
Increasing a length by one saves at least
\(q^{2048m/n}(-\log q)m/n\) in the first term, greater
than the maximum pair increase \(p^2q^{m-2}\binom m2/n\).
Evaluating at full capacities 1,024 and 512 with s = 2,048
bounds independent success by .477826346472.

## Reproduction and scope

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_theta_lattice_windows.py
~~~

The [checker](gfn_theta_lattice_windows.py) uses the
earlier [union helpers](gfn_theta_row_windows.py).
It checked 34,304 small branch-set configurations,
96 exact translated subset counts and 40 exhaustive
vertex comparisons. The final M4 replay used .18 CPU /
.19 elapsed seconds and 21,741,568 bytes peak RSS.
Three runs including a failed small control from passing
an integer zero to the decimal exponential used .64 CPU /
.73 elapsed seconds, peak RSS 21,790,720 bytes, excluding
the short binary64 planning calculations.

These conditional bounds have no sampling error. The
physical distribution of prime means and the gate law
remain unvalidated. No prime labels, training, GPU or
cloud use. Independent reproduction of these window
calculations is pending. The direct next test is to
evaluate a full rectangle parity exactly on the two
fixed progressions, including setup and endpoint costs.
Without a priced evaluator the modeled campaign receives
zero time credit, or 1.0000× at equal odds. The
[grid analysis](gfn_theta_lattice.md) owns the test,
proof and independent replay prices.
