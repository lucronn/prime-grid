# One candidate from the first occupied grids

## Protocol · 2026-12-19

Use the [five simultaneous supports](quadratic_line_radius_strip_singular_grid_cmspinoddeisunaryjoint.md)
on the enlarged wheel with two heights, first
at width 1,024 then 16,384. Under Dirichlet GRH
take the per-grid probability of a prime at least
\(l=.00010137560,.00150227835\) and the joint
occupation mean at most \(m=.000170438,.002727002\),
respectively. Use just these two bounds within
a grid, drawing independent starts with replacement.
Ask whether one uniformly selected position from
the first nonempty grid suffices for .50 after
.002 joint error, all input risks, proof and
independent replay. Compare giving priority to
a singleton on the next nonempty grid or on
any later grid. Keep one fallback candidate.

Exploratory floating-point arithmetic placed
the three crossings near 14,132, 12,029 and
11,599 starts at the narrow width and 1,251,
1,035 and 972 at the original width. Verify each
bound by outward arithmetic and test the previous
count against an explicit extremal law. Use 128
equal subintervals and a chord plus tangent lower
bound. Allow an interior minimum. Check the
counterexample \(n=10,l=.10,m=.14\) to a blanket
endpoint rule for full priority. Test exact finite
laws with empty lists, pure composites, at least
two primes in one grid and lists longer than two.
Compare direct state updates with each bound,
check attainability on the extremal family and
reject any violation. No fitted labels or large
tests. The unknown cost is the simultaneous search,
including all empty queries and any uniqueness
check required by a stopping rule.

## What has to be read

For one draw let \(S\) be the number of positions
passing all five ideal-existence tests, \(Z\) the
number of prime positions. Every prime passes.
All lists in this note are of **physical positions**.
Several ideal representatives for the same position
count once. Candidate selection needs only the
positions, with no parity or representation counts.
Let \(p=\Pr(S>0)\). The [prime and pair estimates](quadratic_line_radius_strip_singular_grid_cmspinoddeisunaryprice.md)
give \(\Pr(Z>0)\ge A-B_2/2\ge l\) since
\(1_{Z>0}\ge Z-Z(Z-1)/2\). The
[intersection estimate](quadratic_line_radius_strip_singular_grid_cmspinoddeisunaryjoint.md) gives
\(\mathbb ES\le m\). In both plans \(l\le p\le m<2l\).

| Width | \(A\) down | \(B_2\) up | \(l\) down | \(m\) up |
|---:|---:|---:|---:|---:|
| 1,024 | .000101876214 | .000001001210 | .00010137560 | .000170438 |
| 16,384 | .001630019424 | .000255482111 | .00150227835 | .002727002 |

Take at most \(n\) independent grid starts. Three
policies use a single final proof and replay.

* **First.** Take a uniform position on the first
  occupied grid. One returned position suffices.
* **Two.** If that grid has one position, take it.
  Otherwise keep a uniform one as fallback. Check
  the next occupied grid, using its sole position
  if it has one and the fallback otherwise. Use
  the fallback also at the draw limit.
* **Full.** Keep the fallback from the first occupied
  grid with two or more positions. Seek the first
  grid with a single position up to the draw limit.
  Use that singleton if found, otherwise the fallback.

Return failure on an entirely empty batch.
One uniform random permutation of the padded slots
of a grid suffices across all draws. For each
realization of the draws, the chosen grid under
each policy depends only on the counts. Its first
occupied slot in that independent permutation is
uniform. Hence a reader can stop after the first
occupied slot for **First** and after the second
distinct one on a grid for the other two. If it
finds only one on a grid the latter policies require
a complete check for a second. They need at most
four returned positions for **Two** and \(2n\) for
**Full**, with just one fallback to hold. Each
reader must also certify every empty grid it passes.

## Dependence within a grid

Put \(Y=[Z>0]\), \(b=\Pr(S=1)\), \(r=p-b\),
\(c=l-m/2>0\) and \(D=m-p-r\ge0\). Thus
\(b=2p-m+D>0\). For lower bounds credit a single
prime on each grid with \(Y=1\). Write
\[
 a=\mathbb E[Y\,;\,S=1],\qquad
 T=\mathbb E[Y/S\,;\,S\ge2].
\]
Then
\[
 a\ge l-r,\quad a/b\ge\tfrac12+(c+D/2)/b,\quad
 \tfrac12\Pr(Y=1,S\ge2)-D/6\le T\le r/2.
\]
Indeed \(\mathbb E(S-2)_+\le D\) and
\(1/s\ge 1/2-(s-2)/6\) for integers \(s\ge2\).
Define
\[
 g(x)=1-(1-x)^n,\quad h(x)=g(x)/x=\sum_{j=0}^{n-1}(1-x)^j,
 \quad J(x)=-h'(x).
\]
Here \(g\) is increasing and concave, and \(h,J\)
are decreasing and convex. The **First** probability
is at least
\[
 (a+T)h(p)\ \ge\ f(p)+D h(p)/3,\qquad
                    f(p)=g(p)/2+c h(p).
\]
This expression counts the risk of selecting a
composite even on a grid containing a prime.

For **Two**, the probability of switching is
\(br J(p)\) by summing the binomial probability of
two or more occupied grids times \(rb/p^2\).
Given a switch, the gain for the truncated credit
is \(a/b-T/r\ge c/b\). At \(r=0\) use zero gain.
Combining \(D+r=m-p\) with the **First** bound
gives at least \(\min(A_0(p),B_0(p))\), where
\[
 A_0(p)=g(p)/6+(l-m/6)h(p),\qquad
 B_0(p)=f(p)+c(m-p)J(p).
\]

For **Full**, the bound starts from
\[
       \frac ab g(b)+\frac Tr\{g(p)-g(b)\}.
\]
Use the continuous zero contribution at \(r=0\).
The divided difference of \(g\) between \(b,p\)
is at most \(h(p)\) by concavity. Inserting the
lower on \(T\), and using \(a\ge l-r\) in the
remaining nonnegative coefficient of \(a\), gives
\[
     \tfrac12 g(p)+(c+D/2)h(b)-D h(p)/6 .
\]
For fixed \(p\) this is concave in \(b\) on
\([2p-m,p]\), since the middle term is
\(g(b)/2-(p-l)h(b)\) and \(D\) is affine. The
two endpoints give the lower \(\min(A_0(p),F(p))\)
with
\[
                 F(p)=\tfrac12 g(p)+c h(2p-m).
\]

For any \(p\in[l,m]\) the following law realizes
\(f(p), B_0(p), F(p)\) respectively on the three
policies.

| \((S,Z)\) | \((0,0)\) | \((1,0)\) | \((1,1)\) | \((2,1)\) |
|---|---:|---:|---:|---:|
| Probability | \(1-p\) | \(p-l\) | \(l-m+p\) | \(m-p\) |

This law uses only the two relaxed inputs \(l,m\).
The actual arithmetic population has additional
constraints. In the table of prices below the
preceding count fails on this law at \(p=l\).
Its probability increases with the draw count
there. In particular a shorter count cannot be
certified for the same policy using only these
two inputs and the same read debit.

## Price of a single proof attempt

For the lower bounds partition \([l,m]\) into
128 equal intervals. In \(f,A_0,B_0,F\), use a
chord for each \(g\) term and a left tangent for
the remaining convex term. In particular
\((m-p)J(p)\) is convex since its second derivative
is \(-2J'(p)+(m-p)J''(p)\ge0\). The linear lower
on each interval is checked at both ends. Compute
powers with directed rounding in units of
\(1/(128\cdot10^{36})\) and the remaining operations
as rational numbers. Use \(J=(h-g')/x\) and
\(h''=(g''+2J)/x\). A universal endpoint shortcut
would fail, for example at \(n=10,l=.10,m=.14\)
where some interior \(F(p)\) is strictly lower
than both endpoints.

Subtract .002 for the entire joint read. The
[uniform wheel sampler](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelpair.md), finite
endpoint precision and [proof distance](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelcount.md)
cost below \(n\,2^{-95}\) together. A Fisher–Yates
permutation on \(u\) padded slots uses at most
\((u-1)(\lceil\log_2 u\rceil+128)\) fair bits.
At each step use the largest complete multiple of
the current length and charge any remainder as
a failure. The union bound costs at most \(u\,2^{-128}\).
Here \(u=1396\) or \(22298\) from the 256 slice
bounds. These debits leave the following conditional
floors. The previous-count column uses the extremal
law with only the .002 debit.

| Width | Policy | Draw limit | Floor, down | Previous, up | Mean draws upper | Maximum slot queries |
|---:|---|---:|---:|---:|---:|---:|
| 1,024 | First | 14,132 | .5000071092 | .4999911545 | 7,511 | 19,728,272 |
| 1,024 | Two | 12,029 | .5000031671 | .4999794560 | 9,265 | 16,792,484 |
| 1,024 | Full | 11,599 | .5000207430 | .4999939957 | 9,674 | 16,192,204 |
| 16,384 | First | 1,251 | .5000558787 | .4999199858 | 565 | 27,894,798 |
| 16,384 | Two | 1,035 | .5000830569 | .4998578380 | 776 | 23,078,430 |
| 16,384 | Full | 972 | .5002759427 | .4999954795 | 853 | 21,673,656 |

The expected starts are at most \(h(l)\),
\(h(l)+(m-l)J(l)\) and \(h(2l-m)\), respectively.
For **Two**, after \(i\) grids the search is live
if all were empty or precisely one was nonempty
and had at least two positions. Sum
\((1-p)^i+i r(1-p)^{i-1}\). **Full** stops on
the first singleton and \(b\ge2l-m\).

The narrow **Full** plan needs up to 2,569,071,336,839
fair input bits plus 193,905 permutation bits and
1,653,356,257 local wheel digits. The wide **Full**
plan needs 215,289,015,804 plus 3,188,471 bits and
138,551,796 local digits. Starts may be streamed.
There is no global field tag limit for this selection.
The supply on the same extended wheel still exceeds
\(2^{221490615}\) distinct primes under Dirichlet GRH.

Reserve 75 days, two setup and decoding hours,
and 86.06894–109.21294 modeled T4-days for one
[deterministic proof and replay](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelcount.md).
The remaining 15,612,801–17,612,443 T4 seconds allow
1,346–1,518 seconds per grid or .964–1.088 seconds
per maximum slot for narrow **Full**. Wide **Full**
has 16,063–18,120 seconds per grid or .720–.813
per maximum slot. These are joint ceilings for
input generation, CRT and long lifts, permutation,
all five simultaneous ideal-existence queries,
handling every empty or singleton list, identifying
a fallback, checking the selection, excess setup
and retries. No evaluator with this performance
has been demonstrated.

## Controls and independent calculation

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddeisunarypick.py
~~~

The [replay](quadratic_line_radius_strip_singular_grid_cmspinoddeisunarypick.py) used all admissible
laws on seven small \((S,Z)\) pairs with masses in
elevenths, \(m<1,\ m<2l\) and \(n=1,3,6,10\).
Direct state updates agreed with every lower bound
in 640 law and size combinations. All 280 extremal
checks were equalities, 296 cases included a grid
with two primes, and 80 had lists longer than two.
The two-grid rule improved on the first in 249
cases and did worse in 75. For example, a doubleton
with two primes can be safer than a singleton.
The proof uses the truncated prime credit throughout.
The initial run stopped on a tuple comparison in
the diagnostic counter. After correction the two
runs together took .28 M4 CPU seconds, .33 wall,
peak RSS 25,591,808 bytes.

An [independent prime-researcher calculation](quadratic_line_radius_strip_singular_grid_cmspinoddeisunaryaudit.md)
used the 128 primitive discriminants, log-sine and
sawtooth sums, an independent wheel, and fixed-point
derivative bounds. The reconstructed five-support
principal term was 1.36282455–1.36282488 positions
for 7,997 draws to the shown precision. At 11,599
draws the derivative of \(F\) was above 78.65
on all boxes and \(F(l)=.50202074303276213\ldots\).
The [independent runs](quadratic_line_radius_strip_singular_grid_cmspinoddeisunaryaudit.py) cost
.21 CPU seconds, .24 wall, 54,198,272 bytes peak RSS.
