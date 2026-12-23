# How much independence of factor locations would reveal a ranking?

## Protocol for independent replay · December 21, 2026

The [prior visibility study](gfn_rank_visibility.md)
gave exact invisibility under single-position
uniformity. A prime-researcher pilot proposed a
pairwise construction at every reported iid-score
endpoint, and a sharper cutoff under three-wise
independence at fixed .074 tag purity. Test the
proposed supports by independently solving for the
cell masses using falling factorial moments and
enclosing every constraint. Verify a separating
polynomial certificate for the next integer depth.
At three-wise order require existence through 175,
exclusion from 176 and consistency with all four
inventory priors. Require the joint law of the
record and tags to match the null exactly for
the positive constructions. This study uses
independent oracle tags with all primes tagged
and **fixed** purity in the three-wise comparison.
No extrapolation from these synthetic constructions
to a computational rule.

## What the diagnostic observes

Keep the [iid inventory and tag experiment](gfn_rank_visibility.md#power-using-every-row-and-every-tag).
Let X be the count of increments from 44 to
65,536 bits and Y those visible up to b. Define
\[
 \lambda=\log(65536/44),\qquad \mu=\log(b/44),
 \quad p=\mu/\lambda,\quad v=\lambda-\mu .
\]
The baseline cell masses
\(B_{xj}={\rm Pois}_\mu(j){\rm Pois}_v(x-j)\)
have X-marginal \(P_x\) and Y-marginal \(q_j\).
Write W for the conditional law given a tag,
\(t=\pi/U\) for its frequency, U for purity.
The untagged law is \((B-tW)/(1-t)\). To realize
the tag from labeled rows, tag every prime and
no empty composite. For other rows tag with
probability \(tW_{xj}/B_{xj}\).
These constructions use \(W_{00}=U\). A test
observer receives all tags and every visible
point position across every row.

For r-wise independent conditional locations,
require
\[
 \sum_j[(j)_d-p^d(x)_d]W_{xj}=0,\qquad 1\le d\le r,
\]
where the products are falling factorials.
Given X,Y, choose Y visible indices uniformly
and draw independent log-uniform positions on
each side. The identities give probability \(p^d\)
for any d specified indices to be visible.
Inclusion-exclusion gives the mixed visible and
hidden patterns as well. The same equations carry
to the untagged group by subtraction. Matching
all Y columns thus makes the entire visible process
independent of the tag, while preserving the
required conditional laws of up to r individual
increments. This extends jointly to all shallower
records by restriction.

## Pairwise independence reaches the earlier limit

At \(b=44/U\) assign all Y=0 mass to X=0.
For \(x\ge11\) add
\(B_{x0}(-1,3,-3,1)\) to columns 0 through 3 of
row x. The zero column vanishes there. The signed
third difference preserves mass and both required
moments. Column 2 stays positive since
\(\binom{11}2(\mu/v)^2>3\). The maximum tail
ratio \(W/B\) is at most
\[
 \max\left(1+\frac{3v}{11\mu},
      1+\frac{(v/\mu)^3}{\binom{11}3}\right).
\]
The total coefficient of this signed adjustment is
\(e^{-\mu}-\sum_{x=0}^{10} B_{x0}\).
Remove its column effects when computing the
remaining ten nonzero column totals. Solve those
equations and the two row constraints on the
following supports.

| X | Allowed Y |
| ---: | --- |
| 4 | 1, 3, 4 |
| 7 | 1, 2, 3, 4, 5, 7 |
| 8 | 1, 2, 4, 6, 8 |
| 9 | 2, 3, 9 |
| 10 | 3, 4, 10 |

All 20 unknowns are positive, the smallest above
.000002649, with conditional tag rates below .000111
on those cells. The tail and X=0 also meet capacity.
The [320-bit replay](gfn_location_order.py) checked
all five endpoints against a separate 300-bit
calculation. At U=.074 the first excluded integer
remains 595. Using each scenario's optimal purity,
the [four iid boundaries](gfn_rank_visibility.md#attainment-including-single-position-uniformity)
remain 615, 606, 613 and 603 bits. The ordering
upper bound already holds without these extra
pairwise conditions.

## Three-wise independence at fixed purity

For U=.074, b=175 keep B on \(x\ge26\).
Place .074 at X=Y=0, deduct it from the residual
column-zero mass and solve all 26 column totals
and three equations for each of five X values.

| X | Allowed Y |
| ---: | --- |
| 7 | 0, 1, 2, 4 |
| 8 | 0, 1, 2, 3, 4, 5 |
| 16 | 1, 2, 5, 6 |
| 18 | 1, 2, 5, 6 |
| 25 | 2, 3, 5 through 25 |

The 41-variable solve had minimum mass
\(1.374026188\cdot10^{-25}\). The largest
finite positive-X tag rate was .101081116
rounded up. The replay checked every mixed
visibility pattern by its direct hypergeometric
probability in each supported row. This hides all
joint records through 175 bits. With quota 11 the
tagged inventory gives the earlier modeled gross
.505852845 to .508798922 across the four scenarios.

### Exclusion at 176 bits

Now \(\mu=\log4\). Use the bounded integer-scaled
score f in [the script](gfn_location_order.py),
with its first 16 entries divided by \(10^7\) and
all further entries equal to 1,372. For each x
construct a cubic in j interpolating f on these
nodes.

| X | Nodes |
| --- | --- |
| 1–15 | 0, 1, 2, 3 |
| 16–18 | 1, 2, 5, 6 |
| 19–24 | 2, 3, 6, 7 |
| 25 | 3, 5, 7, 8 |
| 26–34 | 3, 5, 8, 9 |

Direct interpolation and binomial summation verify
the cubic is at most \(f+10^{-6}\) at all integers
from 0 to x and has binomial expectation above
\(-10^{-6}\). Three-wise independence fixes that
expectation even for a dependent Y count with
those moments. Therefore the conditional score
is at least \(-2\cdot10^{-6}\) on these rows.
For \(x\ge35\), use \(f>-2\) and the capacity
bound
\[
 \Pr(X\ge35\mid{\rm tag})\le
 \frac{P_{35}}{(1-\lambda/36)\,3.1\cdot10^{-6}}
 <4.457\cdot10^{-8}
\]
because every scenario has \(t>3.1\cdot10^{-6}\).
As \(f(0)=1\), a null visible record would imply
\[
 W_{00}\le E_q f+2\cdot10^{-6}
 +2\Pr(X\ge35\mid{\rm tag})
 < .073951959 < .074 .
\]
The null expectation is .0739498696918724. Since
every prime is empty, this contradicts purity.
The score range yields a tagged Y-marginal TV
floor of \(3.4982\cdot10^{-8}\). Any deeper
invisible law would also work at 176 by restriction.
This proves the first excluded integer depth is
**176** at this fixed purity. Optimizing over
all purities would require a separate argument.
The tiny TV floor does not demonstrate practical
power. The actual quarter cutoff near 83.322
lies inside the region of exact invisibility.

## Reproduction and decision

Use the [offline command](gfn_inverse_gate.md#price-relevance-and-reproduction)
with gfn_location_order.py. One parent M4 run
used 1.13 CPU / 1.53 wall seconds, peak RSS
72,761,344 bytes. Agent discovery, LP pilots
and directed checks used 3.67 CPU / 4.14 wall
seconds, peak RSS 87,539,712 bytes. No GPU,
external compute or physical prime labels.

These oracle selectors know prime status. They
give no speedup. Even the three-wise transfer
condition cannot validate the ranking on the
budgeted factor record alone. Further work on
ranking should prioritize a cheaply computable
feature with a mechanism beyond these marginal
position statistics and check genuine prime labels.
