# How much arc width survives splitting by residue?

## Protocol · December 20, 2026

The [locally integral basis](prime_norm_window_wheel_quarticlocalarcs.md)
can use more denominators by requiring integrality on
only some local points. The price is the number of
branches needed to cover the signed norm circle. Compare
the continuous determinant widths at the same degree
after charging every branch. Allow arbitrary correlations
of residues across primes, overlap, differing depths,
use of a different angular set for each branch and
dependence on the actual target. Require coverage of
the chosen product of local circles times the real arc.
Keep this deterministic cover problem separate from
a frequency model for actual quartic primes.

For \(n=2d+1,\ B=\binom n2\) put
\(F_n(s)=\sum_{j\ge1}(n-js)_+\),
\(\Phi_p(s)=\sum_{k\ge0}F_n(sp^k)\).
Let \(m=2\) at two and \(m=p-\chi_{-4}(p)\)
at odd unit primes. Predict the best multiplier
of local coverage times determinant width is
\[
 \max\left(1,\frac p m
                p^{(\Phi_p(p)-\Phi_p(m))/B}\right).
\]
Compare the singleton first-level class with the full
circle. Test the bound for **arbitrary** subsets of
leaves, including nonuniform branching. The
prime-researcher agent proposes sampling equally spaced
quantiles with one random offset. Test the continuous
interpolation bound and the integer correction at
\(p=n=3\). Try integrating the slope from both endpoints
of \([1,p]\) for large dimensions. Verify every small
dimension through 127, including the case \(p>n\).
Check the inert and split endpoints separately.

* Use rigorous ball arithmetic on the stationary points
  of each linear segment plus a logarithm. Treat exact
  ties algebraically. Test all odd \(3\le n\le127\)
  with primes through \(n\) and \(p=n\) as a comparison
  even if composite. Reject on an unaccounted excess.
* At small primes and depths, enumerate all nonempty
  subsets and use independent integer dynamic programming
  for least pair collisions through at least \(n=9\).
  Include the contribution below each last cell.
  Compare the optimum against actual complete partitions.
  Count branches that appear to beat the bound when
  their coverage cost is omitted.
* Price the product through TF17 for degree two and
  selected higher degrees up to 65,535. Include the
  branch counts, physical exponents, proof and replay.
  Require a constructive partition attaining any claimed
  sharp determinant multiplier. Charge setup and rounding
  separately. Use one low-priority M4 thread, no GPU,
  cloud, physical expansion or predictive fitting.

### Matched timing protocol before the angular replay

Use the four [degree-two fixtures](prime_norm_window_wheel_quarticlocalarcs.md)
that passed the original calculation. All are units
at 5 and 13. Split by every first-level residue at
5, at 13, and at both together, charging respectively
4, 12 and 48 branches per input. Compare full coverage,
remaining exact roots, setup and total time to the
unsplit local method. Use the same weighted reduction,
translation reuse, all-row emptiness certificate and
terminal extraction. Include each changed determinant
and denominator, filter output by branch and reject
duplicates. Run both orders. A runtime gain requires
a lower total on both passes and exact agreement.
No projection of runtime from these inputs.

## Exact price of arbitrary local splitting

At a prime let \(A\) be any nonempty union of residue
classes in the local circle, with normalized measure
\(\rho\). These may be at unequal depths. At two use
the parameter \(w\) on the signed chart. At odd unit
primes use all \(m\) first-level points, each with
\(p\) children per further level. Let \(E(A)\) be the
index exponent for integrality only on \(A\), with
\(E_0\) that for the whole local circle. Then
\[
 \boxed{\quad \rho\,p^{(E(A)-E_0)/B}
 \ \le\ G_{p,n}=
 \begin{cases}
 \dfrac p{p-1}\,p^{(\Phi_p(p)-\Phi_p(p-1))/B}
                  &p=1\bmod4,\\
 1 &\text{otherwise}.
 \end{cases}\quad}
\]
The first case is strictly above one. At these split
primes take each first-level class separately. In the
other case keep the entire circle. Both bounds are
attainable by complete partitions. Further depth,
irregular supports and overlaps cannot improve the
determinant width after charging coverage.

For a finite set of primes the exact multiplier is the
product of the individual \(G_{p,n}\). Indeed a branch
can require integrality on an arbitrary joint set.
Its measure is at most the product of the measures
of its projections. Its rational polynomial must be
locally integral on each projection. The coefficient
indices multiply over primes. Even if each branch owns
a different real interval, its covered product measure
is at most the baseline interval width times that
product of gains. The sum must cover the requested
volume. Cartesian products of the optimal partitions
attain the continuous width comparison. This argument
uses the interval length in the rational arc parameter
and the same deterministic determinant guarantee in
each branch. Final partial intervals and setup have
additional costs. No distribution hypothesis on prime
angles enters this covering statement.

### Quantiles on the local tree

By the [balanced determinant](prime_norm_window_wheel_quarticlocalarcs.md),
\(E(A)\) equals the least sum of pair coincidences
over all levels in a choice of \(n\) distinct points
in \(A\), plus the same fixed offset \(2B-d\) at two
as for the full circle. Write \(E'(A)\) for this
collision count alone, so \(E'_0=\Phi_p(m)\).
Lexicographically order the children. Draw \(n\)
equally spaced quantiles of normalized measure on
\(A\) with a single uniform offset in \([0,1/n)\).
At level \(k\ge0\), with \(mp^k\) ambient classes,
any class has conditional mass \(q\le1/(\rho mp^k)\).
It gets either \(\lfloor nq\rfloor\) or
\(\lceil nq\rceil\) points, of mean \(nq\).
The expected pair count there is
\(H(nq)=\sum_{j\ge1}(nq-j)_+\). Since \(H(v)/v\)
is increasing, summing over classes gives the bound
\(F_n(\rho mp^k)\) when \(\rho mp^k\ge1\), and
the trivial \(B\) otherwise. Deep enough levels have
no collisions. Some offset therefore attains at most
\[
 E'(A)\le\sum_{k\ge0} F_n(\max(1,\rho mp^k)).
\]
The agent independently obtained this bound and
a version retaining each last partial class.

Put \(t=\rho m\). For \(t<1\) remove one initial
\(B\) and replace \(t\) by \(pt\) repeatedly until
\(t\ge1\). Each such step leaves the upper estimate
for \(t\,p^{E'(A)/B}\) invariant. Thus it suffices
to bound \(H_p(t)=t\,p^{\Phi_p(t)/B}\) for
\(1\le t\le p\), and through \(p+1\) at inert primes.

### The interior bound

We need \(H_p(t)\le H_p(1)=H_p(p)\) on \([1,p]\),
with one integer correction below. If \(p>n\), for
\(t\le n\) compare the inequality
\(\Phi_p(t)+B\log_p t\le\Phi_p(1)\) to the stronger
one at base \(n\). The sums are the same there.
Above \(n\) the sum is zero. It suffices to handle
\(2\le p\le n\), including the composite base \(n\).

First suppose \(n\ge129\). Set
\(L=\lfloor\log_p n\rfloor\) and \(c=(\sqrt p-1)/(\sqrt p+1)\).
Off the finitely many corners the negative derivative is
\[
 D(t)=-\Phi_p'(t)=\sum_{k=0}^L p^k\binom{q_k+1}{2},
 \qquad q_k=\lfloor n/(tp^k)\rfloor.
\]
For \(y=n/(tp^k)\) one has \(|q_k(q_k+1)-y^2|\le y\).
The omitted tail of the geometric sum of the square
terms is at most \(n/(t)\), since \(p^{L+1}>n\).
Thus
\[
 \left|D(t)-\frac{n^2}{2t^2}\frac{p}{p-1}\right|
             \le\frac{n(L+3)}{2t}.
\]
For \(1<t\le\sqrt p\), integrate from 1 to \(t\).
Divide by \(B\log_p t\). The main term is at least
\(n(1+c)/(n-1)\) since \((1-1/t)/\log t\) decreases.
For \(\sqrt p\le t<p\), integrate from \(t\) to \(p\)
and divide by \(B\log_p(p/t)\). The main term is
at most \(n(1-c)/(n-1)\) since \((s-1)/\log s\)
increases for \(s=p/t>1\). Either error is at most
\(4\log n/(n-1)\). Now \(c>1/6\) and
\(n/6>4\log n+1\) for \(n\ge129\), by checking 129
and differentiating. This proves the required lower
and upper comparisons to one, respectively.

For smaller odd \(n\), on each interval
\(n/(j+1)<t<n/j\) the sum is \(C-Dt\), with
\(q_k=\lfloor j/p^k\rfloor,\ C=n\sum q_k\) and
\(D=\sum p^k\binom{q_k+1}{2}\). At internal
boundaries the derivative only jumps upward. Thus
an interior maximum of \(\Phi_p(t)+B\log_p t\)
must be at \(t_*=B/(D\log p)\) inside a piece.
The [128-bit Arb check](prime_norm_window_wheel_quarticbranchprice.py)
compared all such values to the endpoints with
strict intervals. On 1,172 dimension/base pairs,
88,731 pieces contained 1,165 stationary points.
One exceeded the endpoint, at \(n=p=3,\ t_*>2\).
For this pair on \([1,3/2]\),
\(H_3(t)=t3^{2-t}\) decreases. On \([3/2,2]\)
it increases to \(2\cdot3^{1/3}<3\). For \(2<t\le3\)
the bound on the remaining collisions is \(3-t<1\),
so the integer upper bound is zero, after the removed
whole levels. This supplies the correction, including
when using base three for a larger prime.

### Which endpoint wins?

For the two remaining comparisons take the agent's
derivative argument. In either range,
\[
             tD(t)\le n\sum_k q_k
\]
since \((q_k+1)/2\le q_k\) for positive \(q_k\)
and \(tp^k q_k\le n\). If \(q_0\ge2\), save at
least \(nq_0/4\) in that bound from the first term,
and use \(\sum q_k\le p q_0/(p-1)\).

* For \(p<t<p+1\), \(\sum q_k\le(n-1)/(p-1)\).
  Hence \(tD(t)\log p/B\le2\log p/(p-1)<1\)
  from five onward. At three, \(q_0\ge2\) improves
  the last ratio to at most \(5\log3/6<1\).
  For \(q_0=1\), \(D=1,\ t\le4,\ B\ge6\),
  also sufficient.
* For \(p-1<t<p\) at split primes use
  \(q_0\le(n-1)/(p-1)\). The ratio is at most
  \(2p\log p/(p-1)^2<1\) from seven onward.
  At five and \(q_0\ge2\) the saving gives at
  most \((\log5)/2<1\). For \(q_0=1\) use
  \(D=1,\ t\le5,\ B\ge10\).

Thus \(H_p\) increases in both endpoint ranges.
At an inert prime the full circle wins. At a split
prime \(H_p(p)>H_p(p-1)\). The first-level partition
gets exactly the ratio because a single class gives
\(B\) coincidences initially and \(\Phi_p(p)\) on
its descendant tree. At two the full circle already
attains the bound.

### Exhaustive small trees

An independent integer calculation assigns each child
zero through \(n\) points, charging the pair count of
the allocation and the optimal continuation cost.
It combines child tables by minimizing over all splits
of the point total. A retained last cell has the full
remaining \(p\)-ary tree, which costs \(\Phi_p(p)\)
at the specified number of points. Empty cells permit
only zero. Comparing integer powers at \(n=3,5,7,9\)
covered 34,860 nonempty supports over
\((p,\text{depth})=(2,3),(3,2),(5,1),(7,1),(13,1)\).
There were 132 equalities and no violations.
Omitting the coverage multiplier gave 17,275 apparent
violations. A separate agent independently maximized
the piecewise functions for the small prime bases
and found the same exceptional pair.

## Measurement and physical price

For degree two use the same prime and composite at
each of \(a=8,9\) as the previous study. Each selected
prime exceeds \(2d\). In a fixed first-level class the
local index exponent becomes \(B\) and the required
denominator exponent is at most \(2d\), by interpolating
on \(n\) distinct first lifts within that class.
The code replaces the corresponding dual evaluation
rows, checks the determinants, reduces by Hermite
form, then runs the original sliding sweep. All six
points were recovered with no duplicates or branch
errors in either order. Timings include branch setup.

| Split primes | Branches per input | Total intervals | CPU seconds | Reverse order | Pooled time saved |
|---|---:|---:|---:|---:|---:|
| None | 1 | 4,129 | .104845 | .102109 | |
| 5 | 4 | 3,884 | .097308 | .097266 | 5.98% |
| 13 | 12 | 3,840 | .096768 | .096111 | 6.80% |
| 5 and 13 | 48 | 3,648 | .106980 | .106181 | −3.00% |

Splitting at 13 gave 1.073 times the speed in this
small replay. Combining both reduced interval count
11.65% but spent .016761 and .016062 CPU seconds
on preparation versus .001331 and .000444 without
splitting. All times use the same four examples.
The two passes do not measure variation across new
samples or target-width arithmetic.

Across all 6,094 split primes through TF17 the
optimal partition has log base two branch count
93,800.785. The continuous multipliers, after
charging every branch, are 2.656591 at degree one,
2.261662 at degree two, 2.350229 at degree eight,
2.291850 at degree 1,024 and 2.290673 at degree
65,535. Dropping the nonpositive correction in
the exponent gives the common upper 2.656592
rounded up, less than 1.41 bits at every degree.
The formula for the equal-size partition with
\(L\) branches and continuous baseline interval
count \(m_*\) needs
\(L\lceil m_*/(L\prod G_{p,n})\rceil\) intervals.
This still requires each translation, reduction,
setup and recovery. Even \(m_*\) with the local
basis before splitting exceeds \(2^{83048178}\)
at the first height for degrees through 65,535
by the [semicircle bound](prime_norm_window_wheel_quarticlocalarcs.md).
The small width saving leaves the determinant scan
infeasible. A stronger guarantee for individual
restricted rows would need another argument.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u prime_norm_window_wheel_quarticbranchprice.py
~~~

Two M4 invocations used 2.11 CPU and 2.37 wall seconds,
peak 59,506,688 bytes. Separate agent arithmetic was
unmetered. No GPU, cloud or new target decision. Keep
the [T4 and M4 projection](prime_norm_window_wheel_quarticshears.md)
of 263,653.84 years at .500090532 with 9,306,635
TF17 positions, preparation, proof and independent
replay. Next test individual polynomials on restricted
branches by bounding each interpolation denominator
as a function of the covered local mass. This would
address rows exceptionally short relative to their
determinant guarantee.
