# Jumping over ranks in the widened wheel

## Protocol · 2026-12-20

Use the [wide step](prime_norm_window_wheel_extension.md)
at its largest size. Cover the entire signed box by
dyadic classes of the vertical coordinate. Use the
[triangular polynomial construction](prime_norm_window_liftfamilies.md)
without translates. Test two changes jointly and separately.
Divide each mixed row by nine using the integral vertical
coordinate. Then eliminate all spatial monomials from the
short relations simultaneously. Predict an exact certificate
excluding every rank in some blocks with fewer short rows
than columns, and a nonconstant rank polynomial retaining
some true ranks. Keep every possible rank if elimination
fails. A short relation still allows ordinary exact root
recovery on each of those ranks. Require a quantitative
cost for the entire traversal, including empty classes.

Test all low words for two passing starts on each grid
\((s,H,A/2^s,M,n)=(5,2,1,5,4),(6,2,2,35,4),
(7,3,1,175,4)\). Use the first and last passing starts,
\(T=8H2^s\), and initial level \(\lfloor T^2/72\rfloor\).
Use degree two. Check against an independent vertical
discriminant scan at every rank. If no short relation
exists on these deliberately tiny grids, charge and use
the exhaustive within-class search. Test degree two and
three on larger planted cases, with both signs and first,
last and interior ranks. Check the exact determinants,
spatial elimination, both signed endpoints, repeated wheel
primes, and the need to preserve uncertified ranks. Check
that the rank step and integrality condition matter by
using a wrong step and forcing an unjustified division.

Reject on any lost site, false site, invalid determinant
or claimed rank exclusion without a vanishing relation.
Compare counts of rank specializations with the same
reader allowed all of its single-row tests. Price the
projected work at 50% discovery probability using the
35-start schedule. One low-priority M4 thread, tiny
offline arithmetic, no production labels, fitting,
predictive holdouts, GPU or cloud.

### Refinement after ordinary elimination

On the intact rows, ordinary elimination reduced 372
rank checks to 278 and 355 classes needed fallback.
With mixed rows divided by nine, it reduced 1,580
checks to 1,411 with 53 fallbacks. There were 30 new
empty certificates, yet a blanket rejection when
elimination failed would have lost 21 sites. Try
multiplying each short relation by all normal
monomials of degree at most two before eliminating
again. Reduce the squared vertical coordinate by the
conic at every product. Predict more empty certificates
without any lost rank. Compare CPU time for the original
single-row specializations, ordinary elimination and
the two-degree extension, charging fallback separately.
Use the same small panels and record the actual matrix
sizes. Check both signed clip edges directly and verify
the larger planted lists against all eight ordinary
specializations. Repeat the extension only where ordinary
elimination leaves at least two ranks and two or more
short rows. Reject a net timing claim absent a saving
on matched inputs including the common reduction.

### Wider timing check after the four-rank replay

The extension reduced 1,580 checks to 575 but cost 159.681
versus 87.332 CPU ms including the common work. Test the
overhead on new 180-bit coordinate scales with 32 and 128
ranks, \(A=2^{121}\), the physical base formula and the
largest \(M=35\cdot 5^k\) with \(nAM<X/256\). Select
three known sites per rank width by putting the vertical
coordinate near signed \(T/40\), then solving the horizontal
dyadic class near the real root at ranks zero, one third and
last. Pair each with the next passing start in the same
class. Test degrees two and three at their sufficient
cutoffs and 121 bits. Compare each with full rank-by-rank
recovery, retaining any unexpected sites. Use two timing
orders, baseline through extended and reverse, including
a fresh reduction per policy and no accuracy claim from
the planted sampling frequencies. Predict an actual CPU
saving at 128 ranks from ordinary elimination. Report
timings for all three policies and both widths.

### Comparator refinement

The 128-rank pilot used 3,072 single-row specializations
versus 12 after elimination. An earlier reader can already
reject a class when all rows are short, or use individual
pure-rank rows. Add that policy to both timing orders
before crediting any wider saving to the new elimination.
Use it as the matched baseline. Keep all pilot results.

## Result

A univariate polynomial can certify an entire block
empty or locate every possible rank in it. The algorithm
visits every low vertical class. On the 128-rank pilot
the matched reader used 1,536 individual checks. The
new elimination used 12 and saved **31.63% of CPU time
or 1.463×** over two timing orders including reduction.
The 24 blocks were selected to test localization. On
the complete four-rank grids the stronger elimination
rejected 197 additional blocks, yet its overhead outweighed
the saved checks. Finding the right blocks at full scale
remains prohibitive.

### Constructing a block

Use \(T=2^{166096404}, X=T^2, A=2^{110730963}\),
\(K=AM\) from the [widest draw](prime_norm_window_wheel_extension.md).
The task is to list the signed sites
\[
  F(x,z)=2x^2+x+9z^2-2z=t_0+Ki,\qquad 0\le i<n\le2^{18}.
\]
All physical levels are below \(X/32\). The half-open
box \([-T/8,T/8)^2\) suffices. For instance \(x=T/8\)
already costs more than \(X/32\), and \(x=-T/8\)
is included. The integral unaries are nonnegative.

Fix \(S=2^s\mid A,\ H=T/(8S)\). Traverse
\(0\le z_0<S\) and solve the unique \(x_0\bmod S\)
in the same range with \(F(x_0,z_0)=t_0\bmod S\).
The difference quotient in \(x\) is odd. Doubling
precision or direct bit lifting suffices, without
any odd CRT table. Put
\[
 x=x_0+Su,\quad z=z_0+Sv,\quad V=9v,\quad
 -H\le u,v<H,\quad L=4x_0+1,\quad B=18z_0-2,
\]
\[
 \tau=(t_0-F(x_0,z_0))/S,\quad
 Q=9(Lu-\tau-(K/S)i)+BV,\qquad
 G=S(18u^2+V^2)+Q.
\]
The required equation is \(G=0\). Reduce \(V^2\) by
this identity over the rationals. Normal monomials of
total degree at most \(d\) have the form
\(i^j u^{k-e}V^e,\ j+k\le d,\ e=0,1,\ e\le k\).
Use weights \(n^j H^k9^e\).

The [triangular rows](prime_norm_window_liftfamilies.md)
apply with zero translate. Their first leading coefficient
in spatial degree \(k\ge1\) is \(1/S^k\). Divide their
second row by nine. In detail let
\(a+b\omega=(9L+B\omega)^{k-1}\) with \(\omega^2=-18\).
Before normalization the mixed row is
\[
 (aV+18bu)(Q/S)^{k-1}/9.
\]
At a solution \(Q/S=-18u^2-V^2\), so the row has an
integral representative in \(u,v,i\). The normalizing
multiplier is integral and the subtracted term is an
integer multiple of \(u^{k-1}V/9\). The top pair becomes
\((0,1/(9S^{k-1}))\), since \(a^2+18b^2\) is odd and
can be inverted modulo \(S^{k-1}\). This removes the
factor of nine in the mixed column weight. The replay
clears denominators by the common scale \(9S^{2d}\).

There are
\[
 m=(d+1)^2,\qquad a_*=\sum_{k=0}^d k^2=
 d(d+1)(2d+1)/6,\qquad b_*=\sum_{k=0}^d k=d(d+1)/2.
\]
Here \(a_*\) is also the sum of the rank exponents,
since \(\sum_{j=0}^d j(2(d-j)+1)=a_*\).
The weighted determinant before clearing denominators is
\[
   \mathcal D=S^{-a_*} H^{a_*+b_*}n^{a_*}.
\]
Keeping all mixed rows intact multiplies this by
\(9^{b_*}\). The sufficient one-row condition after
LLL is \(\sqrt m\,2^{(m-1)/4}\mathcal D^{1/m}<1\).
Check every reduced row's weighted one-norm directly.
Each row strictly below one vanishes at every true site,
by integrality. Empty short lists on toy cases are
handled by exhaustive search within that class.

### From many relations to a rank equation

Put every column containing \(u\) or \(V\) first, then
\(1,i,\ldots,i^d\). Take exact echelon form on the
unweighted coefficient vectors of the short rows.
Rows supported on the last columns are now equations
only in \(i\). Their polynomial gcd must vanish at any
occupied rank. A nonzero constant certifies emptiness.
A nonconstant gcd gives at most \(d\) possible ranks
by integer-root extraction. A zero gcd retains the
entire range. This implication uses only necessity.
The test rejects no site on any of these outcomes.

For the optional extension, multiply each relation by
all nine normal monomials of degree at most two,
including one. Clear each \(V^2\) by
\[
   S V^2=-18Su^2-9Lu-BV+9\tau+9(K/S)i.
\]
Eliminate again, using at most \(9m\) rows and
\((d+3)^2\) columns. Every input still vanishes on
the sites. A nonzero gcd now has degree at most
\(d+2\). These combinations need no further smallness
test. The implementation uses the extension only with
at least two rows and two remaining ranks.

At each retained rank specialize one original short
row to \(P(u)+V R(u)\). If all coefficients vanish
formally there, first remove the full rank factor.
Indeed \(G(u,9v,i)/9\) is primitive at each fixed rank
by the odd \(L\) and dyadic \(S\). The integral
representative of the relation at that rank is
divisible by this primitive conic over the rationals,
hence over the integers. Subtract the conic times the
integral quotient and divide by \(i-i_*\), retaining
an integral representative. The weighted one-norm of
the divided normal form is at most the original one
since \(n-|i_*|\ge1\). Repeat until specialization
is nonzero, as in the original family construction.
With \(G=SV^2+BV-Z(u)\), solve
\[
    S P^2-BP R-ZR^2=0.
\]
If \(R\ne0\), an identically zero polynomial would
give real points for arbitrarily large \(u\) on the
bounded ellipse. If \(R=0\), \(P\ne0\) suffices.
Check both possible vertical roots, divisibility by
nine, both half-open clips and the exact equation.
This gives a complete integer list. Toggle each rank
for each of its sites to recover the required parity.

### Physical work

The sufficient cutoffs below round \(\log_2 m\)
upwards. For intact rows they also bound \(\log_2 9\)
by four. This explains why a one-bit cutoff difference
is only a comparison of sufficient bounds.

| Degree | Columns | Supplied bits | Intact mixed rows |
| ---: | ---: | ---: | ---: |
| 2 | 9 | 102,213,180 | 102,213,181 |
| 3 | 16 | 97,703,776 | 97,703,777 |
| 4 | 25 | 94,912,240 | 94,912,241 |
| 8 | 81 | 89,781,851 | 89,781,852 |
| 16 | 289 | 86,659,008 | 86,659,008 |
| 128 | 16,641 | 83,530,163 | 83,530,163 |
| 12,766 | 162,996,289 | 83,057,876 | 83,057,876 |

The final line minimizes the sufficient cutoff over
degrees 2 through 65,536. There is an obstruction at
every degree. In the highest spatial degree \(k\) of
any nonzero combination at least one top coefficient
in the \(u,v\) coordinates has magnitude at least
\(S^{-k}\), by the triangular blocks. Its weighted
one-norm is at least \((H/S)^k\). This also covers
pure rank combinations at \(k=0\). For \(s\le83048200\)
no such row is strictly small. This lower bound applies
to acquiring the original relations by this method.

For the [35-start schedule](prime_norm_window_wheel_sitecost.md)
the pre-overflow net floor for an odd rank exceeds
.62174525 under the stated Dirichlet GRH and reliability
assumptions. A complete traversal can use this margin.
The 75 reserve days, deterministic proof, independent
replay, 4,700-second setup assumption per start and
position debits cost about 11,652,249 seconds. Add
\(35S\) block generations, reductions, rank eliminations,
all required specializations and list handling. At even
\(10^{18}\) whole blocks per second the last grid row
requires more than \(2^{83057796}\) years for all starts.
The first start alone exceeds \(2^{83057791}\) years
at that rate. Every one of its low classes is visited
even when the next start can be skipped. No acquisition
or discovery-time saving at 50% follows. The next test
would have to share a rank equation across many low
classes before building their individual bases.

### Replay and measured limits

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_wheel_jumps.py
~~~

The [replay](prime_norm_window_wheel_jumps.py) checked
448 complete classes, 418 empty and 30 signed sites,
against the independent discriminants. Both versions
returned exactly the same lists. Changing the step
altered 29 site records. Dividing the first normalized
mixed row by another two was nonintegral at 13 sites.
All eight separate signed edge cases passed.

| Four-rank series | Intact rows | Mixed rows divided by nine |
| --- | ---: | ---: |
| Fallback classes | 355 | 53 |
| Fallback pairs checked | 9,460 | 888 |
| Matched rank checks | 372 | 1,580 |
| After ordinary elimination | 278 | 1,411 |
| After extended elimination | 272 | 575 |
| Newly empty, ordinary | 15 | 30 |
| Further empty, extended | 0 | 197 |

The divided-row extension invoked 307 matrices of at
most 54 by 25. The final small replay took 94.847,
92.242 and 172.477 CPU ms for the matched, ordinary
and extended paths including common work. The 12
additional planted cases at 120 bits of coordinate
scale all localized to a single rank out of eight.
All eight specializations per case agreed.

On the 180-bit grids the base is
\((T^2+12A-16)/72\). Solving the horizontal dyadic
class near the middle of a chosen rank gives the
corresponding accepted start by exact division.
Each width used three such plants, their three
neighbors, two degrees and two cutoff choices.
There were 12 returned site records per width,
including repetitions across degree and cutoff.
The independent full rank loop in this comparison
uses the same short-row construction. Only the tiny
discriminant scan is independent of that construction.

| Ranks | Policy | Rank checks | Forward CPU ms | Reverse CPU ms |
| ---: | --- | ---: | ---: | ---: |
| 32 | All ranks | 768 | 156.216 | 157.294 |
| 32 | Individual rows and full rank | 384 | 133.671 | 141.759 |
| 32 | Ordinary elimination | 12 | 119.171 | 120.174 |
| 32 | Extension enabled | 12 | 119.149 | 118.853 |
| 128 | All ranks | 3,072 | 285.628 | 269.920 |
| 128 | Individual rows and full rank | 1,536 | 193.481 | 189.286 |
| 128 | Ordinary elimination | 12 | 131.253 | 130.441 |
| 128 | Extension enabled | 12 | 139.180 | 127.401 |

Relative to the individual-row policy, ordinary
elimination saved 13.10% pooled at 32 ranks or 1.151×,
with order-specific savings 10.85–15.23%. At 128 ranks
the pooled saving was 31.63% or 1.463×, with 31.09–32.16%
in the two orders. The extension never activated on these
larger selected blocks. Both timed orders rebuild the
basis per policy, including determinant and transformation
checks. The common preparation of the supplied blocks
is excluded from these kernel times. The prior 32-rank
pilot measured all, ordinary and extension-enabled CPU
ms of 146.235, 133.460, 125.509 forward and 150.955,
131.984, 141.208 reverse. The 128-rank pilot measured
269.663, 145.560, 127.383 and 250.687, 120.515, 123.630.
These are timing ranges on repeated inputs. The sample
design gives no population interval for the chance of
a successful jump.

The four offline low-priority M4 runs used 6.16 CPU
seconds, 6.54 summed wall seconds and 36,913,152 bytes
peak RSS. No model fitting or prediction enters the
reader. Production-scale validation remains open.
