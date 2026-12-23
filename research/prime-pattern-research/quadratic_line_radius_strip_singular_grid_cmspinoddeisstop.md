# Pricing the first odd grid with mutually exclusive losses

## Protocol · 2026-12-19

Keep the full [grid draw](quadratic_line_radius_strip_singular_grid_cmspinoddeisbatch.md) and
ask for exactly one parity per root and per descent.
Compare the entire positive shell to restricting the
same grid to the [centered window](quadratic_line_radius_strip_singular_grid_cmspinoddeislocal.md).
Charge the latter selection on every call. For the
whole shell use \(s+b+2\) lifts, for the centered
window \(s+b+1\). Keep the same sweep
\(1\le b\le8,\ \max(7,b+2)\le s\le\min(20,24-b)\)
and 256 equal slices per initial band. Require .505
before the prior .002 joint acquisition debit, one
proof and independent replay. Count all random input,
retries and setup. Minimize total calls within this
preselected family, breaking ties by the larger floor.

A false mark that cancels the only prime cannot at
the same time stop the search on an isolated wrong
answer. Use an inequality for the difference of the
two stopping probabilities and minimize the entire
finite-horizon success expression. Compare separate
charges, the difference inequality, and the additional
bound obtained by counting mixed prime and false
pairs on the **same** population. Compare any sharper
ordered-pair constants independently to the original
ones. Reject any bound on one failed pointwise case.

Check all prime and false counts through 24 including
all possible stopping outcomes, and compare both
proposed minima against a rational grid of intervening
probabilities and multiple horizons. On all starts
at \((K,d,s,b)=(7,4,3,1),(8,3,4,2),(9,5,4,2)\)
check the signed support and descent on each mask
against independent reflected product coefficients
and trial division. Check the centered prime
bijection, false stops and cancellations explicitly.
Keep computations small and single-threaded.

### Additional policy fixed before the numerical sweep

On an odd grid, discard a decoded slot if the usual
65,536 late screen or the eligibility check fails.
Continue while there is room for another root and
its complete descent, with a hard budget of 4,096
calls. Compare the first hit, the repeated screened
policy at each fixed width, and a policy choosing
the next width from the remaining budget. Minimize
over the joint good, bad and fatal stop probabilities
at every continuation. Charge every possible screen
and only one survivor for proof and independent replay.
Keep all preliminary strikes outside the read. Compare
to an exact enumeration on a short horizon, and use
directed rounding for the full schedule.

## Conditional prices

All floors assume Dirichlet GRH and successful acquisition
of the required bit on each call, with at most .002 total
read-error probability already subtracted. The [ordered
and mixed pair estimates](quadratic_line_radius_strip_singular_grid_cmspinoddeismixed.md) themselves
are unconditional. These are counts of whole calls,
including descent calls. No measured speedup follows.

| Stopping calculation | Full positive shell | Centered window |
|---|---:|---:|
| Separate charges for cancellation and wrong stop | 2,343 | 368 |
| Joint charge using the original pair upper | 1,703 | 350 |
| Joint charge and tighter prime pair upper | 1,570 | 335 |
| Also use the mixed upper | 1,295 | 324 |
| Screen and continue, fixed width | 1,120 | 316 |
| Screen and continue, variable width | **1,118** | **314** |

The leading widths are \(s=14,b=3\) and \(s=16,b=3\),
respectively. The full read uses the [two ordinary
folds](quadratic_line_radius_strip_singular_grid_cmspinoddeisbatch.md). For the centered read,
first keep the output terms satisfying
\[
         |x|<y,\qquad X/8\le 2y^2-x^2<X,\qquad X=T^2 .
\]
The height truncation \(T/4\le y<T\) and the automatic
selector at three apply in both cases. All real masks
must be paid for before folding, or applied to the
individual recovered tuples. The centered restriction
leaves \(-q\le i<q\), so \(j+B(i\bmod 2q)\) is unique
with \(L=s+b+1\) bits. Use \(4q\) and \(L=s+b+2\)
on the full shell. Recover the low row bits then the
address bits by querying one child at a time and using
the other if the requested one has even parity.

## Counts on the same input law

Let \(Z\) count credited prime positions, \(F\) the
composite marks in the credit range and \(F_L\) those
composite marks surviving trial division through 65,536.
Let \(e\) upper-bound the probability of any uncredited
tiny mark or failure of the proof distance test. Use
\[
       \mathbb E Z\ge A,\quad \mathbb E Z(Z-1)\le B_2,\quad
       \mathbb E F\le f,\quad\mathbb E F_L\le f_L,\quad
       \mathbb E ZF\le M .
\]
The grid law has \(X/(4DqB)\) equally likely starts
with \(2K-d-s-b-2\) bits each. The first, false,
late and exceptional bounds add over the \(B\) bands
by partitioning the entire original interval. Multiply
the [whole-shell](quadratic_line_radius_strip_singular_grid_cmspinoddeiswhole.md) or [centered
bounds](quadratic_line_radius_strip_singular_grid_cmspinoddeislocal.md) by \(B\), including their
errors. Each law credits the central progression with
more than \(2^{221490616}\) distinct primes under the
stated GRH hypothesis. Independence is between fresh
grids. Within a grid use the actual joint upper sieve.

In the full law this exception debit covers tiny
labels with all possible square cofactors. The
[integer tail estimate](quadratic_line_radius_strip_singular_grid_cmspinoddeismixed.md) with
\(n\ge1\), including \(n=1\) for a tiny prime,
bounds their probability by
\[
 16qB\left(\frac{4}{6\cdot2^{128}}
                  +\frac DT(1+\log T)\right).
\]
Together with the proof-distance bound this fits
\(e=B2^{-90}\) over the stated widths. The larger
cofactor error in \(f\) need not be used here.

For the centered mask let \(h_-,h_+\) be the lower
and upper endpoints of \(y_j/T\) in one of the 256
phase slices. Per sign the possible values of
\(|x_i|/R\) lie between
\[
    q\sqrt{\max(0,2h_-^2-1)},\qquad
    q\sqrt{\min(h_+^2,\,2h_+^2-1/8)} .
\]
Use the ceiling of the upper endpoint minus the
floor of the lower as the number \(n\) of possible
cells. Each sign leaves at most \(\lceil 2n/3\rceil\)
indices in two runs modulo three. Compute the ceiling
of a square root of positive integer \(v\) as
\(1+\lfloor\sqrt{v-1}\rfloor\) before dividing by
the common denominator and rounding up. Use these
row totals in the [joint upper](quadratic_line_radius_strip_singular_grid_cmspinoddeismixed.md)
with the same 256 slices, span and four runs per
row. For the unmasked read use the original row totals.

At the leading widths the inputs are as follows,
displayed with lower bounds rounded down and uppers
rounded up. The calculations use rational values.

| Bound | Whole | Centered |
|---|---:|---:|
| \(A\) | .00122867875 | .00397523374 |
| \(B_2\) | .00055258987 | .00149318461 |
| \(f\) | .00022264181 | .00025033224 |
| \(f_L\) | .00000010791 | .00000012132 |
| \(e\) | \(2^{-87}\) | \(2^{-253}\) |
| \(M\) | .00003500134 | .00009436538 |

## The first stop

Let \(G,U\) denote the probabilities that the first
root of a fresh draw stops correctly or incorrectly,
under exact acquisition. Use a deterministic descent.
An incorrect stop includes a failed eligibility check
when the policy gives up. Put
\[
   a=A-B_2,\quad g=a-f-2e,\quad
   h=a-\min(f,M)-e,\quad u=f+e,\quad r=f_L+e .
\]
The joint bounds are
\[
         G-U\ge g,\qquad G\ge h,\qquad U\le u .                 \tag{1}
\]
Off exceptions use the indicator \(I=[Z=1]\), which
dominates \(Z-Z(Z-1)\) on all nonnegative integers.
When \(Z=1,F=1\) the total is even. A wrong stop
when \(Z=1\) requires at least two false marks.
Thus the difference of the stop indicators is at
least \(I-F\). A correct stop has indicator at least
\(I-\min(F,ZF)\). A wrong stop costs at most \(F\).
Charge respectively \(2e,e,e\) for exceptions and
take expectations. The old separate charges allowed
one false mark to cost both a cancellation and a
wrong stop on the same draw.

For \(n\) independent fresh draws stopping on the first
odd answer the success probability is
\[
            G\sum_{j=0}^{n-1}(1-G-U)^j .
\]
It increases in \(G\) and decreases in \(U\), by
coupling the three outcomes. Thus in (1) consider
only the segment from \((h,h-g)\) to \((g+u,u)\).
Use \(h>0,\ g>0,\ a+f<1\) for this comparison.
On the segment put \(t=1-G-U\). Twice the value is
\(1-t^n+g\sum_{j<n}t^j\). Its derivative divided by
\(t^{n-1}\) is \(g\sum_{j=1}^{n-1}j t^{j-n}-n\),
nonincreasing for \(t>0\). Hence an endpoint minimizes
the value. This shorter derivative argument and the
indicator inequalities were independently checked.

For the first-stop comparison the two endpoints are
even attainable as abstract distributions of the
counts in the small-probability regime here. Assign
mass \(B_2/2\) to \((Z,F)=(2,0)\), mass \(\delta\)
to \((1,1)\), mass \(a-\delta\) to \((1,0)\),
mass \(f-\delta\) to \((0,1)\), and the rest to
\((0,0)\). Convert mass \(e\) of the \((1,0)\)
answers to distance failures. Use \(\delta=0\) or
\(\min(f,M)\). This explains the limit of strengthening
that particular bound from the moments alone.

## Spending the unused calls after a rejection

Keep the first valid survivor for the single proof
attempt. A failed distance, eligibility or trial test
releases the remaining budget for a new independent
root. A wrong survivor has probability at most
\(\min(U,r)\). For \(c>L\) remaining calls write
\(V=V_{c-1},\,W=V_{c-1-L}\), using zero at budget
zero. The attainable continuation lower for this
width is at least
\[
           \min_{G,U}
               \{G+(1-G-U)V+\max(U-r,0)W\}.                  \tag{2}
\]
A quiet root costs one call, a rejected odd root
costs \(1+L\) and a wrong survivor terminates.
A valid proof attempt is reserved outside the calls.
For \(V\ge W\) the expression increases with \(G\)
and decreases with \(U\) holding the other fixed.
On the segment from (1) it is piecewise linear, so
evaluate both endpoints and the kink \(U=r\) if
internal. This argument also works when \(g\le0\)
and \(h>0\) with feasible endpoints.

Take the maximum of (2), over affordable widths,
and the option to leave a call unused. This enforces
monotonicity of the lower bound. For a fixed width
only that option and the one width are available.
In the [implementation](quadratic_line_radius_strip_singular_grid_cmspinoddeisstop.py) round
\(G\) down and \(U,\min(U,r)\) up to the next
multiple of \(2^{-64}\) in the appropriate direction.
These replacements preserve the lower by the same
ordering. Round each resulting continuation down.
A second check rounded only after evaluating the
exact affine expression on the chosen policies.

For the whole shell use \((14,3)\) at \(c\ge20\).
For \(c=11,\ldots,19\) in increasing order use
\[
 (7,1),(8,1),(9,1),(10,1),(11,1),(11,2),(12,2),(13,2),(13,3).
\]
For the centered window use \((16,3)\) at \(c\ge21\).
For \(c=10,\ldots,20\) use
\[
 (7,1),(8,1),(9,1),(10,1),(11,1),(12,1),(13,1),
 (13,2),(14,2),(14,3),(15,3).
\]
Stop when no width fits. The penultimate continuation
uppers for these lower-bound recursions after subtracting
.002 are .50271312 and .50225334, below the prespecified
.503 target. They are not uppers on actual success.

## Full price and checks

Reserve 86.06894–109.21294 modeled T4-days for a
[proof plus independent replay](quadratic_line_radius_strip_singular_grid_cmspinoddthreeprice.md),
75 further days and two hours for setup and final
decoding. At 52 microseconds per small prime per leaf
over 6,542 primes, the respective upper screen charges
are 34.358584 and 10.545704 seconds. These are modeled
prices. The screen caps are the budgets divided by
the shortest affordable complete attempt, rounded down.
Use the largest per-grid coin count for every possible
fresh root, including the final short schedule.

| Policy | Calls | Conditional floor | Screens at most | Random bits at most | Modeled T4 seconds per whole call |
|---|---:|---:|---:|---:|---:|
| Full | 1,118 | .50302945 | 101 | 245,411,624,688 | 13,964–15,753 |
| Centered | 314 | .50343318 | 31 | 67,554,643,980 | 49,722–56,090 |

All input generation, root lifting, selection, arithmetic,
reduction, validation, child queries, decoding overhead
and retries must fit the price. No emission budget is
assumed for the implicit parity. An implementation using
explicit lists must charge them inside the same time.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_singular_grid_cmspinoddeisstop.py
~~~

The pointwise checks covered 913 feasible outcomes
and the finite-horizon comparison covered 266 rational
points. A direct enumeration of the short three-outcome
tree agreed at the six-call crossing. In 80 physical
grids the whole law gave 5,098 positions, 1,711 prime
positions, 210 false marks, 23 odd descents and 30
cancellations of odd prime parity. The centered law
gave 2,110 positions, all 703 expected primes exactly
once, 75 false marks, 36 odd descents including five
wrong stops and 16 cancellations. All physical-cell
bounds and independent ideal bits agreed. These are
exhaustive small controls, with no inference on prime
enrichment at target size.

The sweep used **2.03 M4 CPU seconds**, 2.08 wall and
32,784,384 bytes peak RSS. The alternative rounding
check below used **.39 M4 CPU seconds**, .40 wall and
30,359,552 bytes peak RSS.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B - <<'PY'
from quadratic_line_radius_strip_singular_grid_cmspinoddeisstop import bounds, fixed_point, budget, F, SCALE
for centered, widths in (
    (False, [(s, 1) for s in range(7, 12)]+[(s, 2) for s in range(11, 14)]+[(13,3),(14,3)]),
    (True, [(s, 1) for s in range(7, 14)]+[(13,2),(14,2),(14,3),(15,3),(16,3)]),
):
    table = {w: bounds(centered,*w).endpoints() for w in widths}
    choices = [(s,b,s+b+2-int(centered),fixed_point(entries)) for (s,b), entries in table.items()]
    c, value, schedule = budget(choices)
    print("Centered, budget, policy changes", centered,c,[(i+1,w) for i,w in enumerate(schedule) if i and w!=schedule[i-1]])
    # Upper and lower via truncating the exact affine payoff only after taking its minimum.
    lo, hi = [0], [0]
    for cost, w in enumerate(schedule, 1):
        if w is None:
            lo.append(lo[-1])
            hi.append(hi[-1])
            continue
        rest = cost-sum(w)-3+int(centered)
        assert rest>=0
        for seq, sign in ((lo,1),(hi,-1)):
            answer = min(g*SCALE+(1-g-u)*seq[-1]+(u-r)*seq[rest] for g,u,r in table[w])
            seq.append(sign*(sign*answer//1))
    assert hi[-2]*1000 < 505*SCALE <= lo[-1]*1000
    assert 0 <= lo[-1]-(value+F(2,1000))*SCALE < 4*c
    print("Penultimate upper, final lower after read debit", float(F(hi[-2],SCALE))-.002,float(F(lo[-1],SCALE))-.002)
PY
~~~
