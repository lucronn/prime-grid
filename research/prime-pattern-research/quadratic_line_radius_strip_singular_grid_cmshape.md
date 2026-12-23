# Shape-sensitive diagnostic for 26 questions

## Protocol · 2026-12-19

The [27-call certificate](quadratic_line_radius_strip_singular_grid_cmbulk.md)
has an optimistic independent-survival diagnostic at
TF45. For 26 calls it counted every lag-22 third-group
bin at or above the worst-case Fibonacci threshold as
a loss. Its smallest expected number of such bins
was .292. Replace the size test by the [exact dyadic
cost](quadratic_line_radius_strip_singular_grid_cmwheel.md).
This is a diagnostic for choosing a proof target.

Use identical lag-22 shapes and gap \(g=2,\ldots,7\),
and let each admitted position survive independently
with probability .0666197. Compute the full weight
distribution, including the probability of exceeding
\(2^{g+1}\), by recursion on the two child lists. Keep
the same charge of one failure for *any* unresolved
bin in an attempted group. Verify by exhaustive subset
enumeration on a contiguous and a nonconsecutive list
through twelve positions. Compare against the plain
count and universal size caps. Sum the actual shape
multiplicities for the third group and then the last
four groups under the continuation weights of Plan B.

If the idealized weighted loss clears the .01262313
scaled slack of Plan B, repeat that gap at TF32
and compare to a model using exact active-prime
translations at seven with other survival flags
independent. This tests sensitivity to local
correlations. The second lag-22 group needs to use
the six-question schedule at gap four to fit 26 and
its separate overflow bound must be counted. A
candidate aiming at a genuine proof must include
that cost or a better bound for that group. Give
the remaining required improvement. No new sieves
or label sampling.

### Follow-up after the first distribution replay

The exact cost diagnostic at TF45 passed the nominal
threshold at gaps 5, 6 and 7. At gap 7 the TF32
diagnostic failed. Before pursuing a proof, test
the intermediate upper densities at TF36, TF38 and
TF40 at gaps 5–7. Include the cost of the separate
second-group TF32 bound. Compare the TF40 estimate
at gap six and seven with a model using the actual
two forbidden residues at seven. Verify only the
arithmetic of these independent models. They remain
distinct from a finite-start bound.

## Distribution calculation

Use the same six lags \(22,22,22,21,20,20\).
The first branch uses one root and 25 questions.
Use TF32 at gap four with six terminal questions
on the second branch. It costs \(2+18+6=26\)
and has the proved whole-group risk at most
.008393228. With the first continuation weight
this consumes .00659035721 of the .0126231338
scaled slack. There remains **.00603277659** for
the last four groups after weighting. For each of
those groups the question count after the root
checks and ordinary splits is \(g+1\) at gap \(g\).

On a signed list, use the exact external weight
\(W\) of a dyadic search. In the diagnostic an
admitted leaf has independent weight one with
probability \(p\), zero otherwise. For left and
right child distributions \(P_L,P_R\), the mass
at \(j\) is
\[
           \sum_{\operatorname{merge}(x,y)=j} P_L(x)P_R(y).
\]
The [deterministic merge](quadratic_line_radius_strip_singular_grid_cmwheel.md)
is monotone and at least \(x+y\). It suffices to
store every value through the target \(2^{g+1}\)
and a single overflow state. In fact \(x+y>2^{g+1}\)
is equivalent to a parent overflow. Translation
of all positions by the same integer permutes
dyadic residues at every depth, so equal translated
lists can reuse the same distribution.

Sum the overflow probabilities with the exact
shape multiplicities of the actual starts. This
computes the expected number of unresolved bins
under the specified model. It also gives a union
bound **in that model**, without requiring different
bins to be independent. The loss calculation uses
the original continuation weights, the second-group
charge and the expected counts for the last four
groups. The model is used only to prioritize a
rigorous bound on the true finite-start process.

### Results

Lag 22, third group, probability .0666197 per
admitted slot. The count column charges lists with
more than \(2^{g+1}\) leaves. The universal column
charges every list above the Fibonacci guarantee.
The middle column charges exactly the lists requiring
too many questions in the independent model.

| Gap | Count only | Exact dyadic cost | Universal size |
| ---: | ---: | ---: | ---: |
| 2 | 44.49986 | 159.0445 | 299.65706 |
| 3 | .0250872 | 3.867155 | 23.56454 |
| 4 | \(1.98\cdot10^{-8}\) | .05141967 | 2.40298 |
| 5 | \(3.30\cdot10^{-20}\) | .00036582 | .43078 |
| 6 | \(2.41\cdot10^{-43}\) | .00000180 | .29231 |
| 7 | \(3.71\cdot10^{-89}\) | \(8.41\cdot10^{-9}\) | 1.56447 |

At gap seven every later branch has eight terminal
questions and up to 1,449 consecutive raw slots in
the reached bin. The independent TF32 diagnostic
at .0938 gave a weighted loss of .03169224, too
large. For TF36, TF38 and TF40 use the same
[partial summation](quadratic_line_radius_strip_singular_grid_cmbulk.md)
as for TF32, replacing 32 by the cutoff exponent
and rounding the density up to six decimal places.
The table includes the second group's fixed charge.

| Cutoff | Marginal | Gap 5 loss | Gap 6 loss | Gap 7 loss |
| --- | ---: | ---: | ---: | ---: |
| TF36 | .083268 | .08080634 | .01004476 | .00684491 |
| TF38 | .078885 | .02840320 | .00720981 | .00661595 |
| TF40 | .074941 | .01320690 | .00670437 | .00659293 |
| TF45 | .0666197 | .00697510 | .00659225 | .00659037 |

As a sensitivity check, enumerate the seven translations
of the exact pair of forbidden classes at seven, and
give the other flags independent probability \(7p/5\).
This preserves each marginal. At TF40 the gap-six and
gap-seven weighted figures become .00665302 and
.00659169. At TF45 and gap seven the third group's
expected count changes from \(8.41\cdot10^{-9}\)
to \(3.92\cdot10^{-9}\). Even this one prime changes
the small tails appreciably. An independent-slot
approximation cannot certify them.

## Working target for the actual sieve

At TF40, gap seven, the last four groups consume
about \(2.58\cdot10^{-6}\) under independent survival.
A rigorous bound could exceed that number by a factor
of 2,300 and still fit the remaining allowance.
At TF36 the corresponding tolerance is about 23.
To price TF40 conservatively, split at \(2^{35}\).
The active prime count is bounded above by
\(2^{33}+(2^{39}+4.144\cdot2^{20})/(35\log 2)\),
less than \(3.126\cdot10^{10}\). At the projected
two microseconds per active prime, 10 ns per odd
integer, 50 ns per strike on at most twice this
prime count plus \(1449\cdot2.77\), and one second
of fixed work, this is under .824 serialized M4-days.
Only one bin is processed. With the previous proof,
replay and reserve allowances the 26-call price
would be 8.847–9.143 T4-days per answer. Neither the
new probability bound nor such an evaluator has
been demonstrated.

The [replay](quadratic_line_radius_strip_singular_grid_cmshape.py)
independently minimized the worst-case search depth
on all 8,192 subsets of two signed lists through
twelve positions and compared the resulting depth
tails at budgets zero through four. They agreed to
\(10^{-12}\). All model distributions use binary64
positive mass sums, including overflow, without
subtraction from one. The comparisons across cutoffs
reuse the same deterministic shapes. There are no
training labels or discovery confidence intervals.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmshape.py
~~~

The initial distribution replay took 1.24 M4 CPU
seconds and 1.27 wall. The intermediate cutoffs took
1.87 CPU and 1.93 wall. Total **3.11 M4 CPU seconds**,
3.20 summed wall, peak RSS 30,998,528 bytes.
No production sieve, accelerator, cloud or prime
tests. Next, bound the rare hard shapes on the
finite-start wheel using joint occupancies of
disjoint sibling branches. Preserve the off-center
splits allowed by the merge, and compare with the
.00603277659 weighted threshold.
