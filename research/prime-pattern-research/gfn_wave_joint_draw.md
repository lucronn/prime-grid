# Joint width and valuation price for a uniformly sampled list

## Protocol before numerical checks · December 21, 2026

Use only the [40-bit valuation histogram](gfn_phase_transfer.py),
the archived 256 width guarantees, and the 3,129,803 measured
survivors through 46 bits. The [signed draw proof](gfn_wave_draw.md)
allows limited shortening after selecting the unordered sample.
Its current reserve for the six variable valuation levels totals
3,488,745 blocks, worth 36.950340 T4-years. At a uniform rate
the largest possible average valuation of 46-bit survivors from
this histogram alone is 1.9164072, which would release about
5.04 / 4.72 years at the old nominal and .99 quotas. Using the
raw 40-bit mean 1.666105 would suggest 9.21 / 8.93 years.
These are scale estimates. Neither calculation protects against
selection or survival differences by valuation.

* Charge \(u_i=w_i-\gamma a_i\), where \(a_i=v_2(D_i)\),
  \(w_i\) is the archived width and \(\gamma\) is the price of
  moving \(2^{23}\) mixed steps to plain, rounded up in mixed
  steps. Keep three additional plain blocks per funded slot.
  First dominate the true unordered sample trim pointwise
  by promoting valuations to the largest possible marginal
  histogram, then upper-bound the first moment and both
  variance terms by pairing increasing valuations with
  decreasing widths. No assumption on their joint ranks.
* Exhaust all injections of four rows into a five-item
  toy histogram and permutations of four unequal survival
  rates. Test promotion, mean rearrangement and centered
  squares. Check the expense, order loss and trim dominance
  on all unordered live samples and their orders for a
  chosen assignment including negative joint credits.
  Require failures when using the unscreened mean or
  treating the worst pairing as a pointwise bound.
* Use the centered harmonic price only, testing net credits
  345,000 to 410,000 in steps of 25 at caps one below
  through sixteen above each [previous selected draw](gfn_wave_draw.md#matched-prices-and-checks).
  Compare at both required score floors, the prior strict
  floors, and the exact selected scores using the previous
  tariffs and unchanged discovery and proof assumptions.
  Check neighboring credit levels and cap choices, full
  price differences and both density scenarios. Add one
  further T4-day for joint charge calculation and audit.
  Require at least three T4-years saved at every matched
  comparison. These are conditional price calculations
  with no new prime labels, census, GPU or cloud work.

### Additional scope test before evaluating the price ceiling

The first replay saved more than four years in every comparison.
Before asking for a more detailed census, bound the remaining
gain within the same centered signed-price formula, at the two
original required scores and the same local cap grids. Give
an ideal oracle the full 46-bit joint table for free. Allow the
470,197 removals to have the highest possible valuations, match
the remaining valuations optimally to the width credits, discard
all variance and rounding penalties, waive the eight days, and
keep the original calibrated discovery law. Test whether ten
more T4-years are feasible at either density. Include the
alternative with a fixed promoted histogram and test two
further years. Check the extremal assignment and convex
loss bound over the same 120 toy injections. This is an
upper limit for the specified certificate only.

## A mixed-step equivalent for each actual row

Keep the [same 40-bit products and 46-bit survivors](gfn_wave_quantile.md#two-bounds-from-one-earlier-list)
of the form \(N_i=(16D_i)^{2^{23}}+1\). A survivor in rank
group i has guaranteed length credit \(w_i\) mixed steps.
The [phase rule](gfn_wave_valuation.md#bounds-on-the-surviving-groups)
moves \(3+a_i\) blocks of \(2^{23}\) steps from mixed
to plain, \(a_i=v_2(D_i)\in[0,6]\). At the replicated times
\(m=6.48008869930816857,\ t=6.51993273160819188\)
milliseconds, a moved block costs 334.235968104234 seconds.
Take
\[
  \gamma=\left\lceil2^{23}(t-m)/m\right\rceil=51579,\qquad
  u_i=w_i-\gamma a_i .
\]
Every actual job is covered by a full-width primary, three
moved blocks and the signed credit \(u_i\). A negative
credit increases its bill. For the funded cap C retain all
three baseline blocks per slot even on a short list.

The [sampled draw](gfn_wave_draw.md#uniform-sample-and-cost-guarantee)
uses \(N=\sum_iY_i\) final survivors and uniformly samples
\(T=\min(C,N)\) of them as an unordered set A. With target
net credit x, set
\[
  \widehat D=\frac NT\sum_{i\in A}(x-u_i),\quad
  d=\left\lceil(\widehat D)_+/319101511\right\rceil.
\]
Use d zero when T is zero. The paid prefix has at most
\(\min(T,(C-d)_+)\) members in their original random order.
All \(u_i\le898489\), so omitting a job still saves enough to
cover the same denominator. The sample is selected without
using its internal order, and the trim depends only on the
identities and charges in it. The discovery debit is therefore
at most \(Ed/C\) across all recovery checkpoints. All actual
row costs, including the valuations of jobs with negative
net credit, must be used for this rule.

## Missing valuations and the rearrangement

Set \(N_0=3129803\). The [six measured valuation tails](gfn_wave_valuation.md#bounds-on-the-surviving-groups)
through 40 bits on the first 3,600,000 rows are
2,720,687, 1,758,989, 970,861, 387,918, 129,763 and
29,759. Since each actual 46-bit survivor is on that list,
its sorted valuation vector is bounded entrywise by the
largest \(N_0\) members of the 40-bit vector. Assign these
larger values in the order of the actual valuations, calling
them \(\tilde a_i\). For every fixed live set, sample and cap
the trim from \(\tilde a\) is at least the actual trim. Apply
the probabilistic bounds to this enlarged trim on the same
rows. All labels, survival gates and selection probabilities
remain attached to their original rows.

The association of \(\tilde a_i\) with width and final survival
probability \(s_i=EY_i\) can be arbitrary. For the mean of
the enlarged estimator, use
\[
 \sum_i (x-w_i+\gamma\tilde a_i)s_i
 \le \sum_i(x-w_i^\downarrow+\gamma\tilde a_i^\uparrow)
                   s_i^\uparrow .
\]
Indeed each additive term is maximized by aligning increasing
sequences. The signed survival witnesses apply uniformly to
subsets of any specified size, including the true order by
\(s_i\). Therefore the [centered mean bound](gfn_wave_draw.md#two-mean-bounds-on-the-signed-deficit)
applies to the sorted virtual credits
\(u_i^*=w_i^\downarrow-\gamma\tilde a_i^\uparrow\).
This step controls a mean. It need not dominate the cost
of an individual sample.

For the variance, \(\sum_i(x-w_i+\gamma\tilde a_i)^2\)
is maximized by the same ordering because the only variable
cross term is \(-2\gamma\sum_i w_i\tilde a_i\). Centering
at the mean of all enlarged credits also gives this maximum,
as their sum is permutation invariant. Thus both [variance
terms](gfn_wave_draw.md#survival-and-sampling-variance) and
both expected trim bounds can use \(u_i^*\). The comparison
never uses the spread of the original 46-bit valuations
as a surrogate for that of an enlarged vector.

In the [implementation](gfn_wave_joint_draw.py) split the
old width groups at \(N_0\) less each tail count. The 262
groups have total credit 1,259,547,300,441, minimum
−190,894 and squared spread 211,180,721,117,303,949.43.
Adding 100,000 to both the virtual credits and x allows
the original price routine to use its original grid.
Subtract this common offset before billing. At each cap
the replay scans credits downward until it finds the largest
affordable passing credit. The ordered scan and an earlier
binary search agreed on every selected offer.

## Matched discovery prices

The [original draw](gfn_wave_draw.md#matched-prices-and-checks)
assumes the single whole-list conditional mean over the 79-bit
survivors, prescribed signs, independent fresh columns, independent
terminal thinning and the prior incident model. Retain all its
risk allowances, even those associated with the old valuation
bounds. The final screen ends at \(83+\log_2(5/4)\).
Use the full three-block tariff plus the signed credit,
the same screen and 1,517.543111 prior years, 119.125625
fixed years for proof, verification, disputes and audit, all
primary and retry allowances and eight extra days in total.
The last day covers calculating and replaying the joint fee
on the paid sample. No new model training or inference is
needed. Future screening yield and sustained rates are still
unverified.

| Density and comparison | Cap | Credit x | Proof score | T4-years | Years saved | Percent | Speedup |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1, required | 1,572,257 | 396,650 | .500088284271 | 112,909.559311 | 4.527298 | .004010% | 1.000040097× |
| 1, stricter | 1,572,257 | 396,600 | .500088349477 | 112,909.575453 | 4.525411 | .004008% | 1.000040080× |
| .99, both floors | 1,588,130 | 396,625 | .500088432659 | 114,032.913786 | 4.206240 | .003688% | 1.000036886× |
| .99, prior selected | 1,588,130 | 396,600 | .500088461882 | 114,032.921939 | 4.198087 | .003681% | 1.000036815× |

The two nominal offers cover the earlier required and
stricter scores .500088250030704 and .5000883230928346
and their respective original selected scores .5000882565641396
and .5000883399640719. At .99 the third offer covers both
.500088407581535 and .5000884319127850. The final offer
covers the previous actual selected score .5000884516941769.
The corresponding previous prices were 112,914.086608 /
112,914.100865 / 114,037.120026 / 114,037.120026.
The nominal required comparison adds one funded slot.
The two nominal offers keep 3,132,053 retry starts each,
the .99 offers 3,163,597. Trims in table order have expected
upper bounds .408749, .306228, .346520 and .300110 jobs.
At credit x plus 25 the four scores fall to .500088242493,
.500088319784, .500088397604 and .500088432659 respectively.
Reducing the cap by one at fixed x also failed every comparison.
The tariff and direct differences agree within \(10^{-35}\)
T4-year. No measured primality or throughput gain follows.

## Limit from a hypothetical full joint census

Fix the same signed certificate, integer credit and gamma,
width group boundaries, recovery law and local cap ranges.
Set \(z_i=x-u_i\). Each positive layer in the centered
mean formula has penalty at least .023 per unit because
\(1.38\cdot1.10616559472751\cdot.015386471596>.023\).
For each negative layer even the largest rate witness
.5397586675 implies a penalty of at least .012 from
\(-\log(.5397586675)-.61167+.008053088075\).
The unscaled signed bracket is consequently at least
\[
 F(x)=\sum_i[z_i+.023(z_i)_++ .012(-z_i)_+] .
\]
If this is positive, the certificate retains the full
positive bracket. Either charged trim bound is then at
least \(F(x)/319101511\) jobs. For any nonnegative score
margin h before trimming it is necessary that
\(F(x)\le319101511\,C h\).

The function in brackets is convex and increasing in z.
It is minimized by retaining the lowest valuations, then
pairing largest widths with largest valuations. Indeed
a swap from opposite to like order preserves the sum of
the two z values while weakly decreasing their distance.
For the promoted control only the latter step is allowed.
The ideal 46-bit histogram subtracts 470,197 from each
tail, clipping at zero. This gives valuation sum 4,039,946
versus the promoted 5,997,977. Even an oracle aware of all
actual pairings cannot improve on this relaxation of the
given centered certificate.

Waive the eight extra days, omit variance and rounding
loss, allow every integer credit and use bisection on the
necessary inequality. The promoted control gives price
floors 112,908.191053 / 114,031.526780 at credits
400,601 / 400,594. This leaves **under 1.368258 / 1.387006
T4-years** in that control. The ideal 46-bit table gives
112,897.833070 / 114,021.064552 at credits 432,684 /
432,676, leaving **under 11.726241 / 11.849234 years**.
Both lower-price pairs use caps 1,572,256 / 1,588,129.
The second estimate cannot exclude another ten years.
These bounds are specific to the centered rule and search
range. A next low-cost check is a representative sample
of earlier products to bound the valuation mass removed
through 46 bits, charging the sampling error and avoiding
any extrapolation of deterministic timing windows.

## Controls and resources

The tiny calculation exhausted 2,880 paired orderings.
Using the original mean failed 72 injections and treating
the extreme pairing as a pointwise cost bound failed 112.
All 2,520 convex minimum comparisons passed. The 93 unordered
live samples and 212 orders passed the expense and discovery
inequalities with 27 strict trim differences and 62 displaced
hit events across the checkpoint and hit-count comparisons.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_wave_joint_draw.py
~~~

Three low-priority local runs used 3.84 M4 CPU seconds and
4.07 elapsed seconds, peak RSS 80,183,296 bytes. No new
census, physical labels, GPU or cloud expenditure.
