# Joint width and valuation credit in two mixed-step schedules

## Protocol · December 21, 2026

The [two strongest screens](gfn_shift_four.md) differ in
their powers of two. At recent phase peaks both comparisons
used the full strip for every initial job. Restore the
guaranteed width discount in both lists. Require the
original selection, delivery, retries and proof budgets
to remain valid. Account for a shorter list and a higher
valuation in the **same** inequality. Test the bound
including ties and deficits on all subsets of small lists.
Find a counterexample to adding the earlier width and
valuation savings separately, or show why it works.
Independently confirm prices and compare at both densities.

Hold the mixed price at 6.2248931 ms, charge every retry
at the more expensive phase price, and vary the signed
gap between mixed and plain prices. Use the same draw,
export and external charges as in the recent peak model.
Locate the positive break-even gap, with and without
width and with fixed or common per-key overhead. Include
the observed peak pair and adverse ratio pair. Use the
[archived block order](gfn_recode.md) to compare the
threshold with the sequence of within-trial differences,
giving each order equal weight. Require all four trial
averages to favor the same family before recommending
one on timing evidence alone. These checks are
sensitivities under the published supply and hazard model.

## One bound for both savings

Use the earlier [width budget](gfn_symmetric_budget.md).
Let n be the quota and t the number selected. Write
\(j=n-t\). In the virtual shift-one schedule the budget
is \(nP_0-D_0\), with maximum job price
\(P_0=1847545.34445937\) seconds. For any successful
packing with actual aggregate width saving W we have
\[
 jP_0+m_0W\ge D_0,\qquad m_0=.005390360982187437.
\]
Every slice gap is a lower bound on the saving. The
original fill calculation already accounts for any
trimming. No quota, input or incident law changes here.

Let m and p be the revised mixed and plain prices in
seconds, \(g=m-p\), and P the full shift-one job price
including the updated refresh and export charges. For
shift four write \(V=\sum_{\rm selected}(3+v_2(D))\).
The [first 3.6 million inventory](gfn_shift_four.md)
contains exactly 879,313 zero-valuations. The sum of
all positive excesses above valuation two is 1,518,301.
Hence every t-subset satisfies
\[
 4t-879313\le V\le 5t+1518301.
\]
Both bounds are tight at each quota. For \(g\ge0\)
put \(c=4,\ V_*=4n-879313\). For negative g put
\(c=5,\ V_*=5n+1518301\). For shift one take both
c and \(V_*\) to be zero. Then \(gV\ge g(V_*-cj)\)
and the total discount against nP satisfies
\[
 jP+mW+LgV\ \ge\
 Lg V_*+D_0\min\left\{\frac{P-cLg}{P_0},\frac m{m_0}\right\}.
\]
Both ratios are positive over the tested prices.
The shift correction applies to primary steps only.
Every retry is charged the larger phase rate with the
existing 5% premium. The full proof and dispute allowance
is retained.

Adding the two savings separately can overstate the
discount because a missing job saves a different number
of plain steps. For one slot with three such units,
\(P_0=12,P=16,m_0=1,m=2,Lg=1\), take an empty
selection with \(D_0=12\). The separate formula gives
\(3+12\min(16/12,2)=19\) though the entire job costs
only 16. The joint formula with c equal to three gives
16. The [driver](gfn_phase_transfer.py) tested all
subsets up to each quota on two five-entry lists at
three signs and two tariffs. The joint bound passed
1,332 tests. The separate formula failed 74.

## Revised bills at 50% conditional discovery

Use the [greedy screen](gfn_shift_four.md) on each
family with the complete common overhead. The earlier
virtual discounts \(D_0\), in seconds, are 4,168,940,006.69
and 4,115,211,552.51 for shifts one and four at nominal
density. At 99% density they are 4,172,822,558.06 and
4,125,940,339.96. The shift-four quota is larger by 40
and 95 jobs. Repricing still pays for its higher quota.

| T4-years | One, nominal | Four, nominal | One, 99% | Four, 99% |
| --- | ---: | ---: | ---: | ---: |
| Peaks, full width | 114,643.44 | 114,548.19 | 115,781.89 | 115,688.99 |
| Peaks, joint credit | 114,491.53 | **114,398.42** | 115,629.85 | **115,538.84** |
| Adverse, full width | 116,197.54 | 115,964.04 | 117,351.71 | 117,119.00 |
| Adverse, joint credit | 116,043.53 | **115,812.41** | 117,197.56 | **116,966.98** |

At peaks the matched difference between the tighter
budgets is 93.11 / 91.01 years (.0813% / .0787%,
1.00081× / 1.00079×). At adverse prices the difference
is 231.11 / 230.58 years (.1992% / .1967%, 1.00200× /
1.00197×). The revised prices narrow the original cost
upper bounds. They contain no new physical speed
measurement. A raw comparison to an old full-width
ceiling would give only one side the tighter guarantee.
The earlier [old-grid credit estimate](gfn_disjoint_grid.md)
of 278 years concerned a fully occupied quota with
separate 99% model coverage.

## When the preferred grid changes

Fix \(m=6224.8931\) microseconds and write x for the
gap \(m-p\) in microseconds. On \(0\le x\le200\)
the full-job transfer ratio at zero is 1.150249,
below the mixed ratio 1.154819. It can only decrease
as x rises. The more expensive retry phase stays mixed.
Thus each cost difference is affine. The gap in modeled
T4-years, shift four minus shift one, is
\(25.67657606-1.52241701x\) nominally and
\(29.17111182-1.54027156x\) at 99% density.
[Common linear overhead](gfn_matched_overhead.md)
adds \(2\cdot1832.89517960/6626=.55324334\) years
to shift four relative to shift one.

| Break-even x in microseconds | Nominal | 99% |
| --- | ---: | ---: |
| Full widths, fixed | 15.5552 | 17.8021 |
| Full widths, scaled | 15.9180 | 18.1608 |
| Joint credit, fixed | **16.8657** | **18.9389** |
| Joint credit, scaled | 17.2291 | 19.2981 |

An independent decimal calculation reproduced all eight
crossovers and both matched peak comparisons. Each
price on the two sides of every computed crossing was
rechecked within .0001 microseconds. The positive
78.0258-microsecond difference of the separately observed
phase peaks lies above each crossing.

In the [order control](gfn_recode.md) each trial spends
equal numbers of blocks with the mixed phase first and
second. Average the within-block time-per-step differences,
giving both orders equal weight. These averages can
cancel a common additive price for running second.
In the older two-block tests the low input reverses
engine order while retaining phase order. At the same
fixed mixed anchor, vary only the observed gap.

| Matched trial | Gap in μs | Four minus one, nominal years | At 99% |
| --- | ---: | ---: | ---: |
| Columns high | 6.7953 | 15.33 | 18.70 |
| Scalar high | −21.4251 | 81.36 | 85.33 |
| Earlier high | −25.2910 | 91.40 | 95.46 |
| Earlier low | 45.1220 | −43.02 | −40.33 |

The stability gate fails. The observed phase means
favor shift one in three of four trials, whereas
separate peak prices favor shift four. The trials
exercise older inputs on different devices with fixed
word order within each trial. Their averages cannot
identify the sustained price difference on the new
radices. Both conditional budgets remain relevant.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_phase_transfer.py
~~~

The offline run took .86 CPU / .91 wall seconds on
one low-priority M4 thread, peak RSS 75,694,080 bytes.
Independent checks used .06 CPU seconds. No accelerator
or search work. The next mathematical test should
target the number of full trials or squarings, since
timing-sensitive schedule changes leave almost the
entire search cost in place.
