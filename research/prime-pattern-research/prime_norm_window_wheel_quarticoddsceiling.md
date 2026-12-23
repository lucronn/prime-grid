# How much can changing the order or dependence save at TF61?

The [current schedule](prime_norm_window_wheel_quarticturn.md) charges 269,031.044254
years for a probability slightly above .50. Give a competing
policy free candidate generation, all screening results for
free, zero setup, no failures, free independent validation and
as many candidates as it wants. Charge only a full primary at
the lowest exponent and the confirmed T4 rate. Even this ideal
model needs 260,973.59 years if the conditional rate hypothesis
below holds. The following bounds test the sensitivity of that
conclusion to dependence.

## Scope of the hypotheses

At depths at most 61 use the favorable probability ceiling
\(p=61(1.781072425)/332192809\), rounding the nominal Euler
constant factor upward. Take \(\tau=332192807\cdot
.01169784824054/31557600\) years per primary. The bit count
comes from the first exponent 83,048,202. Both the speed and
the probability ceiling are explicit modeling choices. A
genuine enrichment signal could defeat the rate hypothesis.

If the conditional probability of the next success on every
unsuccessful history is at most p, the chance of no success
through n trials is at least \((1-p)^n\) by induction. Any
stopped policy can pad with zero-success attempts. The .50
threshold is 2,119,358 full opportunities. This version
allows arbitrary feedback subject to its conditional cap.

Alternatively fix the entire prospective all-miss list before
seeing primality labels. A policy using binary outcomes and
fixed side information has such a list once its randomness is
fixed. Require the following hypothesis conditional on that
side information and the random choices. Distinct entries have
individual success probabilities at most p and every set of at
most d distinct entries has independent indicators. A policy
learning additional informative nonbinary responses would need
a new analysis. Repeats cannot help discovery. The analysis
concerns a probability law on unresolved labels.

## Sharp finite union bound

For \(d\le n,\ np\le1\), put m equal to the largest odd
integer at most d. The largest possible probability of at
least one success is exactly
\[
 U_d(n,p)=\sum_{i=1}^m(-1)^{i+1}{n\choose i}p^i
       -{\bf1}_{d\ {\rm even}}{n-1\choose m}p^d .
\]
First raise each marginal \(p_i\) to p by independently
turning a zero into a one with probability
\((p-p_i)/(1-p_i)\). This preserves d-wise independence
and can only increase the union. Write X for the number of
positives. Its moments \(E{X\choose i}={n\choose i}p^i\)
are prescribed through d. For \(x>0\) the odd Bonferroni
polynomial is \(1+{x-1\choose m}\). At even d subtract
\((d/n){x\choose d}=(x/n){x-1\choose m}\). The resulting
polynomial still majorizes the hit indicator and is zero
at zero. Taking expectations gives the bound.

To attain it, put \(z=p^d\) at n when d is even, else set
\(z=0\). For \(0\le r\le m\) put mass
\[
 {n\choose r}\sum_{i=r}^m(-1)^{i-r}{n-r\choose i-r}(p^i-z)
\]
at r. These are nonnegative by the alternating-series test
since consecutive magnitudes have ratio at most
\(p(n-i)/(i+1-r)\le np\). Zero terms follow by continuity.
Binomial inversion gives all required moments including the
zeroth. At even d only the mass at n contributes to the last
moment. Choose a uniform subset of size X. Its joint success
probabilities through d equal the prescribed products, so
inclusion-exclusion gives d-wise independence. Every support
point is an equality case of the polynomial. This establishes
sharpness over abstract label laws. It does not assert that
the quartic family realizes these extremal laws.

## Results and gate for the next shortcut

| Required order d | Fewest trials permitting .50 | Primary years | Most saved vs reference |
|---:|---:|---:|---:|
| 1 or 2 | 1,528,794 | 188,252.70 | 30.0257% |
| 3 | 2,072,477 | 255,200.76 | 5.1408% |
| 4 | 2,072,478 | 255,200.88 | 5.1407% |
| 5 or 6 | 2,118,504 | 260,868.43 | 3.0341% |
| 7 or 8 | 2,119,350 | 260,972.61 | 2.9954% |
| 9 through 12 | 2,119,358 | 260,973.59 | 2.9950% |

Already at ninth order the integer threshold agrees with
independence. Monotonicity and feasibility of independence
extend the same threshold to every higher order. Allowing
arbitrary dependence while retaining only the conditional
marginal cap on the fixed list still cannot halve the price.
Half the budget pays for at most 1,092,396 ideal full tests.
Even without joint restrictions, the union is at most .357274.
A fixed list needs a mean marginal above 1.39948 times p,
or a history-wise ceiling above 1.94009 times p
in the adaptive model, to reach .50 there. These are gates
for investigating improvements, not estimates of enrichment.

The [integer check](prime_norm_window_wheel_quarticoddsceiling.mjs) builds the
attaining weights, verifies all moments, and brackets each
integer threshold with exact rational comparisons. Adding an
independent label preserves the hypotheses so the maximum is
nondecreasing. The control also covered 680 small parameter
sets through 16 labels and checked every polynomial value on
those supports. Run with Node or in a V8 isolate. The first
execution used the tool isolate, subsecond wall time with CPU
and peak memory unmetered. No new primality labels entered.
