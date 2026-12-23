# Transfer to new progression primes and a tighter cost forecast

## Frozen experiment, December 21, 2026

Use the original [shift-four candidates](gfn_shift_four.md)
\(N=(16D)^{2^{23}}+1\), \(D=xy\). After the original 40-bit
screen, keep the first 3,600,000 distinct products in ascending
order. Reproduce the [41–42-bit checks](gfn_progression.md)
and their first-hit hash before opening the holdout.
Freeze the resulting 3,427,946 candidates. No refitting or
substitutions. Use every progression prime in
\(2^{42}<q<2^{44}\), with \(q=1+2^{24}k\). Test entire
candidate products including every axis pair. Retain first
hits by D, verify all reported positives by direct modular
powers and check independent joins and a second implementation
on sampled positions. Retain the next band for future work.

* Primary metric is the fraction removed over the two bands
  together on the frozen list. Before seeing outcomes the
  depth-ratio forecast is \(1-42/44\). Compare also the
  local prediction \(1-\prod_q(1-1/(2k))\), computed from
  q alone. Reject transfer if the absolute error exceeds
  .10 percentage points for either prediction. Compare
  to the earlier 4.1692243795% minimum modeled mean for
  the 79–83 step only as a diagnostic.
* Check bands separately relative to their entering lists.
  Check the eight original ascending cutoffs after screening,
  plus the first 1,653,856 and 1,670,641 frozen survivors.
  Flag any cumulative discrepancy over .15 percentage
  points against either predictor. The samples overlap.
  These are fixed engineering tolerances for the forecasts.
  A calibration result cannot certify the prime labels or
  the conditional post-79 distribution.
* Use a single low-priority CPU thread for the census, record
  hashes, elapsed time, memory, distinct hit counts and
  representative evidence. This experiment needs no Colab.
  The earlier [screen prices](gfn_progression.md#matched-prices)
  include the new test interval.

## Holdout results

The [replay](gfn_progression_holdout.py) met both tolerances.
Of the frozen 3,427,946 products, **156,304** have a newly
confirmed factor, leaving **3,271,642** through 44 bits.

| Factor range | Prime q | Pair hits | Distinct removed | Observed % | Depth % | Local % |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 43 | 17,728 | 134,916 | 79,064 | 2.306454 | 2.325581 | 2.320279 |
| 44 | 35,141 | 134,142 | 77,240 | 2.306441 | 2.272727 | 2.295128 |
| Both | 52,869 | 269,058 | 156,304 | 4.559698 | 4.545455 | 4.562154 |

Cumulative errors are +.014244 and −.002455 percentage
points. The maximum absolute errors over all ten lists
are .019454 and .006603 points rounded upward. The
observed fraction exceeds the earlier post-79 diagnostic
by .390474 points. The two bands give one transfer check
on a previously unused set of primes. They were already
charged in the earlier price.

| Original prefix | Entering | New 43 | New 44 | Leaving |
| ---: | ---: | ---: | ---: | ---: |
| 500,000 | 476,057 | 11,002 | 10,729 | 454,326 |
| 1,000,000 | 952,272 | 21,984 | 21,482 | 908,806 |
| 1,500,000 | 1,428,424 | 33,005 | 32,180 | 1,363,239 |
| 2,000,000 | 1,904,399 | 43,818 | 43,020 | 1,817,561 |
| 2,500,000 | 2,380,634 | 54,812 | 53,639 | 2,272,183 |
| 3,000,000 | 2,856,688 | 65,860 | 64,458 | 2,726,370 |
| 3,500,000 | 3,332,687 | 76,832 | 75,201 | 3,180,654 |
| 3,600,000 | 3,427,946 | 79,064 | 77,240 | 3,271,642 |
| Frozen quota | 1,653,856 | 38,110 | 37,387 | 1,578,359 |
| Frozen quota | 1,670,641 | 38,489 | 37,770 | 1,594,382 |

For \(D=52{,}100{,}785{,}030\) the first divisor is
6,589,587,128,321. For \(D=52{,}114{,}948{,}744\) it is
9,948,150,890,497. Direct whole-base powers checked each
positive, and the two specimens were checked starting
with the first progression prime. The two full triple
folds are 23df0147f662fee3 and 93226bae3a63e9d3.
Independent trial division of both axes and a separate
progression sieve reproduced the prime counts, predictions
and all 76 raw matches at ranks 1, 2, 3, 257, 1,025,
8,193, 16,385 and 52,869 using individual inverse powers.
Their combined fold is 6aee34a3fdd79700.

| Array | SHA-256, ascending little endian |
| --- | --- |
| Frozen D, u64 | c3397e7b3f3ed92444fad476e0ef75727aa483e861d1cb2a787847d04f275af3 |
| Prime q, u64 | 81ee9e3cd498b1a0cbb2b0fec71ba8efa65d577f239d1ddf38ad51ef07aa5db0 |
| First new k per frozen D, u32, zero for absent | 2b292654fbabae71456f50e6987cdeae32511be28e2e856a8d1fcdce8230d886 |
| Surviving D through 43, u64 | dc9dd9881291a132a1057b566d299ca1aaeba44309b5f2ef93665d6082ab8d3b |
| Surviving D through 44, u64 | fb4682404a96cc46b95fa832a144faee867c0e3721f05a592ad22e69f6d33c35 |

M4 census 27.84 CPU / 28.20 wall seconds, peak RSS
307,888,128 bytes. Preliminary count and independent
checks together used .98 CPU seconds.

## Follow-up protocol before drawing new harmonic samples

Try a second-moment bound for the mean quadratic-sign
compatibility of **every** sufficiently large sublist.
The aim is to retain the original 79-bit prime-rate model,
condition it on the real 44-bit census, and improve the
[fixed-list projection](gfn_progression.md#matched-prices)
at identical odds, physical prices and proof requirements.

* Sample the 44–79 and 79–83 intervals separately, with
  the nested 79–82 sample in the latter. Use Python Random
  20261225011 and 20261225012 respectively with 1,048,576
  proposals per interval. Pre-exclude divisibility of q
  by odd primes through 17 via the 255255 residue classes.
  Use a common exact harmonic proposal weight, including
  the edge bins. Take 65,536 rows with replacement by
  PCG64 20261225013 from the original 3,600,000, shared
  across all three depths. Use adjacent pairs to estimate
  a Gram matrix bound. Verify signs by direct Jacobi
  checks and validate accepted prime positions.
* At 44–79 require the old .466 supply on all eight original
  prefixes after conditioning on the observed counts. Use
  a minimum sublist of 450,000 and betting coefficient .05.
  Check both directions of sign bias, upper and lower
  harmonic mass. For 79–82 and 79–83 use 1,600,000
  and .10, checking the lower compatibility and mass.
  Allow \(10^{-9}\) per sample inequality and \(10^{-10}\)
  per survivor cap. Require total new debit at most
  \(2\cdot10^{-8}\).
* Bound widths by survivor counts in suffixes and plain
  steps by counts in the lowest valuation groups. Test
  the original recovery law at the smaller of each original
  checkpoint and the hard new cap. Use the old paired
  retry rule at the cap plus 5,000 total retries. Keep
  the old intended quotas and prime model, terminal sides,
  independent audits and both timing multipliers. Require
  the old probability floor everywhere, and at least 300
  T4-years saved over the earlier fixed-list comparison
  at both densities and prices. A failure to meet these
  gates retains the previous result.

## A bound uniform over large sublists

The [sampler](gfn_progression_gram.py) uses the original
40-bit population of \(C=3600000\) distinct primitive D.
It estimates sign compatibility on whole subsets without
needing to identify which candidates survive to 79 bits.

### Exact distribution of the sample

Let \(P=255255\). There are \(R=92160\) residues of k
modulo P with \(1+2^{24}k\) coprime to P. For each interval
\([s,2s)\) with s a power of two let \(M_s=\lceil s/P\rceil\)
and \(A=\min_s\lfloor s/M_s\rfloor\). Choose the band, an
allowed residue r and the turn \(0\le j<M_s\) uniformly.
Use \(k=s+((r-s)\bmod P)+jP\). Discard excess positions,
keep with probability \(AM_s/k\), then require q prime.
Each eligible k has exactly one representation and proposal
probability \(A/(BRk)\) for B bands. FLINT checked primality
and GMP rechecked accepted positions. The two choices
\((B,A)\) are (35,209715) and (4,255254). The nested
82-bit sample uses the four-band weight. Given the retained
count m, the positions in each range are iid draws from
the normalized harmonic measure under the random-stream
assumption. Reordering the columns leaves the statistics
invariant.

Write \(H=\sum_q1/k\), \(Y_i(q)=1\) on a sign match
\((D_i/q)=(-1)^k\), and \(Y_i(q)=-1\) otherwise.
Let \(f_i\) be the true harmonic fraction matching row i.
Use the 65,536 sampled rows to estimate the population
means of \((-\bar Y_i)_+\) and, when needed,
\((\bar Y_i)_+\), where bars denote averages over the
sampled columns. Let B₋ and B₊ be upper confidence bounds
on those two population means. Use adjacent disjoint row
pairs to get an upper bound U for
\[
 C^{-2}\sum_{i,l}G_{il}^2,\qquad
 G_{il}=m^{-1}\sum_jY_i(q_j)Y_l(q_j).
\]
Conditional on the columns, the sampled rows are iid,
and the 32,768 disjoint pairs are iid. For these bounded
observations and the original acceptance count, use
the one-sided KL tail \(\exp(-nD(\hat p\|p))\) on the
appropriate side of the mean. The Bernoulli moment
bound follows by the chord of the exponential on [0,1].

| Range | m | Negative sum | Positive sum | Sum of squared inner products |
| --- | ---: | ---: | ---: | ---: |
| 44→79 | 79,360 | 7,431,998 | 7,449,500 | 2,549,947,988 |
| 79→82 | 54,043 | 6,154,982 | 6,042,558 | 1,764,689,080 |
| 79→83 | 71,719 | 7,064,441 | 6,957,103 | 2,352,463,704 |

Divide the signed-part sums by \(65536m\), and the last
column by \(32768m^2\). The rank hash as little-endian u32
is d2d59b401d9bcbfd68e04348472730bdc653a25ad0b3e340f7cac8724172ffd7.
The two accepted k streams as little-endian u64 in draw
order have hashes bd7ff8d34a10d3f71dd198acb802dd12c76ecc70c610c057041ea75c58a42bd9
and b84daf69f2f43d52628d015a81a35e13e2248a0916552226668c8ae581741194.

### One fixed worst subset

Take the r rows with largest true \((1/2-f_i)_+\), breaking
ties by rank. This deterministic choice precedes the sample,
even though it is computationally unknown. Set \(\rho=r/C\).
Within those r rows let I contain the rows with \(f_i<1/2\).
For \(Z(q)=-\sum_{i\in I}Y_i(q)/r\), the true mean is
twice the worst mean shortfall for all sublists of size
at least r. The denominator stays r even for an empty I.

By the row bounds and Cauchy–Schwarz on the Gram submatrix,
\[
 \bar Z\le B_-/\rho,\qquad
 \overline{Z^2}=r^{-2}\sum_{i,l\in I}G_{il}
 \le r^{-2}|I|C\sqrt U\le\sqrt U/\rho.
\]
With fixed \(0<a<1\) and \(|z|\le1\), bounding the terms
of degree two and higher in the power series gives
\(\log(1-az)\ge-az+(\log(1-a)+a)z^2\).
The product of \((1-aZ(q_j))/(1-aE Z)\) has expectation
one. Markov at \(\delta=10^{-9}\) therefore bounds the
worst average shortfall by
\[
 d_-=\frac{1-\exp\left(
 [-a B_-+(\log(1-a)+a)\sqrt U]/\rho+\log(\delta)/m
 \right)}{2a}.
\]
The simultaneous event comes from a union bound. In
particular the row statistics may use these same columns.
Reversing the signs gives \(d_+\) for the worst mean
excess at the early stage. This gives a lower bound of
\(1/2-d_-\) on the average of \(\min(f_i,1/2)\) and an
upper bound of \(1/2+d_+\) on average compatibility.

### Translating signs into removals

Assume the [prescribed-sign model](gfn_sign_prefix.md).
Each point has a fresh independent assignment of higher
lifts, with strike probability \(1/k\) on compatible
rows. The conditional removal probability for row i is
at least \(1-e^{-Hf_i}\). Use the chord up to one half
and continue it horizontally. With a KL lower bound on H,
the mean removal fraction is at least
\(2(1/2-d_-)(1-\exp(-H_{\min}/2))\).
For the opposite direction, at \(K=2^{20}\) the sum of
the logarithmic corrections to first order is at most
\(\sum_{k\ge K}1/(2k(k-1))=1/(2(K-1))\).
Jensen gives early mean survival at least
\(\exp(-H_{\max}(1/2+d_+)-1/(2(K-1)))\).

| Range | H lower | U upper | Shortfall upper | Mean removal lower |
| --- | ---: | ---: | ---: | ---: |
| 44→79 | 1.138675539403 | .000694327124 | .015723579043 | .420448720089 |
| 79→82 | .072443230446 | .000718145670 | .006909079241 | .035081902071 |
| 79→83 | .096503366007 | .000700805554 | .006072348551 | .046533981356 |

The early upper H is 1.189828052210, with mean excess
at most .015741424203. The resulting survival floor
.54137445234 on the observed 44-bit prefixes exceeds
the required .466 times each original size by 12,960
to 93,583 expected rows. The [original supply variance
bound](gfn_shift_four.md#supply-beyond-40-bits) applies
on the smaller fixed sets starting later in the progression.
This preserves the original 79-bit packing and discovery
calculation after conditioning on the observed holdout.

## Joint count, width and recovery budget

For a fixed group of t rows from 44 bits onward, use the
[Doob increments](gfn_progression.md#turning-the-mean-into-a-hard-budget)
for the number surviving through 79 bits. At each q,
\(p=1/k\) on compatible rows and \(u_i\) is the product
of later survival probabilities. If \(g_{il}\) is the gcd
of the two-row minors, the positive covariance contribution
is at most \(u_i u_l(g_{il}-1)/k^2\). The
[neighbor counts](gfn_shift_four.md#supply-beyond-40-bits)
give an upper bound on each row sum of \(g_{il}-1\).
The small degrees contribute 6,937 and the largest
common-support ceiling contributes \(373\cdot75=27975\).
Use \(2u_i u_l\le u_i^2+u_l^2\). Off-diagonal variance
at this step is at most \(34912/(k-1)\) times the diagonal
on the compatible active rows. For each row the diagonal
terms, extended to all compatible positions, telescope since
\[
 u_i^2p(1-p)\le (u_i^2-[u_i(1-p)]^2)/2.
\]
Hence total predictable variance is at most
\(t(1+34912/(K-1))/2<.517t\). Each positive increment
is bounded by \(c=t/K\). For mean upper M, variance
upper V and \(\lambda=\log(10^{10})\), the one-sided
Freedman cap is
\(\lfloor M+z+\sqrt{z^2+2V\lambda}\rfloor\),
\(z=c\lambda/3\). Overflow begins one above this cap.

For each of the first six cutoffs, apply this to the
known 44-bit suffix. The last small suffix uses the
whole remaining count. For \(a=0,\ldots,4\) apply the
same argument to all original 40-bit rows with
\(v_2(D)\le a\), giving even the intervening rejects a
hypothetical chance to survive 45–79. This dominates
the actual count. The respective upper bounds are

~~~text
Suffixes 1640989 1376902 1112772 848609 584123 319620 90988
Low v2    514188 1073594 1531651 1870334 2020295
~~~

Let these bounds be \(s_j,l_a\), and \(w_j\) the eight
[width savings](gfn_shift_four.md#supply-beyond-40-bits).
At any actual paid count T, guaranteed width savings and
extra blocks moved to the cheaper plain phase are at least
\[
 W(T)=Tw_8+\sum_{j<8}(w_j-w_{j+1})(T-s_j)_+,\qquad
 V(T)=3T+\sum_{a=0}^4(T-l_a)_+ .
\]
Both inequalities hold for the same paid list. The
full-width job price exceeds the largest one-job increase
of either discount even when added together, so evaluate
the discounted total at the cap. This also covers a short
list without requiring that padding preserve every group
constraint.

Apply the [later-screen cap](gfn_progression.md#turning-the-mean-into-a-hard-budget)
at the new 82- and 83-bit removal floors. Keep the same
original intended order, using hypothetical padding for
that count bound only. Every deleted job needs a direct
divisor witness. Before each [recovery checkpoint](gfn_prefix_recovery.md)
k there are at most \(\min(k,\mathrm{cap})\) paid originals.
Use that value for incident pressure and the old index k
for the cumulative probability of a first prime. The
incident law must hold conditional on the screening
outcomes and true flags. All 52 pressure checks preserve
the required ordering and the 81-interval limit. Failure
of any count bound incurs the separate debit. There are
7 early and 4 per late depth sampling inequalities, 6
suffix and 5 valuation tails and 4 paid caps. Their
combined allowance is \(1.65\cdot10^{-8}\), covered by
the charged \(2\cdot10^{-8}\). This calculation assumes
independent random draws and the lift, incident and
prime models. The probability debit covers those estimated
quantities within the models.

## Prices and verification

The [replay](gfn_progression_budget.py) keeps the prior
1,653,856 / 1,670,641 intended quotas and .500087571661
floor. It verifies the two archived T4 receipts at a
worst 66.4190712 ns per raw position. The screen rate,
cost of a mixed or plain step and original 79-bit prime
model are common to both estimates.

| Density | Bits | Paid cap | Retry cap | Adjusted score | Years at 1.25 | Years at 2.50 |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 82 | 1,597,470 | 3,182,158 | .500087865025666 | 112,031.495 | **112,789.050** |
| 1 | 83 | 1,578,778 | 3,145,012 | .500087972787721 | **111,493.228** | 113,009.078 |
| .99 | 82 | 1,613,674 | 3,214,359 | .500087946302640 | 113,155.479 | **113,913.034** |
| .99 | 83 | 1,594,791 | 3,176,834 | .500088078819038 | **112,603.963** | 114,119.814 |

At 83 bits nominal, 108,628.011 years pay for initial
jobs, 1,171.565 for retries, 119.126 fixed including
independent checks and audits, and 1,574.526 for screening.
The tighter removal bound lowers the previous cap by
7,906 tests worth 544.628 years. Joint width and valuation
bounds save 190.151 and the recalculated recovery allowance
saves 53.716. The improvement over 112,281.722 years is
**788.495 years, .702247%, 1.007072×**. Against the original
117,183.784 this gives **5,690.557 years, 4.856096%,
1.051039×**. At .99 density the corresponding incremental
and overall savings are 793.563 and 5,748.112 years.
With twice the premium-inclusive high-band charge, 82
bits saves 704.773 / 709.820 years incrementally, or
3.750292% / 3.750708% overall. The four improvement
gates pass. These are changes in projected aggregate work.
Actual throughput over a complete proof job, high-band
survivor counts and prime density remain uncertain.

### Reproduction

Use the [earlier offline environment](gfn_progression.md#reproduction-and-limits).
The first two commands regenerate and verify the frozen
statistics. The last reads both local T4 archives. Omitting
the receipts option gives a quick calculation from those
statistics and the stored timing.

~~~sh
python -B gfn_progression_holdout.py
python -B gfn_progression_gram.py
python -B gfn_progression_budget.py --receipts
~~~

An independent wheel implementation and direct Euler
powers agreed on the first 2,048 proposals per stream
and 147,456 sign entries. A separate 240-bit MPFR
logit inversion reproduced the numerical bounds.
Independent arithmetic reproduced both price schedules,
all group ceilings and the four probability scores.
The initial sampling run took 10.44 CPU / 10.63 wall
seconds. Reproducing the sample, checking the valuation
histogram and rerunning the prices took 10.11 CPU /
10.25 wall seconds. Offline checks of both receipts
with pricing used 13.73 CPU / 13.91 wall seconds.
The independent sign check used 1.04 CPU / 1.08 wall
seconds. Peak RSS among these checks was 309,788,672
bytes. No new accelerator allocation or full prime test.
