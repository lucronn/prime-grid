# Information needed to select a short list from the grid

Under the [archived marginal floors](gfn_discovery_oracle_cap.md#matched-score-limits),
an adaptive list of at most **2,220,000** of the 3,129,803
known 46-bit survivors needs more than **107,782 bits** of
information about subsequent screening to guarantee gross half
odds. At .99 density it needs more than **120,231 bits**.
This applies even if screening and all primary tests are free.
The [protocol](gfn_discovery_rational_supply.md#extension-protocol-for-arbitrary-compressed-lists)
arose from asking whether two quadratic formulas could cover
the eventual search. Their combined coefficients can carry at
most 1,932 bits. The general proof allows arbitrary lists.

## Which information counts

Fix the measured census, prescribed signs and archived sign and
count inequalities. Use the independent higher columns of the
[46-bit-to-final model](gfn_discovery_survival.md#a-worst-row-drawn-before-the-sample)
up to \(k<13\cdot 2^{56}\). Call this random screen Y.
Allow selection after all of Y is observed. Run any policy
with binary success feedback on its synthetic all-misses path.
Let W identify a set of at most T rows from the 46-bit census
covering every distinct test on that path. Its final surviving
count is \(S_W(Y)\). Hits on the real path must belong to the
covered slate. All choices inside the cover are free. The
decoder must specify the 46-bit cover itself, including any
dependence of its membership on Y.

An index of b bits and an independent random seed suffice to
describe at most b bits of mutual information between W and Y.
Indeed append the seed to the index, use its independence from
Y, then bound the conditional entropy of the index. Arbitrary
randomized selection is allowed in the converse. Throughout,
information is conditional on the fixed archived inputs. These
are bits about **screen survival**, not bits about the location
of a hidden prime. They give no lower bound on operations per bit.

Take the admissible law in which the unknown conditional prime
rates equal their stated floors by independent thinning. The
[joint oracle upper probability](gfn_discovery_oracle_cap.md#from-individual-survival-to-an-upper-success-probability)
uses \(v=\max(1540000,E[\text{distinct slate size}])\).
Its first open integers for gross half are 1,545,475 and
1,561,100. Thus \(E S_W>n\) with n respectively **1,545,474**
and **1,561,099** is necessary. This step uses the joint
count, width and sign events from that analysis. An independent
check bounded width at these two n by subtracting minimum
slopes 268,271 and 261,590 from the two archived upper widths
at 1,559,349 and 1,575,116, over the respective gaps. The
resulting gross limits were below .499999870 and .499999983.
The statements bound what can be guaranteed from the model.
New evidence of higher prime rates or additional information
from unsuccessful tests would change this comparison.

## Mean and variance comparison

For any fixed list w with at most T rows take \(430000\le
T\le3129803\). The [early removal chord](gfn_wave_valuation.md)
bounds mean survivors at 79 bits by \(.60061819T\), padding
a smaller list to T. The [three later mass bounds](gfn_discovery_history_spacing.md#inventory-bounds-for-the-physical-grid)
give
\[
 p=\exp[-(.09674630136322+.00760143881745+.00878699945115)/2],
 \qquad \mu_w=E S_w\le M=.60061819T p+24045(1-p).
\]
Indeed for any realized early survivors numbering m the later
conditional mean is at most \(mp+24045(1-p)\). This inequality
also holds when \(m<24045\).

For fixed w write \(K=2^{22},\ c=T/K,\ V(x)=.505(T-x^2/T)\).
The [pathwise variance argument](gfn_discovery_rational_supply.md#choosing-a-formula-after-the-screen)
gives a bound \(V(\mu_w)\) on the predictable variance, with
positive increments at most c. At \(\theta>0\) put
\(\phi=(e^{\theta c}-1-\theta c)/c^2\). The inequality
\(e^{\theta x}\le1+\theta x+\phi x^2\) for \(x\le c\)
follows by integrating the second derivative. Conditional
expectation and iteration of the exponential supermartingale
give
\[
 \log E e^{\theta S_w}\le\theta\mu_w+\phi V(\mu_w)
                             \le\theta M+\phi V(M)
\]
when \(1.01\phi M/T\le\theta\), checked at every positive
tilt used. To invert the resulting Bennett bound use
\(\theta=\log(1+c(n-M)/V(M))/c\) for \(n>M\).

For either proof let \(L(\theta)\) bound the fixed-list log
moment for all w. Under the product of the two marginal laws
\(P_W\otimes P_Y\) this also bounds the log moment of
\(\theta S_W(Y)\). Changing to the true joint law costs its
relative entropy in nats. Explicitly, with r the joint density
relative to that product, apply Jensen to the joint expectation
of \(e^{\theta S_W}/r\). Therefore
\[
 I(W;Y)\ \text{in bits}\ \ge
 \frac{\theta E S_W-L(\theta)}{\log 2}
 \ge \frac{\theta n-L(\theta)}{\log 2}.
\]
The first pilot used the weaker \(\phi=\theta^2/[2(1-\theta c/3)]\)
and \(\theta=(n-M)/(V(M)+c(n-M)/3)\). It gave 71,946.65 /
79,805.99 bits. Optimizing that same rational bound raised
the figures to 72,015.78 / 79,890.78 bits.

## A product over live rows

Let \(b=e^\theta-1\), \(\alpha=1-e^{-\theta}\). Track the
product over currently live rows of \(1+b u_i\), where \(u_i\)
is the remaining survival probability including the next column.
Its terminal value is \(e^{\theta S_w}\). At the start, by
padding with zero probabilities and concavity of the logarithm,
the product is at most \((1+b M/T)^T\).

At a prime \(q=1+2^{24}k\), let \(v_i\) be the survival
probability from the columns strictly after this one.
Incompatible rows do not change their factors. For compatible
rows \(u_i=(1-1/k)v_i\). Write \(I_i\) for the strike indicator
and \(\eta_i=bv_i/(1+bv_i)\le\alpha\). The conditional expected
product after the column, divided by the present product, is
\[
      \frac{E\prod(1-\eta_i I_i)}{\prod(1-\eta_i/k)} .
\]
For weighted Bonferroni, mark each strike independently with
probability \(\eta_i\). Bound the numerator above through pairs
and the independent denominator below through triples. Single
terms cancel. For two distinct compatible rows the joint
strike probability is at most \(g_{ij}/k^2\), where \(g_{ij}\)
is the gcd of the two-row minors. Over any active subset
\(\sum_{j\ne i}(g_{ij}-1)\le34912\) by the
[physical neighbor count](gfn_progression_holdout.md#joint-count-width-and-recovery-budget).
The independent triple sum is at most \((\alpha T/k)^3/6\).
The denominator is at least \(1-\alpha T/K>0\). Thus the
log of the conditional ratio is at most
\[
 \frac{\alpha^2 T\cdot34912/(2k^2)+(\alpha T/k)^3/6}
      {1-\alpha T/K}.
\]
This derivation uses only pair information from the actual
column, allowing arbitrary higher dependence within that column.

To sum these bounds, exclude the one forbidden residue of k
at each of the twelve odd primes through 41. Write
\(r=\prod_\ell(1-1/\ell)\). An interval \([K,x]\) has at
most \(r(x-K)+2^{12}\) allowed integers by inclusion-exclusion
and the unit rounding error per divisor. Integration gives
\[
 H_j=\frac{r}{(j-1)K^{j-1}}+\frac{2^{12}}{K^j}
      \ge\sum_{k\ge K,\ 1+2^{24}k\ {\rm prime}} k^{-j}.
\]
Iterate the conditional inequalities, with no need to generate
these primes. The fixed-list log moment is at most
\[
 L(\theta)=T\log(1+bM/T)
       +\frac{\alpha^2 T\cdot34912 H_2/2+(\alpha T)^3H_3/6}
              {1-\alpha T/K}.
\]
For \(M<n<T\) choose
\(\theta=\log[n(T-M)/((T-n)M)]\). This optimizes the first
term against \(\theta n\) before the correction. Use zero
when \(n\le M\). No optimality of the corrected bound is needed.

## Numerical consequences

The [160-bit checks](gfn_discovery_rational_information.py)
give these necessary conditions. The two columns at right
are the first integer capacities left open by each inequality.
Each last failing capacity covers every smaller one by padding.
The open endpoint provides no construction.

| Method | Density | Bits at 2,220,000 | T at zero bits | T at 1,932 bits |
| --- | ---: | ---: | ---: | ---: |
| Bennett | 1 | 72,081.8350 | 2,720,561 | 2,633,532 |
| Bennett | .99 | 79,971.6174 | 2,748,090 | 2,660,612 |
| Product | 1 | 107,782.7486 | 2,720,561 | 2,646,657 |
| Product | .99 | 120,231.1719 | 2,748,090 | 2,673,804 |

At the neighboring product capacities the bit requirements
were 1,932.011476 / 1,931.958489 and 1,932.008314 /
1,931.955605. An independent decimal implementation reproduced
both pairs, the zero-bit crossings and both 2,220,000-row
results. In particular an arbitrary early filter using just
the 46-bit census and fixed signs must retain at least
2,720,561 rows nominally to guarantee half odds on this model.
That leaves at most 409,242 of the 3,129,803 rows available
for early removal, even with optimal free later selection.

For [two quadratic maps](gfn_discovery_rational_supply.md#deterministic-supply-on-the-strip)
use \(T=2220000\), since a union is at most as large as the
sum. With six coefficients per map the cover carries at most
\(12\cdot161=1932\) bits. Setting n to 1,299,748 and 1,299,749
gives 1,931.900671 and 1,932.001349 bits. The second trial
therefore forces \(E S_W<1299749\). Apply concavity of
\(1-(1-a)^s\) to the [same marginal ceiling and replacement
error](gfn_discovery_rational_supply.md#choosing-a-formula-after-the-screen).
The gross chance is below **46.192707% / 45.858195%**. This
calculation uses no simultaneous-tail allowance. The information
inequality already handles the choice of maps.

## Controls and reproduction

The exact two-column example has four rows, with two coincident
strikes at the first prime and different directions at the
second. All 90 local weighted ratios passed, including 12
violations of directly substituting the independent product.
Across 225 histories the first best pair gave 368 survivors
in total, versus 240 for a fixed pair. Its entropy was
1.41756196808 nats. Direct evaluation confirmed the positive
variational lower bound using the product of the two marginals.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_discovery_rational_information.py
~~~

Both M4 parent runs together used .20 CPU / .21 elapsed
seconds, peak 45,203,456 bytes. The independent variance,
oracle and product checks used .15 CPU / .23 elapsed seconds,
peak 18,186,240 bytes. All offline on low-priority single
threads, with no target powers, accelerator or prime labels.

The [50% price](gfn_discovery_survival.md#joint-support-and-revised-50-price)
stays at 112,524.691365 / 113,642.000729 T4-years with
screening, transfers, primary tests, retries, recovery,
proof, independent replay and audit. Savings 0%, 1×. A
remaining question is whether spending the allowed omissions
on complete grid rows or columns saves actual shared-screen
work while retaining the booked delivery score. A fraction
of products skipped need not save that fraction of key work.

## Native key protocol before inverting the cost

Test omissions from the **already priced** 46-bit-to-final
screen. The [earlier rectangle bound](gfn_discovery_star_rectangles.md#rectangle-occupancy)
priced deeper extensions. Use its 40-bit incidence statistics,
including all repeated presentations, with its curved degree
term. Avoid the 45.64 CPU-second 46-bit reconstruction. Require
one pair of native keys at each charged layer for every tested
row. Even allow different presentations at different layers.
The smallest layer on an all-miss path then specifies a cover.
Compare a fixed choice made before seeing the higher columns
with a choice made after seeing everything. For k keys pad to
k and charge the logarithm of the binomial coefficient
\(\binom{4800}k\) in the adaptive case. Invert the physical
bound and the product information bound at both densities.
Predict at least 3,500 required keys. Seek an opportunity
ceiling below .4% of the campaign with a hypothetical linear
price on the entire 1,955.374023634318-year screening charge.
Check adjacent integers independently. The test measures the
effect of key omissions alone with all other costs fixed.

## Limits on omitting keys at the existing depths

For a total of k keys from the two labeled axes let \(z=k/2\).
Put \(N=2400,\ d=3875219/N^2,\ R=106.421,\ \Lambda=\sqrt{937710}/3\).
The [observed incidence matrix](gfn_discovery_star_rectangles.md#rectangle-occupancy)
bounds the number of distinct 46-bit survivors covered by
the key set by the integer part of
\[
 d z^2+2 R z\sqrt{(z/N)(1-z/N)}+\Lambda z(1-z/N).
\]
Cap this by 3,129,803. The incidence estimate counts all 40-bit
presentations including duplicate products, so every 46-bit cover
fits. If every tested row requires a pair of keys at each layer,
take the layer using the fewest keys on the synthetic all-misses
path. The supported products of that layer alone cover the slate.
They are decoded from the identities of the keys, regardless of
which layer was cheapest. Presentations can vary by layer.

At a hard bound k on that minimum, pad the chosen set to k
before decoding. A fixed set chosen independently of Y needs
zero information. A set chosen after observing Y conveys at most
\(\log_2\binom{4800}k\) bits. Each failing k covers every smaller
budget by padding, even when the analytic capacity is nonmonotone.

| Choice | Density | First open k | T before / at k | Excess bits before / at k |
| --- | ---: | ---: | ---: | ---: |
| Fixed | 1 | 3,800 | 2,719,575 / 2,720,742 | .33470 / 0 |
| Fixed | .99 | 3,824 | 2,747,624 / 2,748,795 | .07383 / 0 |
| Adaptive | 1 | 3,713 | 2,618,737 / 2,619,889 | 5.34918 / −77.81610 |
| Adaptive | .99 | 3,736 | 2,645,265 / 2,646,420 | 81.27442 / −2.03204 |

Price the [whole screen](gfn_discovery_stop.md#a-lower-limit-for-the-same-guarantees)
at 1,955.374023634318 T4-years, even making setup and early
costs proportional to the number of keys. At any nonnegative
layer weights totaling this amount for the full grid, a pathwise
price cap bounds the minimum key count by the corresponding
weighted average. If a procedure guarantees gross half odds,
its hard screen budget therefore needs at least the displayed
fraction \(k/4800\) of the full linear tariff. Hold the remaining
campaign costs fixed. In particular, these are bounds on the
savings from **key omissions alone**.

| Choice | Density | T4-years at most | Percent at most | Speedup at most |
| --- | ---: | ---: | ---: | ---: |
| Fixed | 1 | 407.369589 | .362027% | 1.003634× |
| Fixed | .99 | 397.592719 | .349865% | 1.003511× |
| Adaptive | 1 | 442.810743 | .393524% | 1.003951× |
| Adaptive | .99 | 433.441242 | .381410% | 1.003829× |

These caps require a common complete pair for each tested row
at every priced layer. A test using only some layers or a way
to reconstruct missing keys from other operations would need a
new price argument. This calculation concerns a hard budget,
not mean expenditure on paths ending early. A fresh 62-digit
decimal calculation reproduced all adjacent capacities and
the close stress edge. The extended run used .09 M4 CPU /
.10 elapsed seconds, peak 45,219,840 bytes. Independent check
.04 CPU / .05 elapsed seconds, peak 17,891,328 bytes.

### Follow-up on unequal axis sizes

The last adaptive stress margin is only 2.03205 bits short
of exclusion. Test the weighted sum over all ways of splitting
k keys between axes with a common tilt at the balanced bound.
Use the exact rectangular degree and centered-vector terms.
Check the adjacent case if this change excludes k=3,736.

For \(x+y=k\) put \(a=\sqrt{x(N-x)},\ b=\sqrt{y(N-y)}\).
Before the two symmetrizations in the matrix argument, the
integer capacity \(T_x\) is at most the lesser of the previous
T and the floor of
\[
 dxy+R(ya+xb)/N+\Lambda ab/N.
\]
Use the common tilt from T. With \(L_t\) denoting the log
moment bound at capacity t, compute
\[
 -\log_2\left(\sum_x\binom Nx\binom N{k-x}
                  \exp(L_{T_x}(\theta)-\theta n)\right).
\]
A positive result excludes the budget. Indeed
\(e^{\theta E S_W}\le E e^{\theta S_W}\le
\sum_w E e^{\theta S_w}\) over all labeled sets of k keys,
irrespective of how one is selected. Use the first 72 values
starting at \(\lceil k/2\rceil\), include their reflections
once each, and charge every remaining set at T. The residual
count is the exact binomial total minus the included counts.

At 3,713 nominal the result was −75.545125 bits. At .99
density **3,736 is excluded** by +.20714464745570 bits
and 3,737 gives −82.175300 bits. This reduces the adaptive
stress allowance to at most **433.033873 T4-years, .381051%,
1.003826×**. The nominal ceiling stays at .393524%. The
independent decimal sum and prices agree. The complete final
run took .12 CPU / .13 elapsed seconds, peak 45,072,384 bytes.
The two additional independent runs took .14 CPU / .16 elapsed
seconds and peaked at 18,317,312 bytes. Actual changes to the
campaign remain zero. The cap leaves open a separate question
about columns where a known incompatible sign already rules
out a strike and no physical pair for that row is needed.

### Using the degree spreads and norm together

The prime-researcher identified a further restriction. Put
\(e=\mathbf1/\sqrt N\), \(B=A-(2/3)\mathbf1\mathbf1^T\),
where A is the measured 40-bit presentation matrix. Let r and s
be the unit centered incidence vectors of the selected axes.
They are each orthogonal to e. Consequently
\[
 Q=[e,r]^T B[e,s]=\begin{pmatrix}h&v\\u&t\end{pmatrix},
 \quad h=3875219/N-1600,\quad |u|,|v|\le R,\quad
 \|Q\|_2\le\|B\|_2\le\Lambda .
\]
The degree deviations give the bounds on u and v. The positive
semidefinite matrix \(\Lambda I-(Q+Q^T)/2\) now forces
\[
 t\le\Lambda-\frac{(u+v)^2}{4(\Lambda-h)}.
\]
In the exact count \(dxy+(ya u+xb v+ab t)/N\), the coefficients
of u and v divided by that of t are
\(\sqrt{y/(N-y)}\) and \(\sqrt{x/(N-x)}\).
For \(k\ge3700\) both axis sizes are at least 1,300. The
two ratios exceed \(R/(\Lambda-h)<.3454\). Thus even after
subtracting the square the upper count increases in both u
and v throughout the allowed box. Set both to R. If either
axis is full its centered vector drops out and the same
conclusion follows from the remaining degree bound alone.

Replace \(\Lambda=322.784758\ldots\) in both occupancy formulas
by \(\Lambda-R^2/(\Lambda-h)=286.027032\ldots\). Retain the
original d and R. The stronger results, rounded up for cost,
are as follows.

| Choice | Density | First open keys | T before / at k, balanced envelope | T4-years at most | Percent at most | Speedup at most |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Fixed | 1 | 3,813 | 2,720,335 / 2,721,515 | 402.073784 | .357321% | 1.003587× |
| Fixed | .99 | 3,836 | 2,747,516 / 2,748,700 | 392.704284 | .345563% | 1.003468× |
| Adaptive | 1 | 3,726 | 2,618,387 / 2,619,551 | 437.514938 | .388817% | 1.003904× |
| Adaptive | .99 | 3,750 | 2,646,372 / 2,647,540 | 427.738068 | .376391% | 1.003779× |

The balanced adaptive excesses at the adjacent k were
+54.513036 / −29.823350 and +25.182252 / −58.066316 bits.
The 72-split correction leaves both openings. A separate
decimal enumeration of all 4,083 splits at the eight endpoints
gave adaptive margins +56.744658 / −27.585228 and +27.448131 /
−55.850062. At 3,835 and 3,749 the exact split maxima are one
smaller than the balanced envelope. All other maxima agree.
The synthetic all-miss path can be used for a hard price even
on a requirement holding almost surely. The conditional miss
probability on the full pool is at least
\((1-a_*)^{3129803}-256/(2^{55}-1)>0\) under the exact-floor
law with \(a_*\) the largest marginal ceiling used above.

This final replay took .14 M4 CPU / .14 elapsed seconds, peak
44,826,624 bytes. The two extra independent runs took .51 CPU /
.54 elapsed seconds and peaked at 18,972,672 bytes. The
[archived screening tariff](gfn_discovery_stop.md#a-lower-limit-for-the-same-guarantees)
and linear key scaling are projection assumptions. No campaign
price is reduced by these upper limits.
