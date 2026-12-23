# Separating the sign deficit from sampling noise

## Retrospective protocol before the schedule replay · December 21, 2026

On the [same signed sample](gfn_wave_sum.md#sharper-costs-from-the-same-observations)
the empirical row sum squares are only 1.0047 times the
value under unbiased independent signs. No sign law within
a column is known. Test whether a lower bound on the
energy outside **two** unknown directions can force a
positive discrepancy between the observed positive part
and the linear statistic used in the likelihood proof.
A prime-researcher proposed the projection, a matching
entropy inequality and a Gaussian calculation. The scalar
pilot predicts about 75 fewer jobs or five T4-years at
the same score, using every previous sign witness.

* Work with the archived 71,719 columns, 65,536 sampled
  rows and 32,768 disjoint pairs. Retain the exact signed
  vector hashes. Test the matching bound on small weighted
  graphs against direct enumeration. Use the empirical
  second-moment trace to bound its population counterpart
  by .000951. Charge two tails of \(10^{-9}\). Check the
  Fourier lower-tail argument using Gaussian tilting at
  \(s=160\) with thresholds 3, 4, 5, 6, 8, 10, 12, 15, 18,
  21. Require projected energy above .727 per column
  outside a third tail of \(10^{-9}\). Include a rank-one
  failure of the same conclusion without the trace test.
* Apply a fourth family of row products to the discrepancy.
  Allow 200 positive integer stakes through 200 at
  \(10^{-11}\) each. Use 25 and require a true discrepancy
  of at least .000217. Use the sampled maximum only in
  the observed log. Restrict the unknown deficit to .002
  by a previously protected likelihood. Verify the new
  padding slope, including at short prefixes.
* Use the exact achieved [summed scores](gfn_wave_sum.md#projected-cost-at-matched-discovery-and-proof-probability)
  as the four targets. Take the maximum with every earlier
  exposure bound. Add another \(10^{-8}\) and a T4-day at
  either depth. Keep all 17 offsets, 13 delivery points,
  the lower neighbor and both price calculations. Require
  at least four additional T4-years saved at both depths
  and both densities. Check wider cost sensitivities.
  Use single-threaded M4 arithmetic and stored moments.
  Target under ten CPU seconds. No GPU, cloud, new sample
  or discovery labels.

## The loss hidden in the positive part

Use \(m=71719\) independent harmonic columns conditional on
the Gram count, and \(n=65536\) independent uniform row draws
with replacement. Within a column allow arbitrary dependence.
These are the [original sampling assumptions](gfn_progression_holdout.md#exact-distribution-of-the-sample).
For a row i, let \(R_{ij}\) be +1 for a mismatch and −1
otherwise. Put \(w_i=1_{\{E R_{ij}>0\}},\ v_i=2w_i-1\)
and \(y_i=\sum_j R_{ij}\). Each w is fixed by the population
law before sampling columns. Let a bar over a row quantity
denote the mean on **sampled** rows. For \(E_i\) over all
3,600,000 products, define
\[
 e_i=\frac{(y_i)_+-w_i y_i}{2m}
     =\frac{|y_i|-v_i y_i}{4m},\qquad g=E_i e_i.
\]
On any fixed column realization this is the difference
\(D-\bar X\) in the [sign likelihood](gfn_joint_exposure.md#a-conditional-product-for-the-signs),
which used only \(g\ge0\). Proving \(g\ge g_0\) adds
\(m\lambda g_0\) to **each** lower log bound, so replace
\(S(A)\) by \(S(A+g_0)\) in the [summed witness](gfn_wave_sum.md#one-support-plane-for-all-count-choices).
The statistic itself is unchanged.

Given the sampled rows, use Euclidean column vectors
\(R_j=(R_{ij})_i/\sqrt n\) of norm one. Write
\(\mu=E R_j,\ C=E R_jR_j^\top,\ F=\operatorname{tr}(C^2)\),
and let P project orthogonally off the span of \(\mu\)
and \(v/\sqrt n\). Both vectors are fixed given the rows.
Put \(Z_j=PR_j,\ \Sigma=PCP,\ Y=\sum_j R_j\).
Then \(E Z_j=0\), and if \(\|PY\|^2>bm\),
\[
 \bar e\ge
 \frac{\overline{|y|}-\sqrt{\overline{y^2}-bm}}{4m}.       \tag{1}
\]
Indeed \(\langle v/\sqrt n,Y\rangle\le\|(I-P)Y\|\).
A rank-one column law concentrated on a fixed sign vector
has \(F=1\) and \(PY=0\) identically. A dispersion test
is essential.

## From a single random matching to a trace bound

Given the columns and the unordered sampled rows, treat
duplicate draws as separate labeled occurrences. Their
adjacent pairing is a uniform perfect matching on \(n=2r\)
vertices. For two occurrences define
\(h_{il}=(m^{-1}\sum_j R_{ij}R_{lj})^2\in[0,1]\).
Let X sum this weight over the matching. With
\(\widehat C=m^{-1}\sum_j R_jR_j^\top\), direct expansion
gives
\[
 \widehat F=\operatorname{tr}(\widehat C^2)
 =\frac1n+\frac{n-1}{n}\frac{E_{\rm match}X}{r}.
\]
The diagonal includes every occurrence itself. Equal
products at different indices also contribute off diagonal.

For \(a_{il}=\exp(-t h_{il})\) write Z for the sum of
products of a over all perfect matchings. Give a matching
probability proportional to its product. Then \(\log Z\)
is its entropy plus its expected log weight. Reveal the
edges sequentially. With \(2k\) vertices left, pick a
uniform remaining vertex i and disclose its mate. Given
the history the vertex choice gives no information about
the hidden matching. The mate is a function of that choice
and the matching. By the chain rule the mate entropies
sum in expectation to the matching entropy. At each step
the mate's conditional entropy plus expected log edge
weight is at most the log of the remaining weighted degree
of i, by the finite log-sum inequality.

Given the matching, the remaining k edges form a uniform
subset, and the chosen vertex is uniform overall. Given
the matching and that vertex, its own mate remains and
each other vertex remains with probability
\(c_k=(2k-2)/(n-2)\). Since all weights are at most one,
the mean remaining degree is at most
\(1+c_k(\bar d-1)\), where \(\bar d\) is the average
full off-diagonal weighted degree. Jensen now gives
\[
 Z\le\prod_{k=1}^{r}[1+c_k(\bar d-1)] .
\]
For unit weights this equals the number of matchings.
By the exponential chord,
\(\bar d\le(n-1)[1-(1-e^{-t})E_{\rm match}X/r]\).
Divide by the number of matchings and use
\(\log(1-z)\le-z\) to obtain
\[
 E_{\rm match}e^{-tX}
 \le\exp[-\kappa(1-e^{-t})E_{\rm match}X],\qquad
 \kappa=\frac{n-1}{n-2}
 \left(1-\frac1r\sum_{k=1}^r\frac1{2k-1}\right)>.9997 .
\]
The sum is at most \(1+\log(n-1)/2\) by integration.
The [exact checker](gfn_wave_noise.py) enumerated all
15,625 quarter-grid graphs on four vertices and all
32,768 binary graphs on six, including 35 equalities.
The polynomial bound extends to zero weights by continuity.

Apply Markov at \(t=4,\alpha=10^{-9}\). At the recorded
\(X=2352463704/m^2\) we have
\[
 E_{\rm match} X\le
 \frac{4X+\log(1/\alpha)}{.9997(1-e^{-4})},
 \qquad \widehat F<.000716553
\]
outside that tail. A preliminary weaker argument at t=2
forced a size-biased edge by switching two partners.
If \(X^s\) is the size-biased variable, this gives
\(X^s\le X+2\) and
\(-(\log E e^{-tX})'\ge e^{-2t}E X\).
That estimate gave \(\widehat F<.001361\). Include
both matching choices in the new debit.

For the next step condition only on the sampled rows
and the count. The iid scalars \(R_j^\top C R_j/\sqrt F\)
are in [0,1] since \(\|C\|_{\rm op}\le\sqrt F\).
Their true mean is \(\sqrt F\), and their observed mean
is at most \(\sqrt{\widehat F}\) by matrix Cauchy–Schwarz.
Use a one-sided bounded-variable KL tail. At
\(x=\sqrt{.000716553},\ p=\sqrt{.000951}\) the value
\(mD_{\rm KL}(x\Vert p)>20.77999>\log(10^9)\).
Thus the event \(F>.000951,\ \widehat F\le.000716553\)
costs at most \(10^{-9}\). This step retains the original
column law, without conditioning on a favorable trace
observation. Write \(F_0=.000951\).

## A lower tail for the projected noise

Condition again just on the rows and m. For every such
law with \(F\le F_0\), we prove
\(\Pr(\|PY\|^2\le.727m)\le10^{-9}\).
For \(u>0\) put \(D(u)=\frac12\log\det(I+2u\Sigma)\).
Since \(I-P\) has rank at most two, with
\(\delta=1-\operatorname{tr}\Sigma\),
\[
 \operatorname{tr}\Sigma^2\le F_0-\delta^2/2 .
\]
In the block decomposition along P and its complement,
the discarded diagonal block has trace \(\delta\) and
squared Frobenius norm at least \(\delta^2/2\), with
zero loss if that block is empty. The cross blocks add
nonnegative squares. The function
\[
 h(x)=\log(1+2ux)/(2x)=\int_0^u(1+2tx)^{-1}\,dt
\]
is decreasing and convex. Use its tangent \(A-Bx\) at
\(F_0\), with \(B>0\). Multiply by each eigenvalue and
sum to get
\[
 D(u)\ge A(1-\delta)-B(F_0-\delta^2/2)
       \ge A-BF_0-A^2/(2B).
\]
At \(u=0\) use \(D(0)=0\).

Let G be an independent standard Gaussian in the row
space, \(s=160,\ \psi(G)=E_Z\exp(i\sqrt{2s/m}\,G^\top Z)\).
The Gaussian characteristic function and independence
of columns give
\[
 E e^{-s\|PY\|^2/m}=E_G\psi(G)^m
 \le E_G|\psi(G)|^m\le E_G e^{-L},\qquad
 L=m(1-|\psi|^2)/2 .
\]
For independent copies \(Z,Z'\), put
\(x=\sqrt{2s/m}\,G^\top(Z-Z')\) and
\(Q=sG^\top\Sigma G\). Then
\(L=(m/2)E_{Z,Z'}(1-\cos x)\) and
\(Q=(m/4)E_{Z,Z'} x^2\). Use
\(1-\cos x\ge x^2/2-x^4/24\) for every real x,
which follows by integrating \(1-\cos x\ge0\)
four times from zero and using symmetry.

For the increasing thresholds \(a_i=3,4,5,6,8,10,12,15,18,21\)
set \(K_i=1-2sa_i^2/(3m)>0\) and append \(K_{11}=0\).
Writing \(\sigma^2=8s/m\), the quartic inequality gives
\[
 (K_i Q-L)_+\le
 \frac m{48} E_{Z,Z'} (x^4-a_i^2\sigma^2 x^2)_+ .
\]
Telescope the increasing sequence
\(e^{-\max(L,K_iQ)}\). Each difference is bounded by
\(e^{-K_{i+1}Q}(K_iQ-L)_+\) by the mean value theorem.
The initial term is at most \(e^{-K_1Q}\).

Weighting G by \(e^{-K_{i+1}Q}\) has mass
\(e^{-D(sK_{i+1})}\) and gives a centered Gaussian
with covariance \((I+2sK_{i+1}\Sigma)^{-1}\preceq I\)
after normalization. For fixed Z and \(Z'\), x then
has variance at most \(\sigma^2\) since
\(\|Z-Z'\|\le2\). The positive quartic above increases
with absolute x wherever positive. For standard normal
U and \(a\ge\sqrt3\), integration by parts yields
\[
 E(U^4-a^2U^2)_+=2[3a\varphi(a)+(3-a^2)\Phi(-a)]
 \le6a\varphi(a).
\]
Consequently
\[
 E e^{-L}\le e^{-D(sK_1)}
   +\sum_{i=1}^{10} e^{-D(sK_{i+1})}
       \frac{8s^2a_i\varphi(a_i)}m.
\]
The right side using the determinant bounds has negative
log 137.19914664638 rounded down. Multiplying by
\(e^{.727s}\) gives a probability below
\(8.557\cdot10^{-10}\). This is an analytic tail for
each fixed admissible covariance, including singular
matrices. The Gaussian is integrated symbolically.
No large matrix or Gaussian draws are needed.

## Recovering the lost term

The [archived vector replay](gfn_wave_sum.py) gives
\(\sum y_i^2=4722334280,\ \sum|y_i|=14021544\),
minimum −1,089 and maximum 1,077. Equation (1) gives
\(\bar e>.000253847654978\). Conditional on the columns
the n row draws are iid. For fixed \(\theta=25\) the
product of \((1+\theta e_i)/(1+\theta g)\) over the
sampled rows has expectation one. At the observations
\(0\le e_i\le L_0=1089/(2m)\). Apply the chord for
\(\log(1+\theta e_i)\) to these factors. The product
tail at \(10^{-11}\) gives
\[
 g\ge
 \frac{\exp\{\bar e\log(1+\theta L_0)/L_0
                 -\log(10^{11})/n\}-1}{\theta}
 >.00021755865 .
\]
There is no population maximum assumption here. Use
\(g_0=.000217\). Two matching choices, one KL and one
projected norm tail at \(10^{-9}\), plus 200 row
stakes at \(10^{-11}\), total \(6\cdot10^{-9}\).
Debit \(10^{-8}\). The events use separate conditioning
and a union bound on failures. Each Fourier estimate
bounds the same scalar tail for a given true covariance.
The sampling interpretation is retrospective and limited
to the named designs.

For padding we also certify \(A<.002\). Take the
previously protected analytic count alternative with
all three early streams and sign stake .8. Every log
likelihood ratio is bounded below by its value at the
empirical binomial rate. Even including the fifth count
the sum of these minima is above −4.587191. Omitting
that nonpositive minimum works at the earlier depth.
At \(A=.002\) the combined log product already exceeds
50.40886 without the gap gain, contradicting the earlier
threshold \(\log(10^9)\). The lower bound increases in A.

In the [three-region expression](gfn_wave_fifth.md#turning-the-bound-into-a-job-count)
use \(I_d+s_d(A+g_0)\) only for the last mass sum.
The previous term \(I+sA\) stays at its original value.
Minimize the new expression over A equal to 0 or .002.
For a prefix shorter than the boundary, the extended
new line is below the previous expression at the same
A since its last mass coefficient is larger. This gives
a continuous lower bound at the boundary. Take the
maximum with the old valid bound at all checkpoints.
Since \(.002+g_0<.002452\), the old maximum slope,
below .059962550 including widths, still covers each
vacancy. The additional total exposure at the four
prior caps is 75.589750 / 75.589476 at original depth
and 75.577725 / 75.577400 at wider depth.

## Matched campaign results

Use the [summed schedules](gfn_wave_sum.md#projected-cost-at-matched-discovery-and-proof-probability)
as controls including all achieved slack. Retain the
3.6 million distinct inputs, 3,129,803 measured survivors
through 46 bits and expected wider supply of at least
1,673,666.78. The model assumes conditional 79-bit
marginals on every eligible row, continued fresh columns,
terminal thinning and recovery. Include the 256 width
groups, all valuation and delivery limits, 6.480088699 /
6.519932732 ms sustained mixed / plain rates, serial
verifier, 41 recovery pairs, 164 independent powers,
100 audit years, proof and independent replay. Add
one T4-day and the risk debit above on each arm.

| Quantity | Original 1 | Original .99 | Wider 1 | Wider .99 |
| --- | ---: | ---: | ---: | ---: |
| Initial jobs | 1569478 | 1585346 | 1562525 | 1578322 |
| Offset | −.5 | −.25 | −.25 | 0 |
| Expected missing ceiling | 3.012396 | 3.368189 | 3.241096 | 3.676978 |
| Width credit | 825087738786 | 828387905828 | 819080495615 | 822297766369 |
| Block cap | 8195121 | 8244783 | 8167309 | 8223711 |
| Retry starts | 3126530 | 3158064 | 3112713 | 3144106 |
| Slow places | 1009679 | 1018495 | 1005816 | 1014592 |
| Best score one job below | .500088126880046163 | .500088441512143112 | .500088191597155968 | .500088558971087300 |
| Required score | .500088279838344679 | .500088533032967353 | .500088288561906570 | .500088583123267515 |
| Selected score | .500088328146642197 | .500088588849098054 | .500088343233013037 | .500088616396827598 |
| **New T4-years** | **112684.159294** | **113807.587692** | **112630.610010** | **113749.090150** |
| Saved years | 5.340442 | 5.346107 | 5.346356 | 5.326922 |
| Reduction | .004739077% | .004697276% | .004746580% | .004682827% |
| Speedup | 1.0000473930× | 1.0000469750× | 1.0000474681× | 1.0000468305× |

All four gates pass locally. The extra interval saves
53.549284 / 58.497542 T4-years against the revised
original depth, .047521572% / .051400388% or
1.0004754417× / 1.0005142682×. At the adverse tariff
this drops to 45.298615 / 50.246873 years, at +10%
to 9.766192 / 14.714451. Its break-even premium is
12.230585% / 13.360761% or 2.098440 / 2.292347 seconds
per 64-window batch. The wider interval has yet to be
timed directly with all setup and confirmation costs.

Against the [original matched controls](gfn_wave_dispatch.md#repricing-on-the-same-valuations)
the original depth saves 20.808936 / 20.523517 years,
.018463193% / .018030271% or 1.0001846660× /
1.0001803352×. The wider projection saves 74.358220 /
79.021060 years, .065975991% / .069421392% or
1.0006601955× / 1.0006946962×. These gains tighten
the conditional forecast. There is no observed device
speedup or new qualifying prime.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_wave_noise.py
~~~

The [checker](gfn_wave_noise.py) uses the original signed
summaries. Replace the filename with `gfn_wave_sum.py --moments`
to check the signed extremes and squares from the seeds.
Reconfirming the input moments took 7.61 M4 CPU /
7.89 elapsed seconds, peak 307,052,544 bytes. The
schedule replay took 4.79 CPU / 4.99 elapsed, peak
94,322,688 bytes. No GPU or cloud.

The prime-researcher independently tested 48,473 matching
graphs including 80 cases at eight and ten vertices,
and obtained the same trace and Gaussian constants at
45 decimals, using .16 CPU / .17 elapsed seconds. A
second researcher checked the conditioning, entropy
argument and a separate Gaussian truncation, .22 CPU /
.33 elapsed seconds. The [independent grid](gfn_wave_quantile_audit.py)
and [verifier fee check](gfn_wave_prefix_audit.py) used
the certified .000217 gap and .002 ceiling with 54-digit
arithmetic. All four jobs, offsets, limits, neighbor and
selected scores to 18 places and totals within \(10^{-8}\)
year matched, using 1.10 CPU / 1.12 elapsed seconds.
