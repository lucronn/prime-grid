# Adding candidate information after the wider screen

## Protocol before the information calculation · December 21, 2026

Give the challenger in the [shared-list comparison](gfn_discovery_rank_overlap.md)
the separate messages of the [304 odd seeds](gfn_discovery_channels.md#model-and-disclosures).
Use \(b=2^{20},2^{33}\) bits per seed, free preprocessing,
arbitrary binary feedback and no charge for actual observation,
transmission or inference. Keep the exact-floor law, the three
sign regions and the original 13-term channel comparison.
Compare the current 3,129,803-row bound with the following
two improvements.

* Average the number of available subsets over the actual
  random N using the existing two moments and its hard cap.
  Conditioning on the public data makes candidate availability
  fixed before the summaries arrive. Retain the physical signs,
  all-miss list and unconditional control distribution.
* Pad the all-miss list to \(\min(N,t)\). When the probability
  of selecting a subset is near one, constrain its complement
  by the same binary divergence. Test the variance-sensitive
  bound by both a moment generating function proof and direct
  finite binary probabilities. Bound weighted and unweighted
  selection variances across lists. If weighting fails to
  improve the price, retain the simpler count version.

Use a uniform allowance on \(1500000\le t\le Q\), extending
smaller caps by padding. Require the first count permitting
half to exceed 1.52 million at both densities even with one
GiB per seed. Check whether matching the working public order
requires more than 99.5% of its primary jobs. Compare exact
adjacent counts, apply the revised necessary count to the
[ordered ladder](gfn_discovery_ladder_envelope.md), and
estimate how many bits per seed would be necessary to save
1% or 10%. Include an example showing why a random inventory
cannot simply be replaced by its mean. Test on one low-priority
M4 thread using the existing aggregate receipts. No cloud,
new labels, target powers or further sampling.

## Result with separate observations

Under the [conditional law and encoder model](gfn_discovery_channels.md#model-and-disclosures)
one GiB for each of the 304 odd seeds leaves at most **5,382 /
5,236 fewer tests** at equal gross discovery probability. These
are .344465% / .331766% of the respective budgets, test-count
speedups below 1.003457× / 1.003329×. At 128 KiB the counts
fall to 4,185 / 4,047. Both preregistered gates pass. These
ceilings include the potential gain from all public features.

Use the measured 3,129,803 survivors through 46 bits of the
3.6 million distinct products at \(N_i=(16x_i y_i)^{2^{23}}+1\).
As in the [shared-list calculation](gfn_discovery_rank_overlap.md#result-for-the-working-order),
condition on the archived sampling events and the two extra
first-region tails. Take the exact 79-bit floor law, prescribed
signs, independent subsequent columns with finite cutoffs and
independent terminal coins. The modeled wider inventory N
has \(L=1673666\le EN\le U=1777756\), variance at most
\(\sigma^2=890^2\) and hard cap \(m=3129803\). The separate
encoders see their own future columns. Terminal coins are
hidden. The numerical comparison grants all observation,
computation and communication costs to the challenger for free.

## A weighted comparison for nearly full lists

Fix the public history and policy randomness. Run the decoder
with synthetic misses and pad the slate to \(\min(N,t)\)
distinct positions. Padding can only increase treatment success.
An independent draw of the hidden table for the encoders yields
an identical distribution of lists independent of real outcomes.
For each r-set S let \(w_S\) be its probability of all successes,
p its prior probability of being included, a its inclusion
probability conditional on those successes. The
[fixed-set calculation](gfn_discovery_channels.md#from-fixed-rows-to-a-selected-list)
gives \(d(a\Vert p)\le D_r\) with cutoff \(K=13\cdot2^{56}\),
\[
 D_r=\frac{13rb\log2}{K-13r}+
       \frac{(13r)^2}{4(K-13r-1)},\qquad
 w_S\le I_r\prod_{i\in S}p_i,\quad
 I_r=\exp\left(\frac{256\binom r2}{K-r-1}\right),
\]
where \(p_i\) are the final prime marginals and b is bits per seed.
The product bound follows by retaining individual survival
probabilities before applying the common upper bound.

For \(Z=\pm(1_{\rm included}-p)\), \(V=p(1-p)\) and \(0<s<3\),
use \(EZ=0,\ |Z|\le1,\ E|Z|^j\le V\) for \(j\ge2\).
The log moment satisfies
\(\log E e^{sZ}\le V(e^s-1-s)\le Vs^2/(2(1-s/3))\)
by comparing the series term by term. The entropy inequality
follows by taking relative entropy to the tilted Bernoulli law.
It bounds either displacement by
\(D_r/s+Vs/(2(1-s/3))\). Optimize in \(1/s-1/3>0\) to get
\[
 |a-p|\le\min\{\sqrt{D_r/2},\ \sqrt{2D_r p(1-p)}+D_r/3\}.
\]
Finite divergence forces zero displacement at either endpoint.
The first bound is Pinsker.

Define \(\eta=p_+\exp(H_+/2+J_++K_++10^{-14})\) using the
[three compatibility masses and the chord](gfn_discovery_rank_overlap.md#bounding-both-signs-with-one-moment).
For every row
\(p_i\le\eta(1+c_i)\) with \(c_i\ge0,\ \sum c_i\le C_+=1039.924561\)
rounded up. The calculation uses the unrounded chord expression.
In the unweighted control use \(\eta=u\) and \(C_+=0\).
Replace \(w_S\) by its upper bound
\(I_r\eta^r z_S,\ z_S=\prod_{i\in S}(1+c_i)\)
**after taking absolute values**. This permits a lower bound on
selected weight using \(z_S\ge1\), even if the true probabilities
are smaller. Set \(X=E\sum z_S,\ A=E\sum z_S p\), with expectation
also over the public history. Cauchy gives
\(E\sum z_S\sqrt{p(1-p)}\le\sqrt{A(X-A)}\).

For \(t_0\le t\le t_1\le Q<L\), use the bounds
\[
\begin{aligned}
 X&\le X_+=\frac{(U+C_+)^r}{r!}
   +\frac{\sigma^2(m+C_+)^{r-2}}{2(r-2)!},\\
 (1-\sigma^2/(L-t_0)^2)\binom{t_0}r
   &\le A\le (t_1+C_+)^r/r!.
\end{aligned}
\]
Omit the second term of \(X_+\) at r=1. Expand the power of
the sum of weights, allowing repetitions, and bound the Taylor
remainder about the **true mean** by the maximum second
derivative on the full possible range. N equally often zero or
ten gives \(E\binom N2=22.5\) while \((EN)^2/2=12.5\).
The lower bound on A uses Chebyshev and padding. In the count
control use \(\binom{t_1}r\) for the upper endpoint.

Clamp \(X_+/2\) to the displayed interval for A, obtaining \(A_*\).
Then the r-th absolute binomial moment difference is at most
\[
 I_r\eta^r\min\{X_+\sqrt{D_r/2},\
 \sqrt{2D_r A_*(X_+-A_*)}+X_+D_r/3\}.
\]
Sum through r=13 and add \(I_{13}\eta^{13}\) times the upper
endpoint for A at r=13. This last term is the control remainder
in the odd-versus-even Bonferroni comparison. Subtract the
resulting penalty from the [public deficits](gfn_discovery_rank_overlap.md#cancelling-the-shared-candidates)
before inversion. Use the same public width loss and column
dependence allowances. Both public witnesses decrease with t.
A uniform allowance over \([1500000,Q]\) suffices near each
crossing. Smaller counts are excluded by padding to 1,500,000.

## Adjacent crossings and information prices

The columns give absolute probability penalties rounded upward.
The first is the previous calculation using the full 46-bit
population, the second uses only inventory moments, the third
also uses the sign weights. The final two columns use that third
penalty and give necessary primary counts.

| Density | Per seed | Previous | Count | Weighted | Absolute 50% | Match product order |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 128 KiB | .000009000 | .000002922 | .000002682 | 1,527,961 | 1,558,239 |
| .99 | 128 KiB | .000008866 | .000002871 | .000002637 | 1,543,406 | 1,574,174 |
| 1 | 1 GiB | .000815394 | .000264430 | .000242771 | 1,526,902 | 1,557,042 |
| .99 | 1 GiB | .000802909 | .000259834 | .000238639 | 1,542,354 | 1,572,985 |

For each proposed cut set both tier endpoints to
\(\lfloor Q(1-\text{cut})\rfloor\), including the 10% cut
below the first tier. Invert the weighted penalty against the
ordered deficit. The required **common cap** is a lower bound
on the maximum allowed alphabet size in bits. It does not
require every encoder to send that many bits.

| Cut | Primary count | Minimum bits per seed allowed | Gross ceiling at 1 GiB | Minimum deficit in percentage points |
| ---: | ---: | ---: | ---: | ---: |
| 1% nominal | 1,546,799 | 863,695,031,776 | 50.447775% | .206739 |
| 1% at .99 | 1,562,438 | 968,146,202,203 | 50.446933% | .211244 |
| 10% nominal | 1,406,181 | 111,289,324,283,978 | 47.188097% | 3.022127 |
| 10% at .99 | 1,420,398 | 117,477,547,841,396 | 47.187474% | 3.026328 |

The one-GiB absolute counts require at least **104,154.53 /
105,208.55 T4-years** at the borrowed 6.48008869930816857 ms
price for each of 332,192,433 primary steps plus one such
replay. This grants all other work for free. The [ordered
private gate model](gfn_discovery_ladder_envelope.md#prices-at-the-two-adjacent-thresholds)
instead gives each row a free table and extra terms at each
gate. On its same 95% work event the last excluded numbers
of free terms per gate at one year are as follows. Each
interval lists the path cap at that k and at the next k.

| Target | Head bits | Nominal k and adjacent caps | .99 k and adjacent caps |
| --- | ---: | ---: | ---: |
| E | 1 | 13, 1,508,522 to 1,539,111 | 14, 1,539,111 to 1,568,738 |
| E | 4096 | 5, 1,469,950 to 1,571,442 | 5, 1,469,950 to 1,571,442 |
| E | 16384 | 1, 1,372,773 to 1,712,390 | 1, 1,372,773 to 1,712,390 |
| cE/d | 1 | 11, 1,516,949 to 1,555,426 | 11, 1,516,949 to 1,555,426 |
| cE/d | 4096 | 4, 1,422,536 to 1,539,414 | 5, 1,539,414 to 1,653,408 |
| cE/d | 16384 | 1, 1,437,686 to 1,809,758 | 1, 1,437,686 to 1,809,758 |

With one-bit heads at the exact exponent the gross bounds at
the last excluded k are 49.581223% / 49.925999%. The first
open count alone implies at least 1.02255 / 1.00383 private
T4-years at that tariff. The count at the next k can pass
this particular obstruction. Reachability needs a construction.

## Reproduction and limits

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_discovery_rank_messages.py
~~~

The [192-bit interval replay](gfn_discovery_rank_messages.py)
checks both sides of every inversion, 9,999 binary probability
pairs and 50 subset calculations for five independent flags
with both favorable and adversarial label-dependent selection.
The independent prime-researcher used a separate 65-digit
calculation with the looser original control remainder and
reproduced all eight weighted crossings. The upper nominal
one-GiB penalty with that remainder was .000242772333.
The interval run used .62 CPU / .64 elapsed seconds on the M4,
peak 73,482,240 bytes. Independent arithmetic used .03 / .04,
peak 18,268,160 bytes. No new labels, GPU allocation or
device work.

Keep the [bounded-retry model](gfn_wave_grant_limit.md#result)
at **112,535.807783 / 113,653.136004 T4-years** for the matched
discovery and proof estimate including generation, screening,
transport, retries, deterministic proof, independent replay and
audit. Credited saving 0%, 1×. A joint observation can carry
much more information. Test the intermediate case of an
[adaptive sequence of observations](gfn_discovery_rank_adaptive.md)
before extrapolating the separate-message restriction.
