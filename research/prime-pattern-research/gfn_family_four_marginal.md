# What does the next band of screening cost per full test avoided?

## Protocol before repricing · December 23, 2026

Use the [public fourth-power census](gfn_family_four_even_census.md#replay)
and [terminal scenario](gfn_family_join_height.md) for
$P=(4z^4)^{2^{21}}+1$. Rebuild each of the 49 fixed depths from
82 through 85 in sixteenths. Require the preceding and funded scores
to bracket .500089126765061 for both relative yields, 1 and .99.
Use the [current rate and pooled host ratio](gfn_family_four_roots.md#would-the-lower-price-eliminate-tests)
on timed late work alone. Retain the two reserves, setup fees for
whole and partial batches, class prices, grants and verification.

* Split each funded bill into late screen $S$ and remainder $C$.
  Compare extensions from 84.375 to 84.4375, 84.75 and 85.
  Divide the added $S$, avoided $C$ and their net saving by the
  reduction in funded primaries. Report T4-days per avoided
  primary and the break-even timed price ratio with setup fixed.
  Same-rate comparisons isolate the decision to extend the screen.
* Minimize both $S+C$ and $S+wC$ on the full menu, with
  $H=\ln 2$, $w=(1-e^{-H})/H$. Use the entire remainder as the
  proxy base. Report the mean-proxy gain and the change in the
  all-miss cap when moving between the two optima. Compare the
  shift with the [continuous staging illustration](gfn_family_four_staging.md#illustration-at-50-gross-probability).
* Check the split independently with a zero-screen Decimal quote
  and direct window and batch counts. Enclose the proxy weight by
  rational bounds on the series for $\ln 2$, checking both ends
  against every competing depth. Verify the marginal tie on both
  sides and the previously reported cap minima. Run offline on
  one low-priority CPU thread using only the three released inputs.

## The first extension costs more than the tests it displaces

At nominal yield, increasing the cutoff from 84.375 to 84.4375 bits
avoids 1,149 primaries and 2,283 retry grants. At the current tariff
this costs **21.8124 T4-days** per primary removed and releases
**21.3370 T4-days** elsewhere. The funded cap rises by 1.495399
T4-years. A 2.288936% reduction in timed screening cost breaks even.
The original list has 1,548,532 primaries at nominal yield and
1,564,182 at .99 yield. Only a reduction in funded jobs counts here.

For a depth $b$ let $T_b$ be the current timed late charge with both
reserves and $A_b$ the corresponding setup charge. The late screen
costs $S_b(r)=rT_b+A_b$. Its multiplier $r$ is either 1 or the exact
pooled host ratio, approximately .760792198. For an extension from
$a=84.375$ to $b$, write $\Delta$ for the new value less the old
and $n=J_a-J_b$ for the number of primaries avoided. The per-primary
charges are $\Delta S/n$ for screening and $-\Delta C/n$ released
elsewhere, including retry changes. Net saving is their difference
in favor of the released work. The cap falls when

$$
r < r_*=\frac{-\Delta C-\Delta A}{\Delta T}.
$$

All day columns below are T4-days per primary avoided. Setup stays
fully charged. The last column gives the break-even timed multiplier
relative to the current tariff. Each extension starts at 84.375 bits.

| Yield | To bits | Primaries avoided | Grants avoided | Released days | Screen days current | Net days current | Screen days pooled | Net days pooled | Tie |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 84.4375 | 1,149 | 2,283 | 21.337034 | 21.812400 | −.475365 | 16.844543 | 4.492492 | .977110640 |
| 1 | 84.75 | 6,868 | 13,648 | 21.336976 | 24.466302 | −3.129326 | 18.894009 | 2.442967 | .865664059 |
| 1 | 85 | 11,413 | 22,681 | 21.336901 | 26.893369 | −5.556468 | 20.768302 | .568598 | .782998187 |
| .99 | 84.4375 | 1,161 | 2,308 | 21.337887 | 21.586948 | −.249061 | 16.670439 | 4.667448 | .987882185 |
| .99 | 84.75 | 6,938 | 13,788 | 21.337722 | 24.219453 | −2.881730 | 18.703380 | 2.634342 | .875032019 |
| .99 | 85 | 11,529 | 22,912 | 21.337598 | 26.622779 | −5.285182 | 20.559340 | .778257 | .791495101 |

At nominal yield the extension to 84.75 costs an extra 58.842470
T4-years at the current rate. It saves 45.936473 at the pooled
host ratio. The latter saving is in addition to the 352.915289
years from lowering the price at the original depth. Continuing
to 85 leaves only 17.767045 years of extension savings against
84.375. The pooled CPU result concerns a serialized implementation.
Transferring it to the T4 remains hypothetical.

## Stopping after success shifts the preferred fixed depth

Treat the remainder $C$ as work spread uniformly over gross hazard
$H=\ln 2$. A serial policy reaching hazard $x$ with probability
$e^{-x}$ pays a fraction $w=(1-e^{-H})/H=.721347520444482$ of
this work on average. Minimize the cap $S+C$ and the proxy
$S+wC$ separately over all 49 cuts. All amounts are conditional
T4-years. The last two columns give the effect of switching from
the cap winner to the proxy winner, computed before rounding.

| Yield | Rate | Cap winner, bits | Minimum cap | Proxy at cap winner | Proxy winner, bits | Minimum proxy | Added cap | Proxy saving |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | Current | 84.375 | 92,111.947095 | 66,876.509856 | 83.9375 | 66,812.129968 | 67.361079 | 64.379888 |
| .99 | Current | 84.375 | 93,026.201518 | 67,536.005017 | 83.9375 | 67,475.134841 | 72.226573 | 60.870176 |
| 1 | Pooled | 84.75 | 91,713.095333 | 66,589.456559 | 84.25 | 66,521.307549 | 81.138282 | 68.149010 |
| .99 | Pooled | 84.75 | 92,623.246357 | 67,245.991744 | 84.3125 | 67,181.356746 | 67.239116 | 64.634998 |

The preferred cut moves .4375 or .5 bit shallower. The continuous
illustration predicted a .455611-bit shift using idealized prices.
For example, the current nominal proxy winner requires 1,556,625
primaries. The preceding score is .5000890253022642 and its funded
score is .5000892484634330. The same delivery test applies to all
the plans. The gross 50% hazard is used only to weight spending.

The proxy prorates the entire remainder, including common fixed
fees. Charging a common fixed amount $K$ up front adds $(1-w)K$
to all proxy values, preserving differences. Actual class costs
vary by rank, retry grants are reserves, proof and replay depend on
the outcome, and prepaid parallel work can continue after a success.
Estimating consumption requires those path costs and first-hit
probabilities. The calculation compares fixed depths only. It gives
no reduction in the working 93,490.705158 conditional T4-year budget.

## Checks and reproduction

The [calculation](gfn_family_four_marginal.py) uses the
[existing plan builder and price check](gfn_family_four_roots_price.py).
All 98 funded quotas and preceding scores bracketed the target.
The 196 split bills agreed within $10^{-25}$ ms with independent
Decimal quotes for the remainder and direct charges for timed
windows and rounded batches. All four cap minima reproduced the
prior results. Repricing at $r_* \pm 10^{-12}$ reversed the
preference for each extension.

For an independent bound, sum $2/(j3^j)$ over odd $j=1$ through
47. The remainder in $\ln 2$ is positive and at most $9/8$ of
the first omitted term. Inverting twice the two endpoints encloses
$w$ to width below $10^{-24}$. Each proxy winner beat all 48
alternatives at both endpoints. Affinity gives the same ordering
against the winner throughout that interval.

Use the [three census files](gfn_family_four_even_census.md#replay)
from their directory or pass their paths in the order shown.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 \
  OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project \
  --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 \
  --python 3.12 python -B -u gfn_family_four_marginal.py live.bin ranks.bin check-ranks.bin
~~~

The M4 run took 10.29 CPU seconds and 10.63 elapsed seconds with
262,012,928 bytes peak resident memory. It used the released census
and both public rank files on one low-priority CPU thread. No GPU,
cloud session or new candidate labels were used.
