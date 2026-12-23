# Sharing a Lucas calculation across the mirrored strip

The first checkpoint decided **zero of 4,096** screened controls. A second experiment changed the groups of candidates between successive trace calculations. It reproduced the expected residues, even for two candidates sharing an integer prime factor.

For the exact representations below, keeping the candidate groups fixed limits the reduction in full-width state storage over the long chain to **less than 105×**. Arbitrary regrouping gives a weaker ceiling of **71,026×** over complete 45-state blocks. Both numbers are upper bounds in a specified storage model. The calculations provide no measured acceleration of that size. The 110,000× target still needs a different method.

[Replay](grid_record_height.py) · [640 additional exclusions](grid_record_height.csv) · [Mirror coordinates](<../../../../../figures/Prime Grid mirror matches.csv>) · [Two-channel arithmetic](grid_record_shortbasis.md)

## The first new factor in the saved matches

For \(p=110564921,\ s=111062969,\ j=p+(s-1)/2\) put
\[
 a=26442399,\quad R=2^j,\quad Y=a\,2^{(s-1)/2}(2^p-1),\qquad
 N(v)=2Y^2-(1+Rv)^2.
\]
The [saved strip mask](grid_record_strip.md) has 4,982,329 surviving shifts. Extending its trial division from 1,073,676,289 to **1,076,446,807** visited 133,056 more primes. The 640 distinct rejections leave **4,981,689** positions.

Among the 4,988 candidates in the [2,494 mirror matches](grid_record_overlay.md), the first new rejection is on line 1,324 of the CSV. The labels 116,406,307 and 210,578,671 are both prime. Their shift \(v=-18051762\) gives
\[
                   1076446807\mid N(-18051762).
\]
The reflected shift 17,299,394 survives, as do the four candidates in the six-pixel repeat. There are now 2,493 matches with both candidates surviving. The new CSV records the first additional prime factor for every rejection. The replay checks primality of every recorded factor and substitutes into the expanded expression for \(N\). Use `grid_record_height.current_mask()` to load and verify the updated positions.

## Which chains need to continue?

Write \(F(X)=X^2-2\) and \(x_{i+1}(v)=F(x_i(v))\bmod N(v)\) from a qualifying seed \(x_0=d^2+2\). Use the unsigned trace at \(s-1\). Negating that checkpoint for the [final certificate](grid_record_strip.md) gives the same next square.

Use the [checkpoint trichotomy](grid_record_ray.md) at \(x=x_{s-1}\). A nontrivial gcd of \((x-2)(x+1)\) with \(N\), including gcd equal to \(N\), rules out a prime. The congruence \((x+2)(x-1)=0\bmod N\) certifies a prime. Otherwise at some prime divisor \(q\) the seed root \(\beta+\beta^{-1}=d^2+2\) has order with odd part greater than three. This last property will be called **active** below. It holds throughout such a chain because squaring preserves the odd part.

At 3,598 scaled positions the gcd ruled out 1,625 composites. After removing factors through twice the strip radius in each scaled problem, only five of 1,125 positions were decided this way. At the real midpoint and strip length with \(p=59,s=117\), 7,469,990 shifts passed trial division through \(2^{20}\). Take 4,096 evenly spaced entries of this sorted list using step 1,823, starting at the first. FLINT found 545 primes and 3,551 composites. Every checkpoint was inconclusive. An engineered low-order seed on a known control prime also exercised the positive branch.

The newly rejected shift provides an unconditional example of an active chain for every odd \(d\le45\). Its factor \(q=1076446807\) has \(q^2-1\) divisible by 16 and indivisible by 32. The replay verifies \(V_{48}(d^2+2)\ne2\bmod q\) for every such seed, with \(V_{48}(3)=622601011\bmod q\). An odd order part dividing three would imply equality. This example applies to its own group. The count of active chains among the remaining full-sized candidates is unknown.

## Model of shared states

The following bound applies to any collection of up to \(n_0=4982329\) of the original survivors. Put \(b=332192834\). From \(2a^2-V^2=21500801\) with \(V=37395199\), the [size bound](grid_record_strip.md) gives \(N(v)>2^b\).

Work in \(\mathcal O=\mathbb Z[\sqrt2]\) and set \(I_v=(1+Rv-Y\sqrt2)\). Its norm is \(N(v)\). The ideals are pairwise coprime, even if their integer norms share a factor. A common prime ideal would divide \(R(v-w)\), whose prime factors are all below the original sieve cutoff. The integer \(N(v)\) lies in \(I_v\).

At each stage group the shifts arbitrarily. Each group receives one value \(X=P/Q\) in \(\mathbb Q(\sqrt2)\), with \(P,Q\in\mathcal O\) coprime and \(Q\) invertible at its assigned ideals. Require
\[
                  P=x_i(v) Q\bmod I_v
\]
for each assigned \(v\). This includes any rational function of the shift with valid denominators, because \(v=(Y\sqrt2-1)/R\bmod I_v\). The condition only requires agreement in the ideal quotient. Injectivity of the integer map is unnecessary.

The ring is norm Euclidean by rounding the two coordinates of a quotient to the nearest integers. For the two real embeddings \(\sigma\) put
\[
 h(X)=\tfrac12\sum_\sigma\log_2\max(|\sigma P|,|\sigma Q|),\quad
 H(X)=h(X)+2,\qquad c(X)=\max(1,H(X)/b).
\]
Changing the primitive pair by a unit preserves \(h\). Charge \(c(X)\) full-width units per group per stage, allowing fractional excess above one. The reference calculation charges one unit per candidate per stage. This model counts explicit full-width slots and allows an unusually cheap description for a numerator and denominator together. For example, polynomials of degree \(d\) with integer coefficients below \(2^b\) give \(h\le b+(j+26)d+\log_2(d+1)\) after clearing \(R^d\). Group assignment, evaluation and conversion are free. Encodings with many sub-word values, implicit circuits, jumping over states, and computing a different statistic require other analyses.

## Two constraints on the group values

**Exact transition.** For \(X\) outside
\[
                     E=\{0,\pm1,\pm2,\pm\sqrt2\}
\]
one has \(h(F^r(X))\ge(3/8)2^r\). A nonunit denominator has norm at least two and squares at each step without cancellation. Otherwise \(X\) is integral. Outside \(E\), its larger absolute embedding is at least \(1+\sqrt2\). Write that magnitude as \(\lambda+\lambda^{-1}\) with \(\lambda>1\). Then \(\lambda>\sqrt3>2^{3/4}\), and the corresponding magnitude at step \(r\) is at least \(\lambda^{2^r}\). The other embedding contributes at least zero in logarithms. Also \(H(F(X))\le2H(X)\) by the coefficient bound for \(X^2-2\).

An active label can never use an exceptional group value. Reduction at a prime ideal above the witnessing \(q\) would give a trace of order dividing 24, contradicting its odd part. At a prime with an arbitrary qualifying seed, this same exclusion holds through step \(s-4\) from the two-part alone.

**Inexact transition.** Suppose \(X=P/Q\) and \(U=A/B\) three stages apart share \(m\) labels. If \(U\ne F^3(X)\) in the number field, the nonzero numerator
\[
 B(P^8-8P^6 Q^2+20P^4 Q^4-16P^2 Q^6+2Q^8)-A Q^8
\]
lies in all \(m\) assigned ideals. Its absolute norm exceeds \(2^{bm}\) when \(m>0\). Its coefficient sum in absolute value is 48, so
\[
          bm\le 2(8h(X)+h(U)+\log_2 48)
               \le 2b(8c(X)+c(U)).
\]
The one-step version is \(bm\le2(2H(X)+H(U))\). This uses the full product of the ideal norms, avoiding the possible overlap in the [integer least common multiple](grid_record_lcm.md).

## Fixed groups

Consider a fixed group of size \(m\) containing at least one active label. Take any 51 consecutive states and abbreviate \(H_i=H(X_i)\) with local indexing. Then
\[
                 H_0+\sum_{i=0}^{50}H_i\ \ge\ bm/2 .
\]
If every transition is exact, sum the growth bound to get at least \((3/8)(2^{51}-1)>bn_0/2\). Otherwise let \(t\) be the first inexact transition. The exact prior steps give \(H_0+\sum_{i=0}^t H_i\ge2H_t\) by telescoping. Add \(H_{t+1}\) and use the one-step bound.

Across a chain of \(T\) states each height is charged at most 52 times by these windows. Total charge is at least \(m(T-50)/104\), so the ratio to separate storage is at most \(104T/(T-50)\). At \(T=332192810\) that is below **104.000016**. Groups containing only exceptional labels can be omitted from this bound.

For an implementation writing at least \(b\) bits per charged unit to memory at [320 GB/s](grid_record_lcm.md), this permits at most **76,137** active full chains in a 365.25-day year. Under the strip's heuristic estimate of 4,309,374 trials for a 50% chance, running that many full chains with these writes alone takes more than 56 device-years. This projection assumes fixed groups and off-chip writes at every stage. It excludes computation time and assumes the effective bandwidth reaches the hardware rating.

## Arbitrary regrouping

For any 45 consecutive states let \(C\) be total charge and \(n\) the number of active labels followed throughout. Then \(C\ge\sqrt{2n}\). Assume the reverse strictly, so \(C<3157\). Choose the cheapest of the three interleaved subsequences, each with 15 stages spanning 42 squarings. Its total charge is at most \(C/3\). Each active label needs at least one inexact transition on this subsequence. Otherwise the last height would exceed \(2^{40}>3157b/3\).

Let \(S_i\) be total charge at selected stage \(i\), now indexed consecutively. The number of groups there is at most \(S_i\). Summing the three-step bound across pairs of groups gives at most \(18 S_i S_{i+1}\) labels with an inexact transition at this edge. Summing edges gives
\[
 n\le18\sum_i S_i S_{i+1}
   \le18\left(\sum_{i\text{ even}}S_i\right)
         \left(\sum_{i\text{ odd}}S_i\right)
   \le18(C/6)^2=C^2/2,
\]
a contradiction. The resulting ratio is at most \(45\sqrt{n/2}\le71025.405\) over complete blocks. This covers relabeling at every stage, with no cost assigned to relabeling.

A 110,000-fold reduction over the original full list would give only 2,038.2255 units per 45 states. At least **2,905,148 labels** would need to have dropped out of the active set to fit that budget. In the first block the same proof covers all original labels for the saved small seeds. Their first three ordinary traces are integers between 3 and \(2^{44}\), so none could agree with a member of \(E\) modulo an ideal of this size. A first-block bound alone says little about the cost of a complete search.

## Reproduction

The adaptive replay uses 39 shifts with \(p=19,s=37,a=51\). In particular the integer moduli at \(-46,44\) share the prime 223. Construct the quadratic Chinese remainder lift using the product of all other generators for each basis element. Modulo \(I_v\) this product equals \(\prod_{w\ne v}R(w-v)\), an invertible integer. Change groups across 74 stages and alternate denominators 1 and 3. Of 2,769 three-step comparisons, 37 were exact over the number field and 2,732 used the nonzero norm bound. All quotient and divisibility checks passed.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_record_height.py --export --scaled
~~~
