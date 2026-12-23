# A relative-sign test without powering the starting label

At 100,000,009 digits a new depth-one input used **18.734 ms of wall
time** on average over 12 measured transitions, including the prime
twist and Jacobi tag. The model with **65% alignment** allows **46.836 ms**
more per input averaged across three stages. A fast sign function with
that alignment remains open. The one-year estimate is conditional on
that function, GRH, a factor model and sustained costs. The sample
measures only the arithmetic to supply its inputs.
[Native timing](proth_pair.md) · [Exact small walks](proth_walk.py) ·
[Campaign calculation](proth_walk_budget.py)

## Reuse the last label

For the [Proth list](paired_band.md) let
\(n=1+k2^{332192752}\), \(k=5^{24}(1+6j)\). Write \(\chi(s)=(s/n)\).
Fix a depth \(h\in\{1,3,7\}\), \(W=2^h\), and a deterministic
sign function \(F(n,h,z)\). Uniformly sample \(1\le z_0<n\) and an
independent fair sign \(b_0\). For independent unit primes \(s_i\) from
the [weighted 128-bit sampler](twist_all.md), iterate
\[
   z_i=s_i^W z_{i-1}\bmod n,\qquad
   b_i=b_{i-1}\chi(s_i),\qquad Y_i=b_i F(n,h,z_i).
\]
Include \(Y_0\). Only the scorer sees the other inputs, scores and
twists. The predictor sees one label at a time with independent
preprocessing from the candidate. The scorer gets \(\chi(s_i)=(n/s_i)\)
by short modular arithmetic. Multipliers use at most 256, 1,024 and
16,384 bits respectively. The initial label is arbitrary and uniform.
There is **no full-width squaring** in this label generator.

On a prime \(p=n\), a reference sign \(R(z)\) is the parity sign of
the canonical representative of \(z^{(p-1)/(2W)}\bmod p\). A change
\(z\mapsto s^W z\) multiplies the latter value by \(\chi(s)\).
Negation of a nonzero residue flips parity, so \(R(s^W z)=\chi(s)R(z)\).
The aligned signs are then all the same. The reference calculation
still costs almost the entire ordinary Proth exponentiation.
At depth one there is also an [exact product of signs](proth_unit.md)
whose direct evaluation is exponentially long.

The input lies in one uniformly chosen coset of the subgroup of
\(W\)-th powers. Either orientation of \(R\) may be used independently
on **each** of the \(W\) cosets. The campaign hypothesis at accuracy
\(a\) is that on every prime at every stage, for every coset \(C\),
\[
       p_C=\tfrac12(1+|\mathbb E_{z\in C}F(n,h,z)R(z)|)\ge a.
\]
On the power subgroup the reference agrees with the
[earlier known-root task](proth_twist.md) up to a fixed sign.
Success on that subgroup alone gives no such guarantee for another
coset. The pointwise sign assumption here allows arbitrary structured
errors within a coset. The proof below controls their dependence along
a walk.

## False advances on composites

Let \(\delta=2^{-32}\). Under [the explicit GRH assumptions](twist_all.md)
each nonprincipal multiplicative character of the units has twist
mean of absolute value at most \(\delta\). A composite is *covered* if
some prime factor \(q\) of odd multiplicity is outside
\(q\equiv1\bmod 2W\). Equivalently there is no character \(\psi\)
on the units with \(\psi^W=\chi\). Indeed, on an odd prime power
the character group is cyclic of order \(q^{e-1}(q-1)\). The local
Jacobi component for odd \(e\) has exponent half that order.

On all nonzero residues with uniform measure define the two operators
\[
 P f(z)=\mathbb E_s f(s^W z),\qquad
 K f(z)=\mathbb E_s\chi(s)f(s^W z).
\]
The permutations by units commute. On each orbit they decompose
into characters of the units trivial on the stabilizer, including
orbits of nonunits. Thus \(\|P\|\le1\) and on covered composites
\(\|K\|\le\delta\), since every eigenvalue of \(K\) is an average
of a nonprincipal \(\chi\psi^W\). This avoids a large gcd at the start.

Write \(D\) for multiplication by \(F\). For a prescribed neighboring
product \(Y_{i-1}Y_i=e\), the restricted transition is
\((P+eDKD)/2\). Its operator norm is at most \((1+\delta)/2\).
For a fixed word of \(l\) signs, its first entry is a fair coin and
the remaining entries prescribe the neighboring products. Pairing
the product of restricted transitions between constant unit vectors gives
\[
      \Pr(Y_0,\ldots,Y_{l-1}=\text{specified word})
      \le 2^{-l}(1+\delta)^{l-1}.
\]
This is a joint word bound for any fixed label-only predictor.
It allows the actual rejection rule to reuse every previously evaluated
label. If a character root exists, choosing an appropriate sign of it
on the units makes all aligned outputs agree there, so the covered
condition matters.

## Dependence on primes

Condition on the starting coset. Its stationary distribution is uniform.
On this coset \(\|P-J\|\le\delta\) for the projection \(J\) onto constants.
A nontrivial character of the power subgroup extends to the cyclic group
of units and composing it with \(s\mapsto s^W\) remains nonprincipal.
Orient the reference to obtain \(p_C\). Then \(Y_i\) equals
\(F(n,h,z_i)R(z_i)\) up to one common random sign.
Our stopping rule is invariant under negating the whole word.

For the two mask operators \(D_a\) of the agreement function
\(FR\), put \(p_+=p_C,\ p_-=1-p_C\). The bound
\[
  \|D_a P D_b\|\le\sqrt{p_a p_b}+\delta
                 \le\sqrt{(p_a+\delta)(p_b+\delta)}
\]
follows by splitting off \(J\). Use one such operator per adjacent
pair and endpoint vectors of norms \(\sqrt{p_a}\). Every length-\(l\)
word of agreements has probability at most \(\prod_i(p_{a_i}+\delta)\).
These upper bounds also dominate the independent word probabilities.
Their total is \((1+2\delta)^l\), giving total variation at most
\((1+2\delta)^l-1\). For all lengths \(l\le4096\) this is at most
\(3l\delta\), by the geometric majorant for the binomial expansion.
The same upper factor \(1+3l\delta\) works on the composite side.

The [mixed classifier bound](proth_mixed.md) also limits this route.
Each pure odd power of its order-\(2W\) character has correlation
bounded by the same proof, using just one character in place of \(G\)
and the same padding and diagonal bounds. A reference with the best
orientation in each coset lies in the span of those \(W\) characters,
because it transforms by \(\chi(s)\) under \(s^W\). Its Fourier
absolute sum is at most \(\sqrt W\) by Parseval. At the tested depths
this loses less than four bits from the pure-character bound. Thus the
specified thresholds and Legendre queries cannot supply the desired
alignment, even if the orientations are chosen after the predictor.

## A three-stage campaign

Omit the [597 square multipliers](proth_rough.md) from this model,
leaving 7,825,962 candidates. Test a prefix at successive depths
1, 3 and 7. Each candidate reaching a depth starts a fresh independent
walk. For a word of length \(l\) with \(j\) positive signs put
\(v=\max(j,l-j)\). The score is \(g v-d(l-v)\).
Advance at score \(\ge28000\), reject at \(\le-975\) at the first
stage or \(\le-5800\) at either later stage. Reject unresolved walks
at the length cap. For the perfect row instead advance only on 64 equal
signs, stopping at the first disagreement.

| Assumed alignment | \(g,d\) | Cap | Positions | First-stage calls per covered composite, upper mean | Time left per call | Modeled success floor |
|---:|---:|---:|---:|---:|---:|---:|
| 60% | 182, 223 | 4,096 | 7,500,000 | 106.151 | 9.247 ms | 52.81% |
| 65% | 262, 357 | 2,048 | 7,200,000 | 47.840 | 46.836 ms | 52.13% |
| 75% | 405, 693 | 768 | 6,700,000 | 17.010 | 180.385 ms | 51.27% |
| 90% | 588, 1,609 | 320 | 6,200,000 | 4.893 | 705.790 ms | 51.49% |
| 100% | all equal | 64 | 4,700,000 | 3.001 | 1,633.210 ms | 51.32% |

The time left includes the predictor, setup amortized across calls,
data movement and scheduling. It assumes generation at 19, 55 and
195 ms per label, rounding up the [short wall samples](proth_pair.md).
For the 65% row the three caps are 359,907,838, 10,272,768 and 106,496
labels. Generation would consume 7,424,018 seconds rounded up. In a
365-day year reserve 1,000 seconds for the sieve and 2,256,001 seconds
per [modeled proof slot](shift_budget.json), allowing a false positive,
a successful Proth proof and an independent verification. This uses
an existing benchmark as an assumed cost for this shape of modulus.
The proof checks \(3^{(n-1)/2}\equiv-1\bmod n\), which suffices by
Proth's theorem and holds on primes here by reciprocity.
Neither sustained throughput nor the proof time on these moduli has
been measured. Priority and publication are separate award conditions.

### Probability accounting

The [dynamic program](proth_walk_budget.py) rounds fair-coin path
masses up and prime path masses down on a \(2^{-140}\) grid. To bound
prime retention from below it counts advancement in the correct
orientation alone, an increasing event. The two-sided test accepts
at least those paths. Subtract \(3l\delta\) for the cap \(l\).
On covered composites apply the upper factor \(1+3l\delta\) to
fair-coin estimates. The more permissive late rejection threshold
bounds the probability of false advancement at any depth. For the
perfect row the first sign is free of disagreement, and the first
mismatch after it has geometric mean two, giving the total call count
mean at most three and second moment at most eleven before adjustment.
The replay compares the dynamic program to all binary paths of lengths
5 through 11 on a short rule.

Use independent candidate classifications across positions with the
[rough-factor model](proth_rough.md), with prime probability at least
\(160846800/10^{15}\) and means over the full list at most 1.30 primes
and 3,600, 9 and 0.18 exceptional composites at the respective stages.
These margins include 0.001 expected repeats under the local heuristic.
The model is uncertain, particularly in the rare tail. The first-stage
prime pass floor at 65% is 0.671550972 and the later pass floors are
0.997272827 each. The chance of at least one retained prime in the
prefix is bounded in the model using the product of the three floors.
Deduct the following risks by a union bound.

* More than 16 primes, 5,000 first-depth exceptions or 36 middle-depth
  exceptions. At each first excluded count \(b\) use the Chernoff bound
  \((e^{1-\mu/b}\mu/b)^b\). For two or more final exceptions use
  \(\mu^2/2=0.0162\) from the expected number of pairs.
* Any false advance by a covered composite, charging three walks per
  position. Each probability is below \(1.1\cdot10^{-12}\).
* A first-stage work overrun, charging 0.001. Conditional on candidate
  types the covered walks are independent. At \(N\) positions add
  \(\lceil\sqrt{1000 N M_2}\rceil\) calls above the mean bound, where
  \(M_2\) bounds the second moment. Charge the full cap separately for
  the allowed primes and exceptions. Charge subsequent stages their
  full caps on all positions allowed to reach them.

## Exact controls

The [walk replay](proth_walk.py) uses a small mixture of uniform units
and an atom, with known nonprincipal bias \(1/8\). Direct evaluation
of 6,912 paths agreed with a separate state recurrence. It checked
3,072 word bounds in 32 prime cosets, 512 composite word bounds,
and perfectly consistent adversarial tables on the units of 65, 85
and \(245=5\cdot7^2\) at depth one. At depth two, 65 became covered.

    rtk proxy nice -n 19 python3 -B proth_walk.py
    rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_walk_budget.py
