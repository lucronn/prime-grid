# A ceiling for ranking generalized Fermat bases by multiplier

## Retrospective protocol · December 22, 2026

The [transfer test](gfn_discovery_multiplier_transfer.md#two-held-out-powers)
tested one ranking of 61 multipliers at approximately 95% retention.
Compare **every** ordering on the earlier [fully labeled panels](gfn_discovery_yield42.md#results).
Use their original 14-bit survivors, tags 0 and 1 for \(C^2+1\)
and tag 2 for \(C^4+1\). Check the archived hashes of each sieve and
positive set. Use only these opened outcomes. Apply the same direct
extension through 23,170 to those survivors and verify it independently.
The higher powers, later tags and 43-bit target outcomes stay sealed.

* Give the ranking free knowledge of every multiplier's exact prime
  count. Allow arbitrary proportions selected within each multiplier
  with equal inclusion probabilities for its members. Find its greatest
  expected retained prime count at every quota. Verify by a separate
  dual bound. Compare with uniform selection before and after direct
  screening. Pay for the full additional screen. Treat the labels
  and their distribution among multipliers as fixed.
* Locate the complete interval where direct screening strictly beats
  even the oracle on each panel. At the previous quota
  \(m=n-\lfloor n/20\rfloor\), report expected primes, losses,
  lift, costs and break-even time per paid test. If direct screening
  wins on both panels against a free oracle at this quota, retire
  multiplier-only scores there. At smaller quotas the oracle gets to
  learn the same labels on which it is judged.
* Bound the corresponding oracle on the full **reduced-power** grid
  with simultaneous 95% confidence under the original random assignment
  of five-sets. Invert binomial tails for each multiplier's survivor
  count and prime count, each tail at 1/12,200. Use independent
  five-set draws and an exponential product for aggregate totals,
  each tail at 1/1,000. Bound both tails of survivors and positives,
  and the lower tail of extra removals. Fix signed stakes of magnitude
  1/320 for survivors and 1/64 for primes and extra removals.
  No independence between multipliers, powers or prime outcomes is
  required. Keep the extrapolation to the target degree open.
* Use one low-priority M4 thread offline. No accelerator work.

## Additional check chosen after the first run

At 97% retention the original simultaneous bound favors the direct
screen. At 95% it is inconclusive. On the same opened panels,
bound the *sum* of multiplier deficits at each fixed price using
one product per price and stake. Report this retrospective bound
separately. Use prices j/256 for j from 1 through 32 and stakes
1/8 and 1/4. Charge all 128 choices across both powers at 1/3,200
each plus the original ten aggregate tails. Account for all
participating outcomes of any five-set before applying the
independence assumption.

## Result on every observed quota

**Retire ranking by the multiplier alone at the high-retention
cut.** Let \(C=dS\), with S the product of five variable fields.
Even if all 61 prime fractions are revealed, direct screening
retains **215.50 and 108.11 more primes in expectation** at the two
prior quotas. Rows within a multiplier must have equal inclusion
probabilities. A score that distinguishes individual five-sets or
uses further residue information is outside this comparison.

| Observed counts or expectations | C² + 1 | C⁴ + 1 |
| --- | ---: | ---: |
| Survivors below 16,384 | 115,275 | 112,416 |
| Proved primes | 9,093 | 4,541 |
| Additional composites through 23,170 | 3,964 | 3,763 |
| Remaining after that extension | 111,311 | 108,653 |
| Prior paid quota | 109,512 | 106,796 |
| Uniform expected primes | 8,638.41 | 4,313.98 |
| Oracle expected primes | 8,730.54 | 4,355.28 |
| Oracle expected misses | 362.46 | 185.72 |
| Uniform after extension, expected primes | 8,946.04 | 4,463.39 |
| Uniform after extension, expected misses | 146.96 | 77.61 |
| Oracle lift over uniform | 1.010666× | 1.009572× |
| Direct lift over uniform | 1.035612× | 1.034633× |

The strict direct advantage covers every integer quota from
84,343 through 115,274 on the quadratic panel and 87,240 through
112,380 on the quartic panel. Fractionally these are the open
intervals \((.731659153,1)\) and \((.776040638,.999688656)\)
with endpoints rounded. A separate integer cross multiplication
at all 227,691 positive quotas found 30,932 and 25,141 strict
direct wins, respectively. At the quartic upper end, d = 638
accounts for 35 survivors with zero positives. Both methods can
retain all primes once the quota reaches 112,381.

The oracle wins in a different part of each curve. At the
half-size quotas of 57,637 and 56,208 it retains 4,820.73 and
2,446.23 expected primes, versus 4,708.37 and 2,349.13 after the
extension. These use perfect hindsight. In particular they do not
demonstrate that the best multipliers can be learned on other bases.

### Computing and verifying the frontier

Use N eligible jobs, K positives, and R further removals. Let
\(N_d,K_d\) be the totals at d. A selection retaining a fraction
\(u_d\) in expectation within d keeps
\(\sum_d u_d K_d\) expected primes and uses
\(\sum_d u_d N_d=rN\) jobs. Randomization covers partial ties.
At an integer quota fill the multipliers in order of decreasing
\(K_d/N_d\) and uniformly subsample at the last group. This is
optimal by exchanging any equal mass from a lower-rate group to
a higher one. Connecting adjacent cumulative totals linearly
gives the entire curve. Uniform selection keeps \(rK\).
Direct screening keeps \(K\min(1,rN/(N-R))\) expected primes.
It can leave unused slots when the quota exceeds the surviving
list. Lift is per original quota slot.

For any price \(\lambda\ge0\), definitions
\[
 B(\lambda)=\sum_d(K_d-\lambda N_d)_+,\qquad
 A(\lambda)=\sum_d(\lambda N_d-K_d)_+
\]
give two upper bounds for the expected retained count,
\[
 \lambda rN+B(\lambda),\qquad
 K-\lambda(1-r)N+A(\lambda).
\]
The first bounds the surplus of retained jobs, the second bounds
the deficit of omitted jobs. The [calculation](gfn_discovery_multiplier_oracle.py)
checks both expressions through their minimum over all group
rates against the greedy knots using exact fractions. At the rate
of the group intersecting the quota, either expression is tight.

For an upper bound on recall of the form \(\min_j(a_j+b_j r)\)
including the line 1 and a direct lower bound \(\min(1,r/c)\),
the left crossing is the smallest \(a_j/(1/c-b_j)\) over
\(b_j<1/c\). The right one is the largest \((1-a_j)/b_j\)
over \(b_j>0\). These follow by intersecting each line with
the two parts of the direct curve. All three comparisons below
have strict direct advantage at c. The script checks both
endpoints and c exactly.

## Finite-population inference

The target population here consists of the same **5,801,814
canonical bases evaluated at the two small degrees**. Regard all
outcomes as fixed. Under the [original sampling convention](gfn_discovery_yield42.md#protocol-before-labels--december-22-2026)
one ideal independent uniform four-bit tag is drawn per five-set.
The recorded pseudorandom seed makes the experiment reproducible.
It does not prove independence. The assignment probabilities f
are 1/8 and 1/16. The two samples are disjoint in five-sets.
Within each, one inclusion indicator applies to all the
multipliers of that set.

The [ownership replay](gfn_discovery_parity_grid.py) found 868,875
five-sets in the unscreened grid, maximum multiplicity 30, and at
most one cell per multiplier in each set. All cells in any one
multiplier therefore have independent inclusion at rate f. The
sampled survivors and sampled positive counts at d separately have
the laws \({\rm Bin}(N_d,f)\) and \({\rm Bin}(K_d,f)\). They may
overlap within d. Different multipliers may share many tags.
Only marginal validity and a union bound are used here.

### Aggregate counts allowing repeated five-sets

Let \(w_g\) be the whole population weight at five-set g, such
as the number of primes at g. Write \(I_g\) for its indicator
and define, for a fixed signed stake t,
\[
 h_t(w)=-\log\left(1+\frac{e^{-ftw}-1}{f}\right).
\]
The base of the logarithm is positive over every permitted
weight. For each set
\(\mathbb E\exp(ftw_g-I_g h_t(w_g))=1\). The product also has
mean one by independent tags across sets at this degree.
Consequently, with failure allowance \(\delta\),
\[
 ft\sum_g w_g\le \log(1/\delta)+\sum_{g:I_g=1}h_t(w_g).
\]
Use a positive t for upper bounds and a negative t for lower
bounds. The predeclared stakes give the following integer bounds.

| Population quantity | C² + 1 | C⁴ + 1 |
| --- | ---: | ---: |
| 14-bit survivors N | 901,426–943,015 | 1,752,859–1,844,693 |
| Primes K | 68,661–76,841 | 64,983–80,345 |
| Additional removals R, at least | 27,948 | 52,656 |
| Direct lift floor at 95% retention | 1.030542× | 1.029383× |

### First bound, fixed before recovering the multiplier counts

Invert the two inclusive binomial tails in each unknown count
by binary search, using regularized incomplete beta functions
with 192-bit Arb enclosures. The cut probability \(1/12200\)
cannot equal a dyadic tail. Adjacent endpoint checks and
direct enumeration of population sizes through 24 passed.
Use the raw canonical sizes as deterministic upper bounds.
The union bound is \(488/12200+10/1000=.05\) including all
aggregate bounds on both powers.

Use superscripts + and − for the resulting upper and lower
endpoints. In the surplus bound replace N by \(N^+\),
\(K_d\) by \(K_d^+\), \(N_d\) by \(N_d^-\) and divide by
\(K^-\). In the deficit bound use
\[
 1-\frac{\lambda(1-r)N^- -
              \sum_d(\lambda N_d^+-K_d^-)_+}{K^+}.
\]
Clip at one. Try all breakpoints \(K_d^+/N_d^-\) for the first
bound and \(K_d^-/N_d^+\) for the second. Direct recall is at
least \(\min(1,r/c)\), with \(c=1-R^-/N^+\).

At 97% retention the oracle's two recall ceilings are .992529
and .993448. Direct recall is at least .999625 and .998501,
respectively. Its strict dominance intervals are
\((.958810,1)\) and \((.962644,.999432)\), rounded. At 95% the
oracle lift ceilings of 1.035515× and 1.038302× overlap the
direct lower bounds. That comparison is inconclusive.

### Retrospective refinement at 95% retention

For each fixed price let \(D=\{d:\lambda N_d>K_d\}\). This
set depends on the fixed population alone. Its membership is
unknown. The deficit \(A(\lambda)\) is a sum over sets g of
the weight of **only** their members in D, assigning weight
\(\lambda\) to each composite and \(\lambda-1\) to each prime.
Use the aggregate product once for this D. No search over all
possible masks enters the failure allowance.

To upper-bound the unknown sampled correction, use convexity
of \(h_t\), with \(h_t(0)=0\). For \(x\ge0,\ y\le0\),
\(h_t(x+y)\le h_t(x)+h_t(y)\) by monotonicity of its derivative.
For k selected marks among m of one sign with individual weight
v, \(h_t(kv)\le k h_t(mv)/m\). Thus at each observed g charge
each composite its share of \(h_t(m\lambda)\) over the m
composites and each prime its share over the primes using
\(\lambda-1\). Sum the shares separately by d. The sum of
the positive parts of these 61 totals bounds the correction of
the unknown D. This handles repeated tags even if every prime
and composite inside a five-set is dependent. The largest
possible positive value of tw is \(30(1/8)(1/4)<1\), which
ensures the product factors are positive.

Use the 128 declared tests across both powers with
\(\delta=1/3200\) and the same ten aggregate bounds. This gives
a **separate** simultaneous 95% band, since
\(128/3200+10/1000=.05\). It covers all retentions and all
prices and stakes on this fixed menu under ideal tag sampling.
The refinement was motivated by the first results on these
same panels. Reporting it as independent confirmation or
combining the two bands pointwise at 95% would overstate coverage.

| At 95% retention | C² + 1 | C⁴ + 1 |
| --- | ---: | ---: |
| Active price | 15/256 | 1/32 |
| Deficit upper bound | 405 | 729 |
| Oracle recall ceiling | .970903 | .974985 |
| Direct recall floor | .979014 | .977914 |
| Oracle lift ceiling | 1.022003× | 1.026300× |
| Direct lift floor | 1.030542× | 1.029383× |

For instance use \(1-(.05N^-/32-729)/K^+\) on the quartic
panel. The refined comparison gives strict direct advantage on
\((.923065,.992638)\) and \((.941573,.988525)\), rounded.
Both include 95% and 97%. These statements concern **expected
prime counts** under uniform ties. Outcomes with arbitrary
within-group scores and the prime rates at degree \(2^{21}\)
remain open.

## Cost, checks and reproduction

The original 11-, 12- and 14-bit screen hashes and [independently
proved positive hashes](gfn_discovery_yield42.md#independent-proof)
matched. Direct comparison of powered row and column residues
gave exactly the same additional survivors as a whole-number
gcd against the product of all eligible primes in that band.
All 13,634 primes survived. The SHA-256 digests of the remaining
ordered little-endian uint32 cell indices at the deeper cut are

~~~text
2  5f1aacb0bc379b01d2d47ae91768fd94942b2e803b539398e6a66a979e33e267
4  c0e7f01bc3ad776f3f0551f3930799300290384916b17c1b010490a75f17e11f
~~~

| Final M4 run, CPU seconds | C² + 1 | C⁴ + 1 |
| --- | ---: | ---: |
| Common screen | 1.43690 | .92832 |
| Extra direct screen | .21797 | .13693 |
| Independent extra screen | .21381 | .31705 |
| All label decisions and certificates | 2.54191 | 8.42061 |
| Oracle and finite comparisons | .02055 | .03490 |
| Population bounds | 4.41235 | .68996 |

Let O and B be the expected oracle and direct hits at the
prior quota m. Grant the oracle all knowledge and scoring for
free. Charging the additional screen time S to the direct arm,
with a common constant time t per paid test, the direct arm has
more expected hits per second when \(t>SO/[m(B-O)]\). Omitting
common preparation favors the oracle. The thresholds are 80.64
and 51.65 microseconds. The measured averages over all original
label decisions were 22.05 and 74.91 microseconds. Only the
quartic panel clears the threshold under this sensitivity.
The actual cost of a positive differs from a composite. The
finite oracle's required knowledge itself cost a full census.
This calculation supplies no target-device speedup.

Run [the script](gfn_discovery_multiplier_oracle.py) with the
[pinned offline Python environment](gfn_discovery_prefix42.md#reproduction).
The optional knots flag prints all 61 cumulative job and hit
counts for each power.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_discovery_multiplier_oracle.py --knots
~~~

The first run took 21.22 CPU / 22.14 elapsed seconds, peak
179,306,496 bytes. The final replay including the refinement
used 21.41 CPU / 22.96 elapsed seconds, peak 184,107,008 bytes.
These totals include geometry, preparation and internal checks.
Both runs used one low-priority M4 thread and zero accelerator
or cloud time. The [100-million-digit projection](gfn_discovery_prefix42.md#result-at-matched-odds)
receives zero credit. A useful replacement needs to distinguish
members sharing a multiplier or establish a transferable gain
at another quota after charging selection and verification.
