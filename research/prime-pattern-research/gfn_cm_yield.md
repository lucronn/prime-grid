# Testing base-three sign products against a matched sieve

## Protocol · December 21, 2026

A [rank check](gfn_cm_base_three.md) on primes rejects
a universal parity identity in 24 signs but does not
measure a possible heuristic saving. Test a single
acceptance bit formed by multiplying one to three of
the same Jacobi signs of \(3^M\pm u3^j\), \(u=1,M\)
and \(0\le j\le5\), with optional reversal according
to \(B\bmod3\). Either orientation can continue. Set
aside no measurement for zero symbols. On any zero
continue the whole input for every rule, including
the baseline. Allow the unfiltered original schedule
to win. The projected upside at composite acceptance
one half and prime recall one is about 17% of the
original arithmetic under the split power.

* Freeze shift four with odd d prime to 3, \(B=16d\),
  \(M=B^{E/2}, N=M^2+1\). Remove perfect powers of d
  to avoid common primitive bases. Train on \(E=16\)
  and \(5\le d<3600\), reusing previously exposed
  data. Hold out **all** \(E=32,\ 3601\le d<18000\)
  for this study. Reserve \(E=64,\ 18001\le d<36000\)
  for a later confirmation only if a rule wins on
  transfer. Each primitive odd part occurs once.
* Trial divide every arm through 65,535 using the
  necessary progression \(q=1\bmod 2E\). Verify
  survivors by prime-order witnesses for every prime
  dividing B or an explicit failure of Fermat at base
  three. If needed use another Fermat witness or a
  deterministic FLINT classification and report the
  count. Cross-check the earlier prime-row digest
  independently and verify the held-out trial list
  by direct integer remainders against the product.
* On exactly the same survivors maximize the ratio
  \(R_p/(C+D u)\) where \(R_p\) is prime recall, u
  is the fraction continued and C,D are the nominal
  shift-four split costs normalized by the original
  arithmetic. Use the [two actual trial schedules](gfn_cm_base_three.md)
  at width seven. Charge every input through the
  checkpoint and every retained one for continuation.
  Include the precomputation already priced. Grant
  free Jacobi work, new protection and recovery. Also
  score on the stress split, the side route and the
  ideal cost \((1+u)/2\). Report the separate rare-prime
  projection using the composite continuation fraction
  in place of u. No independent combination of savings.
* Select one rule on training by the primary score,
  breaking ties by fewest sign factors, lexicographic
  input indices, absence of reversal, then keeping the
  positive product. Report its frozen transfer performance,
  including recall, yield lift, continuation, arithmetic,
  a matched random control and elapsed local costs.
  Also give an explicitly optimistic hindsight maximum
  over the whole rule family in each transfer pricing.
  A chosen rule must beat uniform testing by 1% at both
  nominal and stress, and beat the 99th percentile under
  999 label permutations within the two \(B\bmod3\)
  strata. Use Python Random(20261221515) with sorted
  records. The frozen choice is the only primary test.
  Use the maximum over all rules per permutation to
  challenge the hindsight maximum. Report conditional
  uncertainty without imputing exchangeability across
  distinct exponents. Any positive result needs independent
  implementation and untouched confirmation before use.
* Keep actual finite counts separate from the model.
  Do not apply the small examples' prime rates to a
  100-million-digit candidate, exclude an unresolved
  input or credit the campaign with a gain here.

## Results at the actual witness

The original filtered trial without a sign choice won
on both panels. The best nontrivial choice during
training retained the positive value of
\[
 (-1)^{[B\equiv1\bmod3]}
 \left(\frac{(z-1)(z-M)(z+81M)}N\right),
 \qquad z=3^M\bmod N.
\]
In the [sign order](gfn_cm_base_three.md) the zero-based
indices are 0, 12, 21. With this rule frozen, its
scaled arithmetic cost per discovered prime rose
**64.7086%** on transfer. The best choice after
seeing every transfer label still lost **17.8680%**.

| Panel or choice | Eligible | TF survivors | Proven primes | Continued | Retained primes | Recall | Lift |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Training, E=16 | 1,175 | 444 | 47 | 241 | 39 | .829787 | 1.528737 |
| Transfer, E=32 | 4,771 | 1,793 | 91 | 916 | 46 | .505495 | .989467 |
| Transfer hindsight | 4,771 | 1,793 | 91 | 906 | 64 | .703297 | 1.391844 |

Trial division used 411 and 209 progression primes.
The proof of completeness is the order \(2E\) of B
at each prime divisor. Every remaining composite, 397
in training and 1,702 on transfer, failed the Euler
condition \(3^{(N-1)/2}=-1\bmod N\) required by the
negative Jacobi symbol. This sharpens the planned
Fermat check using the known sign. Every positive row
passed the complete prime-power order certificate.
There were two zero-symbol controls, both on transfer.
The independent check gave d=5161 at sign 8 and
d=17195 at sign 0, with respective gcds 131,713 and
275,201. They continued in every arm. Neither individual
gcd was used for training or ranking.

### Arithmetic per discovery

The costs use a physical shift-four example for arithmetic
and the scaled panels for pass and recall rates. Price
a candidate as one unit under the original schedule.
The speed ratio is recall divided by average work
relative to that schedule, so the original score is 1.
This is the cost per hit on the specified finite panel.
For the rare-prime sensitivity replace the continuation
fraction by the fraction among known composites.

| Model | C | D | Train | Frozen transfer | Frozen rare | Best hindsight | Hindsight rare |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Split | .5000003 | .651025 | .972363 | .607133 | .606996 | .848406 | .855519 |
| Stress | .5000003 | .735201 | .922948 | .577314 | .577175 | .806999 | .814271 |
| Prefix | .7134724 | .497992 | .843469 | .522267 | .522190 | .728724 | .732727 |
| Ideal | .5 | .5 | 1.075695 | .669141 | .669014 | .934428 | .941046 |

The training lift gave a 2.8423% cost increase under the
split pricing. On transfer the same decision spent
.832593 of baseline work per candidate but retained
only 46 of 91 primes. Even the idealized arithmetic
failed in hindsight. The best post-selection rule used
indices 1,4,9 with positive product, with no reversal.
All 9,296 orientations were evaluated under each model.
The independent implementation agreed on the selected
rule, counts, label digests and maxima.

The 999 permutations retained 42 positive labels among
891 records and 49 among 902 in the two mod-three
groups. Under this matched random placement the split
score had median .607133 for the frozen choice, central
95% range .488346 to .739118, and 99th percentile
.752317. The upper-tail p-value with a one-count
correction was .594. After maximizing on every reshuffle
the corresponding numbers were .839193, .812552 to
.885461, .894444 and .308. These are conditional null
ranges with the observed group counts and score masks
fixed. They supply no confidence interval for transfer
to the physical exponent. The E=64 confirmation range
was not opened because neither price criterion passed.

### Reproduction

The [replay](gfn_cm_yield.py) independently computed
all 7,032 symbols on the earlier 293 prime rows by
Euler powering and matched the original row digest.
It labels the new panels before scoring and checks
the full trial division by a product gcd per input.
The SHA-256 values for ascending ASCII d, one space,
prime bit and LF on each survivor were

~~~text
E=16  bba79708ec8ce539038b67eeed4f6308029521cd51b6d3fd61d13d662f565164
E=32  74776a3cbb1b009f313022fd50b23c5409c55fccac8b28813d9f45f8d1fbe2f1
~~~

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_cm_yield.py
~~~

The final run used 1.33 CPU / 1.36 wall seconds on one
M4 thread, peak RSS 52,756,480 bytes. The first run and
library check used 1.46 CPU seconds. The independent
panel checks used 1.06 CPU / 1.47 wall seconds,
peak RSS 53,575,680 bytes. No cloud or GPU work.

Retire these sparse parity products as a selection
strategy on the tested panels. The full 50% estimate
keeps the existing screening, proof, replay and incident
charges. A more promising future rule would exploit
an exact property of the actual prefix before paying
for the separate split or the side accumulator.
