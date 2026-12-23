# Can certified ancestors select unusually fertile prime extensions?

## Protocol · December 21, 2026

Try an adaptive tree of partial certificates. Given a certified
parent P, choose \(N=2aP+1\) with \(2a<P\). The parent's proof
can be shared by many siblings. A prime N has a short description
of what remains to be proved, and a priori its correlations with
the ancestor primes might concentrate the final search. Investigate
two versions of that prediction.

* Condition an affine prime-tuple model on a common sieve and then
  on successful ancestor tests and failure disclosures. Allow
  choices of the next extension based on the whole history. Try
  to bound the residual multiplier from all local correlations,
  including adaptive prefixes and multiple seeds. Grant \(10^9\)
  earlier observations before a fresh leaf. Test the bound by
  enumerating hidden residues and adaptive transcripts in tiny
  models. Require a negative control showing why previously
  queried proportional forms must be excluded. Compare common
  sieve depths 46 and 79 bits. Price a full terminal power and
  an independent replay at an explicitly assumed T4 rate, granting
  all lower levels and candidate supply for free in the ceiling.
* On concrete chains let \(x,P=2x+s\) be verified primes and
  \(128\le a<256\). Use every odd x in the first 4,096 integers
  from \(2^b\). Take \((b,s)=(14,1)\) for development, then
  \((17,1)\) and \((20,-1)\) as distinct holdouts. Give all
  arms the same sieve through 13. Rank by the exact relative
  residual local factor
  \(\prod_{p>13,\ p\mid a(2sa+1)}(p-2)/(p-3)\).
  Break ties in ascending order of \((79a+61x)\bmod257\).
  Score the first quarter rounded down within each parent. Verify
  all survivor labels by trial division and independently by
  Pocklington or a compositeness witness. Keep entire parents
  together. Use the parent-conditioned random expectation and
  999 within-parent label shuffles, with a cluster interval by
  parent resampling. Also try the same budget after direct
  sieving through 511, the largest possible exceptional index,
  taking survivors in tie order. Charge actual work for the
  extra sieve. Require at least 1.10× yield against random
  ranking and a one-sided shuffle probability at most .025 on
  both holdouts before treating a miniature effect as replicated.
  A useful predictor must also beat the additional direct sieve
  after costs. Report recall and uncertainty. No training,
  physical target labels or GPU use.

The [earlier fixed-set query bound](gfn_wave_queries.md) uses a
specified generalized Fermat population. The present question
allows an adaptively created affine population with a different
local model. The [affine root collision estimate](prime_cache.md)
motivates controlling the size of each determinant.

## Conditional bound for an adaptive certificate tree

Work with finitely many primes \(r>B\). In each column take a
uniform vector \(u_r\) over \(\mathbb F_r\), independent across
columns. Its coordinates represent common seeds shared by all
queries. Public inputs include the common sieve. A form is a
nonconstant primitive integer affine expression in those seeds,
all coefficients including the constant bounded in absolute value
by \(H=10^{100000020}\). Adaptive choices can use public inputs,
earlier reports and independent randomness. The vectors stay
hidden except for the reports described below. This restriction
isolates the local correlations in a singular product. Actual
integers can have additional visible structure.

Each form tests a specified list of columns for nonvanishing,
stopping at the first zero. A failure discloses the column and
*its entire vector*. A successful prefix discloses only the
avoided hyperplanes. We can include full successes and failures
by appending an independent terminal coin for each form. For a
terminal target with ordinary gate survival
\(G=\prod_r(1-1/r)\) over its list, choose \(G\ge p_*\) and
coin probability \(p_*/G\), where
\[
 M(x)=\prod_{r\le x}(1-1/r)^{-1},\qquad
 p_*=\frac{M(B)}{99\,999\,999\log 10}.
\]
This is an optimistic calibration at the smallest eligible
magnitude. Other ancestors may have their own lists and coin
probabilities. Prefixes and sign or scale copies of a terminal
target count as touching it at the first query.

Fix a history of at most \(t\) earlier queries, refining any
coarser reports to the information above. Condition on the
policy's random choices. The realized queries are then fixed.
Each disclosed column is known, and every other column is
independently uniform off a union of at most \(t\) prior zero
sets. This follows by intersecting the separate constraints for
each realized response, including any terminal coins. Averaging
the bounds below recovers a policy with coarser feedback.

Consider a fresh form \(F\) nonproportional over \(\mathbb Q\)
to all earlier forms. Choose one nonzero slope of \(F\), and
for each earlier form choose a nonzero two-by-two minor with
\(F\) in the augmented coefficient matrix. The sum of logs of
the distinct primes dividing these chosen integers is at most
\[
 W=\log H+t\log(2H^2).
\]
At a prime outside these exceptions and the disclosed columns,
\(F=0\) has probability \(1/r\) before the exclusions. Its
intersection with any previous zero set has probability at
most \(1/r^2\), since the two affine equations are either
inconsistent or independent. Subtracting the union of these
intersections and conditioning on a set of mass at most one
gives a hit probability at least \(1/r-t/r^2\). In one
dimension the intersections are empty. Thus the relative
survival multiplier is at most \(1+t/[r(r-1)]\), or at most
one for one seed. Any exceptional or disclosed prime costs
at most \(r/(r-1)\).

Give every prime up to \(Y=\max(B,\lceil W\rceil)\) the
maximal multiplier. Above Y there are at most \(W/\log Y\)
exceptional primes and \(t\) disclosed columns. Each log
multiplier is at most \(1/Y\) there for those two sets. All
other primes together contribute at most
\(t\sum_{n>Y}1/[n(n-1)]=t/Y\). Hence
\[
 \Pr(F\ \text{passes}\mid\text{history})
 \le p_*\,\frac{M(Y)}{M(B)}
        \exp\left(\frac{W/\log Y+2t}{Y}\right).
\]
The multiplier also applies to pure gate survival relative to
G. For \(Y>B\) bound the product ratio by
\((\log Y+1/(2\log Y))/(\log B-1/(2\log B))\) using
[Rosser–Schoenfeld, Theorem 8](https://doi.org/10.1215/ijm/1255631807).
For \(Y=B\) use exactly one. Use the same product upper bound
at B to price \(p_*\). The code uses 50-digit decimal arithmetic.

## Exact checks and sensitivity

With four adaptive levels, query the first seed, then maximize
the exact conditional per-form survival probability, breaking
ties lexicographically. Enumerating the full product space
independently of the column formula gave the following checks
of all remaining forms at each reached history.

| Seeds | Columns | Worlds | Histories | Checks | Conditional probability one | Strict upper bounds |
| ---: | --- | ---: | ---: | ---: | ---: | ---: |
| 1 | 5, 7, 11 | 385 | 35 | 160 | 12 | 133 |
| 2 | 5, 7 | 1,225 | 185 | 1,379 | 640 | 729 |

Every factorized probability matched the enumeration and met
the cap. Repeating the first form on its survivor branch gives
probability one. Incorrectly applying the generic fresh-form
bound gives less than one in both cases.

At \(t=30\) the multipliers are below 1.000006261 and
\(1+4.3\,10^{-16}\) for 46 and 79 bits respectively.
For a whole campaign allow a billion previous observations
at each decision, including earlier terminal attempts. If
each fresh target has conditional probability at most \(h\),
the chance by J first touches is at most \(1-(1-h)^J\) by
conditioning on failure so far. This calculation allows
dependence between leaves. The prices below assume paid,
full-length terminal tests with no cheaper previews of those
same forms. If a preview of a terminal form is available,
the probability bound counts its first touch and the
conversion from touches to paid tests must be redone.

| Common sieve B | Gain cap, rounded up | h, rounded up | Chance in 13 attempts, at most | Minimum attempts for 50% | T4-years with one replay, approximate |
| --- | ---: | ---: | ---: | ---: | ---: |
| \(2^{46}\) | 1.308356247 | \(3.228411\,10^{-7}\) | 0.000420% | 2,147,023 | 146,454.97 |
| \(2^{79}\) | 1.000000014 | \(4.236341\,10^{-7}\) | 0.000551% | 1,636,193 | 111,609.72 |

These are favorable lower limits inside the specified model.
A positive addition chain for the full Fermat power \(N-1\)
needs at least 332,192,806 products by repeated doubling of
the maximum possible exponent. Charge each at the
[borrowed GFN price](gfn_wave_queries.md) of
0.00648008869930816857 s, giving 0.068213009 T4-years per
attempt. Reserve one such replay to verify the winner,
allowing 13 attempts per T4-year. Grant all candidate
generation, ancestor certificates, common sieving, extra
witness or gcd work, training, inference, memory, retries
and every other expense for free in this sensitivity. The
price transfer, access to enough screened extensions, and
target-scale probability calibration are all assumptions.
No target-scale parent was built. A shorter terminal test or
different arithmetic changes this conversion.

## Measured miniature chains

For \(r>13\), conditioning on both ancestors crossing the
column removes two residues \(0,-s/2\) of x. A terminal
extension removes one further residue except when \(r\)
divides \(a(2sa+1)\), when it removes none. The ordinary
conditional survival is \((r-3)/(r-2)\), proving the
relative score in the protocol. All exceptional primes
are at most 511 here. The code directly checks the residue
counts at nine primes for every multiplier in each panel.
A direct sieve through 511 can already decide every such
local event.

| b, s | Parents | Survivors through 13 | Primes | Slots | Random expected | Ranked | Lift with parent 95% interval | Recall | Shuffle p | Direct through 511 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 14, + | 51 | 2,517 | 809 | 613 | 197.17 | 215 | 1.090 (1.000–1.193) | 26.6% | .045 | 430 |
| 17, + | 35 | 1,736 | 512 | 422 | 124.27 | 127 | 1.022 (0.884–1.182) | 24.8% | .375 | 256 |
| 20, − | 23 | 1,133 | 309 | 275 | 75.08 | 89 | 1.185 (0.984–1.361) | 28.8% | .024 | 162 |

The first holdout fails both replication thresholds.
The second passes in isolation, with a wide interval over
23 parents. The preregistered conjunction fails. No other
feature or cutoff was selected. Different multiplier sizes
can also change the log-density within a parent. Treat the
randomization p-values as diagnostics under exchangeable
labels there. Bootstrap percentiles use 999 whole-parent
resamples. All terminal integers were distinct across and
within panels. Each ancestor was checked by trial division.
For \(N=2aP+1\), \(P^2>N\), a witness w certifies primality
when \(w^{N-1}=1\bmod N\) and
\(\gcd(w^{2a}-1,N)=1\) by Pocklington's theorem. Each label
was decided using the first witness, 2, and independently
matched trial division. No training used terminal labels.

Run `rtk proxy /usr/bin/time -l nice -n 19 python3 -B gfn_discovery_ladder.py`
to preserve the exact numerical output and resource counts.
On an Apple M4, Python 3.14.6, the timed run used 0.40 s
wall, 0.38 s user, 0.01 s system and 20,955,136 bytes peak
RSS. The initial pilot with combined feature and validation
timing took 0.42 s wall and 20,807,680 bytes peak RSS.
The second run added separate timed replays of each arm and
confirmed unchanged selections, probabilities and labels.
No GPU or cloud compute was used.

| b | Extra divisions | Common setup ms | Feature ms | Ranking ms | Extra sieve ms | Ranked / direct tests ms | Ranked / direct total ms |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 14 | 131,204 | 2.327 | .644 | 4.076 | 3.136 | .506 / .506 | 7.553 / 5.969 |
| 17 | 91,470 | 2.152 | .652 | 2.822 | 2.186 | .369 / .370 | 5.995 / 4.708 |
| 20 | 59,012 | 2.655 | .678 | 1.852 | 1.423 | .255 / .254 | 5.440 / 4.332 |

Totals include ancestor generation, screening and the
selected terminal proofs or rejections. All-panel audits
added 26.099 ms for local residue checks, 4.712 ms for
terminal proof labels and 51.806 ms for trial verification.
These small CPU timings describe a single run. Direct
sieving filled every parent's budget, yielded more primes
and took less time in both holdouts. The model was checked
against exact small worlds and the labels by two methods.
It lacks independent physical validation at target scale.
Credit zero discovery savings. Reopen the affine route if a
cheap observable beyond these local reports predicts a fresh
terminal success after matching the extra direct sieve.
