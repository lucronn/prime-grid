# A fixed ranking rule with correlated errors

On the [300 cubic rows](prime_norm_window_sampler_cubic.md),
four fixed scoring stages would give a conditional one-year
discovery probability above **.52167282** if each keeps 95% of
the remaining primes and the final gate nominates a composite
on at most .005 of rows. The same hard inputs may be misclassified
every time. This replaces the [fresh vote requirement](prime_norm_window_sampler_votes.md)
with conditional rates over the row population. The replay
implements the selection rule and verifies the thresholds.
Finding scores that attain them at the listed costs remains open.

## Selection and calendar

Start with the survivors of the ordinary screen through \(2^{32}\).
Score the remaining positions at each stage, discarding all but
the highest ranks within each row. Break ties by the preceding
order, starting in slot order. A short row keeps all its positions
until it reaches a smaller cap. Run the final pass/fail test once
on the remaining position, if any. Shuffle rows independently of
the scores and try the first three nominations in that order.
Every success requires proof and independent replay.

| Stage | Maximum inputs | Seconds per input | Kept per row | Seconds charged |
| --- | ---: | ---: | ---: | ---: |
| First score | 9,830,100 | .05 | 1,024 | 491,505 |
| Second score | 307,200 | 2 | 32 | 614,400 |
| Third score | 9,600 | 60 | 1 | 576,000 |
| Final gate | 300 | 18,000 | 0 or 1 | 5,400,000 |

The [calendar](prime_norm_window_sampler_spacing.py) reserves
75 days, setup, input, slot handling, transitions, three primary
proofs and one replay. After the full 294,903 seconds for TF32,
7,199,776.88 seconds remain. The four stages consume at most
7,081,905 seconds at these proposed prices. This leaves 117,871.88
seconds for any excess, including training, calibration, sorting,
state movement and handoff. The first charge covers even a grid
where every slot survived. The prices are budgets for future scores.

## Audit the actual shortlists

Fix the model, thresholds and tie procedure before the draw.
Use the same function on each row, with inputs from that row's
pair of starts and independent row randomness if desired. Shared
training data can be fixed first. The rates below must hold for
the fixed rule. Selecting a model or calibrating its cutoff using
all 300 realized rows could destroy the four-wise independence
used here.

Take a uniform slot in an ideal row on the original full box.
Let \(T\) mean its label is prime and \(S_j\) mean it remains
after stage \(j\), with \(S_0\) the TF32 survivor event. Measure
\[
  r_j=\Pr(S_j\mid T,S_{j-1}),\qquad j=1,2,3,4.
\]
The requirement is \(\prod_j r_j\ge.95^4=.81450625\). The
product follows from nested events and the chain rule. The model
allows arbitrary correlations within the row, including between
stages. Evaluating each score separately on the original population
would omit the conditioning on earlier cuts.

All primes survive TF32. At most one slot is nominated per row.
Summing its prime indicators and using the [Dirichlet GRH supply bound](prime_norm_window_sampler_bulk.md)
gives
\[
 \Pr(\text{prime nomination})=
 32767\,\Pr(T)\prod_j r_j
 \ge32767\,\rho\,.95^4>.0028620476>p=.00286204.
\]
The false nomination rate \(f\) counts rows that pass a composite.
One sufficient condition for \(f\le.005\) is a pass probability
of at most .005 **conditional on the third-stage winner being
composite**. For example, accept a nonnegative score of at least
200 if its conditional mean on those selected composites is at
most one. Markov's inequality then gives the required bound.

Selection can spoil a raw score guarantee. On 200 composites,
assign 200 to one uniformly chosen slot and zero elsewhere.
Every original score has mean one. Keeping the maximum and using
the same score for the gate passes a composite every time.
The [first-strike information bound](prime_norm_window_sampler_transcript.md)
also rules out meeting these targets with the listed TF32
observations alone. Additional information about the labels
has to fit the prices.

## How much dependence between rows is tolerable?

For a proposed upper bound \(f\) on the false row rate,
independently thin genuine nominations to marginal \(p\) by
turning some into empty rows. Then turn enough empty rows
into false nominations to bring their marginal up to \(f\).
Both changes can only reduce success for any fixed ordering.
They use independent auxiliary coins per row and preserve the
four-wise law. This gives three abstract symbols with probabilities
\(p,f,1-p-f\).

Given counts \(a,b\) of genuine and false nominations, put
\(k=\min(3,a+b)\). Random order gives success
\(H(a,b)=1-\binom bk/\binom{a+b}k\). Use the
[factorial-moment argument](prime_norm_window_sampler_order.md)
with
\[
 M_{ij}=\binom ai\binom bj,\qquad
 m_{ij}=\binom{300}{i}\binom{300-i}{j}p^i f^j,\qquad i+j\le4 .
\]
For each stored support of 15 count pairs, solve \(Mc=H\)
on that support and check the corresponding polynomial is at
most \(H\) on every count pair. Solving \(M^\top u=m\) gives
nonnegative masses summing to one with \(u^\top H=m^\top c\).
Uniformly permuting the symbols given those counts realizes
the same four-wise marginals by the moment identities. This
makes the gross column sharp for the abstract row law. Actual
arithmetic rows could have additional restrictions.

Subtract \(.002102+2^{-60}\) for the existing execution and
arithmetic allowance and \(10^{-9}\) for the cubic tape, box,
order and quotient errors. The last column instead computes
the same charged probability with fully independent rows by
conditioning on how many rows make nominations. Values round down.

| False row rate bound | Worst gross | After charges | Independent after charges |
| ---: | ---: | ---: | ---: |
| .005000 | .52377482 | .52167282 | .54791141 |
| .006481 | .50211632 | .50001432 | .52813240 |
| .006482 | .50210161 | .49999961 | .52811780 |
| .007000 | .49461606 | .49251406 | .52037374 |

At .007 the four-wise example falls below .50 even before
charging for execution. The boundary between .006481 and
.006482 refers to the charged certificate at the rounded \(p\).

## Validation

The [offline replay](prime_norm_window_sampler_cascade.py) checks
the supply and calendar, three rational certificates on 136,353
count pairs and four exact matching mass distributions. It
compares the selector with a separate full-key ordering on
2,048 synthetic rows with shared errors. The original 8,192
prime flags became 5,828, 2,952, 1,511 and 1,478 after successive
stages. The check reproduced the recall product, counted 467
false nominations and tested the 200 biased selections above.
These small controls validate the calculation and selection code.

Support discovery used rational basis changes starting at the
earlier random-order support. Two initial restricted searches
failed at count pairs \((5,13)\) and \((8,33)\) during the full
check. The stored supports pass the entire triangle. Six
exploratory probes cost 2.38 CPU seconds and 2.69 summed wall
seconds, peak RSS 78,430,208 bytes. Two low-priority offline M4
replays used 1.01 CPU seconds and 1.21 summed wall seconds,
peak RSS 73,187,328 bytes.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_sampler_cascade.py
~~~
