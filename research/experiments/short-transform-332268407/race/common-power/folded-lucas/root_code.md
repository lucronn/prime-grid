# Choosing the last five root-sign probes adaptively

At **69% independent sign accuracy on a prime**, a 16-call decoder
achieves a modeled **53.44619% pass rate** with a composite ceiling
of **53.125001%**. Using consecutive multipliers in the same model
gives 52.67791%. The gap is small. At 75% sign accuracy, eight bins
give a much larger gap of 10.86148 percentage points.
[Policy construction and checks](root_code.py) · [Exact scores](root_code.json)

The assumption is a binary symmetric channel on the queried signs
on each prime, conditional on the hidden root. A predictor with only
a marginal accuracy measurement can have correlated errors. Finding
an inexpensive predictor that supplies this channel remains open.

If repeated calls on the very same label also have fresh independent
noise, a simpler two-bin rule suffices. Take the majority of 15 calls
at \(j=1\). With 60% accuracy it passes on primes with probability
\(\sum_{i=8}^{15}\binom{15}i 0.6^i0.4^{15-i}=78.68968\%\) to the
shown precision, above the two-bin ceiling of 75.000001%. The schedules
in the table use distinct labels on every nonzero prime root.

| Sign accuracy | Calls | Bins | Consecutive pass | Adaptive pass | Composite ceiling |
|---:|---:|---:|---:|---:|---:|
| 75% | 12 | 4 | 67.22612% | 68.76347% | 62.500001% |
| 75% | 14 | 8 | 64.05929% | 65.23391% | 56.250001% |
| 75% | 16 | 8 | 65.53193% | 67.11148% | 56.250001% |
| 72% | 14 | 16 | 55.28808% | 56.34157% | 53.125001% |
| 70% | 16 | 16 | 53.72973% | 54.66552% | 53.125001% |
| 69% | 16 | 16 | 52.67791% | 53.44619% | 53.125001% |
| 65% | 16 | 16 | 50.39475% | 50.57860% | 53.125001% |
| 60% | 16 | 16 | 50.00027% | 50.00134% | 53.125001% |

## Decisions and score

For uniform \(t\bmod n\), let \(x=2\|t/n\|\) and \(z=t^2\bmod n\).
At multiplier \(j\), supply the predictor with \(n,j^2z\bmod n\)
to estimate the sign of \(\cos(\pi j x)\). The decoder sees only
the responses. For a budget of \(q\) calls, ask \(j=1,\ldots,q-5\)
in order, then choose five distinct multipliers adaptively from
\(\{q-4,\ldots,q+3\}\). In the 69% example the first adaptive call
uses all eight options across the 2,048 possible prefix transcripts.
It calls 12 on 1,358 transcripts and skips it at that step on 690.

The target is bin \(\lfloor Kx\rfloor\). Reporting bin \(i\) gives
the distance estimate \((2i+1)/(4K)\) with tolerance \(1/(4K)\).
Score \(+1\) for the correct bin, \(-1\) for another, zero for
abstaining. For a binary pass, accept a correct answer and use a
fair independent coin on abstention. Thus a mean score \(s\)
gives pass rate \((1+s)/2\). At 69% the adaptive policy answers
23.83301% of trials with 64.45975% conditional precision.

On a composite from the [sieved Riesel list](paired_band.md), take
the paired roots \(t,ht\) in the [bin argument](bin_tolerance.md#exact-composite-bound).
They have the same square and hence can have exactly the same
transcript by using common coins. Their average score is at most
zero when the bins differ, at most one when the bins match. The
collision bound there gives composite pass probability at most
\(1/2+1/(2K)+10^{-8}\). This holds with arbitrary composite errors
and with every adaptive decision.

## Constructing and checking the policy

Cut \([0,1]\) at the bin boundaries and every
\((2i+1)/(2j)\) in range. For 16 calls the 19 available multipliers
give 158 intervals in the adaptive runs. Within each interval the
entire true sign vector and the target bin are constant. Assign each
interval its exact length as prior mass. For each transcript, multiply
by the bit likelihoods along the actual path.

Let \(m_i\) be the joint mass of a transcript and bin \(i\), and
\(m=\sum_i m_i\). The best terminal contribution to the score is
\(\max(0,2\max_i m_i-m)\). Return the maximizing bin if it beats
abstention. For each unused multiplier add the two child contributions
and choose the largest sum, working backwards for five levels. The
order of already observed multipliers drops out of the likelihood,
so different paths can share a calculation. The static comparison
uses exactly the same terminal rule with all \(q\) consecutive probes.

Floating-point arithmetic selects the actions. The replay then fixes
the policy and counts all paths with integer interval widths and
rational arithmetic. For every interval and transcript, \(e\) actual
bit errors contribute likelihood \(p^{q-e}(1-p)^e\) at sign accuracy
\(p\). The replay verifies that each read depends only on earlier
responses and that no multiplier repeats. A separate direct modular
simulation at \(n=383\) checks all 24,512 root and error-mask pairs
for a six-call tree against the interval counts on that finite grid.

For a prime on the full block the folded grid assigns mass within
\(4/n\) of each interval length, by counting points on its two arcs.
The error in mean score is below \(640/n\) including the exceptional
zero root. For a nonzero root the distinct positive multipliers at
most 19 always give distinct queried squares. The recorded probabilities
refer to the continuous prior, with table entries rounded.

    rtk proxy nice -n 19 python3 -B root_code.py
