# Diffusion on gaps between sieve survivors

The final replication found **3,831 primes in 46,592 picks**, against
3,830.40 expected from the same sieved groups. Ranking added about
1.3% to the timed CPU cost. The earlier apparent advantage failed
to replicate. The prize-size factor check also gave no advantage.

## Observation and estimator

For each interior survivor, take the seven consecutive gaps to
its left and seven to its right, in increasing position order.
Mark each gap exceeding four positions in the reduced lists
and eight in the prize-size list. The threshold scales with the
approximate doubling of the average gap. Drop the seven survivors
at each end. The score uses no later factor records.

The forward process independently flips each of the 14 bits with
probability \(1/4\). For a code \(z\) the reverse conditional
probability of a prime in the training distribution is

\[
   s(z)=\frac{\sum_{i\ {\rm prime}}3^{14-d(z,x_i)}}
                 {\sum_i3^{14-d(z,x_i)}} ,
\]

where \(x_i\) is the original code of survivor \(i\) and \(d\)
is Hamming distance. The [replay](proth_diffusion_neighborhood.py)
uses a [discrete diffusion transform](proth_diffusion_discrete.py)
to evaluate all 16,384 scores in 14 steps. Score new codes in
decreasing order, breaking ties by lower index. Compare to a
within-exponent random draw, a fit with shuffled training labels,
and a fit for the artificial target that the two immediate gap
bits agree.

## Small numbers with verified answers

Use \(n=1+(6t+5)2^m\), odd \(m\), and 4,096 consecutive t per
window. Sieve through 65,536. The exact label is
\(3^{(n-1)/2}=-1\bmod n\) by Proth's theorem and quadratic
reciprocity, since \(6t+5<2^m\) and \(n=17\bmod24\).
FLINT primality checks cover all picks of all four arms.
Training used 3,194 primes in 19,346 survivors, exponents 115
through 177 and initial t of 19,402,871.

Choose 32 per window. Freeze and hash the selections before
computing evaluation labels for each experiment. The random
expectation sums \(32h/n\) over windows with h primes in n
survivors. One-sided probabilities use the convolution of the
corresponding hypergeometric distributions. Intervals on the
ratio to expectation use 20,000 bootstrap resamples of whole
exponents. Windows at the same exponent stay together.

The initial two blocks use exponents 231–325 and 459–553 and
offsets 47,406,949 and 93,104,557 respectively. Both later runs
use the same 91 exponents, odd values in 181–229 and 327–457,
with separate ranges of t. The five-window run uses the offsets
in CONFIRM_OFFSETS. After seeing those results, the final run
used 16 new offsets \(250147303+10000019j,\ 0\le j<16\).
The score, group size and selection count were fixed. The final
replication criterion was an upper-tail probability below 0.01
and a lower bootstrap endpoint above one.

| Sample | Picks | Prime hits | Uniform expectation | Ratio | 95% bootstrap | Upper tail |
|---|---:|---:|---:|---:|---:|---:|
| First two blocks | 3,072 | 241 | 225.70 | 1.068 | 0.950–1.190 | 0.1458 |
| Five new windows per exponent | 14,560 | 1,267 | 1,208.46 | 1.048 | 0.99993–1.098 | 0.0367 |
| Final 16 windows per exponent | 46,592 | 3,831 | 3,830.40 | 1.00016 | 0.96947–1.02999 | 0.4985 |

The final run started with 883,757 interior survivors, including
72,630 primes. Random selections have a central 95% count range
of 3,718 to 3,943. The single random draw and shuffled-label model
each found 3,790 primes. The artificial-target fit found 46,592
matches in 46,592 selections. Ranking and completing the selected
tests, including the sieve and excluding training and evaluation
controls, cost 5.692 CPU seconds against 5.616 for uniform draws.
The full final replay including all labels and cross-checks took
34.73 CPU seconds. These are measurements on reduced inputs.

## Actual 100-million-digit candidates

Read the [31-bit mask](proth_eta_band31.md) for
\(1+(2+3t)2^{332192807}\) and rank its 5,262,502 interior
survivors. The [later factor archive](proth_eta_band34.md)
eliminates 463,838 of them. These labels measure survival through
another interval of factors. Primality among survivors is unknown.

| Selection | Later composites | Expected | Central 95% random range | Survival ratio |
|---|---:|---:|---:|---:|
| Best 52,625 | 4,670 | 4,638.38 | 4,512–4,766 | 0.99934 |
| Best 47 | 4 | 4.14 | 1–8 | 1.00333 |

The lower-tail probability for the top 1% is 0.691. Ranking
took about 0.065 CPU seconds after loading the mask. The SHA-256
of the selected t values in order as little-endian uint32 is
`b88b35d71a57dcfd7848f369dbeb778e8cc5578007c7ac985e39e15d701f83fa`.
Independent sliding windows, two 128-by-128 kernel matrices,
rational comparison and direct intersection with archived
divisors reproduced the selection and counts. A separate
base-27 Proth test reproduced the first two reduced blocks.

## Limits of a related reverse sampler

All 16,384 codes occur in the prize-size evaluation set. Counts
range from 60 to 628. Any sampler choosing a code then drawing
uniformly within it can raise the probability of any event by
at most \(5262502/60=87708.37\) times compared to uniform sampling.

For a uniform prior on individual survivors and exact reversal
of the bit flips, starting at any terminal code z gives individual
posterior mass
\(3^{14-d(x_i,z)}/\sum_j3^{14-d(x_j,z)}\).
The minimum denominator over z is 48,058,071,202, so the maximum
ratio to uniform is \(5262502\cdot3^{14}/48058071202<523.75\).
More forward steps make the posterior a mixture of the one-step
posteriors. These bounds concern the specified sampling rules.
The sorted experiment above uses a deterministic index tie break
and is evaluated from its actual picks.

## Replay

Run the following command from this directory, first as written,
then with `--confirm` and `--repeat` separately for the larger sets.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_diffusion_neighborhood.py
~~~
