# Denoising independent errors in batch answers

## Protocol fixed before computing the code performance

Use the [three-round procedure](proth_diffusion_fareyrounds.md) with
twelve final guesses. Model every binary answer as passing through
four equal independent bit-flip diffusion steps, ending at 5% error
probability. Use the first two answers directly. Encode each group
index for the last round by appending sixteen linear parity bits
to its eighteen bits. Form all 34 subset questions independently
on the underlying labels. The extra entries on input bit \(j\) are
the first two bytes of SHA-256 of the ASCII string
**prime-batch-v1-** followed by the decimal expansion of \(j\)
without leading zeros, interpreted little-endian for \(0\le j<18\).
Use exactly this code. Recover the most likely clean codeword
under a uniform group prior. Verify by a second calculation.

Compare with 20 uncoded answers. Require a lower bound above 50%
across the assumed mean range 1.5–2.2 after the raw error allowance.
Separately test errors shared across all measurements of one label.
This is a synthetic noise experiment. No answer source at prize
size is assumed validated. [Replay](proth_diffusion_fareydenoise.py)

## Results

The coded decoder restored the correct group word in **3,713 of
4,096** four-step trials. Exact enumeration gives **91.03455%**
recovery probability for that word. The first accounting of the
two routing bits missed the lower-end target. A sharper accounting
of the same frozen procedure gives a modeled lower bound of
**50.12464%** across the range. The model requires 36 separately
measured answers with independent noise. Errors made before coding
escaped detection in **56 of 56** single-label controls.

| Mean supply | 20 bits, correct routing required | 36 bits, correct routing required | 20 bits, counting all singleton routes | 36 bits, counting all singleton routes |
|---:|---:|---:|---:|---:|
| 1.5 | 21.4529% | 49.1664% | 21.8710% | 50.1246% |
| 1.78825 | 22.9674% | 52.6374% | 23.4794% | 53.8108% |
| 2.2 | 24.4775% | 56.0982% | 25.1097% | 57.5471% |

All columns are lower bounds rounded to the displayed precision.
There is also an [upper bound for any twenty adaptive answers](proth_diffusion_fareynoisecap.md).
At the central rate, independent errors of 1.542% or more already
preclude 50% with twelve guesses. The extra sixteen measurements
in the coded version carry the redundancy.

## Forward diffusion and exact posterior mode

With independent flips at rate \((1-0.9^{1/4})/2\) per step,
four steps have final flip probability \(f=1/20\).
Let \(P\) be the frozen 16 by 18 binary matrix. Give group \(g\)
the word \(c(g)=(g,Pg)\). XOR over a block of contributors
commutes with this encoding. A genuine singleton in a selected
quarter has uniform group index under the independent prime
model since routing uses only counts modulo two. Noise in the
last 34 answers is independent of the selected quarter.

The flipped observation \(y=c(g)+z\) has likelihood proportional
to \(19^{34-|z|}\), where \(|z|\) is Hamming weight. Thus the
posterior mode subtracts a minimum-weight error vector whose
syndrome \([P\ I]z\) equals \([P\ I]y\). Equivalently the reverse
inference integrates all four noise steps. With a fixed tie rule,
one error per syndrome is corrected for every sent word.

To get minimum weights, start with zero at syndrome zero, infinity
elsewhere. On adding column \(h\) replace the cost at \(s\) by
the minimum of its previous value and one plus the previous value
at \(s+h\). Store the corresponding flip mask. The final counts
by distance zero through six were
\[
 (1,\ 33,\ 528,\ 5317,\ 28708,\ 30361,\ 588).
\]
Columns 7 and 33 coincide, using zero-based indices. A single-bit
error at one of those locations is ambiguous. With \(a_j\) the
counts, the exact success probability is
\[
 D=\sum_j a_j19^{34-j}/20^{34}
  =0.91034547946400889578\ldots .
\]
This is ordinary binary error correction expressed as a reverse
diffusion calculation. The noise law and finite code permit exact
posterior inference without fitting a network.

## Routing probabilities

Use the notation of the [three-round analysis](proth_diffusion_fareyrounds.md),
\(m=12\cdot2^{18}\), \(W=mp(1-p)^{m-1}\), \(x=E(m)\),
\(z=1-2f\), \(h=f+zx\), \(H=f+zE(2m)\), \(q=1-f\).
The first calculation kept only correct routing and counted
\(q^2 W(1+x+2x^3)\) before the final readout.

After seeing that calculation, we counted every selected singleton
on the original decoder. Conditional on a given block having one
prime, its chance of selection is

| Block | Probability |
|---|---|
| A | \(qh\) |
| B | \(xq^2+(1-x)f^2\) |
| C | \(Hq\) |
| D | \(Hh\) |

For instance if B has one prime and A has an odd count, two
flips correctly select B. Summing the four disjoint events gives
\[
 W G_z(x),\qquad G_z(x)=1+z^2x+2z(1-z)x^2+2z^2x^3 .
\]
For \(0\le z\le1\), this polynomial is a convex combination
of \(1+x+2x^3,\ 1+x^2,\ 1\) with weights
\(z^2,2z(1-z),(1-z)^2\). Each has logarithmic derivative at
most two in \(x\). The earlier monotonicity proof thus applies
and the worst rate is \(1.5/N\). The last two columns in the
results multiply the selected-singleton probability by \(q^{18}\)
or \(D\), then subtract \(F(4m)=5.1100152790\cdot10^{-7}\)
for raw errors under the earlier square-factor assumptions.

## The location of the errors matters

If the noisy quantity is each candidate's bit and that noisy
estimate is reused, any error pattern changes the clean codeword
to another codeword or leaves it fixed. Its syndrome is always
zero. Even locally calculating the last sixteen answers from the
first eighteen noisy ones has this defect. The calculation requires
new measurements of the underlying subsets.

If independent mistakes occur separately on each input term of
a parity and are redrawn for each question, \(L\) terms give
error \([1-(1-2\delta)^L]/2\) at per-term error \(\delta\).
For the \(L=m/2\) labels of a typical final bit, attaining 5%
requires \(\delta\le3.34933\cdot10^{-8}\). The first query
has four times as many terms.

For another comparison assume each independent prime indicator
has one independent binary prediction with sensitivity \(s\)
and false-positive rate \(a\le s\), without other evidence.
Even observing every prediction directly, each positive has
posterior \(ps/[ps+(1-p)a]\). Independent posteriors imply
a necessary condition to reach 50% in twelve tests,
\[
 \frac a s\le\frac{p(1-\theta)}{(1-p)\theta}
      =1.89433024\cdot10^{-6}\ \text{approximately},
 \qquad \theta=1-2^{-1/12},\quad s>0 .
\]
This bound grants an unlimited supply of positive predictions.
It applies to that binary channel, independently of decoding.

## Reproduction and cost

The four-step test used the direct arithmetic raw contributions
from 56 reduced inputs assigned random 18-bit group indices.
For 16 noisy observations the replay searched all 262,144 valid
words and verified the selected distance. Independently enumerating
842,312 error subsets reproduced all 65,536 minimum weights.
A second check enumerated all \(3^4\) patterns of even, singleton
and other odd counts and all four routing errors at each of three
rates. Both procedures gave the table above.

The final low-priority M4 run took 0.0580 CPU seconds for the
table and 0.4932 internal CPU seconds overall, 1.43 elapsed
and 66,781,184 peak resident bytes. The separate enumerations
took 0.2236 and 0.0011 internal CPU seconds, with peak resident
memory at most 18,890,752 bytes. Development and the first
accounting were additional. All used one thread and zero GPU
or Colab time.

The twelve-test year allows 1,635,000 T4 seconds for all overhead
under the current timing assumptions, averaging 45,416.67 seconds
per answer if charged individually. The fast part measured here
is decoding. Producing those answers from the actual candidates
with the required accuracy and cost remains open.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_diffusion_fareydenoise.py
~~~
