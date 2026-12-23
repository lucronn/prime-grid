# One large square for many candidate moduli

Two shared squares supplied 14 screening inputs on **seven actual
332,192,839-bit Riesel candidates**. On this Mac, setting up the two
squares took 3.566 seconds. The median additional cost per candidate
was 16.470 ms for the pair. Directly squaring the two roots at the
first candidate took 1.631 seconds. The 99.0× ratio compares marginal
generation times. Including setup, all seven pairs took 3.692 seconds,
about 3.09× faster than extrapolating the first direct pair to seven.
The timings exclude validation and any predictor. [Data](crt_draw.json)
· [Engine](crt_draw.cpp) · [Driver](crt_draw.py)

The output is a question for the [mirror comparison](adjacent_mirror.md)
or [single-square bin predictor](bin_signal.md). The scorer knows the
correct answer from the seed. Using the seed to predict the answer
would make composites pass too. A useful predictor must work from its
own reduced square or pair and the modulus.

## Folding and scoring

Let \(Q=2^m,\ H=2^{m/2},\ n=kQ-1\), with \(m=332192808\).
For a seed \(0\le A<2^{2m+222}\), use \(t=k^2HA\bmod n\).
Squaring gives \(t^2=k^3 A^2\bmod n\). Write
\(A^2=C_0+C_1Q+C_2Q^2+C_3Q^3+C_4Q^4\) in base \(Q\).
The equivalent label is
\[
 ((kC_0+C_1)k+C_2)k+C_3+QC_4 \pmod n
\]
since \(kQ=1\bmod n\). Three passes multiplying by the 31-bit
multiplier suffice. The implementation tiles the passes and folds
the high carry with \(kQ\equiv1\). If the carry is \(qk+r\) with
\(0\le r<k\), its replacement is \(q+rQ\). Here \(q<Q\), since
\(C_4<2^{444}\) and \(m\ge1024\). At most one final subtraction
is needed.

For the hidden scoring value use
\[
 \frac{k^2HA}{n}=\frac{kA}{H}+\frac{A}{H^3}+\frac{A}{H^3n}.
\]
The two leading fractional parts of \(A/H,A/H^3\) are available
from two 192-bit slices of the seed. Truncate each downward. The
omitted contribution is less than \((k+1+2/k)2^{-192}\), since the
last term is below \(2^{192-m/2}\). If both ends of the resulting
interval give the same leading 64 bits, those bits are exact. At a
boundary the engine computes the full root and divides. Folding the
prefix about the midpoint gives \(\lfloor 2^{64}\min(t,n-t)/n\rfloor\)
since odd \(n\) admits no nonzero dyadic tie. The bin answers use its
leading 8 or 16 significant positions out of 63. All seven comparisons
had unequal prefixes. Equal prefixes would require exact comparison.

## What the measurement establishes

The two deterministic GMP random streams are reproducible fixtures.
The [probability proof](crt_cost.md) assumes independent uniform seed
words and controls each pair of candidates by the Chinese remainder
theorem. Seeds of only 32 bits used for timing provide no such guarantee.

The driver checked the archived survivor mask hash. For every generated
label it compared the tiled computation to a separate large-integer
dot product and the root prefix to full reduction and division. The
first modulus additionally used two direct modular squares. Small
controls included 448 arithmetic cases, 196 exact prefix fallbacks
and 1,487,734 draws checking two-modulus histograms.

The median of all 14 single-label times was 8.274 ms. The 1% coverage
[conditional budget](bin_budget.md) allows 13.415 ms per raw draw
when charging ten seconds per shared square. Using that median as a
proxy would leave **5.141 ms** for prediction and overhead. Fourteen
inputs give limited information about sustained throughput. Peak
child memory in the recorded run was 1,412,595,712 bytes.

For the small checks run the command below. Append `--full` to reproduce
the target-width labels and compare them to the stored data.

    rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B crt_draw.py
