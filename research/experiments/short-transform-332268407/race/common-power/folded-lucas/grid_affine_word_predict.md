# Do early base-three digits predict a prime?

The best of five early predictors in a first holdout used the digits of
\(3^{u^D}\bmod n\). On a second holdout it selected **180 primes in
4,916 picks** against **177.875 expected** from choosing uniformly in
matched groups. The difference is 0.17 reference standard deviations.
The terminal digits identified a prime in every first-holdout group
containing one. That control requires reaching the end of the calculation.

[Replay](grid_affine_word_predict.py) · [Prize grid](grid_affine_word_bands.md) ·
[Terminal criterion](grid_affine_word_orientation.md) ·
[Which colors an equivalent prime test can produce](grid_affine_word_pixels.md)

## Holdouts by row

Use \(D=16,\ s=8,\ b=2^h u,\ n=1+2^s b^D\) with
\(2^{h-1}<u<2^h\), odd, squarefree and coprime to three.
Screen for prime divisors through 4,096. Within each h, binary length
of n and residue of b modulo three, take consecutive surviving u in
groups of eight. Discard each group's incomplete trailing block before
primality testing. The residue of b fixes the target orientation.
No base or odd row part repeats.

| Role | h | Screened | Survived | Matched | Primes | Blocks with primes |
|---|---:|---:|---:|---:|---:|---:|
| Fit | 17 | 19,924 | 9,792 | 9,656 | 363 | 305 |
| Compare five predictors | 18 | 39,840 | 19,740 | 19,616 | 710 | 629 |
| Confirm the best | 19 | 79,679 | 39,443 | 39,328 | 1,423 | 1,255 |
| Rank the top 55 globally | 20 | 159,360 | 79,027 | 78,912 | 2,626 | 2,343 |

Since \(u^D<2^{Dh+s}\) and \(n=5\bmod12\), the test
\(3^{(n-1)/2}=-1\bmod n\) decides primality by Proth's theorem and
quadratic reciprocity. Every label also passed a check for agreement
with the single prescribed value at exponent \((n-1)/32\). Every
257th label received separate Python modular powering, GMP primality
and direct digit extraction checks.

## Fitting the colors

Write \(A=u^D\). For each exponent e, color the 16 unsigned digits
of \((3^e\bmod n)-1\) in radices \(2b,b,2b,b,\ldots\). The color of
digit v in radix B is \(\lfloor4v/B\rfloor\). Record ordered color
pairs at each of the 15 adjacent positions and eight opposite positions.
The joint model also uses the 16 same-position pairs between each two
successive early checkpoints.

For a training label subtract its block's prime share from its prime
indicator. For each position pair and color combination, sum those
residuals and divide by its training count plus 16. Score each new row
by adding the fitted values, choosing the highest score per block and
breaking ties by smaller u. The five early models use only the first
four checkpoints below. The control trains and scores separately.

| Exponent e | Prime picks out of 2,452 | Relative to uniform | Upper tail |
|---|---:|---:|---:|
| Leading 12 bits of A | 86 | 0.969× | 0.642 |
| Leading half of A, rounding up | 84 | 0.946× | 0.725 |
| A | 99 | 1.115× | 0.131 |
| \(256A\) | 85 | 0.958× | 0.685 |
| Joint | 77 | 0.868× | 0.924 |
| Terminal control \((n-1)/32\) | 629 | 7.087× | — |

A uniform independent pick in each block has success probability equal
to that block's observed prime share. Convolving those Bernoulli laws
gives the reference upper tails, mean 88.75 and standard deviation
8.657. The tails in the table are per predictor, before selecting a
winner. Holding the original fit fixed, the A model alone advanced to
the h=19 range. It achieved **1.012×** there, upper tail **0.444**.
The reference describes random choices on the same labels. It requires
no independence of the primality labels themselves. Choosing one of
eight tests a local ranking signal and caps attainable lift at eight.

## Selecting only 55 tests from a fresh range

At \(h=20\) the same fitted odd-part model ranked all 78,912 labels
together. There was a strict score gap at rank 55. The top 55 contained
**three primes**, with the first at rank 25. A uniform sample without
replacement has mean 1.8303 and probability
\[
 \frac{\sum_{j=3}^{55}\binom{2626}{j}\binom{76286}{55-j}}
      {\binom{78912}{55}}=0.27667\ldots
\]
of selecting at least three. A separate implementation extracted
digits by place value and fitted with integer counts. It reproduced
the gap at the cutoff. FLINT and Python's modular power agreed on
all 55 selected labels. The prime ranks and u values were
\((25,990697),(39,738793),(53,627685)\).
This sample has a much higher prime fraction than the full grid
model. These results give little reason to pay for the odd-part
powers to select finalists.

## Which features can transfer to the full grid?

The reduced cases use much larger u and much smaller D. In particular
the 12-bit stage changes regime. On the full grid the integer
\(3^e\) is smaller than n for **every leading prefix through 27 bits**
of A. Indeed \(3^5<2^8\), and
\[
 (8/5)2^{27}<19(3D/4),\qquad
 W_i=b^i2^{\lceil si/D\rceil}\ge2^{19i},\qquad D=2^{24}.
\]
The value is then independent of the column k for each row. The radix
layout still depends on k. Through 26 bits the same argument gives
\(3^e<W_{D/2}\), so each opposite color pair has a zero upper digit.
At 12 bits, \(3^{4095}<913408^{328}\), leaving at most 328 digits
that can contribute.

For the full grid \(u\ge7\) and \(\lfloor D\log_2 7\rfloor=47099599\).
Even giving all 7,572,086 survivors this shortest odd part, ordinary
binary powering costs 9,480 device-years to reach its halfway prefix
or 18,960 to reach the fitted model's input. This charges 32D bytes
per square at 320 GB/s. Shared powering or a shortcut to the features
would change that cost.

### One year for both ranking and confirmation

Suppose an early filter scans all \(R=7572086\) survivors and
completes F individual tests. Credit the filter for every square
that can be reused in each finalist's test. With the optimistic
[transfer budget](grid_affine_word_bands.md#one-year-budget)
\(B=365.25\cdot86400\cdot320\cdot10^9/(32D)\), even if every
finalist needs only 332,203,999 squares, the average cost per
discarded label must be at most
\[
 (B-332203999F)/(R-F).
\]
The required prime rate in the last column assumes equal independent
chances for the finalists. It is \(1-2^{-1/F}\).

| Finalists | Maximum average squares per discarded label | Required rate for 50% |
|---:|---:|---:|
| 1 | 2,440.23 | 50% |
| 10 | 2,045.38 | 6.697% |
| 20 | 1,606.66 | 3.406% |
| 40 | 729.21 | 1.718% |
| 55 | 71.13 | 1.252% |

If the original 55 highest-probability labels are retained, their
actual lengths take 364.798 days in this model. That leaves an
average of **3.08 squares** per discarded label. A different choice
of finalists, smaller subset to scan or cheaper representation
would require its own cost calculation.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_affine_word_predict.py
~~~
