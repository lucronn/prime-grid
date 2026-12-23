# Can learned diffusion rank Proth primes after sieving?

The classifier found 571 primes in 3,982 held-out picks. Uniform sampling within the same sieved exponent groups would yield 562.12 on average, with a standard deviation of 20.83. The difference was 0.43 standard deviations. This experiment gives no reliable evidence of a ranking advantage.

## Design fixed before measurement

For each odd exponent \(m\), form \(N=1+(6t+5)2^m\) for \(0\le t<8192\). Train on odd exponents 63 through 125, skip 127 through 157, and test on odd exponents 159 through 221. This gives 32 groups and 262,144 raw candidates per partition. The multiplier is odd, so the power of two dividing \(N-1\) identifies the exponent uniquely. The label range repeats across groups but every integer occurs once.

Remove candidates divisible by primes through 65,536 in both partitions. Every candidate is 17 modulo 24, so the sieve starts at 5. For each prime \(p\) mark the unique residue \(t = -(1+5\cdot 2^m)(6\cdot 2^m)^{-1}\pmod p\). Check boundary labels and every 257th survivor against a gcd with the primorial.

The exact target is \(3^{(N-1)/2}\equiv -1\pmod N\). Sufficiency follows from Proth's theorem because \(6t+5<2^m\). Necessity for prime \(N\) follows from Euler's criterion since \(N\equiv 5\pmod {12}\) gives \((3/N)=-1\). Each group's first and every 101st survivor also received a FLINT primality check. All checks agreed.

## Model and scoring

The 23 clean coordinates are 13 signed bits of \(t\) and 10 Legendre symbols of \(N\) modulo primes from 5 through 37. Condition the network on sine and cosine of exponent phases with periods 3, 4, 5, 7, 11 and 13, a binary class sign, and a four-way timestep. The training target is the Gaussian noise used in the forward diffusion

\[
z=\sqrt{\bar\alpha} x + \sqrt{1-\bar\alpha}\,\epsilon,
\qquad \bar\alpha\in\{0.95,0.70,0.35,0.05\},\quad \epsilon\sim\mathcal N(0,I).
\]

The denoiser adds a learned residual with one 32-unit tanh hidden layer to \(\sqrt{1-\bar\alpha}\,z\). Use float64, Adam with learning rate 0.003 and balanced 256-row batches sampled with replacement for eight nominal passes, 1,248 updates. Seed 20261217 produces separate streams for training, scoring and bootstrap resampling.

Evaluate both proposed classes on the same four noise draws per timestep. Rank by composite minus prime mean squared noise prediction error, highest first. Take the top \(\lfloor n_m/10\rfloor\) of each exponent's \(n_m\) survivors. Freeze every ranking and hash the selected labels before computing any held-out primality results. The run used one seed and the prespecified score direction.

## Results

| Quantity | Measured value |
| --- | ---: |
| Training survivors, primes | 39,739 · 10,749 |
| Held-out survivors, primes | 39,988 · 5,645 |
| Selected candidates, primes | 3,982 · 571 |
| Selected prime fraction | 14.3395% |
| Matched uniform expectation | 14.1164% |
| Enrichment, 95% bootstrap interval | 1.01581× [0.95749, 1.07477] |
| One-sided conditional probability of at least 571 hits under uniform sampling | 0.34228 |
| Mean within-exponent ROC AUC, 95% bootstrap interval | 0.49690 [0.49104, 0.50241] |
| Held-out true-class noise MSE | 0.50618 |

For each exponent with \(h_m\) primes and \(k_m\) selected survivors, a uniform draw without replacement has expected count \(k_m h_m/n_m\). Convolving the 32 hypergeometric probability mass functions gives the conditional tail probability above. Enrichment divides total observed hits by total expected hits. The intervals use 20,000 percentile bootstrap resamples of whole held-out exponents and assume those groups are representative. The AUC averages groups equally.

The linear noise predictor alone has expected mean squared error \(\operatorname{mean}(\bar\alpha)=0.5125\) for the signed features. The learned denoiser reduced that error by about 1.23%. Learning how the inputs are distributed can reduce denoising error even when the class ranking is near chance.

On these data, even 3,982 successes would cap the primary metric at 7.08×. In a much sparser pool a fixed top tenth can concentrate the prime rate by at most about 10× if every prime falls inside it. A search targeting 110,000× would need evidence deep in a much smaller fraction of survivors or an independent reduction in test cost. This measurement concerns small integers at one sieve depth. It supplies no prize-scale speedup estimate.

## Positive control

After the primality run, a separate fit used seed 20261218 with the target set to the low bit of \(t\). Odd labels have first input coordinate +1, so the model has a visible, nearly balanced signal. The split, sieve, architecture, training schedule and scoring rule stayed fixed. The prime run received no tuning from this check.

Training had 19,866 odd labels among 39,739 survivors. Testing had 19,989 among 39,988. All 3,982 top picks were odd, against 1,990.51 expected. The mean within-exponent AUC was 1.000 and enrichment was 2.00050× [1.98938, 2.01160]. This confirms that the classifier can recover the planted bit with the intended score direction. Weak or complex arithmetic signals could still escape this architecture.

The all-success probability under uniform draws underflowed in float64. The script now prints its base-10 logarithm by summing the logs of \(\binom{h_m}{k_m}/\binom{n_m}{k_m}\). An independent calculation with sequential without-replacement probabilities confirmed \(-1294.46449\). The change only affects reporting of perfect selections.

## Reproduction

Run from this file's directory with the cached offline packages.

```sh
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_diffusion_model.py
```

The Apple M4 run used one low-priority CPU thread. Training took 0.760 CPU seconds and scoring took 0.997 CPU seconds, about 24.9 microseconds per held-out survivor. Total time inside the run function was 3.085 CPU seconds and 6.751 elapsed seconds. The experiment used zero Colab or GPU time.

The SHA-256 of the selected labels was `e1b5020af4ea87dad0c324fd21326b66c738651ee8b0431901bc38742523bea6`. For each exponent in increasing order, the digest received the exponent, number of picks and sorted picks as little-endian unsigned 16-bit integers. Numeric backend differences can affect close ranks.

Append `--positive-control` to the command for the planted-bit experiment. Its selected-label digest was `a95e135f45137ab5019d57ca8fe3ca2c80d06f898d69536b843c56f71971220d`. It used 2.910 CPU seconds over 22.61 elapsed seconds.
