# Held-out bit-flip ranking for the quadratic pool

## Protocol fixed before evaluating labels

Use \(n_{u,t}=1+58(2^u(3073+6t))^2\) from the
[quadratic pool](proth_diffusion_fareypool.md). In each row of
the table take every integer exponent and every label in the
specified block, and sieve through \(2^{17}\). Both test sets
will be ranked and hashed before evaluating either set's prime
labels. The training set is shared between them.

| Split | Exponents \(u\) | First label | Block length |
|---|---|---:|---:|
| Training | 32–47 | 0 | 4,096 |
| First test | 64–79 | \(2^{24}\) | 4,096 |
| Replication | 96–111 | \(2^{25}\) | 4,096 |

Use the [existing bit-flip predictor](proth_diffusion_discrete.md)
with independent flip probability \(1/4\) and the same six exponent
periods \(3,4,5,7,11,13\), applied to \(m=2u+1\).
For each candidate take the weighted fraction of positive training
survivors. A training row at \((v,j)\) has weight
\[
   2^{\#\{p:2u+1\equiv2v+1\bmod p\}}
   3^{12-\operatorname{popcount}((t\bmod4096)\mathbin{\mathrm{xor}}j)} .
\]
The 14 higher label bits give the same factor to every training row
at either test block, so it cancels in the fraction. Sort by exact
fraction descending, then label ascending. Repeat the calculation
with odd label as the planted positive control.

The primary metric is the prime count in the top
\(\lfloor N_u/100\rfloor\) of each exponent's \(N_u\) survivors,
pooled within each test set. Compare it with independent uniform
draws without replacement within exponent, conditioned on the actual
prime totals. Report the upper tail including ties. Require lift above
one and one-sided tail probability below 0.05 in **both** sets before
taking the model forward. Single top pick and mean within-exponent
AUC are secondary. No random fitting or hyperparameter search enters
the protocol. [Replay](proth_diffusion_fareylearn.py)

## Measured results

The top 1% yielded **27 primes against 28.45 expected** in the first
test and **18 against 20.67** in replication. The model failed the
criterion in each test. Training had 19,138 survivors, of which
5,434 were prime.

| Test | Survivors | Primes | Top 1% hits / picks | Uniform mean | Uniform 95% range | Lift | Upper tail | Mean AUC |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| First | 19,256 | 2,948 | 27 / 186 | 28.4472 | 19–38 | 0.9491× | 0.64757 | 0.49119 |
| Replication | 19,075 | 2,166 | 18 / 182 | 20.6664 | 13–29 | 0.8710× | 0.76730 | 0.50157 |

For the first pick per exponent, the two groups gave one prime
each in 16 selections against expectations 2.4506 and 1.8175.
Their upper tails were 0.93018 and 0.85487. All 186 and 182
planted-control picks respectively had odd labels, with both
AUCs equal to one. The uniform ranges are the 2.5% and 97.5%
quantiles of the convolution of hypergeometric laws used by
the ranking replay. The normalizing rates reflect the exact
prime density of each held-out group after sieving.

These runs tested ranking on small integers. The first set spans
188–218 bits and the second 254–284 bits. The
comparison supplies no evidence of faster discovery at the prize
exponent. It measures one fixed predictor over a limited sample,
with a low-bit pattern as a positive control.

## Label and numerical checks

For all groups the odd multiplier \(29(3073+6t)^2\) is below
\(2^{2u+1}\), and \(n_{u,t}=17\bmod24\). Proth's theorem makes
\(3^{(n-1)/2}=-1\bmod n\) sufficient for primality. Quadratic
reciprocity makes it necessary at primes in this class. The replay
checks every 101st result starting at the first against FLINT
primality. It checks 34 sieve entries per exponent by taking a
gcd with the primorial and verifies the diffusion kernel directly
at three labels for each training exponent. All scores fit signed
64-bit integer arithmetic before conversion to exact fractions,
since each total is at most \(16\cdot64\cdot4^{12}=2^{34}\).
A second run verified all 368 selected labels with FLINT and read
the two uniform ranges from the cumulative probabilities.

The protocol through the end of the first section and the Python
replay had the following SHA-256 digests before the results were
appended, respectively.

~~~text
446041f95e01d4899de0c6d127ae9c2aa669cce859a60b434fee2b7ff89f6a3e
d5c84d879fb98ee6e03d49ed0be9876f7926ca2321e1dfa186a42aed447fe0c4
~~~

Each ranking digest receives the exponent, group length and ordered
labels in little-endian unsigned 32-bit integers, with groups in
increasing exponent order. The rows below give prime and planted
rankings for the first test followed by the two replication rankings.

~~~text
db252cf512edb1be71dba99984bd75780f9fc37801f4ecfb55067d078dc04c6b
815aea8461986882bb3e73705f7301106a80d30cf46a562f9487da295c27a465
f1eaed0fcb21cacf3ef6fceaeb016b8a601f4962b504ca42883b1bca2778c5b3
081a0279e346495433dd04ea3b77b54ff112e0080982007055671624e9a12cd7
~~~

## Replay and cost

The main single-thread, low-priority M4 run used 0.1541 internal
CPU seconds for setup and training, 0.3833 for the test sieves
and rankings, and 0.4079 for evaluation. The total was 0.9452
internal CPU seconds, 1.48 wall seconds and 66,125,824 bytes peak
resident memory. The additional selected-label and quantile check
used 0.926 internal CPU seconds and 1.35 wall seconds. GPU and
Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_diffusion_fareylearn.py
~~~
