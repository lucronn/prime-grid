# Certified exclusions through 30 bits and two deterministic screens

Of the [5,826,647 clean labels](proth_eta.md), **388,321** have a
prime divisor between \(2^{28}\) and \(2^{30}\). This removes **6.6646%**
of the list, leaving **5,438,326** for further research. The stored
witnesses also give exact zeros for some of the prize-size coefficients.
All those zeros occur at positions already removed by the factors.

[Replay](proth_eta_band.py) · [Native sieve](proth_eta.cpp) ·
[Factor records](proth_eta_band.u32le) · [Original mask](proth_eta.bits)

## Accounting for all 67,108,864 labels

Let \(m=332192807,\ h_t=2+3t,\ n_t=1+2^m h_t,\ 0\le t<2^{26}\).
The extension runs on all 5,827,164 survivors of the original trial
sieve, including the 517 previously set aside.

| Disjoint outcome | Positions |
|---|---:|
| Trial factor through \(2^{28}\) | 61,281,700 |
| Previously clean, first new factor 29 bits | 200,504 |
| Previously clean, first new factor 30 bits | 187,817 |
| Previously set aside, now with a trial factor | 32 |
| Remaining algebraic factor at label 1,568,424 | 1 |
| Remaining square cases set aside | 484 |
| Clean through \(2^{30}\) | 5,438,326 |

The 32 include label 502,380, one of the two known cubic
factorizations. The other is separate in the table. There are
**61,670,054 proven composites**, an increase of 388,352 over
the previous tally. The 484 special cases are unresolved.

## From archived factors to a complete extension

Each prime \(q>2^{28}\) can divide at most one label, since every
\(h_t\) lies strictly between 0 and \(q\). Its only possible multiplier
is the least positive residue \(h=-2^{-m}\bmod q\). Keep a record
when \(h=2\bmod3\) and \(t=\lfloor h/3\rfloor\) is in the original mask.

The [paired archive](paired_band.md) supplies \(h\) without an
exponentiation at the large exponent. For a Riesel witness at \(j\)
take \(-2(2^{30}+1+6j)\bmod q\). For an earlier Proth witness take
\(5^{24}(1+6j)2^{-55}\bmod q\). The two translations give 9,017 and
6,811 records, or 15,669 distinct factors on **15,644 positions**.
Every translated record is in the completed sieve.

The segmented sieve visits 39,769,185 primes of sum 26,516,101,782,838,171
in this band. The [floor-quotient prime count and sum](sieve.py)
independently matched both statistics. The sieve took 10.19 seconds
on one low-priority Mac process. A second implementation used an
unsegmented odd-number bitmap and the [Montgomery routine](paired_band.cpp)
for \(2^{-(m+1)}\), doubling and negating to obtain \(h\).
It reproduced the entire file byte for byte in 6.13 seconds including
compilation. These timings are for local computations.

The archive contains 401,965 little-endian pairs of 32-bit unsigned
integers \((t,q)\) in increasing \(q\) order. Every record was checked
for primality of \(q\), membership of \(t\) in the original mask,
\(q\mid n_t\) and \(q^2\nmid n_t\) by positive modular powering.
A separate verifier used deterministic Miller–Rabin bases 2, 7 and 61
in this size range, and checked divisibility with
\(2^m=8(2^{166096402})^2\). Across all new labels, 374,991 had one
new factor, 13,056 had two, 267 had three and seven had four.

The SHA-256 of the factor file is
`ac553a9e41e7a182ed3a64c3de38350acad470127c62a6681ab4828baf9ab25a`.
The refined clean mask returned by `refined_mask()` is low bit first,
with a one for an eligible label. Its SHA-256 is
`002ac81a35b5d5699f95f4c04acdef37f12bbbd18fb3786072f7ef6925b7786b`.

## What the new divisors settle exactly

A single witness \(q\mid n\) with \((D/q)=-1\) proves the
[half-interval count](proth_eta_short.md) is zero. For the ordinary
two-square series a prime \(q=3\bmod4\) of odd valuation forces a zero.
For the [signed theta series](proth_eta_signed.md) it suffices that
\(q\ne1\bmod8\) have odd valuation. All recorded valuations are one.
The counts below concern only the 388,321 previously clean positions.

| Equation or series | Certified zeros |
|---|---:|
| First example radicand | 197,605 |
| Second example radicand | 197,928 |
| Either radicand | 294,013 |
| Both radicands | 101,520 |
| Ordinary theta square | 197,636 |
| Signed theta | 294,320 |

The counts were reproduced with Euler's criterion in place of the
Jacobi calculations. There is no inference about the remaining
positions from the absence of a witness.

## Two possible single-coefficient calculations

Write \(\theta=\sum_{x\in\mathbf Z} q^{x^2}\) and
\(E_i=\prod_{j\ge1}(1-q^{ij})\). The following two tests each keep
every prime. Evaluate the indicated coefficient modulo 29.

| Series | Index | Keep | Required classes for a squarefree pass |
|---|---:|---:|---|
| \(\theta^2\) | \(n\) | 8 | All factors 1 modulo 4 |
| \(E_1 E_2\) | \((n-1)/8\) | \(2,-2\) | All factors 1 modulo 8 |

For a squarefree input with \(r\) prime factors meeting the respective
class condition, the [ordinary coefficient](proth_eta_orbit.md)
equals \(4\cdot2^r\), and the signed coefficient equals \(\pm2^r\).
The first requires \(28\mid r-1\). The second requires \(14\mid r-1\)
because \(2^{14}=-1\bmod29\). In particular both reject every
squarefree composite with at most 14 prime factors. In an independent
power-series expansion at all 21,845 inputs \(n=17\bmod24\) below
\(2^{19}\), both kept all 5,434 primes. The ordinary test kept 351
composites and the signed one 800. Every such composite had a
repeated factor.

For an estimate on the final list, use the [rough-factor model](proth_rough.md)
with cutoff \(Z=2^{30}\) and \(u=\log_Z n\). Let \(\alpha=1/2,1/4\)
respectively and \(d=28,14\). Conditional on the product, the class
restriction costs a factor \(\alpha^{r-1}\). For \(g(x)=\mathbf1_{x\ge1}/x\),
the relative \(r\)-factor weight compared with primes satisfies
\[
 \frac{u g^{*r}(u)}{r!}
 =\frac{1}{(r-1)!}\int_{\sum x_i\le u-1}
            \prod_{i=1}^{r-1}g(x_i)\,dx_i
 \le\frac{(\log u)^{r-1}}{(r-1)!}.
\]
The equality distributes \(u=\sum x_i\) over the \(r\) coordinates.
Summing only \(r=1+jd\), \(j\ge1\), the relative risk is bounded
in this model by
\[
 \frac{\lambda^d}{d!}\frac{1}{1-(\lambda/(d+1))^d},
 \qquad \lambda=\alpha\log((m+28)/30).
\]
Each successive ratio is at most the stated geometric ratio.

Use the [previous density and joint assumptions](proth_eta.md) at
the new cutoff, with marginal bounds \(1.60\cdot10^{-7}\) and
\(1.62\cdot10^{-7}\), enclosing the estimate \(e^\gamma 30/\log_2 n\).
The resulting modeled floor for at least one prime is 0.58110384.
Multiplying the tail bound by the upper mean of primes gives at most
0.00008194 and 0.003285 expected squarefree aliases. Charging the full
modeled repeated-factor allowance \(5438326/(7Z)<0.000724\) leaves
**58.029%** and **57.709%** respectively as conditional discovery floors.
These figures assume the size and residue model on this thin sequence.
The [64-bit divisor-sum comparison](proth_eta_sigma.md) needs only the
density and joint assumptions for its discovery estimate, giving
**58.091%** after its random-modulus risk.

## Cost and stopping rule for individual trial primes

For a direct comparison, assume independent labels with the common
rate \(p=e^\gamma b/(m+28)\) at cutoff \(2^b\), and use the
[projected 2,256,001 seconds per full test](proth_root_budget.md).
At 50% discovery odds \(\lceil\log(1/2)/\log(1-p)\rceil\) falls from
4,617,173 to 4,309,361 tests, or from about 330,300 to 308,280
T4 GPU-years for this Proth family. Both projections exceed the
110,663 T4 GPU-year Mersenne baseline.

A 365-day budget including 1,000 seconds of setup and two projected
proof slots of 2,256,001 seconds leaves **4.969 seconds per label**.
At a hypothetical 4.5-second average the total would be 28,985,469
seconds. The full coefficient calculation at this speed is open.

Extending this sieve alone gives diminishing returns. Under the same
rough-number model, changing the cutoff from 30 bits to \(b\) bits
raises the per-survivor prime rate by about \(b/30\). Even processing
a hypothetical \(10^{12}\) trial primes per second for a year would
fall short of \(2^{71}\) because
\(\pi(2^{71})-\pi(2^{30})>2^{71}/(71\log 2)-2^{30}>3.1536\cdot10^{19}\).
This projects to under 2.37 times the current rate even with that
throughput. Further one-prime-at-a-time extensions cannot supply the
target improvement under this model.
[Prime count bound](https://doi.org/10.1215/ijm/1255631807)

Run the following in this directory. Add `--rebuild` to regenerate
the factor records and compare them with the saved file.

~~~sh
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_eta_band.py
~~~
