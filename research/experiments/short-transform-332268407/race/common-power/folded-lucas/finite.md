# Finite Mersenne lists and ideal quantum search

The December 15 archive has **60,057 distinct candidates**. Its individual
screening estimates sum to 0.02386176, so even exhaustive search has at
most a **2.39%** modeled discovery chance by the union bound. Independence
gives **2.36%**. The replay checks the raw CSV hash and distinct exponents
and reads both estimates from the [archived ranking](../../../../prime-candidate-shortcut/20261215/effort-ranking.json).

## How many candidates would 587 queries require?

Use hypothetical independent candidates, each with the reference odds
\(u=1/2231746.1413538274\) for exponent 337,223,773. An ideal algorithm
gets a coherent primality bit or phase, makes at most \(T\) queries on
each path and returns one index. All other processing is free. The
algorithm learns about hidden labels only through those queries.

| Hypothetical list size | Success ceiling at 587 queries | Queries required for 50%, at least | Ordinary Grover success at that count |
| ---: | ---: | ---: | ---: |
| 1,546,929 | 37.451% | 976 | 42.749% |
| 2,000,000 | 40.039% | 742 | 49.317% |
| 10,000,000 | 47.949% | 604 | 50.002% |
| 100,000,000 | 49.894% | 588 | 50.026% |

At **194,312,475** candidates the 587-query ceiling is 0.499999999994887.
At **194,312,476** the ordinary Grover formula gives at least
0.500000000000707. This crossover applies to the specified prior and
ideal oracle. The available archive has different odds and size.

Conditional on \(K\sim\mathrm{Binomial}(n,u)\) taking value \(k\), the
marked positions are uniform. Even granting the count for free, the
[query angle bound](hybrid.md) limits success to
\[
 f_T(k/n)=\sin^2\!\left(\min\left\{\pi/2,(2T+1)\arcsin\sqrt{k/n}\right\}\right).
\]
Averaging over \(K\) yields the ceiling. Ordinary Grover uses the same
angle without clipping and requires no knowledge of \(K\). The first
two rows leave a gap between the necessary count and a working schedule.

The ceiling increases weakly with \(n\). Before clipping, with
\(d=2T+1,\ \theta=2\arcsin\sqrt{x}\), the derivative of \(f_T(x)\)
is \(d\sin(d\theta)/\sin\theta\). It decreases because \(z\cot z\)
decreases on \((0,\pi)\). The constant part preserves concavity.
The mean of \(n+1\) Bernoulli labels equals the average of their
leave-one-out means, so Jensen's inequality gives the claim.

## A one-year comparison

Grant each coherent call the [classical T4 test duration](../../broad-screen/cuda/summary.json)
of 26.1111 days. This permits 13 rounds. With \(P\) simultaneous queries,
the prior probability that a queried tuple touches any prime is at most
\(Pu\). The angle bound therefore requires
\(\arcsin\sqrt u+26\arcsin\sqrt{Pu}\ge\pi/4\) for one output,
or **at least 2,033 parallel oracles**. Alternatively, a free screen
preserving every prime and leaving exchangeable survivors at density
\(u/r\) must retain a fraction \(r\le u/\sin^2(\pi/108)\), at most
**0.05297%** of the input. These are separate necessary conditions.

The [replay](finite.py) uses 224-bit interval arithmetic for the equal-odds
model. It accumulates successive binomial masses until the remaining
probability is below \(10^{-30}\), adding that remainder to the ceiling
and dropping it from the Grover lower bound. The [record](finite.json)
uses units of \(10^{-15}\) for scaled probabilities.

    rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B finite.py
