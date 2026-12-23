# How much trial screening can a mirror of the public prime list supply?

Across 4,798,678 eligible candidates and the first 4,096 trial primes
above \(2^{34}\), the 23 saved public primes supplied **56 matches**,
each clearing one candidate at one trial prime. No candidate received
two matches. Even with every prime in the top 5,000 and both orientations
available for free, the modeled gain in prime density from this
congruence rule is below **1.209×**. This estimate concerns only the
specified screen. It gives no measured reduction in primality test time.
[Offline replay](grid_public_carryover.py)

## Public inputs and measurements

I checked all 5,000 ranked entries in the December 19, 2026 UTC
[PrimePages list](https://t5k.org/primes/lists/all.txt). The largest
had 41,024,320 digits. There were 1,547 literal forms \(k\cdot2^e+1\),
including all [23 saved inputs](grid_record_gfn.py). The SHA-256 of
the downloaded list was
`a4c52b8955770a7a9b183a1e0eda5e50f2a33685d5fea18932e0e06609e4f5f7`.
The replay needs only those saved inputs.

Put \(m=332192807,\ N_t=1+(2+3t)2^m,\ 0\le t<2^{26}\).
For each prime q in the trial interval, each known prime P and each
sign, solve the single congruence
\[
 t=(\pm P-1)(3\cdot2^m)^{-1}-2/3\bmod q .
\]
Since \(q>2^{34}\), there is at most one index in the grid. A match
means \(N_t=\pm P\bmod q\) with \(P\ne q\), hence \(q\nmid N_t\).
For every match the replay verifies this using separate GMP modular
powers. It checks primality of the trial primes with FLINT and checks
the digest of the [34-bit mask](proth_eta_band34.md).

| Signed source | All positions matched | Eligible positions matched |
|---|---:|---:|
| \(P\) | 356 | 31 |
| \(-P\) | 357 | 25 |

For example \(t=16392410\) matches \(-(1+669\cdot2^{3606266})\)
modulo 17,179,869,263. The final trial prime was 17,179,967,489.
The 56 matches cover a fraction \(2.85\cdot10^{-9}\) of the
19,655,385,088 eligible pairs. A direct screen can solve for the
single forbidden position per trial prime without inspecting any
public primes.

## An upper bound even with chosen source primes

For a fixed target N let D be a list of nonzero offsets \(N-P\)
and optionally \(N+P\) from smaller public primes. Let B be the set
of trial primes \(q>L=2^{34}\) dividing at least one offset. Allow
even the unhelpful cases \(q=P\) in this upper bound. With
\(b=m+29\) every offset has magnitude below \(2^b\), so
\[
 \sum_{q\in B}\log q\le\sum_{d\in D}\log|d| < b|D|\log 2 .
\]
If \(\theta(x)-\theta(L)>b|D|\log 2\), there are more primes in
\((L,x]\) than in B, because taking the smallest primes minimizes
the log sum for a given count. They maximize the survival credit
\(\prod_{q\in B}q/(q-1)\) for that count. This proves a deterministic
bound by \(M(x)/M(L)\), with \(M(x)=\prod_{q\le x}q/(q-1)\).

| Signed offsets available | x | Survival credit below |
|---:|---:|---:|
| 46 | \(28\cdot10^9\) | 1.021 |
| 5,000 | \(1170\cdot10^9\) | 1.180 |
| 10,000 | \(2330\cdot10^9\) | 1.209 |
| \(2^{129}\) | \(16\cdot10^{46}\) | 4.613 |

The replay uses the [explicit bounds on theta and the Mertens product](grid_reciprocal_flat.md#bounding-the-benefit-of-small-prime-screening)
with interval arithmetic. Even \(2^{3738970}\) sources in both
orientations give a bound below 109,977 with \(x=2^{3739000}\).
Indeed \(2b\log 2<2^{29}\), so the offset budget is below \(x/2\),
whereas \(\theta(x)>0.99x\) and \(\theta(L)<2^{35}\).

## What the credit measures

At each trial prime q suppose a target residue X is uniform, independently
across a finite set of primes beyond L. Use as information only that
\(X-d\) avoids zero for each selected offset d whose source differs from q.
If these constraints exclude r distinct classes, a match excludes
zero and raises the local survival probability from \(1-1/q\) to 1.
Otherwise survival is \(1-1/(q-r)\le1-1/q\). Multiplication gives the
credit above as an upper bound even if the same sources are used
at every trial prime. The replay compares those conditional rates to
exact counts on four small grids modulo \(13\cdot17\cdot19\cdot23\).

Applying this independent-residue model to prime density on the fixed
Proth grid is heuristic. The bound covers guarantees of nondivisibility
through these signed shifts. Algorithms inspecting full residues,
checkpoint identities or other information may use them differently.
[Earlier direct checkpoint analysis](principal_archive_crt.md)

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_public_carryover.py
~~~
