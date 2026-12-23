# Exact zeros in two early power chains

Direct trial division over a new band excluded **21,514 prize-size
inputs** from the [previous survivors](proth_cm58wrapheight.md).
There are **12,796,732 unresolved** and **54,312,132 confirmed
composites**. The common-power zero checks found subsets of these
exclusions. The [diffusion ranking](proth_cm58wrapsigns.md) received
no credit for them. [Replay and updated mask](proth_cm58wrapcollision.py)

## Projection to potential divisors

Use \(M=332192807,\ s_i=3073+6i,\ k_i=29s_i^2,\ n_i=1+k_i2^M\)
for \(0\le i<B=2^{26}\). Inspect every prime \(B<p<B+2^{21}\).
Solve \(n_i=0\bmod p\) by finding both square roots of \(-58\)
and dividing by \(58\cdot2^{(M-1)/2}\) to recover \(s_i\bmod p\).
This gives at most two index residues and at most one occurrence of
each. If either hits an unresolved index, verify \(1+k_i2^M=0\bmod p\).
These primes are all smaller than every candidate.

For each incoming pair \((p,i)\), check whether the early Jacobi
probe would vanish because of this divisor. This means
\[
             b^{e2^j}=-1\bmod p,\qquad b=3,2,\quad 0\le j<8.
\]
Take either \(e=k_i\) or one of the two prior
[common powers](proth_cm58wraplcm.md) \(e=D_Y\). First reduce
the exponent modulo \(p-1\). This evaluates the local zero
condition without the full-size modular powers. It does require
the divisor. The measurements cover only this band.

There were 116,234 primes, 58,059 with roots, 114,315 raw
incidences, and 21,527 incidences at previously live indices.
They involved 19,520 distinct divisors. A separate calculation
took square roots of \(-(29\cdot2^M)^{-1}\), and used
\(g=\gcd(p-1,e)\) for the order checks. This works because the
order of \(b^g\) equals the order of \(b^e\). The first occurrence
of minus one depends only on that order. Checks included direct
powers for sampled pairs and agreement on the complete mask hash.

| Exponent | Pairs with a zero | Distinct indices | In associated smooth subset | Additional CPU seconds |
|---|---:|---:|---:|---:|
| Individual \(k_i\) | 0 | 0 | 0 | 0.084 |
| \(D_{71359}\) | 6,357 | 6,355 | 2,508 | 0.143 |
| \(D_{169709}\) | 7,218 | 7,216 | 3,373 | 0.176 |
| Direct sieve | 21,527 | 21,514 | All inputs considered | 0 |

For the wider exponent, base two gave 5,774 pairs and base
three 4,760, with 3,316 in common. The smooth subset requires
every prime divisor of \(s_i\) to be at most \(Y\). Any zero
proved by a proper factor excludes that index, even outside the
subset. The shared primality endpoint guarantee needs the subset.

The first timed run loaded the mask in 2.398 CPU seconds, found the
direct hits in 0.432 seconds and verified them in 0.037 seconds.
Additional times include exponent construction and local checks,
with subset membership accounting separate. The full run used
4.532 internal CPU seconds. The independent verification used
5.274 CPU seconds. Both used one low-priority thread and zero
GPU or Colab time. SHA-256 of pairs in increasing prime then index
order (two little-endian uint32 values) followed by the digest
of the final byte-per-index mask with one meaning unresolved.

~~~text
0368b0d3cd7c028ee7ebe33f3826f6aa6f0f5c59cfc6ef02fbc06596992f1292
0c17f4be64fb107351897ed32dc797dcdeb483c3dfe4c59f136f41ace467f23c
~~~

## Updated selection calculation

Using the same independent, equal-probability model, set
\(p=\lambda/12796732\). The required number of direct trials for
50% is \(\lceil\log(1/2)/\log(1-p)\rceil\). The modeled chance
in the last column is the binomial sum for one through eight primes
in the selected subset. The common GCD at full size is unevaluated.

| Mean \(\lambda\) | Trials | T4-years | New \(Y\) | Selected | Bits in \(D_Y\) | Chance |
|---:|---:|---:|---:|---:|---:|---:|
| 1.78825 | 4,960,167 | 361,758 | 71,359 | 4,960,246 | 264,867 | 0.500005487 |
| 1.5 | 5,913,346 | 431,275 | 169,693 | 5,913,350 | 547,715 | 0.500000212 |

The estimate budgets 2,300,000 seconds per direct test, another
verification and 1,000 setup seconds. This quadratic family has a
different baseline from the original Mersenne estimate. The central
trial count fell by 8,339 (0.168%). A [sieve estimate for much
longer walks](proth_cm58wrapcone.md) also limits the value of
extending the zero search in an independent residue model.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_cm58wrapcollision.py
~~~
