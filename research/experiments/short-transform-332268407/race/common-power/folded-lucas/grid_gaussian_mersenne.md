# Using the Prime Grid spacing to screen Gaussian Mersenne numbers

Among **5,956,057** prime exponents from 332,192,807 through 449,999,999,
the first two possible divisor sizes prove **275,808** Gaussian Mersenne
numbers composite. This leaves **5,680,249** unresolved. Exhausting this
interval would require 4.63% fewer full tests, a ratio of **1.049×**.
These are different integers from the [PrimeNet cohort](grid_census.md).

[Replay](grid_gaussian_mersenne.py) · [Surviving positions](grid_gaussian_mersenne.bits) · [Known sequence and literature](https://oeis.org/A057429)

## What transfers from the viewer

The [six-column overlays](grid_scan_sanity.md) favor a displacement of
\(30{,}030=2\cdot3\cdot5\cdot7\cdot11\cdot13\). The original ten bands
produced 134,741 double primes over four extensions containing 9,830,400
new pairs. The matched sum was 134,650.54, a difference of 0.067%.
The second extension followed inspection of the first. This pooled
comparison is descriptive. The useful property is the repetition of
small divisors at this spacing.

For an odd prime p in the interval, put \(m=(p+1)/2\),
\(e=(2/p)\) and \(G_p=2^p-e2^m+1\). This is the norm of
\(1-(1+i)^p\). The first prime exponent is 332,192,831, giving
100,000,007 digits. The correction to \(p\log_{10}2\) in the logarithm
is below \(2^{m-p+1}\), too small to change the threshold.

Multiplying by \(2^p+e2^m+1\) gives \(2^{2p}+1\). The residue of
\(G_p\) modulo 5 is 1 or 3. Hence for each prime divisor q the order
of 2 modulo q divides \(4p\) but does not divide \(2p\). Order 4
would imply \(q=5\), leaving order \(4p\). Thus \(q=4kp+1\).

For \(k=1,2\), exactly one proposed q is divisible by 3. Keep
\(k=p\bmod 3\). For each reduced residue r modulo 30,030 also require
\(\gcd(4(r\bmod 3)r+1,30030)=1\). The resulting lookup table keeps
**2,970 of 5,760** classes. For these two k a composite q cannot divide
\(G_p\), since \((4p+1)^2>8p+1\).

| Screen | Proposed divisor checks |
|---|---:|
| Two per exponent | 11,912,114 |
| After 3 | 5,956,057 |
| After the 30,030 table | 3,071,272 |
| With full sieving of q instead | 731,518 |

The table skips 74.22% of the two proposed checks, or 48.43% after
the rule for 3. It took 0.283 CPU seconds including the remaining
modular powers with p supplied. This is ordinary wheel sieving.
It predicts where a small divisor is possible. Both full sieving
and the table give exactly the same list of exclusions.

## Divisor checks

| Proposed q | Prime pairs | Confirmed divisibilities | Example p | Example q |
|---|---:|---:|---:|---:|
| \(4p+1\) | 371,928 | 185,690 | 332,192,857 | 1,328,771,429 |
| \(8p+1\) | 359,590 | 90,118 | 332,192,957 | 2,657,543,657 |

For prime \(q=4p+1\), write \(q=A^2+B^2\) with \(A=3\bmod 4\),
\(B>0\) and \(B=2\bmod 4\). The two Gaussian primes \(A\pm Bi\) are
primary. The supplementary law of quartic reciprocity gives
\[
 \left(\frac{1+i}{A\pm Bi}\right)_4=i^{(A-1\mp B-B^2)/4}.
\]
Since \((q-1)/4=p\), the symbol is 1 for at least one choice precisely
when q divides the norm. Using \(B^2=4\bmod 16\) leaves
\(A-5=\pm B\bmod 16\). Enumerating these representations agreed
with direct substitution for every prime pair. For larger k the
symbol tests exponent kp. For example \(569=8\cdot71+1=13^2+20^2\)
passes \(13-1-20^2+20=0\bmod 16\), yet \(G_{71}=174\bmod569\).

The identity \(2G_p=(2^m-e)^2+1\) needs only one power modulo q.
On the first 371,928 pairs the vectorized power took 0.030 CPU seconds
versus 0.446 for the lattice and 1.348 for two scalar Python powers.
These single-run timings compare implementations. The vectorized
power was faster than the lattice in both replays.

I also rebuilt the exponent list in consecutive integer segments,
skipped sieving q and tested \(1+2y(y-e)\) with \(y=2^{(p-1)/2}\)
by right-to-left powering. Every bit agreed. The saved mask holds
one bit per prime exponent in ascending order, low bit first, set
for survivors. Its SHA-256 is
`0b5531b12679f91585fce34dcda1dcc059c10ae078161ff01ae79fdd3326668d`.

## A deterministic test and its cost

Put \(I=(-1)^m e(2^m-e)\) and \(a=2+I\). Then \(I^2+1=2G_p\)
and \((1+I)^p=1\bmod G_p\) by substituting in the Gaussian power.
Since \(G_p=1\bmod 8\) and \(2G_p=(a-2)^2+1\), quadratic reciprocity
gives \((a/G_p)=(10/|a|)=-1\). The last equality follows from
\(a=11\) or \(17\bmod40\). Also \(G_p=1+(2^{m-1}-e)2^m\) is Proth.
Euler’s criterion and Proth’s theorem therefore make
\(a^{(G_p-1)/2}=-1\bmod G_p\) necessary and sufficient.

For \(p\ge7\), \(a^{(G_p-1)/4}=-I\bmod G_p\) suffices by squaring.
For necessity assume \(G_p\) prime. Write \(\pi=1-(1+i)^p\),
\(\alpha=i(2+i)\). Both are primary, and reduction modulo \(\pi\)
sends i to I. As \(G_p=1\bmod16\), the unit i contributes 1 and
quartic reciprocity has positive sign. Modulo \(\alpha\), \(i=-2\),
so \(\pi=2=-i\). The reverse symbol has exponent one since the norm
of \(\alpha\) is 5. This proves the claimed sign.

The quarter exponent \(2^{p-2}-e2^{m-2}\) takes **p−2 squarings** in
one chain, retaining the earlier checkpoint. This saves one square.
FLINT confirmed the half test on 258 odd exponents from 5 through
519, including 20 prime cases, and the quarter test on the 257
eligible exponents. Trial division agreed through 41. A projective
elliptic recurrence also matched all 258 controls.

As an illustration, assigning survivors independent chances
\(e^\gamma\log_2(8p+1)/p\) from a generic rough-integer model gives
56.05% across the interval. In increasing p order the 50% crossing
takes **4,677,123** tests, **6.74 seconds per test** for one year.
Neither that density nor independence has been established for this
family. Applying the fastest [Mersenne rate](grid_census.md) to the
1,779,800,769,736,093 squarings would cost about **377,560 T4-years**.
This is a scale comparison. The Gaussian test has no GPU benchmark
here. The divisor rule and the shorter proof fall far short of the goal.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_gaussian_mersenne.py
~~~
