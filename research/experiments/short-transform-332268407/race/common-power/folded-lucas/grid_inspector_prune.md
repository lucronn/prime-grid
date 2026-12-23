# Deeper screening of the 27-bit quartic grid

Trial division through **2,277,377** rules out another **26,854,527**
of the [earlier survivors](grid_inspector_union.md). Primality remains
open for 35,854,098 labels. Under the same independent rough-number
model, the estimated number of long tests for 50% falls **43.06%**.
Reaching that count in 365 days still requires 5.15 seconds per test.

| Trial cutoff | Eligible primes | Actual survivors | Local expectation | Modeled tests for 50% |
|---:|---:|---:|---:|---:|
| 4,096 | 133 | 62,708,625 | 62,705,374 | 10,758,239 |
| 1,048,576 | 20,453 | 37,857,177 | 37,851,428 | 6,468,427 |
| 2,097,152 | 38,808 | 36,059,424 | 36,054,140 | 6,160,467 |
| 2,277,377 | 41,908 | 35,854,098 | 35,850,240 | 6,125,688 |

The last interval removes 205,326 labels, including the 61 at the
[extra trial prime](grid_inspector_signedsmall.md). Its modeled
benefit is 34,779 fewer tests, or 0.56%. The odds are conditional
on survival. Deeper trial division does not add primes to a fixed pool.

## Time at the new cutoff

Substituting \(n=6125688\) into the [batch size bound](grid_inspector_union.md#measurements-and-cost)
with \(b=332192819,\ T=332436920,\ J=244100\), the total time for
dense writes in 365-day T4-years is at least
\[
 \frac{n b^2(b-1)}
 {(T+488J/2)\cdot 8\cdot320\cdot10^9\cdot31536000}
 > 7095.7 .
\]
This grants 16 GiB per residue and free reads and arithmetic.
At the [Mersenne benchmark rate](grid_inspector.md) the optimistic
separate-test extrapolation is
\(n(b-1)\cdot27.401922131/(4096\cdot31536000)\), about **431,678
T4-years**. Neither calculation times an actual quartic GPU test.

## Which groups can share a divisor?

Each label is \(N_A=1+(8B V_A)^4\) with
\(V_A=\prod_{i\in A} r_i\). A prime divisor p is one modulo eight.
If a whole coordinate face shares p, compare a vertex omitting a
free bit i with its neighbor including i. Subtracting one from both
labels shows \(r_i^4=1\bmod p\). Conversely, a single hit and this
condition at every free bit suffice.

Among the 41,775 eligible primes added to the screen, only 14 permit
a free bit. Each permits just one. Beyond this screen the number of
primes permitting even one is at most **8,728**, since all divide
\[
 H=\prod_{i=0}^{26}\frac{r_i^4-1}{17\cdot 2^{\nu_2(r_i^4-1)}}.
\]
Every numerator is divisible by 17. The replay evaluates H exactly
and obtains 183,293 bits. Each remaining prime contributes over 21
bits. Even granting complete avoidance of every such prime p, the
local model gives a multiplier below
\[
 \prod_p(1-4/(p-1))^{-1}\le
 \exp(4\cdot8728/(2277377-5))<1.016.
\]
This bound concerns a common divisor on both ends of an edge.
Hits by different divisors and changes that toggle several
coordinates together need separate analysis.

## Group by residue instead

The [native scan](grid_inspector_prune.cpp) places all 8,192 low
subsets in buckets by the bottom 16 bits of
\(-(8B V_{\rm low})^4\bmod p\). At each of the 16,384 high subsets,
compute \(V_{\rm high}^{-4}\bmod p\). An empty bucket dismisses the
whole low family at this prime. Otherwise compare complete residues
within the bucket and mark every matching pair composite. Each half
generates all its products by adjoining one bit at a time, using
one modular multiplication per new entry. The mask occupies 16 MiB.

The [replay](grid_inspector_prune.py) verifies the auxiliary Proth
certificates, reproduces the initial mask checksum, and independently
checks 125 positions through the final cutoff by direct products
modulo every eligible prime. The three deeper masks reproduced the
same counts and checksums on both runs. SHA-256 over the packed
bytes, in increasing cutoff order and low bit first, gave

~~~text
b19ca4175e94ec5b595702ed9585127d8ce8da403a573b82a830c3249894b68e
d4402879d4a46aac27cecd04eaaaed6d9b7bf72e5df2fd55bd81490a8b649d26
98136eedea965af8c1f1ff1d311448611bcdb723685ab1b7c8192ca2fa07b45a
~~~

The local expectation uses four forbidden values per eligible p
among \(p-1\) units, independently across p. Skip 17 since all labels
are five modulo 17. For the final test count use the earlier rate
\(\prod_{p\le T}(1-1/p)^{-1}/(332436920\log2)\) at each cutoff T,
now including every prime in the product. These estimates assume
a prime distribution on the surviving labels.

One full run took 2.49 native and 1.69 Python CPU seconds, excluding
compilation and imports. The binary and masks are temporary.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_inspector_prune.py
~~~
