# Screening the small odd parts of p − 1 across the quadratic pool

The low end of the [factor restriction](proth_cm58gap.md)
suggests searching for every prime
\[
        p=1+a2^b,\qquad a<2^{16}\ \text{odd},\quad
                   2^{24}<p<2^{64}.
\]
This is an ordinary sieve using the shape of \(p-1\).
It excludes **4,225 additional prize-size composites** from
the [previous mask](proth_cm58period.md). The high-exponent
window calculation supplies a separate universal bound and
receives no credit for these exclusions.
[Rebuild and independent root checks](proth_cm58lowpart.py)

For each \(a\) with bit length \(h\), enumerate
\(25-h\le b\le64-h\). The second enumeration fixes \(b\)
first and takes odd \(a\) in
\([2^{24-b},2^{64-b})\cap[1,2^{16})\).
Both use FLINT for primality and give the same 92,798 primes
from 1,310,720 pairs.

For \(U=166096403,\ s=3073+6i,\ 0\le i<2^{26}\), a prime
must solve \(1+58(2^U s)^2=0\bmod p\). One implementation
takes square roots of \(-58\) and divides by \(58\cdot2^U\).
The other uses Tonelli–Shanks directly on
\(-(29\cdot2^{2U+1})^{-1}\). From either root \(r\) for \(s\)
take \(i=(r-3073)/6\bmod p\). The two lists of all
20,603 prime-index incidences were identical after sorting.
For each new exclusion the replay substitutes the actual
index in the original congruence. It uses 3,148 distinct
primes for the new witnesses, taking the smallest hit first.

| Candidate index | Verified prime divisor |
|---:|---:|
| 9,939 | 193,843,201 |
| 14,923,702 | 101,424,562,177 |
| 67,086,032 | 96,274,433 |

**53,232,268 excluded, 13,876,596 unresolved**. The mask has
one byte per index, one for a survivor and zero otherwise.
Both replays gave SHA-256

~~~text
06dd9fece13443e81df2b4835d14edddc1030cdd3edd933b937a8dd55d6aa77f
~~~

With the [previous mean of 1.78825](proth_diffusion_fareypool.md)
spread uniformly and independently over the survivors, the model
needs 5,378,735 direct tests for 50% success, 1,638 fewer.
At 2,300,000 T4 seconds per test plus one independent repeat
and 1,000 seconds of setup this is **392,284.78 T4-years**.
The decline from 392,404.24 is about 0.0304%. For selection
before one proof and its repeat the remaining time in a year
would average 1.94104 seconds per survivor. The Mersenne
comparison remains 110,663 T4-years under its own model.

The pinned single-thread nice-19 M4 replay used 6.861 CPU
seconds for the prior mask, 0.188 for the prime list, 0.536 for
the first progression calculation and 2.416 for the recheck
and updates. Total internal CPU was 10.025 seconds, elapsed
10.63 seconds and peak resident memory 234,586,112 bytes.
The initial run before pinning the count and hash used 9.380
CPU seconds. GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_cm58lowpart.py
~~~
