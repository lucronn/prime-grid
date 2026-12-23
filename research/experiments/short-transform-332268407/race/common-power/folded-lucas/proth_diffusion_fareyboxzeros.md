# Zero Jacobi symbols on the actual quadratic interval

The initial 24 probes gave zero label hits from prime factors
between \(2^{24}\) and \(2^{28}\). Widening the signed constants
to odd \(|a|<2^{16}\) gave **7,081 additional verified composites**
from the smaller prime interval \(2^{24}<p<2^{26}\). This leaves
13,886,960 unresolved labels and 53,221,904 verified eliminations.
[Replay and updated mask](proth_diffusion_fareyboxzeros.py) ·
[Prior survivor mask](proth_diffusion_fareyjumprows.md)

## Exact factor criterion

Take \(r=55\,365\,467,\ Y=2^r,\ U=3r+2,\ M=6r+5\) and
\(s=3073+6i\) for \(0\le i<2^{26}\). Then
\[
 n_i=1+29\cdot2^M s^2=1+58(2^U s)^2=1+928s^2Y^6 .
\]
The Jacobi symbol of \(Y^j+a\) at \(n_i\) is zero precisely
when the two integers have a common prime factor. For
\(j\in\{1,2,3\}\), any such prime also divides
\[
                      1+928(-a)^{6/j}s^2.                         \tag{1}
\]
This polynomial is nonzero for the allowed \(a,s\) and bounds
the size of the common factors. Testing the prime intervals
below leaves larger factors outside the scan.

The previous mask has already eliminated every candidate with
a factor up to \(2^{24}\). For each larger prime in the scan
compute \(y=2^r\bmod p\) and use the residues of \(y,y^2,y^3\).
If the residue is \(z\), the only possible signed constants are
\(-z\) and \(p-z\), because \(p>2^{17}\). At most one can fit
the selected size bound. The sieve processes odd primes in
segments. With \(p<2^{28}\) all intermediate squares, products
and doubled squares of reduced residues fit unsigned 64 bits.

For a matching \(p\) obtain the two roots \(d^2=-58\bmod p\)
when they exist. Each gives a progression
\[
 i=\left(\frac{d}{58\cdot 2^U}-3073\right)/6\bmod p.
\]
The replay checks every retained prime by deterministic FLINT
primality testing and recomputes the modular power with Python
integer arithmetic. An independent calculation applies
Tonelli–Shanks to \(-928(-a)^{6/j}\) in (1) and derives both
progressions without using the large power of two. All the
index lists matched. Direct reduction of \(n_i\) confirmed
every newly struck index.

## The original 24 probes

For \(j=1,2,3\) and \(a=\pm1,\pm3,\pm5,\pm7\), the only
matching prime among the 13,552,972 primes examined up to
\(2^{28}\) was \(190977169\) for \(Y^3+5\).
The Legendre symbol of \(-58\) at this prime is \(-1\),
which excludes every label.

For \(a=\pm1\) we extended the test using
\(r=43\cdot1287569\). A prime dividing a probe has the order
of 2 dividing \(2r,4r\) or \(6r\). If the order omits the
prime 1,287,569, the factor divides one of \(2^{86}-1\),
\(2^{172}-1\) or \(2^{258}-1\). The replay factors these
completely. Otherwise \(p=1+2\cdot1287569\,k\), and only
\(k\ge7\) can give \(p>2^{24}\). Testing through \(k=49999\)
covers all six probes for \(2^{24}<p<128756900001\).
All nine distinct large prime factors from these two searches,
including some above this upper endpoint, gave zero label hits.

## Extended constants

The enlarged family contains 196,608 probes. The scan over
2,879,938 primes produced 15,868 probe–prime pairs from 15,817
distinct primes. Their progressions gave 34,295 hits by distinct
prime, covering 34,288 labels. Against the prior mask, 4,760
distinct prime witnesses supplied the 7,081 new exclusions.

| Exclusive bound on \(\lvert a\rvert\) | Additional labels in the extended scan |
|---:|---:|
| 8 | 0 |
| 16 | 0 |
| 256 | 28 |
| 4,096 | 441 |
| 65,536 | 7,081 |

The smallest useful absolute constant was 31. The prime
26,132,819 divides \(Y^3-31\) and divides the candidates at
indices 25,829,808 and 51,962,627. Two further indices in its
progressions were already struck. The smallest new index was
5,332, with factor 16,964,989 from \(Y^3-7709\).

The SHA-256 digest of the byte mask in increasing index order,
one for unresolved and zero for eliminated, is

~~~text
fd3697af0eca42b48669c30f1d04e8437c8dc24abc4953d4ea884a2905e61ffd
~~~

## Cost and interpretation

An ordinary sieve on the same 15,817 primes strikes exactly
the same labels. An ordinary sieve on all 2,879,938 primes
examined covers these witnesses and also considers the other
99.45% of primes. The probe restriction saves root calculations
on that other fraction at the cost of computing \(2^r\bmod p\)
and screening all three powers. The hit counts credit the
observed factors to ordinary trial division. They supply no
evidence of enrichment among the remaining labels.

For the independent equal-rate model with mean 1.78825 over the
remaining labels, the 50% estimate is 5,382,753 tests, down
2,744 from the prior list. At 2,300,000 T4 seconds per test,
one independent replay and 1,000 seconds of setup this projects
to 392,577.82 T4-years. In a one-year budget, setup and two
proof runs leave 26,935,000 seconds for selection, or 1.93959
seconds per survivor. CPU costs for these scans are additional.

The low-priority single-thread M4 run took 7.90378 CPU seconds
to rebuild the prior mask, 0.64043 seconds for prime generation,
the extended scan, both progression methods and the mask update,
then 1.02092 seconds for additional checks on the original probes.
Elapsed time was 10.53 seconds and peak resident memory was
252,182,528 bytes. This run established the new count and digest,
which the replay now checks. Smaller exploratory scans and
spot checks were additional. GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_diffusion_fareyboxzeros.py
~~~
