# Exact reverse diffusion on the trial-prime residues

At the prize exponent, a sampler with four independent residue
coordinates takes **4.96048 proposals per accepted draw** on a
previous snapshot of 11,187,444 survivors. Uniform raw indices
take 5.99859. The optimum within the complete-block construction
below is \(1.20927\times\) in proposal rate. The direct CRT wheel
attains exactly the same rate. Both return uniform survivors,
so the probability of a prime **per accepted draw** is identical.
[Replay](proth_cm58wrapcondition.py)

The measured reverse sampler took 26.518 CPU ms for 512 survivors
of a fresh trial sieve. Direct sampling with the same four small
primes tested first took 25.189 ms. With access to the snapshot
the raw sampler was fastest. These tests used the actual exponent
and modular reductions of the labels. They required neither a full
scan of the \(2^{26}\) indices nor any large primality tests.

## Clean law and additive noise

Use \(M=332192807,\ B=2^{26},\ s_i=3073+6i\) and
\(n_i=1+29\cdot2^M s_i^2\). A trial prime \(p>3\) other than 29
excludes two index residues precisely when \((-58/p)=1\),
since \(n_i=1+58(2^{(M-1)/2}s_i)^2\).
Let \(A_p\) be the remaining \(p-2\) residues. In the chosen
coordinates the forbidden pairs and clean path counts are

| \(p\) | Forbidden pair | Paths before final reset |
|---:|---:|---:|
| 31 | 10, 30 | 232 |
| 37 | 9, 15 | 280 |
| 47 | 4, 37 | 360 |
| 83 | 49, 61 | 648 |

For each \(p\), start uniformly in \(A_p\). At each of three
steps add either zero or \(2^j\) modulo \(p\), with equal
probability, for \(j=0,1,2\). A final independent uniform
addition on the cycle gives a uniform noisy coordinate. Write
\[
 C_0(r)=[r\in A_p],\qquad
 C_{j+1}(r)=C_j(r)+C_j(r-2^j).
\]
Before the reset the distribution is \(C_3(r)/(8(p-2))\).
This is also the posterior before reset for every observed final
coordinate. At a reverse step from \(r\), keep \(r\) with
probability \(C_j(r)/C_{j+1}(r)\), otherwise subtract \(2^j\).
Only positive-count states are visited.

The implementation draws a single uniform rank in
\([0,8(p-2))\). Split at the cumulative counts of \(C_3\)
and use the residual rank for the successive posterior splits.
The eight paths from each legal residue have equal weight.
The direct wheel draws that residue uniformly in the first place.
The reverse sampler uses twelve additional binary choices in total
for the four paths.

The use of a uniform step has a precise explanation in this model.
For a nonzero frequency on the prime cycle, the clean Fourier
coefficient is proportional to the negative sum of two roots of
unity of odd order. That sum cannot vanish. Independent additive
noise multiplies this coefficient by the corresponding noise
coefficients. To reach exact uniformity in finitely many steps,
one factor must vanish already at frequency one. For **rational**
step probabilities the probability polynomial then vanishes
at a primitive \(p\)-th root. Its degree is at most \(p-1\),
so the cyclotomic polynomial \(1+X+\cdots+X^{p-1}\) forces
that step to be uniform. This applies to each coordinate even
if different coordinates reset at different times. State-dependent
transitions can have different behavior.

## Proposals and final conditioning

Choose distinct active primes, \(W=\prod p\) and
\(J=\lceil B/W\rceil\). Independently of the coordinates draw
a uniform block \(b\) in \(0,\ldots,J-1\). Combine the clean
residues into \(r\in[0,W)\) by CRT and propose \(i=bW+r\).
Redraw on \(i\ge B\) or on failing the final membership check.
The initial support has
\[
             A=J\prod_p(p-2)
\]
equally likely indices. Take any target of \(N\) indices in range
that all pass the chosen primes. Conditional on membership,
each accepted index has probability \(1/N\).
Independent retries give exactly \(A/N\) expected proposals.
Removing previously accepted members from the predicate gives
uniform sampling without replacement as well.

For the chosen four primes, \(W=4474447,\ J=15,\ A=55495125\).
Of these indices, 55,488,642 are in range. Inclusion and exclusion
computes this number with 81 terms, choosing no condition or one
of the two forbidden residues for each prime. A term with combined
residue \(r\bmod d\) contributes
\(\lfloor(B+d-1-r)/d\rfloor\) with the corresponding sign.
Thus the expected number of expensive membership checks per hit
improves by a factor of \(1.209416\) over checking every raw
proposal. A direct presieve of the same four primes gives this
same number of expensive checks.

## Optimality within the complete-block construction

The objective is to minimize \(A\), with one independent coordinate
per selected prime, equally likely complete blocks, and rejection
of the padded tail. Unrestricted coordinates and repeated prime
powers with only the prime divisibility constraint can be removed.
An unrestricted extra factor \(d\) multiplies the per-block
population by \(d\) and
\(d\lceil B/(dW)\rceil\ge\lceil B/W\rceil\).

The five smallest active primes are \(31,37,47,59,61\).
With up to three coordinates,
\(B/A\le W/\prod(p-2)\le53909/45675<1.181\).
With at least five, even one block has at least 153,605,025
clean entries. To match the proposed \(A\) using four primes,
the largest must be at most
\[
       2+\left\lfloor55495125/(29\cdot35\cdot45)\right\rfloor
       =1217.
\]
The replay enumerates the 2,307 increasing four-prime tuples
whose product of \(p-2\) is small enough. Only the listed
tuple attains \(A\) or better. More general proposals with
correlations, variable block sizes or different input features
fall outside this optimization.

## Checks and timings

On the two-prime control with \(B=2305\), the replay enumerated
194,880 paths, including the padded tail. Every one of the
2,039 legal in-range indices occurred 64 times. The direct wheel
visited each once. At full size the script checks the exact
path multiplicities on all four cycles individually.

For the fresh test, let \(P\) be the product of all primes through
4,096 and \(c=29\cdot2^M\bmod P\). Membership is exactly
\(\gcd(1+cs_i^2,P)=1\). Building the primorial and coefficient
took 0.117 CPU ms. The staged direct method first tests the
analogous gcd modulo \(W\). It reproduced every accepted index
of the raw method under the paired seeds.

The second test reads individual bits by memory mapping the
8 MiB [torus snapshot](proth_cm58wraptorus.md). The subsequent
[radix](proth_cm58wrapradix.md), [chirp](proth_cm58wrapchirp.md)
and [range](proth_cm58wraprange.md) checks removed another 135
indices. The snapshot benchmark uses the earlier population and
assumes the existing bitmap. The proposal-rate ratio holds for
any further subset under the same draws.

| Source and method | Accepted per batch | Proposals, three batches | Final checks | Median CPU ms per batch |
|---|---:|---:|---:|---:|
| Fresh raw | 512 | 3,591 | 3,591 | 30.033 |
| Fresh staged | 512 | 3,591 | 2,982 | 25.189 |
| Fresh direct wheel | 512 | 2,982 | 2,982 | 25.048 |
| Fresh reverse | 512 | 3,025 | 3,025 | 26.518 |
| Snapshot raw | 2,048 | 36,286 | 36,286 | 4.092 |
| Snapshot direct wheel | 2,048 | 30,306 | 30,302 | 5.789 |
| Snapshot reverse | 2,048 | 30,142 | 30,140 | 13.800 |

Each method draws with replacement using Python's random integer
generator seeded with \(2026121817+j\) in replicate \(j=0,1,2\).
Timing includes proposal draws, retries, final checks and storing
the accepted indices. The replay prints a SHA-256 digest of the
accepted indices as little-endian unsigned 32-bit integers across
replicates. Checking and hashing follow each timed batch.
The complete replay used 0.509 internal CPU seconds on one
low-priority thread, 0.82 seconds elapsed and 65,454,080 peak
resident bytes. GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_cm58wrapcondition.py
~~~
