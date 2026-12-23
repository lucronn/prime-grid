# An eighth-root screen for 7,189,692 quartic candidates

One modular power per trial prime, with 21 exceptions for root
selection, extended the [earlier screen](grid_heritage_supply.md)
from \(2^{27}\) to \(2^{28}\). This ruled out **257,143 more
composites** and left **6,932,549 candidates** of unknown primality.
Generating the new trial primes and screening the existing list took
0.592 CPU seconds. The gain from this extra screen is a
factor of 1.0371 in prime fraction if the list contains primes.
[Launcher](grid_heritage_bands.py) · [Native comparison](grid_heritage_bands.cpp)

## All four forbidden residues with one power

Put \(L=2^{27},\ s=82589933,\ h=458270,\ A=2^h(2^s-1)\).
The labels are \(n_v=1+(Av)^4\) for \(1\le v<L,\ (v,6)=1\).
At any odd prime divisor q, Av has order eight, so \(q=8k+1\).
The known primality of \(2^s-1\) gives \(A\ne0\bmod q\) in this range.

Choose a quadratic nonresidue b. Then \(u=b^k\) has \(u^4=-1\)
modulo q. Directly compute
\[
 r=(bA^8)^{k-1}\,bA^7\bmod q,\qquad u=Ar\bmod q.
\]
Indeed \(8k=q-1\), so \(r=b^k A^{q-2}\). This combines the eighth
root and the inverse of A in one power. The four roots for v are
\(\pm r,\ \pm r u^2\). For each sign pair, keep the unique odd
representative from 1 through \(q-1\). Since \(q>L\), the two
representatives cover every possible hit. Discard any outside the
grid or divisible by three, then look up the corresponding bits of
the previous screen.

For b use the first odd prime through 53 for which q is a nonsquare
modulo b. Quadratic reciprocity gives the required sign because
\(q=1\bmod4\). A table of 54 by 54 booleans suffices. Only 21 of
1,756,523 new trial primes required the fallback search using Euler's
criterion.

The Mersenne form shares short computations of the two powers of
two. Retain \(2^{\lfloor h/2^j\rfloor}\bmod q\) as the binary
prefixes of h are evaluated. The exact identity
\[
 s=180h+28+\sum_{j\in\{3,4,5,9,12,13\}}\lfloor h/2^j\rfloor
\]
gives A in 31 modular reductions, including the final multiplication.
The chain for 180 uses \(2,4,5,10,20,40,45,90,180\).

## How often two candidates share a strike

| Candidates hit by one new q | Zero | One | Two | Total incidences |
|---|---:|---:|---:|---:|
| All grid positions | 521,520 | 843,650 | 391,353 | 1,626,356 |
| Prior survivors | 1,504,726 | 241,652 | 10,145 | 261,942 |

The 10,145 double strikes supply **7.75% of surviving incidences**.
Of all 261,942 incidences, 4,799 strike a label already hit by
another q in the new interval. Among the 391,353 raw pairs, 275,169
had zero surviving endpoints and 106,039 had exactly one.

For two distinct hits \(v,w\), their ratio is a signed square root
of minus one modulo q. Thus \(q\mid(v^2+w^2)/2<L^2\). **Each pair
can share at most one prime above L**, and no shared prime can
reach \(L^2\). The first double strike among prior survivors has
\[
 q=134234473,\quad v=21182723,\quad w=64496273,\quad
 (v^2+w^2)/2=17165773q.
\]
To verify a strike, check the quartic equation at one endpoint
as well as the geometric condition.

## CPU comparison and checks

| New-interval method | CPU seconds per pass |
|---|---:|
| Original sieve, including per-root substitution checks | 1.1347 |
| Fixed small b, separate Fermat inverse | 0.5120, 0.5058 |
| Fixed small b, Euclidean inverse | 0.4830, 0.4759 |
| Fixed small b, combined power | 0.4327, 0.4345 |

The last three use the same table, shared prefixes and odd-root
selection. Each makes a copy of the starting mask and saves all
root pairs. The combined power gave **1.17×** the throughput of the
separate Fermat inverse and **1.11×** that of the Euclidean inverse
on this replay. The original method includes extra work finding
and verifying roots. All timings refer to small-modulus screening.

The one-thread benchmark added 0.1585 CPU seconds for the prime
sieve and shared arrays, 1.2585 to rebuild the old mask and 0.3434
for an independent audit. The mean combined pass plus common setup
cost 2.30 microseconds per distinct new rejection. The full replay
including controls, repeated timings, mask comparisons and reports
used 5.920 CPU seconds plus 0.414 for compilation. These figures
exclude optional CSV output.

All three new methods agree on both odd roots at every new q and on
every survivor bit with the original sieve. The audit recomputes A
as \(2^{s+h}-2^h\), substitutes both roots at each q, checks the
sum of squares and rebuilds the rejection mask. The final survivors
sum to 465,255,793,382,247 with first v equal to 1 and last v equal to
134,217,701. The FNV64 checksum is 76915a6afb8317aa.

~~~sh
rtk proxy nice -n 19 python3 -B grid_heritage_bands.py
~~~

The optional argument **--pairs output.csv** writes a new file
containing q, both raw multipliers and two previous-survival flags
for each of the 391,353 raw pairs.
