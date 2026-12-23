# Square divisors across the shift-48 interval

## Protocol · December 21, 2026

Test whether a raw interval can replace a sparse set of
product and first-strike masks in a pooled ordinary parity
query. Use the inclusive limits 2,468,413,344 to 2,911,999,968
from [the clipped study](gfn_clipped.md), keeping all D
coprime to six, including perfect powers and first strikes.
Count every pair \((D,q)\) with
\(q^2\mid(2^{48}D)^{2^{22}}+1\) for prime \(q<2^{32}\).
The forecast is at most two distinct affected D. A larger
count rejects that exception budget. Retain their exact
positions regardless of outcome. Each exception could be
masked as a certified composite.

Enumerate lifted unit roots with sign pairing. With the
44 expected primes this costs 92,274,688 fixed-multiplier
steps and little memory. Aim below five single-thread CPU
seconds including compilation. Check every root location
against direct modular powers on entire smaller residue
systems, for shifts 0, 5, 48 and exponents \(2^a\) with
\(1\le a\le6\) and primes through 173. Require both signs
and an example lost to omitting one sign. Cross-check the
fixed multiplier against wide remainders at physical edges
and sample points. Check every physical exception by direct
power. Fail on a mismatch or incomplete prime or orbit count.
The experiment concerns only square divisors below the
threshold. No prime label or speedup follows from a miss.

## Additional check after the first run

The first run completed in .25 CPU seconds and saw zero
strikes even before the coprimality filter. Use the remaining
budget to challenge the null result by independently sieving
the progression positions, lifting roots from q by a linear
correction and scanning their entire orbit in radix q. Reject
the null on any discrepancy. Audit the exponent weight of
the raw interval independently using the divisor sum of
Euler's totient.

## Exact coverage

Both limits are multiples of six. The band therefore contains
**147,862,208** admissible D from 2,468,413,345 through
2,911,999,967. There are **zero** square strikes in the
entire integer interval, including the excluded residues
modulo six, at the stated depth.

Put \(L=2^{22}\). Any prime q dividing \(N=(2^{48}D)^L+1\)
is odd, and \(2^{48}D\) has order \(2L\) modulo q because
its Lth power is \(-1\). Thus \(q=1+2Lk\) with \(1\le k<512\)
below the cutoff. Trial division gives 44 primes.

For \(m=q^2\) and a quadratic nonresidue c modulo q,
\(g=c^{kq}\bmod m\) satisfies \(g^L=-1\bmod m\).
Indeed \(c^{(q-1)/2}=-1\bmod q\), and raising to the qth
power lifts this equality to m. So g has exact order
\(2L\). The L distinct roots
\[
  D=2^{-48}g^{2j+1}\bmod m,\qquad 0\le j<L
\]
are complete because every root modulo q is simple and
lifts uniquely. The second half consists of the negatives
of the first half. Every m exceeds the top of the band,
so each root needs only one range comparison.

The [first implementation](gfn_theta_raw_square.cpp) walks
by a fixed multiplier \(y=g^2\bmod m\). Precompute
\(v=\lfloor 2^{64}y/m\rfloor\), then use
\(\lfloor xv/2^{64}\rfloor\) for the quotient of \(xy/m\).
The downward error before flooring is less than one,
since \(x<m<2^{64}\). Keeping the provisional remainder
in 128 bits permits a single correction even for
\(m>2^{63}\). Every orbit closed at the expected negative
start after \(L/2\) steps. All 87 small systems agreed with
direct powering at 756,015 residues including 312 roots.
Dropping the negative half missed 47 admissible small roots.

The [second implementation](gfn_theta_raw_square_audit.cpp)
marks every k with \(k=-2^{-23}\bmod d\) for odd d from 3
through 65,535. These divisors are smaller than every
candidate q and cover all composite q. It obtains a root u
modulo q with \(u^L=-1\bmod q\). Write
\(u^L+1=qE\bmod q^2\). The corrected root is
\(u+qEu/L\bmod q^2\), since the derivative at u modulo q
is \(-L/u\). It traverses the full orbit without pairing,
multiplying \(r+qs\) by \(a+qb\) using
\[
  r'=ra\bmod q,\qquad
  s'=(sa+(rb\bmod q)+\lfloor ra/q\rfloor)\bmod q.
\]
The unreduced high digit is at most \(q^2-1\). All 44 columns
and 184,549,376 locations again gave zero interval hits.
The uniform-offset expectation .03987 for admissible D is
only a scale check. The exact result uses no random model.

## Beyond the enumerated columns

For each D write g for the gcd of its prime exponents.
The counts at maximal degrees 2, 3, 4, 5, 6 respectively
are 1,422, 24, 3, 1, 1. Since \(5^{14}\) exceeds the band,
the remaining 147,860,757 rows are primitive. Directly
keeping the largest degree per perfect power and counting
all \(t^a\) for \(2\le a\le13\) with weight \(\varphi(a)\)
each give excess 1,488. The latter works because the valid
degrees are the divisors of g and
\(\sum_{a\mid g}\varphi(a)=g\). The total raw weight is
**147,863,696**.

Extend the [signed marginal assumption](gfn_theta_strip.md#conditional-risk-and-price)
to every raw row, allowing \(g/(kp)\) for a square at
\(p=1+2^{23}k>2^{32}\). In the random signed unit model the
free exponents range over a cyclic quotient of order k.
The image index is \(\gcd(g,k)\le g\), so even with the
sign fixed the strike probability is at most \(g/k\).
Given a strike the lift is unique among p possibilities,
and \(g<p\) preserves uniformity of the lift in this model.
This extension for fixed physical D is an assumption.
Using the older conservative tail bound, the union risk
of even one square is at most
\[
  147863696\,(1.919270195\cdot10^{-11}) < .002837903847.
\]
The result needs no independence between rows. It permits
an ordinary parity query to omit all early square exceptions
at this depth. The aggregate query cost remains unknown.
There is no measured reduction in proof or replay time.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 clang++ -std=c++17 -O3 -Wall -Wextra gfn_theta_raw_square.cpp -o /tmp/gfn_theta_raw_square
rtk proxy /usr/bin/time -l nice -n 19 /tmp/gfn_theta_raw_square
rtk proxy /usr/bin/time -l nice -n 19 clang++ -std=c++17 -O3 -Wall -Wextra gfn_theta_raw_square_audit.cpp -o /tmp/gfn_theta_raw_square_audit
rtk proxy /usr/bin/time -l nice -n 19 /tmp/gfn_theta_raw_square_audit
~~~

On one Apple M4 thread, Apple Clang 21.0.0, the two
executables used .25 and .80 CPU seconds, .26 and .81 wall
seconds and 1,490,944 bytes peak RSS each. Including both
compilations and a .03 CPU-second Python perfect-power
check gives 1.65 CPU and 1.88 wall seconds with peak
102,875,136 bytes in compilation. No GPU or cloud use.
