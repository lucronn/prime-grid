# How much information can one binary circle sum retain?

## Protocol and pilot · December 21, 2026

Use the [ordinary interior histogram](gfn_circle_large_shift.md#a-sufficient-height-bound-for-every-composite)
for \(N=B^4+1,\ X=B^2,\ B=2^sD\). An interior point has
even positive first coordinate below X and odd positive second
coordinate. Toggle bit \(j=\nu_2(a)\) on each such point.
Predict that no single fixed binary weighting of the bins can
detect every composite on a small analogue of the shift-48
inventory. Look for two singleton signatures and their XOR,
with a prime control, the same s, bit length, and direct screen
through 32. Test \(s=4,\ldots,12\), odd \(D<2^s\) coprime to
three. Reject multiples of 17 in N. Of 2,085 remaining rows,
try the first prime divisor one modulo eight from 33 through
500, retaining exponents one or two with prime cofactor.
Require exact norms and a complete representation count.

The pilot succeeded at \(s=12\) and 94 bits. A second pilot
on Gaussian products found small exponent patterns predicting
all sixteen vectors on bins 3 through 6. This selection used
prime powers and orientations alone, before any large controls.
Keep the exact oriented patterns in the [checker](gfn_circle_gray.py).
In the first pass use primes one modulo eight from 41 through
1,200, at most three distinct, norm at most \(2^{25}\).
In a second pass add every ordered pair with powers 2 and 4
and total norm below \(2^{46}\). Take the smallest available
norm on each pattern. The largest selected norm for the sixteen
targets was 224,942,466,961.

## Before testing all sixteen signatures

Use the same family at \(s=81\) and \(2^{53}\le D<2^{53}+2^{50}\)
with \(D=1\bmod6\), excluding perfect powers. All N have 537 bits,
\(h=\nu_2(X)=162\), and the same 32 cutoff. Impose the smaller
square root at each chosen oriented Gaussian prime, lift through
its prescribed power and use CRT with \(D=1\bmod6\). Scan this
progression in ascending D for a prime remaining cofactor.
Require FLINT primality for every seed prime and cofactor and
direct division through 32. Reconstruct all points by Gaussian
multiplication, checking integrality, distinctness, bounds,
exact norms and completeness by the ordinary representation
count. Require all sixteen signatures without changing the
patterns or base interval. A failure leaves the pilot as the
only measured obstruction. Verify the separate Gray-code formula
by direct counters for exponents one through 256. Treat these
as engineered examples. They do not measure detection rates in
an unselected population.

## Why the exponents produce Gray code

Suppose \(X\) is positive and even and \(N=X^2+1=q^nT\)
for distinct rational primes \(q,T\) and \(n\ge1\). Both primes
are one modulo four because \(-1\) is a square modulo each.
Choose \(\pi=a+ci\) above q, with odd a and even c, dividing
\(X+i\). No odd Gaussian prime divides both \(X+i\) and \(X-i\)
since it would divide \(2i\). Thus the q-part of \(X+i\) is
\(\pi^n\) up to a unit. Hold the orientation above T fixed.
Changing orientations above q gives the points

\[
 Z_j=(X+i)\frac{\bar\pi^{2j}}{q^j},\qquad 0\le j\le n.
\]

The quotient changes exactly j copies of \(\pi\) to
\(\bar\pi\). The real part stays even and the imaginary part
odd. Take absolute values of both coordinates. Conjugation
changes the T orientation, so these points are distinct.
They exhaust the ordinary even-odd positive representations
by Gaussian unique factorization. The endpoint is \(j=0\).

More generally, for an oriented partial product \(A=r+wi\)
of Gaussian divisors of \(X+i\), with r odd and w even, the
new real coordinate before taking its absolute value is

\[
 \frac{X(r^2-w^2)+2rw}{r^2+w^2}.
\]

The denominator is odd. If \(1+\nu_2(w)<h=\nu_2(X)\), the
valuation of this coordinate is exactly \(1+\nu_2(w)\).
For \(A=\pi^j\), the imaginary part has valuation
\(\nu_2(c)+\nu_2(j)\). Indeed for odd j the term
\(ja^{j-1}c\) has lower valuation than every remaining
imaginary term. Each subsequent squaring doubles the
imaginary part times an odd real part.

Put \(u=1+\nu_2(c)\). Under the sufficient condition
\(u+\lfloor\log_2 n\rfloor<h\), every interior point falls
in bin \(u+\nu_2(j)\). The parity in bin \(u+t\) is

\[
 \left(\left\lfloor n/2^t\right\rfloor-
       \left\lfloor n/2^{t+1}\right\rfloor\right)\bmod 2.
\]

These are the XORs of adjacent binary digits of n. The whole
mask shifted down by u is the reflected Gray code
\(n\mathbin{\mathrm{XOR}}\lfloor n/2\rfloor\).
The checker also verified the parity recurrence through 256.
This construction uses known Gaussian divisors to design
counterexamples. It supplies no cheap feature on unknown inputs.

## Realized controls

The 94-bit pilot gave \(D=2453,2587,2863\) with respective
odd bins \(\{3\},\{4\},\{3,4\}\), and \(D=2455\) prime.
To reject both singletons a fixed XOR must weight each bin
by one, which cancels on the third composite.

The 537-bit run passed on the fixed patterns. Mask bit zero
means depth 3, bit one depth 4, and so on. All other bins
are empty. The offset starts at zero in each CRT progression.

| Mask | D | Offset | Interior points |
| ---: | ---: | ---: | ---: |
| 0 | 9007199254741387 | 65 | 0 |
| 1 | 9007199254750027 | 36 | 1 |
| 2 | 9007199254743313 | 5 | 1 |
| 3 | 9007199255773141 | 102 | 2 |
| 4 | 9007199254912411 | 111 | 1 |
| 5 | 9015833093395663 | 27 | 14 |
| 6 | 9007199258362069 | 113 | 2 |
| 7 | 9007199312597665 | 59 | 5 |
| 8 | 9007199255637319 | 144 | 1 |
| 9 | 9019426952750683 | 76 | 14 |
| 10 | 9011924978814733 | 3 | 14 |
| 11 | 9007199390239693 | 69 | 5 |
| 12 | 9007199279515021 | 62 | 2 |
| 13 | 9007200495741307 | 76 | 5 |
| 14 | 9007199370750679 | 32 | 5 |
| 15 | 9007204229391547 | 38 | 8 |

The scan visited 1,034 progression positions. The main
checker used FLINT primality proofs for each seed prime and
remaining cofactor, including N itself on row zero. For
seed exponents \(e_i\), varying the copies conjugated above
each prime independently and holding the residual prime
orientation fixed gives \(\prod_i(e_i+1)=\tau(N)/2\) distinct
positive even-odd points, including the endpoint. The direct
enumeration checked the count, exact divisions, bounds,
distinctness and norms for every row.

A second calculation formed every partial product A directly
and used the valuation of its imaginary part without rotating
\(X+i\). It reproduced all 80 interior contributions in
aggregate and all sixteen masks. GMP via gmpy2 2.3.2 checked
each residual with 50 requested probable-prime rounds as a
sanity check. This reused the same patterns and inputs.
The first replay rounded D in a JavaScript number conversion
above \(2^{53}\). Passing its decimal digits directly to
Python recovered the exact integers. The primary checker
kept all arithmetic in Python integers and FLINT.

## Adaptive lower bound on these inputs

Restrict attention to classifiers whose only varying inputs
are answers to binary linear probes of the parity histogram.
Any common metadata, affine offsets and arbitrary adaptive
choices of weights are allowed. On the prime's path through
k probes, the response differences from the prime impose at
most k homogeneous linear constraints on the four active
bits. At least \(2^{4-k}\) of the sixteen vectors satisfy
them for \(0\le k\le4\). Every such vector follows the same
path by induction on the queries. Hence a classifier keeping
the prime also keeps at least \(2^{4-k}-1\) composites.
Four direct coordinate probes suffice on this panel.

For one-sided randomized classifiers, fix the random tape
and apply that count, then average over tapes. Some fixed
composite passes with probability at least
\((2^{4-k}-1)/15\). This is an exact worst-case obstruction
for the constructed inputs. The panel was deliberately selected
to cover the four-bit space, so it gives no estimate of the
frequency of a collision on unseen exponents. Its bound does
not cover input-dependent information from D, nonlinear
probes, a full 64-bit answer or a restriction to the
100-million-digit inventory.

## Cost and replay

Run the exact checker on the local cached environment.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint==0.9.0 --python 3.12 python -B -u gfn_circle_gray.py
~~~

On an Apple M4 the checker used 2.82 CPU seconds, 2.89 wall
seconds and 34,537,472 bytes peak RSS. Including the pilots
and both replays gives 3.41 CPU seconds and 3.69 wall seconds.
There was no training, GPU work or cloud use. These checks
give zero credited campaign savings. The
[matched campaign projection](gfn_wave.md#projected-cost-at-matched-odds)
is 112,825.407822 T4-years at modeled probability .500088250031.
The separate [shift-48 requirement](gfn_circle_large_shift.md#annual-performance-requirement)
is 6.295648 seconds per input in the slower .99-density case,
with final testing and proof reserves already deducted.
The next useful test is a costed way to compute multiple
parity bits together on an unfactored input. A reduction in
the number of output bits alone leaves the cost of extracting
them open.
