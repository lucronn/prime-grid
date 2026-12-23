# Calculating the first divisor hit and all later gaps

The [previous spacing rule](grid_parallel_sqreplicate.md) needed two
known hits per trial prime. This version starts from the small trial
prime alone. It reproduced **all 42,399 matches** of the same 4,210
trial primes on the original grid, including all cases with fewer
than two prior observations. It correctly identified 135 empty lists.

On 32 adjacent grids it reproduced **1,356,193 matches** about **4.2
times faster** than 32 separate scans in two single-thread runs.
For any one height these 4,210 primes together can strike at most
**55,156 of 52,397,582 positions**. This is an upper bound of 0.1053%
before accounting for overlap and earlier exclusions. The gain in
sieve throughput has limited effect on the cost of finding a prime.

A separate comparison using primes dropped by an earlier restriction
eliminated **9,547 further candidates**, leaving **6,796,368 unresolved**.
[Rotation replay](grid_parallel_sqrotate.py) · [Comparison and loader](grid_parallel_sqcomplement.py) · [Divisor records](grid_parallel_sqcomplement.u32le)

## New exclusions on the original grid

The [selector](grid_parallel_sqselect.md) required 32 to divide the
multiplicative order of five at the trial prime p. That restriction
was relevant to the earlier cycle experiment. I reversed this condition,
keeping all other selection steps, including the quadratic form, period
test and projection onto occupied grid cells. Each interval used the
same starting mask as its earlier comparison. I applied the combined
results only to positions still open after the [previous experiment](grid_parallel_sqreplicate.md).

| Interval of p | Selected primes | Predicted matches | Actual matches | Distinct positions in earlier mask | Newly removed |
|---|---:|---:|---:|---:|---:|
| 70,000,000 to 300,000,000 | 2,270 | 6,920.05 | 6,839 | 6,832 | 6,810 |
| 300,000,000 to 536,838,145 | 2,273 | 2,838.32 | 2,829 | 2,828 | 2,737 |

All endpoints are open on the left and closed on the right.
The forecasts come from the earlier spacing score. The new rotation
and the [independent line sieve](grid_parallel_sqlines.cpp) agreed on
every match. The saved file records one verified factor per new r.
A separate reader checked all 3,259 distinct divisors by trial division,
computed the exponents using 85-digit decimal arithmetic, confirmed all
9,547 congruences and cleared each bit exactly once. The packed mask
in ascending r, low bit first, has SHA-256
~~~text
4d5c1eb30c53144c0617c2c14233b92eb49a9e3d0e8cef96ba82d0fa568237cb
~~~

~~~python
from grid_parallel_sqcomplement import survivor_flags
flags = survivor_flags()  # flags[r-1] is 1 when the position remains open
~~~

## From a trial prime to a rotation

Keep \(1\le r\le R=52,397,582\) fixed and allow height \(H+2j\)
with \(H=83,048,203,\ j\ge0\). The [certified grid slope](grid_parallel_sqshort.md)
gives \(k=\lfloor Lr/S\rfloor\) with \(L=5395326771760153551,\ S=2^{64}\).
The candidate is
\[
 v=H+2j-r-2k,\qquad N_{r,j}=1+4^{2v+1}9^{2r+1}.
\]
Only \(j=0\) uses the previous survivor mask. Each additional height
has different labels.

For a prime pixel \(p=1\bmod12\) use a primitive root g and
\(4=g^\alpha,\ 9=g^\gamma\bmod p\). FLINT evaluates these two
ordinary logs at primes below 537 million and the replay checks both
powers. The condition for a factor is
\[
 C r+E k=T+Ej\bmod (p-1),\quad
 C=2(\gamma-\alpha),\quad E=-4\alpha,\quad
 T=(p-1)/2-(2H+1)\alpha-\gamma .
\]
Divide the coefficients, target and modulus by their common factor
\(\gcd(C,E,p-1)\), rejecting the prime if that factor fails to divide T.
Use the same letters for the reduced coefficients and m for the new
modulus. With \(d=\gcd(E,m)\), solve the unique \(Cr_0=T\bmod d\)
for \(1\le r_0\le d\). Then
\[
 r=r_0+dx,\quad h=m/d,\quad k=b+ax+j\bmod h,\qquad
 b=\frac{T-Cr_0}{d}(E/d)^{-1},\quad a=-C(E/d)^{-1}\pmod h .
\]
Set \(A=Ld-Sa,\ B=Lr_0-Sb,\ M=Sh\).
A factor at layer j is exactly
\[
                  (B+Ax-Sj)\bmod M < S .
\]
For example 355,101,793 gives \(r_0=d=1,\ b=89350,\ a=21818,\ h=194683\).
The first hit is \(r=1032764\). The two basic gaps are 31,240
and 1,444,821. Their sum is the third gap.

## First entry without scanning positions

For a window \([0,W)\), start with the full interval of length M.
The rotation has an upward move of size \(u=A\bmod M\) and a downward
move of size \(v=M-u\), each costing one index step. Maintain the
first visit to the current interval and the two moves for first returns.
The interval length is \(u+v\). In the lower part \([0,v)\) use the
upward move and in \([v,u+v)\) use the downward move.

* If \(u\ge v\) and \(u\ge W\), shorten to \([0,u)\). A move into
  the removed end returns by the downward move. Replace u by \(u-v\)
  and add the two step counts for that move.
* If \(v>u\) and \(v\ge W\), shorten to \([0,v)\). The analogous
  replacement is \(v-u\). A first visit in the removed end goes down by v.

The implementation batches identical reductions by integer division
and advances the initial phase by the moves needed to stay in the
shorter interval. This terminates since \(\gcd(A,M)<W\). For the
grid windows the gcd is at most \(hd<S\), as L is odd and
\(\gcd(A,S)=\gcd(d,S)\). Once both moves are shorter than W, the
current interval still contains \([0,W)\). A phase outside the target
enters it by one downward move. On subsequent visits take the upward
or downward move if it fits, otherwise both in sequence. This gives
the [three exact gaps](grid_parallel_sqreplicate.md). Exhaustive
small rotations checked the first and next hit in 76,052 cases.

For \(J\le h\), the window \([0,JS)\) gives all matches across J
heights at once. The quotient of the phase by S gives the particular
height. Counting matches over arbitrary J needs just two Euclidean
floor sums per prime, over indices with \(1\le r_0+dx\le R\).
\[
 \sum_x\left(\left\lfloor\frac{B+Ax}{M}\right\rfloor-
             \left\lfloor\frac{B+Ax-JS}{M}\right\rfloor\right).
\]
For \(J=2^{20}\) this counted 44,240,277,685 divisor incidences over
54,942,846,943,232 positions in 0.035–0.039 CPU seconds after setup.
Several divisors can strike the same position. Counting gives neither
the positions nor the prime count.

## Cost and upper limit

| Operation | First run, CPU seconds | Second run, CPU seconds |
|---|---:|---:|
| Build all 4,210 progressions | 0.724 | 0.751 |
| Generate one grid from those progressions | 0.034 | 0.036 |
| One native independent scan | 0.132 | 0.138 |
| Generate 32 grids together after setup | 0.222 | 0.227 |
| 32 native independent scans | 3.935 | 4.124 |

The 32-grid speed ratios include setup and writing all triples for both
methods. Both begin with the same selected primes. Compilation, selection,
sorting and the independent verification are outside the timers.
The native reference repeated the previous lattice calculation at each
height. Every triple matched after sorting. A separate pass evaluated
the defining formula at every returned position. Setup costs more than
one native scan. The 32-grid comparison measures reuse against repeating
the earlier single-grid algorithm.

To bound every possible individual height, fix the first hit index
\(x_0\). All subsequent hits have differences \(y=x-x_0\ge0\) less than
the number of allowed indices. Their signed residues \(Ay\bmod M\) must
lie together in an interval of S consecutive integers containing zero.
Generate every possible difference in \([1-S,S-1]\) by one rotation
with initial phase \(S-1\) and width \(2S-1\). A sorted sliding window
bounds the largest cluster. For each of the 4,210 primes the replay
also found an integer height attaining that prime's bound, checked its
count by floor sums and verified every hit by modular powers. The largest
individual maximum is 272 for 355,101,793 at \(j=112263\).
Summing the maxima allows a different height per prime and gives the
55,156 upper bound at every common height.

These trials do not provide a reliable way to rank the remaining
candidates by primality. A [separate projection bound](grid_parallel_sqceiling.md)
quantifies the ties on the earlier snapshot. The [eleven-term count](grid_parallel_sqfactorial.md)
addresses prime detection directly.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_sqrotate.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_sqcomplement.py
~~~
