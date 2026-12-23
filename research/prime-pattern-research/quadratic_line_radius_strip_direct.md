# Three whole-array answers from one lower mean assumption

## Frozen check · 2026-12-18

Use the [single affine strip](quadratic_line_radius_strip.md)
with one fixed 64-bit field element of order \(2^{32}+1\).
Try three independent arrays of lengths \(2^{20},2^{21},2^{22}\)
in this order. Ask one geometric word per array and use
the first nonzero word. Require a discovery floor above
one half for every marginal \(x\) from the assumed lower
bound through the one-slope sieve ceiling. Include all
sampled positions, exterior and composite errors,
sampling failure, lookup, proof and independent replay.

* Keep the four hand intervals for \(z=2^{20}x\) with
  endpoints .1087, .25, .375, .7 and .91. For a tighter
  bound retain the exact finite second moments. Check
  monotonicity up to \(1/8\) and 128 rational closed
  subintervals from \(1/8\) through the sieve ceiling.
  Predict the minimum at the assumed lower endpoint.
* For two independent length-\(2^{22}\) arrays try
  the extra cap \(Wx\le2.88\), \(W=2^{23}\). Compare
  the bounds at caps 1.05 and 2. Use concavity to
  bracket the last passing cap in millionths. Keep a
  failure at the unconditional ceiling.
* Check the priority calculation on every pairwise
  independent affine draw modulo 17 with nested test
  supports of each size and lengths 2, 4 and 8.
  Test actual field decoding on a 4,096-tag prefix,
  including the first and last positions. Measure a
  sequential terminal scan. One low-priority thread,
  no production-size powers, new labels or cloud.

## Fixed population and sampling

Use the [strip estimates](quadratic_line_radius_strip.md)
with \(k=83048208,\ X=2^{2k+1},\ A=X-1\),
\(L\) the 755,450-bit product of 41,003 odd split
primes through \(2^{20}\), \(Y=A/(L\sqrt X)\) and
\(Y_c=(1-2^{-27})Y\). Fix the first \(Q>Y\) congruent
to one modulo \(6700417\prod_{p\le2^{22}}p\), over
primes \(p\). For each array draw independent uniform
\(a,b\bmod Q\). At position \(i\) take
\(y=1+2(a+bi)\bmod 2Q\) in \([-Q,Q)\).
A true flag means \(|y|<Y_c\) and \(N_y=A^2-XL^2y^2\)
is prime. All such labels have at least 100 million
digits. There are more than \(2^{82292757}\) distinct
core labels before primality testing.

Any two positions in a given array are independent
uniform draws because their difference is a unit
modulo \(Q\). Keep zero and nonunit strides and both
signs. Among \(T\le W\) slots a repeated absolute
argument has probability at most \(2\binom T2/Q\),
already covered by this pair law. Use independent
draws across arrays. The marginal \(x\) of a true
flag is one fixed fraction of the signed population.
The sole lower-density assumption is that a fraction
at least \(.87/W\) of positive odd core arguments
give primes. With \(\epsilon=2^{-100}\), rounding,
padding and the one-slope upper sieve give
\[
 p=(1-2^{-27})\, .87/W-\epsilon\le x\le u=8.67\,10^{-7}.
\]
For the marker \(c(j)\) use the coefficient of
\(\Delta^9\) or \(\Delta^{17}\) at the corresponding
positive label, zero for \(|y|\ge Y\). Every true flag
is marked. Deduct the [composite and edge bounds](quadratic_line_radius_strip_slide.md)
on all planned positions, even after an early stop.
The total loss including sampling is
\[
 E_T=T(.0004/W+2^{-45})+\epsilon .
\]

Since \(2^{82292758}<Q<2^{82292760}\), use a single
uniform block of \(B=82292888\) bits per parameter.
For \(r< Q\lfloor2^B/Q\rfloor\) take \(r\bmod Q\).
If any block fails, abandon this attempt. Each failure
costs less than \(2^{-128}\), so even six fit inside
\(\epsilon\). Accepted parameters remain independent
uniform. Three arrays use 61,719,666 random bytes
and at most 61,719,570 bytes for the six parameters.
Two use 41,146,444 and 41,146,380 bytes respectively.

## A single 64-bit word per array

In the field modulo \(t^{64}+t^4+t^3+t+1\) take the
fixed \(\alpha=t^{2^{32}-1}\). The field check and
the two proper-divisor tests give exact order
\(2^{32}+1=641\cdot6700417\). For length \(n\) ask
for the [cyclic masked coefficient](quadratic_line_radius_strip_mask.md)
\[
 \bigoplus_{i=0}^{n-1}\alpha^i c(a+bi)
   =[z^a]C(z)\prod_{\ell=0}^{\log_2 n-1}
       (1+\alpha^{2^\ell}z^{-b2^\ell}),\quad
 C(z)=\sum_{j\bmod Q} c(j)z^j,\quad z^Q=1 .
\]
The tags are distinct through the largest width.
On the first nonzero answer stop and recover one or
two tags. For distinct norm-one tags with sum \(s\),
their product is \(s/\bar s\), with conjugation
\(\bar s=s^{2^{32}}\). This determines the unordered
pair. A pair sum with norm one would force their
ratio to have order three, impossible in this group.
Use the [binary field decoder](quadratic_line_radius_strip.md)
and check that the roots are distinct, in the queried
prefix and sum to the requested word. Count any failed
lookup as a lost run. For recovered indices choose the
least, check its core membership and require the
[quarter-power proof](quadratic_line_proth_fold.md)
\(2^{(N_y-1)/4}=-1\bmod N_y\) and independent replay.
On the event credited below, every recovered index
is a true flag. The fixed tag requires no random draw
or polynomial root estimate.

## Priority among independent arrays

First replace all markers by true flags. If \(K\)
counts the flags in a length-\(n\) array, write
\[
 d_n=\binom n2 x^2,\qquad
 h_n=\max(0,nx-d_n),\qquad b_n=d_n/3.
\]
By the pair law \(E\binom K2=d_n\). Pointwise,
\([K=1\text{ or }2]\ge K-\binom K2\) and
\([K\ge3]\le\binom K2/3\). Thus a decodable one-
or two-flag word occurs with probability \(g\ge h_n\).
An unsafe nonzero word has probability \(f\le b_n\).
Count every such word as a failure, even if its
decoder could return a genuine prime. If the suffix
has success floor \(F\in[0,1]\), independence gives
\[
 g+(1-g-f)F\ \ge\ h_n+(1-h_n-b_n)F .
\]
Start with \(h_n\) at the last array. Apply this
recurrence backwards then subtract \(E_T\) once.
On an interval use the smaller endpoint value of
\(h_n\) by concavity before clipping at zero, and
the right endpoint value of \(b_n\). The multipliers
of each suffix bound used below are nonnegative.

### Three calls through the sieve ceiling

Set \(z=2^{20}x\) and \(n=i2^{20}\) with \(i=1,2,4\)
in order. Use \(h_n\ge iz-(iz)^2/2\),
\(b_n\le(iz)^2/6\). The following rounded hand
bounds suffice. Where only two lower entries are
given, discard the final array's possible successes
and retain its cost. Decimal floors are rounded down.

| \(z\) interval | Lower \(h_n\) | Earlier upper \(b_n\) | Before loss | After loss |
| --- | --- | --- | ---: | ---: |
| .1087–.25 | .102, .193, .340 | .011, .042 | .5038997000 | .503549491383 |
| .25–.375 | .21875, .375 | .0234375 | .5029296875 | .502579478883 |
| .375–.7 | .3046875, .42 | .081667 | .5624186100 | .562068401383 |
| .7–.91 | .455, .1638 | .138017 | .5216638154 | .521313606783 |

For the tighter floor, on \(2^{20}p\le z\le1/8\)
all \(iz\le1/2\), so the finite polynomials give
\(h'_n\ge i/2,\ b'_n\le i/6\) in \(z\). At the
last array \(h_n\le1/2\) and its derivative is
positive. The two-array suffix is at most
\(1/4+1/2=3/4\). Thus each earlier derivative
\[
 h'_n(1-F)-b'_n F+(1-h_n-b_n)F'
\]
is positive by induction. Above \(1/8\) divide
the remaining interval through \(2^{20}u\) into
128 equal closed intervals. The rational replay
bounds each by at least .555934472633 before loss.
At \(p\) the corresponding expression is
.519609203770 or more. This proves the minimum of
the stated moment bound occurs at \(p\). Charging
all 7,340,032 positions gives **.519258995153**.

### Two calls with an additional density ceiling

Take \(n=2^{22}\) twice and set \(y=nx,\ a=(1-1/n)/2\)
in this calculation. For \(y\le1.5\) the two-call
expression before loss is \(F=h(2-h-b)\) with
\(h=y-ay^2,\ b=ay^2/3\). It is strictly concave since
\[
 F''=-2(1+2a)+10ay-8a^2y^2,\qquad
 \operatorname{disc}(F'')=a^2(36-128a)<0 .
\]
For a cap \(Wx\le c\le3\) it suffices to compare
the endpoints \(x=p,c/W\). The charged minimum
over this expanding interval is nonincreasing in
\(c\), so rational bisection brackets the crossing.

| Additional cap \(c\) | Charged floor |
| ---: | ---: |
| 1.05 | .553776170052 |
| 2 | .553776170052 |
| 2.88 | .504083844423 |
| 2.894327 | .500000256918 |
| 2.894328 | .499999970188 |

The last row lies strictly below one half in exact
arithmetic. At \(u\) the clipped \(h\) is zero.
Consequently the two-word calculation needs an
additional upper assumption, or a different bound
on larger flag counts. These are conditional
probability inequalities. No fit, label selection
or statistical confidence interval enters the proof.

## Acquisition budget and reproducibility

Three words use 192 answer bits and 63 formal binary
factors, two use 128 bits and 44 factors. Explicit
expansion still visits 7,340,032 or 8,388,608 taps.
The [cyclic inverse](quadratic_line_radius_strip_mask.md)
exists since \(Q\) is coprime to the tag order.
Except with probability below \(2^{-758}\) per
array, a full orbit costs more than \(2^{41145933}\)
years at one bit per site and 320 decimal GB/s.

Use the [T4 projection](quadratic_line_radius_moments.md)
with 75 days for setup, sampling, decoding, validation
and retries, 1 ms per planned slot, and two paths of
\((4k-1)\cdot.0066899224+2k\delta\) seconds for proof
and independent replay. The 25.722–38.582 day paths
assume a modular doubling costs \(\delta=0,\ .001\)
or one square. The remaining 365-day budget divided
by the number of answers gives these maximum average
seconds per answer, including shared coefficient work.

| Calls | Slots | Free doubling | 1 ms doubling | One square |
| ---: | ---: | ---: | ---: | ---: |
| 3 | 7,340,032 | 6,867,990 | 6,757,259 | 6,127,209 |
| 2 | 8,388,608 | 10,301,461 | 10,135,365 | 9,190,289 |

The resource model charges no training or inference.
Independent checks of the strip and field arithmetic
are linked above. The prime mean and a way to obtain
the high coefficient within these prices remain open.
The next experiment must include actual acquisition
of a whole geometric word, with the same sampling law
and all preprocessing charged.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_direct.py
~~~

The [replay](quadratic_line_radius_strip_direct.py)
on the M4 used .35 user and .06 system seconds,
.54 wall seconds and 59,441,152 bytes peak RSS.
All 15,606 affine counts agreed with the moment
checks, including zero strides. Field setup took
.001394 CPU seconds. The scan recovered indices
0 and 4,095 in .022565 CPU seconds. Linear scaling
gives 23.10656 seconds to visit \(2^{22}\) tags
once, inside the setup and recovery allowance.
