# Entire trace classes with deterministic short witnesses

## Protocol · 2026-12-19

Use the full field count from [blocktheta](quadratic_line_radius_strip_singular_grid_blocktheta.md).
Drop the condition at three from [the unsigned queries](quadratic_line_radius_strip_singular_grid_plainblock.md).
This includes \(3\mid x\), \(N=23\bmod24\), where the old
trace four can fail on primes. Target the exact same two
long doubling segments for every admitted position. For
odd \(t\) with \(r=t^2+4\) prime, test initial trace
\(X=t^2+2\) when \(N\) is nonsquare modulo \(r\).
Use the first 64 such primes. An independent researcher
suggested the same construction with 48. Require the
64-base menu to miss less than \(2^{-32}\) of uniform
searches, including all branches of 30 groups, without
any assumption on the distribution of primes. Verify
the count via CRT and explicit short residue periods.
Do not infer compositeness from lack of a witness.

Use whole progressions at small \((W,a)=(10,3),(11,4)\)
and reserve \((13,5),(14,6)\) with two new starts for
a fresh exact check. Use \(k=3W+9\). Compare both proof
implementations with proved primality on every label.
Require the old base to miss primes at \(3\mid x\).
Include both signs of \(x\), all endpoints, a short
menu control and all square impostors. Check the target
local conditions on all 64 primes and the lowest three
jointly on the complete period.

At lags 19–22 compare the 27–30 answer plans on complete
trace classes alone. Use the same one-sided assumptions
and both false-mark conventions as before. Check whether
28 suffice with 5% adverse tolerance and .04 false mean
per reference group, and whether 29 suffice. Give the
actual depth and remaining cost to compute one answer.
No full-size powers, sieves, training or accelerators.

## A single coefficient with no exclusion at three

Use \(k=166096422,\ n=2k+1,\ q=2^n,\ H=n+2,\ W=2112\)
and \(d=k-W\). For \(s=k-a,\ b=9+18u,\ 0\le u<2^{2040}\),
draw \(u\) uniformly. With \(w=1+b2^{d-1}\), the complete
trace class has
\[
 x_j=w+j2^{s-1},\qquad |j|\le J=\lfloor2^{a+1}\sqrt8\rfloor,
 \qquad N_j=4q-x_j^2.
\]
The full [trace multiplicity](quadratic_line_radius_strip_singular_grid_blocktheta.md) says that the sum
modulo two of ordinary marks \(\tau(N_j)/2\bmod2\) is
\[
 \#\{\alpha\in\mathbb F_q^*:m(\alpha)=b2^{d-3}
                               \bmod 2^{s-3}\}\pmod2 ,
\]
where \(m(\alpha)\) counts \(v\ne0\) with
\(\operatorname{Tr}(1/v)=0,\ \operatorname{Tr}(\alpha v)=1\).
Indeed \(x=1-q+4m\), \(x=1\bmod4\) selects exactly one
sign, and the \(q/4\) shift vanishes. The child at
\(j=j_0\bmod2^\ell\) adds \(j_0 2^{s-3}\) to the
address and increases the exponent of the modulus by
\(\ell\). This count includes \(3\mid x\). In that
case \(N=23\bmod24\) and the older representation by
\(X^2+6Y^2\) cannot be used. The elementary primitive
form parity still equals the prime bit by the same
prime-power exclusion. No class-number bound omitting
leading coefficients divisible by three is used.

The [earlier endpoint proof](quadratic_line_radius_strip_singular_grid_plainblock.md)
applies before omitting a third. There are \(2J+1\)
positions, with \(J-\lfloor J/3\rfloor\) newly admitted.
Each endpoint clears the digit threshold by more than
16 bits. Distinct starts are disjoint as before.
All candidates satisfy the short-index size and distance
bounds with \(b_j=b+j2^{W-a}\), \(A_j=2^{2W+5}-b_j^2\).

| Lag | Positions | New positions | Splits | Root modulus exponent for \(m\) |
| ---: | ---: | ---: | ---: | ---: |
| 19 | 5,931,641 | 1,977,214 | 23 | 166,096,400 |
| 20 | 11,863,283 | 3,954,428 | 24 | 166,096,399 |
| 21 | 23,726,567 | 7,908,856 | 25 | 166,096,398 |
| 22 | 47,453,133 | 15,817,711 | 26 | 166,096,397 |

## An initial trace for every covered position

Take odd \(t\) with \(r=t^2+4\) prime. These primes
are five modulo eight. Set \(X=t^2+2=r-2\) and use
it when \((N/r)=-1\), a small-prime computation even
for the final label. For a prime candidate \(N>|t|\),
quadratic reciprocity gives
\[
      (X+2\mid N)=-1,\qquad (X-2\mid N)=1
\]
in Legendre notation. Thus the two roots \(v,v^{-1}\)
of \(Y^2-XY+1\) are interchanged by Frobenius. From
\((v+1)^2=(X+2)v\) obtain
\(v^{(N+1)/2}=(v+1)^{N+1}/(X+2)^{(N+1)/2}=-1\).
With \(V_i=v^i+v^{-i},\ V_1=X\), this gives
\[
        V_{A_j 2^{2d-3}}+V_{|b_j|2^{d-1}}=0\bmod N_j .
\]
Conversely at each prime divisor of a passing candidate,
the factorization of the trace sum forces the order
of a root to have exact two-part \(2^d\). A repeated
root \(1\) or \(-1\) could never pass. The
[distance argument](quadratic_line_radius_strip_singular_grid_sparseproof.md) then proves
primality. The two short indices, operation counts and
independent negative-trace replay are unchanged for
any successful base. The record must include the base,
the successful congruence and the size hypotheses.
Lack of a base in a finite list leaves the candidate
unresolved. Trace four also remains available when
\(3\nmid x\).

### Unconditional bound on missing a base under uniform starts

For fixed \(j,r\) the map from \(u\) to \(x_j\bmod r\)
is a bijection on residues. The center \(C=2^H\) is
nonsquare modulo \(r\), so \(C-x^2\) never vanishes.
The sum of \((C-x^2\mid r)\) over \(x\) is minus one.
Indeed \(y^2=x^2-C\) has \(r-1\) solutions by
\((x-y)(x+y)=C\), and \(-1\) is square. Exactly
\((r-1)/2\) values fail the base test. For the first
64 such primes put \(L=\prod r\). CRT and a possible
incomplete period give
\[
 \Pr(\text{all fail at }j)
 \le \prod_r\frac{r-1}{2r}+\frac L{2^{2040}}
 <3.715\cdot10^{-20}<2^{-64}.
\]
Here \(L\) has 883 bits and the last prime is 182,333.
Even across 30 pre-sampled groups of fewer than \(2^{26}\)
positions, the probability of **any** such miss is below
\(7.48\cdot10^{-11}\). This covers adaptive selection
because every child is contained in its root. It uses no
conditioning on prime occurrence. For a selected index,
one can reduce \(2^H\), \(2^{d-1}\) and \(2^{s-1}\)
by small modular powers, evaluate the two short coefficients
and use Euler's criterion for each base. The program only
needs these at a final proof, at most 64 small-prime
checks plus their replay. These are charged to setup and
verification in the 75-day reserve. Independent review
derived the same menu construction and checked the
distinction at three.

## Conditional schedule

There is no forbidden residue at three since \(2^H=2\bmod3\).
Every prime above three has the same affine slope in \(u\)
as before. This gives the same one-position prediction and
fixed-square ratio as [wholeblock](quadratic_line_radius_strip_singular_grid_wholeblock.md).
All slots now lie on a single progression, so the upper
pair term uses \(T^2+T/.0665848^2\). The assumptions on
actual prime moments and actual false marks are required
anew on these populations. No physical sieve is applied.

Apply the [recursion](quadratic_line_radius_strip_singular_grid_plainblock.md)
to these four groups alone. The table rounds to seven
decimal places after a .002 query error charge. Subtracting
the extra \(7.48\cdot10^{-11}\) for possible absence of a
base has no effect at the displayed precision.

| Adverse moments | False cap per reference | Convention | 27 calls | 28 calls | 29 calls |
| ---: | ---: | --- | ---: | ---: | ---: |
| 1% | .03 | Scaled | .5000693 | .5811417 | .6435189 |
| 1% | .03 | Fixed | .4864140 | .5743853 | .6420705 |
| 3% | .036 | Scaled | .4675408 | .5437770 | .6032363 |
| 3% | .036 | Fixed | .4512393 | .5355630 | .6013299 |
| 5% | .04 | Scaled | .4395274 | .5115463 | .5684748 |
| 5% | .04 | Fixed | .4209807 | .5018858 | .5658385 |

At 28 calls the 5% schedules share three lag-21 roots
and one lag-20 root. With fixed cap use a final lag-20
group by default. With scaling instead use two lag-19
groups after the first four, with the last by default.
For a lag-21 answer the required congruence on \(m\)
starts at **166,096,398 bits** and reaches 166,096,423
bits after 25 splits. The projected proof and independent
replay cost 51.45–59.14 T4-days using the previous assumed
square and linear rates. With 75 reserve days, 28 answers
have an average allowance of 8.24–8.52 days including
acquisition and decoding. The new base selection only
addresses proof availability. Computing this coefficient
and verifying the statistical assumptions remain open.

## Controls and cost

The [local replay](quadratic_line_radius_strip_singular_grid_allproof.py)
checked all 3,279,864 individual prime residues by square
tables and three complete joint periods at the first
three primes. Each period of length 1,885 had 168 misses.
The two proof paths agreed with proved primality throughout.

| Width | Lag | Positions | \(3\mid x\) | Primes | Old base misses | Composite marks | Max bases tried |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 10 | 3 | 182 | 60 | 13 | 3 | 2 | 6 |
| 11 | 4 | 362 | 120 | 23 | 9 | 2 | 7 |
| 13 | 5 | 724 | 242 | 38 | 15 | 2 | 9 |
| 14 | 6 | 1,448 | 482 | 66 | 19 | 8 | 14 |

The first run expected the three-base control to miss
primes on both splits. It missed 51 positions but zero
primes on the initial split, then 196 positions including
12 primes on the fresh split. That assertion failed after
all proof checks. The corrected summary and schedule ran
from those recorded counts, preserving this adverse result.
There were 1,356 negative positions. These finite controls
measure deterministic correctness, with no fitted ranking.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_singular_grid_allproof.py
~~~

The initial run used 5.67 M4 CPU seconds and 5.87 wall
seconds. The summary and schedules used .08 CPU and
.09 wall seconds. Replaying the previous query schedules
with the shared geometry and optimizer took .26 CPU and
.28 wall seconds and reproduced every entry. Combined
peak RSS 42,532,864 bytes. No full-size powers, GPU or cloud.
