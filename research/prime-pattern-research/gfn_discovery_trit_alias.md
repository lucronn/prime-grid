# Can local cube residues replace missing field passes?

## Protocol · December 23, 2026

Start with the [five-field exit](gfn_discovery_trit_coset.md)
and the [compiled wings](gfn_discovery_trit_wings.md).
Test a split with up to fifteen distinct odd primes below
$2^{31}$, at most five of them in the output product T.
Keep the length $2^{21}$, the existing lower bound on B,
the negacyclic wrap, centered input projections in S and
multiplier one. Grant exact coefficient residues, their
modulo-three tags, nearby input digits and the public draws.

* Try to construct two legal opposite-sign inputs with the
  same local observations and different required digits.
  Use three separated copies of a short polynomial vanishing
  at B modulo every nonrotation S prime. Check the full
  inverse of $B-X$, the cube envelope, both predecessor
  signs and the current and previous carries. Distinguish
  the actual field cap from ideal 31-bit primes at a draw
  near one quarter.
* For the existing cap, bound the probability that a common
  independent 13-bit midpoint table preserves both inputs.
  Compare the implied local failure floor with the published
  per-segment allowance. State the scope of this obstruction
  for redundant words, extra information and reachable states.
* On the archived inputs 484 and 538, drop two fixed S primes.
  Seek explicit small polynomials using short equal sums of
  powers modulo each remaining nonrotation prime. Check a
  literal negacyclic cube and an independent packet formula,
  the centered cofactor identities, and deliberate changes
  to divisibility and wrapping. Check the instruction allowance
  for deleting field passes under the published prices.
  Use one low-priority CPU thread and offline arithmetic only.

## Result

Under the current cap of 1,103,626,241, **any such local decoder
using at most 15 fields has a fixed input on which it fails with
probability above $1.7467\cdot10^{-5}$**. The decoder can read
521,503 consecutive positions, including the target and its
predecessor. The [existing allowance](gfn_discovery_trit_envelope.md)
is $2\cdot10^{-11}$ over a whole segment. The argument uses a
uniform guarantee over clean input residues and the incoming
midpoint error bound specified below.

This extends the [sixteen-field guard](gfn_discovery_trit_guard.md)
in a different direction. That result concerns a centered choice
of lift for the all-half input. Here the two inputs give identical
local observations *after* the full inverse of $B-X$ in S, even
when the decoder may choose its lift by an arbitrary function.
The [earlier square argument](gfn_skip_ten_check.md) counted side
states for a different power and carry.

### Scope

Use $n=2^{21}$, $P=B^n+1$, signed rotation $J^n=-I$ and
$H=BI-J$. Write $Q=ST$ for the product of at most fifteen
distinct odd field primes, all coprime to P. T contains at
most five. Write $c=x^3\bmod (X^n+1)$ and $S_i=S/s_i$.
The [carry equations](gfn_discovery_trit_coset.md) at multiplier
one are

$$
u_i=\operatorname{center}_{s_i}(H^{-1}c/S_i),\quad
k=\sum_i S_i u_i,\quad d=(c-Hk)/S,\quad
h=\lfloor H^{-1}d+U\rfloor,\quad e=d-Hh .
$$

In the observation window grant the input digits, all $c\bmod Q$,
$c\bmod 3$, every centered $u_i$, the full public draw table and
the true previous carry. The decoder can also compute any functions
of that information, such as the existing projection from the
$u_i$. The target is the exact output digit. The example requires
distinct output residues in S whenever S has a prime above 3.
The bound does not include messages from outside the window,
information hidden in noncanonical zero words, or extra global
input tags. A proof confined to reachable witness states would
need separate evidence.

## Construction

Let $L=n/8=262144$, $t=4L$ and $R=L-3\cdot464-1=260751$.
Partition Q into three products $A,D,E$ of at most five primes
each, allowing an empty product. For primes below $2^{31}$ each
product is below $2^{155}<B/8$ by the
[minimum radix](gfn_discovery_trit_guard.md#effect-on-the-lift).
Remove primes dividing B from S to get $S'$. There are $2^{465}$
polynomials with 465 binary coefficients and fewer than $2^{465}$
residues at B modulo $S'$. Subtract two whose residues agree.
Since B is a unit modulo $S'$, remove leading powers of X and
choose the sign to obtain

$$
\deg F\le464,\quad F(0)=1,\quad F_i\in\{-1,0,1\},\quad
F(B)=0\bmod S'.
$$

Take $F=1$ if $S'=1$. Fix the two inputs **before any draws** as

$$
x_\pm=\pm F(X)(A+D X^L+E X^{3L}).
$$

Both are valid small-digit representations. There are at most
1,395 nonzero digits of magnitude below $B/8$. At each output
two indices determine the third, giving
$|c_j|\le1395^2(B/8)^3<7.5nB^3$ deterministically.

The raw cube is a sum of shifted copies of $\pm F^3$. Before
negacyclic reduction their starting multiples of L are
$0,1,2,3,4,5,6,7,9$. The last one wraps with a minus into
position L. The only way to make $4L$ is a permutation of
$0,L,3L$. Consequently the copy at t is precisely
$\pm6QX^tF^3$. The window $[t-R,t+R]$ contains no input
support and no other copy. All observed raw residues vanish.

For a prime $s_i\mid S'$ the polynomial $B-X$ divides F over
that field. Dividing each copy by $B-X$ produces a polynomial
one degree shorter, and the target copy is zero in the field.
This is the unique ring inverse image since $P\ne0\bmod s_i$.
For $s_i\mid B$ the inverse is the signed shift $-X^{-1}$,
which still leaves all other copies outside the window.
Thus every local $u_i$ has the **unique centered value zero**
for both signs. In particular $k_t=k_{t-1}=k_{t-2}=0$,
$d_{t-1}=0$ and $d_t=\pm6T$.

## Exact carries

Use $H^{-1}d=H^{-1}c/S-k/S$. At t and $t-1$ the two preceding
raw coefficients vanish. In the signed geometric series for
$H^{-1}$ the terms after the first three have total magnitude
at most

$$
\frac{7.5nB^3}{S}\sum_{j=3}^\infty B^{-j-1}
=\frac{7.5n}{S(B-1)}<2^{-120}.
$$

The two inverse coordinates therefore equal $\pm6T/B$ and zero
respectively, up to this error. For the current field cap,
$6T/B<0.021$. Every midpoint $U_t$ in $[1/4,3/4]$ gives
$h_t=0$ for both signs. Every midpoint at $t-1$ gives
$h_{t-1}=0$. These conclusions also tolerate an additional
floor-input error up to $2^{-14}-2^{-20}$. The output digits
are $\pm6T$, both within the required range. The existing
dot based on centered $u_i$ produces zero local carries too.

For ideal 31-bit fields $6T/B$ can approach 0.568. At
$U_t=4097/16384$ the negative sign can have $h_t=-1$,
so its digit becomes $B-6T$. Both archived radices show this
with the five largest 31-bit octet primes. This wider case
still admits a collision against the input
$F(X)(A+D X^L)$, which has no target copy and gives digit zero.
The positive sign always has $h_t=0$ at that draw. The uniform
probability estimate below uses only the current smaller cap.

## Midpoint probability

Apply the initial recoding $x-H\lfloor H^{-1}x+U+\epsilon\rfloor$
with independent uniform midpoint draws $(j+1/2)/8192$ and
$|\epsilon|\le2^{-14}-2^{-20}$. The [published raw error](gfn_discovery_trit_coset.md#fixed-point-implementation)
is at most 0.000055682 and fits this hypothesis. Reuse of the
same table for the output is allowed. At zero input coordinates
the inverse contribution is below $1/B$, so every draw preserves
the digit recoding floor there. At any occupied coordinate
$|(H^{-1}x)_i|\le1103626241^5/(B-1)<28/8192$.
Exclude the first and last 28 bins there. Both input signs then
remain unchanged. The output draw at t is independent because
t is outside the occupied positions.

The common event has probability at least
$\tfrac12(8136/8192)^{1395}$. On each such table the decoder sees
the same information for both signs and must miss at least one
digit. Averaging over the two fixed inputs leaves one with failure
probability at least

$$
\tfrac14(8136/8192)^{1395}>1.7467\cdot10^{-5}.
$$

The same averaging works for a randomized decoder by coupling
its independent coins. This lower bound concerns the first
cube after valid recoding of an arbitrary fixed input.

## Explicit replay

Keep the five rotation primes, the four smallest of the six
fixed primes, 576,716,801 and the original five T primes.
Sort all fifteen ascending and assign them cyclically to
$A,D,E$. For each nonrotation S prime q seek
$1\pm B^i\pm B^j\pm B^k=\pm B^l\pm B^m\pm B^r\bmod q$.
The first three exponents are distinct in 1 through 44 and
the other three in 45 through 92. A table of left sums and
a scan of right sums give the ten factors written explicitly
in the [replay](gfn_discovery_trit_alias.py). Multiply the
five resulting seven-term polynomials for each case.
These concrete F have larger coefficients than the existence
proof, so the script independently checks all digit bounds.
At each nonzero coordinate exclude
$1+\lfloor8192(|x_i|+1)/B\rfloor$ bins at each end and
multiply the retained fractions exactly.

| Fixture | Degree | Nonzero F terms | Largest absolute coefficient | Nonzero cube terms | Failure floor | Wide $6T/B$ |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 484 | 351 | 288 | 20 | 8,200 | 1.2428% | 0.490671 |
| 538 | 366 | 312 | 39 | 8,576 | 0.1410% | 0.457476 |

Direct sparse integer cubing agreed with a separate signed
radix-$2^{64}$ evaluation of $F^3$ and the eight copy weights.
Both cyclic-wrap controls changed the coefficient at L.
The checker recovered the centered S cofactors, verified the
complete sparse $H S_i u_i=c\bmod s_i$ identities, and computed
the target row independently from the geometric inverse.
Changing $F(0)$ from 1 to 2 broke all ten nonrotation checks
at the target while preserving the raw residue collision.

### Cost boundary

Deleting the single most expensive pass from each
[compiled transform](gfn_discovery_trit_wings.md#comparison-per-trit)
would leave 228,237,312 or 228,704,256 visits. Both exceed the
larger binary allowance of 217,744,615 even with free carry.
Deleting two would leave 212,504,576 or 212,893,696 visits
before carry and dispatch. The local obstruction applies at
that second deletion under the stated assumptions. This
calculation assigns zero elapsed saving.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B gfn_discovery_trit_alias.py
~~~

The final single-thread M4 replay used 2.05 CPU seconds,
2.07 elapsed seconds and 25,542,656 peak resident bytes.
The short factor search and development runs were additional.
No GPU allocation, new candidate outcomes or paid compute.
