# Counting generalized Fermat bases that contain transform primes

## Scope · December 21, 2026

The [signed transform](gfn_oriented.md) can use a prime q
when \(q=1+k2^{21}\) and \(7q<2^{33}\). An aligned carry
might use factors of its digit radix B shared with the transform.
For \(n=2^{21}\) take \(N=B^n+1\), with

\[
 l=(256\cdot3256033567)^4\le B\le
 h=(256\cdot3536515888)^4,\qquad 2\mid B,\quad 3\nmid B .
\]

The bit lengths before rounding are 332,192,806.248 to
333,192,838.799, rounded to three decimals. Allow any eleven
distinct transform primes with product \(Q\ge10953 B^2\).
This is a relaxed numerical filter motivated by the
[carry guard](gfn_pair_envelope.md). Regenerating the
coefficients, checking their ranges and validating a new
carry are separate obligations.

The first count asked whether requiring five transform factors
could supply enough raw B to reach a modeled 50% chance at
the existing screening depth, even with zero losses. It falls
short under the independent density model. Four factors leave
more flexibility. The following four-factor constructions are
exploratory alternatives and use no prime labels at target size.

## Exact five-factor ceiling

Trial division through the square root over \(1\le k\le585\)
gives 68 primes in descending order \(q_1,\ldots,q_{68}\).
The last possible k, 585, yields a multiple of 71.
For any required \(q_j\) outside the largest eleven, the
best completion of that single field gives
\(q_j\prod_{i=1}^{10}q_i\). If this is below \(10953l^2\),
no completion works even at the bottom of the strip. Exactly
40 primes remain, down to \(275\cdot2^{21}+1\).

Write \(B=uS\) with S a product of five distinct remaining
primes. For each S, take T as the product of the six largest
primes outside S. Then \(ST\) is the maximum permitted Q and
the exact u interval is

\[
 a=\lceil l/S\rceil,\qquad
 b=\min\left(\lfloor h/S\rfloor,\,
              \left\lfloor\sqrt{T/(10953S)}\right\rfloor\right).
\]

For \(F(x)=\lfloor x/2\rfloor-\lfloor x/6\rfloor\) this
contributes \(F(b)-F(a-1)\) whenever \(ST\ge10953l^2\).
Even if S uses the smallest five of the 40, \(u\le8051\).
All eligible primes exceed 8051, so no two five-element sets
produce the same B. This also rules out a sixth required
factor from the eligible set.

Of 658,008 possible sets, 94,789 meet the product bound and
92,841 contain an admissible u. The **1,346,661 distinct B**
break down by number of required primes outside the top eleven.

| Outside | 0 | 1 | 2 | 3 | 4 | 5 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Count | 14,151 | 217,037 | 623,179 | 432,840 | 59,152 | 302 |

A direct enumeration built each largest completion and used
\(\lfloor\sqrt{\lfloor ST/10953\rfloor}\rfloor\) before
dividing by S. The [saved driver](gfn_aligned_supply.py)
separates the required primes from inside and outside the top
eleven. For j outside, the largest possible product of the
others is \(\prod_{i=1}^{11-j}q_i\). Generate only outside
products reaching the resulting minimum, and check the
head-specific completion by binary search. Both implementations
give the same counts. The first pilot started at k=584
and the driver checks the entire interval including 585.

## Four factors with a common transform

Fix the eleven largest primes. Throughout the strip,
\(10953.8884<Q/B^2<21215.938\). With \(S=q_1q_2q_3q_4\),
the exact interval for u is [219786157430, 305877334138].
This alone gives **28,697,058,904** different even u
coprime to three. The following subsets provide deliberately
simple factorizations \(B=2^s d S\) with d prime.

| Shift s | Choice of S | Inclusive d envelope | Distinct B |
| ---: | --- | --- | ---: |
| 9 | Largest four | 429,269,839–597,416,668 | 8,385,890 |
| 18 | Any four of eleven | 838,418–1,836,471 | 9,529,920 |

Intersect the envelope with the precise interval of each S.
At shift 18 the 330 intervals supply 23,771 to 36,205 primes
apiece. Every d is below the smallest of the eleven primes,
so the factorization uniquely determines S and d. The
two shifts are disjoint. At shift nine the count uses a
prime-counting recurrence over floor quotients. Initially
\(C(v)=v-1\). For each prime p in increasing order through
the square root, update in decreasing v for \(v\ge p^2\)
by subtracting \(C(\lfloor v/p\rfloor)-C(p-1)\).
These are exactly the integers with least prime factor p
and cofactor at least p. The arguments are among the
quotients and the small integers stored by the driver.
A separate odd-only segmented sieve in intervals of
\(2^{22}\) integers gave the same 8,385,890 primes.
At shift 18 an ordinary sieve counts each clipped interval.
The recurrence checks both outer cumulative endpoints.

### Order proof for the two prime subsets

Let \(D=dS,\ M=B^n,\ W=D^2,\ F=2^{sn}\). Compute
\(H=3^{M/(2W)}\bmod N\). Require \(H^W=-1\) and
\(H^{W/r^2}\ne-1\) for every odd prime \(r\mid D\).
The [full order argument](gfn_symmetric_carry.md#full-order-certificate)
applies. The first test forces the full two-part F at every
prime divisor of N. With \(O=\operatorname{ord}_N(3)\),
each side condition excludes \(r^2\mid M/O\), so
\(M/O\le D<2^{150}<\min(F^2,\sqrt N)\). This suffices
to prove primality. The full sign is necessary for a
prime by \(N\equiv5\bmod12\). A failed side after
the full sign leaves the number unresolved. At a prime
the uniform nonsquare model puts the union of side failures
below \(1/838418^2+4/q_{11}^2<1.423\cdot10^{-12}\).
Transfer to the fixed witness three requires a separate
assumption. Six direct terminal powers below \(2^{300}\)
need at most 1,800 squares and 1,800 products per copy.

## Supply and cost sensitivity

For a deliberately favorable calculation use the
[conditional probability model](gfn_prime_dependence.md)
with \(p=1.781072417990198\,b/(n\log_2 l)\) at b bits.
Assign this best strip rate to every raw five-factor
candidate, even those that would be screened out. Under
independence the chance is \(1-(1-p)^{1346661}\).

| Depth | Tests for 50% | Five-factor chance |
| ---: | ---: | ---: |
| 79 | 1,636,466 | .434699 |
| \(83+\log_2(5/4)\) | 1,551,582 | .452067 |
| 84 | 1,539,058 | .454743 |

At the middle depth \(p=4.4673571\cdot10^{-7}\). Even
before screening losses the five-factor pool would need a
15.22% higher rate to reach 50%. The raw count is exact
for the stated filter. The probability ceiling relies on
the assigned rates and independence. With just the same
marginal upper bounds the union bound gives .601602.
The two four-factor pools need at least 18.5023% and
16.2812% survival under the optimistic independent rates,
before debits and safety margins.

The main exponent has at least 332,192,505 binary steps
after its leading one, including \(sn-1\) trailing plain
steps. Pricing the rest as mixed at the [earlier rates](gfn_joint_exposure.md)
of 6.450033048 and 6.313053088 ms per mixed and plain
step gives 24.7693 and 24.7394 days per test in shift
order. At 1,551,582 tests this illustration alone costs
105,292 and 105,165 T4-years. It assumes exact transfer
of the ordinary engine prices to this new computation.
It excludes the sieve, terminal powers, recovery, auditing
and independent replay. There is no measured timing or
end-to-end saving. The wider set of possible divisors
\(q=1+k2^{22}\), large d lists and different prime
exposure require new screening and cost measurements.
At a field prime dividing B, \(N\equiv1\) and no inverse
of that factor should be attempted. A small joint
sieve on compact product axes is the next supply test.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B gfn_aligned_supply.py
~~~

The direct pilot, two driver runs and segmented check used
3.26 M4 CPU / 3.79 wall seconds in total. Peak RSS was
29,605,888 bytes. No GPU or cloud work, training or
target primality test.
