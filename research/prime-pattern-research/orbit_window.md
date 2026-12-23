# Telescoping order screens

## Protocol · 2026-12-16

On the [ordinary TF28 population](eta.md) write \(N=K2^v-1\)
after moving all powers of two in \(k\) into \(v\). For odd
\(a>0\), \(E=a2^L\), take the product of \(1+2^{a2^j}\)
for \(0\le j<L\). Test whether its gcd with \(N\) is the
quotient of the two endpoint gcds at exponents \(E,a\)
and whether the upper endpoint suffices when including odd
orders. Include prime powers, full-modulus zeros, signed
collisions and odd orders. Seek the exact scope of replacing
base 2 by the small multiplier, especially when \(a\mid v\).

* Check all odd moduli 3 through 511, odd \(a\) through 31
  and \(0\le L\le6\) by direct products, individual gcds,
  endpoint division and the order at prime powers. Include
  the repeated-factor case 9. Check index residue restrictions
  for every odd prime through 65,536. On \(5\le v\le17\)
  and odd \(3\le K\le31\), compare the lifted power with
  the direct reduction for both signs and small offsets.
  Attempt to falsify the proper-divisor shortcut.
* On the reused \(n=7,9,11,\ k=1\bmod3,\ 1\le k\le64\)
  controls, deduplicate before TF64. Compare uniform, TF997,
  a literal window with \(a=\operatorname{lcm}(1,3,5,7,9)\)
  and \(L=5\), its endpoint quotient, the upper endpoint
  alone, and the same three methods with \(a=n\).
  Use proper gcds only. Charge generation, the probe and
  the V proof with U replay. Existing labels are diagnostic.
  No model fitting or use of the reserved sets.
* Bound the sum of \(1/p\) over all reachable primes above
  \(2^{28}\) for **every** exponent \(E\le2^{52}\).
  Try for below 0.08 even including odd orders. Charge each
  order once via \(\Phi_d(2)\), power-of-two residue classes
  of \((p-1)/d\) and a weighted divisor bound. For a window
  optimize the odd part and length using this bound at fixed
  endpoint budget. Compare to the same bound allowing all
  powers in the range, even when chosen per candidate.
  Distinguish reciprocal mass from actual counts.
* On the actual block grant a whole family of powers for
  free. Include all \(E\) dividing any positive
  \(qv+r\) where \(q\ge0\) and both operands of
  \(K^q 2^{\max(0,-r)}-2^{\max(0,r)}\)
  have at most **256 bits**. This includes choices depending
  on the candidate and divisors selected after seeing other
  outcomes. Test both signs of this short relation, giving
  an upper envelope even for hits of \(2^E+1\). Require
  a direct small check of the union, including duplicate
  removal. If the relation is zero, count the position as
  possible unless it is already excluded algebraically.
  Compare an example window at target size to the [GMP
  descent](orbit_binomial.md) and price a complete pass.
* Draw fresh independent affine pairs as in the [previous
  audit](orbit_binomial.md). Use 64 blocks of 64 raw slots
  each, screening through 8,192 and dropping pure powers of
  two. Count any gcd above \(2^{28}\) as possible, even
  when composite. If all miss, try to certify fewer than
  a quarter of the actual survivors hit, at randomization
  risk below \(2^{-64}\). A hit makes that planned conclusion
  inconclusive. Do not regenerate the mask or run any
  target-scale Lucas tests. Retire the bank if even free
  elimination misses 10×. Keep numerical Jacobi signs and
  other ranking features outside the audit.

### Joint experiment after the order audit

The 256-bit audit found no possible hit and the reciprocal
calculation gives a small projection even for all 62-bit
orders. Test the combined gain with sign ranking on the
independent [wide comparison](orbit_transcript.md). Seek an
unconditional finite bound on the best **joint** selector
there. Give it up to \(2^{40}\) screened proposals and
15 attempts. Retain all four original sign budgets.

* Along each generic path permit gcd and whole-equality
  tests whose possible nonzero substituted integers divide
  some nonzero \(A\) with \(\log_2 |A|\le 2^b\).
  Test \(b=125,4096,8192,32768\). Allow the menu to depend
  on prior signs, always charging its entire possible support
  when a hidden numerical input selects a member. Grant
  all the observations free. Include the possibility that
  an exceptional prime triggers a different branch. Seek
  a joint chance below 50% even at \(b=32768\).
* Improve the 24-sign progression estimate by using exactly
  one full final period as the shift range when feasible.
  Try \(z=2^{2000000}\), a 16-million-bit final period,
  and primes above \(2^{27}\) or \(2^{30}\) for the final
  small-prime groups. For the latter prove the needed
  primorial bound by the factorial ratio with divisors
  1, 2, 3, 5 and 30. Verify the floor weights and finite
  constants. Test full-period differencing numerically on
  the small moduli from the sign controls.
* In each cell, re-sieve by factors of \(A\) outside the
  sign and trial support. Try degree 31/32 truncation, then
  a reciprocal tail and a counting bound for the largest
  primes. Keep the sign and sieve density joint when
  dividing by survival. Bound the gain within a cell
  separately from the prime probability. Compare against
  the all-orders projection on the complete progression.
  No extrapolation of a wide-progression bound to the
  short TF28 mask. Check any adaptive argument by a
  second review before crediting it.

## What the endpoints measure

For odd \(N>1\), write \(D(s)=\gcd(N,2^s-1)\).
With \(a\) positive odd,
\[
 \gcd\left(N,\prod_{j=0}^{L-1}(1+2^{a2^j})\right)
 =\prod_{j=0}^{L-1}\gcd(N,1+2^{a2^j})
 =D(a2^L)/D(a).
\]
The product telescopes. Every prime dividing its denominator
\(2^a-1\) sees all the displayed plus factors as 2. Likewise
each prime dividing one plus factor sees all later ones as 2.
Thus all the factors are pairwise coprime, including the lower
endpoint, which justifies dividing gcds even for nonsquarefree
\(N\). For each \(p^h\mid N\) it contributes a factor \(p\)
to the answer at level \(h\) precisely when
\(d=\operatorname{ord}_{p^h}(2)\) is even and divides \(E=a2^L\).
For example the entire modulus 9 divides \(1+2^3\).
A proper divisor always certifies compositeness. Here a prime
input \(N=7\bmod8\) would have odd order by Euler's criterion,
so even a full-modulus hit of the plus product rules out such
a prime. The controls kept full hits to use the same criterion
across implementations. When only the existence of a nonunit
matters and odd orders are also of interest, use \(D(E)\).
A whole hit there may require splitting or independent testing.

On \(N=K2^v-1\), \(\operatorname{ord}_{p^h}(K)=d/\gcd(d,v)\).
For **odd** \(v\), taking \(a=v\) makes the endpoint quotient
exactly
\[
 \gcd(N,K^{2^L}-1)/\gcd(N,K-1).
\]
For a proper odd divisor \(a\mid v\) this is only an upper
envelope. At \(v=5,K=9,a=1,L=2\), \(N=287\) gives the
true quotient 1 and the multiplier quotient 41. There were
70 strict inclusions in 1,275 odd-\(v\) checks and 312
mismatches at even \(v\). More generally for \(qv+r>0\)
and either sign use
\[
 \gcd(N,2^{qv+r}\pm1)=
 \gcd\left(N,K^q2^{(-r)_+}\pm 2^{r_+}\right).
\]
Multiply by the units \(K^q\) and \(2^{(-r)_+}\) and use
\(K2^v=1\bmod N\). Evaluate the right side using just the
residue of \(N\) via a short modular power.

## An audit covering all short relations at once

Allow any \(E\) dividing \(qv+r>0\) in the protocol. At a
hit prime \(p\) with \(2^E=\pm1\bmod p\), raising to the
appropriate power gives one of the two tested signs at
\(qv+r\). Even an arbitrary choice of eligible powers per
input stays inside this union. Test \(q=0\) at \(1\le r<256\).
For \(q\ge1\), increase \(q\) until \(K^q\) exceeds 256 bits
and take \(\operatorname{bitlength}(K^q)-256\le r<256\).
These are exactly the permitted pairs since \(v\ge256\).
Omit a minus test with even \(q,r\). Its difference of squares
is the product of the two half-size tests, including recursively
omitted tests. Every **prime** hit survives this reduction.
The raw audit can discard spurious composite gcds made up of
smaller factors. Every genuine TF28 hit has a prime factor
above \(2^{28}\) so at least one remaining gcd exceeds the
cutoff. Pure powers of two are excluded by the ordinary sieve.

Using \(Q=2^{31}-1\), map \(x=(Aj+B)\bmod Q\) to
\(k=1+3\lfloor89478486x/Q\rfloor\) for 64 slots in each
of 64 independent blocks. The [recorded pairs](orbit_window_audit.py)
come from two independent uniform draws per block. As in
the [previous audit](orbit_binomial.md), each slot has at
least 23 preimages per raw multiplier and distinct slots
within a block are pairwise independent. If at least
\(\lceil7766338/4\rceil=1941585\) ordinary positions hit,
each block has mean hit count at least
\(64\cdot1941585\cdot23/Q>1.330866\), with variance at most
its mean. Cantelli bounds the chance that all blocks miss
by \((1+1.330866)^{-64}<2^{-78.13}\).

Of 4,096 draws, 778 passed TF8192. They gave 3,012,071
pairs, 5,201,160 actual gcds, 207 small hits and zero
possible hits above \(2^{28}\). This certifies **less than
4/3×** yield from free elimination across the entire union
at the stated false-certification risk. The calculation
uses the fixed mask size and fresh sample randomization.
It does not require a prior on the unknown prime count.

## A uniform bound for any individual window

Set \(B=2^{28}\). For a fixed \(E\), every prime \(p>B\)
of order \(d\mid E\) divides \(\Phi_d(2)\). The cyclotomic
product formula and
\(\prod_{j\ge1}(1-2^{-j})\ge(1/2)(3/4)(1-\sum_{j\ge3}2^{-j})
>1/4\) give \(\Phi_d(2)<2^{\varphi(d)+2}\).
There are at most \(J=(\varphi(d)+2)/28\) such primes.

Write \(p=1+td\). For odd \(d\), \(t=0,-2d^{-1}\bmod8\)
as 2 is then a square modulo \(p\). For even \(d\),
\((2/p)=(-1)^t\). At \(d=2b\) with \(b\) odd, this gives
\(t=0,b^{-1}\bmod4\). At \(v_2(d)=2\) any \(t\) is allowed,
and at \(v_2(d)\ge3\) it must be even. In the four successive
cases write \(g=4,2,1,2\). The allowed indices occupy
\(c=2,2,1,1\) classes respectively modulo \(cg\).

Each class with \(j\) hits contributes at most
\(1/B+\log(1+cgdj/B)/(cgd)\) to the reciprocal sum,
by integrating the decreasing function after its first term.
Concavity across classes and dropping the additive 2 in
\(J\) at cost \(1/(14B)\) bound the contribution per order by
\[
 \frac{29}{14B}+
 \frac{\log(1+gd\varphi(d)/(28B))}{gd}
 \le \frac{29}{14B}+
 \frac{\varphi(d)^{2/5}}{(gd)^{3/5}(28B)^{2/5}}.
\]
For the last inequality put \(y=\log(1+x)\). We need
\(e^y-1\ge y^{5/2}\), immediate through 1. Above 1,
\(e^y-1\ge y e^{y/2}(1+y^2/24)\) by the hyperbolic sine
series. The minimum of \(e^{y/2}y^{-3/2}\) is at 3 and
the function decreases up to 3. Use its value at 2 on
\([1,2]\) with the factor \(25/24\), and at 3 thereafter
with \(7/6\).

Sum over divisors, omitting odd \(d\) for a window. The
second term factors over primes, treating 2 separately.
For an odd prime \(p\) the weight of exponent \(j\ge1\)
is \(w_j(p)=(1-1/p)^{2/5}p^{-j/5}\), with \(w_0=1\).
For \(j>i\), \(w_j/w_i\) decreases in \(p\ge3\), including
\(i=0\) by differentiation. Summing cross-products gives
the same monotonicity for
\((\sum_{j=0}^e w_j)/(\sum_{j=0}^f w_j)\) when \(e>f\).
Putting larger valuations on smaller consecutive odd primes
can only increase the bound and decrease the endpoint.
The divisor count is unchanged. Enumerate these patterns
at every possible two-valuation. Round each fifth root up
to a multiple of \(10^{-15}\) **after** rearrangement.

| Endpoint budget | Patterns | Window mass below | With odd orders below |
| ---: | ---: | ---: | ---: |
| \(2^{32}\) | 3,572 | 0.010480 | 0.013107 |
| \(2^{40}\) | 9,776 | 0.023001 | 0.027780 |
| \(2^{48}\) | 23,930 | 0.045164 | 0.053184 |
| \(2^{52}\) | 36,234 | 0.063091 | 0.075104 |

At 52 bits the largest rounded bound in both columns has
\(a=31588277195475,L=7\). This optimizes a mathematical
upper bound. An exponent with that bound still needs actual
hit evidence. The independent prime-divisibility model gives
at most \(1/(1-0.075104)<1.082\) times yield from that
single endpoint. A short list of specific multipliers need
not be equidistributed modulo those primes.

## All powers, including adaptive choices

The product of \(2^j-1\) for \(1\le j\le T\) uses at most
\(T(T+1)/2\) log bits. Above \(2^D\) all its prime factors
have reciprocal mass at most \(u=T(T+1)/(2D2^D)\). Through
that cutoff charge every prime above TF28. With \(V_{28}\)
bounded by [the TF26 upper bound](cf_sieve.md) of \(1/16\),
the independent model gives a free yield multiplier at most
\[
 \frac{1}{16(1-u)}\ \frac{e^\gamma D\log2}{2}
 \exp\left(\frac{1.41}{D\log2}+3\cdot2^{-42}\right)
\]
by [the finite product estimate](probe.md). At \(T=2^{52}\)
and \(D=103\) this is below 4.095×, at \(T=2^{62}\) and
\(D=123\) below 4.867×. A plus power of exponent \(j\)
uses order bound \(2j\). The [joint calculation](orbit_joint.md)
gives a rigorous counterpart with sign ranking in a separate
uniform wide family.

## Controls, price and reproduction

Build the [binomial executable](orbit_binomial.md) first.

~~~sh
clang++ -O3 -std=c++17 -Wall -Wextra -Werror -isystem /opt/homebrew/opt/gmp/include -L/opt/homebrew/opt/gmp/lib orbit_window.cpp -lgmpxx -lgmp -o /tmp/prime-orbit-window-332192807
/usr/bin/time -l nice -n 15 python3 -B orbit_window.py /tmp/prime-orbit-window-332192807 /tmp/prime-orbit-binomial-332192807
/usr/bin/time -l nice -n 15 python3 -B orbit_window_audit.py /tmp/prime-orbit-window-332192807
/usr/bin/time -l nice -n 15 python3 -B orbit_window_bounds.py
~~~

There were 28,560 window comparisons, 10,701 proper gcds,
1,547 full gcds, and 989 gcds with repeated factors.
All 6,541 odd primes through 65,536 matched the index
restrictions. Direct arithmetic verified 24,570 signed
relations. On 585 small GMP runs, 13,657 pairs and
23,096 retained gcd evaluations had the same hit support
as the complete powers.

The 54 distinct small candidates gave 25 TF64 survivors,
19 prime by trial division and independently by Lucas V
with U replay. Uniform and TF997 took 0.105 and 0.204 ms
through replay. For \(a=315,L=5\), literal, quotient
and upper endpoint took 0.110, 0.113 and 0.095 ms,
requiring 25, 25 and 22 proofs respectively. For
\(a=n\) the times were 0.100, 0.132 and 0.105 ms,
all requiring 25 proofs. TF997 required 19. All retained
every prime. The three saved tests at 315 came from the
odd orders. This reused grid measures arithmetic and
tiny-instance costs only.

At the target exponent the raw examples \(k=13,268435453\)
gave unit endpoint gcds for both windows. They remain
unlabeled. The maximum terminal widths were 10,080 and
896 bits respectively. Two compressed GMP queries per
position including startup took about 10 ms per two-position
batch. The direct Python reductions took 1.339 ms for
the first batch and 0.051 ms for the second. The full
256-bit family took 5.832 seconds across 778 slots or
7.50 ms per position with process startup. At this sample
rate a single M4 core would take about 0.674 days through
the ordinary mask, before candidate generation, independent
verification and retries. The feature fits within the
2.64558-second full-reproduction allowance. Its measured
exclusion limit misses the first 10× milestone. Retain
the [TF28 price](conic_divisor.md) and the current proof
work estimate.



