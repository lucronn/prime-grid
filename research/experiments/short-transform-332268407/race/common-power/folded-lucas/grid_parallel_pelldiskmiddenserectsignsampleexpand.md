# Thousands of companion forms at one base

Changing the degree of the [paired grid](grid_parallel_pelldiskmiddenserectsignsample.md)
gives 6,297 different cyclotomic forms per base. The 1,024 bases
below yield **6,448,128 distinct integers of 100,000,001 digits**.
This is an exact count of constructed candidates. Screening and
proving primality at full size remain open.

The selected quarter on fresh small examples contained 132 primes
against 111.97 expected. Direct screening at the same primes left 93
against 111.94 expected. Reversing the score on a third panel gave
111 against 109.72 after direct screening.

Under the [companion model](grid_parallel_pelldiskmiddenserectsignsamplepredict.md#learning-entire-local-tables)
after a hypothetical common screen through \(2^{44}\), the relative
increase in any one target's assigned probability from its companions'
local strikes stays below **15 parts per million** across these
candidates except with model probability below \(5.09\cdot10^{-15}\).
The same reasoning gives a 2% bound for arbitrary mixed cyclotomic
orders in this size range. [Replay](grid_parallel_pelldiskmiddenserectsignsampleexpand.py)

## Construction and size

Let \(N_m(B)=\Phi_m(B)\) for integer \(m>1\), \(B\ge2\).
The paired grid has degree \(2\cdot3^{14}\). The only orders with this
totient are \(3^{15}\) and \(2\cdot3^{15}\). Change the target degree to
\[
                  d=2^{11}3^3 5^2 7=9,676,800 .
\]
For every divisor e of d with \(p=e+1\) prime, enumerate the powers
\(p^a\) whose cost \(e p^{a-1}\) divides the remaining degree.
Visit increasing primes until the costs multiply to d. This gives
6,311 orders, including the branches with and without a factor two.

For \(p^a\Vert m\), exclude m if \(m/p^a\mid p-1\). Indeed in
characteristic p, \(\Phi_m(X)=\Phi_{m/p^a}(X)^{\varphi(p^a)}\)
by the cyclotomic quotient formula. Any root at a nonzero residue
would have order \(m/p^a\). This leaves 6,297 orders from 9,683,057
to 53,993,940. For each one a prime divisor p of \(N_m(B)\)
requires B of order m modulo p. Thus values at distinct retained
orders for one base are pairwise coprime.

Take \(21,577,181,216\le B\le21,577,182,239\). The identity
\[
 \log N_m(B)=\varphi(m)\log B+
              \sum_{e\mid m}\mu(m/e)\log(1-B^{-e})
\]
bounds the absolute correction by \(B/(B-1)^2\) via a geometric
series. Arb interval arithmetic bounds every decimal logarithm
between 100000000.000127 and 100000000.199378. Adjacent base terms
differ by at least \(d/(B+1)\), greater than twice the maximum
correction. This gives distinct values at different bases. The
paired grid begins at 100,001,291 digits.

With the previous independent rough-number rate
\(e^\gamma\log(2^{44})/\log N\), the 50% crossing at either size
endpoint is **2,938,201 tests** if that many candidates survive.
This assumption needs a full screen. The cubic proof from the paired
grid depends on its specific polynomial. An efficient comparable
proof for the expanded family is open.

## Measuring the information in a companion

Fix a finite list of further trial primes \(p>T=2^{44}\).
At each p draw a uniform unit for B shared by all orders at that
base, independently across p. Different bases may be correlated.
Model a final prime outcome by independent draws for survivors,
with probability equal to the assigned marginal divided by local
survival probability. Require that quotient to be at most one.
The actual integer bases are fixed, so these are assumptions.

Write \(n=p-1\), \(d_m=\varphi(m)\). For a target m let
\(a_p=d_m/n\) if \(m\mid n\) and zero otherwise. Define
\(q_p=\sum_{j\ne m,\ j\mid n}d_j/n\) over its companion orders.
Strikes of distinct orders at one base are disjoint. Seeing each
companion's divisibility at p multiplies the assigned target rate by
\[
 \frac{1}{1-a_p}\quad\text{on any companion hit},\qquad
 \frac{1-q_p-a_p}{(1-q_p)(1-a_p)}\le1\quad\text{otherwise}.
\]
The second expression is needed only when \(q_p<1\).
These multipliers concern a single target's companion observations.
Observing the target's own strike through another table would
change the allowed information.

The logarithm of the product is bounded above by a sum of independent
\(Z_p=a_p/(1-a_p)\) on companion hits, zero otherwise. For
\(b_m=d_m/(T-d_m)\), each \(Z_p\le b_m\). Summing over all n
including those where \(n+1\) is composite gives
\[
 \sum_p E Z_p\le 2 b_m R_m,\qquad
 R_m=\sum_{j\ne m}\frac{d_j}{\operatorname{lcm}(m,j)}.
\]
Indeed, each pair needs n divisible by its least common multiple L.
For \(u=\lceil T/L\rceil\), the sum of \(1/n^2\) over these n
is at most \((u^{-2}+u^{-1})/L^2\le2/(LT)\).
Also \(n/(n-d_m)\le T/(T-d_m)\).

For equal degree d the replay uses
\[
 mR_m=\sum_{h\mid m}\varphi(h)\sum_{j:\ h\mid j}d/j-d
\]
by the divisor sum for the greatest common divisor. Two passes of
551,192 divisor visits each suffice. Rounding \(d/j\) upwards in
units of \(2^{-48}\) bounds every sum. Direct pairwise rounding
down at the maximizing order verifies that its lower bound exceeds
every other upper bound. The maximum occurs at \(m=17,193,715\)
and is approximately 0.9011399482.

With \(\sum_p E Z_p\le\mu\), \(Z_p\le b\), bound the exponential
moment by the chord on \([0,b]\), multiply and optimize. A union
bound over K targets for \(x>\mu\) gives
\[
 \Pr\{\text{any multiplier}\ge e^x\}
 \le K\exp((x-\mu-x\log(x/\mu))/b).
\]
Use \(b=d/(T-d)\), \(\mu=2b\cdot0.902\), \(K=6,448,128\) and
\(e^x=1.000015\) for the stated bound.

## Arbitrary combinations of orders

Allow any distinct orders at each base giving 100 to 103 million
digits. The log correction is at most two so \(d_m\le D=343,000,000\).
The first ten primes have product of their predecessors greater
than D. Thus m has at most nine distinct prime factors. The first
nine primes give the largest possible \(m/d_m\), below seven.
Hence \(m\le7D<T\), and primes above T dividing the order cannot occur.

For any h bound the sum over all eligible multiples j of h by
\[
 \sum_{j:\ h\mid j}\frac{d_j}{j}
 \le\sum_{1\le k\le7D/h}\min(1,D/(hk))
 \le(D/h)(1+\log7).
\]
The final inequality integrates the decreasing function from zero.
The divisor sum then gives
\[
 d_m R_m\le D(1+\log7)\,C(m),\qquad
 C(m)=\frac{\varphi(m)}m\sum_{h\mid m}\frac{\varphi(h)}h.
\]
For \(p^a\Vert m\), \(t=1-1/p\), its contribution to \(C(m)^5/m\)
is \((t(1+at))^5/p^a\). For \(p\ge32\) this is at most one since
\(a+1\le2^a\). For smaller primes the ratio from a to \(a+1\) is
at most \((8/7)^5/2<1\) once \(a\ge6\). Taking the maximum of one
and the first six values at each prime below 32 and multiplying by
\(7D\) gives a rational upper bound below \(112^5\) for \(C(m)^5\).
Use \(b=D/(T-D)\), \(\mu=224b(1+\log7)\), \(K=2^{64}\),
\(e^x=1.02\). The resulting probability bound is
\(3.70\cdot10^{-17}\). The argument concerns shared divisibility
information at one base under this model.

## Reduced controls

At degree 24 retain orders 35, 45, 56, 70, 72, 84 and 90.
For each target use all eligible trial primes through 1,024.
Keep bases coprime to their product so the uniform-unit score
applies. Enumerate the companions' hits at every residue and
check the exact number of roots. Use integer weights proportional
to the multipliers. Rank by decreasing score then decreasing base.
The selected quarter rounds down. After checking the same primes
directly, take the leading quarter of survivors. FLINT proves
primality for the prime outcomes. Expected counts use each
selection's fraction of its own pool times that pool's prime count.

Each panel contains 8,192 consecutive bases before the unit filter.
Initial and fresh start at 1,024 and 9,216. The lower screened yields
prompted the reverse check on a new panel starting at 17,408, using
increasing score then increasing base.

| Panel | Order | Eligible | All primes | Before | Expected | Survivors | After | Expected |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Initial | 35 | 7,940 | 242 | 103 | 60.50 | 3,442 | 51 | 60.46 |
| Initial | 56 | 8,008 | 270 | 66 | 67.50 | 4,461 | 63 | 67.48 |
| Fresh | 35 | 7,939 | 200 | 78 | 49.98 | 3,419 | 48 | 49.96 |
| Fresh | 56 | 8,005 | 248 | 54 | 61.99 | 4,473 | 45 | 61.99 |
| Reverse | 35 | 7,939 | 185 | 32 | 46.23 | 3,437 | 48 | 46.24 |
| Reverse | 56 | 8,005 | 254 | 61 | 63.49 | 4,453 | 63 | 63.49 |

## Replay

Run the default for the full-size bounds. Use one panel at a time
with the flag shown, substituting initial, fresh or reverse.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskmiddenserectsignsampleexpand.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskmiddenserectsignsampleexpand.py --panel fresh
~~~
