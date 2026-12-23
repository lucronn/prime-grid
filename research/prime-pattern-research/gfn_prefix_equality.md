# Comparing saved powers of the literal witness three

## Protocol · December 21, 2026

Test a gate requiring a nontrivial equality between two products
of already available powers, up to any rotation by the base B.
Use the actual [shift-four proof](gfn_order_remainders.md)
and the entire binary chain up to the current position. Allow
inversions, products, quotients and fused multiplication by three
or its inverse. Ignore memory costs. Distinguish primes passing
the retained tests from those passing the original tests on every
odd component. The [pooled budget](gfn_sign_pairs.md#repricing-after-the-44-bit-census)
keeps the original allowance for an inconclusive first prime.

* Prior pilot work covered signed combinations of one to three
  mixed prefixes without the extra plain term. Test the stronger
  prefix bound with that term. Target at most 18 net remaining
  long steps for up to 15,500 added gates on the original event,
  or two mixed sources with up to five million gates on the
  retained event. Bound arbitrary gate counts separately.
* Before the first sieve, enumerate the necessary plain-pair
  condition on both 2,400-element axes, discarding nonprimitive
  odd cores and products beyond the last funded cutoff. Use the
  published omission policy. For each distinct xy passing this
  condition count its maximum possible number of remaining
  squares. Require independent replication including a digest
  of the sorted xy and maxima. Price those squares at the plain
  rate, excluding any terminal work. Retire a required match
  if it can only save the last few long steps.
* Separately try using an unexpected match for rejection.
  On reduced inputs use all odd d from 161 through 599 coprime
  to three, shifts 2 and 4, L equal to 4 and 8, and one and two
  copies of each distinct prime in the side powers. Compare
  retaining all with omitting the smallest whole power. Label
  by FLINT, verify the signs and sides by modular powers, and
  check every pair including inverses and pure rotations.
  Require no violation of the prefix theorem on the applicable
  events. Count early hits separately for primes passing the
  tests, other primes and composites. Count false claims from
  ignoring the omitted component on small inputs. This finite
  control gives no estimate of a deep-screen match rate.
  Use a single low-priority CPU thread and no GPU.

## A bound at the actual candidate

Let \(N=B^L+1,\ B=2^s d\) with d odd, \(L=2^{23}\),
\(F=2^{sL},\ A=2L\). Write W for the product of the
retained side powers, \(R=\operatorname{rad}(W)\),
\(H=d^L/W\) and \(P=FH/2\). The ordinary long power
ends at \(3^P\). At k steps remaining, all saved exponents
are at most \(E=\lfloor P/2^k\rfloor\). They are either
strict prefixes of H or plain exponents \(2^t H\).

For a prime passing the retained checks set \(D=d_0^L\),
where \(d_0\) contains the omitted whole odd components.
For a prime passing the original checks on **all** components
one can use the much smaller
\(D=\prod_{\rm omitted}(w_r/r)\) on the very same chain.
Indeed the [order test](gfn_symmetric_carry.md) bounds the
index by divisibility by \((W/R)D\) in either case. This
gives \(FRH/D\mid\operatorname{ord}_N(3)\). The second event
suffices for the [original first-prime allowance](gfn_order_remainders.md#how-many-powers-remain).
Its probability at fixed three is still a modeling assumption.

Consider any necessary equality between products of powers
and rotations, including inverses. After cancellation it reads
\(3^\Delta=B^c\bmod N\). Ignore \(\Delta=0\), since then
only \(A\mid c\) matters on every candidate. As \(B^A=1\),
\[
 T J\mid\Delta,\qquad T=FR/A,\quad J=H/D,\quad (T,D)=1.
\]

### Sparse prefix lemma

Write \(\Delta=Ha+\delta\) with a arbitrary and
\(\delta=b+\sum_{i=1}^m a_i e_i\), where
\(1=e_0<e_1<\cdots<e_m<H\) and \(e_i=H\mathbin{\rm div}2^{j_i}\).
Set \(C=|b|+\sum |a_i|\). If \(J\mid\Delta\) and
\(H\nmid\Delta\), then
\[
                         H\le(DC)^{m+1}.
\]
Indeed \(J\mid\delta,\ H\nmid\delta\). At each cut
\[
 E_i=2^{j_i}\delta-H\sum_{u\ge i}a_u2^{j_i-j_u}
\]
is a multiple of J and is nonzero since H is odd. Each
prefix on the right of the cut leaves a remainder smaller
than \(2^{j_i}\) in magnitude before its coefficient.
On the left every prefix is at most \(e_{i-1}\). Thus
\(J\le |E_i|\le2^{j_i}Ce_{i-1}\), giving
\(e_i\le DCe_{i-1}\). Finish with \(J\le|\delta|\le Ce_m\),
which also covers \(m=0\).

### Gates and long steps

Allow g extra binary multiplications or divisions in total
with an optional fused factor \(3^{\pm1}\) at each gate,
free inversions and arbitrary rotations. Two compared outputs
have at most \(g+2\) distinct cached leaves by expanding
their shared graph backwards. The total absolute coefficient
sum is at most \(2(2^{g+1}-1)\), by doubling and adding one
per gate. The physical strip has \(H>2^{29L-480}\), since
\(d>2^{29}\) and even nine factors of W use at most 50 bits
each. The lemma therefore forces \(H\mid\Delta\) in both
of the following regimes.

* All original sides pass, \(g\le15500\). At most three
  omissions give \(D<2^{111}\), and
  \((15500+3)(15500+2+111)<29L-480\).
* Retained sides pass, at most two distinct strict mixed
  prefixes above one, \(g\le5000000\). Here \(D<2^{9L}\)
  and \(3(5000000+2+9L)<29L-480\).

It follows that \(T\mid\Delta/H\). As the grid retains at
least two odd primes, \(R\ge35\). For nonzero differences,
\[
 FRH/A\le|\Delta|\le 2^{g+1}(E+1)-2
                     \le FH/2^{k-g}+2^{g+1}.
\]
At \(k-g\ge19\) the first term on the right is at most
\(32 FH/A\) and the second is smaller than \(FH/A\).
Hence **at most 18 net long steps** remain, counting each
extra gate as a step. The bound concerns arithmetic counts.

Even dropping sparsity and using arbitrary g on the original
event, \(E+1\le 2P/2^k\) gives \(2^{k-g}<2AD/R\).
Up to two omissions have \(D<2^{74}\). Three require nine
distinct odd primes, so the [grid bounds](gfn_order_remainders.md#how-many-powers-remain)
force \(s=4\), no repetitions, and omissions 5, 7 and 11.
Then \(D=5^{15}7^{13}11^{10}\) and \(R\ge52096537072/385\).
Both cases give \(k-g\le103\).

## Raw equality census

With zero gates the strict mixed contribution has magnitude
less than H, so it must vanish. A single plain exponent
or its double cannot supply R. A pair of distinct plain
exponents can differ or add to \(H2^t(2^q\pm1)\) for \(q>0\).
Consequently \(t\ge sL-24,\ q\le23,\ R\mid 2^q\pm1\).
The last exponent needed is at \(t+q\), leaving at most
\(23-q\) plain steps.

The [driver](gfn_prefix_equality.py) filters the axis records
by the prime supports of the 46 small target integers. For
each target the maximum number of omitted primes over all
feasible sizes bounds the support allowed outside the target.
The final check uses the actual sorted whole powers and
deduplicates products. An independent C++ enumeration using
trial division of the axes checked all pairs directly.
Through \(xy\le56032534376\) it found 5,191,458 distinct
products, 5,191,268 with primitive odd part. Both computations
gave the following upper bounds before any sieve.

| Smallest possible q | Distinct xy | Steps each | Total steps |
| ---: | ---: | ---: | ---: |
| 12 | 5 | 11 | 55 |
| 18 | 10 | 5 | 50 |
| 20 | 7 | 3 | 21 |

Both sorted lists of decimal xy, colon and maximum steps
joined by newlines without a final newline have SHA-256
`6b491e89a95e41f33c7a6da773495011386d3d04790d15b342a82c653eeeea63`.
Even granting every possible saving on all 22 rows yields
**126 plain steps**, or **.7745052798 T4 seconds** at the
modeled rate. This prices only the skipped long squares when
a match is required for acceptance. The rows satisfy a
necessary divisibility condition. No actual match on those
large candidates has been established.

## Reversing the decision

A surprising match can exclude the tested success event.
A prime with an inconclusive witness remains possible.
In reduced checks label an early match by \(2^kR>A\) and
\(H>(2D)^3\) with the retained D. Compare each power to
all prior powers and inverses, its own inverse and pure
rotations, replaying all matches by direct exponentiation.
Each candidate contributes four schedules.

| L | Comparisons | Composite schedules | Passing prime schedules | Other prime schedules | Passing schedules with matches |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 4 | 1,755,668 | 1,004 | 168 | 4 | 43 |
| 8 | 8,396,136 | 1,124 | 52 | 0 | 16 |

All 883 matched comparisons were on passing primes, all
outside the early region. **Zero of 532 distinct composites**
gave a match. No raw pair exposed the incorrect substitution
\(D=1\). A separate control with two weighted prefixes at
the prime \(920^2+1\) and the entire odd part omitted gives
\(3^{3312}=920^3\bmod N\), where
\(3312=2\lfloor13225/4096\rfloor+\lfloor13225/4\rfloor\).
It breaks that substitution. This control checks the side
implication only.

An independent integer audit included a nonzero plain
contribution in 631,697 comparisons. It used H from
9, 15, 25, 35, 49, 63, 75, 97, 105, 127, 165, 195, 255,
385, 511, 625, 777, 1023, 2145 and proper divisors D from
1, 3, 5, 7, 11, 13, 25, 35. Use \(T=8\), zero through
three strict prefixes above one, coefficients from
\(\pm1,\pm2\), b from −2 through 2, and a selected by
index \((b+m)\bmod4\) from (−2,1,3,8). The 9,272 cases
with \(J\mid\Delta,\ H\nmid\Delta\) passed every cut.
Among the 1,366 multiples of TJ, dropping D made 193 false
exclusions and reducing the exponent to m made six.
The driver includes the counterexample \(H=9,\ D=3\),
\(\Delta=3H-\lfloor H/2\rfloor+1=24\).

Both local runs together used 5.15 CPU / 5.59 wall seconds,
peak RSS 72,187,904 bytes. Independent grid count including
compilation used .676 CPU seconds and peak RSS 116,637,696
bytes. The independent integer check used .22 CPU seconds.
No GPU work. The evidence warrants zero savings for either
decision. The bound applies to multiplicative equalities.
Tests involving addition need a separate analysis.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_prefix_equality.py
~~~
