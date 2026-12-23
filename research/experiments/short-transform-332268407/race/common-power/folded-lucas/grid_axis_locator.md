# Locating a prime with one batch of quartic-root sums

For any fixed **nonempty** set of prime positions among the 8,388,608
[packed labels](grid_axis_packed.md), one uniform random permutation
locates at least one of them with probability at least **85.71429%**
given exact counters. The guarantee is **97.95918%** for two independent
permutations with both sets of proposals checked. If only one or two
positions are prime, one pass always locates a prime.

Each permutation uses 277 four-bit sums. Dividing out a common factor
leaves a **70-byte summary**. The sums are requested together, without
23 adaptive bisection rounds. The cost of producing them at prize size
is open. On the real grid the 514 excluded positions have zero signal.
The number of primes among the other 8,388,094 remains unknown.

[Decoder and checks](grid_axis_locator.py) · [Affine probability proof](grid_axis_shell_bound.md) ·
[Counter size analysis](grid_axis_tag_bound.md) · [Exact total count](grid_axis_periods.md)

## What the counters need

For each j write \(R_j=\#\{x\bmod n_j:x^4=1\}\). All prime factors
of each label are one modulo four. A composite label has at least two
distinct prime factors by the [packed exclusion](grid_axis_periods.md#five-tuple-totals).
Consequently
\[
 R_j=4^{\omega(n_j)},\qquad R_j/4\bmod4=[n_j\text{ prime}].
\]
Each raw counter is a weighted total \(\sum_j w_j R_j\bmod16\)
with weights in \(\{0,1,2,3\}\). Taking its least residue and dividing
by four recovers the sum of the weights on prime indices modulo four.
If a method counts root orbits under multiplication by the known
order-four element \(2^{k/2}Ft_j\bmod n_j\), it can count them directly
modulo four. Every root belongs to exactly one orbit of size four.
Two equivalent inputs are the [quarter-grid sum](grid_axis_project.md)
modulo four and the squared [primitive point count](grid_axis_repcount.md)
modulo four. Both have been tested on small labels.

Assign each index a distinct address y by the chosen permutation.
Use the singleton \(y=0\), then the 23 shells
\(2^m\le y<2^{m+1}\) for \(0\le m<23\).
For each shell include one count and m position counters. The singleton
zero needs only its count. Each label contributes to one shell. This
gives \(1+\sum_{m=0}^{22}(m+1)=277\) counters, or 1,108 raw bits.
The normalized counters take 554 bits. The replay uses a byte per
raw counter in memory and packs the normalized result four per byte.
The permutation or its generation data is separate.

## Encoding a pair in m position counters

For \(m>0\), use the m low bits of y as the polynomial-basis vector of
\(x\in\mathbf F_{2^m}\). The replay takes the first monic irreducible
binary polynomial of that degree in increasing bit order with constant
term one. Use the length-two Witt addition law
\[
 (s,p)+(x,y)=(s+x,p+y+sx).
\]
The sum of \((x,0)\) over a shell's prime tags is
\((\sum x,\sum_{i<j}x_ix_j)\). In particular it gives the sum and
product for two tags. Doubling \((x,0)\) gives \((0,x^2)\), so four
copies cancel.

For basis elements \(b_i\), write \(x=\sum a_i b_i\) with binary \(a_i\).
Define
\[
 C(x)=\sqrt{\sum_{i<j}a_i a_j b_i b_j}=\sum c_i b_i .
\]
The square root exists uniquely because squaring is an automorphism.
Give counter i the integer weight \(a_i+2c_i\). Indeed, the low bits
add an unwanted second coordinate \(C(x)^2\), and the doubled high
bits add it again, leaving zero. Each high bit is a binary quadratic
function of the address bits.

If the normalized digits read \(d_i\), put \(s=\sum (d_i\bmod2)b_i\)
and \(v=\sum\lfloor d_i/2\rfloor b_i\). The decoded second coordinate
is \(p=(v+C(s))^2\). With one hit, \(p=0\) and the tag is s.
With two hits, \(s\ne0\), and binary elimination on the linear map
\(z\mapsto z^2+sz\) gives the two solutions of \(z^2+sz=p\), differing
by s. The two singleton shells require no field arithmetic.

Read shells in increasing order until the first nonzero count residue.
On the event that the first occupied shell has one or two primes, all
earlier counters vanish and the decoded tags are exact. Undo the
permutation and apply an [individual proof](grid_axis_packed.md#common-power-and-readout).
A missing or invalid proposal can be retried with a fresh map. A zero
summary alone cannot certify that the whole grid has no prime.

**A collision.** With the identity map in five bits, five planted hits
at 16, 17, 18, 26 and 29 give precisely the same raw counters as a
singleton at 20. This is a direct example of the need to verify
proposals even when the decoded count residue is one.

The replay also finds a false proposal with **actual fourth roots**.
Take the 19 smallest [control labels](grid_axis_mark.py), ordered from
17 to 12,545 and indexed from zero. Apply five binary rows with masks
\((25,10,30,18,16)\) from low bit to high bit, then XOR with 21.
The five primes 17, 257, 401, 1,601 and 3,137 map to 21, 27, 26, 31
and 19. Every raw counter agrees with the hypothetical singleton at
address 24. Inverting the map proposes index 14, whose label is
\(7745=5\cdot1549\). The Euler check gives
\(3^{3872}\bmod7745=4656\), rejecting the proposal. The map was
selected to exhibit the failure and gives no estimate of its frequency.

## Sharp bound for a uniform shuffle

Fix K winning indices and uniformly permute N addresses, a power of
two. The winning addresses form a uniform K-subset. Write failure for
the event that the first occupied shell contains at least three hits.
For \(N\ge4\) its worst probability over \(1\le K\le N\) is
\[
                       \frac{N-4}{7N}.
\]

For one or two hits failure is impossible. With three hits, all three
must be in the same shell. Their probability is
\(\sum_{m=0}^{\log_2 N-1}\binom{2^m}{3}/\binom N3=(N-4)/(7N)\).
For \(N=4\) even four hits succeed. For \(N\ge8,\ K\ge4\), let \(p_i\)
be the hypergeometric probability of i hits in the lower half. If zero
fall there the entire upper half is the first occupied shell. With one
or two the search succeeds. Otherwise the lower half, conditional on
its count, is a uniform subset in the same problem of size \(N/2\).
By induction the failure probability is at most
\[
             p_0 + (1-p_0-p_1-p_2)(1-8/N)/7 .
\]
If \(p_0>0\), \(p_1/p_0\ge K\) and \(p_2/p_0\ge\binom K2\)
by the hypergeometric formula. Thus \(p_1+p_2\ge6p_0\) in all cases,
and \(p_0\le2^{-K}\le1/16\). The bound is at most
\((1-8/N)/7 + 8p_0/N\le (1-4/N)/7\). This proves the claim.

At \(N=2^{23}\), the guaranteed success event has probability at least
\(s=(6N+4)/(7N)=0.857142925262451\ldots\). The guarantee after r
independent shuffles is \(1-(1-s)^r\). The result assumes independent
uniform permutations. A fixed seeded run only exercises the decoder.
The 32 MiB address array in the replay maps y back to j. Processing
positions in y order lets a summation use the same array in both stages.

The alternative \(y=Aj+b\) uses a uniform invertible binary matrix and
a uniform translation. Each shell then has linear binary constraints
on j, allowing a structured summation. Its [sharp worst-case probability](grid_axis_shell_bound.md)
is 75.02135% for the same event. An affine 12-dimensional set attains it.

## Cost and odds still required

Let P be the probability under a proposed prime model that the
unresolved set is nonempty. Given an exact evaluator and successful
verification within budget, the one-shuffle guarantee contributes
at least \(sP\). Reaching 50% by that bound needs \(P\ge0.58333329\).
Under an illustrative independent probability p on each of the
\(M=8{,}388{,}094\) survivors, the coarse bound is sufficient at
\(p\ge1-(1-0.5/s)^{1/M}\), approximately one in 9.58 million.
This overstates the density needed for that model because the worst
case assumes three hits whenever at least one occurs.

For a sharper calculation, condition on exactly k hits. After the
shuffle all \(\binom Nk\) subsets are equally likely, including the
random placement of the 514 exclusions. The number of subsets with
one or two hits in the first occupied shell is
\[
 G_k=\binom{N-1}{k-1}
  +\sum_{m=0}^{22}\sum_{c=1}^{\min(2,k)}
       \binom{2^m}{c}\binom{N-2^{m+1}}{k-c}.
\]
The first term places a hit at zero. Each other term puts c hits in
the specified shell and all remaining hits in later shells. Weight
\(G_k/\binom Nk\) by the binomial probability of k hits among M
survivors. The replay sums through \(k=20\) with interval arithmetic.
The omitted probability is below \(10^{-22}\) in both examples.

| Hypothetical p | At least one prime | Guaranteed recovery event with exact counters |
|---|---:|---:|
| \(1-2^{-1/M}\), about one in 12.10 million | 50.0000% | 49.5460% |
| One in 11.90 million | 50.5833% | 50.1103% |

In the first example even perfect recovery can add at most 0.455
percentage points. The construction has no validated prime density
or independence model. These examples assume the counters and proof
can be obtained within budget.

A year divided by 8,388,094 gives **3.7596 seconds per position** for
everything, including computing the totals, handling failures, proof
and independent verification. The counters may be computed in a batch,
so this is an amortized allowance. Enumerating x modulo even one
prize-size label takes over \(2^{332192810}\) visits. An efficient way
to evaluate the weighted totals directly is the outstanding requirement.

## Reproduction

The [replay](grid_axis_locator.py) checked all tags and unordered
pairs through seven bits and fixed samples at every larger width,
13,090 cases altogether. On twelve small labels it enumerated the
actual fourth roots and tested every subset, with a fresh seeded
affine map per subset. Of 4,032 subsets containing a prime, 3,793 had
a first occupied shell of size one or two. Every such shell decoded
exactly. In 3,798 cases the first proposed position was prime.

The exact combinatorial distribution for every K on every power-of-two
size from 4 through 1,024 satisfied the bound with equality at three.
The 23-bit tests used synthetic hits, including the first 4,096 positions
of the grid, which form a 12-dimensional flat free of known exclusions.
A single seeded shuffle of the full address array took 0.144 CPU seconds.
The locator recovered actual planted hits at sizes 1, 2, 3, 64 and
4,096 on that shuffle. The full replay used 2.62 CPU seconds after
imports on one low-priority thread. These timings cover address
generation and the listed checks. The large-grid root totals are unknown.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_axis_locator.py
~~~
