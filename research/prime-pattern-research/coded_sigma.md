# Reading prime positions from an ordinary divisor sum

## Protocol · 2026-12-17

Can a choice of candidate offsets make a single ordinary
\(\sigma(M)=\sum_{d\mid M}d\) replace the [weighted
divisor product](divisor_product.md) and its tag search?
Use 48 distinct safe primes \(q=2R+1,\ R=t2^{35}+1\),
descending odd \(t<2^{35}\), with base-three Proth and
base-two order certificates. Require \(q>2^{70}\).
Set \(D=\prod q^2\). Let \(P\) be the odd primorial
through \(B=2^{25}\), \(s=112000000,\ K=2^{332192807-s}\).
Choose the least \(k_0\ge K\) divisible by \(D\) with
\(2^sk_0-1=33554527\bmod P\). For each nonzero 24-bit
label \(x=1,\ldots,h\), take the bits of \((x,x^3)\)
in [the binary field](theta_decode.py). Solve for
\(0\le r_x<D\) so \(2^sPr_x\) is \(q\bmod q^2\) for a
set bit and \(2\bmod q^2\) otherwise at each coordinate.
For a uniform full slab \(b\) take
\[
 N_x=2^s(k_0+P(Db+r_x))-1,\quad
 k_0+P(Db+D-1)<2K,\qquad M=\prod_x N_x .
\]
Set \(h=\lfloor\sqrt2/p_-\rfloor\) using the [TF25
lower rate](word_sigma.py).

* Decode each bit as one exactly when \(v_q(\sigma(M))=1\).
  Test unique recovery of one or two positions. Allow one
  proof and independent replay of the smallest recovered
  label. Count larger supports and contamination as failures
  in the projection. Check the aggregate exponent guard,
  overlaps, disjointness, supply and complementary divisors.
  Use the same 20 conditional binomial moments, allowing
  offset collisions at primes above the sieve and the fixed
  primes in \(D\). Target a modeled lower chance above 50%.
  Price setup, memory, extraction, verification and replay.
  Require a feasible evaluator before claiming a gain.
* Test all singleton and pair supports in degree four,
  including every triple as a failure control. At degree
  24 test empty, singleton and pair supports among the first
  four, midpoint and last two labels. Cross-check field
  multiplication independently and use the actual CRT
  modulus with a symbolic unit in place of the primorial.
  Use small prime and composite inputs to test the exact
  divisor sum including repeated factors. Compare divisor
  enumeration against an independent local factor product.
  Include deliberate composite contamination and test
  the guard by removing it. Keep all ranking holdouts intact.
* Compare a direct sum and an adjacent cumulative difference.
  Examine whether this avoids the divisor scan or merely
  simplifies the prefix. Use no target powering, GPU or Colab.

### Controls added before running

For a two-position arithmetic control take \(q=11,23\)
with tags 01 and 10, \(P=5,\ C=2,\ s=12,13\).
Use every complete nonnegative slab starting at the
least nonnegative valid multiplier, requiring
\(4(N+1)<2^{3s}\). Compare individual proofs, TF97,
and one proposal from the exact product. Include
all overlaps. Test every odd product index through
4095 against direct divisors and differencing adjacent
triangular-prefix sums. For synthetic blocks at the
actual field size add a coprime nuisance factor whose
divisor sum is a unit. Treat no-hit and overflow
proposals as failures unless independently proved.

For a linear representation of the full residue, try
forcing two singular auxiliary primes on every cross
between different halves of a slab index. Use the
modulus of the high bit of \(x\), 161 auxiliary
primes and even-parity strings. Keep possible diagonal
prime positions in the count via Brun–Titchmarsh.
For a nine-million-position variant, try forcing a
single common singular factor on all diagonals and
at least two on crosses. Choose a sentinel with few
overlaps by averaging over 1,024 certified primes.
Require bounds for the actual valuation-one bit in
the variant. Check CRT crossings at tiny widths,
including repeated offsets modulo the auxiliary
primes. This concerns exact linear evaluation on
the full family, independent of the prime model.

## Construction and exact recovery condition

The [certificate search](coded_sigma.py) proves \(R\)
by Proth's theorem. For \(q\), \(2^R=-1\bmod q\)
and \(\gcd(3,q)=1\) force the order of two at every
prime divisor to be divisible by \(R>\sqrt q\).
The 48 primes run from 2361183078775821172739 down
to 2361177697216159023107. Their squared product has
6,816 bits. The two conditions defining \(k_0\) are
compatible since \(P,D\) are odd and coprime.
The CRT weights are
\[
 r_x=\left[2u^{-1}+\sum_{i:\,\mathrm{bit}_i=1}
  D_i((q_i-2)(uD_i)^{-1}\bmod q_i^2)\right]_D,
 \quad u=2^sP,\quad D_i=D/q_i^2 ,
\]
with the first inverse taken modulo \(D\).
Distinct codes give distinct nonzero residues.
Since \(k_0<K+PD\) there are more than
\(2^{170862275}\) full disjoint slabs, even dropping
the last partial slab. Every multiplier exceeds \(K\)
and is below \(2K\). Hence \(2^{332192807}\le N_x
<2^{332192808}\), exactly 100 million digits. All
are odd and congruent to the prime 33554527 modulo
\(P\), so pass TF25. The [Lucas and Fibonacci proof
conditions](inverse_block.md) hold since \(N_x=2\bmod5\)
and \(4(N_x+1)<2^{3s}\).

Consider a single coordinate \(q\). For every
\(p^e\parallel M\), \(e+1\le h\cdot332192809+1<R\).
By the [local order test](word_sigma.md),
\(q\mid\sigma(p^e)\) precisely when \(p=-1\bmod q\)
and \(e\) is odd. Distinct positions can share prime
factors. A prime **position** divides no other since
the largest input is less than twice the smallest.
Exclude the event that a composite has *any* factor
\(p=-1\bmod q\) prime, including one occurring an
even number of times. On the complement every
contributing factor corresponds to a prime position.
At such a position \(N_x+1\) is \(q\) or \(2\bmod q^2\),
so the valuation of \(\sigma(M)\) is exactly the
number of marked prime positions. This also proves
the same valuation claim for \(\prod_x\sigma(N_x)\)
on that event. Full residues can differ with overlap.

For one or two hits the valuation-one bits give
their XOR. Use the label zero as a second formal
operand for a singleton. If \(a=x+y\ne0,\ b=x^3+y^3\),
then \(xy=(a^3+b)/a\) in characteristic two.
The polynomial \(Z^2+aZ+xy\) recovers the unordered
pair. A zero product gives the singleton, the
all-zero word yields no proposal. Verify range and
the reconstructed tag. For higher support the word
can be spurious. Only the first decoded label is
tested and it needs deterministic proof and replay.

### Uniform-slab risk and model assumptions

For a composite with a singular prime factor, either
that prime or its complement gives a proper divisor
\(1<d\le T=2^{166096405}\) in one of the two classes
\(\pm1\bmod q\), since the input itself is \(\pm1\).
Such a divisor is coprime to \(2^sPD\). For \(W\)
uniform consecutive slabs the probability it divides
one specified position is at most \(1/d+1/W\).
Summing over integers \(d=lq\pm1,\ l\ge1\) gives
\[
 \Pr(\text{any composite contamination})
 \le 2h\cdot48\left(\frac{1+\log T}{\min_i q_i-1}
                      +\frac TW\right)
 <0.000049388 .
\]
This uses no randomness assumption on prime labels.

Assume the [same first 20 binomial moment bounds](word_sigma.md)
on **this new population**, with the following changes.
The upper rate is
\(p_- (332192809/332192807)/(1-48/\min q_i)\)
to cover all 48 known unit residues. For a subset
of \(j\) offsets, a prime \(l>B\) outside \(D\)
can have just \(\nu_l<j\) forbidden residues. The
old lower correction \(1-j^2/(2(B-j))\) remains valid
for \(j>1\), and equals one at first order by convention.
Relative to the distinct-residue upper bound the
multiplier is at most
\[
 \prod_l(1+(j-\nu_l)/(l-j))\le e^{z_j}\le(1-z_j)^{-1},
 \qquad z_j=\frac{\binom j2\,6816}{25(B-j)} .
\]
Indeed collisions at each prime are bounded by the
number of colliding pairs, and each nonzero offset
difference below \(D\) has fewer than \(6816/25\)
distinct prime factors above \(B\). This is a bound
on local products. Transferring them to the actual
moments is the modeling assumption.

The [combined Bonferroni coefficients](divisor_tags.py)
give 0.586902431 before losses and **0.586853044**
after contamination and a \(2^{-128}\) draw cap.
For comparison an independent model mixing equal
weights at the mean rate plus and minus 25%, 50%
and 100% gives 56.52%, 49.79% and 20.18% after losses.
The model is sensitive to unmeasured rate variation.

### Why the short answer still costs too much

The valuation decoder needs only 852 bytes of
residue and 41,748 packed bytes for the 49 CRT
weights. A stream also needs the primorial, slab
start, field arithmetic and space for a candidate.
Reconstructing all \(r_x\) directly costs at most
506,436,336 additions of 6,816-bit weights, plus
cube calculations and modular reductions. A literal
index takes up to 438,110,700,613,302 bytes. After
the 76-day reserve, one ms per original raw position
and 42.771 days each for the proof and independent
replay, 203.31958 days remain. This allows at most
1.665 seconds per position for all generation,
primorial construction, CRT, coefficient extraction,
decoding, logging and retries together. A second
full query after a failed proof would get 80.27 days
per query. A false first proposal is counted as
failure in the primary model.

The ordinary prefix is \(T(n)=n(n+1)/2\).
For \(L=\lfloor\sqrt n\rfloor\),
\[
 \sum_{m\le n}\sigma(m)=\sum_{d\le L}d\lfloor n/d\rfloor
     +\sum_{k\le n/(L+1)}(T(\lfloor n/k\rfloor)-T(L)).
\]
The [previous weighted remainders](summatory_product.md)
disappear. Adjacent differences still select divisor
pairs. Equivalently the desired answer is the
coefficient of \(-zE'(z)/E(z)\) at \(M\), with \(E\)
Euler's pentagonal series. Neither expression supplies
a feasible evaluator.

## A full-root linear obstruction

The [rank check](coded_sigma_rank.py) uses
\(q=2361179954650969800707\), coordinate 24, the
high bit of \(x\). It certifies 1,024 primes
\(p_i=t_i q-1\) between \(2^{71}\) and \(2^{87}\).
The [Lucas trace certificate](word_sigma_rank.py)
forces an element of order divisible by \(q\) in a
norm-one or split group at every prime divisor.
Thus the divisor is at least \(q-1>\sqrt{p_i}\).
The first and last primes were
155837877006964006846661 and 139319062044225822120915827.

Write \(A=2^sPD,\ \Delta_x=2^sP(r_x-r_1)\).
For each selected auxiliary prime take
\(a_i>\max_{x>1} v_{p_i}(\Delta_x)\), the smallest
such integer making
\(a_i+\sum_{x>1}v_{p_i}(\Delta_x)\) odd. Each
\(p_i^{a_i+1}<2^{6816+270}\) by the offset bound.
Pick \(z_i\) avoiding every \(\pm\Delta_x\bmod p_i\).
Let \(b=2^{1141000}u+v\) split a slab into high and
low digits. For each even-parity 161-bit string
\(\epsilon\), independently prescribe
\[
 Av_\epsilon=\epsilon_i z_i,\qquad
 N_1(2^{1141000}u_\epsilon+v_\epsilon)
 =(2\epsilon_i-1)z_i+p_i^{a_i}\pmod{p_i^{a_i+1}}.
\]
The combined modulus takes fewer than 1,140,846
bits. CRT gives a valid low digit and one progression
of high parts. On a cross with a changed bit, the
anchor valuation is exactly \(a_i\), with every
other valuation determined by the shifts. The total
is odd. On an unchanged bit no position is divisible
by \(p_i\). Two different strings differ at least
twice, so the crossed residue vanishes modulo \(q^2\).

Discard the boundary high parts so swapping low
digits always stays in range. For each diagonal
the high part still has \(L>2^{167900000}\) choices.
All progressions are primitive. Their slope \(G\)
has \(G/\varphi(G)<32.27\) from the [odd primorial
lower product](word_sigma.md) above 0.062, the factor
two and the 48+161 large primes. The same small-divisor
estimate with \(L\) starts bounds any composite
contamination at this coordinate by \(1.029\cdot10^{-6}\).
Only 2,162,150 positions have this bit set.
Brun–Titchmarsh in the interval of length \(GL\)
bounds the expected number of marked primes by
\(2162150\cdot 2G/(\varphi(G)\log L)<1.199\).
Markov bounds the probability of two or more by
less than 0.600. Thus for every string we can
choose a diagonal with valuation zero or one.
Every cross remains zero modulo \(q^2\).
The resulting \(2^{160}\) diagonal entries are
nonzero, though possibly nonunits. Over the ring
\(\mathbb Z/q^2\), a matrix factoring through width
\(w\) has image contained in a module generated by
\(w\) elements. Its subgroup killed by \(q\) has
dimension at most \(w\) by the finite abelian group
decomposition. The diagonal image contains that
many independent order-\(q\) directions, forcing
\(w\ge2^{160}\).

### A valuation-one bit at nine million positions

Use 160 unconstrained bits and one more auxiliary
prime as a common sentinel. Choose the latter to
minimize the number of other offsets congruent to
the anchor. Every nonzero offset difference has at
most 95 prime factors above \(2^{71}\), so at most
\(\lfloor95(h-1)/1024\rfloor\) other offsets need
attention. Set \(Av=0,\ N_1=p_*^{a_*}\) modulo
\(p_*^{a_*+1}\) on this coordinate. The combined
sentinel exponent \(e\) is odd. Its contribution
to the divisor sum has valuation exactly one by
lifting the exponent, since \(p_*+1=t_*q\) with
\(0<t_*<q\) and \(e+1<q\).

Divide each position by its fixed sentinel power.
The quotient remains a unit modulo the sentinel,
and at least one sentinel factor remains in each
slope. All other slope primes remain units in the
quotients, which are still \(\pm1\bmod q\).
The potentially marked prime quotients number at
most \(611393+1+\lfloor95(h-1)/1024\rfloor=1446354\).
The same two bounds give probability below 0.802 of
any additional marked prime or composite contamination.
Thus choose each diagonal to have valuation exactly
one. Each different crossing has at least one more
singular factor and valuation at least two. This
gives an identity minor of order \(2^{160}\) directly
for the bit. The proof covers exact linear digit
representations over all eligible starts. It leaves
nonlinear, approximate and typical-start methods open.

## Small checks and decision

~~~sh
/usr/bin/time -l nice -n 15 python3 -B coded_sigma.py
/usr/bin/time -l nice -n 15 python3 -B coded_sigma_rank.py
~~~

At degree four all 121 empty, singleton and pair
supports decoded. Of 455 triples, 233 proposed a
label and 177 proposed a wrong first label. All
29 analogous supports on the seven selected target
labels decoded at degree 24. An independent shift
implementation checked the cubes. These were
synthetic local factors at actual coordinate sizes.
Among 2,048 odd integers the adjacent sums matched
the direct divisors, with 6,144 local comparisons,
179 singular composites and 18 unguarded errors.
For example \(43\cdot23\) gives a simple zero modulo
11 while \(3^4\) violates the order guard. The physical
CRT tests matched 1,360 crossed entries with deliberate
overlaps at auxiliary primes.

The 64 complete two-coordinate blocks contained nine
primes in nine blocks and no overlaps. All 35 guarded
clean words matched. There were 22 wrong words overall.
Uniform first-hit testing used 125 proofs to find all
nine in 29.88 ms. TF97 used 40 to find all nine in
3.17 ms. The factor-based selector used 26 to find
six in 137.79 ms including factor setup, proof and
replay. These small cases test arithmetic with much
higher contamination than the target bound.

The construction reduces the type of observable and
the size of the lookup state. The cost bottleneck is
still the additive divisor sum. The direct TF25 price
remains 605,555 T4-years for 50% at historical speed.
