# Locating a prime with one finite-field residue on the dense panel

## Protocol · 2026-12-20

Start with the [dense progression and certificate](prime_norm_window_affine.md).
Use no previous exclusions or sieve. An earlier [cycle
determinant](cycle_bit.md) identifies a high two-part of
the orbit length on one input. Test a different scalar
which both detects hits and recovers their positions.
Make the multiplier three on the original residue space.
Use a primitive \(2^s\)-th root in a **word-sized** prime
field instead of powering the permutation. A diagonal
resolvent isolates the orbit through one, avoiding any
unknown multiplicity of all the other cycles.

* Let \(Q\) be the largest prime above \(2^{59}\) and
  below \(2^{64}\) among those maximizing \(s=v_2(Q-1)\).
  Choose the first prime \(P>2^{27}\) congruent to three
  modulo four. For \(i<2^{27}\) take
  \(w_i=1+4i+8P[i^2]_P\). At a primitive \(2^s\)-th root
  take the residue of the sum of weighted logarithmic
  derivatives of reciprocal diagonal entries of
  \(I-zP_i\) inverted, where \(P_i\) permutes residues
  by multiplication by three. Test the alternative
  principal-minor formula, elimination of the other
  cycles and a direct character-zero orbit count.
  Treat a prime miss from characteristic divisibility
  as a failure. Seek a rigorous false response bound
  \(170/2^s\) per position. Compare direct summation of
  two moments to omitting the quadratic moment. Recover
  zero, one or two positions with one field element.
  Give no credit for more than two.
* Test all odd moduli coprime to three from 5 through
  77, at several small roots including an inseparable
  case. Compare direct polynomial determinants, cycle
  traversal and the local ratio. Check initial or terminal
  tags, repeated labels, overlapping orbits, prime powers,
  a deliberately wrong all-cycle count, a root of lower
  order, too small a field and a missing logarithmic
  normalization. Also test miniature dense panels with
  genuine primes and composite hits, a false positive
  that fails proof and an empty selection.
* In characteristic two test a single entry on a whole
  product and a sum of shifted entries on disjoint orbits.
  Try reading the complete prime bitmap via the first
  \(n\) coefficients at the top pole. Check the needed
  split rejection, repeated labels, overlapping factors
  and the binary inverse transform on small affine panels.
  Price literal expansion, ordinary linear recurrences
  and coefficient access, including arbitrary repeated
  binary decimation. Seek a uniform obstruction through
  \(2^{70}\) positive indices on the actual unsieved law.
* Use \(b=4,8,16,32,64,128,256\) independent wrapped
  blocks with an odd slope and \(n\) raw slots each.
  Test a total \(2^{26}\), then find the smallest
  integer length clearing .50 for each \(b\) up to that
  total. Credit exactly one or two blocks with exactly
  one true prime each, all others empty of primes. Bound
  the losses for any composite hit and suppressed prime
  anywhere in the draw. Confirm the ordered pair argument
  and independent group calculation against small panels.
  Further check \(2^{27}\) slots. Use the dense proof
  and digit cap, 75 reserve days, three setup hours,
  80 s per pair of random words, 60 s for decoding,
  one CPU handoff second, and nine .001 s actions per
  raw position. Compare with a higher 4,660 s per-block
  setup price. Require an explicit price for constructing
  and reading the scalar before claiming an improvement.
  Use small offline controls on one low-priority M4
  thread. No production integers, prediction holdouts,
  GPU or cloud use.

### Local evaluation refinement before the first replay

For the orbit quotient \(f_i\) use the pair of polynomials
\(F=\prod_i f_i,\ G=\sum_i w_i f_i'\prod_{j\ne i}f_j\).
At \(z=\omega+u\) test acquisition via only \(F\bmod u^3\)
and \(G\bmod u^2\). Compare with exact polynomial expansion,
including characteristic loss and extra cycles annihilating
both raw minors before cancellation. Compute small full
permutation determinants by characteristic polynomials over
the integers. Test \(Q=5,7,17,97\) and every nontrivial dyadic
order each supports. Use all orbits on the stated dense
miniatures for the binary check and seeded products for
the odd-field check. Require rejection or zero credit for
a higher order than the local read supports.

An independent calculation predicts the best tested crossing
at \(b=256,\ n=239798\) with the conservative \(170/2^s\)
loss. Check this integer and the preceding one. In addition
to the primary grid, test whether a single input word for
each block can be shared **without** losing the independent
probability calculation. Do not credit shared starts from
marginal probabilities alone.

### Sharing a slope and replacing the blocks

First share one odd slope \(B\) and draw starts independently.
Conditional on \(B\), bound the empty probability directly
and the singleton probability by its conditional factorial
moments. Average the two-block term by Jensen. Check that
the original bound still applies and test a counterexample
when the same seed is reused in full.

Then try the [polynomial permutation](prime_norm_window_jacobi.md)
on the **unsieved** dense population. Use degree four with
five independent words, an odd linear coefficient and even
higher coefficients. At a tuple of up to five indices
bound each required lifting depth by one plus the sum of
two-adic valuations of its differences. Apply the GRH
count directly in each lift. Test a degree-five minorant
for one or two successes, with binomial coefficients
\(1,-1,0,2,-5\) starting at degree one. Check tight
factorial-moment errors at depth 26 and the primary integer
crossing through \(2^{26}\). Compare a depth averaged
over tuples with a worst-case depth only, and test if
another two moments with rare long lifts improve the
floor. Check signs of the truncation at every count,
including overfull panels. Count all seeds, coefficient
updates and candidate reconstruction. Require a lower
floor over .50 on acquisition within the same budget.

For depths beyond the uniform GRH margin, try the trivial
two-sided lower zero and interval Brun–Titchmarsh upper
five times the reference density. In the telescoping error
use the better pointwise GRH difference at the coordinate
being replaced. Test odd degrees through 15 in the count
polynomial with one lower degree in the address. Use
\(2^{25}\le n\le2^{26}\); try bounding
\(E\,2^{v_i}\) by \(2\cdot15^{k-1}\) for every tuple
size \(k\). Aim to bracket the actual probability of
one or two primes at fixed \(n\) by adjacent odd and
even degrees. Separate this probability from nuisance
resonances, execution losses and the price of the read.

## Findings

A single 64-bit field element can identify a prime, including
when **two** labels in the draw are prime. At 61,090,546
positions the net probability bound passes .50 under Dirichlet
GRH if the element arrives in time. At \(2^{26}\) positions
the bound is .52216494787. The input is an implicit permutation.
The computation of its local rational function remains the
missing operation. Ordinary coefficient scanning, even on
every power-of-two stride, fails the annual test.

### A single simple pole

Retain the [dense parameters](prime_norm_window_affine.md)
\(r=166096404,\ d=r-175,\ g=r+172,\ D=2^d,\ R=2^g,\)
\(X=2^{2r}\), \(N_i=X+D(3+6x_i)+1\).
There are \(R\) distinct unsieved labels of exactly
100 million digits and no prior exclusions. Each position
has uniform marginal \(x_i\). For each \(i\) let \(P_i\)
act by tripling all residues modulo \(N_i\), including zero.
Write \(P_i^{\smallsetminus 1}\) for the principal submatrix
deleting state one. Its deletion turns precisely the orbit
of one into a path. If \(L_i\) is that orbit's length then
\[
 H_i(z)=e_1^T(I-zP_i)^{-1}e_1=\frac1{1-z^{L_i}},
 \quad
 f_i(z)=\frac{\det(I-zP_i)}
              {\det(I-zP_i^{\smallsetminus 1})}
       =1-z^{L_i}.
\]
Cancellation is in the polynomial fraction field. At the
test point both original determinants may vanish to high
order. This deletes unwanted cycle multiplicities in the
[earlier cycle test](cycle_bit.md).

Take \(T=2^{59}\), \(Q=27T+1=15564440312192434177\)
and \(\omega=5^{27}\bmod Q=7450580596923828125\).
The check \(\omega^{T/2}=-1\bmod Q\) proves primality by
Proth and gives order \(T\). All 17 larger candidates in
the specified ordering fail a base-two Fermat check.
For \(P=134217779\), the first prime \(3\bmod4\) above
\(2^{27}\), put \(w_i=1+4i+8P[i^2]_P\).
Use the one field element
\[
  W=\operatorname*{Res}_{z=\omega}
           \sum_i w_i\frac{f_i'(z)}{f_i(z)}
      =\sum_i w_i[T\mid L_i][Q\nmid L_i]\pmod Q .
\]
Indeed each simple zero contributes one and the multiplicity
of a repeated zero here is a positive power of \(Q\), zero
in the field. The ordinary derivative is with respect to
\(z\). The logarithmic derivative removes the unknown
normalization of a diagonal residue. Only 128-bit intermediate
products are needed for the word arithmetic.

For one or two hits the sum is an integer below
288,230,594,121,342,811, hence below \(Q\). Read the count
as \(W\bmod4\). Dividing out the count and factor four
leaves the sum of indices modulo \(2P\) and the sum of
their reduced squares in the next base-\(2P\) digit. Both
sums fit without carry. At two hits, if the sums are
\(a,b\), then \(2b-a^2=(i-j)^2\bmod P\). Raise to
\((P+1)/4\), check the square, and recover the indices
by adding and subtracting the root from \(a\) and halving
in the field. Check distinct positions, range and exact
re-encoding. The sums \(0+3=1+2\) demonstrate the need
for extra information. A repeated **label** at two different
positions is allowed. Count a single actual proof even
when both positions are decoded.

A local version needs just five coefficients. Put
\(u=z-\omega,\ F=\prod f_i,\ G=\sum_i w_i f_i'\prod_{j\ne i}f_j\).
Use \(F\bmod u^3\) and \(G\bmod u^2\). At zero order
return zero. At order \(k=1,2\) return \(G_{k-1}/F_k\).
Otherwise decline the draw. Two partial pairs combine by
\[
 (F,G)(\widetilde F,\widetilde G)
 =(F\widetilde F,G\widetilde F+F\widetilde G)
\]
with the indicated truncations. On the credited event all
zeros are simple. Obtaining the local coefficients of the
**canceled** factors is essential. In 34 small cases the
deleted minor already vanished through degree two. Using
only the two raw determinant expansions then loses the ratio.

### False responses and suppressed primes

At a prime \(N_i=17\bmod24\), 3 is a quadratic nonresidue
and \(v_2(N_i-1)=d\), so \(D\mid L_i\). A suppressed
prime needs \(Q\mid N_i-1\), with probability at most
\(1/Q+1/R\) by invertibility of the step modulo \(Q\).

For a composite response some prime divisor \(p\) must
satisfy \(p=1\bmod T\). This follows from CRT and the odd
kernel of reduction on a prime power. Take \(Y=\sqrt{2X}\),
\(t=\log(Y/T),\ u=\log(R/T),\ v=\log(R/Y)\).
For \(p\le Y\), count each by \(1/p+1/R\). The first
two possible terms through \(eT\) cost at most \(1.5/T\)
in reciprocal mass. Above that, [interval Brun–Titchmarsh](https://doi.org/10.1112/S0025579300004708)
and partial summation give a total bound, including the
first terms and integer rounding, of
\[
  \big(1.5+4(\log t+1/t)+Y/R\big)/T < 75.747/T .
\]
For \(p>Y\), write \(m=N_i/p\). Then \(1<m<Y\),
\(m=1\bmod T\), and \(p\) lies in a reduced class
modulo \(6D\) in length \(6DR/m\). The same theorem
bounds the slot probability by \(6/(m\log(R/m))\).
The summand decreases up to \(Y\), so sum over
\(m=1+jT\) by the first term and an integral, obtaining
\(6(1/u+\log(u/v))/T<82.701/T\). Use the preregistered
larger debit
\[
   \eta=170/T+1/Q+2^{-1000}
\]
per raw position. This is unconditional. It covers any
misleading composite and any suppressed prime by a union
bound, including repeated labels. An actual discovery
still requires the base-3 certificate, discriminant check
and independent base-6 replay.

### Sharing the slope

Let \(\rho_-=(1-2^{-80})3/\log(2X)\),
\(\rho_+=(1+2^{-80})3/\log X\). The [two-endpoint GRH
estimate](prime_norm_window_affine.md) places the global
prime density between these values. In particular there
are over \(2^{166096549}\) distinct prime labels under GRH.
For \(b\) blocks use the same uniform odd slope \(B\)
and independent uniform \(A_j\), with
\(x_{j,i}=[A_j+iB]_R,\ 0\le i<n\). Encode global positions
\(jn+i\). Conditional on \(B\) the blocks are independent,
each with constant mean prime count. The empty probability
is at least \(E=1-n\rho_+\) even conditionally. If \(p_1(B)\)
denotes the conditional singleton probability, then
\[
 E_B p_1(B)\ \ge\ G_1=n\rho_--(n\rho_+)^2
\]
by \(1_{K=1}\ge K-K(K-1)\) and the [affine pair lemma](quadratic_line_stride.md)
after averaging the slope. Jensen bounds \(E_B p_1(B)^2\)
from below by \(G_1^2\). Therefore the net floor is
\[
 bG_1 E^{b-1}+\binom b2 G_1^2 E^{b-2}
        -bn\eta-.002002-2^{-260}.
\]
Reusing both words can repeat the same set in every
block, in which case three or more blocks can never
supply exactly one or two hits.

| Blocks | Net at \(2^{26}\) | Net at \(2^{27}\) | First passing length per block through \(2^{26}\) total |
|---:|---:|---:|---:|
| 4 | .43087645 | .28853842 | none |
| 8 | .47688749 | .42705652 | none |
| 16 | .49960520 | .49742007 | none |
| 32 | .51090345 | .53280664 | 1,991,741 |
| 64 | .51653863 | .55054564 | 973,954 |
| 128 | .51935288 | .55942603 | 481,986 |
| 256 | .52075918 | .56386888 | 239,798 |

For monotonicity through \(2^{26}\), put \(u=n\rho_+\),
\(h=G_1/E=u-(1-\rho_-/\rho_+)u/(1-u)\).
Differentiate the gross floor with respect to \(u\)
and divide by \(bE^{b-1}\). The result is
\[
 E h'(1+(b-1)h)-bh-b(b-1)h^2/2 .
\]
At equal rates this is \(1-2u-(b-1)(b+2)u^2/2>.1318\)
since \(bu<.875,\ b\ge4\). Here \(E>.78\) and the
rate discrepancy is under \(4\cdot10^{-9}\) relative,
so the change is under \(3\cdot10^{-8}\). Also
\(E^{b-1}>.125,\ \eta/\rho_+<2.3\cdot10^{-8}\).
For 256 blocks the adjacent scores are .499999314345
and .500000324527, with 61,388,288 total slots.

### A higher-moment count with no independence assumption on primes

For odd \(J=5,7,\ldots,15\) use just \(J\) words and
\[
 x_i=\left[a+bi+2\sum_{h=2}^{J-1} c_h i^h\right]_R,
 \qquad 0\le i<n\le 2^{26}.
\]
Take the start uniform, the slope uniform odd and the
other coefficients independent uniform modulo \(R/2\).
This permutes the entire address space since the difference
quotient is odd. Every slot in this draw is distinct.

For any \(k\le J\) indices let
\(v_i=1+\sum_{j\ne i}v_2(i-j)\le351\) on this tuple.
The image of coefficient differences contains the shift
of coordinate \(i\) alone by \(2^{v_i}\). Use the
polynomial \(2\prod_{j\ne i}(x-j)\) times the inverse
of the odd part of \(\prod_{j\ne i}(i-j)\bmod R\).
All coefficients are even, so this is an allowed change.
Conditioning only on the attainable low \(v_i\) bits of
each evaluation leaves the high words independent uniform.
The marginal of a conditional slot is a progression of
modulus \(6D2^{v_i}\) with \(R/2^{v_i}\) terms.

Under Dirichlet GRH the two endpoint errors for that
progression total less than \(2^{r+30}\) as before.
The conditional prime rate is within \(2^{v_i-142}\)
of the interval \([\rho_-,\rho_+]\). Independently,
Brun–Titchmarsh bounds each rate by
\(6/((g-v_i)\log2)<5p\), \(p=3/\log(2X)\).
These two estimates are used together, including on
tuples with exceptionally deep shared bits.

On a uniformly chosen distinct tuple, fix \(i\). The
mean of \(2^{v_2(i-j)}\) over the other possible ranks
is at most
\[
 1+\sum_{h=1}^{25}2^{h-1}
       \frac{\lfloor(n-1)/2^h\rfloor}{n-1}\le13.5 .
\]
Sampling the other \(k-1\) ranks without replacement
bounds the mean product by the power of this mean by
Maclaurin's inequality. Use \(E\,2^{v_i}\le2(15)^{k-1}\).
Clip each conditional rate to the reference interval and
telescope the product. For the actual prime count \(K\)
this yields
\[
 \binom nk(\rho_-^k-\delta_k)\le E\binom Kk\le
 \binom nk(\rho_+^k+\delta_k),\quad
 \delta_k=2k\,15^{k-1}2^{-142}(5p)^{k-1}.
\]
The product law is conditional on the low words in this
tuple only. Each tuple can use its own depths.

Write \(c_k=(-1)^k k(k-3)/2\). Truncating
\(\sum c_k\binom Kk\) at \(j\) gives the exact indicator
of one or two for \(K\le j\), and otherwise equals
\[
 (-1)^j\left[
 \binom K2\binom{K-3}{j-2}-K\binom{K-2}{j-1}\right].
\]
The bracket is nonnegative for \(j\ge3\). Thus odd
truncations give lower bounds and even ones upper bounds.
Use lower moments for positive coefficients and upper
moments for negative ones, then subtract the same three
losses as in the block formula with \(n\) total slots.

| Moments | First passing \(n\) | Net at \(2^{26}\) |
|---:|---:|---:|
| 5 | 61,814,738 | .51751562177 |
| 7 | 61,108,336 | .52201545042 |
| 9 | 61,090,771 | .52216266014 |
| 11 | 61,090,548 | .52216492706 |
| 13 | 61,090,546 | .52216494775 |
| 15 | 61,090,546 | .52216494787 |

At degree 15, the two last truncations give
\(.52416696767<\Pr(K=1\text{ or }2)<.52416697366\)
on the full panel. The accumulated moment error in the
lower bound is below \(8.24\cdot10^{-19}\). Degree five
using only the worst lift rather than the mean needs
61,815,411 slots. At degree 13 the adjacent net floors
are .4999999965283 and .5000000005444. For 15 they are
.4999999965622 and .5000000005784.

For the forward difference in \(n\) each even term from
four dominates the following negative odd term, whose
relative magnitude is at most
\[
 \frac{(k+1)(k-2)}{k(k-3)}
 \frac{.875}{k}\left(\rho_+/\rho_-\right)^k<.548 .
\]
The first two terms leave more than \(.124\rho_-\).
The linear debit per slot is below \(2.95\cdot10^{-16}\),
and even the **entire** moment error is below
\(8.24\cdot10^{-19}\). Below \(2^{25}\) the union
bound is less than .437176. This justifies the integer
crossings for the stated bounds.

### A binary alternative and the limit of direct coefficient reads

Discard the proved positive splits by the [small discriminant](prime_norm_window_affine.md).
If any prime factor of a remaining composite were \(1\bmod D\),
its complementary divisor would be too, giving one of the
discarded splits. Thus \(v_2(L_i)<d\) at every remaining
composite and \(v_2(L_i)=d\) at every prime. At a product
\(M\) of the requested labels, even with shared factors or
repetitions, the two-part of the tripling orbit of one
is the maximum of the individual two-parts. This follows
by CRT since prime-power lifts have odd degree.

Over the binary field write \(w=1+z,\ L=2^a m\) with \(m\)
odd. The **whole principal part** of \(1/(1+z^L)\) at one
is \(w^{-2^a}\), because after removing \(w^{2^a}\) the
denominator has unit constant term and then powers of
\(w^{2^a}\) only. For the product diagonal, multiplying by
\(w^D\) and setting \(w=0\) therefore gives the OR of the
true prime flags. Use zero for an empty set. For the
complete bitmap take the sum of the individual inverse
entries from state one to state \(3^i\bmod N_i\).
Their numerators are \(z^{i\bmod L_i}\). Through \(n\)
coefficients with \(n\le D/2\) the sum after scaling is
\[
  w^D\sum_i\frac{(1+w)^{i\bmod L_i}}{1+(1+w)^{L_i}}
      \equiv \sum_{i:N_i\ \mathrm{prime}}(1+w)^i\pmod{w^n}.
\]
For a prime \(i<L_i\). Every other term vanishes in this
window. Invert by the binary binomial transform, an
involution by translation twice. A subset XOR on rank
bits performs it in \(O(n\log n)\) after padding the
polynomial by zeros. The direct sum of slot spaces allows
repeated labels. In the product space, use the base states
\(M/N_i\) on distinct labels, combining duplicate weights
first. Distinct additive orders give disjoint orbits.

A nonzero leading pole of order \(D\) forces denominator
degree at least \(D\). The diagonal alone has Hankel rank
\(L\), since its coefficients are \([L\mid t]\) and the
first \(L\) rows and columns form a permutation matrix.
These statements concern ordinary linear representations.
The following bound also covers access to sparse sequences
at all binary strides on the actual draw.

Except with probability below \(2^{-177}\) on the whole
panel, **every retained slot has odd part of \(L_i\) above
\(2^{70}\)**. This bound is unconditional. To prove it,
first suppose \(a\le256\) and \(m\le2^{70}\), so \(L\le2^{326}\).
All prime factors of the label belong to the set \(S\)
dividing \(\prod_{t\le2^{326}}(3^t-1)\). Their number
is below \(2^{653}\) by the bit length. Ignore 2 and 3.
With \(Y=2^{g/2}\), a factor larger than \(Y\) has total
union cost at most \(2^{653}(1/Y+1/R)\). Otherwise
multiply factors with multiplicity until first reaching
\(Y\), obtaining an \(S\)-smooth divisor in \([Y,R]\).
Its slot probability is at most twice its reciprocal.
Rankin's bound gives total probability at most
\[
  2Y^{-1/80}\prod_{p\in S}(1-p^{-79/80})^{-1}.
\]
The base-two log of the product is below 70,000 by
\((2/\log2)\sum_{j\le 2^{653}}j^{-79/80}\), while
\(g/160>10^6\). This case costs less than \(2^{-959999}\).

If \(a>256\), one prime factor \(p\) must have
\(p=1\bmod2^{256}\). Since \(a\le d\) after the split
check, \(m\le2^{70}\) would place that prime among the
divisors of \(\prod_{j\le2^{70}}(3^{Dj}-1)\). There are
fewer than \(2^{d+141}\) of these, and the \(k\)-th
eligible distinct prime is at least \(1+k2^{256}\).
The union bound is
\[
 2^{d+141-g}+2^{-256}(1+(d+141)\log2)<2^{-205}.
\]
Summing both cases over at most \(2^{27}\) slots proves
the claim. A diagonal return at \(2^j t\) requires
\(m\mid t\). Thus **all** the positive samples through
\(t=2^{70}\) vanish simultaneously for every \(j\ge0\).
The logarithmic derivative at zero after multiplication
by \(z\) has the same support restriction. At one bit
per term even one literal pass through that prefix exceeds
a year at 320 GB/s. Arbitrary nonbinary jumps or a
symbolic local evaluation would need a different argument.

### Measurements, annual allowance and decision

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_resolvent.py
~~~

The [replay](prime_norm_window_resolvent.py) tested 2,850
word pairs, 50 full or deleted integer characteristic
polynomials, 300 field/order combinations, 2,400 decimations
and 240 local products. It found ten inseparable hits and
64 cases with extra cycles. The translated products gave
182 usable local reads and 58 overflows. At miniature full
depth, the 336 groups had 80 empty, 148 single, 88 double
and 20 overloaded responses. All 236 recoveries with a
credited prime passed both Euler checks. Low-order controls
sent 64 false positions to proof. On the binary path,
1,344 bits and 644 products matched including 25 distinct
overlapping pairs. Omitting the inverse transform changed
55 of 56 windows. There were 408 conditional slope checks,
272 identical-seed failures and 176,940 cardinal evaluations.

Separate prime-researcher work reproduced both sampling
bounds and their crossings, the field constants, the
two resonance estimates, the principal parts and the
complete binary window on 56 small draws. Three timed
parent invocations used 2.63 CPU seconds, 2.83 summed wall
seconds and 62,668,800 bytes peak RSS. The first pilot
only challenged four larger **numeric** field candidates.
The complete replay covered all 17 in the specified order.
Independent work included .4692 timed CPU seconds and
scalar checks. No production labels, GPU, Colab or
predictive confirmation data.

The degree-12 address at the 13-moment crossing needs
269,906,936 bytes for 13 random words. Stream by forward
differences with 12 additions per position. A separate
copy of the input coefficients suffices for reconstruction.
Use 21 actions at .001 seconds each per position including
the original nine, 80 seconds per started 41,524,201 input
bytes, 75 reserve days, three setup hours, 60 seconds
decoding, one CPU launch second and another 4,660 seconds
of setup. The primary and independent replay each use
332,192,807 projected T4 squares at .0066899224 seconds
and one handoff second. Use 83,179,363 small multiplications
at two or three additions per multiply, priced at zero or
.001 seconds per addition. The shared [digit overflow
bound](prime_norm_window_affine.md) applies since each
slot is marginally uniform. The global execution debit
is .002002. No extra cost or success credit for retrying
an overfull or misleading word outside these reserves.

This leaves **18,918,030–19,333,927 seconds**, about
.310–.316 seconds per position, for the aggregate,
all additional storage, reduction, rejected inputs,
output and recovery costs. The 15-word full panel leaves
18,657,348–19,073,244 seconds. The 256-block alternative
needs 5,335,852,504 random bytes including the common
slope, so use a sequential seed file or regenerate
from a recorded stream, charging any reread inside the
remaining 18,450,377–18,866,274 seconds. No full-product
integer or permutation is priced as a materialized object.

The short calculation is the decoder. The local factors
in the miniature experiment came from explicit orbit
walks. A workable symbolic acquisition has yet to be
found. Keep the [direct clocks](prime_norm_window_affine.md)
and the [EFF award](https://www.eff.org/awards/coop) and
[rules](https://www.eff.org/awards/coop/rules) check of
December 20. There is no claim. Next test simultaneous
elimination on the tripling permutation expressed as a
small number of interval exchanges, including cycles that
avoid a retained interval entirely and the cost of any
new breakpoints.

