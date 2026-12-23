# One 64-bit window in an ordinary binary series

## Protocol · 2026-12-20

Replace the [ten independent origins](prime_norm_half_lottery.md)
by a single contiguous TF25 progression. Use capacity
\(2^{23}\), slope length \(J=K/2^{32}\), and \(n=7900000\)
positions followed by 63 guards. Keep the original wheel
residues, including two at five and three at seven. Read
one 64-bit response with no public sieve after TF25,
one deterministic primary and a separate signed replay.
Test a reduction from the [three power sums](prime_moment_row.md)
to a **consecutive register window** whose 64 bits are
coefficients of one scalar binary series, spaced by the
Euler stride. Count the cost of obtaining the window,
including the first bit.

* Use the three binary field powers 1, 3 and 5 at degree
  23. Discard five dimensions after multiplying in the
  degree-69 product algebra by a uniform seed. Compare a
  seed uniform on all elements with a uniform unit, and
  include collisions on zero-divisors. Test whether every
  nonzero word in the kernel before multiplication is a
  unit. Predict a simultaneous bound on rival supports
  for **every fixed true support** of size one to three.
  Check [exact recoverability](prime_norm_half_lottery_cover.md)
  separately. Decode only the 32 possible lifts, favor
  shorter supports and choose uniformly among those tied.
  No credit for four or more marks. Use a quadratic
  minorant tight at two and three, and compare lengths
  7,500,000, 7,800,000, 7,900,000, 8,000,000 and
  \(2^{23}-64\). Test 63, 64 and 65 bits on the primary
  length. The 64-bit design was chosen after exploratory
  scalar arithmetic. Require a net floor over .5 after
  all charges, with no independence of prime flags.
* Build the actual product polynomial. Verify the window
  recurrence, multiplicative kernel, both orientations,
  address recovery and three field projections at the
  physical degree on short sparse panels. Check the
  rational numerator separately. For a reduced direct
  product exhaust every seed, kernel lift and difference,
  including nonunits. On actual positive norms use
  \(N_j=127+480(a+j\Delta)\), \(0\le a<\Delta\),
  \(\Delta=5,7,11\). Compare stepped coefficients with
  the packed response on the same terms, test every
  guard correction, verify labels by FLINT, and require
  failures from removing the corrections and reversing
  a tag. Check adverse ties and the probability minorant
  at finite support counts. Extrapolate only from the
  proof. No full-sized search, GPU or cloud runs.

### Follow-up after the register replay

Use the quadratic character-sum estimate in the exact
comparison to test the number of contributing labels
in **every** scalar combination of the 64 coordinates.
Predict at least 3.69 million relevant indices even
after an arbitrary invertible binary change of basis.
Test the first-bit prediction error with the
[adaptive low-bit probes](prime_norm_half_lottery_pivots.md)
on this new sampler. Use a bound uniform in the
choice of any one fixed output direction and any unit
seed independent of the row. Check all scalar weights on
a reduced complete period and verify the sign and
endpoints of the numerical bounds. Measure the 32-lift
decoder on its own, independently of the time spent
acquiring the input.

## Result

One 64-bit word on a single progression of **7,900,000**
positions suffices for a conditional net lower bound of
**.50019250**. Each bit is an ordinary coefficient of
the same binary series. Alternatively the word is one
coefficient with a packed binary mask, with a slightly
higher guarantee since the 63 guards can be dropped.
No secondary prime sieve or independent prime flags are
needed. The proof assumes Dirichlet GRH, the specified
uniform random draws, zero prior exclusions and an
evaluator with the stated price and reliability. Only
the small decoder and arithmetic controls have been
timed. The price of obtaining the word remains open.

### One ordinary progression

Use the [fixed wheel](prime_norm_half.md) and
[low origin](prime_norm_prefix.md). Write
\(k=166096420,\ X=2^{2k},\ K=2^{k+400}\),
\(m=2^{d+1}W_0\) where \(d\ge117521799\) and
\(W_0\) is the odd primorial through \(2^{25}\).
Use residues two at five, three at seven, one at every
other odd wheel prime and the same dyadic residue.
Let \(W=2^{23},\ J=K/2^{32}\) and draw independent
uniform \(0\le a<K,\ 0\le b<J\). Put
\[
 A=A_0+ma,\qquad S=m\left(\left\lfloor
       255X/(256Wm)\right\rfloor+b\right),\qquad N_j=A+jS .
\]
Take \(e=(A-7)/24,\ g=S/24\). We have \(0\le e<g\)
since \(A<X/2^{26}\) and \(S>255X/(256W)-m\).
The entire capacity satisfies
\(X/2^{27}<N_j<511X/512\) since \(WJ<K\) and
\(mK/X<2^{-56}\). The step between any two slot
indices has all prime factors on the wheel. The
[frozen first-index argument](prime_norm_prefix.md)
uses fewer than \(2K\) first indices and error at
most \(2^{k+30}/J=2^{-338}\) for the second count.
The [sharper moment constants](prime_norm_split.md)
therefore apply. Write
\[
 L=2^{21},\quad U=.2811038975,\quad V=.2811039304,
 \quad C=.0790194197,\quad \epsilon=8.4\cdot10^{-9}.
\]
At each slope single probabilities are in
\([U/L,V/L]\), with more than \(2^{k+377}\)
eligible prime anchors per position after the distance
guard. Each ordered distinct pair has probability at
most \(C/L^2\) after averaging over the slope.
Ordinary parity \(f_j\) at \(N_j\) marks every prime
and has false-mark probability below \(\epsilon/L\)
per position. Charge the entire capacity used for
possible extra marks and proof distance.

### A binary register with 22 delayed taps

Put \(q=2^{23},\ P=q-1\) and take \(\beta\) the
polynomial variable in the [verified field](prime_norm_half_lottery_tag.md)
of degree 23. Form \(D(T)\), the binary product of
the minimal polynomials of \(\beta,\beta^3,\beta^5\).
Their orbits are disjoint, by weight and cyclic spacing
of the binary digits, each of length 23. With bit zero
the constant term, the [replay](prime_norm_half_lottery_window.py)
finds \(D=\mathtt{0x20820cd24a0c145433}\), degree 69,
weight 23. The ring \(\mathcal R=\mathbb F_2[T]/D\)
is the direct product of those three fields. In a
polynomial basis multiplication by \(T\) uses one
shift and conditional reduction by the fixed mask.

For a row of length \(n\le P\), use the reversed
address \(n-1-j\). Its full word is
\[
              Z=\sum_{j<n} f_j T^{n-1-j}\in\mathcal R .
\]
Evaluating at the three roots gives the three power
sums on the addresses. The [exact comparison](prime_norm_half_lottery_cover.md)
proves injectivity on supports of size at most three,
including the blank. At \(n=P\) the full 69 bits are
necessary for guaranteed recovery by a projection of
these moments. The lower bound on the probability of
one through three primes uses \(z(4-z)/4\) at count
\(z\). With the ordinary losses this gives .52523199
for the exact 69-bit control with a packed mask.
The [uniform-triple test](prime_norm_half_lottery_cover.md)
uses that full length too. Neither comparison supplies
the success rate for the shorter row below.

Draw a uniform 69-bit seed \(r\in\mathcal R\).
Stop if it vanishes at any of the three roots. This
costs \(1-P^3/q^3\). Conditional on continuing,
\(r\) is uniform among the units. Write \(\ell\)
for extraction of bit 68 in the polynomial basis and
\[
     \Pi_b(Y)=(\ell(Y),\ell(TY),\ldots,\ell(T^{b-1}Y)).
\]
The packed word is \(\Pi_b(rZ)\), \(b=64\). Its
kernel before scaling consists of polynomials of
degree below \(69-b\), including zero. Indeed the
first observation removes the highest bit, the next
removes the next bit without wrap if the first was
zero, and so on. To lift an arbitrary reply, set
bits from the top downward, subtracting the predicted
window of each chosen monomial. This leaves five
free low bits. Every nonzero polynomial of such low
degree is a unit. Thus for **any** two different
full words the collision probability is
\[
  \pi_b=\frac{2^{69-b}-1}{P^3}
\]
if their difference is a unit and **zero** if the
difference has a vanishing field component. This
also applies at \(b=63,65\). Sampling all seeds
without the unit check would allow noninvertible
multipliers and invalidate this decoder.

### One series for the whole window

Define \(u_i=\ell(rT^i)\), \(D^*(t)=t^{69}D(1/t)\)
and
\[
 B_r(t)=D^*(t)\sum_{i<69}u_i t^i\bmod t^{69}.
\]
The register satisfies the recurrence with characteristic
polynomial \(D\), so \(\sum_{i\ge0}u_i t^i=B_r(t)/D^*(t)\).
The denominator mask is \(\mathtt{0x330a8a0c1492cc1041}\),
the same for all draws. Its 23 nonzero coefficients
include the current term and 22 delayed taps.
Set \(E(z)=\prod_{i\ge1}(1+z^i)\)
in characteristic two. Use the following 64 coefficients
of one scalar series, equally spaced by \(g\):
\[
     w_i=[z^{e+(n-1+i)g}]\,E(z)^7
                   \frac{B_r(z^g)}{D^*(z^g)},\qquad 0\le i<b .
\]
There are no preceding slots since \(e<g\). Expanding
the rational function and using the ordinary norm
identity gives exactly
\[
       w_i=\ell(T^irZ)+\sum_{j<i}f_{n+j}u_{i-1-j}.
\]
On absence of marks in the \(b-1\) guard positions,
the entire output is the desired word. Debit the
probability of any guard prime and the ordinary error
budget, without reading the guards separately. The
packed version instead takes the coefficient at
\(e+(n-1)g\) of \(E(z)^7\sum_{i<n}\Pi_b(rT^i)z^{ig}\),
with scalar multiplication on \(b\)-bit vectors. It
uses the projection before the sum, and has no guard
terms. Either form still needs an acquisition algorithm.

### Decoding with collisions

For each of the 32 lifts, evaluate at the three roots
and divide by the three components of \(r\). Use the
[short-support decoder](theta_decode.py) and recheck
all three entries. The even power sums come from
squaring. At \(h\le3\) nonzero distinct addresses
the size-\(h\) Hankel matrix on moments starting at
one is a Vandermonde matrix times the diagonal of
the addresses and the transpose Vandermonde. It is
invertible, and larger systems have deficient rank.
The locator roots therefore recover the addresses,
which are converted to positions in the progression.
Reject out-of-range sets. Choose the smallest cardinality
among valid lifts, treating blank or no match as failure.
Break ties uniformly and propose one member of the
chosen support. An independent 64-bit draw reduced
modulo the number of tied choices has distribution
error at most \(2^{69-b}/2^{64}\le2^{-58}\) for
the three tested widths. Budget \(2^{-57}\).

Fix the prime flags, taking the ideal tape with these
flags and empty guards first. A rival of size at most
two costs at most
\[
       d_b=\pi_b\left(1+n+\binom n2\right)
\]
by the union bound, excluding the true set in this
count if present. In its absence a singleton or pair
wins. At a true triple let \(Y\) count other triples
mapping to the observed word. The expected value is
at most \(M_b=\pi_b\binom n3\). Even without independence
between rivals, a uniform tie wins with probability
\(1/(1+Y)\) in the absence of shorter aliases.
Use the lower line through the two neighboring integers
around \(M_b\), valid at every nonnegative integer by
convexity. With \(j=\lfloor M_b\rfloor\) this gives
triple credit
\[
     t_b=\min\left(\frac34,
             \frac{2(j+1)-M_b}{(j+1)(j+2)}\right)
\]
before deducting \(d_b\). The shorter-alias charge
is taken only once. At 64 bits \(M_b=4.31540944\)
rounded upward, \(t_b>.18948635\), \(d_b<.000001639\).
The probability statement is over the independent
seed and tie draw for every fixed true support.
It permits an arbitrary distribution of triples.

Write \(\alpha=1-t_b/3,\ \gamma=\alpha-1/2\).
At prime count \(z\), use \(\alpha z-\gamma z(z-1)\).
At one, two and three this gives \(\alpha,1,t_b\).
At zero it gives zero, and at four it is nonpositive
since \(t_b\le3/4\), then decreases. Averaging the two
prime moments and subtracting each debit gives
\[
 \alpha nU/L-\gamma n(n-1)C/L^2
 -d_b-(1-P^3/q^3)-2^{-57}-(b-1)V/L
 -(n+b-1)\epsilon/L-.002002-2^{-60}.
\]
Coupling to the actual tape only charges the events of a
guard prime or any ordinary false mark. All positions,
including guards, lie below the original capacity.

| Positions | Bits | Net lower, rounded down |
|---:|---:|---:|
| 7,500,000 | 64 | .49835650 |
| 7,800,000 | 64 | .50004301 |
| 7,900,000 | 63 | .49838294 |
| 7,900,000 | 64 | .50019250 |
| 7,900,000 | 65 | .50303225 |
| 8,000,000 | 64 | .50012755 |
| 8,388,544 | 64 | .49783513 |

An independent prime-researcher obtained the same
crossing using the coarser reciprocal bound and a
uniformly distributed projection direction. The
register construction here uses the unit law and
pays the guards explicitly. The 63-bit result is
a failing sufficient bound, leaving that width open.

### What the first bit still costs

Any nonzero linear combination of the 64 outputs is
a nonzero functional on \(\mathcal R\), since the
window map is surjective and the seed a unit. On the
full orbit its signs have the form
\((-1)^{\operatorname{Tr}(ax+bx^3+cx^5)}\) with
\((a,b,c)\ne0\). The [quadratic character estimate](prime_norm_half_lottery_cover.md)
bounds the absolute sum including zero by
\(\sqrt{8q}=8192\). Zero contributes no set bit.
Thus **every scalar output direction** has weight
between \((q-8192)/2-(P-n)=3701601\) and
\((q+8192)/2=4198400\) on the core positions.
An invertible binary change of output basis cannot
give a sparse first mask. This counts dependencies
on a free binary tape. It does not lower-bound the
cost of an implicit computation on the actual labels.

For a fixed direction and seed independent of the
progression, apply the [low-information parity test](prime_norm_half_lottery_pivots.md)
to this subset of \(m_1\) core positions. Every gap
still has wheel support. The paired hidden completions
use the same anchor step, a smaller parent and exactly
the same clipped-interval argument. Put \(l=3701601\),
\(h=4198400,\ x_*=hU/L\). The odd-prime lower
\(m_1 U/L-m_1(m_1-1)C/L^2\) is concave, so its
minimum is at an endpoint and exceeds .24606158.
For the conditional mean of the prime count use the
variance upper about \(x=m_1U/L\)
\[
         h\delta+h^2(C-U^2)/L^2 < .000003076042
\]
with the same diagonal bound \(\delta\) as in the
probe proof. Use \(x_*\) in the Bayes inequality,
bounding the positive excess above it by the excess
above \(x\). Charge the whole guard error and the
allowed branch hits. Even with free postprocessing,
this restricted reader has scalar error **above
.18961479** for every such direction. The permitted
loss above half on this schedule is only .00019250.
This excludes using that class of predictors under
a worst-case debit for any erroneous bit. Errors that
leave the selected slot correct can have a different
cost.

### Measured checks and annual budget

Use the [single-thread command](prime_norm_half_mix.md)
with [this script](prime_norm_half_lottery_window.py).
The physical 69-bit polynomial and a fixed unit seed
were used on five sparse panels, including blank,
both endpoints, an interior pair and a triple.
All 160 lifts were tested, with 23 valid supports
in all. The true support was among the shortest
on all five panels. The 32-lift step took .032150
to .052620 M4 CPU seconds per panel, including the
initial small table on first use. These are measured
decoding times on synthetic replies. On the positive
norm test 1,702 labels included 558 FLINT primes
and 60 extra marks. All 1,472 output bits matched
the corrected register. Ignoring guards changed 733
bits and reversing the order changed 22 words.
The toy cubic product checked all 63 nonzero
differences with all 64 seeds. Its unit seeds
gave 147 erased differences with multiplicity.
Across 784 bins there were 287 shortest ties and
693 cases where a shorter set defeated a triple.
All 255 nonzero scalar combinations on the degree-four
control had weights between four and twelve.

Two low-priority runs used **1.48 M4 CPU seconds**,
1.57 summed wall seconds and 51,937,280 bytes peak
RSS. The packed random draw at physical scale takes
41,524,218 bytes including seed and tie coins. Use
16–80 seconds for input, 10,800 setup seconds, 75
reserve days and the [primary and independent signed
replay](prime_cube_compact.md), each at 546,863,877
squares and 761,534,917 linear operations priced at
.0066899224 and zero to .001 T4 seconds. At .001
seconds per distinct slot the packed version and
the shared guard version both leave **16,197,196–
17,720,330 seconds** after rounding down. Charging
all \(64n+\binom{64}2=505602016\) visits separately
leaves **15,699,494–17,222,628 seconds**. These are
allowances for all remaining setup, acquisition,
decoding, traffic and retries. Even the first scalar
index exceeds \(2^{332192830}\). The [direct
model](prime_near_precision.md) still projects
139,017–159,354 years to 50% on an M4 thread and
one T4. The register supplies no measured reduction
of that time.

