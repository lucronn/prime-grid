# Rank of a finite prime indicator after sieving

## Protocol · 2026-12-16

The [Euler product experiment](eta.md) gave a finite
minor using composites on the diagonal. Seek a lower
bound with actual primes on the diagonal and known
composites off it, including the masks used in the search.
Use \(N_i=24i+7,\ 0\le i<2^{330000000}\). Restrict the
top bit to one. Use the explicit prime number theorem for
modulus 24 to count prime entries in the upper half. Do
not construct any of those primes at target size.

* Split \(i=r+c\) on disjoint sets of binary positions.
  For primes \(p\ge5\) through \(2^{26}\), color an
  entry by the unordered pair of \(24r+7,-24c\bmod p\).
  Within a color, a change of orientation at one prime
  strikes the crossed entries. At a natural cut bound
  the number of orientations using CRT and the prime
  count. Also try paired residues modulo prime squares
  through \(p\le2^{25}\), forcing exact valuations one
  at two factors, to cover the ordinary series without
  any trial sieve.
* Attempt a bound uniform over all orders of the input
  bits at a balanced cut. A sufficient threshold is rank
  above \(2^{80}\), which would exceed the budget even
  at \(10^{15}\) individual states per second. Investigate
  conditioning each color's independent bits on earlier
  residues and choosing new primes adaptively by collision
  probability. A weaker bound on a restricted family of
  cuts needs to state the restriction explicitly.
* For an exhaustive control use the upper half of the
  \(m=10,12,14\) bit intervals, dividing the remaining
  bits between two sides with the smaller side on the
  rows. Check every balanced cut at \(m=10,12\) and
  the natural and alternating cuts at 14. Use \(p=5,7\)
  and either modulus \(p\) or \(p^2\), evaluating the
  actual finite matrices over the binary field by
  elimination. Check the certified orientations and
  every crossed entry, counting vacuous cases. For a
  nontrivial square-modulus comparison also take an
  \(m=20\) natural cut and \(p=5,7\), using prime
  and divisor sieves for the crossed positions only
  if the full census is expensive. Treat the upper
  mask as specified for the smaller controls with
  sieve primes 5 and 7 in place of TF28. This tests
  the rank proof, with no predicted labels.

Only small CPU controls, and no change to the untouched
ranking or cyclotomic samples. The target coefficient
index range is larger than this tensor. A direct sum at
one fixed choice of digits can use less information.

### Added control for arbitrary cuts

The proposed lifting argument can avoid selecting primes
modulo their squares. Cross two prime cells in one group
and count obstructions in the entire rectangle. Use the
larger forbidden set \(p t^2\) for all three indicators.
Before inspecting these counts, freeze the same cuts
through 14 bits, with 5 and 7 as before. Keep *all*
retained prime cells including repeated signatures. Check
each ordered pair with a forbidden first cross, including
the diagonal. Group by the product \(d\) of swapped primes.
Test the square-divisibility or exceptional-prime alternative,
the count of possible opposite signatures, and the global
pair bound using the actual largest residue buckets. Test
the resulting independent-set lower bound against direct
elimination. The earlier matrix ranks and orientation counts
are already known. This is a proof check, with no holdout.

## Which entries the proof covers

Write \(J=2^m,\ J/2\le i<J,\ N_i=24i+7\). Keep the
planned \(m=330000000\). The same argument below also
works at \(m=332192830\), where the entire rectangle
lies between \(3H\,2^{28}/8\) and \(3H\,2^{28}/4\)
in candidate value, \(H=2^{332192807}\). Every number
there has at least 100 million decimal digits and every index fits
the truncated series used for [the sum](eta.md).

On this rectangle consider three binary matrices:

* the prime indicator,
* the primitive representation parity, supported on prime powers,
* the ordinary coefficient of \(E^7\), equal to
  \(\tau(N_i)/2\bmod 2\).

All have ones at primes. Since \(N_i\) is seven modulo
eight, every prime power here has odd exponent. An odd
half-divisor count requires exactly one prime exponent
one modulo four and every other exponent even. Thus
every support is contained in the set \(N_i=p t^2\)
for some prime \(p\). The elementary divisor argument
also applies when the represented number is below the
target size.

We can strike entries by any mask keeping primes in this
rectangle except possibly those with \(N_i+1\) a proper
power. In particular, extend the trial sieve through
\(2^{28}\) and this algebraic exclusion to every index.
If \(N_i\) is prime and \(N_i+1=a^b,\ b>1\), the factor
\(a-1\) forces \(a=2\). The interval contains at most
one such prime. This extension of the mask does **not**
impose the sparse progression \(H\mid N_i+1\). Extracting
just that progression fixes almost every digit.

### Density lemma

For the Chebyshev sum in the class seven modulo 24 use
\[
 |\theta(x;24,7)-x/8| < x/(160\log x)
 \qquad (x\ge 8\cdot10^9).
\]
This is the small-modulus bound of Bennett, Martin,
O'Bryant and Rechnitzer, Theorem 1.2.
[Paper](https://arxiv.org/pdf/1802.00085#page=5).

Subtract at \(24J\) and \(12J\). The main term is \(1.5J\)
and the sum of errors is below \(0.1J\). Since
\(\log(24J)<2^{28}\), more than \(1.4J/2^{28}\)
positions are prime. After the possible removal there
are at least \(J/2^{29}\) retained primes. The stronger
bound on their fraction among the \(J/2\) entries is
\(2.8/2^{28}-2/J\), enough to keep more than \(2^{-27}\)
mass even after losing \(2^{-40}\) of the whole rectangle.
No independence or heuristic prime density is used.

## Natural low and high digits

Split \(i=r+c\) into low bits and the remaining high
bits, with the top bit fixed to one. Use the smaller
balanced side for the low bits. For each prime from
five through \(2^{26}\) put
\[
 a_p=24r+7,\quad b_p=-24c\pmod p.
\]
At a retained prime the residues differ. Group these
cells by the unordered pairs \(\{a_p,b_p\}\) for all
\(s\) primes. Write \(P=\prod p\). There are fewer than
\(P^2/2^s\) groups. Inside each group, two cells with
different ordered pairs at any prime give *both*
crosses divisible by that prime.

Each ordered signature determines both sides modulo
\(P\) by CRT. Each side is an interval, possibly scaled
by an invertible power of two. Its maximum bucket size
is at most twice the mean since the length exceeds \(P\).
There are at most \(2J/P^2\) cells per ordered signature.
Thus more than \(2^{s-30}\) different orientations occur
in one group, giving an identity minor for the prime bit
and for every trial-masked bit above. For the unmasked
primitive bit take the larger parity class of the
orientation strings. Any two remaining strings have
at least two differences, so the crosses are divisible
by two distinct primes.

For the unmasked ordinary bit use the primes from five
through \(2^{25}\), \(P=\prod p^2\), and replace the
pair by
\[
 \{24r+7,-24c+p\}\pmod {p^2}.
\]
A swap gives valuation exactly one on each cross. Keep
one orientation parity, at a loss of at most a factor
two. Two such valuations force zero for the ordinary
bit. The same identity minor works simultaneously for
all three matrices.

The [quotient sieve](cf_sieve.py) and the normalized
AM–GM product bound give 3,957,807 primes and
\(\log_2 P<97000000\) in the first construction.
For the square moduli \(s=2063687\) and
\(\log_2 P\le 50s<104000000\). Both fit easily in
either side. The respective rank bounds over every
field are **greater than \(2^{3957777}\)** for primes
and trial-masked bits, and **greater than \(2^{2063656}\)**
for the common minor with no sieve.

## Arbitrary balanced binary cuts

Assign the \(m-1\) free bit positions to two sides in
any way with their sizes differing by at most one,
absorbing the fixed top bit into the column. The
[residue lemma](prime_order.md) supplies \(s=150\)
different primes \(q\ge1000\) with product \(P<2^{30000}\).
It gives subprobabilities on row and column residues
modulo \(P\), each dominated by the actual distribution
and with every atom at most \(L/P,\ L=1.022^{150}\).
The sum of discarded masses is below \(2^{-40}\).
Distribute each residual weight uniformly among its
original preimages. Use product weights on cells. Each
cell weighs at most \(2/J\). The retained prime weight
\(V\) exceeds \(2^{-27}\) by the density lemma.

Group the retained primes by the same simple unordered
pairs as before, now at the selected \(q\). A single
ordered signature has weight at most \(L^2/P^2\).
The orientation argument alone already gives an identity
minor of size above \(2^{111}\) for primes and primitive
parity, keeping one parity class. Some \(q\) can exceed
the trial bound. A different argument covers the ordinary
bit, even without trial division.

### Counting both crosses together

For each group \(g\) let \(V_g\) be its prime weight.
Sum the products of endpoint weights over all **ordered**
pairs of these vertices \((r,c),(u,v)\) whose first
cross \(x=r+v\) has \(N_x=p t^2\). Include loops. Call
the result \(B_g\). Re-index by \(x\) and the other
cross \(y=u+c\). This is a bijection on pairs of cells
because the bit positions are disjoint. It preserves
the product of weights exactly.

Let \(d\mid P\) be the product of primes at which
the orientations differ, allowing \(d=1\). Both
\(N_x,N_y\) are multiples of \(d\). For almost all
forbidden \(x\) we have \(d^2\mid N_x\). The only
possible exception is when the prime \(p\) in \(p t^2\)
is one of the selected \(q\). There are at most
\(s\sqrt{24J}\) such exceptions, even ignoring \(d\).
Consequently the weight of possible first crosses at
each fixed \(d\) is at most
\[
 (2/J)\big(J/(2d^2)+1+s\sqrt{24J}\big)
 < (1+2^{-100})/d^2.
\]
Here we only need the full interval and the bit bound
on \(P\), with no assumption on residues modulo \(P^2\).

Given \(x,d\), at \(q\nmid d\) both ordered residues of
the opposite cross are fixed by those of \(x\). At
\(q\mid d\) they must agree with one another, giving at
most \(q\) choices. Thus \(y\) has at most \(d\) possible
ordered signatures and total weight at most \(dL^2/P^2\).
Every ordered pair under consideration belongs to only
one group. Summing over \(d\) gives
\[
 B=\sum_g B_g
 \le (1+2^{-100})\frac{L^2}{P^2}
      \prod_{q\mid P}(1+1/q)<2^{11}/P^2.
\]
The last bound uses \(L^2<2^{10}\) and
\(1.001^{150}<4/3\).

Within a group join two vertices when either cross is
forbidden. An independent set of vertices gives the
required identity minor, since a common row or column
would already make a forbidden cross. For positive
vertex weights \(w_i\), start independent exponential
clocks with rates \(w_i\) and take local minima. The
expected size is \(\sum_i (w_i/\sum_{j\in N[i]}w_j)\)
using closed neighborhoods. Cauchy–Schwarz bounds this
below by \(V_g^2/(2B_g)\), since loops are included and
each edge contributes in at least one direction. Applying
Cauchy–Schwarz again across the fewer than \(P^2/2^s\)
groups gives
\[
 \max_g\alpha_g \ge
 \frac{V^2}{2B\,\#\{g\}}>2^{150-54-12}=2^{84}.
\]

This common minor is independent of the field. It is a
bound on the required dimension at a balanced cut in a
linear digit-by-digit evaluation of the full sequence,
including a product of digit matrices in any fixed order.
Even visiting \(2^{84}\) states at \(10^{15}\) per second
would take over 600 years. A sparse computation need not
visit all states. The bound does not price a direct scalar
formula for the one fixed progression or an approximate
ranking with missed primes.

## Finite checks

Run [prime_rank.py](prime_rank.py) and
[prime_order.py](prime_order.py) with Python and assertions
enabled. At \(m=10,12,14,20\) respectively the upper halves
contained 157, 558, 1,938 and 94,092 primes before the
power mask. A progression sieve determined primality.
Through 14 bits explicit trial factorizations checked
every label and identified all numbers \(p t^2\).
The other implementation counted small divisors directly.

All 126, 462, 2 and 1 cuts respectively had full row
rank 16, 32, 64 and 512 on each of the prime, ordinary
and masked ordinary matrices over the binary field.
The simple orientation check made 234,684 successful
directed crossings, and every cut had at least one.
The square-modulus version made 8,784, with **no**
nontrivial comparison on 126, 350, 1 and 0 of the
respective cuts. At 20 bits alone it found 4,277
two-element orientation classes after the parity split.
The whole-rectangle count through 14 bits checked
540,144 ordered obstructions including loops. The
exceptional prime was five or seven in 15,838 cases.
All claimed inequalities passed.

On Apple M4 with Python 3.14.6 the final runs used
1.52 and 0.15 seconds wall, 1.50 and 0.13 seconds CPU,
with peaks of 69,828,608 and 17,825,792 bytes RSS.
The earlier run before adding the global count took
1.37 CPU seconds. The proofs involve no target labels.
There is no change to the supply, proof cost or modeled
discovery probability in [the original block](eta.md).

