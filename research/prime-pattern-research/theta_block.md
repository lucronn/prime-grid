# One weighted coefficient for a progression of candidates

## Protocol · 2026-12-16

On the same plus interval, let \(c(N)\) be the parity of the
number of representations \(N=x^2+16y^2\) with \(x,y\)
positive and \(x\) odd. Compare to the [primitive root
count](power_image.md). Use the square-divisor estimates
to control false passes. Try recovering one qualifying
position from a weighted parity over a large block even
when two positions have nonzero coefficients.

* Let \(K=2^{m-2}\), \(B=2^{23}\), \(P\) the product of
  odd primes through \(2^{26}\) and
  \(L=P\lfloor K/(BP)\rfloor\). Choose \(u\) uniformly below
  \(L\) conditional on the raw input at \(u\) surviving TF26.
  Use raw indices \(u+Lj,\ 0\le j<B\). Require proof of
  distinctness, exact sieve history, uniformity over blocks
  and unconditional estimates on the risk of any erroneous
  coefficient. Model the prime count separately using ordinary
  independent survivor odds. Price sensitivity to clustering.
* Take a uniform nonzero element \(z\) of the field of
  \(2^{128}\) elements. Sum \(z^j c(N_{u+Lj})\) and decode
  as a sum of one or two different powers, checking ambiguity
  and allowing a failure for a larger support. Bound the
  probability of any false singleton or pair **for the actual
  support**, charge all dictionary construction and extraction,
  then one complete Proth proof and its independent replay.
  Target success above 55% with one block. State how much
  time the weighted sum could take. An algebraic reduction
  needs an evaluator before receiving a target discount.
* Use the coefficient of the product of the two truncated
  square series. Try twisting in the cyclic quotient and
  check all extra terms from wraps and interval boundaries.
  Test whether binary digit compression of either input can
  work over arbitrary coefficient fields. Seek a large induced
  matching using the multiplicities of differences of squares
  and the projections of low or high digits. Consider also
  the effect of the twist and of fixing a power of two
  in the exponent of the second series.
* Verify the formula for all odd \(N\equiv1\bmod8\) through
  65,536 including squares. For small blocks take \(m=9,10,11\),
  use the trial primes 3, 5, \(B=8\), and every start in the
  indicated range surviving that sieve. Use a direct weighted
  convolution via the two positive square lists, compare to
  independent factorization and test both the clipped and
  naive cyclic evaluation. Exercise the decoder for all
  \(2^8\) subsets over an eight-bit field with every nonzero
  evaluation point, then the same subsets at a fixed point
  of the target field. Check irreducibility. Use deterministic
  proof and replay for every selected prime. Compare through
  replay with uniform testing after the same sieve and after
  trial division through 23. Record any missed primes. Limit
  pair generation by using the exact congruence before
  combining lists. Do not enumerate a target block.
* For the square-series rank argument, use \(m=5,6,7,9\)
  and all splits with three row digits for the \(2m\)-bit
  index. Compare the counted isolated columns and distinct
  isolated rows to exact rank over the binary field. Check
  all valuation and divisor estimates by integer bounds.
  Discard any claimed identity or bound failing a control.
  Preserve the earlier confirmation sets.

### Refinements before running controls

The integer rounding in the first proposed step can introduce
an extra prime factor. Use \(Q=K/(BP)\), \(h=\lfloor\log_2
Q\rfloor-25\) and \(L=P2^h\lfloor Q/2^h\rfloor\) at the
target. This keeps at least \(1-2^{-25}\) of the range and
makes every prime of the step available to the initial sieve.
Retain exact integer rounding in the small controls with only
3 and 5. Report extra step factors there. For the original
target and the following variants, include a model allowing
local correlations from primes beyond the sieve. Use the first
20 binomial moments and opposite Bonferroni parities for exact
counts of odd and even support sizes.

* Try two odd syndromes over a field of degree 23 for
  \(B=2^{23}-1\), and five over degree 24 for \(B=2^{24}-1\).
  A syndrome is the sum of the distinct position tags raised
  to the specified odd power. Use a primitive element, so
  every index has a different nonzero tag. Try to recover up
  to two or five positions from a small polynomial, Frobenius,
  trace splitting and bounded discrete logarithms. Price a
  separate random evaluation over a field of degree 82 to
  check the decoded set, charging the full additional sum.
  Test all subsets of the first eight positions and the fixed
  list of positions \(0,1,\lfloor B/2\rfloor,B-2,B-1\),
  taking nonempty prefixes through capacity and the empty
  set. Cross-check all field choices. Require exact decoding
  through capacity. Above capacity count failures conservatively.
* A review suggested a Lambert series choosing one member of
  each divisor pair by a quadratic nonresidue shared throughout
  the block. Test this identity on every eligible small block.
  Determine when coefficient extraction on progressions of
  indices admits a fixed linear recurrence under binary digit
  selection. Distinguish an infinite-series obstruction from
  a bound on the single finite aggregate.

### Extra controls before the block and rank runs

The short decoder and syndrome pilot is separate from the
candidate census. Use the element \(X\) of the degree-128
field on the tiny blocks, so its first eight powers are
independent. Send all returned positions to proof and replay,
and also price the first position alone. Compare with selecting
every nonzero clipped coefficient, including in blocks over
capacity. To test the sensitivity of the prime-count assumption,
use a common random rate with a two-point multiplier of mean
one and half-width \(1/4,1/2,1\).

Include both squares and nonsquares in an independent check
via the ordinary sum of divisors modulo four. Test the rank
bound on the original tables and on their cyclic folds using
\(H=D^2/8+2D,\ z=1\), padding to \(2m\) bits. Reverse the
folded second table about \(C=1+D(D/2+1)\). Count oriented
collisions before reducing in characteristic two, so even
exact cancellations are charged.

An independent review proposed extracting two Hasse coefficients
after shifting the convolution by \(2BH-C\) and twisting by
\(z(1+T)\). Before running that check, require the sum of orders
\(2B,3B\) to match the clipped value on every small block. Use
four admissible monomials to check the minimum order on unrestricted
inputs. Check the field moduli independently by shift-and-XOR
arithmetic. Investigate division by the folded Euler product in
the sum-of-divisors version.

## Exact sieve history and candidate supply

Put \(m=166096404,\ D=2^m,\ Y=2^{26}\). There are \(K=D/4\)
raw positions \(N_i=1+D(D/2+1+2i)\) of exactly 100 million
decimal digits. Throughout, \(P\) is the product of all odd
primes through \(Y\) and \(V=\varphi(P)/P\). The
[finite sieve calculation](cf_sieve.md) gives \(\log_2 P<
97000000\) and \(0.062<V<0.0625\). For each block length \(B\)
in the table below use
\[
 Q=K/(BP),\quad h=\lfloor\log_2 Q\rfloor-25,\quad
 L=P2^h\lfloor Q/2^h\rfloor,\quad H=2DL .
\]
Here \(h>0\), the last factor in \(L\) is below \(Y\) and
\(1-2^{-25}<BL/K<1\). The strict upper endpoint follows
since \(P\) cannot divide \(K\).

Draw \(u\) uniformly from the \(LV\) indices in \([0,L)\)
with \(\gcd(N_u,P)=1\). This can use a uniform index and
rejection, taking mean \(1/V<16.13\) proposals. Equivalently
choose the residue of \(N_u\) uniformly among the nonzero
classes at each prime, reconstruct \(u\bmod P\) by CRT and
choose its lift uniformly. Set \(C=N_u\). The candidates
\(C+jH,\ 0\le j<B\), have identical residues at every trial
prime. A common divisor at two positions divides \(H(j-j')\).
All its prime factors would be at most \(Y\), impossible.

There are exactly \(LV\) disjoint blocks. A fixed position
is uniform within the screened part of its own slab. For an
event affecting a fraction \(\delta\) of the entire raw pool,
at most \(K\delta\) starts have even one such occurrence, so
the block risk is at most \(K\delta/(LV)\). For a common
Proth witness use the first of the first 128 odd primes
\(a\) with \((C/a)=-1\). Reciprocity gives \((a/N)=-1\)
at every position. Exact CRT independence makes the risk
of no such witness \(2^{-128}\).

## The binary coefficient

Write \(\chi_4\) for the nontrivial character modulo four.
The sum-of-two-squares theorem gives \(4\sum_{d\mid n}\chi_4(d)\)
signed ordered representations. At \(n\equiv1\bmod8\) each
has one odd entry and one divisible by four. Removing the four
axis representations of a square and dividing by eight gives
the count of positive pairs \(n=x^2+16y^2,\ x\) odd,
\[
 A(n)=\frac{\sum_{d\mid n}\chi_4(d)-[n\text{ square}]}2 .
\]
Every odd \(d\) agrees with \(\chi_4(d)\) modulo four, so
\(\sigma_1(n)\) can replace the numerator's divisor sum
when computing \(c(n)=A(n)\bmod2\).

No input here is a square. The only possible root between
\(D/\sqrt2\) and \(D\) squaring to one modulo \(D\) is
\(D-1\), which gives even multiplier \(D-2\). For any
nonsquare \(n\equiv1\bmod8\),
\[
 c(n)=\tau(n)/2\bmod2 .
\]
If a prime three modulo four has odd exponent there are at
least two such primes. The character sum is zero and four
divides \(\tau(n)\). Otherwise the factors at those primes
contribute one to the character sum and odd multipliers to
\(\tau(n)\). A split prime of odd exponent supplies the
factor two. Thus \(c(n)=1\) exactly at \(n=p f^2\) for a
prime \(p\) with \(v_p(f)\) even. Every prime qualifies and
any composite pass after TF26 has odd \(f>Y\).

For each \(f\le2^{192}\), \(p\) lies in one reduced class
modulo \(2D\) in an interval of length \(D^2/(2f^2)\).
Brun–Titchmarsh divided by \(K\) bounds its raw probability
by \(4/(f^2\log(D/(4f^2)))\). Convexity on the length-two
intervals centered at the odd integers above \(Y\) gives
\(\sum_{f>Y,\ f\ {\rm odd}}1/f^2\le1/(2Y)\). The
[large square estimate](literal_paths.md) bounds the other
range by \(2^{-191}\). The probability of any composite pass
in one screened block is therefore at most
\[
 \frac{B}{0.062(1-2^{-25})}
 \left(\frac{2}{Y(m-386)\log 2}+2^{-191}\right).
\]
This estimate requires uniform sampling of the block. It uses
neither a prime-density conjecture nor independence of positions.

### Two alternative series

If \((C/a)=-1\) each divisor pair has exactly one nonresidue
modulo \(a\). The coefficients at all positions can therefore
also be read from
\[
 \sum_{d\ge1,\ (d/a)=-1}\frac{X^d}{1-X^d}
\]
over the binary field. Alternatively use the negative logarithmic
derivative \(-XE'(X)/E(X)=\sum_{n\ge1}\sigma_1(n)X^n\)
of \(E=\prod_{d\ge1}(1-X^d)\) modulo four. Lift the weights
to the unramified characteristic-four extension, extract the
weighted coefficient and divide its even result by two into
the residue field. The pentagonal formula makes the numerator
and denominator sparse. Direct division after a cyclic fold
fails. If \(t\) is the order of the twist and \(\alpha^H=z\),
the order of \(\alpha\) divides \(tH_{\rm odd}\le2^{128}L<C\).
Every such root kills a factor of the Euler product truncated
through the last candidate, already in the residue field.
The folded denominator cannot be a unit. At \(t=B\) even the
factor \(1-X^{BH}\) vanishes in the quotient, with zero
derivative modulo four at the multiplicative lift.

## Recovering a short support

Let \(S(z)=\sum_{j<B}c(C+jH)z^j\). In the first design
choose \(z\) uniformly among the nonzero elements of the
degree-128 binary field. Build the dictionary \(z^j\mapsto j\),
aborting on collisions. Look up \(S\) and for each \(i\)
look up \(S+z^i\), retaining pairs only in increasing order.
Require a unique match including the empty set. For any
fixed support, each wrong proposed support creates a nonzero
polynomial of degree at most \(B-1\). Thus the chance of
any such match is bounded by
\[
 (1+B+\tbinom B2)(B-1)/(2^{128}-1)<2^{-59}.
\]
Repeated tags cost at most another \(\binom B2/(2^{128}-1)
<2^{-82}\), summing over distinct index gaps. The packed
dictionary alone takes 160 MiB at 20 bytes per entry. A
sorted implementation also pays for \(B-1\) multiplies,
sorting, \(B\) additions and up to \(B+1\) binary searches.

For the alternative designs put \(B=2^d-1\), take \(g\)
primitive in the degree-\(d\) field, and pay for \(h_0\)
odd power sums \(S(g^i)\), \(i=1,3,\ldots,2h_0-1\).
Squaring gives all even moments through \(2h_0\). If the
support has size \(s\le h_0\), the leading \(s\)-square
Hankel matrix \((S(g^{i+j+1}))_{0\le i,j<s}\) factors as
a Vandermonde matrix, the diagonal of the nonzero tags
and the transposed Vandermonde. It is invertible and every
larger leading block is singular. The largest invertible
system recovers the coefficients below the monic term of
the polynomial with those tags as roots, by its moment
recurrence. All moments vanish for the empty set.

Check divisibility into \(X^{2^d}-X\), then split by gcds
with trace coordinates \(\operatorname{Tr}(bX)\) and their
complements over a basis of \(b\)'s. Nondegeneracy of the
trace pairing separates any two distinct roots. Reject
zero roots and check the reconstructed moments. A baby-step
table of 2,897 or 4,096 entries suffices, with at most that
many giant steps per root. Use an independent random nonzero
evaluation in degree 82 after fixing the proposed support.
A wrong set passes with probability at most
\((B-1)/(2^{82}-1)<2^{-58}\). Charge that whole extra sum.
The checks protect extraction. Only a deterministic Proth
certificate and separate replay establish primality.

## Conditional discovery and cost

Use the ordinary survivor model \(p=1.7810724\cdot26/(2m)\).
For \(r\) distinct positions the forbidden start classes
at every prime \(\ell>Y\) are distinct. As a sensitivity
model for the prime count \(X\), set
\[
 M_r=\mathbb E\binom Xr=\binom Br p^r\Lambda_r,\qquad
 \Lambda_r=\prod_{\ell>Y}\frac{1-r/\ell}{(1-1/\ell)^r}.
\]
For \(2\le r\le20\),
\(1-r^2/(2(Y-r))\le\Lambda_r\le1\). Expand the negative log,
bound each term by \(r^2/(2\ell(\ell-r))\) and use
\(\sum_{j>Y}j^{-2}\le1/Y\). This controls the displayed
product. The joint prime moments are a hypothesis.

For \(1\le k\le h_0\), truncate
\(\sum_{r\ge k}(-1)^{r-k}\binom rk M_r\) at 20 for odd
\(k\) and 19 for even \(k\). The odd number of steps past
\(k\) gives a Bonferroni lower bound for \(\Pr(X=k)\).
Use the lower moment on positive terms and the upper on
negative terms. Sum and subtract the composite, witness
and decoding risks. Blocks above capacity count as failures.
On a successful decode only one position needs proving.

| Positions | Capacity | Sums | Composite risk below | Independent | Adjusted lower in model | Seconds per sum at equal cost |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 8,388,608 | 2 | 1 | \(3.503\,10^{-8}\) | 57.549892% | 57.549872% | 20,565,792 |
| 8,388,607 | 2 | 3 | \(3.503\,10^{-8}\) | 57.549891% | 57.549870% | 6,855,264 |
| 16,777,215 | 5 | 6 | \(7.005\,10^{-8}\) | 87.144498% | 87.143555% | 3,427,632 |

The time ceilings include extraction and all evaluator work.
They use a 365.25-day year, 75 days for generation, sieving,
setup, interruptions and retries, then 26.11 days apiece
for a Proth proof and independently implemented replay by
parity with the [T4 extrapolation](LEDGER.md). All remaining
work must take strictly less than the ceiling. Those costs
are assumptions. Sharing across the sums needs joint timing.

If the rate instead takes two equiprobable values \(p(1\pm w)\)
per block with conditional independence, the chances for the
first design are 55.57%, 49.55% and 24.47% at \(w=1/4,1/2,1\).
The third gives 84.38%, 75.74% and 33.15%. The local product
does not control this type of large-scale clustering.

## Exact clipping and a finite lower bound

Form the ordinary product
\[
 F(X)=\left(\sum_{0<x<D,\ x\ {\rm odd}}X^{x^2}\right)
       \left(\sum_{0<4y<D}X^{16y^2}\right).
\]
At \(T=C+(B-1)H\) the requested sum equals
\[
 [X^T] F(X)\sum_{j=0}^{B-1}z^jX^{(B-1-j)H}.
\]
When \(B\) is a power of two the multiplier is
\((X^H+z)^{B-1}\) in characteristic two. Directly reading
the residue \(C\bmod H\) modulo \(X^H-z\), normalized for
the initial shift, also includes unwanted lower and upper
terms \(C+jH\) outside the block.

For \(B=2^{23}\) put \(U=2BH-C>0\) and take the constant
coefficient in \(X\) of \(X^U F(X)\bmod(X^H-z(1+W))\),
calling it \(A(W)\). A monomial at \(C+jH\) contributes
\(z^q(1+W)^q\) for \(q=2B+j\). All contributing indices
satisfy \(0\le q<6B\), by \(C>D^2/2,\ \deg F<2D^2\)
and the lower bound on \(BH\). Lucas's theorem gives
\[
 \binom q{2B}+\binom q{3B}\equiv[2B\le q<3B]\pmod2 .
\]
Consequently \(S(z)=z^{-2B}([W^{2B}]+[W^{3B}])A(W)\).
This corrects all wraps in one twisted quotient. The
coefficient extraction inside that quotient is outstanding.

Two qualifications can be proved for arbitrary input tables.

* With the offset and twist fixed as above, no linear readout
  of orders below \(3B\) suffices on all monomials of degree
  at most \(2D^2-2\). All four \(q=B,2B,3B,4B\) occur in
  that range after the shift. Divide each test monomial by
  its nonzero factor \(z^q\). For each order below \(3B\)
  the four binomial coefficients sum to zero by Lucas.
  The required normalized outputs have exactly one nonzero.
* Give the two inputs arbitrary coefficients in indices
  \(0,\ldots,D^2-1\). The matrix of the clipped bilinear
  form has entries \(w_{a+b}\), with \(w_{C+jH}=z^j\)
  for \(0\le j<B\) and zero elsewhere. Its first \(T+1\)
  rows and columns are anti-triangular with nonzero
  anti-diagonal, and the remaining rows vanish. Its rank
  is \(T+1\). A scalar bilinear readout of independently
  linearly reduced inputs of dimension \(H\) has rank at
  most \(H\). Even with separate preprocessing per term,
  summing such readouts therefore needs at least \(2B\)
  terms since \(C>BH\). This bound assumes arbitrary inputs.

## Rank of the two actual square tables

For each input table allow either its original exponents
or a twist modulo \(X^H-z\), \(z\ne0\), including a shift
and reversal of the second table modulo \(H\). Pad unused
indices by zero. In any ordering of the binary index bits
let \(r=m/2\) be the number read into the row. The others
specify the column. An isolated column receives exactly one
original square, hence its entry survives in every field.

For any \(0<n<D^2\) we have
\[
 \tau(n)<2^{29\cdot2^{16}+\lfloor 2m/16\rfloor}.
\]
At primes below \(2^{16}\) each exponent plus one is below
\(2^{29}\). At larger primes bound \(e+1\le2^e\) and sum
the exponents. If two different squares \(x^2,y^2\) land
in a common column, their original difference is a signed
sum on the \(r\) row digits plus a multiple of \(H\) in
the folded case, with an optional sign reversal. There are
at most \(3^r\) signed sums. The number of possible quotient
values for a table is at most \(1+\lceil D^2/H\rceil<
2^{26}\), so fewer than \(2^{27}\) quotient differences
suffice. At each nonzero difference the number of ordered
pairs is at most its divisor count by factoring
\((x-y)(x+y)\). Therefore the number of original terms in
nonisolated columns is below
\[
 2^{\lceil8r/5\rceil+27+22662594}=2^{155539745}<2^{m-10000000}.
\]

Restrict the first list to \(x>D/2\) and the second to
\(4y>D/2,\ y\) odd. Each gives at least \(D/16\) terms.
Write \(l\) for the number of low row bits below \(m\)
and \(a=r-l\) for the high ones. Low bits give at most
\(4\cdot2^{m-l}\) possibilities per row for odd \(x\)
by the square roots modulo \(D\). For \(16y^2\) with odd
\(y\), the corresponding bound is \(16\cdot2^{m-l}\)
using the four roots modulo \(D/16\) and four lifts into
\([0,D/4)\). The shift and reversal preserve the count
since \(D\mid H\). For the high bits, the floor of the
square divided by \(D\) is strictly increasing above
\(D/2\). At a fixed wrap this gives at most \(2^{m-a}\)
possibilities per row, also after a reflection.

Either \(l\) or \(a\) is at least \(r/2\). More than \(D/32\)
terms survive in isolated columns. Taking one such column
per distinct row gives a diagonal minor after reordering.
For each original table the rank exceeds \(2^{41524092}\).
After folding, allowing the full factor \(2^{26}\) on the
high-bit estimate gives rank above \(2^{41524070}\).
This rules out compact exact linear digit representations
of the separate inputs. The scalar at their fixed values
could admit a different algorithm.

## Infinite binary sections

Fix \(A>0,\ H>0,\ (A,H)=1,\ 8\mid H,\ A\equiv1\bmod8\).
For \(r\ge0,\ 0\le j<2^r\), define
\[
 F_{r,j}(X)=\sum_{t\ge0}c(A+H(2^r t+j))X^t .
\]
These series and \(1\) are linearly independent over rational
functions in \(X\) with coefficients in any field, including
when the coefficient at each index is multiplied by any fixed
nonzero geometric weight. To see this, clear denominators,
collect equal terms and inspect the coefficient at large \(t\).
Each monomial shift by \(b\) produces a primitive affine form
\(A+H(2^r(t-b)+j)\). Distinct forms are nonproportional.
Their odd constant terms distinguish the two-adic valuations
of the slopes after cross multiplication, and at equal depth
the allowed \(j\) determines the shifts uniquely.

Keep one form with nonzero coefficient as anchor. For each
other form choose a distinct prime \(q\equiv3\bmod4\)
avoiding the slopes and its determinant with the anchor.
Force that form to equal \(q\bmod q^2\). CRT leaves the
anchor in a reduced progression, so Dirichlet supplies
arbitrarily large \(t\) making it prime. All other forms
have a prime three modulo four to exact exponent one and
give zero. The anchor contributes a nonzero term, a
contradiction. A polynomial by itself cannot vanish as a
formal series unless it is zero.

This excludes finite linear closure under binary sections.
At a fixed depth in characteristic two it also excludes
nonzero additive-polynomial relations among the unweighted
series. Indeed, take sections at the largest Frobenius
depth after clearing denominators. A term \(X^bF_{r,j}^{2^e}\)
contributes, on its compatible residue classes, shifts of
descendants of depth \(r+e_{\max}-e\). Distinct \(e\)'s
give distinct depths, and for fixed \(e\) the residue and
shift recover the original \(b,j\). Across depths there
are actual identities such as
\(F_{r,j}=F_{r+1,j}^2+XF_{r+1,j+2^r}^2\). The argument for
the infinite series gives no numerical runtime bound for
one finite block.

## Measurements

Run [python3 -B theta_block.py](theta_block.py),
[python3 -B theta_decode.py](theta_decode.py) and
[python3 -B theta_check.py](theta_check.py). The oriented
counts, factorization and divisor sums agreed on 8,192
inputs, including 128 squares. The 56 small screened blocks
gave 448 survivors from 840 covered raw inputs. The lengths
\(L=15,30,60\) had no extra odd primes. Eight pairs shared
a factor since these small controls allow position differences
above the sieve. The Lambert identity held in all 42 eligible
blocks for 56 choices of witness. The naive quotient included
392 lower and 257 upper pairs and gave 56 wrong sums. Both
Hasse orders together agreed with direct integer square-root
checks on all 56 blocks and all 686 occupied bins.

| Method | Full tests | Proved primes | Misses | Precision lift | Seconds through replay |
| --- | ---: | ---: | ---: | ---: | ---: |
| Uniform | 448 | 119 | 0 | 1 | 0.00534 |
| Trial division through 23 | 275 | 119 | 0 | 1.629 | 0.00278 |
| All clipped positives | 132 | 119 | 0 | 3.394 | 0.01862 |
| Decoded support up to two | 52 | 46 | 73 | 3.330 | 0.02129 |
| First decoded position | 31 | 29 | 90 | 3.522 | 0.02104 |

There were 52 blocks containing a prime, 22 blocks over
capacity, and 29 with a prime at the first returned position.
These are exact arithmetic censuses on small numbers with
a much larger prime rate than the target. Each lift is
relative to uniform precision on exactly the same pool.
Charging the full computation reverses the apparent advantage.

In degree eight, 7 points gave repeated tags. Of 65,280
trials, 8,888 gave exact recoveries within capacity and
120 gave spurious proposals above it. In degree 128 the
fixed point recovered all 37 short sets and produced no
spurious proposal. In degrees 23 and 24, the element \(X\)
is primitive. All 37 and 219 short sets and all 4 and 7
full-range tests decoded exactly. Of 219 and 37 oversized
sets respectively, 108 and 36 had no match. The independent
degree-82 field check rejected all 111 and 1 wrong proposals.
The full-range cases including baby-step setup took 0.0261
and 0.2866 seconds combined per design. Field checks used a
second arithmetic implementation.

The 3,040 original and 3,040 folded splits had 338,517
and 232,860 isolated columns, 14,919 and 10,393 induced
rows, and summed binary ranks 15,317 and 11,571. All
inequalities held. The three final runs used 4.48 CPU
seconds and 7.91 seconds summed wall on the Apple M4,
under 23.3 MiB peak RSS. The preliminary decoder check
used a further 0.27 CPU seconds. No GPU or Colab work.
Independent reviews supplied the correlated model, decoder,
Lambert series, binary-section and Hasse arguments. There
is no affordable extraction yet, so the full-test baseline
remains 4,972,340 Proth tests plus one independent replay.
