# Summing field addresses at the fixed theta coefficient

## Protocol · 2026-12-18

Test the [degree-five draw](quadratic_line_bch.md) on the
[original line](quadratic_line_cubes.md). For every fixed nonempty
set of at most \(2^{21}\) addresses, including partial Gray blocks,
seek rank above \(2^{1300000}\) for the exact parity as a matrix of
low-word versus high-word polynomial seeds. Assume only the
[previous minimum prime mass](quadratic_line_start_sections.md).
Use both the true prime flag and the positive odd-coordinate flag
at the actual coefficient. A failure of any inequality or miniature
identity rejects the stated bound.

* Evaluate an address polynomial by reduction modulo the root
  product of the requested set. Check the sparse linearized
  product on affine flats, the general power-sum identity and
  the first nonzero power sum on all nonempty subsets of a
  four-bit field. Try the constant derivative outside flats and
  dropping the top term on flats. Check the exact scalar at the
  [six small progressions](quadratic_line_fourth.py) by comparison
  with direct positive-coordinate enumeration. Use seed 20261218,
  two random sets per size through eight and all aligned Gray
  blocks through that size. Retain integer carries and repeats.
* Strengthen the single-endpoint rank bound using 1,340,000
  inert primes to the first power. Count bad crossings that lift
  at every switched coordinate, including short CRT fibers.
  Check this bound on planted two-prime colors and require an
  exceptional lift where divisibility alone fails. Include
  both directions of the crossing.
* Expand each half in reduced field-word powers. Assign each
  binary digit of each exponent independently to one of the six
  polynomial coefficients. Test interval reachability with
  rotated binary weights, the dimension lost on omitting small
  modes, and joint coverage of a nonzero moment from any pair of
  retained rotations. Check all pairs of four-bit exponents at
  all nonempty address sets through eight and direct seed
  evaluations against the field expansion. Include a lost
  nonconstant mode and a failed one-sided choice.

Use only short exact arithmetic and previous small labels on one
low-priority CPU thread. Price the explicit separation against
the 23-query schedule including setup, proof and independent
replay. Distinguish simultaneous exact seed separation from the
work on one sampled query and from approximations.

## The field sum

Write \(F=\mathbb F_{2^{22}}\), \(S\subset F\), \(D=|S|>0\)
and \(P(X)=\prod_{v\in S}(X-v)\). For any polynomial \(H\),
Lagrange interpolation gives
\[
 \sum_{v\in S}H(v)=[X^{D-1}]\big(H P'\bmod P\big).
\]
Indeed each cardinal polynomial has leading coefficient
\(1/P'(v)\). Equivalently, for \(C(z)=z^DP(1/z)\) the
power sums \(s_j=\sum_{v\in S}v^j\) satisfy
\[
 C(z)\sum_{j\ge0}s_jz^j = D C(z)+zC'(z).
\]
Here \(v^0=1\) even at zero. The first nonzero \(s_t\)
has \(t<D\) by the invertibility of the Vandermonde matrix.

For an affine flat \(a+U\), \(P(X)=P_U(X)+P_U(a)\)
with \(P_U\) linearized. Adjoining a basis element \(w\)
replaces the current linearized polynomial \(L\) by
\(L^2+L(w)L\), starting at \(X\). Thus \(P'\) is a
nonzero constant and \(t=D-1\). The scalar is the top
remainder coefficient times \(P'\). This gives a short
description of the summation functional. The function
to reduce still has to encode the integer \(Z(t_0+18i)\),
its square and the [positive theta bit](quadratic_line_fourth.md).
Every seed word has field degree at most five, while taking
the field square of that word does not give its integer square.

## A bound on the actual coefficient as a function of the seed

Let \(f(i)\) denote either the true prime bit or the parity of
positive odd \(x,y\) at \(x^2+8y^2=A^2-2Z^2(t_0+18i)^2\).
Take the original \(83388608\) index bits, in ascending
22-bit words. Put the first 1,895,195 complete words on the
row side and the rest on the column side. Each word is the
evaluation at \(v\) of its own degree-at-most-five polynomial
with six arbitrary field coefficients. The final word uses
only six output bits. For **each** nonempty \(S\) of size
at most \(2^{21}\), the matrix over all row and column seeds
of
\[
                Q_S=\sum_{v\in S} f(i(v)) \pmod2
\]
has rank **greater than \(2^{1339962}\)** assuming prime
fraction at least \(2^{-24}\). This covers the full
[six-scan plan](quadratic_line_bch.md) and all its partial
queries, with no assumption on the shape of the address set.
The bound is simultaneous over seeds for a fixed set.

### A larger identity minor before sampling

Fix the top six raw bits at a value for which the prime
fraction is still at least \(2^{-24}\), possible by averaging.
Use a constant polynomial for that truncated word. Write
the remaining index as \(i=i_0+r+B c\), with
\(B=2^{22\cdot1895195},\ C=2^{22\cdot1895196}\),
\(0\le r<B,\ 0\le c<C\), and \(i_0\) the fixed offset.
The [inert-prime census](quadratic_line_start_sections.md)
gives 12,610,153 primes \(p=7\bmod8\) between \(2^{26}\)
and \(2^{30}\). At most \(\lfloor166096417/26\rfloor\)
divide \(A\). Select \(s=1340000\) of the others, and set
\(P_0=\prod p,\ U=B/P_0,\ V=C/P_0\). Both \(U,V>2^s\)
since \(31s<22\cdot1895195\).

For each \(p\) fix a simple root \(\beta_p\) of the index
polynomial modulo \(p\), and color each prime cell by the
unordered pairs
\[
    \{r,\ \beta_p-i_0-Bc\}\pmod p .
\]
The entries of each pair differ. Among fewer than
\(P_0^2/2^s\) colors one contains more than
\(2^{s-24}UV\) prime cells. An orientation of this
color fixes \(r,c\bmod P_0\). A switch at \(p\)
forces both crossing cells onto \(\beta_p\bmod p\).
At valuation one both flags vanish since \(-2\) is a
nonsquare and the number exceeds \(p\). There is one
exceptional lift modulo \(p^2\).

Within this color connect cells of the same orientation.
Also connect any two for which **either** crossing takes
the exceptional lift at every switched prime. For a fixed
cell and a set of switches of product \(d\), the number
of neighbors including the fixed cell when \(d=1\) is at most
\[
   (U/d+1)(V+1)+(V/d+1)(U+1).
\]
Indeed for the first crossing each exceptional lift fixes
the other row one digit deeper modulo \(p^2\), leaving one
residue modulo \(P_0d\). For the reverse crossing use the
column, since \(B\) is a unit. Thus every closed neighborhood
has size at most
\[
 4UV\left(\prod_{p\mid P_0}(1+1/p)+2^s/\min(U,V)\right)
 < 12 UV ,
\]
using \(\sum 1/p<s/2^{26}<1/2\). Greedy deletion yields
more than \(2^{s-28}\) pairwise nonadjacent cells. Both
crossings of each pair are zero, giving a common identity
minor, since the [prime representation](quadratic_line_fourth.md)
sets both flags on the diagonal. The count uses first powers in the color and
charges every possible exceptional lift when deleting cells.

### Separating the address moments

Extend the binary matrix of \(f\) to \(F\). The rank stays
the same. In each word interpolate in the unique powers
\(0,\ldots,2^{22}-1\), an invertible change of basis on each
side. Call the coefficient matrix \(M_{e,h}\) for vectors of
low and high word exponents. For one word the substitution is
\[
 \left(\sum_{j=0}^5 a_j v^j\right)^e
 =
 \prod_{b:\ e_b=1}\left(\sum_{j=0}^5 a_j^{2^b}v^{j2^b}\right).
\]
Each bit independently contributes \(0,\ldots,5\) times
its weight to the address exponent. Each assignment gives
a different seed monomial, with every exponent below the
field size. The six exponents in that monomial sum to the
original \(e\). Thus no other word exponent or assignment
can change its coefficient. In the seed coefficient matrix
an entry for two such choices is exactly
\(M_{e,h}s_{u+w}\), with \(u,w\) the two address exponents.

Call a vector retained at rotation \(b\) if it can supply
every address exponent \(2^b j\), \(0\le j\le 2^{20}\),
as a function on the field. Positive powers are read
cyclically modulo \(2^{22}-1\) and exponent zero stays
separate. Assign each retained vector one such rotation.
Within a pair of rotation classes \(b,c\) swap sides if
needed so \(\delta=c-b\bmod22\) lies in \(0,\ldots,11\).
Choose \(t<D\) with \(s_t\ne0\). For \(\delta>0\) take
\[
 j=t\bmod 2^\delta,\qquad k=\lfloor t/2^\delta\rfloor .
\]
For \(\delta=0\) take \(j=\min(t,2^{20}),\ k=t-j\).
All four choices are in the retained range, and the two
contributions sum to the power \(2^b t\) as a function.
The resulting submatrix is precisely that block of \(M\)
times the common nonzero scalar \(s_t^{2^b}\). A choice
of seed monomial for each row or column works throughout
that block. Interpolation in the seed variables again
preserves rank.

### Counting omitted exponents

For a vector of word exponents let \(n_i\) count the
ones at bit \(i\) across its words. Starting at any
rotation, read these counts cyclically as \(m_0,m_1,\ldots\).
The accessible sums contain every integer through
\(L=5\sum_{j<h}2^j m_j\) if before including position \(j\)
the running total is at least \(2^j-1\). The translated
intervals touch or overlap. Stop just before the first
position \(h\) where this fails. On an omitted vector every
start stops by \(h=21\) and
\[
       \sum_{j<h}2^j m_j
       \le t_h=\left\lfloor\min(2^h-2,2^{20}-1)/5\right\rfloor.
\]

These stopped blocks partition the cycle after a suitable
cut. Choose a start with maximum stopped length \(h\),
and cut at its end. A start strictly inside the block,
at offset \(i\), cannot pass this end. The prefix used
at least \(2^i-1\) of the total at most \(2^h-2\), so
the remaining scaled total is at most \(2^{h-i}-2\)
after integer rounding.
A start before the block would need length greater than
\(h\) to pass the end. Hence successive stopped blocks
from the cut finish exactly at that cut one cycle later.

For \(a\le1895196\) words each length-\(h\) block has
at most \(\binom{a+t_h}{t_h}\) assignments, by counting
the \(a\) nonnegative integers written in these bit
positions with sum at most \(t_h\). Allow all \(2^{22}\)
subsets of cut positions. The [integer replay](quadratic_line_field_trace.py)
uses \(\binom{a+t}{t}\le (3(a+t)/t)^t\) for positive \(t\),
rounds the base up to a power of two and maximizes the
sum of exponent bounds over all compositions of 22 with
parts at most 21. This gives at most \(2^{1048597}\)
omitted vectors on either side. Removing those rows and
columns leaves rank above \(2^{s-29}\). Partitioning the
remainder into \(22^2<2^9\) rotation blocks leaves one
of rank above \(2^{s-38}\), proving the claim.

For a proper subset larger than half the field, apply
the moment argument to its nonempty complement.
For every \(0\le j<2^{22}-1\) the sum of the \(j\)-th
powers on the whole field vanishes, including \(j=0\)
in characteristic two. Thus the same nonzero low
moment works for the original subset. This extends
the rank bound to every nonempty proper subset.

## Replay and cost

Run [the checks](quadratic_line_field_trace.py) in the
[one-thread environment](quadratic_line_supply.md). All
65,535 nonempty four-bit address sets passed the power-sum
test. There were 307 affine flats. Replacing the derivative
by its constant term failed the first-power check on
65,180 nonflats. The full eight-point flat has first power
seven, so a lone word exponent one with address powers
zero through five is lost. The test covered 2,401 distinct
seed monomials, 256 direct seed evaluations, 8,820,450
two-sided moment choices grouped by first power, 24,576
digit prefixes and 28 omitted-vector partitions. Of 33,816
CRT crossings, 651 with at least one switch took every
exceptional lift. Counting a single division as a guaranteed
valuation one would fail there.

On 64 previously used miniatures the ideal enumeration
agreed with direct positive-coordinate enumeration. The
276 address sums used 816 slots, with repeated indices
in 96 queries and 45 odd answers. This control interpolates
all sixteen address values before reducing the polynomial.
It incurs every corresponding label cost. The M4 run took
1.04 CPU seconds, 1.08 wall seconds and 59,506,688 bytes
peak RSS. No training, new predictive holdout, GPU, cloud
or target powers.

At 320 decimal GB/s reading even one bit per separated
term in a dense pass would take over \(2^{1339895}\) years.
This prices explicit linear separation across this seed cut.
The rank argument leaves nonlinear evaluation, an implicit
representation, a single sampled query and approximate
answers open. The [six-million-slot model](quadratic_line_bch.md)
has a conditional .50760446 floor, about .0003306 error per
adaptive answer if equally charged, and 8.914–10.369 days
per answer after 1 ms per position, 75 reserve days and two
proof paths. Direct testing remains 364,394–601,461 T4-years
for half odds including proof and replay. Field summation
supplies no measured discovery discount. A next test would
evaluate the top remainder for an individual sampled seed
without first interpolating the complete address table.
