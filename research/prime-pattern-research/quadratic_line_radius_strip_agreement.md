# Local agreement enforced by zeros of the Gaussian section

## Protocol · 2026-12-18

Take the first unscreened [single-coefficient
question](quadratic_line_radius_strip_single.md).
Use signed lifts \(j=a+bh+cv-Qw\) for
\(h<2^{21},v<2,w<2^{22}\), all nonnegative.
Predict that the positive-label cutoff retains
exactly the same terms as the wrapped progression.
Give the 44 bits independent local copies in small
blocks covering all pairs. Include the cross terms
in the square. Use one wheel prime per directed
edge of each bit's copy cycle. Any nonconstant
cycle must have a rise. Force the lifted norm
at that edge to have valuation one. Test that
the resulting ordinary finite product gives the
actual scalar against the Gaussian theta series.

* Use the affine plane of order seven, deleting
  five collinear points or five points on a
  parabola. Compare with a triple cover from the
  order-45 Bose construction after deleting one
  point. Price factors, input terms, degree,
  copied digits, raw expansion, residue storage,
  implicit exponents and direct descent. Check
  every pair, the local cycles, every assigned
  prime and the full CRT, with no target powers.
  Use a width-44 synthetic polynomial to check
  consistent and inconsistent assignments.
* For a full small expansion use three free bits,
  the three pair blocks and a six-prime wheel.
  Test the all-lift sum on odd periods, both
  signs, cancellations and every inconsistent
  assignment. Check the cross terms independently
  by integer arithmetic. At a smaller wheel
  \(7\cdot23\) use one repeated variable in two
  factors at \(X=2^{17},2^{19}\), periods 3 and
  5. Compare directly with a separate Gaussian
  table on all shifts and both stages of a small
  two-copy search, including direct first-form
  points at each actual label. Seek wrong answers
  when dropping agreement and using the wrong
  wrap. Include nonpositive labels. Seed 442537.
  One low-priority process, no prediction labels,
  target-size powers or accelerator.

This tests a factorization of the scalar with
the actual theta coefficients. Charge any
enumeration of auxiliary assignments. A speed
claim requires less work than reading the
original \(2^{22}\) taps on the first question.

### Additional reductions before the replay

Two independent prime-researchers suggested reducing
the directions modulo \(Q\) before squaring. Center
each direction and complement any negatively oriented
bit, absorbing its offset into the intercept. Then
22 bits need just four more for the signed lift.
Compare the 26-point affine plane of order five
with one point at infinity against the lines in
three-dimensional affine space over the field of
three after deleting one point. Verify every tiny
signed lift on every choice of starts and steps
in the two-prime control. Test the whole product
on all local assignments for one duplicated bit.
Keep the first 44-variable constructions as cost
controls.

Also test the elementary lower bound from the
number of pairs that one block covers per term.
For 26 bits try to meet it with one pair, six
quadruples and 96 triples. Label the finite bits
modulo 24. Reserve intraclass edges modulo six
for the quadruples and use the difference-two
cycles for edges to two further bits. Develop the
three difference triples \((1,4,5),(3,10,11)\)
and \((7,8,9)\). Verify the full pair census,
the two-prime miniature and the growth of the
product before contracting with the theta series.

## Getting rid of all but four wrap bits

Write \(X=2^{166096417},A=X-1,\ L\) for the
755,450-bit split wheel and \(Y=A/(L\sqrt X)\).
Use the odd \(Q>Y\) of the [line sampler](quadratic_line_radius_strip_direct.md).
The first answer asks for the parity of the markers
on \(a+bh+cv\bmod Q,\ h<2^{21},v=0,1\) with all
parameters represented in \([0,Q)\). Write
\[
 T(j)=\frac{L^2(1+2j)^2-1}{8}
     =\frac{L^2-1}{8}+L^2\tau(j),\qquad
 \tau(j)=j(j+1)/2 .
\]
The marker at integer lift \(j\) uses
\(N=A^2-X(1+8T(j))\). At most one lift of a
slot can have \(N>0\), since \(|1+2j|<Y<Q\).
The centered lift lies at
\(w=\lfloor(a+bh+cv+(Q+1)/2)/Q\rfloor\) in
\(j=a+bh+cv-Qw\). It is in \([0,2^{22})\).
All other lifts are clipped, even when the
centered lift itself has a nonpositive label.
This first description has 44 binary variables.

Reduce the 22 directions \(2^i b\bmod Q\) and
\(c\bmod Q\) separately. When a direction exceeds
\(Q/2\), complement that bit and add the old
direction to the intercept, using the positive
opposite direction for the new bit. Reduce the
intercept to \(a_0\in[0,Q)\). Every unwrapped
sum is now in \([0,12Q)\). Four bits for
\(0\le w<16\) suffice. In all, with the last
four directions \(-2^iQ\), write
\[
         j=a_0+\sum_{i=0}^{25} d_i s_i .
\]
A restriction to a subset of original index bits
fixes the corresponding new bits after the recorded
complements. This handles every descent. The wrap
bits stay free. The later line groups use fewer
directions and the same construction.

## An ordinary univariate coefficient

Let \(J=X/8-1\) and
\[
 B(z)=\sum_{h=0}^J [q^{1+X(5+8h)}]\Delta^{17}(q)\,z^h .
\]
The required answer is \([z^J]B(z)\sum_s z^{T(j)}\).
This uses the [Gaussian source identity](quadratic_line_radius_euler_sources.md)
on the actual signed labels. For other exponents
below we work directly with \(\Delta^{17}\),
the mod-two count of positive odd solutions to
\(x^2+16y^2=N\). Indeed in characteristic two
\(\Delta^{16}(q)=\Delta(q^{16})\). The index
\(J-T\) gives exactly the label \(A^2-X(1+8T)\).

Choose a list of blocks covering all unordered
pairs of the input bits. Give every block private
binary copies of its bits. Assign each linear
term to one block containing its bit, and each
quadratic term to one block containing the pair.
For the 26-variable case the terms of \(T\)
beyond the constant \(T(a_0)\) are
\[
 L^2\sum_i (a_0d_i+\tau(d_i))s_i+
 L^2\sum_{i<j}d_i d_j s_i s_j .
\]
This also holds for negative directions. Write
\(F_D\) for the terms assigned to block \(D\).
Each is a multiple of \(L^2\) even when copies
in different blocks disagree.

Cycle the copies of each repeated bit in any fixed
order. For an edge \(e\) let \(E_e=s_{\rm next}-
s_{\rm current}\). Choose a distinct wheel prime
\(p_e=7\bmod8\) with \(p_e\nmid A\). Put
\(M=\prod_e p_e^2\) and take \(0\le\lambda_e<M\)
with
\[
 8X\lambda_e=A^2-p_e\bmod p_e^2,\qquad
 \lambda_e=0\bmod M/p_e^2 .
\]
At each copy add its incoming weight minus its
outgoing weight, multiplied by the local bit,
to \(F_D\). Call the resulting function \(F'_D\).
The exact answer is
\[
 \boxed{\quad [z^J]B(z)\,z^{T(a_0)}
          \prod_D\left(\sum_{\sigma\in\{0,1\}^D}
                                    z^{F'_D(\sigma)}\right).\quad}
\]
Keep negative exponents until all factors have
been combined, or shift each factor and the target
together. Restrictions can be imposed consistently
on every copy. Arithmetic is over the binary field.

To prove this, fix one assignment of local copies.
The new exponent \(T'\) includes
\(\sum_e\lambda_e E_e\). On consistent assignments
all corrections vanish. Otherwise some cycle has
a rise, \(E_e=1\). Modulo \(p_e^2\), the constant
has \(1+8T(a_0)=0\), and the uncorrected
nonconstant terms vanish. Consequently
\[
             A^2-X(1+8T')=p_e\bmod p_e^2 .
\]
No integer of valuation one at this prime can be
\(x^2+16y^2\), since \(-1\) is a nonsquare
there and divisibility would force both coordinates
to be divisible by the prime. If the index lies
outside the section it already contributes zero.
Thus **every inconsistent term vanishes in the
requested coefficient**. This is an identity
specific to the section, using neither random
hashes nor a density assumption.

## How short can the product be?

For 26 binary variables and a block of size \(b\)
use the full table of \(2^b\) assignments. It
covers at most \(\binom b2\) pairs. The ratio
\(2^b/\binom b2\) has minimum \(8/3\) at three
and four. Removing blocks of size below two leaves
a cost divisible by four. Hence covering all 325
pairs requires at least **868 input terms** in
this representation, before any accidental
coincidences in numerical exponents.

Here is a matching construction. Use bits in
\(\mathbb Z/24\) and two additional bits \(u,v\).
Use the one pair \(uv\) and six quadruples of
equal residue modulo six. At each \(i\bmod24\)
use the triple \(i,i+2,w_i\) with \(w_i=u\) or
\(v\) according to the parity of \(\lfloor i/2\rfloor\).
Each finite point therefore meets each extra point
once. Also take the three triples \(i,i+a,i+a+b\)
for \((a,b)=(1,4),(3,10),(7,8)\). The undirected
differences of these triples are respectively
\(1,4,5\), \(3,10,11\) and \(7,8,9\). Together
with 2 on the previous triples and 6 and 12
inside the quadruples this covers each pair once.
The 103 blocks have \(4+6\cdot16+96\cdot8=868\)
terms. There are 314 directed edges.

The shorter list of 30 factors uses the affine
plane of order five. Add the 26th point to each
line of one parallel class. The other designs and
the exact pair censuses are in the [replay](quadratic_line_radius_strip_agreement.py).

| Bits | Blocks | Factors | Input terms | Copy edges |
| ---: | --- | ---: | ---: | ---: |
| 44 | Order seven, remove five collinear points | 56 | 4,804 | 352 |
| 44 | Order seven, remove five parabola points | 56 | 4,928 | 352 |
| 44 | Bose triples with one point removed | 330 | 2,552 | 968 |
| 26 | Order five plus one point | 30 | 1,120 | 155 |
| 26 | Ternary affine lines with one point removed | 117 | 884 | 338 |
| 26 | Pair, quadruples and triples | 103 | 868 | 314 |

### Nineteen factors using a grouped digit

An independent prime-researcher obtained a different
tradeoff. Let \(t_i\) be the magnitude of the centered
residue of \(2^i b\), divided by \(Q\), for \(0\le i<21\).
Then \(2t_i+t_{i+1}\le1\). Summation gives
\(3\sum_i t_i\le20+t_0+2t_{20}\). After removing
the largest, the remaining twenty have mean at
most \(1/3\). Remove two more of the largest,
leaving sum at most six. Combine the three removed
bits and the translate bit in one 16-state digit
\(G\). Its values fit in a circular interval of
length at most \(15Q/16\) by cutting at a largest
gap. Thus the whole raw interval has length below
\(7Q\), so the centered lifts use at most eight
successive winding numbers. Shift the intercept
by the least winding times \(-Q\). Use three
winding bits and the other eighteen ordinary bits.

Double each point of the order-three affine plane
to get eighteen bits. Add one point at infinity
for each of three parallel classes, giving 21
ordinary bits. Use the twelve extended lines,
and partition the ordinary bits into seven triples,
keeping the infinity points together. Extend each
triple by the four bits of \(G\). Every ordinary
pair is covered and every ordinary bit meets all
of \(G\) together. Assign any repeated pair once.
The unary term of \(G\) and its interactions with
ordinary bits are full tables, all multiples of
\(L^2\). The same cycle construction applies.
There are 16 seven-bit and three six-bit factors
with 2,240 input terms and 130 edges. The replay
verified the cover and 20,740 lift-span tests.
A later group with fewer free directions can
fix unused original bits.

## The cost of taking the coefficient

The 30-factor design uses primes through 4,591,
a 3,242-bit \(M\) and 62,930 packed bytes for the
weights. The 868-term design uses primes through
10,151, a 7,310-bit \(M\) and 286,996 bytes. The
target CRT tests used only reductions of \(X\)
modulo small squares. For the centered 26-bit
description the absolute sum of the directions is
below \(26Q\) or equal to it in the relaxed bound.
By the triangle inequality the absolute term
sum, including intercept and all quadratic terms,
is below \(2^{10}X\) using \(L^2Q^2<(1+2^{-100})X\).
The tiny corrections fit within this slack.
The exponents fit 20,762,054 signed bytes each.
Explicit storage of 868 exponents at that width
would cost 18,021,462,872 bytes. The 352 raw
quadratic coefficients would take 7,308,243,008
bytes. Generating the entries in succession from
the directions trades storage for large products.
The huge factors in the original 44-bit winding
description can be avoided by using the centered
construction.

There is a stronger obstruction than the raw
assignment count. Modulo \(p_e^2\), the exponent
recovers \(E_e\in\{-1,0,1\}\), since \(\lambda_e\)
is a unit there and the uncorrected terms have
fixed residue. A nonconstant binary cycle is
uniquely determined by its signed edge differences.
Thus assignments with every cycle nonconstant
give distinct exponents even after all binary
cancellations. If bit \(i\) has \(k_i\) copies,
the bare product contains at least
\[
                       \prod_i(2^{k_i}-2)
\]
terms. Every one of these particular terms gives
zero when paired with the theta section. For
the 30-factor design the bound exceeds \(2^{153}\)
and for 868 input terms it exceeds \(2^{313}\).
For 19 factors it exceeds \(2^{127}\). Even the
last count takes over \(2^{60}\) years at one bit
per term and 320 decimal GB/s. This concerns
listing the uncontracted product.

Imposing all equalities before expansion goes
back to \(2^{26}\) assignments and then \(2^{22}\)
original taps after direct choice of the lift.
There is also a limit on ordinary table joins.
In a tree combining the blocks, the edges on
which one bit must be retained span the subtree
connecting its occurrences. Every two such
subtrees intersect at their common input block.
Subtrees of a tree have the Helly property. Root
the tree and take the deepest among the topmost
vertices of the subtrees. It lies in every subtree,
since each meets its subtree below that vertex
and starts no deeper. Hence at some node the
union of the incident variable sets contains all
26 bits. A join that explicitly loops over all
assignments to that union visits \(2^{26}\) tuples
there. This argument assumes full tables, with
no pruning from the theta section or lift range.

The [line plan](quadratic_line_radius_strip_single.md)
still takes 8,323,072 slots, at most 8,388,607 visits
through recovery, and 154,299,165 random bytes. Use
75 days of setup, coefficient preparation, retry and
validation allowance, 1 ms per slot and two projected
25.722–38.582 day T4 paths for quarter-power proof
and independent replay. The available 799,158–895,782
seconds per answer remain a requirement. The
factorization earns no measured acquisition speedup.

## Small controls

The order-seven line deletion and both selected
26-bit designs passed the integer identity on 12
synthetic assignments each and all 821 individual
directed rises. The three-bit test used the triangle
of pair blocks at \(X=2^{73}\) and period 75.
It checked 2,304 local assignments, including 2,016
inconsistent ones. Every surviving address multiset
agreed with explicit signed wrapping.

At \(L=161\), both small heights used independent
Gaussian square tables. All 4,864 local products
agreed with the zero tests on 2,432 mismatches
and with the first quadratic form on 608 signed
positions. The 456 queries included 160 odd replies
and 106 cancellations. Removing the corrections
changed 80 position answers. Ignoring the wrap
changed 152. These are arithmetic controls only.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_agreement.py
~~~

On the M4 a preliminary positive-point check
through exponent 23 took 1.08 CPU seconds and
1.10 wall seconds. The first product replay used
.23 CPU and .26 wall seconds. The final replay,
including the grouped digit and the 44-bit CRT,
used .49 CPU and .51 wall seconds. Peak RSS was
83,132,416 bytes per process. No target powers,
training, accelerator or cloud work.
