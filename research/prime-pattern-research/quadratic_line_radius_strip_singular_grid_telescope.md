# An odd pentagonal row on the first four Riesel bits

## Protocol · 2026-12-19

For a prime \(p=31\bmod48\), take \(A_j=p^{2j}(p+25)\).
Predict that the XOR of the actual \(7\bmod24\) marks on
\(N=A_j-v^2>0,\ (v,6p)=1,\ N=-1\bmod16,\ v>0\) is one
at every positive height. Use the \(E^7 E\) cancellation
with a restriction on one coordinate before the swap.
Compare with the unrestricted diagonal, the row at the
preceding height and the square correction. Check whether
the answer survives the next dyadic bit and a size cut.

* Compare both dyadic classes at \(p=31,79,127,223,271,367\)
  and \(j=0,1\), then at \(p=31,79\) and fresh \(j=2\).
  Check every label by divisor parity, the full answer by
  a direct diagonal count and the first three primes at
  the first two heights by Euler multiplication. Count
  actual primes and composite marks in each primitive row.
  Test the cut \(N>A_j/2\) and \(N=-1\bmod32\) separately.
  Reject any identity on one mismatch.
* Try imposing the full wheel and the existence of roots
  on the [grid residue](quadratic_line_radius_strip_singular_cube_grid.md)
  by fixing the auxiliary prime class. Check every local
  choice through 251 and compare a character-sum bound.
  Check the local swap on every pair of odd residues through
  modulus 128 at the six height-one centers. Price obtaining
  the auxiliary prime, count both on-step and off-step inputs
  and require a separate localization procedure for any
  discovery credit. Use one low-priority local thread and
  no production-sized integers.

## One forced answer

Write \(f(N)=\tau(N)/2\bmod2\) for positive \(N=7\bmod24\),
and zero for nonpositive arguments. For every prime
\(p=31\bmod48\) and \(j\ge1\),
\[
 \boxed{\displaystyle
 \bigoplus_{\substack{0<v<\sqrt{A_j},\ (v,6p)=1\\v^2=9\bmod16}}
 f(A_j-v^2)=1,\qquad A_j=p^{2j}(p+25).}
\]
The row with \(v^2=1\bmod16\) has answer zero. At \(p=31\)
the center is \(56\cdot31^{2j}\). The first row has
\(N=-1\bmod16\) since \(A_j=8\bmod16\). This refines the
[primitive scaling idea](quadratic_line_radius_strip_odd_sieve.md)
by one dyadic bit on the seven-modulo-24 marker.

### First cancel before evaluating the labels

For \(r=1,9\), let \(Q_r(A_j)\) be the corresponding full
answer, allowing \(p\mid v\). The
[Euler identity](quadratic_line_radius_strip_singular_riesel_window.md)
and Jacobi give over the binary field
\[
 q^7E(q^{24})^7
 =\left(\sum_{\substack{x>0\\(x,6)=1}}q^{x^2}\right)
  \left(\sum_{\substack{y>0\\y\ {\rm odd}}}q^{6y^2}\right).
\]
Thus count \(v^2+x^2+6y^2=A_j\). Since \(6y^2=6\bmod16\),
the two unit squares occupy the same class modulo 16.
Exchanging \(v,x\) cancels all pairs except the diagonal.
With \(b=A_j/8=1\bmod3\), the answer is the parity of
\[
 D_r(b)=\#\{u,y>0\ {\rm odd}:u^2+3y^2=4b,\ u^2=r\bmod16\}.
\]
Here \(3\nmid u\) follows from the equation. The cancellation
uses the actual generating function, before reading any
individual \(f\).

Give \(y\) the unique sign with \(u+y=0\bmod4\).
The transformation
\[
        (u',y')=((u+3y)/2,(u-y)/2)
\]
preserves the norm, oddness and divisibility of the sum
by four. It squares to the identity. Taking absolute values
therefore gives an involution, since changing both signs
commutes with the map. A fixed point requires \(u=3y\) or
\(u=-y\) before absolute values. The first contradicts
\(3\nmid u\), and the second occurs only at
\(u=|y|=\sqrt b\). Before taking absolute values,
\[
      uu'=u^2+u'^2-3b=2-3b\bmod8 .
\]
For \(b=1,3\bmod8\) the square class modulo 16 is preserved.
The parity in each class comes only from that fixed point.
Multiplication of \(b\) by \(p^2\) preserves the fixed point
count and class since \(p^2=1\bmod16\).

For \(b=5,7\bmod8\) the classes are exchanged. Both counts
are half of \(c(b)=\sum_{d\mid b}\chi_{-3}(d)\). Indeed
this is the number of Eisenstein ideals of norm \(b\).
Among six unit multiples of a generator, exactly four
have odd half-coordinates \((u+y\sqrt{-3})/2\), by reduction
in the four-element field modulo two. The four choices of
coordinate signs per positive pair give \(D_1+D_9=c(b)\).
This also counts ideals with imprimitive generators.
Put \(b_0=(p+25)/8<p\). As \(p=1\bmod3\),
\(c(b_0p^{2j})=(2j+1)c(b_0)\). In this case \(c(b_0)\)
is even by the exchange, so the two half-count parities
are unchanged. In all cases \(Q_r(A_j)=Q_r(A_{j-1})\).

### One square correction survives

For \(v=pw\) the smaller argument is \(M=A_{j-1}-w^2\).
On this nonsquare class the divisor formula gives
\[
     f(p^2 M)=f(M)\oplus[M=pz^2\text{ for some }z>0].
\]
Indeed the divisor count at \(p\) increases by two, leaving
an odd change after halving just when every other exponent
is even. At a correction,
\[
        w^2+pz^2=p^{2(j-1)}(p+25).
\]
While the right side is a multiple of \(p^2\), first \(w\)
and then \(z\) must be multiples of \(p\). The remaining
equation has unique positive solution \((5,1)\) since
\(p+25<2p\). Thus the correction occurs at \(v=5p^j\),
in class nine. Adding the removed slice to the full
answer cancels the two \(Q_r\)'s and proves the claim.

## Wheel and size at the production scale

Take the [same wheel and step](quadratic_line_radius_strip_singular_cube_grid.md)
\[
 X=2^{332192807},\quad D=2^{117510945},\quad Y=2^{25},\quad
 P=\prod_{5\le q\le Y,\ q\ {\rm prime}}q,\quad m=3DP .
\]
Set \(T=2^{110730936}\), so \(T^3=2X\). Choose
\(T<p<9T/8,\ p=31\bmod48\), requiring for every \(q\mid P\)
that \(p+25\) is nonsquare and \(p^2(p+25)-1\) a nonzero
square modulo \(q\). At \(j=1\) this gives \(2X<A_1<3X\).
Every term passes the entire wheel because \(A_1\) is
nonsquare at each \(q\), and the two smaller primes are
already excluded by the row. The extra square condition
puts actual proof-progression labels in the same sum.

To see existence of the classes, let \(t=z+25\),
\(g=z^2t-1\), and let \(\chi\) denote the quadratic
character modulo \(q\). Sum \((1-\chi(t))(1+\chi(g))/4\)
over \(z\bmod q\). The linear character sum is zero.
The Weil bound on the two remaining polynomial character
sums costs at most \(2\sqrt q+3\sqrt q\) before division
by four. The cubic is of odd degree, and \(tg\) has a
simple root at \(-25\), so neither polynomial is a square
over the algebraic closure. Removing the at most four
roots costs at most two. Zero cannot be an allowed \(z\)
because 25 is a square or zero. Thus there are at least
\((q-5\sqrt q)/4-2>0\) choices for \(q\ge43\). At
\(5,7,11,13,17,19,23,29,31,37,41\) the direct counts
are \(1,3,5,4,2,5,9,10,7,7,12\).

Use one such class at each prime, fixed before the search.
Under Dirichlet GRH the [explicit AP estimate](quadratic_line_radius_strip_grh.md)
at both endpoints modulo \(48P<2^{48574167}\) gives a
relative error below
\(32(48P)\log^2(2T)/\sqrt T<2^{-6790000}\)
against the lower main term \(T/(8\varphi(48P)\log(2T))\).
This proves existence conditionally. The construction
still needs a certified auxiliary prime.

### How much of the sum is usable

For \(N=A_1-v^2\) require \(N=-1\bmod D,\ N=1\bmod3P\).
There are four roots of \(v^2=A_1+1\bmod D\) since
\(A_1+1=1\bmod8\), two modulo three, and two modulo
each remaining prime by construction. All satisfy
\(v^2=9\bmod16\). Thus there are
\(2^{2063690}\) classes modulo \(m\), using
\(\pi(Y)=2063689\). For \(0<v<\sqrt X\), each class
contains more than \(2^{11294}\) terms after dropping
\(p\mid v\), since \(m<2^{166085108}\) and at most
one in \(p\) consecutive representatives is removed.
This gives over \(2^{2074984}\) labels of the required
size and residue. All lie below \(D^3/4\).

Even the first-slot range \(X<N\le X+mJ\),
\(J=2^{166098000}\), contains over \(2^{2065284}\) such
labels. The corresponding interval in \(v\) has length
greater than \(mJ/(2\sqrt{2X})=m\,2^{1595}\). This is
exactly the interval in \(N\) for the \(J\) possible
origins of the grid, restricted to the designated class.
No uniformity of these particular origins is asserted.

Conversely the whole primitive row has more than
\(\sqrt{A_1}/7\) positions by counting the allowed
residues modulo 24 and removing multiples of \(p\).
At most \(2^{2063690}(\sqrt{A_1}/m+1)\) positions
are in the requested class, even before any size cut.
Their fraction is below \(2^{-163447251}\), using
\(m>2^{165510945}\). The parity one applies to the
whole row. Its restriction to these positions is unknown.

### Limitation of this symmetry

For any pair of odd residues \(x,v\) with equal squares
modulo 16, \(A_j-x^2-v^2=6\bmod16\). Consequently
\((A_j-x^2-v^2)/6\) is a 2-adic unit equal to one modulo
eight and has a square root at every precision. Thus
the local swap graph connects every pair within either
class. A coordinate weight preserved on all such local
solutions must be constant on each class. Selecting
\(N=-1\bmod32\) already violates this condition. A
different symmetry or a global restriction could still
be effective.

## Replay and price

The [single replay](quadratic_line_radius_strip_singular_grid_telescope.py)
gave all eight predicted primitive answers. Their
14,627 class-nine positions included 1,992 primes and
366 composite marks. The size cut changed three answers
and the modulus-32 cut changed four. Both cuts changed
the first row at \(p=31,\ A_1=53816\), which contained
six primes and one composite mark. The tests matched
all 32,640 ordered local pairs and found 1,526 admissible
prime classes summed over the tested wheel primes.
These checks use direct divisor counts, exact small
primality, the diagonal and selected Euler products on
the same labels. No statistical extrapolation or fitted
predictor is involved. Independent external replication
is pending.

The [wheel ratio bounds](quadratic_line_radius_strip_singular_homogeneous_margin.md)
and the AP error give the auxiliary prime probability
between \(4.02122386\cdot10^{-7}\) and
\(4.02122404\cdot10^{-7}\) for a uniform term of the
chosen progression. Independent sampling with replacement
needs **1,723,722 trials** for half odds at either bound.
Even a full 365 days permits only 18.30 seconds per
auxiliary test. Model a fixed-length base-two Euler
screen with \(h=110730936\) rounds reading and writing
one dense \(h+1\) bit residue at 320 GB/s in every round.
The traffic alone costs 9,579.17 seconds per test or
over 523.58 T4-years. This is a conditional cost for
that implementation and sampling policy. CRT generation,
auxiliary proof, localization, retries, the target proof
and independent replay are additional. On the
[grid budget](quadratic_line_radius_strip_singular_cube_grid.md)
the last two already use 84.69–108.65 modeled T4-days.
The direct [half-odds comparison](quadratic_line_deep.md)
stays at 252,934–253,125 T4-years. No discovery probability
is inferred from the single odd answer.

Run with Python 3.12, python-flint 0.9.0 and NumPy 2.5.5
at nice 19 with one thread. The M4 replay took .12 user
and .02 system seconds, .16 wall seconds and 33,390,592
bytes peak RSS. A decisive next test would replace the
large auxiliary prime by a known small prime power while
preserving the wheel, then evaluate a genuine dyadic
child parity with the proof progression imposed.
