# Can base rotations evaluate the cube-root test cheaply?

## Protocol · December 21, 2026

Use the exact inputs \(N=B^L+1,\ J=2L,\ R=3J\)
of the [folded unit count](gfn_third_fold.md). Instead
of asking about each integer separately, merge all
multiples by powers of B modulo N. One gcd suffices
to test whether a whole orbit consists of units. Count
how many orbits have nonzero parity weight after every
possible cancellation within each orbit.

* Predict an exact signed count for evaluation at a
  cube root using three residue states. Check it against
  literal orbits on all multiples of four through 128
  coprime to three at L=2, then B=256,512 and L=8
  at B=2,4. The supplementary sizes check transfer,
  without fitting any parameters. Include repeated
  factors, all orbits and the unit subset separately.
* For **any** binary linear combination of the R entries,
  turn the problem into an interval coloring via the
  inverse of R. Predict that at the physical grid every
  choice returning one on the prime vector has at least
  24.3% of all orbits contributing, even after removing
  nonunits. Predict further that every choice with two
  or more active pairs after normalization uses more
  orbits than the direct prefix has positions. Check the
  finite inequalities, including cases where the bounds
  are weak, on all effective weights at L=2. At L=8
  check the single pairs, all pairs of pairs, a contiguous
  block of each size and the cube-root calculation.
* Require the pullback to agree for every orbit with
  direct modular multiplication, and require all unit
  totals to agree with independent trial primality.
  No credit toward an end-to-end saving for a reduction
  leaving exponentially many explicit terms.

## All rotations of a word

Write \(1\le x<N\) as one plus a word of L base-B digits,
including leading zeros. For \(x-1=dB^{L-1}+a\),
the least positive residue of Bx modulo N is
\[
                 1+Ba+(B-1-d).
\]
Thus the leading digit moves to the end and flips to
its complement. After L steps x becomes \(N-x\). Since
J is a power of two and N odd, every orbit has exactly
J members, even on nonunits. Each orbit consists entirely
of units or entirely of nonunits.

### Exact count at a cube root

Let \(\zeta\) be a primitive cube root in characteristic
two. The pair \(x,N-x\) contributes \(\zeta\) to the
unit polynomial at \(\zeta\) if \(x\ne1\bmod3\) and
zero otherwise, provided both are units. We first count
the nonzero orbit weights over **all** words. Put
\(\epsilon=1\) for \(B=1\bmod3\), and \(-1\) otherwise.
Define
\[
 H_0=2,\quad H_1=(\epsilon-B)/3,\qquad
 H_j=H_1 H_{j-1}+\epsilon B H_{j-2}.
\]
Then the number of orbits with nonzero weight is exactly
\[
                   \frac{B^L-H_L+1}{2J}.
\]

To prove it, let \(x_i\) denote the i-th rotation. Work
modulo three with
\[
 T_i=2(x_i-1)-(B^L-1),\qquad z_i=\epsilon^i T_i .
\]
If d leaves the word at step i, set \(w_i=2d+1-B\).
Then \(T_{i+1}=BT_i-Nw_i\) as integers, giving
\(z_{i+1}=z_i+\epsilon^{i+1}w_i\bmod3\). The increments
use distinct digits for the first L steps. The endpoint
satisfies \(z_L=-z_0\). Conversely every increment list
determines a unique starting residue under this condition
because two is invertible modulo three. The nonzero pair
indicator is \([z_i\ne0]\).

Count the digit choices for each transition. The matrix
is \(A=\epsilon I+(B-\epsilon)\mathbf1\mathbf1^t/3\),
since the centered digits have equal counts at ±1.
Use \(D=\operatorname{diag}(1,-1,-1)\) and let S swap
the last two states. The signed word count with weight
minus one for each nonzero pair is
\(\operatorname{tr}((DA)^L S)\). On the symmetric plane
of S, DA has trace \(H_1\) and determinant
\(-\epsilon B\). On the antisymmetric line DA acts by
\(-\epsilon\), so this line contributes −1 because L
is even. The signed count is therefore \(H_L-1\),
proving the formula. At \(B\ge16\) both roots of the
recurrence have absolute value less than \(B/2\) by
\(|\lambda|^2\le(B+1)|\lambda|/3+B\). The contributing
fraction differs from one half by at most
\(2^{-L}+1/(2B^L)\).

This computable trace concerns **unrestricted** words.
It does not give the trace on units. Counting a tiny
exceptional fraction inaccurately can change the parity.

## Uniform bound over every binary folded weight

For \(C_N=\sum_{1\le x<N,\ (x,N)=1} X^x\) let
\(w(c)\) be an arbitrary binary weight on the residues
modulo \(R=3J\). The output is the weighted sum of
coefficients of \(C_N\bmod(X^R-1)\) over the binary
field. This includes extraction of the cube-root bit
and the single [prefix bit](gfn_third_prefix.md).

Multiplication by R permutes the words and preserves
units, commuting with multiplication by B. Write
\(x=Ru\bmod N,\ 1\le u<N\). If \(k=\lfloor Ru/N\rfloor\),
then \(x=-kN\bmod R\). Pairing u with \(N-u\) replaces
the weight by the symmetric coloring
\[
           h(k)=w(-kN)+w((k+1)N)\pmod2,\qquad
           h(k)=h(R-1-k).
\]
The orbit weight is the XOR of the L colors at the
first L rotations of u. Complementing every color leaves
it unchanged because L is even. Use whichever coloring
has fewer ones and let s be the number of mirror pairs
colored one. Thus \(0\le s\le R/4\). If \(s=0\), the
weight vanishes on every orbit, including at a prime.

For \(s>0\), let P be the fraction of all orbits with
nonzero weight. Choose any integer \(1\le t\le L\).
Then
\[
 P\ \ge\ \frac{1-(1-4s/R)^t}{2}
       -\frac{4st}{B}-[t<L]\frac{4s}{B-1}.
\]
For \(t=L\) the absolute error from the first term is
at most \(4sL/B\).

**Proof.** Sample a uniform digit word. Every orbit has
the same size so its weight has probability P of being
one. For the first t rotations replace \(u_i/N\) by
an independent uniform point inside its leading digit
interval. Each replacement uses its own digit and fresh
randomness. The new points are independent uniform on
the unit interval. Their colors have probability
\(2s/R\) of being one. The old and new points lie in
the same leading digit interval, since for a word
with value \(y=u_i-1\),
\[
               y/B^L < u_i/N < (y+1)/B^L.
\]
At most \(4s\) color boundaries can separate them, so
the probability of any of these t changes is at most
\(4st/B\).

For rotations \(i=t,\ldots,L-1\), approximate the color
using the midpoint of the interval determined by the
first \(L-i\) digits. These digits have yet to reach the
front at step t, and none is among the first t digits
used above. The XOR of these approximations is independent
of the t new colors. The probability of any change in
this second group is at most
\(4s\sum_{r=1}^{L-t}B^{-r}\le4s/(B-1)\).
The XOR of the t independent colors has probability
\((1-(1-4s/R)^t)/2\) of being one, at most one half.
An independent extra bit can only increase this probability.
The two error bounds prove the claim.

### Physical prices in numbers of orbits

On the [shift-four grid](gfn_shift_four.md),
\(B\ge833546486976,\ B<2^{40},\ L=2^{23}\).
After the completed 40-bit screen, the nonunit fraction
of all words, equivalently of all orbits, is at most
\[
   \sum_{q\mid N,\ q\text{ prime}}1/q
          < (40L+1)/(40\cdot2^{40}) < 0.00000763 .
\]
Each q removes \(\lfloor(N-1)/q\rfloor\) words, and
the number of distinct such q is bounded by the bit
length divided by 40. Subtract this fraction even when
all those nonunits would have contributed.

* For \(s=1\), use \(t=L\). Between **24.3243% and
  24.3332%** of all orbits are contributing unit orbits.
  The ordinary prefix weight is one example.
* For \(s\ge2\), use \(t=\lceil2L/s\rceil\). Since
  \(R=6L,\ s\le3L/2\), the error is at most
  \(20L/(B-1)\) and the main term at least
  \((1-e^{-4/3})/2\). More than **36.7992%** of all
  orbits are contributing unit orbits, exceeding the
  number of direct prefix positions, \(\lfloor N/R\rfloor\),
  as a fraction of the \(B^L/J\) orbits.
* The direct cube-root weight has at least **49.9992%**
  contributing unit orbits by the trace calculation.

Thus even the best binary linear readout retaining the
prime bit needs over 72.97% as many contributing unit
orbits as the direct prefix has terms. This rules out
an efficient enumeration by cancellation within B-orbits.
The bound concerns support, without assigning a mandatory
gcd cost to a nonzero orbit. An algorithm aggregating
many unit orbits at once is outside its scope.

## Checks and costs

The [replay](gfn_third_orbit.py) passed on 26 inputs,
ten prime by trial division. It checked 521,072 words,
117,932 orbits including 95,608 unit orbits, and 1,440
weight cases. The signed recurrence predicted 52,654
nonzero cube-root orbit weights before unit filtering.
The integer pullback of each full residue vector agreed
with the direct modular orbit for every word orbit.
All finite inequalities and the prime-vector check passed.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --python 3.12 python -B -u gfn_third_orbit.py
~~~

One low-priority M4 thread used .20 CPU / .21 wall
seconds, peak RSS 17,891,328 bytes. No GPU, cloud,
physical primality test, fit or candidate rejection.
Keep the [conditional 50% projection](gfn_progression.md)
of 112,281.722 T4-years with the same trial cap, screening,
proof, independent verification and incident assumptions.
This route adds 0% saving, 1.0000× speed. A different
approach would need an aggregate identity for the unit
restriction, beyond rotation symmetry and the unrestricted
three-state count.
