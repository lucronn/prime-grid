# One positive pair per coordinate on the Proth line

## Protocol · 2026-12-18

Use the [new Proth parameters](quadratic_line_proth_fold.md).
Before folding the positive theta product, test whether the
extra three bits of the high word fix the root orientation,
and whether the wheel can remove the last reflection.

* Predict at most one possible positive \(x\) per \(y\) in the
  coefficient range. In reverse, enumerate \(x=\pm21\bmod96\),
  find a single odd root \(s\) below \(X/4\), and compare the
  two possible values \(s,X/2-s\) for \(y\). Test that the
  wheel at seven permits at most one, even before imposing the
  exact high word. Include a failure without seven, a failed
  choice of one fixed sign, and an example requiring the lifted
  congruence modulo \(8X\) instead of \(X\).
* Count allowable \(x\bmod p^2\) for each wheel prime and
  compare with a complete search at every split prime through
  127, with all unit residues \(A\bmod p\). Verify CRT counts
  on a tiny product and count the target primes by quotient
  sieve. Bound the number of dyadic roots still needed by an
  explicit pass over these admissible \(x\).
* At \(k=3,6,9\) keep \(k=0\bmod3\) and compare both
  \(L=1,7\) on every positive-index slope, including index
  zero, with the correct first term. Compare the resulting
  list of pairs to the previous four-root method and positive
  norm enumeration. For \(k=3,6\) check every dyadic row and
  its reflected partner against the earlier four-root list,
  with and without the auxiliary conditions. At \(k=9\)
  check the reverse list by the four-root identity at each
  returned \(y\). Test both choices of a fixed orientation.
  Include all four classes of \(x\bmod7\) up to sign in the
  wheel obstruction.

Use one low-priority CPU thread, tiny arithmetic controls,
no GPU, cloud, new predictor labels or target powers. Charge
the wheel construction, roots, query recovery, proof and
replay. An implicit acquisition method is needed for any
discovery discount.

## A single-valued graph before folding

Put \(X=2^{2k+1},\ A=X-1,\ k=83048208\) and let \(L\)
be the product of the primes \(p=1,7\bmod8\) through
\(2^{20}\). Take \(t=t_0+18i\) and
\[
 N_i=A^2-XL^2t^2=1+X h_i,\qquad h_i=X-2-L^2t^2 .
\]
Every \(h_i=5\bmod8\), since \(Lt\) is odd. Every
\(N_i=2\bmod9\) by the choice of \(t_0\). Thus any desired
positive odd pair satisfies
\[
 x^2+8y^2=1+5X\bmod 8X,\quad
 x=0\bmod3,\quad y=\pm4\bmod9,\quad
 x^2+8y^2=A^2\bmod L^2,\quad x^2+8y^2<A^2.
\]
The modulo-nine conditions follow by listing the squares
\(0,1,4,7\), since the norm is \(x^2-y^2\bmod9\).
The first condition alone leaves at most one \(0<x<X\)
for fixed \(y\). If two odd squares agree modulo \(8X\),
one of the sum and difference has valuation one, so the
other is divisible by \(4X\). Only equality fits the range.

Reversing the search gives the stronger reduction. Since
\(8y^2=8\bmod64\), the first condition gives
\(x^2=57\bmod64\), or \(x=\pm11\bmod32\). With \(3\mid x\)
this becomes **\(x=\pm21\bmod96\)**. For such \(x\) define
\[
         T_x=(1+5X-x^2)/8,\qquad T_x=1\bmod8.
\]
There is a unique odd \(0<s<X/4\) with \(s^2=T_x\bmod X\).
To construct it solve
\[
        h+2h^2=(T_x-1)/8\bmod X/8 .
\]
There is a unique solution since the derivative is odd
and the equation is linear modulo two. With \(0\le h<X/8\)
take \(u=1+4h\) and \(s=\min(u,X/2-u)\).
The two classes of roots modulo \(X/2\) are \(s,-s\),
again by factoring the difference of squares. All positive
points have \(y<X/\sqrt8<X/2\), leaving just
\[
                   y=s\quad\text{or}\quad y=X/2-s .
\]

**Seven resolves this reflection.** Since \(3\mid k\),
\(X=2\bmod7\) and \(A=1\bmod7\). The two possible values
of \(y\) sum to \(1\bmod7\). If both pass the wheel
condition at seven, their squares agree there, so they
must coincide modulo seven. This forces \(y=4\bmod7\)
and \(x^2=1-8\cdot16=-1\bmod7\), impossible. Given \(s\)
one can choose the unique admissible side or discard both
using only the residues modulo seven before doing a full
norm calculation. This decision works across **all** labels.
It uses no assumption about primality, square content or
the distribution of the slopes.

Consequently the retained pairs form a partial matching
of the positive coordinates. Define \(Y(x)\) by the
single-root construction and the seven test, leaving it
undefined on a miss. With all the displayed filters imposed,
the smaller common series is
\[
 B(z)=\sum_{x:\,Y(x)\ {\rm retained}}
             z^{(x^2+8Y(x)^2-1)/X}\quad\text{over }\mathbb F_2 .
\]
Its exponents are nonnegative and below \(A\) by the
norm cutoff. For each target the coefficient at \(h_i\)
equals the original positive odd bit in either the ordinary
polynomial or the quotient by \(z^A-1\). The requested group
bit is the XOR of the coefficients at the sampled \(h_i\),
with repeats. Distinct \(x\) can still land on the same
exponent. The matching removes every repeated coordinate
before summation, while those coefficient cancellations
remain possible.

## A wheel before taking any dyadic roots

For each \(p\mid L\), require that \(A^2-x^2\) be eight
times a square modulo \(p^2\), including zero. The
[wheel census](quadratic_line_window.md) gives \(p\nmid A\).
Since 8 is a square unit here, the exact allowed count is
\[
 b_p=p\frac{p-2-\left(\frac{-1}{p}\right)}2+2 .
\]
Indeed \(\sum_x(\frac{x^2-A^2}{p})=-1\) over a complete
field, by counting \((x-y)(x+y)=A^2\). This gives the
displayed quotient for the nonzero square values, and every
lift of those \(x\) works. Of the \(p\) lifts at each root
\(\pm A\), only the zero lift of \(A^2-x^2\) modulo \(p^2\)
works. These independent tests allow enumerating exactly
\(2\prod b_p\) classes modulo \(P=96L^2\) by CRT. The
test at seven alone accepts 23 classes modulo 49.

The [quotient count](quadratic_line_cartier.py) gives
\(s_0=41003\) wheel primes. The modulus \(P<2^{40s_0+7}\)
is smaller than \(X/4\) by more than 164 million bits.
With \(\rho=\prod b_p/p^2\), the number of canonical root
calls in a pass over the admitted \(1\le x<A\) differs
from \((X-2)\rho/48\) by at most \(P\rho/48\). Also
\[
  2^{-s_0-54}<2^{-s_0}
  \prod_{m=7}^{2^{20}}(1-3/m)
      \le \rho < 2^{-s_0}.
\]
The product telescopes to
\(4\cdot5\cdot6/[(2^{20}-2)(2^{20}-1)2^{20}]\).
Thus the wheel alone cuts root calls by a factor over
\(2^{41002}\) relative to the two progressions modulo 96.
The resulting pass still takes between \(2^{166055353}\)
and \(2^{166055410}\) roots. The counts include candidates
that later fail at seven, the sign of \(y\bmod9\), the
remaining wheel, the norm cutoff or the requested high words.

## Tiny control and price

Run [the program](quadratic_line_proth_orbits.py) in the
[single-thread environment](quadratic_line_supply.md).
The wheel test passed 904 unit counts and three joint
periods. All 28 residue checks at seven excluded the
double reflection. Of 33,280 entries in the original
four-root boxes, 29,120 missed the three extra high bits.
The reverse calculation began with 22,194 possible \(x\),
took 16,311 canonical roots and returned 2,829 oriented
pairs. Without seven there were 266 double rows. With
seven there were none.

For all 53 positive labels the reconstructed sets matched
the 33 pairs found by independent positive-coordinate
enumeration. A constant choice of the lower or upper
partner changed six or five label parities respectively.
The M4 run took .42 CPU seconds, .44 wall seconds and
62,865,408 bytes peak RSS. These are small arithmetic
controls with no training, GPU, cloud or target powers.

At 320 decimal GB/s, even one streamed bit per admissible
root costs over \(2^{166055286}\) years, granting free CRT
generation, root arithmetic, projection and group lookup.
The [Proth price](quadratic_line_proth_fold.md) charges
two 25.722–38.582 T4-day proof paths, 75 reserve days and
1 ms per slot at \(2^{23}\) slots. This leaves 9.249–10.368
days per answer for setup, acquisition and recovery. The
reduction gives no priced discovery improvement. The next
question is whether one can combine the CRT classes in the
single-root series without visiting each \(x\).
