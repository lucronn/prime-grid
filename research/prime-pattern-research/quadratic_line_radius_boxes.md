# Exact product boxes with one extra bit

## Protocol · 2026-12-18

Use the [trailing-bit selector](quadratic_line_radius_orientation.md)
and put \(a=2k+1,\ X=2^a\). For every shell
\(2^j\le d<2^{j+1}\) of selected divisors take
**all** odd cofactors \(e<2^{2a-j}\). Replace
every individual hyperbola endpoint by this dyadic
rectangle. Test the group product on odd residues
modulo \(2X^2\), hence one extra bit over the label
size. Compare dropping the extra bit and replacing
all rectangles by one square of side \(X\).

* Check the actual ordinary divisor-count vector
  on all 65 miniature batches with \(k=4,\ldots,9\)
  and the first 1,024 odd coefficients at \(k=2,3,4\)
  within the bound. Use literal Cartesian products
  only at \(k\le4\). Check all labels by individual
  divisor arithmetic, testing both spurious wraps
  and holes in the one-square rule. Combine the
  exact outputs with the order-65,537 phase. Include
  a Mersenne period as a separate control.
* In the binary group algebra use the order of
  vanishing at one in the cyclic factor generated
  by five. Separate the sum of the two signs from
  the negative component. Predict exact orders
  \(2^{b-1}-1,2^{b-2}-1\) on the odd prefix below
  \(2^b\), and \(2^{j-3},2^{j-4}\) on the
  selected shell at \(j\ge4\) with enough precision.
  Test the prediction \(X/2-1\) for the full unsigned
  product sum. Examine all ties in the signed channel
  and the effect of taking only the requested low
  class \(N_t=1+5X\bmod 8X\). Require actual
  counterexamples for any failed degree hypothesis.
* Charge constructing the masks, both input families,
  all rectangular products, the sum before extraction,
  the final trace or coefficient and the entire
  discovery schedule. All tests use the same toy
  labels, one low-priority CPU core and no target
  powers, cloud, GPU or training.

### Additional predictions before computation

The prime-researcher predicts a cancellation after
pairing adjacent shells. The negative component should
have order \(7X/16-1\) for \(a\ge5\), and so should
the positive component. Test this at \(a=5,\ldots,10\)
by projection modulo \(2X\), and on literal full
products for \(a=5,7,9\). Check the two paired
summands and the strict minima. The requested class
should have index \(3X/4\bmod 2X\) in powers of
five. Test the corresponding filtered Hasse coefficients
against direct products. Compare keeping only the low
Hasse orders and forgetting one bit of this class.
Use the odd period \(2X^2-1\) to count how many
phase products survive even after summing the boxes.
Check the full live-phase count with literal field
roots at \(a=5\) if a degree-11 field is available.

A further prediction from the selector proof is exact
unsigned extraction. For every requested \(N_t\), test
whether all reversed pairs at \(2X^2-N_t\) cancel
inside these boxes. Check the four self-inverse
classes explicitly. Test dropping one more cyclic
bit on the miniature marker and on the weighted words.
Include \(X=128,w=11\) as a possible failure.
Check the odd period \(X^2-1\) as well, since the
product support is purely odd.

### Refinement after the guard-bit replay

Dropping the extra bit directly broke 53 of the
65 words. Test instead a symmetric core of shell
pairs \(j+l\le2a-2\) modulo \(X^2\). Use the
core for \(N<X^2/2\). For the other labels add
shell pairs \(j+l=2a-1\), except where both
factors are in the upper halves of their shells.
Check all four possible aliases in the quotient
by sign and count the role of each boundary.
Also test using **every** odd factor with its
value modulo four as the weight of the first
coordinate. Restore the row 1 for this second
method and take the high bit after accumulation.
Compare with unweighted binary and unweighted
modulo-four controls. Use the same labels and
literal products at \(k\le4\).

### Twisted Hasse mask before a final replay

After reduction by sign, write the index of the
requested unit as \(3X/4+2Xs_t\). Predict a linear
formula for \(s_t\) in the triangular index
\((t^2-1)/8\) modulo \(X/4\). Show that the
low 13 bits permute all slopes. At the unique
slope with these bits zero, test whether a long
random part of the high word gives at least
\(2^{40000000}\) distinct nonzero high Hasse
blocks at almost every seed. Validate against
direct powering and the literal twisted Hasse
functional on small groups, including a bad
low-bit choice. Check the exact finite law for
the selected slope on miniature step-two seed
intervals. Count the work of directly applying the
functional after all tag cancellations.

## A common set of rectangles

Write \(a=166096417,\ X=2^a,\ H=(X-1)^2\)
at target size. The argument works for \(a\ge5\).
Use \(N=H-Xw^2>0\) with odd \(w=Lut\) as in
the [complete radius](quadratic_line_radius.md).
For \(d>0\) let \(j(d)=\lfloor\log_2 d\rfloor\).
Let \(D\) denote the [selected odd integers](quadratic_line_radius_orientation.md).
Define one polynomial shared over **all** multipliers
and slopes,
\[
 P(z)=\sum_{j=1}^{2a-1}
      \sum_{\substack{d\in D\\2^j\le d<2^{j+1}}}
      \sum_{\substack{0<e<2^{2a-j}\\e\ {\rm odd}}} z^{de}
                 \quad\text{over }\mathbb F_2 .
\]
Every factorization of \(N\) satisfies
\(j(d)+j(e)\le2a-1\), and all products here are
below \(2X^2\). Thus the coefficient at \(N\)
in \(P\) or its reduction modulo \(z^{2X^2}-1\)
is exactly \(\tau(N)/2\bmod2\). This replaces
every hyperbola cutoff by one of \(2a-1\) rectangles.
The extra products fit above the requested range.
Using one square of side \(X\) instead loses the
trivial pair at every prime \(N>X\).

There are two odd periods for the additive approach.
At \(2X^2-1\) no wrap can affect a positive target.
At \(X^2-1\) the first positive alias is even,
and the second exceeds every product since \(N>2\).
The [single-phase experiment](quadratic_line_radius_box_phase.md)
reduces the nested summations to rational multipoint
evaluations. The next approach instead multiplies
in a group algebra on the **factors**.

### Quotient by sign

In the multiplicative group of odd residues modulo
\(2X^2\), write \([d]\) for the basis element of
\(d\). The same \(2a-1\) rectangles give the
element
\[
  \sum_{j=1}^{2a-1}
   \left(\sum_{d\in D,\ j(d)=j}[d]\right)
   \left(\sum_{e<2^{2a-j},\ e\ {\rm odd}>0}[e]\right).
\]
Identify \([d]\) and \([-d]\). The only possible
extra product at the desired address is
\(M=2X^2-N=X^2+2X-1+Xw^2\).
The underlying region \(j(d)+j(e)\le2a-1\) is
symmetric, including the zero weight at \(d=1\).
The product \(M\) is three modulo four, hence
has no diagonal pairs.

For a pair \(d<e\) there, \(e=-d^{-1}\bmod X\).
Write \(d=\epsilon+2^\lambda v\), \(\epsilon=\pm1\)
its residue modulo four, \(v\) odd and positive.
If \(2\le\lambda\le a-2\), then
\(e=-\epsilon+2^\lambda v\bmod2^{\lambda+2}\).
Thus either both or neither are selected.
The remaining possibilities below \(\sqrt2 X\)
are \(1,X/2\pm1,X\pm1\).

* At \(1\) the cofactor exceeds its bound \(X^2\).
  At \(X+1\) it would have to be below \(X\).
  At \(X/2+1\) it must be below \(2X\), but
  \(M>X^2+2X\).
* At \(X-1\) divisibility would require
  \(X-1\mid w^2+2\), forcing \(w^2=X-3\),
  impossible modulo eight.
* At \(X/2-1\) it would require
  \(X/2-1\mid 7+2w^2\). The quotient must be
  seven modulo eight but is positive and below five.

All reflected terms cancel. The requested coefficient
is exact in a cyclic group of size \(X^2/2\).
This is an equality of bits at every target, including
the imprimitive draws and the ordinary composite marks.
No density assumption enters.

### Removing the extra bit with two output ranges

A direct reduction of the same boxes modulo \(X^2\)
fails. For \(X=128,\ w=11,\ N=641\) the positive
alias \(17025\) contributes five terms, one per
unordered pair with smaller factor \(3,5,15,25,75\).
The lower mirror gives zero, as does the upper one.

Instead use the following symmetric regions modulo
\(X^2\) up to sign. They were proposed by a
prime-researcher after the first replay.

* The common region is \(j(d)+j(e)\le2a-2\).
  It includes all pairs of any \(N<X^2/2\), and
  all products are below \(X^2\).
* For \(N>X^2/2\), add the top shell pairs
  \(j(d)+j(e)=2a-1\), omitting products in which
  **both** entries lie in the upper half of their
  shell. Every omitted product is at least
  \(9X^2/8\), whereas the admitted products are
  below \(3X^2/2\).

This needs at most two extra rectangles per shell,
by partitioning the first coordinate at its midpoint.
The positive alias \(X^2+N\) misses both rules.
The upper mirror still cancels by symmetry and the
previous proof. For \(M'=X^2-N=X(w^2+2)-1\)
the same negative-inverse calculation applies away
from the self-inverse classes. At \(d=1\) the cofactor
has odd part of \(M'+1\) equal to \(w^2+2=3\bmod4\),
so is unselected. At \(d=X-1\) one would need
\(X-1\mid w^2+1\), impossible by size and parity.
At \(d=X/2-1\) the integer \(2w^2+3\) would have
quotient three modulo eight and below five, giving
\(w^2=3X/4-3\), impossible modulo eight. At
\(d=X/2+1\) the positive quotient of \(2w^2+5\)
would be seven modulo eight and below five.
Thus both ranges give exact binary outputs in
cyclic groups of size \(X^2/4\).

A second implementation can avoid \(D\) altogether.
Restore the shell of 1, take every odd factor and
weight the first by \(d\bmod4\). Accumulate in
the unsigned group algebra over \(\mathbb Z/4\).
For \(de=N\) the pair contributes \(d+e=2\bmod4\).
For either mirror \(de=3\bmod4\), so the sum
is zero modulo four. Read the high bit of the
even result. This works for both symmetric regions
and the original boxes. A binary unweighted
product cancels every distinct pair.

## How much of the cyclic calculation vanishes?

Use the original boxes modulo \(2X^2\). Every odd
unit has a unique form \(\pm5^i\) with
\(0\le i<X^2/2\), since
\(v_2(5^{2^r}-1)=r+2\) by repeated squaring.
The plus sign is exactly residue one modulo four.
Put \(Z=[5],\ T=1+Z,\ E=1+[-1]\).
In characteristic two the algebra is
\[
       \mathbb F_2[T,E]/(T^{X^2/2},E^2).
\]
An element has form \(p+Eq\), with \(p\) the
sum over signs and \(q\) the negative component
in the original basis. Write \(\nu\) for order
in \(T\), infinite at zero. Reduction modulo
\(T^{2^{r-2}}\) projects the cyclic coordinate
to the one for odd residues modulo \(2^r\),
since \(T^{2^{r-2}}=1+Z^{2^{r-2}}\).

Denote the two channels of the odd prefix
\(0<e<2^b\) by \(p_b,q_b\), and those of the
selected shell \(j\) by \(A_j,B_j\). At the
indices below, all displayed orders fit the
full cyclic precision.

**Cofactor prefixes.** For \(b\ge2\),
\[
        \nu(p_b)=2^{b-1}-1,\qquad
        \nu(q_b)=2^{b-2}-1 .
\]
The prefix represents each sign class exactly
once modulo \(2^{b+1}\). The negative part
represents each exactly once modulo \(2^b\).
An entire cycle of length \(2^r\) has polynomial
\(T^{2^r-1}\). Also \(p_1=1,\ q_1=0\).

**Selected shells.** For \(j\ge4,\ h=2^{j-3}\),
\[
 \begin{aligned}
 A_j&=T^h+T^{2h-1}\pmod{T^{2h}},\\
 B_{j+1}&=T^h\pmod{T^{2h}},\qquad
 \nu(B_j)=2^{j-4}.
 \end{aligned}
\]
At each \(\lambda=2,\ldots,j-2\) the numbers in
the shell are \(2^\lambda(4v+1)\pm1\).
After projection up to sign modulo \(2^j\)
they cover once each normalized unit whose
difference from one has valuation \(\lambda\).
The two top endpoints \(2^j+1,2^{j+1}-1\)
cancel. The full cycle is missing just one and
the midpoint \(1+2^{j-1}\), giving the first
formula. In the negative part of shell \(j+1\),
every \(\lambda\le j-2\) cancels in equal pairs
modulo \(2^j\). The remaining entries are
\(5\cdot2^{j-1}-1\) and \(2^{j+2}-1\).
Their images up to sign are the midpoint and one,
giving the second formula, valid also for \(j=3\).
In particular \(\nu(A_j+B_{j+1})=2^{j-2}-1\).

**Cancellation between adjacent shells.** For
\(b\ge3,\ f=2^{b-2}\) we also have
\[
                \nu(q_b+p_{b-1})=3f/2-1.
\]
The negative entries below \(2^{b-1}\) cancel.
Pair each positive-sign entry \(e<2^{b-1}\)
with \(2^b-e\) of negative sign. In the cyclic
coordinate modulo \(2^{b+1}\) their exponents
differ by \(f\). Thus modulo \(T^{2f}\) take
\(T^f\) times the positive-sign subprefix,
whose order is \(f/2-1\). At \(b=2\) the order
of \(q_2+p_1\) is one.

The unsigned product sum is \(\sum_j A_jp_{2a-j}\).
At \(j\ge4\) its summand order is
\(2^{j-3}+2^{2a-j-1}-1\), with unique minimum
**\(X/2-1\)** at \(j=a+1\).
For the negative component regroup adjacent
terms, putting \(b=2a-j\),
\[
 B_1p_{2a-1}
 +\sum_{j=1}^{2a-2}
   \left((B_{j+1}+A_j)p_{b-1}
                     +A_j(q_b+p_{b-1})\right).
\]
For \(j\ge4,\ b\ge3\) the two orders are
\[
      2^{j-2}+2^{b-2}-2,\qquad
      2^{j-3}+3\cdot2^{b-3}-1 .
\]
The first has minimum \(X/2-2\) at \(j=a\).
The second has unique minimum **\(7X/16-1\)**
at \(j=a+1\), strictly smaller for \(a\ge5\).
The terms with \(j\le3\) have larger order
already from the long prefix or prefix difference.
At \(b=2\) the orders are \(2^{j-2}-1\) and
\(2^{j-3}+1\), also larger. These facts prove
the negative order, and the positive component
has the same order by adding back the unsigned sum.

## The coefficient mask in the cyclic algebra

Define \(c,b\) by
\[
 5^{3X/4}=1+cX\bmod2X^2,\qquad
 5^{2X}=1+8bX\bmod2X^2 .
\]
Here \(c=5\bmod8\) and \(b\) is odd.
Indeed \((5^{X/4}-1)/X=7\bmod8\) at \(X=16\),
and doubling \(X\) preserves this residue by
squaring. Cubing gives the first identity modulo
\(8X\), and the second valuation follows from the
order formula.

For \(m=(Lu)^2,\ w=Lut\), the target group
address is
\[
     i_t=3X/4+2Xs_t,\qquad
     s_t=b^{-1}\left(\frac{X-2-m-c}{8}
                      -m\frac{t^2-1}{8}\right)
                        \bmod X/4 .
\]
Raising five to this exponent gives \(N_t\)
modulo \(2X^2\) since squares of \(8X\) and
the cross terms vanish. The low class in the
cyclic index has just two one bits. Computing
the constants is part of setup.

For the unsigned product \(\sum_l p_l T^l\),
the coefficient at \(Z^{i_t}\) is the sum of
\(p_l\) over binary supersets of \(i_t\), by
Lucas and \(T=1+Z\). For \(l=2Xv+r\) the exact
32-bit weight is
\[
 [\,r\supseteq3X/4\,]
       \bigoplus_{t:\ s_t\subseteq v}\alpha^{t^2},
             \qquad 0\le r<2X,\quad 0\le v<X/4 .
\]
The proven zero prefix lies entirely below the
first possible nonzero mask index. Each nonzero
high block weights exactly \(X/2\) cells.

### Many high blocks survive all tag cancellations

Use the [full interval](quadratic_line_radius.md)
with \(I=82292722\) random seed bits. The low
13 bits of \(s_t\) permute all 8,192 possibilities.
In fact \(t=2j+1\) gives the triangular numbers
\(j(j+1)/2\), which permute modulo any power of
two on a complete initial interval. For different
\(j,k\in[0,2^r)\), exactly one of \(j-k,j+k+1\)
is even and neither is zero modulo \(2^{r+1}\).
The affine multiplier in the address formula is odd.

Choose the unique \(t_*\) with those bits zero.
The odd multiplier \(u\) is uniform over odd residues
modulo \(2^{I+1}\). Its square is uniform on
residues one modulo eight taken modulo \(2^{I+2}\).
Indeed the four square roots there come in two
pairs separated by \(2^{I+1}\). For a fixed odd
\(Lt\), the same law holds for \((Lut)^2\).
Consequently \(s_t\) is uniform modulo \(2^{I-1}\).
The event \(t_*=t\) is exactly that its low
13 bits vanish. Even after this selection the
next \(l=I-14=82292708\) bits are uniform.

By Hoeffding the probability of fewer than
40,000,000 zero bits there is at most
\[
 \exp(-(l-80000000)^2/(2l))<2^{-46000}.
\]
Take \(v=s_{t_*}\) and freely set any subset of
those zero bits. The low 13 bits stay zero, so
only \(t_*\) contributes. With the stated exception
there are at least \(2^{40000000}\) nonzero
blocks and **\(2^{206096416}\) nonzero weights**
in the actual scalar functional. This uses the
weights after combining the tags. It requires
neither a prime mean nor independent slopes.
An implicit subset sum could avoid enumeration.
Many corresponding coefficients could be zero.

## Work and replay

The first construction takes \(332192833\)
rectangles and \((2a+1)X^2/8\) raw product
visits. In the cyclic group modulo sign one
dense binary array takes \(X^2/16\) bytes, or
\(X^2/32\) bytes for each of the two shortened
output ranges. At 320 decimal GB/s a single
pass over even the latter array would take more
than \(2^{332192765}\) years. Streaming one bit
at every nonzero mask location in the first
construction still takes over \(2^{206096349}\)
years outside the exceptional set. The [phase
evaluation](quadratic_line_radius_box_phase.md)
improves a separate algorithm for one phase,
with exponential work to visit all live orbits.

Use [quadratic_line_radius_boxes.py](quadratic_line_radius_boxes.py)
with the [single-thread command](quadratic_line_supply.md).
The 65 miniature batches had 1,528 labels. The
direct wrap modulo \(X^2\) corrupted 536 labels,
310 above the midpoint and 226 below, and 53
words. The unguarded unsigned wrap had the same
error counts. The single square lost 421 coefficient
parities and changed 53 words. Both shorter methods
recovered every label, including the extra 641
control. The unweighted modulo-four calculation
broke 820 bits, while the binary unweighted sum
lost all 293 ordinary marks. Direct smaller tables
checked 42 positions including the extra heights.

All 45 prefix and 39 shell orders, 78 adjacent
regroupings and three full product order checks
passed. Among 168 low-class cells, forgetting one
address bit broke 76 and keeping only the low half
of transformed blocks broke 52. The complete twisted
Hasse mask passed on 18 small words with 343 nonzero
blocks. Reversing subset inclusion broke 13 words.
The selected-slope uniform law held in all 97
miniature distributions covering 14,288 seeds.
Always taking the first slope was wrong 10,872 times.
The degree-11 field check found 2,046 live polynomial
values among 2,047 phases, with all three literal
weighted traces correct.

The three timed M4 passes used .69, 1.44 and
1.51 CPU seconds. The last used 1.54 wall seconds
and 68,829,184 bytes peak RSS. The [one-year
budget](quadratic_line_radius.md) leaves at most
17,950–20,120 seconds per 8,192-slope batch
after the 75-day reserve, 1 ms per position,
deterministic proof and independent replay.
The .50539735 floor also requires the stated
prime mean. Both explicit representations still
exceed the acquisition budget.
