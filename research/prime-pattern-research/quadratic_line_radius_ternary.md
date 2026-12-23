# One ternary trace for the twisted divisor answer

## Protocol · 2026-12-18

Take the first \(Q=3^b>X^2\) at
\(X=2^a,\ a=166096417\), and \(h=Q/3\).
Use the [exact product boxes](quadratic_line_radius_boxes.md)
with the [trailing-bit selector](quadratic_line_radius_orientation.md).
The [previous phase sweep](quadratic_line_radius_box_phase.md)
had exponentially many orbits. Test whether **one**
orbit can give the 32-bit answer including every slope
and every endpoint. Count the degree, support and
cost of computing its value before the trace.

* Compare the all-conductor sum, the trivial phase
  and each primitive contribution. Remove nonunits
  at three on both sides. Compare direct congruence,
  binary trace and the trace over the decoder field,
  which already contains the cube roots of unity.
  Require a counterexample before using one decoder
  orbit in place of both binary conjugate pieces.
* Impose \(e=d\bmod4\) before applying the additive
  trace. Try the shift \(-h\) under the binary
  absolute trace. Reverse the shift and omit the
  projection onto the binary field as controls.
  Next trim the top shell pairs only when both
  factors reach \(23/16\) times their shell bases.
  Predict that one unshifted decoder-field trace
  suffices for the trimmed boxes at the target.
  Check the exact terminal interval in this claim.
  Test also the untrimmed mod-eight alternative
  and shifts of either sign at all allowed heights.
* Check the entire 65-batch miniature set at
  \(k=4,\ldots,9,\ L=1,7,\ u=1,3,5,7,9,11\)
  with positive odd slopes in range, by divisor
  arithmetic at the possible aliases. Test
  \(a=5,7,9\) by constructing the actual projected
  product tables. Check the coefficient, every
  conductor and the tagged word. Include literal
  cubic field arithmetic at bounded depths with
  an independent direct trace and every phase at
  small levels. Test the primitive order and the
  fold to the base, including zero phases in a
  binary coordinate of the mask. Treat failed
  toy assumptions as evidence and specify any
  smaller-height adjustment.
* Vary the power-of-two coordinate filter and the
  trace degree. Count both sides of the trade
  including setup, grouping across all 1,024 draws,
  discarded terms, finite tails, coefficient output,
  proof and independent replay. No target arithmetic
  beyond bounds on the exponents. One low-priority
  CPU thread and tiny exact controls, no new
  prediction sets or accelerator.

### Refinement before the replay

Also impose the known split residues \(d,e=\pm1\bmod8\)
as well as equal residues modulo four, and use the
trimmed rectangles at the target. Predict full degree
\(h\) over the decoder field even **after** combining
the actual divisor polynomial and every phase tag.
Try to exhibit exponentially many nonzero power-basis
coordinates from balanced pairs of primes
\(p=9\bmod128,\ q=25\bmod128\), excluding any
factors of \(ALu\), aligned with the earliest
tag. Test survival on removing the trivial pair
\(1,n\) everywhere. Check the first three cubic
traces after combining, controlling the two residue
classes of the prime product at each level. Test
the residue and support argument on miniature
admissible balanced pairs and distinguish the
top field degree from the work of an implicit
trace or a different early restriction.

To force an exact valuation of three at the third
descent while keeping the progression modulus below
10,000, add \(p=23\bmod32,\ q=15\bmod64\), also
with \(pq=25\bmod32\). Use fixed
\(X/2^{14}<p,q<X/2^{13}\). On toy powers with
\(a=25,27,29\), check all such pairs by residues
and selected divisors and confirm that the lowest
tag alone can occur there. The small controls test
the identities without an assertion about the
asymptotic density or counts of the two classes.

### Wider support test after the first replay

The first method missed two miniature words where
\(4h/X^2\) fell below \(23/16\). Use the
untrimmed modulo-eight rule as a uniform correction
and check a smaller period by raising the precision
to 16 and clipping the upper shell corners, including
any exceptional heights.

For a much longer descent replace each balanced
semiprime by a product of three distinct primes
\(p_i=9\bmod64\) and one prime \(q=65\bmod256\)
in \((Y,2Y]\), \(Y=2^{83048200}\). Check that
toggling \(q\) in the divisor sum pairs every
nonempty subset of the first three primes, and
leaves one bit even if the trivial pair is deleted.
Try to force exact 3-adic valuation \(r\) of
\(p_1p_2p_3q-N_1\) uniformly through \(r=26000000\)
using the small-modulus prime counts, a short
interval upper sieve and Kneser's addition theorem.
Count distinct products after repeated-prime and
gcd losses. Test also the independent Fourier
bound through \(r=8900000\).

Use the 3-powers of orders 1 through 729 as
miniature principal groups, including deliberately
concentrated and periodic input classes. Check
all steps of the sumset bounds and require a
counterexample when ignoring the stabilizer.
Directly test actual prime quadruples below
\(2^{18}\) using every possible nonempty subset
of the first three primes and the 16 divisors.
Check exact-valuation selection and the first
relative traces with the full mask on smaller
groups. Any false support or degree prediction
rejects the corresponding method. This tests a
property of the weighted expression after summing,
not prime enrichment of the original labels.

### Joint filter test before the second replay

A product of the first four specified primes fails
the low-word test modulo sixteen. Instead take four
distinct primes each \(9\bmod32\). For simultaneous
precision \(2^c\) and \(r\) ternary descents, try
to force the whole product to
\(1+3\cdot 2^C\bmod 2^{C+2}\), \(C=\max(c,6)\).
Test every proper divisor against its complement.
Use \(g=2^{C-3}3^r,\ \log_2 g\le41210000\).
Check the image size of every possible stabilizer
quotient of order below 729. Use the smaller index
81 to control the exceptional index 162. Test
mixed small orders, including the index-162 case,
on direct cyclic sums. Check actual products with
\(6\le C\le10,\ 0\le r\le4\) in miniature,
both signs modulo three, with and without the
trivial pair. Test where the argument breaks if
\(C=5\) or if the terminal pair has the other
orientation. Price the number of surviving
coordinates for the joint construction and
the sensitivity to choosing another basis.

## Exact answer in one orbit

At the [complete radius](quadratic_line_radius.md) write
\(A=X-1,\ R=X(Lu)^2,\ N_t=A^2-Rt^2\).
There are \(8192\) positive odd slopes \(t<16384\)
and \(R>X^2/2^{28}\). Each label is a positive
nonsquare below \(X^2\), is one modulo \(X\), and
is \(1+(Lut)^2\ne0\bmod3\). Every prime divisor
is \(1\) or \(-1\bmod8\), since two has a square
root there. For labels coprime to \(ALu\) we can
also restrict both factors to be coprime to \(ALu\).
A common factor of \(A,u\) makes every label
composite and the batch can be discarded. The
[wheel and supply proof](quadratic_line_radius.md)
justifies the remaining restrictions.

Let \(D(d)\) be the [selector](quadratic_line_radius_orientation.md)
and \(j(d)=\lfloor\log_2d\rfloor\). On positive
odd \(d,e\) keep \(j(d)+j(e)<2a\) and \(3\nmid de\).
Write \(P(z)=\sum D(d)z^{de}\), with any
additional stated filters. The product is below
\(2X^2\). All factorizations of every label occur
before selection and exactly one orientation survives
per pair. At the desired index this gives
\(c_t=\tau(N_t)/2\bmod2\). This bit marks every
prime and only certain prime times square composites.
The output over \(F=\mathbb F_{2^{32}}\) is
\(W=\sum_t\beta_t c_t\), with
\(\beta_t=\alpha^{t^2}\) from the [decoder](quadratic_line_radius_code.md).

Ball logarithms give
\[
 b=209590343,\qquad Q/X^2=1.123721768785\ldots,\qquad
 \log_2 h=332192832.58332237\ldots .
\]
For \(\zeta\) of order \(Q\), the order of two
modulo \(Q\) is \(2h\), by
\(v_3(4^s-1)=1+v_3(s)\). The order of \(2^{32}\)
is \(h\). Thus \(\omega=\zeta^h\) is a primitive
cube root in \(F\) and \(z^h-\omega\) is the
minimal polynomial over \(F\). The conjugate
exponents are exactly \(1+3i,\ 0\le i<h\).
A geometric sum gives
\[
 {\rm Tr}_{F(\zeta)/F}(\zeta^v)
      =[h\mid v]\,\omega^{v/h}.
\]
Here and below the power is evaluated only for
a surviving term. The trace over the binary field
of a **binary** monomial adds the other orbit
and gives \([h\mid v]+[Q\mid v]\) in characteristic
two. Across all conductors this telescopes with
the trivial phase to \([Q\mid v]\), detecting
\(v=de-N_t=0\) by parity and the product bound.
The [cubic tree](quadratic_line_radius_cubic_tree.md)
computes the trivial contribution \(a\bmod2\) for
both unit restrictions and no binary filter.

### Two ways to dispense with all lower conductors

First impose \(de=1\bmod4\), equivalently
\(d=e\bmod4\), and shift by \(-h\). The binary
primitive trace then keeps \(v=0,-h\bmod Q\).
The closest multiples of four in the second
class are \(-4h,8h\), both out of
\((-X^2,2X^2)\). The only multiple of \(4Q\)
inside is zero. For the weighted word, if
\(T_t=\zeta^{-N_t-h}P(\zeta)\), take the relative
trace of \(\sum_t\beta_t(T_t+T_t^2)\).
The binary conjugation applies to the phase
calculation. Applying it to the tags can change
the result.

For a **single relative orbit**, trim the pairs
with \(j(d)+j(e)=2a-1\) when both factors reach
\(23/16\) times their respective shell bases.
Every removed product is at least
\((23/16)^2X^2/2>X^2\). The remaining products
are below \(23X^2/16<4h\) at this height.
Consequently \(4\mid v,\ h\mid v\) forces
\(v=0\), and
\[
 \boxed{\displaystyle
 W={\rm Tr}_{F(\zeta)/F}
        \left(P(\zeta)\sum_t\beta_t\zeta^{-N_t}\right).}
\]
One can instead use \(de=1\bmod8\) with no trim,
since \(8h>2X^2\) at every height. This is the
uniform correction to the two miniature trim
failures below. On these labels one can further
keep just \(d=e=\pm1\bmod8\).

At \(Q/3\) the degree becomes \(h/3\).
The trimmed product with \(de=1\bmod16\)
again works since \(16h/3>23X^2/16\).
Both facts use the same single-orbit identity.
In general select \(de=1\bmod 2^c\), \(c\le a\).
At period \(3^s\) the sufficient test is
\(2^c3^{s-1}\ge B\), where \(B\) is the
positive product ceiling and \(B\ge X^2\).
Using an inverse residue for each odd first factor
costs \(2^{c-1}\) channels before pruning.
Channels times field degree is at least \(B/2\)
for this direct implementation, or \(B/4\)
with the two split classes at \(c\ge3\).
This count concerns enumerating all the indicated
residue channels. Some are empty after selection
and the masks can be changed.

## Support after adding every rectangle and every slope

Consider now the trimmed polynomial with both
unit conditions at three, \(d=e=\pm1\bmod8\)
and optionally the extra test \(de=1\bmod 2^c\)
for \(3\le c\le a\). The support bounds also
permit removing factors of \(ALu\) and primes
through \(2^{20}\) where appropriate. The bounds
hold if every trivial pair is removed. In that
version restore the known \(\sum_t\beta_t\)
in the answer because \(D(1)=0,\ D(N_t)=1\).

For \(0\le r<b\) put \(m=3^r,\ H=h/m\).
The trace to \(F(\zeta^m)\) kills terms with
\(m\nmid v\), and otherwise gives
\((\zeta^m)^{v/m}\). This follows by summing
the \(m\) conjugates with exponents
\(1+jQ/m\). In the power basis of size \(H\),
a term goes to index \(v/m\bmod H\) with a
nonzero cube-root multiplier. Two surviving
terms in the same coordinate have \(v=v'\bmod h\).
All exponents are multiples of eight and lie
in an interval of length less than
\(39X^2/16<8h\). Thus equality is forced over
the integers. This injectivity argument also
works with any shorter trace degree \(h'\) if
\(2^ch'\ge39X^2/16\), with \(m\mid h'\).

Choose a product \(0<n<8R=N_1-N_3\) and set
\(v=n-N_1\). No other slope can supply this
exponent. It would need the nonpositive product
\(n-(N_1-N_t)\). If the selected divisor sum
at \(n\) is odd, the coordinate is a nonzero
multiple of \(\beta_1\). Distinct such products
give distinct coordinates. If \(v_3(v)=r\)
and \(H>1\), the index is prime to three.
The unique maximal proper subfield over \(F\)
has basis the powers with indices divisible by
three, since \(H\) is a power of three. A single
such witness proves full remaining degree \(H\).
**The next trace kills this particular witness.**
Separate witnesses will certify every level of
the stated range.

### Two-prime witnesses

Take \(X/2^{14}<p,q<X/2^{13}\) outside the
prime divisors of \(ALu\). The choices
\[
 (p,q)=(9,25)\bmod128,\qquad
 p=23\bmod32,\quad q=15\bmod64
\]
are two alternative sets of conditions. In
each case \(pq=25\bmod32\), exactly one of
\(D(p),D(q)\) is set and \(D(pq)=0\).
The product is below \(X^2/2^{26}<8R\).
For each \(q\) in the second construction
take \(p q=N_1+3^r\bmod3^{r+1}\) when
\(1\le r\le4\), or \(pq=-N_1\bmod3\)
when \(r=0\). This forces exact valuation \(r\).
The prime class for \(p\) has modulus at most
\(32\cdot243=7776\) and totient at most 2592.
The endpoint bound below gives more than
\(2^{a-13-40}\) primes per choice for each
variable, even after excluding \(2^{28}\)
primes, an upper bound for the number dividing
\(ALu\) by its bit length. The two classes
are disjoint. Hence there are over
\(2^{332192728}\) such coordinates through
the fourth descent with the modulo-eight test.

### Forcing many ternary digits

Set \(Y=2^{83048200}\). Take four distinct primes
in \((Y,2Y]\), all outside the divisors of \(ALu\).
The product \(n\) is below \(2^{332192804}<8R\).
There are two constructions.

* For the split modulo-eight expression take
  three primes \(p_i=9\bmod64\) and \(q=65\bmod256\).
  A nonempty product \(P\) of the first three
  has \(v_2(P-1)=3\) or 4, so \(D(Pq)=D(P)\).
  In particular \(D(p_1p_2p_3)=D(n)=0\)
  by reduction modulo 32. All these subsets
  cancel in pairs. The remaining terms have
  \(D(1)=0,\ D(q)=1\).
* To impose \(de=1\bmod 2^c\), put
  \(C=\max(c,6)\) and take **all four** primes
  \(9\bmod32\). Force \(n=1+3\cdot2^C\bmod2^{C+2}\).
  For each proper divisor other than one the
  residue modulo 32 is \(9,17\) or 25, so
  \(v_2(d-1)=3\) or 4. As \(n=1\bmod64\),
  the two factors are inverses modulo
  \(2^{v_2(d-1)+2}\). Their odd parts after
  subtracting one are negatives modulo four.
  Exactly one is selected. These are seven
  pairs, and \(D(n)=0\). This also explains
  both failures of the controls below.

For each \(r\) prescribe
\(n=N_1+3^r\bmod 3^{r+1}\) if \(r>0\), or
\(n=-N_1\bmod3\) at zero. The first three primes
are \(1\bmod3\) and the last has the required
sign. After dividing out fixed representatives,
the allowed lifts lie in a cyclic group \(G\).
In the first construction this is the principal
unit group at three, of order \(g=3^r\).
In the second include the units \(1\bmod32\)
modulo \(2^{C+2}\), giving \(g=2^{C-3}3^r\).
These two groups are generated in their own
coordinates by 4 and 33 respectively, by successive
cubing and squaring. Their orders are coprime.
The product of the four fixed dyadic residues
in the second construction is one modulo 32.
Thus it suffices to realize one prescribed sum
in \(G\), written additively.

### Uniform bounds for the prime classes

The starting moduli \(b_i\) are 192 for the
first three and 768 for the fourth in the first
construction, and 96 for all four in the second.
For \(x>8\cdot10^9,\ 3\le b_i\le10000\) use
\[
 \left|\theta(x;b_i,l)-x/\varphi(b_i)\right|
    \le x/(160\log x)
\]
on reduced classes. The same estimate applies
to the indicated small refinements.
[Bennett, Martin, O'Bryant and Rechnitzer, Theorem 1.2](https://arxiv.org/pdf/1802.00085#page=5)

Write \(T_i=Y/(\varphi(b_i)\log(2Y))\).
Subtract the two endpoint estimates and divide
by \(\log(2Y)\). The relative loss on \(T_i\)
is bounded by
\[
 \frac{\varphi(b_i)}{160}
       \left(\frac2{\log(2Y)}+\frac1{\log Y}\right)
       +\frac{2^{28}}{T_i}<10^{-6}.
\]
In a fixed coset of index \(d\mid g\) the same
argument gives more than \(.999T_i/d\) primes
if \(b_id\le10000\), since the modulus is then
\(b_i d\) with totient multiplied by \(d\).
There is one subgroup per index in the cyclic
group. This identification follows by reducing
the two unit groups to the appropriate lower
powers of two and three.

For \(\log_2g\le41210000\), the interval
Brun–Titchmarsh inequality bounds the count
in any one fine class by
\[
 \frac{2Y}{\varphi(b_i)g\log(Y/(b_i g))}
 <3.971\,T_i/g .
\]
The logarithm is positive and the ratio is at
most \(3.969971\) using the largest modulus.
[Montgomery and Vaughan, The large sieve](https://doi.org/10.1112/S0025579300004708)

Call a class heavy if it has at least
\(T_i/(10000g)\) allowed primes. The heavy
support has size greater than \(.2515g\) since
\(.2515\cdot3.971+.0001<.999\).
It hits each of the small cosets just considered.
An entirely light coset would have fewer than
\(T_i/(10000d)\) primes.

### All targets by two pair sums

For nonempty supports \(U,V\subseteq G\)
let \(K\) be the stabilizer of \(S=U+V\),
and \(d=[G:K]\). Kneser's addition theorem
in the quotient gives
\[
         |S|/g\ \ge\ (|\bar U|+|\bar V|-1)/d ,
\]
where bars denote images in \(G/K\).
This is the finite-group form of Kneser's
theorem, *Abschätzung der asymptotischen Dichte
von Summenmengen*, Math. Z. 58 (1953), 459–484.

For the first construction take a pair of the
first primes and a pair involving the last.
Each pair has a first-prime support. If
\(d\le27\), it hits every coset and the sum
is all of \(G\). For \(d=81,243\) each image
has more than \(.2515d\) elements, giving
at least \(41/81,123/243\) of the group.
For \(d\ge729\) the fraction is greater than
\(.503-1/729>.5005\).

For the joint construction each image also
has at least \(f\) elements whenever \(f\mid d\)
and \(96f\le10000\). For all 36 numbers
\(d=2^i3^j<729\) the [integer check](quadratic_line_radius_ternary.py)
verifies
\[
 \frac{2\max(\lfloor.2515d\rfloor+1,
          \max_{f\mid d,\ 96f\le10000} f)-1}{d}>.5005 .
\]
At \(d=162\) the density alone would give only
one half. Surjectivity at 81 suffices. The same
large-index bound applies above this range.

Each pair sum thus has more than \(.5005g\)
members. One intersects the target minus the
other in more than \(.001g\) elements. Each
element gives a different ordered class quadruple.
For each of its four primes there are more than
\(Y/(2^{49}g)\) choices even after removing the
previously chosen primes. Indeed
\(\varphi(b_i)\le256,\ \log(2Y)<2^{26}\),
and the heavy threshold exceeds \(Y/(2^{48}g)\).
Unique factorization costs a divisor of six
or 24 for permutations. The resulting **distinct
nonzero coordinates** number more than
\[
 \begin{array}{ll}
 2^{332192591}/g^3>2^{208565513}
     & (g=3^r,\ 0\le r\le26000000),\\
 2^{332192589}/g^3\ge2^{208562589}
     & (g=2^{C-3}3^r,\ \log_2g\le41210000).
 \end{array}
\]
In either range the surviving field element has
full remaining degree. The witnesses are
constructed separately for each level and seed.
They certify support after all terms, opposite
signs and actual tags have been summed.

### A separate estimate for the shorter range

In the first construction with \(r\le8900000\),
normalize each prime count to a probability
mass on \(G\). The two prime bounds give
maximum mass \(<2.410/g\). With the unnormalized
Fourier transform, Parseval gives nontrivial
energy at most \(1.410\) for each distribution.
Every nontrivial frequency belongs to a distinct
conjugate pair since \(g\) is odd. Its squared
modulus is thus at most \(1.410/2\).
Apply Cauchy–Schwarz to two factors and the
maximum bound to the other two. Fourier
inversion gives a fourfold convolution of at
least
\[
          (1-1.410^2/2)/g=.00595/g
\]
at **every** prescribed class. This includes
the trivial group. Each prime list has more than
\(.999999Y/2^{34}\) entries. The probability
of a repeated prime among the first three is
at most \(3\cdot 2^{34}/(.999999Y)<.00001/g\).
The fourth list is disjoint. Dividing by six
leaves more than \(2^{332192653}/g\) distinct
coordinates. This route uses the stronger cap
available only at shorter depth.

## Follow-up protocol · clipping to the actual range

The preceding products all lie below the smallest
requested label. Test a stronger variant that
keeps only \(N_{16383}\le de\le N_1\). Try the
opposite edge \(B=N_1\), or \(B=X^2\) if that
is the chosen ceiling. The last slope is isolated
in the top \(65528R\) of the interval if one
can prescribe the product there. Set
\(z=B^{1/4},\ \delta=2^{-15}\) and restrict the
four primes \(9\bmod32\) to
\(((1-\delta)z,z]\). Check the smaller prime
supply at all the needed indices and the
Brun–Titchmarsh cap. Try the same simultaneous
binary and ternary budget. Report an explicit
coordinate count and charge a single bit per
entry. The test concerns this common clipping,
with all pairs in the clipped interval.

On all nonempty miniature batches at
\(a=9,11,13,15,17,19\) with at least two
slopes, verify both top strips and the
selector equations on products of four
distinct \(9\bmod32\) primes wherever available.
For the latter test use the same small-prime
interval as before and choose a toy ceiling
from its products. Check all the other slope
differences explicitly. Include a case just
outside the last gap where the next slope
can contribute. Strengthen the sumset test
to check both sets for size and projection
coverage.

### The upper strip survives common range clipping

Take \(B=N_1\) or \(X^2\) and keep the closed
interval \([N_{16383},B]\) in the common
polynomial. Since \(X^2\) is even the upper
convention there is immaterial. Use the joint
construction with \(N_{16383}\) replacing \(N_1\)
in the prescribed ternary class. The primes
in \(((1-\delta)z,z]\) give
\[
 B-65528R < B-4\delta B < n\le B,\qquad
  N_{16381}-N_{16383}=65528R.
\]
The gap is less than \(N_1-N_{16383}\).
For \(v=n-N_{16383}\), any other slope requires
the product \(n+N_t-N_{16383}>B\). Thus this
coordinate is isolated. All divisors of \(n\)
fit the original boxes and the corner trim.
The exponent span of the entire clipped expression
is less than \(2X^2\), so \(2^c h'\ge2X^2\)
is sufficient for injectivity at a shortened
degree \(h'\).

Here \(B>X^2/2\) by the radius bounds and
\(2^{83048208}<z<2^{83048209}\).
Write \(T=\delta z/(32\log z)\).
Relative to \(T\) the endpoint error is below
\[
 \frac{32\cdot2}{160\delta\cdot83048207\log2}
 <.000228 .
\]
Even at index 104 the relative error after
exclusions is below .025. This gives all
the needed quotient images. The fine-class
upper bound divided by \(T/g\) is at most
\(2\log z/\log(\delta z/(96g))<3.969972\).
The same heavy-set argument now gives more than
\(2^{83048147}/g\) prime choices per class
after removing repeats. Consequently there are
more than
\[
  2^{332192573}/g^3\ \ge\ \mathbf{2^{208562573}}
\]
distinct surviving coordinates even with this
clipping, under the joint budget above.
The product interval is common to the slopes.
Using a different interval per slope or explicitly
removing more product classes changes the argument.

### Reproduction, cost and scope

Run [the replay](quadratic_line_radius_ternary.py)
with the [one-thread command](quadratic_line_supply.md).
The first run measured .61 CPU seconds, .67 wall
seconds and 67,125,248 bytes peak RSS. It exposed
two wrong trimmed words at \(a=19\), where
\(4h<23X^2/16\). It also used only half of the
second two-prime class, \(23\bmod64\), giving
12,972 pairs. The expanded pass corrected the
class and added the shortened period and both
four-prime checks. It used .71 CPU seconds,
.85 wall seconds and 68,091,904 bytes. The
last M4 run, with both coverage tests and
clipping, took .72 CPU seconds, .75 wall seconds
and 69,156,864 bytes.

* There were 32,800 literal primitive phases,
  50 conjugate pairs and 440 conductor checks,
  254 with zero contribution. Across all
  control heights, the wrong shift and omission
  of one untrimmed orbit each broke 84 labels.
  Dropping the modulo-four restriction broke 530.
  At the 65 standard batches with 1,528 labels,
  the modulo-eight version and the shorter
  modulo-sixteen version both recovered every
  answer. Omitting a shifted conjugate and
  squaring the second set of tags each broke
  50 words. The raw unshifted trace broke 48.
* Of 23,462 prime pairs, exact valuations
  \(0,1,2,3,\ge4\) occurred 11,718, 7,844,
  2,586, 882 and 432 times. There were 52
  finite sumset checks, 17 failures of the
  bound omitting the stabilizer, and 3,279
  Fourier targets. The 120 prime quadruples
  included 70 subset toggles, 1,400 proper
  divisors, ten failures with \(C=5\), and
  50 terminal orientation failures. In six
  small weighted expressions, 43 of 50
  pre-descent elements had full degree. All
  50 projections and six final words agreed.
  The target theorem uses the prime counts
  at that size.
* The last-slope test checked 108 clipped
  intervals against 2,926 other slopes.
  At \(a=35,\ u=11,\ L=1\), the two ceilings
  yielded 48 product occurrences inside the
  strips from primes within 4,096 of
  \(\lfloor\sqrt X\rfloor\). These test the
  product and isolation conditions. The target
  count itself uses the narrower prime interval.
  Two prime-researcher reviews checked the
  original and joint sumset bounds independently.

The clipped result alone puts one bit per
occupied coordinate above \(2^{208562506}\)
years at 320 decimal GB/s. It applies after
summing each full weighted expression.
Precomputing \(P\) once and reading just the
necessary coordinates, or applying the trace
without representing its input, need separate
costs. A large field degree alone gives no
time lower bound for such algorithms.

The [radius budget](quadratic_line_radius.md)
uses \(2^{82292722}\) seeds, 8,192 labels each,
and 1,024 draws, with replacement, from this
supply. The 41,003-prime wheel through \(2^{20}\)
is shared. The draws take 10,533,469,184 bytes,
with 20,573,182 bytes for two live seeds.
The answers occupy 4 KiB. The conditional
.50539735 floor assumes a mean of at least
\(.87\cdot8192/2^{23}\) true primes per draw,
and charges .0004 for composite marks. With
75 days for setup, generation, retries, decoding
and validation, 1 ms per raw position, and
[proof and independent replay](quadratic_line_proth_density.md)
at 25.722–38.582 modeled T4 days each, the
average allowance is 17,950–20,120 seconds per
draw including every discarded input. The
current explicit methods exceed it. Direct
testing projects to 455,418–683,154 T4-years
for half odds in this family. These trace
experiments use no new predictive labels and
establish no enrichment or discovery speedup.
