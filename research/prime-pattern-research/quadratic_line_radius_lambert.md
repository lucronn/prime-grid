# Finite divisor sums for the complete radius

## Protocol · 2026-12-18

Keep the [complete radius](quadratic_line_radius.md),
the [order-65,537 tags](quadratic_line_radius_code.md)
and the previous 65 nonempty miniature batches. Write
\(H=A^2,\ m=(Lu)^2,\ R=Xm,\ N_t=H-Rt^2\).
Test whether removing nonunit divisors **before** a
finite odd trace permits direct evaluation of one word.

* On every \(k=4,\ldots,9,\ L=1,7,\ u=1,3,5,7,9,11\)
  and every positive odd slope in range, compare the
  [ordinary divisor mark](theta_block.md), the positive
  counts for \(x^2+8y^2\) and \(x^2+16y^2\), both odd
  second-coordinate restrictions and the actual prime
  flag. Test the predicted sign with \(g=(A,Lut)\)
  and the effect of dropping \(g\). Include the
  imprimitive label at \(k=4,L=1,u=7,t=1\).
  Use direct enumeration through \(k=6\), independent
  ideal or divisor arithmetic throughout. Reconcile
  differences in the **weighted** answers too.
* On primitive batches test the common Jacobi
  orientation and the unordered positive half of
  the finite product range over the binary field.
  Remove nonunits on the first coordinate. Compare
  an explicit modulo-\(X\) progression followed by an
  odd trace with the direct inverse of \(R\) modulo
  the row index. Test every quotient on small
  heights and the selected squares on the others.
  On \(k\le6\) test retaining just the initial endpoint,
  dropping the dyadic constraint and losing the
  last valid member. Count rows and accepted pairs.
* Verify the regularization with actual finite-field
  roots on bounded cycles, including the trivial
  character, proper orders, prime powers, lengths
  beyond one period and excluded nonunit rows. Require
  wrong answers when omitting singular values. Compare
  the variable cycle with a fixed Mersenne cycle on the
  dyadic section. Count both the explicit unit rows
  and the work of selecting a quotient within a row.
  Test whether endpoint structure or a shared
  denominator reduces this cost at the target.
* Use exact controls on previously specified labels.
  One low-priority CPU thread, no cloud, accelerator,
  target powers or new prediction data. Require zero
  errors for any proposed identity. Charge candidate
  supply, acquisition, recovery, proof and independent
  replay against the existing schedule.

### Refinement before replay

Also test the fixed Jacobi conductor \(2^{67}-1\) by
small integer identities. For an obstruction to explicit
summation, isolate rows with exactly one term after the
dyadic section, even before the odd projection. Keep
the entire \(2^{28}\)-slot winding filter with the
phase of the first slope. Impose both coordinate gcds,
the split residue classes, a fixed Jacobi sign and the
trailing-bit selector suggested by the prime-researcher.
Check the inverse graph, its stationary-phase bound and
the second-moment argument on small moduli. Count distinct
monomials even after reduction modulo \(m\). This tests
a method that lists terms or groups them by equality.
Cancellation inside the sum and testing the odd condition
first must be charged separately.

## The sign is exact, including composite inputs

Write \(X=2^{2k+1},\ A=X-1,\ H=A^2,\ w=Lut,\ N=H-Xw^2\)
and \(g=(A,w)\). All positive odd slopes in the
[declared interval](quadratic_line_radius.md) give
nonsquares \(N\equiv1\bmod16\). Every prime factor
of \(N\) is \(1,7\bmod8\). Indeed if it divides \(A\),
then \(2^{k+1}\) squares to two modulo that prime.
Otherwise use \(A/(2^kw)\).

For a nonsquare \(N\), every divisor pair sums to two
modulo four since both odd factors are equal modulo four.
Thus
\[
 c(N)=\sigma_1(N)/2\bmod2=\tau(N)/2\bmod2 .
\]
There must be exactly one odd prime exponent, congruent
to one modulo four, for this bit to be one. Equivalently
\(N=p f^2\) with \(p\) prime and \(v_p(f)\) even.

The positive counts for \(x^2+8y^2=N\) and
\(x^2+16y^2=N\) agree **over the integers**. Both
quadratic rings of discriminants \(-8,-4\) are
norm-Euclidean. In both, among the possible prime
factors just those \(1\bmod8\) split. If an inert
exponent is odd, both counts vanish and at least two
exponents are odd by \(N\bmod8\). Otherwise each
count is half the product of \(e+1\) over the split
prime powers. Conjugation pairs the allocations.
There are no axes and one chooses the odd coordinate
first in the Gaussian case. The other coordinate in
the two rings is divisible by two or four respectively.
Both counts have parity \(c(N)\).

In fact every positive second coordinate in **either**
form has the same parity, given by
\[
                     (-1)^y=-(-1/g) .
\]
Here \((-1/g)\) is a Jacobi symbol. To see this, at
every prime of odd exponent choose a root of two and
take its Legendre symbol. The primes are \(1\bmod8\)
whenever there is a representation, so the choice of
sign is immaterial. Write \(S\) for the product.
Removing square content from any representation
preserves this product. The primitive real representation
and [reciprocity calculation](quadratic_line_fourth.md)
give \(S=(-2/(A/g))=-(-1/g)\), since \(A=7\bmod8\)
and every divisor prime of \(g\) splits two. The same
calculation gives \(S=(-1)^y\) in the first positive
form.

For the second, write its primitive part as
\(n=a^2+16b^2\) with \(a,b>0\). Every removed prime
is \(\pm1\bmod8\), so \(n=1\bmod16\).
Every prime of \(n\) splits in the Gaussian ring by
primitivity, hence is one modulo eight. Put
\(z=a/(4b)\bmod n\), a root of minus one. A square
root \(r\) of \(z\) exists by CRT and lifting. At
each prime \(p\mid n\) it has order eight, whence
\((r/n)=(-1)^{(n-1)/8}=1\) by multiplication of the
local signs. Since \((1+z)^2=2z\), the root
\((1+z)/r\) of two gives
\[
 S=((a+4b)/n)=(n/(a+4b))=(32b^2/(a+4b))
            =(2/(a+4b))=(-1)^b .
\]
Here \((b/n)=1\) by reciprocity on its odd part
and \((2/n)=1\). The last equality uses
\(a^2=1\bmod16\). Restoring the odd content preserves
parity. This also proves equality of the two odd
positive counts. For the binary odd-square series
\(\Delta\) the two coefficients of \(\Delta^9\)
and \(\Delta^{17}\) at \(N\) both equal
\([g=1\bmod4]c(N)\).

For \(k=4,L=1,u=7,t=1\), the label is
\(236033=7^2\cdot4817\). The only positive points
are \((399,98)\) and \((287,98)\) respectively.
Here \(c=1\), and both restricted counts vanish.
At target size \(g=(A,u)\) for every slope by the
[small-factor census](quadratic_line_window.md).
Hence the entire ordinary twisted word is multiplied
by the same sign filter to obtain the old word.
A batch with \(g>1\) can return zero in a prime
search since \(g^2\) divides every label. Represent
this as a failed draw in the original sampling law.
Every prime is retained. Even keeping the unadjusted
bits loses at most the existing .0004 allowance for
all composite \(pf^2\) marks in \(2^{23}\) slots.

## Two ways to dispense with division by two

Take \((A,u)=1\) at the target. For \(B=A\) or
\(B=2^{67}-1\mid A\),
\[
 (N_t/B)=(-X(Lut)^2/B)=-1 .
\]
Both conductors are seven modulo eight, and \(X=1\bmod B\).
Thus exactly one factor in each pair has negative
Jacobi symbol. It suffices to take the binary series
\[
 \sum_{\substack{1\le d<H\\ (d,R)=1,\ (d/B)=-1}}
       q^d\frac{1-q^{d\lfloor(H-1)/d\rfloor}}{1-q^d}.
\]
The complementary factor is automatically a unit modulo
\(R\) at any desired coefficient. The
[trailing-bit rule](quadratic_line_radius_orientation.md)
gives a second orientation. Alternatively use **all**
unit \(1\le d<A\) with \(d<e\le\lfloor(H-1)/d\rfloor\)
as the finite inner range of \(q^{de}\). This last
form works independently of the sign. The upper bound
of the radius excludes \(H\) itself.

## A regular trace with finite endpoints

For the unordered range put \(b=d^{-1}\bmod X\) in
\([1,X)\). Imposing \(de=H\bmod X\) first gives
\(e=b+Xl\) with \(l\ge[b\le d]\). In the exponent
\(j=(H-de)/X\) the row is
\[
 j_0=(H-db)/X-d[b\le d],\qquad
 G_d(z)=\sum_{i=0}^{s-1}z^{j_0-di},\quad
 s=\max(0,1+\lfloor(j_0-1)/d\rfloor).
\]
In the oriented version omit the \(d[b\le d]\) term
and use the corresponding range of \(d\).
Every emitted \(j\) is in \([1,X-2]\).
For any odd \(M\), summing \(\zeta^j\) over all
\(M\)-th roots in characteristic two gives \([M\mid j]\).
On a phase \(\zeta\) the correct value is
\[
 G_d(\zeta)=
 \begin{cases}
  \zeta^{j_0}(1-\zeta^{-ds})/(1-\zeta^{-d}),&\zeta^d\ne1,\\
  \zeta^{j_0}(s\bmod2),&\zeta^d=1 .
 \end{cases}
\]
For \(M=m\) the unit condition leaves only \(\zeta=1\)
in the second case. In particular the trivial value
is generally essential.

One can remove even this case split. Keep a formal
variable \(v\) tracking the index \(i\), and take
\(a=j_0 d^{-1}\bmod m\) in \([0,m)\).
The odd trace of the geometric **ray** is
\[
 \sum_{\zeta^m=1}\frac{\zeta^{j_0}}{1-v\zeta^{-d}}
           =\frac{v^a}{1-v^m}.
\]
Expand in \(v\), using \((d,m)=1\). Subtract the
ray starting at \(s\) to get
\[
 \frac{v^a-v^{s+((a-s)\bmod m)}}{1-v^m}
       =\sum_{0\le a+lm<s,\ l\ge0}v^{a+lm}.
\]
Both endpoints are essential. This identity includes
all orders dividing \(m\), even repeated prime factors
in \(Lu\), and needs no root arithmetic. Specialize
\(v=1\) only after cancellation. Retaining exponents
until the winding filter is applied gives the exact
tag at \(q=(j_0-di)/m\) when \(q=t^2\).

In the [28-bit formulation](quadratic_line_radius_jet.md),
put \(C=2^{28}\). Before taking the trace, weight
\(z^j\) by \(\alpha^{t^2}\) at \(j=mt^2\bmod C\)
for odd \(t<2^{14}\), and by zero elsewhere. The
tags do not collide as exponents modulo \(C\).
Because \(X/C<m\), a multiple of \(m\) has
\(j/m<C\), making this test exact. Alternatively
evaluate the trace on period \(A=X-1\) after
multiplication by \(\sum_t\alpha^{t^2}z^{-mt^2}\).
Only equality can give a multiple of \(A\).
One may first remove all \(d\) sharing a prime
with \(A\), since \((A,N_t)=1\). This fixed-period
version also has only the trivial singularity.
Summing over all its roots directly costs \(X-1\)
terms even before the rows are evaluated.

### The residual arithmetic per row

Combining the two congruences in the unordered case
eliminates all roots and the auxiliary variable. Add
the tags of odd squares \(q\) satisfying exactly
\[
 1\le q\le\left\lfloor\frac{H-d^2-1}{R}\right\rfloor,
 \qquad q=H R^{-1}\pmod d .
\]
Indeed \(e=(H-Rq)/d\) must be integral and greater
than \(d\). At \(d=1\) use the whole interval.
Each unit \(d\ge C\) needs at most one candidate
quotient. For \(d<C\) the total progression length
is at most \(C(2+\log C)<2^{33}\), even before
removing evens. The wheel makes every contributing
\(1<d<C\) a prime above \(2^{20}\). Each such prime
can divide at most one label, since two slopes
would agree up to sign modulo it. Finding and
testing these residues, including the large inputs
to modular arithmetic, still costs work. The long
rows are far outnumbered by the possible one-hit rows.

## Independent rows after the winding test

There is a large set of **single monomials** even
after the full low winding test, before applying
the odd trace. The following construction works at
every target draw, using \(B=2^{67}-1,\ Y=XC\)
and \(V=Y/32\). Require
\[
 \begin{gathered}
 5X/8\le d<3X/4,\quad 3X/4\le e<7X/8,\\
 d=9\bmod32,\quad e=25\bmod32,\qquad
 de=H-Xm\bmod Y,\\
 (d/B)=-1,\quad(e/B)=1,\quad
 \gcd(de,ALu\!\!\prod_{p\le 2^{20}}p)=1.
 \end{gathered}
\]
Here the final product ranges over primes.
The congruence modulo 32 also selects \(d\) and
excludes \(e\) by the trailing-bit rule. On the
dyadic section \(e\) is the unique positive member
of its class giving \(de<H\), since \(d(e+X)>H\).
In particular \(e>d\). Each row contributes exactly
\(\alpha z^j,\ j=(H-de)/X\equiv m\bmod C\)
before the odd projection. This works with the
unordered, fixed Jacobi and trailing-bit orientations.

### Counting rows in two simultaneous progressions

Set \(P=H-Xm,\ d=9+32i,\ e=25+32z\). The two
index intervals have length \(D=X/256\), and
\[
         z=f(i)=\frac{(P-225)/32-25i}{9+32i}
                                     \pmod V .
\]
This fractional linear map has odd determinant
\(-P\), unit denominator everywhere and an inverse
of the same type. For any two arithmetic progressions
inside these intervals with odd steps \(b_1,b_2\),
the number of graph points differs from
\(D^2/(Vb_1 b_2)\) by less than \(2^{68}\sqrt V\).
The estimate is uniform even when a progression is
empty or has just one element, taking the full
intersection of its residue class with the interval.

To prove it, write \(S(h,l)\) for the complete
exponential sum on \(hi+lf(i)\) modulo \(V\).
On either zero axis it vanishes except at the origin
by the permutation. For nonzero frequencies divide
both and the modulus by \(g_0=(h,l,V)\), gaining
a factor \(g_0\) from lifts. Write the reduced
modulus as \(2^v\), and \(b=\lfloor v/2\rfloor\).
Translation by \(2^{v-b}\) linearizes the phase
exactly, leaving only
\[
        (h/g_0)(9+32i)^2=(l/g_0)P\bmod 2^b .
\]
For \(b>0\) both reduced frequencies must be odd
for a solution. The valuation of the difference
of two such squares is \(6+v_2(i-i')\). At most
64 residues modulo \(2^b\) can occur. Including
\(b=0\), this gives \(|S|\le128\sqrt{Vg_0}\).

Normalize progression Fourier coefficients by \(V\).
At nonzero frequencies divisible by \(2^a\) their
absolute sum is at most \((1+\log V)/2^a\).
Indeed the odd step permutes these frequencies
and the geometric bound at centered frequency
\(h\) is \(1/(2|h|)\). Sum by \(g_0=2^a\)
on both axes. The error in the count is bounded by
\[
 128\sqrt V(1+\log V)^2\sum_{a\ge0}2^{-3a/2}.
\]
The zero frequency uses actual counts, with rounding
cost at most \((2D+1)/V<1\). Since
\(\log_2 V<2^{28}\), this proves the stated bound.

### Enforcing the sieve and the two Jacobi signs

Each prime of \(B\) has order 67 for two, so is
at least 135. There are at most nine such primes.
Thus \(\varphi(B)/B\ge1-9/135>1/2\). Negation
interchanges the two signs on units. There are
more than \(B^2/16\) pairs of sign classes.
Remove these primes and two from the remaining
sieve. Its size \(s\) is less than
\(166096417+83048208+2^{20}<2^{28}\) using the
bit lengths and the small-prime cutoff.

For each sign pair apply the odd Bonferroni lower
bound of order 255 to the \(2s\) events of
divisibility of one of the two coordinates.
Every intersection specifies a pair of odd-step
progressions by CRT. In the main term the model
events are independent with mass \(1/p\).
If the primes are in increasing order,
\(p_j\ge2j+1\). Hence the model survival exceeds
\(2^{-29}\) by
\[
 \prod_{j=1}^s (1-1/p_j)^2
       \ge \prod_{j=1}^s\frac{2j-1}{2j+1}
       =1/(2s+1).
\]
Their total mass is at most \(2\log(s+1)<40\).
The omitted main term is bounded by
\(40^{256}/256!<2^{-300}\). The signed lower
polynomial therefore gives more than \(2^{-30}\).
The total count error from all sign and
Bonferroni terms is below
\(2^{134+29\cdot256+68}\sqrt V<X/2^{74}\).
As \(D^2/V=X/2^{39}\), this leaves **more than
\(X/2^{74}\)** actual one-term rows.

### Distinct outputs before summation

Let \(c_j\) be the number of these rows at \(j\).
Both coordinates are individually injective by the
graph and occupy disjoint intervals. For a row,
\(c_j\le\tau(de)/2\) since \(d<e\). Thus
\[
 \sum c_j^2\le\tfrac12\sum_{\rm rows}\tau(d)\tau(e)
      \le\tfrac14\sum_{r<X}\tau(r)^2
      \le X(1+\log X)^3/4 < X\,2^{79}.
\]
The penultimate inequality follows from
\((a+1)^2\le\binom{a+3}3\) at prime powers,
then summing over three of four positive factors.
Cauchy gives more than \(X/2^{227}=2^{166096190}\)
distinct exponents. They stay distinct modulo \(m\)
because all have the same residue modulo \(C\),
\((C,m)=1\) and \(Cm>X\). They are independent
as rows in the cyclic algebra.

Even on primitive \(m\)-th roots the rank exceeds
\(2^{166096176}\). The same telescoping argument
at the fewer than \(2^{27}\) prime factors of \(Lu\)
gives \(\varphi(m)/m>2^{-14}\). Rotate an interval
of \(\varphi(m)\) consecutive residues modulo \(m\)
to contain at least this fraction of the exponents.
All monomials on that interval are independent
on the primitive roots by Vandermonde and a common
nonzero shift.

A one-bit stream per distinct cyclic row at 320 GB/s
would take over \(2^{166096123}\) years. This charges
explicit listing or grouping by equality before the
trace. The trace can discard most rows. In fact this
particular rectangle at \(j=m\bmod C\) misses the
only possible target \(j=m\) by its size at the
production radius. A plan that uses the high interval
first can discard it in one operation. The bound
therefore makes no claim about the rank needed for
the final answer, or the cost of evaluating a
factored sum in another order.

## Reproduction and price

Use the [one-thread command](quadratic_line_supply.md)
with [quadratic_line_radius_lambert.py](quadratic_line_radius_lambert.py).
The replay compared 1,528 labels, including 255 primes
and 38 composite ordinary marks. There were 1,175
positive representations in each form. Independent
direct enumeration matched on 169 labels. Removing
the content sign changed 21 bits and 12 of the 65
words. The Jacobi check covered 5,008 primitive
divisor pairs. Ten miniature batches had nonunit
\(Lu\) modulo \(A\). On the others the common section
and projected rows agreed at all 848,629 positive
quotients, with 2,480,692 unit rows and 5,482,244
projected pairs. Direct inverse checks covered 45,969
rows. Keeping just the first member or losing the
last changed 5,284 and 2,248 parity cells. Replacing
\(R\) by \(m\) changed 39 selected parities.

All 504 literal finite traces in the degree-12 binary
field agreed. Omitting the trivial character broke 288,
and omitting just the nontrivial poles on deliberately
nonunit rows broke 68. Among 131,064 miniature graph
points there were 1,769 single rows and 74 surviving
the toy sign and gcd tests, with 74 distinct residues.
The 90 complete phase checks paired off 1,481,688
nonstationary terms exactly. The three M4 replays
took 1.52, 1.79 and 1.79 CPU seconds. The final run
used 1.94 wall seconds and 108,609,536 bytes peak RSS.

The [1,024-draw schedule](quadratic_line_radius.md)
uses 8,192 slopes, 82,292,722 random bits per draw
and \(2^{23}\) slots. Its .50539735 floor still
requires the unverified true prime mean
\(.87n/2^{23}\) or better. Acquisition must fit
17,950–20,120 seconds per draw including all discarded
work, after allowing 75 reserve days for setup,
recovery, retries and overhead, 1 ms per position,
one deterministic proof and an independent replay.
The finite trace resolves the singular denominators.
No tested acquisition method fits this budget.

## Refinement protocol after the single-row replay

Move the single-term box up against an actual target
hyperbola. Require the top and bottom 22 million
bits of \(j\) to agree with \(j_*=mt^2\) at
\(t=10923\). Also impose the full wheel square
\(L^2\) on the residual difference and retain the
original dyadic section, the two unit restrictions,
the two signs and the odd trace domain. Bound
how many distinct products and how many independent
primitive-phase rows still survive. Include the
cost of searching this shorter interval and the
effect of taking the odd trace before enumeration.

Use small versions at \(k=8,\ldots,14\), low
and high lengths 2, 3, 5 and 6, and toy wheels
1, 3 and 7. Use \(t=1\) for the first two
lengths and 3 for the others, choosing an odd
multiple \(w=Lut\) just above \(\sqrt{4X/9}\).
Keep the center if \(0.43<w^2/X<0.46\) and
\((A,w)=1\). Check exact rational endpoints, both
leading words and both low congruences. Compare
the inverse with the literal single dyadic row,
including the wheel conditions. Require surviving
false locations and verify the full odd trace
distinguishes them. Inspect the gap between point
counts and the final parity. Run this refinement
alone on the same single core.

A second prediction concerns the matrix of actual
requested coefficients, indexed by the odd cofactor
of the trailing-bit selection. Test the formula
\(n-C_p+[C_p>0]\) for the rank when the labels are
pairwise coprime, where \(C_p\) counts the primes.
Use the same 65 miniature batches, and retain the
failed hypothesis if dropping coprimality or
summing rows first changes the argument. Count
singleton support and any multi-column cofactor.
Use the correction to the prime-count interpretation
at every composite ordinary mark.

Of the first 24 nontrivial-wheel rows passing the
low and high words, none survived all final toy
sign and gcd tests together. As a separate control
at \(k=13,14,\ t=1\) take **every** unit class
of \(d\bmod L^2\) for \(L=3,7\). The complementary
class is then \(H/d\bmod L^2\). Require a surviving
nontrivial-wheel false location. Retain the original
fixed-class calculation in the target bound.

### A box at an actual requested exponent

Set \(J=22000000,\ Q=2^J,\ \Delta=X/Q\) in this
section only. For \(t=10923\) the
[upper edge](quadratic_line_radius_reciprocal.md)
on \(m\) gives
\[
 .44 < \frac{t^2}{2^{28}} < \frac{j_*}X
       <\frac{t^2}{2^{28}}(1+139/2^{28})<.45 .
\]
Take \(d_*=11X/16,\ e_*=N_t/d_*\). Both lie
inside the earlier intervals with room \(\Delta/16\)
on either side. Use two half-open intervals of
length \(\Delta/16\), starting at the centers if
\(j_*\bmod\Delta\ge\Delta/2\), ending at the
centers otherwise. This makes \(j=(H-de)/X\)
move down in the former case and up in the latter.
Its displacement is less than \(\Delta/4\).
Consequently the high \(J\) bits in the \(a\)-bit
word \(j\) agree with \(j_*\), \(a=\log_2 X\).
So do the high \(J\) bits of \(de\) and \(N_t\)
as \(2a\)-bit words, since \(de=1+X(X-2-j)\)
and \(j_*=1\bmod8\) leaves room for the shift by two.

Use the previous graph with \(P=N_t,\ V=XQ/32\).
This forces the **low** \(J\) bits of \(j\) as
well as \(de=1\bmod X\). Impose further
\(d=1\bmod L^2,\ e=H\bmod L^2\). This retains
one possible class of the wheel, enforces both
unit conditions there, and gives \(L^2\mid j\).
These odd moduli are coprime to \(B\). Remove their
primes from the remaining sieve. The two intervals
now have index length \(D=X/(512Q)\), and
\(D^2/V=X/2^{3J+13}\). The graph error proof
still applies because \(\log_2 V<2^{28}\).
The lower main term and absolute error satisfy
\[
 \text{main}>\frac{X}{2^{3J+13+4+30}L^4}
           >2^{97074570},\qquad
 \text{error}<2^{134+29\cdot256+68}\sqrt V
           =2^{94055832}.
\]
There are more than \(2^{97074569}\) single rows.
The same second moment gives over **\(2^{28052642}\)
distinct residues** and primitive-phase rank above
\(2^{28052628}\). The disjointness survives because
\(Qm>X\). Equivalently one can divide \(j\) by
\(L^2\) first and test it modulo \(u^2\).

Of these distinct residues, only zero can pass the
odd trace. In fact \(m\mid j\) implies \(j/m=t^2\)
by the low \(J\) bits and \(0<j/m<2^{28}\).
All but at most one residue therefore fail even
though the first and last words and the entire
wheel square have matched. Listing one bit per
distinct survivor of these partial tests still
takes more than \(2^{28052575}\) years at
320 GB/s. This is a bound on that listing strategy.
Direct simultaneous enforcement of the complete
odd and dyadic conditions is a different computation.

### Exact rank after selecting the requested coefficients

For a primitive target batch the labels are pairwise
coprime. A shared prime would be coprime to \(R\),
so divide \((t-t')(t+t')\). Its size would be
below \(2^{15}\), excluded by the wheel.
For the [trailing-bit rows](quadratic_line_radius_orientation.md)
define
\[
 M_{r,t}=[r\mid N_t]\,[N_t/r\in D_{\rm sel}],
\]
with the second predicate used only at integral
quotients. Here \(D_{\rm sel}\) is the selector set
and \(r\) is the cofactor. The first row is all ones.
Every other nonzero row hits just one column by
coprimality. Every composite column has such a row
from an interior divisor pair, and no prime column
does. Therefore for \(C_p\) prime labels, the
rank over any field is exactly
\[
                 n-C_p+[C_p>0].
\]
Nonzero tag scaling preserves it. This is a
prime-researcher refinement of the distinction
between the two ranks. After extraction the rank
is at most 8,192. Rank alone cannot distinguish
zero primes from one. Acquiring the singleton
rows still requires finding their incidences.
XOR of the rows gives the ordinary marker with
its full composite charge.

### Window replay

Use [quadratic_line_radius_lambert_window.py](quadratic_line_radius_lambert_window.py)
with the same one-thread command. On 72 fixed-class
windows the replay visited 665,062 dyadic inputs.
7,691 matched the high interval, 1,566 also the
low word and wheel, and 77 all filters. These
77 were distinct within each window and all
missed the actual trace. The separate six-window
control of all unit classes used 664,722 more
inputs, found 126 joint prefix, suffix and
nontrivial-wheel hits and retained 12 after the
two signs and gcds. Again all 12 missed the trace.

The rank formula passed on all 33 pairwise coprime
miniature batches with total binary rank 108.
There were 120 multi-column rows beyond the first
in the other batches, and four failures of the
unchecked rank formula. Summation first changed
rank in 62 batches. Interpreting the resulting
bits as prime indicators gave a wrong count in
22 batches, with 38 false labels in all. The
initial M4 replay used .73 CPU seconds. The
expanded run used 1.17 CPU seconds, 1.20 wall
seconds and 59,359,232 bytes peak RSS.
