# Coupled bin doubling, the third bit and analytic cell sums

## Protocol · 2026-12-20

Continue the [prefix calculation](prime_norm_half_lottery_prefixes.md)
on the [original packet law](prime_norm_half_lottery_runs.md).
Use \(L=166096399,\ A=2^L,\ M=2^h,\ R=A/M\).
Use the same two proof plans \(h=b=110730997,166096015\)
for the physical application. A vertical class modulo
\(m=2^d\) has \(C=M/m\) suffixes. Keep both branches
and the genuine degree lift. No fitted prime predictor
or large candidate test.

1. Test whether the forward and inverse squared carry
   recurrences together determine the missing constant
   when doubling a bin. Include half-bin and one-integer
   endpoint moves, inverse pairing, actual Taylor terms,
   both parity classes and the displacement of the
   shifted upper bin. Check the previous collision at
   \(M=8,T=1,33\). Require an independent constraint
   after accounting for changes already obtainable from
   the analytic means. If a weighted odd carry remains,
   determine the minimum degree of a universal endpoint
   formula even with arbitrary rational coefficients.
2. For base degree \(T_0=1\bmod4\) and start \(a\)
   in units \(M\), derive the exact pooled diagonal
   change at degree \(8M\), first with arbitrary constants
   and then from the reference high digits. Try using
   a common four-bit word for every cell and start at
   this precision. Test necessity across different low
   targets. At higher precisions try a shorter transversal
   profile and quantify which additional constants must
   still be learned. Require separate results on a single
   tap and the previous complementary stencil, keeping
   the same taps for its children.
3. A universal pointwise primitive might be avoidable
   at a single target. Test actual vertical runs of
   consecutive bins, including rational coefficients,
   coupled inverse substitution, full suffix sums and
   known lower-endpoint constants. Seek a bound for a
   reader after summing the suffix, even if it is never
   correct on any one suffix address. Try a rational
   parametrization of the conic and estimate the degree
   of the resulting binary function on the actual
   interval. Price any guard precision before dismissal.
4. Transfer to physical starts at one genuine degree
   bit near the end using the small-prime screen and
   neighboring witnesses, then separately to the exact
   integer test at a prime. A matrix over a whole cyclic
   extension cannot certify an obstruction on that short
   strip. Keep the charges and assumptions of the prior
   packet model including proof and independent replay.

### Local checks fixed before replay

Use one low-priority M4 thread, seed 180 for any sampling.
At \(h=3,\ldots,9\) use targets 1, 13, 33, 516 and
\(\lfloor(M/2-1)/3\rfloor\), origins \((2,3),(-3,5)\),
depths \(0,\lfloor h/2\rfloor,h-1\), and both branches.
Compare the actual forward and inverse lifts under both
doublings, horizontal shifts by \(M,1\), vertical shifts
by one, and the loss of the odd term. Record failures
of the cheaper control. Test every \(T_0=1\bmod4\)
in \([0,M)\) through \(h=10\) for the third bit and
report the number of distinct calibration words and the
ones for the prescribed odd-depth target. Compute reference
moments from root lifts and use integer degree histograms
for verification.

For the universal endpoint bound enumerate dyadic
\(C=2,\ldots,64\), square precisions one through nine
and single-cell and stencil controls at \(N=8,16,32,64\).
Check by direct finite differences, including both
outcomes at the next degree. For the higher-period
coordinate law take \(h=3,\ldots,9\), targets 1, 5, 13,
77 and all \(3\le s\le h+1\), signed origins and nearby
start shifts, with explicit matrix ranks through \(N=128\).
Reject on a single failure at a claimed precision.

For analytic sums use scaled conics at small dyadic
prefixes with random integral polynomial coefficients
and degrees 1 through 12. Test the Gauss order of the
derivative and the sum over consecutive suffixes,
including normalized combinations with cancellations.
Check a degree fit at real witness columns by direct
cell and integer substitution, including both retained
signs in the small spacing control. Test the final
probability, budget and precision inequalities with
directed rational arithmetic. Label control-only
constructions separately from actual packet identities.

## The two directions of doubling

Use \(a_e(v)=6v^2+(6e-1)v+e,\ g(t)=8t^2+3t\),
\(f_e(v,t)=a_e(v)+g(t)\), and \(p(v)=12v+6e-1\).
Write \(\Phi(t)=a_e^{-1}(T-g(t))\) and \(\Psi=\Phi^{-1}\)
over the 2-adic integers. Their divided differences
are units. Use bins with lower endpoints
\(L_x=Mx-M/2,\ B=My-M/2\), retaining these endpoints
upon doubling. For each \(B\le t<B+M\) take
\(v\in[L_x,L_x+M)\) with \(f_e(v,t)=T\bmod M\).
The matched quantities are
\[
 X=(\Phi(t)-v)/M,\quad Z=(\Psi(v)-t)/M,\quad
 D=-(16t+3)/p(v),\quad \epsilon=X\bmod2.
\]
The forward second height has carry \(X+D\bmod2M\).
The inverse second horizontal input has carry
\(Z+D^{-1}\bmod2M\). Subtracting the two equations
for the degree gives \(Z=-X/D\bmod2M\). These
precisions follow directly since the remaining
quadratic terms after division by \(M\) are multiples
of \(2M\). In particular the inverse low bit equals
\(\epsilon\).

Write \(B_0\) for the sum of squared high carries of
these two inputs in the doubled bin and \(B_1\) for
the same sum when its horizontal lower endpoint is
raised by \(M\). Taking the floor halves gives
\[
 \begin{aligned}
  2B_0&=X^2+(D-1)X+(D-1)^2/2+D\epsilon \pmod{4M},\\
  B_1-B_0&=1-X-D\epsilon \pmod{2M},\\
  B_1+B_0&=X^2+(D-2)X+(D-1)^2/2+1\pmod{2M}.                 \tag{1}
 \end{aligned}
\]
Exactly one of the two carries is even and that is the
one whose floor half decreases on the shift. A change
by \(2M\) of an input carry changes the squared floor
half by a multiple of \(2M\) for \(M\) even. Thus all
three congruences use the actual lift. A move of just
one horizontal integer changes the square by \(1-2q\)
on the unique input landing at the old lower residue
modulo \(2M\), where \(q\) is its old high displacement.
Moving the vertical endpoint one integer replaces the
first term by the next after the upper end.

Substitute \(Z=-X/D,\ D^{-1}\) into the first line.
Its right side becomes exactly \(D^{-2}\) times the
forward right side modulo \(4M\). This holds per matched
address, so coupling the inverse adds only a change of
weight if arbitrary analytic weights were already allowed.
Adding the two endpoint choices does eliminate the odd
term, but gives only the sum of two unknown squares at
the new scale. Their difference still requires
\(\sum D\epsilon\). The [previous primitives](prime_norm_half_lottery_prefixes.md)
pay for the other linear terms. The two orientations
alone do not close a recursion for the absolute square.

## Third-bit answer from four shared constants

Here \(h\ge3,\ T=T_0+Ma,\ T_0=1\bmod4\).
Use centered low \(t,r_e\) at \(T_0\) and set
\(X_e=(\Phi_{T_0,e}(t)-r_e)/M\). For \(\bmod N\)
with \(N=2^s\le2M\), put
\[
 u=x+a-3y,\quad b'=a-3y,\quad
 l=1+1/p(r_e),\quad r=-16t/p(r_e).
\]
The high displacement and its diagonal increment are
\[
             j=X_e-u+l b'+r y,\qquad \delta=2-3l+r .          \tag{2}
\]
These follow by expanding the original degree and
dividing by \(M\), where the remaining quadratic is
zero modulo \(2M\). Use the mask
\(g_N(j)=1_{\{j\bmod4=0,\ j\bmod N<N/2\}}\).
Sum \(g_N(j)+g_N(j+\delta)\) over all addresses and
both branches modulo two, giving \(F_s(u,b',y)\).
This is the [complementary stencil](prime_norm_half_lottery_pool.md).
At \(N=8\) it is exactly the single-cell diagonal
difference at the third bit.

On branch zero the increment is \(2+4r_0\bmod8\),
and on branch one it is \(4r_1\bmod8\). At eight,
\(r y=0\). Toggling the parity of \(b'\) changes the
branch-zero response only on odd \(r_0\), by the
even-displacement indicator. It changes branch one
only on odd \(r_1\), also by that indicator. For
either branch
\[
 \sum_{r_e=\alpha\bmod2} X_e=\alpha\bmod2
\]
by the [restricted exponent sum](prime_norm_half_lottery_pool.md)
and the unit horizontal derivative. Each subset has
even size, so the changes both equal one and cancel.
Therefore the whole result depends on \(u\) alone.

Take \(b'=0\). At \(z=X_e-u\), the branch-zero
contribution on odd \(r_0\) is
\(1+z+\binom{z+1}{5}\) modulo two. On even \(r_0\)
add \(\binom{z+1}{3}\). The branch-one contribution
is zero on even \(r_1\) and
\(1+z+\binom{z+1}{3}\) on odd \(r_1\).
These are eight-entry identities by Lucas's rule.
Define in \(\mathbb F_2\)
\[
 A_j=\sum_t\binom{X_0+1}j,\qquad
 B_j=\sum_{r_0\ {\rm even}}\binom{X_0+1}j+
       \sum_{r_1\ {\rm odd}}\binom{X_1+1}j .
\]
We have \(A_0=B_0=0,\ A_1=B_1=1\).
The two affine contributions cancel. Vandermonde gives
\[
 \boxed{F_3=\binom{-u}4+A_2\binom{-u}3+
        (A_3+1)\binom{-u}2+
        (A_4+B_2)\binom{-u}1 + A_5+B_3.}                     \tag{3}
\]
Thus the four additional bits determine **all** physical
cell and start answers at this precision. For example,
\(A_2=(\sum X_0^2+\sum X_0)/2\bmod2\) and
\(A_3=(\sum X_0^3-\sum X_0)/6\bmod2\).
These need more than the known unweighted analytic mean.

At \(h=3,T_0=1\) the four outputs on \(u=0,1,2,3\)
are 1101, with the next four their complements.
For \(x=2,y=3,\ a=0,4\) this gives one and zero,
resolving the old collision given the reference word.
At \(h=9\) all sixteen four-bit words occur. In
lexicographic order they have first witnesses
\[
   T_0=9,1,57,89,5,29,61,85,13,53,69,21,33,65,81,45 .
\]
Four bits are necessary for a common code describing
these tables when the low target itself is unavailable.
For the prescribed \((M/2-1)/3\) at \(h=3,5,7,9\)
the words were 1101, 0100, 1001, 0111. There is no
extrapolation of these four examples to the prize sizes.
The available direct calibration still visits \(M\)
addresses per branch. One can reuse the resulting four
bits across cells, rows, all slots and both packets
at the same low target.

## Exact degree of a universal endpoint primitive

Here the requirement is pointwise. Allow arbitrary
rational coefficients including powers of two in the
denominator and arbitrary constants depending on a low
residue \(\ell<C=2^c,\ C\ge2\). Seek
\[
       P(\ell+C X)-P(\ell)=g_\ell(X)-g_\ell(0)\pmod{2^p}
                                                               \tag{4}
\]
for every integral \(X\) and \(\ell\). The difference
must be integral. Equivalently \(\Delta_C P(v)\) must
equal the consecutive change of \(g_\ell\) at
\(X=\lfloor v/C\rfloor,\ \ell=v\bmod C\), by telescoping.
The least degree of an integer-valued polynomial giving
that change modulo \(2^p\) is the largest index with
nonzero forward difference at zero modulo \(2^p\).
Indeed the Newton expansion gives a representative and
higher differences kill lower degrees. The map
\(P\mapsto\Delta_C P\) over the rationals is triangular
and onto, lowering nonconstant degree by one. Hence the
least degree in (4) is one more than the change degree
for a nonzero change.

### Squared carries

For \(g_\ell(X)=X^2\), the change is \(1+2\lfloor v/C\rfloor\).
Set \(A(t)=(1+t)^C-t^C=1+B(t)\) and \(L_0=C/2\).
The generating series of forward differences of
\(\binom{\lfloor v/C\rfloor}j\) is \(t^{Cj}/A(t)^j\).
This follows from the ordinary series of the block
sequence by substituting \(z=t/(1+t)\) and dividing
by \(1+t\). For \(0<i<C\) the coefficient of \(t^i\)
in \(B\) has valuation \(c-\nu_2 i\). Thus an index
of cost \(v\) is at most \(v L_0\), with equality only
for \(i=L_0\). In \(1+2t^C/A\) the last term modulo
\(2^p\) is therefore at \(pC/2\) for \(p\ge2\), uniquely
from \((-B)^{p-2}\). At \(p=1\) only the constant
remains. The exact primitive degree is
**\(1+pC/2\)** for \(p\ge2\), and one at the first bit.

As a control the direct square, with no free endpoint
constant, has series \(t^C/A+2t^{2C}/A^2\) and degree
\((p+2-(p\bmod2))L_0\). For the second term let
\(q=p-2\ge0\). In \(A^{-2}\) use
\((-1)^k(k+1)B^k\). At even \(q\) the unique top
index is \(qL_0\). At odd \(q\) it is \((q-1)L_0\).
Indeed \(k=q\) loses a bit in \(k+1\). At \(k=q-1\)
one more expensive factor would occur with even
multiplicity. For \(k\le q-2\) use the stronger
index bound \(i\le L_0+(v-1)L_0/2\) for a factor
of cost \(v\), and at \(k=q-2\) the coefficient
\(k+1\) is even. Where the two series reach the same
degree their leading valuations differ. At \(p=1\)
the second term vanishes.

### Both branches and the genuine next bit

A length-\(n\) binary word of order \(v\) at one
has Newton degree \(n-1-v\). This follows by applying
powers of the consecutive XOR difference, multiplication
by \(1+z\) up to a unit. The last nonzero difference
is constant. A displacement of valuation \(j\) lowers
that degree by \(2^j\) until annihilation. Reflection
and translation preserve degree.

At a matched low pair let the branch-zero variable be
\(X\), so the conjugate branch is \(\kappa_\ell-X\)
for the fixed low residue, by the [branch identity](prime_norm_half_lottery_orbits.md).
At horizontal period through \(4M\), the diagonal
displacements are constant per address. Indeed the
term \(6M X^2\) in the quotient becomes \(6M X\bmod4M\).
The displacements are two and zero modulo four on
the two branches. For \(k\) consecutive taps at stride
four, \(k\) dyadic and \(4k\le n/2\), the mask has
order \(4k-4\) since \(\sum_{i<k}z^{4i}=(1+z)^{4k-4}\).
The diagonal difference on branch zero lowers its
degree by two. Branch one loses at least four.
The pooled response at each residue consequently has
exact degree \(D=n-4k+1\), with leading coefficient one.

Inserting \(X=\lfloor v/C\rfloor\) multiplies a binary
Newton index by \(C\) by Lucas. Coefficients depending
on \(\ell\) add at most \(C-1\), while the top one
is constant. The change in (4) therefore has exact
degree \((D-1)C\). This gives the following sharp
primitive degrees for the original taps.

| Test | Degree |
|---|---:|
| One tap at \(N=8\) | \(4C+1\) |
| \(N/8\) taps at \(N\) | \(NC/2+1\) |
| Same taps at either child of \(N\) | \(3NC/2+1\) |
| One tap at \(4M\) | \((4M-4)C+1\) |

This prices univariate polynomial degree, allowing any
denominators. The degree alone does not lower bound the
size of a factored circuit. The next tests restrict the
inputs to finite ranges at one actual target.

## Row sharing after the first three bits

### Which translations coincide?

The following hold at \(N=2^s\le2M,\ s\ge3\), with
\(u,b',y\) as independent coordinates in (2). For a
subscript specifying a subset, keep only those addresses
and still use both diagonal endpoints.
\[
 \begin{aligned}
 F_s(u+N/2,b',y)&=1+F_s(u,b',y),\\
 \Delta_{b',N/8}F_s&=1+F_{s-1}^{e=1}\quad(s\ge4),\\
 \Delta_{y,N/64}F_s&=F_{s-1}^{t\ {\rm odd}}\quad(s\ge6).
 \end{aligned}                                                \tag{5}
\]
On the last two lines the difference is XOR. In particular
\(N/4\) and \(\max(1,N/32)\) are periods in \(b'\) and
\(y\) respectively.

The first identity follows from the [pooled word](prime_norm_half_lottery_pool.md).
For a quarter shift of an individual mask, a negative
step gives exactly the shorter mask upon taking the
difference. A positive step also adds the low test
\(1_{4\mid j}\). A half step gives just that low test.
In a pair of diagonal endpoints the two extra tests
cancel on branch one. On branch zero their sum is the
even-displacement indicator. In the \(b'\) difference,
branch zero has a half step only at odd \(r_0\), giving
one by its restricted exponent sum. Branch one has
quarter steps. For the last line of (5), odd \(t\) give
quarter steps, \(t=2\bmod4\) a half step. On branch
zero the extra indicator comes from \(t=1,2\bmod4\).
The corresponding \(r_0\) are two and three modulo
four. Their restricted sums have the same parity.
Indeed summing the quotient in each residue class
uses the centered permutations of the remaining digits.
The two starting degrees are \(f_0(2,1)=33\) and
\(f_0(3,2)=89\), whose difference divided by four is
even, and the remaining linear terms differ by an even
number after summation. This proves (5). For the small
periods the direct period in \(y\) follows from
\(16\mid r\) and, at \(N=32\), the even restricted
sum for odd \(t\) on branch zero.

### A compression and its scope

At fixed \(y\), group each branch by its slope \(l\)
modulo \(N\). The contribution to the horizontal profile
is a shift by \(l b'\) of the group's mask at \(b'=0\).
For variable \(y\) there is a local shear. Fix the
horizontal residue \(r_e\bmod2^k\) with
\(k=\max(0,\lceil(s-5)/2\rceil)\). At a representative
of that block put \(p=p(r_e),\ Y_0=16t+3\), and
\[
                   \alpha=-4p^2/(3Y_0)-16t .
\]
Then \(r=\alpha l+\beta\bmod N\) throughout that block,
using the same \(\beta\). Indeed for horizontal change
\(z\) and corresponding vertical change \(w\), write
\(p'=p+12z\). Direct subtraction gives
\[
 \Delta r-\alpha\Delta l=-16(w+pz/Y_0)/p',\qquad
 Y_0w+pz=-6z^2-8w^2\bmod M.
\]
As \(\nu_2z=\nu_2w\) for a nontrivial change, the
residual vanishes modulo \(N\) by \(2k+5\ge s\).
Use the fixed-height table at \(b'+\alpha y,u-\beta y\)
within each block. This saves the extra height dimension
in that representation.

One can price an arbitrary shifted-profile table exactly.
Let \(W\) be a dyadic remaining width in the ring with
\(\tau=1+z,\ \tau^W=0\). Take slopes \(j l_0\) with
\(0\le j<N/l_0\), \(l_0\mid N\) dyadic. Give each slope
an arbitrary input word of width \(W\) and record the
sums after shifting by \(j l_0 b'\) at all \(b'\).
The binary rank is
\[
  \mathcal R(N,W,l_0)=
   \sum_{i=0}^{N/l_0-1}
     \max\left(0,W-l_0\sum_{q=1}^i 2^{\nu_2 q}\right).          \tag{6}
\]
Replace the monomial rows of the Vandermonde matrix
on \(z^{j l_0}\) by the successive Newton polynomials
\(\prod_{r<i}(X-z^{r l_0})\). The diagonal pivot
has the indicated order. Every entry to its right
has at least that order because \(i\) consecutive
positive gaps contain at least \(\lfloor i/2^j\rfloor\)
multiples of each \(2^j\). Thus column elimination
over the power-series ring diagonalizes it, and
truncation proves (6).

For example on branch zero at fixed height the paired
mask has order \(N/2-2\). If only two low histogram
coefficients at each slope are fixed, arbitrary remaining
histogram changes give the full ideal of order \(N/2\).
This uses \(W=N/2,\ l_0=4\). Keeping all previous
per-slope answers permits changes of order \(N/4+2\)
in the histogram, giving \(W=N/4\) in this example.
At \(N=128\) the two ranks are 320 and 96. These
are ranks for free input histograms. Physical inputs
obey extra relations.

### Actual rows at a fixed start, even after independent realignment

Fix \(a\) and use the horizontal coordinate \(x\).
Each address shifts its word for the next ordinary
\(y\) by \(D=-(16t+3)/p(r_e)\). Write \(\Delta\)
for this forward row difference. The horizontal
polynomial of the paired mask on branch zero begins
at order \(N/2-2\). The multiplier
\((1+z^D)^j/\tau^j=1+j\tau+O(\tau^2)\) is common
to that order since \(D=3\bmod4\). The summed
address exponent is odd. Branch one starts at least
two orders later before summation. Thus
\[
         \operatorname{ord}_\tau\Delta^j F_s
                 =\min(N,N/2-1+j).
\]
The first \(N/2+1\) ordinary rows have exactly that
rank. At \(N=R/16\) all these row segments, including
the horizontal taps, fit in the actual interior from
\(x=y=2\). No variation of the target is required.

Even aligning each row by a separately chosen shift
and reflection cannot make the rank small. We give
the details since an ordinary shift-table bound would
not justify this conclusion. Divide each original row
polynomial by \(\tau^{N/2-1}\) to obtain a unit \(W_y\)
modulo \(\tau^K,\ K=N/2+1\). Write \(*\) for substitution
\(z\mapsto z^{-1}\) and \(Q_y=W_y W_y^*\).
Shifting multiplies \(W_y\) by a power of \(z\), reversal
takes it to a power times \(W_y^*\), and complementing
adds \(\tau^{K-1}\). All preserve \(Q_y\), the last
because the cross terms cancel at constant coefficient
one. If the modified rows have rank \(r_*\), expand their
products in a basis. Diagonal products and symmetric
off-diagonal products give rank at most \(r_*(r_*+1)/2\)
for the \(Q_y\).

For the proof choose the particular shear \(x=u-a+3y\).
The step becomes \(D-3\). On branch zero it is divisible
by four. On branch one it is two modulo four. In the
odd-\(r_1\) subset \(D=5\bmod8\), the paired mask
starts at \(N/2\), and summing its shifted copies adds
exactly one order by the restricted exponent sum.
Even \(r_1\) starts at least four orders later.
Consequently \(\Delta^j W_y\) has order \(2j+2\)
for \(j\ge2\) until truncation. The branch-zero lower
bound is \(4j-1\). At \(j=1\) the two possible leading
coefficients at order four cancel, since branch zero
then uses odd \(r_0\) and both restricted sums are odd.
So the order is at least five there. For \(j\ge3\)
the next coefficient after the leading term is independent
of \(j\), since \(D-3=2\bmod8\) on the leading subset.
These statements also give rank at least \(N/4-1\)
for the aligned ordinary rows by using \(j=0\) and
\(2\le j<N/4\).

Now take \(3\le j\le N/4-2\). At the initial row let
\[
  V_j=(\Delta^j W)/W=\tau^{2j+2}(1+\gamma\tau+\cdots).
\]
The coefficient \(\gamma\) is independent of \(j\).
Using \(\tau^*=\tau/(1+\tau)\), the coefficient of
\(\tau^{2j+4}\) in \(V_j+V_j^*\) is \(j+1+\gamma\bmod2\)
and all earlier ones vanish. In the product difference
\(\Delta^j Q\) the terms with both orders positive are
indexed by pairs \(a_1,a_2\) whose bitwise OR is \(j\).
This follows by expanding each binary-power shift on a
product. Their orders are at least \(2j+4\), and terms
meeting equality cancel with the exchanged pair since
the leading coefficients agree. The two terms containing
order zero give \(Q(V_j+V_j^*)\). For one parity of
\(j\) we obtain exact distinct orders, so
\[
                 r_*(r_*+1)/2\ge N/8-2 .                     \tag{7}
\]
At the two physical even \(s=55365398,380\), integer
rounding gives rank at least \(2^{27682698}\) or
\(2^{189}\), even after these separate row choices.
This applies to the stencil and linear sharing of complete
rows. A single common unknown scalar could avoid it.

## A finite-range bound after summing the entire suffix

A pointwise degree bound can be evaded if only the
answer after summation matters. We next allow the
per-address expression to be wrong at **every** address,
arbitrary rational coefficients and a constant chosen
after the target and horizontal column are known.
The estimate is for the following specific representation
on a consecutive run of vertical bins
\[
   U(y)=u_0+\sum_{j=0}^{C-1} R(j+C y),\qquad C=2^c.             \tag{8}
\]
A factor \(1/C\), weights fixed across bins, and a
constant for each low residue can all be absorbed into
the coefficients. A whole bin has \(C=M\). One low
prefix has \(C=M/m\). Equal-length contributions from
different prefixes can be included as translated charts.
The coefficients must be common on the run. We will
bound the degree of the binary output even if integrality
is imposed only at the sampled bins. We also price a
nonintegral intermediate when only a final parity is
needed.

### An elementary observation on integral samples

For a convergent 2-adic power series \(P=\sum a_i n^i\)
write \(J_\lambda(P)\) for the **last** index maximizing
\(|a_i|_2\,2^{\lambda i}\), and \(\|P\|_\lambda\) for
that maximum. We use radii \(0\le\lambda<1\) on which
the series converge. The last indices add on products
by the ultrametric inequality. Indices are monotone
in \(\lambda\) by comparing the two maxima.

Let \(J=J_0(P)\). If at least \(J+1\) consecutive
values are integral then the binary Newton degree of
those values and the whole continuation is at most
\(J\). Translate the first sample to zero, which
preserves \(J\) by triangular substitution and its
inverse. The difference \(\Delta^J P(0)\) is \(J!\)
times the leading coefficient plus contributions
from higher degrees, each divisible by \(J!\) and
strictly smaller in norm after that division. Thus
the minimum coefficient valuation is at least
\(-\nu_2(J!)\). For \(j>J\) the Newton coefficient
is divisible by
\(2^{1+\nu_2(j!)-\nu_2(J!)}\). This proof requires
no bound on the denominators in the original formula.

There is a consequence for a total over \(2^w\) bins
even when only that total is needed. For \(J<2^w\)
the valuation of the integral sum is at least
\[
                w-\lfloor\log_2(J+1)\rfloor .                \tag{9}
\]
Indeed the multiplier of the \(j\)-th difference
is \(\binom{2^w}{j+1}\) of valuation \(w-\nu_2(j+1)\).
For \(j\le J\) this suffices. For \(j>J\), the
extra valuation above pays for any increase in the
logarithm, since \(j!/J!\) contains at least
\(\lfloor(j-J)/2\rfloor\) factors two. If \(2^g U(y)\)
is integral on the run and \(\sum_y U(y)\) is an odd
integer, (9) forces
\[
                   g+\lfloor\log_2(J+1)\rfloor\ge w.          \tag{10}
\]
Here \(g\) is an actual denominator allowance for the
bin values before the final sum. A large degree or a
sufficiently precise fractional computation can escape
this test. A constant already encoding the answer
divided by the entire run length meets the guard cost.

### Averaging does not create a high index for free

Assume \(R'\ne0\) and \(J_{1/2}(R')\le D\).
Then for arbitrary \(u_0\) in (8)
\[
                       J_0(U)\le 2D+16 .                     \tag{11}
\]
A constant \(R\) is immediate. Normalize \(R\)
so \(\|R'\|_0=1\), absorbing this scaling back at the
end. Write \(R'=\sum a_i n^i\). At \(i>D\),
\(\nu_2 a_i\ge(i-D)/2\) by the radius-\(\sqrt2\)
bound. Put \(B(x)=C^{-1}\sum_{j<C}R(x+j)\).
Every average of integer powers of \(j\) has valuation
at least minus one by the [finite mean formula](prime_norm_half_lottery_prefixes.md).
Hence the coefficient of \(x^l,\ l\ge1\) in \(B\)
has valuation at least
\[
           \max(0,(l-1-D)/2)-1-\nu_2 l.
\]
This follows by expanding \(B'\) and then dividing by
\(l\). It is strictly positive above \(2D+16\).

At least one nonconstant coefficient of \(B\) has
valuation at most zero. For \(C=1\) this follows from
the derivative. Otherwise telescope to obtain
\[
 B(x+1)-B(x)=\frac{R(x+C)-R(x)}C.
\]
The first Taylor term is \(R'(x)\). For order \(j>1\)
the norm is at most \(2^{-(j-1)c+\nu_2 j}\), since
the derivative coefficients are integral. If \(c=1\)
the second term can tie, but modulo two it involves
a derivative of \(R'\) and has lower degree than the
last unit coefficient of \(R'\). Thus the difference
has norm one in every case. Finally substitute \(x=Cy\).
Higher powers lose at least as much precision as the
nonconstant witness term. Restoring the common scale
and adding an arbitrary constant cannot raise the last
index beyond (11). This is a bound on the sum itself.

### One polynomial on the actual conic

Take \(R(n)=P(n,Y(n))\) of total degree \(r\) with
arbitrary rational coefficients. The scaled \(Y\)
is the root used in the [prefix means](prime_norm_half_lottery_prefixes.md).
Use a 2-adic base point \((v_0,t_0)\) with
\(f_e(v_0,t_0)=T\), put \(v=v_0+m z,\ t=t_0+m n\)
and \(p=12v_0+6e-1,\ q=16t_0+3\). A constant
displacement of the root origin is immaterial.
The secant parametrization is
\[
   k=(-p-2m u)/q,\quad B_0=3+4k^2,\quad
   z=u/B_0,\quad n=k u/B_0 .
\]
Substitution gives \(pz+qn+m(6z^2+8n^2)=0\).
For \(0\le\lambda<1\) the variables \(n\) and \(u\)
are related by an invertible series with the linear
term strictly dominant and unit derivative. Indeed the
coefficients of \(z(n)\) at degree \(i\ge1\) have
valuation at least \((d+1)(i-1)\), the first is a
unit, and \(u=z(3+4(n/z)^2)\). This also verifies
the inverse map at the origin. Thus substitution
preserves Gauss index at these radii by reducing the
dominant linear term, and differentiation introduces
only an extra unit from the change of variable.

The restriction becomes \(A(u)/B_0(u)^r\) with
\(\deg A\le2r\). On differentiating, the numerator
\(A'B_0-r A B_0'\) has degree at most \(2r\), since
the possible top terms cancel. The denominator has
Gauss index zero. Consequently \(D=2r\) suffices in
(11). In particular an odd number of nonzero outputs
on a dyadic run of \(2^w\) integral answers requires
\[
                       4r+16\ge 2^w-1 .                      \tag{12}
\]
No assumption about independence of the low roots
or correct values at individual summands is used.

### Several shifted charts with cancellation

For clarity, a polynomial bound also holds for sums
of \(k\) radical terms, without a separation assumption
on their shifts. This covers sums of shifted forward and
inverse chart polynomials in (8), each of degree at most
\(r\). After differentiating, reduce squares and combine
terms to write \(F=R'\) as a sum of
\[
                  f_i=p_i(n)\sqrt{q_i(n)}/q_i(n)^{a_i},
       \quad \deg p_i\le r,\quad \deg q_i\le2,\quad a_i=0,1 .
\]
Allow \(q_i=1\) for the polynomial part. The conic
radicals are from \(1+24(T-g)\) and \(9+32(T-a_e)\).
On the scaled integral translates their chosen roots
are analytic units through every \(\lambda<1\), by
the implicit coefficient bounds and their odd constant
terms. Use the actual number of terms including the
polynomial part. If needed select a linearly independent
subfamily over the constants and absorb the scalar
coefficients into the \(p_i\). No independence of the
quadratics as square classes is required.

Here is an explicit conservative bound, from a
prime-researcher's Wronskian calculation. Put
\[
 D_0=kr+2k^2,\qquad B_1=kr+4k^2,\qquad
 L_1=k+\lceil\log_2(B_1+1)\rceil .
\]
Then
\[
                 J_{1/2}(F)\le k(D_0+1+2kL_1).               \tag{13}
\]
Use \(W_j=\operatorname{Wr}(f_1,\ldots,f_j)\) and
\(V_j=\operatorname{Wr}(f_1,\ldots,f_{j-1},F)\), with
\(W_0=1\). These do not vanish by linear independence
in characteristic zero. We have \(V_1=F,\ V_k=W_k\).
The two-column determinant identity for Wronskians gives
\[
           U_j=V_j'W_j-V_jW_j'=W_{j-1}V_{j+1}.
\]
After factoring \(\sqrt{q_i}/q_i^{a_i+j-1}\) in each
column of \(W_j\), the determinant is polynomial of
degree at most \(jr+2j(j-1)\). This follows by
differentiating once at a time, raising numerator
degree by at most one and denominator exponent by
one. The removed factors have index zero. For \(V_j\)
expand the last column and clear the remaining radical
denominators. The result up to analytic units is a
sum of at most \(k\) radicals with numerator degrees
at most \(B_1\). Its nonzero field norm over
\(\mathbb Q_2(n)\) is polynomial of degree at most
\(2^k(B_1+1)\). Each sign conjugate has pole order
at infinity at most \(B_1+1\), and the sum is integral
over the polynomial ring. All conjugates are analytic
on the disk. Additivity of index therefore bounds
\(J_\lambda(V_j)\) by the same number.

Choose an irrational \(\lambda_0\) between \(1/2\)
and \(1/2+1/(2k)\), and
\(\lambda_j=\lambda_0+j/(2k)\) through \(j=k-1\).
At \(\lambda_j\) let \(m_j=J(V_j)-J(W_j)\), with both
indices at that radius. If zero, the preceding index
of \(V_j\) is already bounded by \(D_0\). Otherwise
\(\nu_2 m_j\le L_1\). Each dominant monomial is unique.
Dividing by it and using a geometric series gives a
Laurent expansion of \(V_j/W_j\) near this radius.
Its dominant term differentiates to a distinct
coefficient, so with \(\varphi_\lambda(G)=\log_2\|G\|_\lambda\)
\[
 \varphi_{\lambda_j}(U_j)\ge
 \varphi_{\lambda_j}(V_j)+\varphi_{\lambda_j}(W_j)
                     -\lambda_j-L_1 .
\]
At the preceding radius the derivative norm gives the
reverse upper inequality without \(L_1\). Subtract and
use convexity of each log norm, whose slope at the
chosen radii is its Gauss index. Dropping a nonnegative
term gives
\[
 J_{\lambda_{j-1}}(V_j)\le
 J_{\lambda_j}(V_{j+1})+J_{\lambda_j}(W_{j-1})+1+2kL_1 .
\]
Iterating to the stopping case or \(V_k\) proves (13).
Thus even closely cancelling sums with high-precision
coefficients have an explicit bound for (8). The
number of terms must include all distinct radical
contributions after expansion. Arbitrary nonanalytic
bin-dependent cuts lie outside this representation.

## A long run on an actual screened draw

For the physical contrast with (8), choose
\[
 S=2^{2L-64},\qquad N_*=2^{52},\qquad W=R/2^{124}.
\]
Thus \(\log_2 W=55365278\) or 260. In slot zero over
all 1,024 rows of a packet use the neighboring labels
of degrees \(T'=T_{j0}-(2i+\sigma)S\),
\(1\le i\le N_*,\ \sigma=0,1\).
The [witness proof](prime_norm_half_lottery_pool.md)
allows this new spacing. The largest downward shift
is less than \(A^2/1024\), so the same label range
and marginal constants apply. Also \(S/M\mid J\)
for the slope-word length \(J=2^{2L-57-b}\), and
\(2S\mid F=2^{2L-17}\) for the slot step.

Under Dirichlet GRH use \(p_-=1.30288\cdot10^{-8}\),
\(p_+=1.30289\cdot10^{-8}\),
\(a_Z=\lfloor(2L-21-b)/2\rfloor-110\). At fixed sign
the [two-moment estimate](prime_norm_half_lottery_orbits.md)
with the new supply is
\[
 \mu=1024N_*p_-,\qquad
 1+\eta=\frac{p_+/N_*+
  18\cdot1.12(1+2^{-190})/(a_Z\log 2)^2+
  1023[p_+^2(1+106.325/N_*)+2^{-200}]}{1024p_-^2}.
\]
Indeed the gap step in start units remains a power
of two. The [balanced occupancy](prime_norm_half_lottery_euler.md)
bound on the same-row product works for every supply,
and the extra cross-row ratio still costs \(106.325/N_*\).
This uses no independence of labels within a packet.

For a prime witness require \(|v|,|t|>8WM\).
The loss per label before conditioning on primality
is at most
\[
       4(16W+1)M\cdot3R/K <2^{30}W/R=2^{-94},
           \qquad K=MR^2/2^{21}.
\]
Choose the small coordinate and branch. The other
coordinate is determined modulo \(M\) and has at most
\(3R\) possible lifts. Each site fixes at most one
start. Throughout a folded neighborhood of radius
\(W\) in either cell coordinate, both ordinary
coordinates are within \((W+1)M\) of some independent
reflections. The degree change is less than \(2^6 AMW\)
by expanding the two quadratics with \(|v|,|t|<A\),
including the linear terms and any branch change.
This is far below \(S\) and the margin from the actual
target is at least \(2S\). The whole neighborhood lies
in the expanded disk of the witness row at every slot.
A second congruent site of that row would have the exact
same degree \(T'\), ruled out by the one-site identity.

Another row could interfere only if its row gap times
the odd random slope lies within \(2^7 AW\) of zero
modulo \(S/M\). The gap has valuation at most nine.
The product is uniform in the corresponding class
and the endpoints are aligned, giving probability
at most \(2^8 AWM/S=2^{-52}\). Fewer than \(2^{19}\)
row pairs cost below \(2^{-33}\). Use the [screen result](prime_norm_half_lottery_prefixes.md)
to choose any one retained slot per row with joint
screen exception below \(2^{-70}\). Slot differences
are multiples of \(2S\), so these are common residue
answers. Use one copy per row.

Cantelli at \(\mu/16\) per sign and Markov at \(\mu/32\)
for the axis losses give probability at least
\[
       1-\frac{2\eta}{\eta+(15/16)^2}
           -64\cdot2^{-94}/p_- -2^{-33}-2^{-70}.
\]
This exceeds **.95827 or .92543** per packet. More than
\(2^{30}\) witnesses of each sign remain. Pick the
absolute horizontal cell of any witness and start a
run at its absolute vertical cell, moving outward
through \(W\) consecutive heights. Even after summing
all vertical addresses, the branches, the reflected
coordinates and the chosen packet rows, the column
has one hit at its first position and zero in the
rest, both for the parent test at \(S\) and its
assigned child at \(2S\). A positive diagonal second
tap moves horizontally off the only site and stays
in the checked neighborhood. The same conclusion holds
with that tap. The next bit of this intermediate test
thus survives the complete suffix sum.

A length-\(W\) word with one hit has binary Newton
degree \(W-1\), since all binomial coefficients in
row \(W-1\) are odd. For a **single** conic polynomial
reader (8), even an answer with the right parity only
after summing these \(W\) integral bins requires
\(r\ge(W-17)/4\) by (12). For a sum of up to 2,048
terms as in (13), each of degree at most \(2^{64}\),
the index upper in (11) is below \(2^{88}\).
These are deliberately large cutoffs for this test.
The exact cap in the code has
\(\lfloor\log_2(J_{\rm cap}+1)\rfloor=87\).
An odd total with arbitrary **fractional** bin values
requires at least 55,365,191 or 173 guard bits by (10).
Those bit lengths are feasible in principle. They
show where a different computation could still work.

### The exact integer endpoint

For every actual prime label the [divisor identity](prime_norm_half_lottery_strands.md)
gives a single signed site, without GRH. The same
axis estimate over fewer than \(2^{26}\) actual positions
in the two packets costs below \(2^{-68}\) before
conditioning on a discovery. Outside that exception any
prime has a folded horizontal cell with a length-\(W\)
run **inward** from its vertical cell. All the central
bins lie in that site's disk, since moving the vertical
bin toward zero decreases its minimum degree. The
exact integer count has one hit on this run as well.
So any purported integral bin reader of the form (8)
which is correct on all such columns must also pass
(12) or its multi-chart version at the actual endpoint.
For the complete rectangular range of \(2R\) consecutive
heights from \(-R\) to \(R-1\) no axis estimate is
needed for an exact integer count, since every site
has \(|t|<0.7A\).

These statements address common analytic formulas on
a run, including a constant per column. They do not
impose correctness on every subrun of a computation
that only needs a global answer. Branching on the
real boundary, a changing chart for each bin, a
nonanalytic cut, or a fractional aggregate must be
priced separately. The intermediate witnesses are
excluded by final integer substitution and have no
credit as discoveries.

## Additional test after the finite-window controls

The guard bound (10) lets fractional intermediate sums
escape. Try to remove this gap on the start axis when
the recovered scalar is a polynomial in the start plus
one common weighted mean of full roots. Allow arbitrary
rational coefficients and integration only at the very
end. Use the actual screen stride. Test the normalized
matrix of mixed binomial moments of the vertical digit
and the reciprocal quadratic. At dyadic width \(k\)
predict that multiplication by \(k\) gives an integral
invertible matrix modulo two, including for a polynomial
shift in the Taylor index. Derive the implied maximum
binary degree over screened starts. A bound only at a
single low-degree input will not suffice.

Use complete consecutive vertical intervals with lengths
\(2^w,\ w=1,\ldots,8\), all dyadic degrees \(k\le
\min(16,2^w)\), two signed origins, forward and reversed
vertical steps and exponents 0, 1 and 7 in the extra
reciprocal weight. Compare to explicit binary matrix
products and test cancellation by choosing a weight
orthogonal to the first \(k-1\) reciprocal powers.
Check the Taylor bound by a separate direct root sum
at consecutive starts with removed common denominator,
including a subtracted polynomial. Verify the first
unused inert prime by trial division and the forced-zero
argument on small screened examples. Reject an alleged
bound after a single failure in its claimed range.

### Stronger test after the single-weight replay

The first 1,224 matrices and 768 direct sums passed.
The final twelve words all had degree one. That control
leaves open later Taylor cancellations. Allow polynomial
weights in the start, different polynomials on whole
low residue classes and an inverse chart in the same
answer. Test a stronger statement about the raw moment
sequence, before applying the half-power coefficients.
After normalization at its **first block** the sequence
should stay integral, even under severe cancellations.
Modulo two the sequence should obey the recurrence
with characteristic polynomial
\(Z^{D_I}(Z-1)^{D_F}\) for the respective dimension
bounds below. A single delayed smaller valuation or a
wrong recurrence rejects this claim.

Use both orientations on the same small panel, with
one or two low classes, internal widths 1, 2, 4, and
one, two or three derivative layers. Include the case
where the width fills the available interval and the
case with four times as much support. In the enlarged
derivative space fit the first raw moments to zero up
to the last possible pivot with exact linear algebra.
Check the next two blocks. Separately use direct roots
at 64 starts and polynomials of start degree 1, 2, 3
with the first Taylor terms subtracted. Exercise the
inverse chart on odd steps at depth zero, where the
higher coefficients have the weakest bound. Keep the
same rejection rule.

Also test the effect of several starts used together in
a formula. Add offsets 0 and 3 together at \(h=14\)
on the smaller panels of internal width 1 or 2, through
two derivative layers. Predict a doubling of each
component of the recurrence order. Include a control
at \(h=\log_2(\text{classes}\cdot\text{width})\)
with a threefold allowance on the order for the tail
of the translated series. Fit only at the original
dimension without this allowance, and follow at least
two more blocks of the enlarged recurrence.

## A degree bound on the start after all sums and divisions

The calculation grew out of independent mixed-moment
and derivative checks by the two prime-researcher agents.
It applies even if every intermediate value is fractional.
It permits both directions, polynomial weights in the
start and several neighboring starts in a common answer.

### Inputs and conclusion

Let the sampled start be \(a\), the target increment
\(2^h b a\) with \(b\) odd, and \(\eta=24\cdot2^h b\).
Allow a polynomial \(P(a)\) of degree at most \(p\ge0\)
and at most one interval in each of the following two
directions. The table lists the base quadratic, chosen
square root at \(a=0\), multiplier \(\sigma\) and
\(s_0=\nu_2(24\sigma)\).

| Direction | \(q\) | root | \(\sigma\) | \(s_0\) |
|---|---|---|---:|---:|
| Forward | \(1+24(T_c-g(t))\) | \(12\Phi_0(t)-1\) | 1 | 3 |
| Inverse | \(9+32(T_c-a_e(v))\) | \(16\Psi_e(v)+3\) | \(4/3\) | 5 |

In either direction let the coordinate be
\(t_0+2^d u n\) or \(v_0+2^d u n\) with \(u\) odd,
possibly negative. Take \(0\le n<CV\) with \(C,V\)
powers of two. The two directions may have different
intervals and parameters. In one direction allow \(s\)
distinct offsets \(\alpha\in\mathbb Z_2\). Its input is
\[
  \sum_{\alpha}\left\langle Q_\alpha(n,a)
        \sqrt{q(n)+\eta\sigma(a+\alpha)}\right\rangle .        \tag{14}
\]
Take the coherent root on the indicated branch, and
let brackets denote an average. Constants absorb the
interval length for ordinary sums. We allow a different
polynomial at each residue \(n=c+C y\), of degree
less than \(k\) in \(y\) and at most \(m\) in \(a\).
Use a common upper \(m\) for both directions. All
coefficients may be arbitrary 2-adic numbers fixed
on the start run. This also covers both forward
branches by conjugacy. For the inverse fix \(e\) on
its interval. A different interval for the other
inverse branch needs a separate argument.

For each direction set
\[
  B=\min(V,2^{\lceil\log_2(k+2m)\rceil}),\qquad
  K_*=CB,\qquad H=h-d-\log_2K_*,\qquad R_0=s(m+1).
\]
Interpolate a weight on \(V\) points when the degree
allowance reaches \(V\). For \(s=1\) absorb the offset
into the base and take \(D=R_0 K_*\) with no condition
on \(H\). For \(s>1\) require \(H\ge0\), and use
\[
 D=R_0 K_*\quad\text{if }H\ge1+\operatorname{bitlength}(R_0),
 \qquad D=3R_0 K_*\quad\text{otherwise}.
\]
An absent direction contributes zero. Write \(D_F,D_I\)
for the two bounds and \(M_*=p+D_F+D_I\).
For the scalar \(G=P+\sum (14)\), when nonconstant,
\[
 \boxed{\displaystyle
 J_0(G)\le M_*+
 \left\lfloor\frac{\max(0,\lfloor\log_2(M_*+1)\rfloor-1)}
                         {h+1}\right\rfloor .}                \tag{15}
\]
It suffices for the **final** scalar to be integral
on one more consecutive start than this bound. Its
parity then has binary Newton degree at most (15).
In the original single-weight test this gives
\(M_*=p+B\) for one forward interval with \(C=1,m=0\).
The degree bound is independent of vertical depth
and of the size of the coefficient denominators
in that case.

### The mixed Pascal pairing

First let \(U\) be any 2-adic isometry, \(W\) an
odd weight whose changes at a gap \(z\) have valuation
at least \(\nu_2 z+2\). For dyadic \(B\le V\) put
\[
 L_j=B\left\langle A(y)W(y)\binom{U(y)}j\right\rangle_{y<V},
 \qquad A(y)=\sum_{i<B} a_i\binom yi,\quad a_i\in\mathbb Z_2 .
\]
For \(0\le j<B\) these values are integral, with
\[
 L_j\equiv\sum_{y<B} A(y)\binom{U(y)}j\pmod2.                 \tag{16}
\]
For a proof, double the interval from \(2^a\) to
\(2^{a+1}\), starting at \(a=\ell=\log_2 B\).
The correction is a sum of changes at gap \(2^a\)
divided by \(2^{a-\ell+1}\). For \(B>1\) in either
binomial, Vandermonde leaves just the index \(B/2\)
after this division modulo two. Indeed for a change
\(2^a\) times an odd number and \(0<i<B\) the
valuation of its \(i\)-th binomial is \(a-\nu_2 i\).
The product of both changes disappears, as does the
weight change. For the basis element \(i\) the two
remaining summands at each \(y\) are
\[
 \binom y{i-B/2}\binom{U(y)}j+
 \binom yi\binom{U(y)}{j-B/2},
\]
with negative lower indices zero. These repeat modulo
\(B\). Within that period pair \(y,y+B/2\). Each upper
argument toggles its top digit, so the two extra
products cancel. At \(B=1\) only the weight changes.
This proves (16). Its matrix on the \(a_i\) is the
transpose of the first \(B\) Pascal rows times a row
permutation of those rows. Both factors are invertible
over the binary field.

Two further consequences will be used. For \(0\le i<B\)
and \(\epsilon=1_{\{V\ge2B\}}\) we have
\[
  2L_{B+i}\equiv\epsilon L_i\pmod2,\qquad
  \nu_2 L_j\ge-\lfloor\log_2(1+j/B)\rfloor\quad(j\ge0).       \tag{17}
\]
The first follows by applying (16) at \(2B\) and
pairing \(y,y+B\), or directly for \(V=B\). For the
second take the least dyadic \(B'>j\) when \(j\ge B\).
If \(V<B'\), the trivial loss \(\log_2(V/B)\) suffices.
Otherwise (16) at \(B'\) costs \(\log_2(B'/B)\).
If \(j<B'-B\) we gain one bit, since in the order
\(z=U(y)\bmod B'\) the parity of \(A(y)\) depends only
on \(z\bmod B\). At least one bit above that residue
is absent in \(j\), so the two values differing in
that bit give identical summands. This proves (17).

### Recombining the low classes

Write \(U(n)=(q(n)^{-1}-q(0)^{-1})/\lambda\) with
\(\lambda=2^{d+s_0}\). This is an isometry by subtraction
of the two quadratics, since their divided differences
before scaling are odd. The weights that occur below
are a coherent root times integer powers of \(q\).
They are odd and obey the change bound of (16) by
the factors 12 or 16 on the inverse functions.

For \(A\) piecewise of degree below \(B\), normalized
so the smallest binomial coefficient valuation over
all classes is zero, form
\[
 L(x)=K_*\left\langle A(n)W(n)(1+x)^{U(n)}\right\rangle .
\]
Give a coefficient of \(x^j\) price
\(\nu_2([x^j]L)+\rho j\), where
\(\rho=3/(2K_*)\). We claim its minimum lies in
\([0,K_*-1]\) and is between zero and
\(\theta=3(1-1/K_*)/2\).

First, for \(C=1\) a unit exists below \(B\) by
(16). By (17), a coefficient of valuation minus one at
\(B+i\) has a unit at \(i\) and loses by half a bit.
An integral coefficient there costs at least \(3/2\).
For \(j\ge2B\) the price is at least two by (17).
For general \(C\) set \(u_c=U(c)\bmod C\) in
\([0,C)\), \(U_c(y)=(U(c+C y)-u_c)/C\) and
\(Y=(1+x)^C-1\). Then exactly
\[
 L(x)=\sum_{c<C}(1+x)^{u_c} L_c(Y)
     =\sum_{i<C}x^i M_i(Y).
\]
Each \(L_c\) is the preceding single-class series,
with internal normalization \(B\). The \(M_i\) are
an invertible Pascal transform, since the \(u_c\)
permute the classes. They preserve (17) with the
same \(\epsilon\), and some low coefficient is a unit.
The unique cheapest term in \(Y\) is \(x^C\).
At \(0<j<C\) its coefficient costs
\(\log_2 C-\nu_2 j+\rho j>\rho C\).
Consequently the effective price per degree in \(Y\)
is \(3/(2B)\). A high coefficient of valuation minus
one again loses to the unit at its own lower index.
The leading powers \(i+Cj\) for the remaining choices
are distinct, giving the claim even for \(B=1\).
Using the unmodified first-\(K_*\) pairing directly
on arbitrary piecewise constants could fail. For
\(U=n,C=2,B=1,V=2\) and the even-class indicator,
the scaled mean at \(j=1\) is odd while the sum over
the first two inputs vanishes.

The other series needed is \(D(x)=K_*\log(1+x)\).
Its coefficient price at \(j\ge1\) equals
\(\log_2K_*-\nu_2 j+\rho j\). It is uniquely minimized
at \(j=K_*\), with price \(3/2\). The prices of
products add, since the last minimizing indices add.
In particular \(D(x)^l L(x)\) has its cheapest
indices in \([lK_*,(l+1)K_*)\). This isolates the
different derivatives even when their prices tie.

### Polynomial starts and translated roots

Put \(\tau=\eta\sigma,\ \beta=m+1/2,\ r_0=p+1\).
If \(R_\alpha=q+\tau(a+\alpha)\), replace \(a\) by
\((R_\alpha-q-\tau\alpha)/\tau\) in every polynomial
weight. Use
\[
 \frac{\partial_\alpha^j}{j!}R_\alpha^\beta
   =\binom\beta j\tau^j R_\alpha^{\beta-j}.
\]
This writes (14) as a linear combination of the first
\(m+1\) divided derivatives of \(R_\alpha^\beta\),
with weights \(A_{\alpha j}(n)\) independent of \(a\).
Their degrees in each class are less than \(k+2m\)
before interpolation. In taking a derivative the
weights are held fixed.

For a polynomial test \(f(Z)\) define the functional
\[
 {\cal L}(f)=\sum_{\alpha,j}\left\langle A_{\alpha j}
  \frac{\partial_\alpha^j}{j!}
  \left[(q+\tau\alpha)^\beta Z_\alpha^{r_0}
                    f(Z_\alpha)\right]\right\rangle,\qquad
 Z_\alpha=\frac{\sigma}{q+\tau\alpha}.
\]
Fractional powers always use the chosen square root.
The contribution of this direction to Taylor degree
\(r_0+i\) is exactly
\[
    \eta^{r_0+i}\binom{\beta}{r_0+i}{\cal L}(Z^i).             \tag{18}
\]
The half-power factor is now common to both directions.

For \(Z_c=\sigma/q(0),\ \lambda_*=\sigma\lambda\) consider
\[
 {\cal F}(x)=K_*\sum_{j\ge0}{\cal L}
          \left(\binom{(Z-Z_c)/\lambda_*}j\right)x^j .
\]
We show that unless zero, its minimum price is reached
only below \(D\). Collect the divided derivatives of
the offset powers in
\[
 C_l(n)=\sum_{\alpha,j\le l} A_{\alpha j}(n)
                           \binom lj\alpha^{l-j},
\]
where \(j\le m\) also. These weights obey the monic
recurrence with polynomial
\(\prod_\alpha(X-\alpha)^{m+1}\), by taking differences
of the differentiated powers. The coefficients are
integral. Thus the smallest binomial coefficient
valuation \(c_l\) of \(C_l\) over its classes attains
its all-time minimum within \(0\le l<R_0\). Ignore
zero weights. If all vanish, the direction vanishes.

Expand the generating function first in the offset.
For its \(l\)-th power take \(0\le r\le l\) copies of
the logarithm in the exponential. In addition to the
common \(\sigma^{r_0}\), the term is
\[
 \frac{\tau^l(-1)^r}{r!(\lambda K_*)^r}
     \binom{\beta-r_0-r}{l-r}D(x)^r
 \cdot K_*\left\langle C_l q^{\beta-r_0-l-r}
                                  (1+x)^U\right\rangle .     \tag{19}
\]
Indeed the change to the exponent of \(1+x\) is
\(-\tau\alpha/(\lambda q^2(1+\tau\alpha/q))\).
The root powers in (19) give exactly the odd weights
allowed above. For a single recentered offset only
\(l\le m\) occur, so no convergence condition is needed.

Ignoring the common scalar, at \(r=l\) the price is
\[
   \gamma_l=c_l+l(H+3/2)-\nu_2(l!)+\theta_l,
       \qquad 0\le\theta_l\le\theta .
\]
It occurs in the \(l\)-th distinct block of \(K_*\)
indices. Every \(r<l\) costs strictly more. Subtracting
the prices before the two \(\theta\) corrections gives
\[
 (l-r)(d+s_0+\log_2K_*-1-3/2)+\nu_2\binom lr >\theta .
\]
Here \(\nu_2\binom{\text{odd half-integer}}i=-i-\nu_2(i!)\).
The strict inequality holds also at \(K_*=1,2\).
Therefore different offset powers cannot cancel their
cheapest terms, even at a tie.

For several offsets, \(H\ge0\) ensures convergence
since \(\gamma_l\ge\min c_i+l(H+1/2)\).
Some \(l_0<R_0\) has \(c_{l_0}=\min c_i\) and
\(\gamma_{l_0}<\min c_i+R_0(H+3/2)\).
No \(l\ge3R_0\) can win. If
\(H\ge1+\operatorname{bitlength}(R_0)\), for \(l\ge R_0\)
use \(\nu_2(l!)=l-\operatorname{popcount}(l)\).
The gap to \(l_0\) is at least
\[
 (l-l_0)(H+1/2)+1-\operatorname{popcount}(l_0)-\theta>0.
\]
This proves the claimed cutoff \(D\).

### Removing the apparent precision loss

Let \(F_j=[x^j]{\cal F}\) and
\(b_j=\nu_2 F_j+j\nu_2\lambda_*+\nu_2(j!)\).
Relative to price this adds a strictly increasing
quantity since \(\nu_2\lambda_*\ge3>\rho\).
Thus all minimizers of \(b_j\) lie below \(D\).
Write \(b_*=\min b_j\). Stirling expansion gives
\[
  K_*{\cal L}((Z-Z_c)^i)
    =\lambda_*^i\sum_{j\le i}
          \left\{\begin{matrix}i\\ j\end{matrix}\right\}
          j! F_j.
\]
Terms with \(j<i\) gain at least \(\nu_2\lambda_*\)
over \(b_*\). The term at \(i\) has valuation \(b_i\).
Consequently all centered moments divided by \(2^{b_*}\)
after the \(K_*\) scaling are integral. Some are odd
and all with \(i\ge D\) are even. Translating the
polynomial basis back to \(Z\) preserves integrality
and nonvanishing. No factorial or depth loss remains.

After division by its least valuation each direction
therefore induces a nonzero binary linear functional
annihilating the ideal \((Z-Z_c)^D\). The centers are
one and zero modulo two respectively. Normalize the
sum of the two original functionals at the smaller
valuation. If both survive, the Chinese remainder
theorem separates them, since \((Z-1)^{D_F}\) and
\(Z^{D_I}\) are coprime. Their sum remains nonzero
on polynomials of degree less than \(D_F+D_I\).
The normalized moments modulo two obey the recurrence
with polynomial \(Z^{D_I}(Z-1)^{D_F}\), and no later
raw moment can have lower valuation than the best
in that first block. This also covers either direction
alone. If both vanish only \(P\) remains.

Finally the valuation of the common multiplier at
degree \(t\) in (18) is \((h+1)t+\operatorname{popcount}(t)\).
Some degree \(r_0\le t\le M_*\) attains the minimum
raw valuation. Its population count is at most
\(\lfloor\log_2(M_*+1)\rfloor\), and every later
degree has population count at least one. Comparison
proves (15). The integral-sample argument preceding
(9) applies directly to \(G\).

## Consequence for the actual screened scalar

Use the [packet labels](prime_norm_half_lottery_runs.md)
at one fixed slope, row and slot. Write
\(K=2^{2L-21-b}\) for the number of starts and \(W_0\)
for the product of screening primes from five through
\(2^{22}+1\). The [central binomial bound](prime_norm_half_lottery_trace.md)
gives \(\log_2 W_0<8388631\). An actual prime start lies
on the progression of its residue modulo \(W_0\).
Every member of this progression in \([0,K)\) survives
the full screen at this position. Each start belongs
to a consecutive block on its progression of length
\(2^t\), where
\[
 t=\log_2 K-8388631-1=213073148\ \text{or}\ 157708130.
\]
The variable \(a\) of (14) now counts steps along this
block, so \(h=b\) of the packet and the odd stride
in (14) is \(W_0\). Even the constant and coefficients
can be chosen after the block, slope and slot are fixed.

Suppose (15) is below \(2^{t-24}\). Lucas's rule
then makes the output repeat modulo \(2^{t-24}\).
Every fiber has \(2^{24}\) members. Trial division gives
\(4194329\) as the first prime congruent to two modulo
three above the screen. Each fiber has label step
\(96\cdot2^h W_0 2^{t-24}\), a unit at that prime.
Since twice the prime is below \(2^{24}\), the fiber
contains two successive multiples along the progression.
At least one has valuation one. The [signed divisor count](prime_norm_half_lottery_trace.md)
vanishes at that label, while a prime label has exactly
one site. Thus on **every** such block containing a
prime, (14) with (15) below \(2^{213073124}\) or
\(2^{157708106}\) cannot return the exact scalar parity.
This implication needs no GRH or regularity on any
screened-out start.

There is a stronger supply statement under Dirichlet
GRH. Use the half-block displacement
\(W_0 2^{t-1}\) in original starts. For each orientation
the chance of both prime labels at legal endpoints is
at most \(\tau_2=3.056\cdot10^{-14}\) or
\(5.433\cdot10^{-14}\) by the [two-root bound](prime_norm_half_lottery_strands.md).
The odd prime divisors above three of the gap are just
those in \(W_0\). For each translated partner the
unconditional cost of a legal [composite mark](prime_norm_half_lottery_euler.md)
is at most \(1.259\cdot10^{-9}\) by injectivity.
So a fraction at least
\[
  p_- -2\tau_2-2\cdot1.259\cdot10^{-9}>1.05\cdot10^{-8}
\]
of **all** starts at each slope and position are prime
with every legal half-block partner unmarked. Each
block containing one has binary degree at least
\(2^{t-1}\), since that partner is present in the
block. This counts conflicts without assuming
independence between neighboring labels.

For the separate [one-proposal test](prime_norm_half_lottery_strands.md)
take its shorter full blocks of \(2^{s'}\) steps with
\(s'=102342203,46977185\). The policy knows both
packet slopes, screen data, the specified moving masks
and all but the paired start bit. It can also take
arbitrarily many final parity answers of type (14)
whose (15) is below \(2^{s'-1}\) throughout a retained
block. Query parameters must be fixed across the pair
given the previous transcript. Induction keeps all
observations identical. Hence the earlier one-proposal
success ceilings **.49210533 and .49210692** still hold
under Dirichlet GRH. The test concerns this information
model. Access to the actual hidden bit, intermediate
higher digits, different cuts per start or several
proof attempts requires another calculation. High
degree alone gives no operation count for a compact
factored circuit.

## Reproduction and cost

Run the [script](prime_norm_half_lottery_doubling.py)
on one low-priority M4 thread.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_half_lottery_doubling.py
~~~

* The two directions agreed on 22,360 matched pairs,
  840 doubled sums and 280 endpoint moves. Omitting
  the odd term changed 376 pooled residues. The third
  bit passed 16,320 comparisons and the endpoint test
  passed 108 square and increment degrees plus 96
  pooled degrees. Independent checks gave 1,984 coupled
  pairs, 2,110,976 mask tests, 9,920 individual and
  200 joint degrees, 108 square and increment degrees
  and 48,960 third-bit readings on 510 panels.
* All 1,680 period checks, 448 and 240 coordinate
  changes and 57,344 slope fits agreed. At 32 ranks,
  seven aligned ranks missed the quarter-period by
  one. The 490 changes of orientation, shift and
  complement preserved the norm. There were 476
  distinct row orbits summed over the tested panels
  at period at least sixteen. Both implementations
  agreed on the 28 free-table ranks with 7,158 columns.
  The separate replay checked 704 periods, 576 and
  336 coordinate changes, 131,072 slope fits, 1,840
  norm invariances and 1,488 orders.
* The 72 analytic panels checked 144 derivatives and
  822 root values. The highest observed binary degree
  was three. At twelve planted primes the 516,096
  direct substitutions gave eighteen one-hit words
  of degree seven. A separate stress test used
  \(n^r\sum_{i<k}(-1)^i\binom{k-1}i
  \sqrt{1-24(16i2^u+3)n-192n^2}\) at \(1\le k\le8\),
  \(r=0,1,3,6\) and \(u=0,1,4,9\). For the function
  and its derivative the 768 Gauss checks at
  \(\lambda=0,1/4,1/2\) passed. The initial 160 terms
  were insufficient to certify the tail. With 240
  terms the largest index was 13 and the largest
  dominant valuation was 107.
* All 1,224 mixed matrices with 65,376 entries passed.
  The twelve fitted weights cancelled 44 prescribed
  moments. Their 768 direct readings gave degree one
  after removing the common power of two. The small
  wheel retained 96 tested fibers containing 998 prime
  labels. All 96 also had a forced zero. Independent
  integer checks gave 522 matrices with 26,550 entries,
  336 individual layer minima, 5,936 tail bounds,
  1,120 doubled pairings, 336 log products and 420
  sums, including 72 ties in the minimum price.
* On 68 combined panels the script constructs columns
  directly from \(q^{m-l}\sqrt q\, Z^r\) times the
  odd product \(\prod_{i<l}(2m+1-2r-2i)\) for layer
  \(l\). These are the divided derivatives up to
  constants. Each column is weighted by one binomial
  on one residue class. At each index take a column
  with least valuation, clear the others using only
  integral coefficients and check the resulting
  sequence. Working modulo \(2^{96+16d_*}\) with
  \(d_*\) the original dimension of one direction,
  all 936 pivots were visible. The longest zero prefix
  was 47, and the maximum last-pivot valuation was
  178. All 55,520 recurrence checks passed.
* A first assertion on the direct polynomial test
  charged the root for all \(p+1\) powers after Taylor
  subtraction. The polynomial weight can supply \(m\)
  of those powers. Correcting the required lift to
  \(\max(0,p+1-m)\) and subtracting the interpolant
  through the first \(p+1\) samples gave degrees
  2, 3, 4 and 6 in eighteen words. The cubic controls
  used 128 samples to put the predicted cutoff inside
  the word. The other controls used 64, for 1,536
  direct sums in total.

Eight timed runs including the diagnostic failure used
**11.37 M4 CPU seconds**, 12.94 summed wall seconds
and 90,849,280 bytes peak RSS. The final replay used
3.47 CPU and 3.59 wall seconds. Independent in-memory
checks were untimed. No GPU or cloud computation.

### Discovery estimate

Use the [two independent packets](prime_norm_half_lottery_runs.md)
of 1,024 by 32,767 distinct positions each. Overlap
between packets is allowed. Take zero prior exclusions,
the two and three conditions and the [charged screen](prime_norm_half_lottery_sharing.md)
through \(2^{22}+1\), including prime generation,
reductions, 2,048 starts per prime and all strikes.
Under Dirichlet GRH the supply per slope and position
exceeds \(2^{221461753}\) or \(2^{166096735}\)
proof-eligible prime starts. The probability floors
.52667404 and .52470821 assume exact acquisition in
budget. Charge 110,730,897 or 83,048,388 input bytes at
16–80 seconds per 41,524,201 bytes rounded up, 10,800
seconds setup, four .001-second actions per position,
4,194,176 bytes of reusable bitmap storage, selection,
output, 75 reserve days, a deterministic proof and
independent signed replay. Each proof path requires
553,654,609 or 498,289,591 squares and 996,578,221 or
830,483,167 linear steps, respectively .0066899224 and
0–.001 T4 seconds per operation. This leaves
15,375,589–17,368,916 or 16,448,608–18,109,703 seconds
for screening, root evaluations, calibration, actual
scalar parities, precision, memory, retries and handoff.

The four-bit calibration remains unevaluated at the
physical sizes and gives only an intermediate response.
No demonstrated improvement in the rate of prime
discovery. The [direct projection](prime_near_precision.md)
is **139,017–159,354 years for 50%** on one M4 thread
and one T4, using pilot prices, independent final
survivors, deterministic proof and independent replay.
The endpoints reflect linear-operation price sensitivity.
The December 20, 2026 [EFF listing](https://www.eff.org/awards/coop)
and [rules](https://www.eff.org/awards/coop/rules)
checks in the [earlier note](prime_norm_half_lottery_balls.md)
apply. The $150,000 tier requires at least 100 million
digits, earliest verifiable UTC proof of a distinct
integer, deterministic reproducible proof, open methods
and code, hardware and timing details, unrestricted
redistribution, independent checking and a published
citation after EFF-approved refereed review. No qualifying
discovery.

## Next decisive experiment

Try a discontinuous calculation of the first missing
constant \(A_2\). Since \(X^2\bmod4\) is the oddness
indicator, it suffices to count odd carries modulo
four and use the known first sum. Use centered
representatives and factor the permutation as
\(a_0^{-1}\circ(T_0-g)\). For a compatible permutation
\(f\), let \(d_f(t)\) be the high bit of its output
on a centered low input, relative to its centered
low output \(\bar f(t)\). Composition gives
\[
 d_{f\circ g}(t)=d_g(t)\mathbin{\rm XOR}d_f(\bar g(t)).
\]
The count modulo four requires the two marginal
counts and only **one parity** of the intersection.
Inverting merely permutes these toggle bits. Test
whether the separate quadratic counts admit short
floor-sum recurrences and whether the intersection
parity can be recovered by a permutation invariant
or a short recursion on the two images modulo \(2M\).
Use distinct low targets with identical marginal
data as controls. Require the actual \(A_2\) and
a count of surviving subproblems per level. A parity
of the marginal counts alone loses the cross term.

A separate proposed bound for several translated
vertical intervals uses exponential generating functions
of moments in the original coordinate. Multiplying by
a power of \(e^z-1\) reduces polynomial interval weights
to endpoint terms. The cost of recovering the original
moments and the transfer through both rational changes
of variable still need independent checks.
