# Boundary changes of the Euclidean moment calculation

## Protocol · 2026-12-20

Continue the [shared calibration](prime_norm_half_lottery_corners.md).
For odd \(h=2d+1\ge5\) put \(m=2^d,\ N=2m,\ M=mN\),
\(T_h=(M/2-1)/3\). Use the two [packet plans](prime_norm_half_lottery_runs.md)
and account for the actual conic, both siblings and the real cut.
The previous depth-23 witnesses agree on both homogeneous maps
and differ on \(A_2\). This experiment asks which boundary
changes remain, and whether their aggregate can be eliminated.

1. For the complete-period binary moments \(M_{ij}(n,a,b)\)
   of the earlier note, test the linear span of changes with
   fixed affine endpoint and varying path. Begin with abstract
   Euclidean paths at a fixed endpoint modulo eight, then require
   a genuine dyadic denominator and a fixed slope. Compare all
   terms linear in the quotient with exact sums using the
   permutation of the low digits. Predict that the five linear
   terms use bounded precision in the slope and intercept for
   sufficiently divisible denominators. Seek a sharp count of
   the remaining independent bits by degree. Test for a
   reduction of the Euclidean transfer itself, charging table
   building, memory, division and ascent.
2. Test changes on the actual conic. Use both sibling orientations
   and both intercepts on odd prefixes. Measure which of the
   four joint calibration outputs can change at fixed endpoint
   data. Include the two prescribed pairs starting at 712 and
   876 at \(h=23\) and require their separate contributions.
   Seek small exact certificates of any lower bound. Compare with
   direct root substitution on small panels. A claim about all
   depths needs a proof.
3. Try subtracting the zero-intercept answer before summing over
   slopes. At each unit increase in the intercept exactly one
   input crosses a threshold. Express the change using the
   inverse slope and intervals. Pair the siblings and test
   whether the moving endpoints cancel after summing all
   prefixes. Compare to the actual first bit and all six moments.
   Retire any shortcut failing one identity. An algorithm that
   still visits every slope requires further compression.

Use small complete grids through 64 and signed cases for
the moment identities. For the conic use all targets one
modulo four below \(M\) at \(h=5,7,9\), the prescribed
target and \(1,5,13,-7,T_h+4\) at \(h=11,13,15\), and
the prescribed target through \(h=23\) for the grouped
replay. Larger diagnostic panels, if needed, should use
small terminating searches and separate reporting. Report
positive and negative tests, cost assumptions and uncertainty.
Use one low-priority M4 thread, no GPU or cloud computation,
no large candidate and no changes to modeled prime odds
without a separate experiment.

### Before the reduced-state replay

Interpret the moments as sums over the integer cells
below a line. In coordinates \(L=aX-nY,\ K=uX+vY\)
with \(nu+av=1\bmod8\), try recovering all five
pure \(L\) moments by a one-variable generating
function. A binary mask calculation on the possible
dual tests suggests that eight mixed moments suffice
for the main output and three for a shifted cut.
Check closure under every triangular substitution
at the stated precision. Test the smaller state on
the same panels with an independent board-cell
calculation, including signed slopes, odd internal
denominators and the exact boundary. Aim for less
than 49,152 bytes of table payload. Compare arithmetic
costs separately from memory.

For sharpness, test the slope \(n/8+15\) on a
power-of-two denominator. Try to realize the full
space of varying moments in one endpoint class
and every calibration word on actual pairs as the
low target varies. Check proposed period transfers
by explicit integer congruences and all small base
classes. A varying-target certificate is evidence
only for a common decoder. Require separate
measurements on the single prescribed orbit.

### Before the aggregate and certificate checks

The reduced byte passed the signed grids. On the full
slope census test a zero-intercept contribution of
\((0,0,1,1,0,0)\) in the six moment positions for
\(h\ge7\). Set both intercepts to zero in that control.
Check the shift of a slope by \(2N\), the summed
representatives modulo \(2N\) and the parity of the
slope lift separately. Verify the moving correction
by directly crossing one residue per increment on
the small panels. For the linear-in-floor terms
try grouping the smaller-depth remaining sums at
stride \(2^{\lceil d/2\rceil}\) with an exact price.

For sharpness at a common key, check the candidate
odd pair at \(r=1,\ D=N/16+11\) suggested by the
independent derivation. Aim for all 64 raw outputs
with both main and shifted intercepts at fixed
homogeneous maps, level count and input residues
as the canonical target varies. Test twelve or
fewer finite residue classes, certify all witnesses
by integer substitution, and check a second set of
lifts before extending to large depths. Compare
with a fixed-slope, arbitrary-intercept rank
certificate at \(D=N/8+15\). Include single-target
collision ranks through depth 23, extending only
as far as needed for full rank or depth 31.

The independent search identified a stronger odd
family. Use \(a=N/16-341\) at \(r=1\), restrict the
main intercept to \(b=b_0+z N/8192\), and require
the canonical targets in each collision group to
share all but the top thirteen bits. Use
\(30\le\log_2 N\le39\), discard grid points on
strip edges or too close to an integer in the
target correction, stop at the first full group
per residue class and replay its witnesses ten
bits higher. The smaller positive slope is
superseded if this passes.

### Before the horizontal-shift replay

On the prescribed panels \(h=7,9,11,13\) compare the
individual \(A_2\) rows under all \(2N\) simultaneous
intercept shifts with the inverse-permutation interval.
Check both signs, both half sweeps, the complement,
the sibling swap and every cyclic rank prediction.
Test a class of filters which combine an odd number
of common shifts. Permit cheap whole sweeps,
swapping the siblings and cancellation of repeated
addresses. Exhaust the odd masks at \(m=8,16\).
Seek a lower bound on the residual support for
the actual target even when the mask can depend on
the target. Charge evaluation of any remaining
addresses or contractions. An obstruction to this
representation alone cannot establish the cost of
an unrestricted formula.

## Result

The 15 bits of a complete Euclidean moment state
reduce to **eight propagated bits** per intercept.
Five coordinates are functions of three residues.
Two more can be dropped for these outputs. The
table payload falls from 114,688 to 48,192 bytes.
The shorter state saves setup time on the small
panels. Updating it costs slightly more here.

Two sums over the whole slope census simplify.
The six moments with both intercepts set to zero
are exactly **001100**. The part linear in the
affine floor costs at most \(7\cdot2^{\lceil d/2\rceil}/2\)
ordinary floor sums. The missing nonlinear part
can change all four calibration bits at fixed
homogeneous maps on the prescribed orbit at depth
25. Even a common odd combination of arbitrary
translations leaves at least \(m^2/16\) explicit
entries in the interval cancellation method below.

### Notation and scope

Use \(n=N=2m,\ M=mn,\ h=2d+1,\ d\ge3\) for the
conic unless specified otherwise. Write
\[
 A(v)=6v^2-v,\quad g(t)=8t^2+3t,\quad
 \Phi_T(t)=A^{-1}(T-g(t)),\quad f=\Phi_{-1/3}.
\]
All these inversions are in the dyadic integers.
The quadratics have odd divided differences.
Take \(T=1\bmod4\), in particular \(T_h=(M/2-1)/3\).
For \(0\le r<m\), let
\[
 t_r=r-M/2,\quad \Phi_T(t_r)+M/2=u+mb,\quad
 0\le u<m,\quad a=D_r=-\frac{16t_r+3}{12\Phi_T(t_r)-1},
 \quad c=3+4(r\bmod2).
\]
Then \(a=7,3\bmod8\) for even, odd \(r\) respectively.
At a main intercept \(b\) the four bits are the
binary sums over \(0\le k<n\)
\[
 F_j(a,b)=\sum_k\binom{y_k+1+ck^2}{j},
 \qquad y_k=\left\lfloor\frac{ak+b}{n}\right\rfloor,
 \qquad 2\le j\le5.
\]
Take residues of \(a,b\) modulo \(8n\). A prime
on \(F\) indicates the cut \(b+J\), with
\(J=\lfloor n/3+u/m\rfloor\). By the
[paired lift and cut](prime_norm_half_lottery_corners.md)
the six totals in order are \(A_j=\sum_r F_j\)
and the odd-prefix sums \(B_2=\sum(F_2+F'_2)\),
\(B_3=\sum(F_3+F'_2+F'_3)\). The four outputs
before a known constant are
\(A_2,A_3,A_4+B_2,A_5+B_3\). Strings in this
note put the first coordinate on the left.

## Five coordinates from residues

Temporarily allow any \(n>0,\ (a,n)=1\), with
signed \(a,b\). Use the integer board
\(0\le X<n,\ 0\le Y<y_X\). A negative height
means minus the sum from \(y_X\) to \(-1\).
Summing \(\binom Xi\binom Y{j-1}\) over this board
gives the previous \(M_{ij}\) by telescoping.
We need all tests of total degree at most four
to recover the 15 moments for \(j>0\).

Take \(L=aX-nY,\ K=u_*X+v_*Y\), choosing
\((u_*,v_*)=(n,0)\bmod8\) for odd \(n\) and
\((0,a)\bmod8\) otherwise. The determinant
\(nu_*+av_*\) is one modulo eight. Lucas' rule
makes every test here periodic modulo eight in
both coordinates. The coordinate change preserves
the degree filtration in the integer-valued
Newton basis, as does any integral lift of its
inverse modulo eight.

Set \(t=1+z\). The signed geometric sum gives
\[
 \sum_{\rm board} t^L
 = t^n\left[
 \frac{t^{an}-1}{(t^a-1)(t^n-1)}
              -\frac{t^{-b}}{t-1}\right].                    \tag{1}
\]
Indeed \(aX-ny_X\) runs over the \(n\) consecutive
integers beginning at \(-b\). Cancel the denominator
with even exponent in the first fraction, or either
factor if both exponents are odd. This leaves
a finite geometric sum over an integral, possibly
signed length, divided by a series of order one
over the binary field. For \(a=0,n=1\) take the
one-term sum after canceling \(t^a-1\).

Through degree four the numerator needs degrees
through five and the odd denominator through six.
Every power through these degrees depends only on
the exponent modulo eight. Adding eight terms to
the geometric sum contributes a multiple of
\((1+t^s)^7\) for step \(s\), zero through degree
five. Thus (1) recovers all five board sums of
\(\binom Li,\ 0\le i\le4\), from \(n,a,b\bmod8\).
The implementation tabulates a primitive
representative for each allowed triple. A column
of eight successive points sums to zero for every
test of degree at most four by the same binomial
identity. This justifies signed heights reduced
modulo eight in the direct board control.

## Eight mixed coordinates suffice

Put \(C_{ij}=\binom Li\binom Kj\). In addition to
the pure \(L\) coordinates, retain the board sums
of
\[
 C_{01},C_{11},C_{21},C_{02},C_{12},C_{03},
                   C_{13}+C_{04},\ C_{22}+C_{04}.              \tag{2}
\]
In degree four their span has the two constraints
\(c_{31}=0,\ c_{04}+c_{13}+c_{22}=0\) on the
Newton coefficients. All lower degrees are free.
Under \(L\mapsto\pm L+d_0,\ K\mapsto K+sL+e_0\)
the new \(c_{31}\) is the old one plus
\(s(c_{04}+c_{13}+c_{22})\). Both \(c_{13}\)
and \(c_{22}\) gain \(s c_{04}\), and \(c_{04}\)
is fixed. This follows by expanding the leading
degree with the binomial factorials included.
The two constraints therefore persist.

Initially \(8\mid n\), so \(X=aL,\ Y=aK\bmod8\).
Differencing the main readout in the height gives
\(\binom{aK+1+cL^2}{j-1}\). Its height-zero sum
vanishes over the complete period. On all 64
input residues, for both slope classes, the
Newton tables verify this test lies in the stated
span. The mixed ranks of the first one, two,
three and four tests under \(K\mapsto K+sL+e_0\)
are exactly **1, 3, 5, 8** for each class.
The implementation enumerates the 64 translations
and shears and reduces the coefficient masks.
Thus three mixed bits would suffice at the shifted
cut. Eight suffice uniformly and are necessary for
linear summaries closed under this family of maps
on arbitrary mixed data. The replay uses a full
byte at both cuts.

For one centered Euclidean step write
\[
 a=qn+\sigma R,\quad 0\le R\le n/2,\quad b=pn+s,
 \quad e=[\sigma=-1],\quad
 s'=\begin{cases}s& e=0,\\ n-1-s&e=1.\end{cases}
\]
Use positive sign at a tie. The child is
\((R,n,n-s'+R-1)\). The boundary is the board of
height \(qX+p+\sigma R\). The remaining cells
come modulo two from the child by
\[
       (X,Y)\longmapsto(Y,\sigma X+qY+p-e).
\]
For each reduced threshold \(X+1\) the columns
missing from the full rectangle are exactly the
initial segment of length
\(\lfloor(nX+n-s'+R-1)/R\rfloor\).
For negative sign reverse the added cells and
subtract one from the vertical origin. This proves
the formula including empty thresholds. At \(R=0\)
use just the boundary. With primes on the child
chart coefficients, the map becomes
\[
 L\longmapsto-\sigma L-n(p-e),\qquad
 K\longmapsto K+
 [\sigma v_*v'_*-(u_*+qv_*)u'_*]L+v_*(p-e).
\]
The coefficient of child \(K\) is one by the
determinant choice. For the boundary, adding eight
columns or eight to any height does not change the
sum. Each of the eight consecutive columns splits
into a rectangle and the residue of the linear
height, or equivalently one can sum the degree
at most five height-antiderivative in \(X\).
Thus all boundary data use only residues and sign.

The byte tables contain 512 axial entries, 8,192
boundary entries, \(128(256+32)\) shear entries,
\(8\cdot256\) translations and \(2(256+32)\)
readout entries. This totals **48,192 bytes**,
excluding Python objects, working integers, cached
controls and the descent stack. At each level store
three residues and a sign plus the quotient and
child-intercept residues for each cut. Four cuts
need at most \(34(\log_2 n+1)\) packed stack bits
plus the initial shifts. The preceding 15-bit
method used at most \(22(\log_2 n+1)\). Both make
the same divisions. The reduced ascent also pays
for chart changes, axial correction and translation.

## Two whole-census calculations

### Zero intercepts

For every \(T=1\bmod4,\ h\ge7\) odd, replacing
**both** intercepts by zero gives
\[
                   (A_2,A_3,A_4,A_5,B_2,B_3)=001100.        \tag{3}
\]
This is a baseline for differencing. It includes
the actual lifts of every slope.

Work over the binary field through degree five in
\(z\), with \(t=1+z\). Write \(F(a)\) for degrees
two through five of \(\sum_{k<n}t^{y+1+ck^2}\),
where \(y=\lfloor ak/n\rfloor\). First,
\[
        F(a+2n)+F(a)=[a=3\bmod8](z^4+z^5).                  \tag{4}
\]
Indeed the extra factor in the difference is
\(k_0 z^2+k_1 z^4\) for low bits \(k_i\). The
degree-two and degree-three sums vanish by counting
and pairing odd \(k,n-k\), whose floors add to
\(a-1=2\bmod4\). The degree-four sum is the parity
of the second floor bit over odd \(k\), since
\(4\mid1+c\). Pairing makes this the parity of
the number of odd floors at odd \(k<n/2\).
It is \((J_n(a,0)-J_{n/2}(a,0))/2\bmod2\)
in the [odd-floor count](prime_norm_half_lottery_toggles.md),
equation (4). Substitution of \((a-1)/2\) and
\(-((a-1)/2)^2\bmod4\) in alternate orders gives
\([a=3\bmod8]\). For degree five,
\(\binom y3\) cancels on the odd pairs. The two
classes \(k=2,3\bmod4\) leave
\(\lfloor a/2\rfloor+\lfloor3a/4\rfloor\bmod2\)
by permutation of the low residues in each class,
again the claimed bit. In particular the period
divides \(4n\).

Now sum over \(a=3\bmod4,\ 0<a<2n\). For odd
\(k\), choose the representative \(k=3\bmod4\)
of each pair \(k,n-k\) and take slopes \(a,a+n\)
with \(a<n\). The four terms give
\[
 t^{1+c}\left[t^y(1+t^k)+t^{a-1-y}(1+t^{-k})\right].
\]
The bracket starts in degree two, so the prefactor
can be removed. Replacing \(k\) by 3 in the two
parentheses changes nothing through degree five
because \(t^{y+3}+t^{2-y-3}\) starts in degree
at least two. Replacing \(a-1\) by 2 contributes
the extra \([a=7\bmod8]z^5\), which cancels in
aggregate. Expansion at the four residues of \(y\)
gives
\[
 t^y(1+t^3)+t^{2-y}(1+t^{-3})
 =z^2+\left(1+\binom{y+1}2\right)(z^4+z^5)\pmod{z^6}.
\]
The remaining square grid is symmetric in \(a,k\).
Off-diagonal contributions cancel. With \(s=n/4\)
the diagonal's nonconstant parity comes from
\[
 \sum_{\substack{0<a<n\\a=3\bmod4}}
 \left\lfloor\frac{a^2+n}{2n}\right\rfloor
                =\frac{2s^2+1}{3}+\frac{s}{2}.
\]
The residues \(a^2+n\bmod2n\) permute the values
one modulo eight since \(a+a'\) has valuation one
for two such arguments. Subtract their sum
\(4s^2-3s\) from the sum of the numerators to
obtain the displayed odd integer.

For even \(k=2l\) group the four lifts of each
\(a=3\bmod4\) below \(n/2\). Their common factor
\((1+t^l)^3\) vanishes through degree five for
even \(l\). For odd \(l\) it is \(z^3+l_1z^4\).
The remaining factor is \(t^{5+\lfloor al/(n/2)\rfloor}\).
Pair \(l,n/2-l\). Their floors add to \(2\bmod4\)
and their second bits toggle. Before multiplication
by \(t^5\) each pair contributes \(z^4+z^5\).
There are \(n/8\) pairs, an even number. This
proves the sum for the chosen slope representatives.

For the actual lifts, changing \(r\) by a quantity
of valuation \(i\) changes \(D_r\) by valuation
\(i+2\). The denominator changes by valuation
\(i+2\), the numerator by \(i+4\). Thus all
slopes three modulo four occur exactly once
modulo \(2n\). By (4) it remains to sum bit
\(\log_2 n+1\) of the odd-prefix slopes. Put
\(l=n/4,\ H(i)=(D_{2i+1}-3)/8\). This permutes
the residues modulo \(l\). The desired bit sum is
\[
          \langle H\rangle-(l-1)/2\bmod2
\]
by the [mean identity](prime_norm_half_lottery_prefixes.md).
Here \(H(0)=1\bmod2\) and \(H'(0)=3\bmod4\).
Indeed \(\Phi_T(t_1)=2\bmod4\) and
\(D'=-4(31+96T)/(12\Phi_T-1)^3\).
The degree-\(j\) Taylor coefficients of \(\Phi_T\)
have valuation at least \(j-1\) for \(j\ge1\).
In \(D\) the nonconstant coefficients have valuation
at least \(j+1\) by expanding the unit denominator.
Thus in \(H\) all terms of degree at least two are
multiples of four. A monomial mean loses at most
one bit by the Newton formula in that note. The
result is \(1+(3-1)(l-1)/2=0\bmod2\).

Finally \(B_2=0\) and \(B_3\) reduces to the
odd-prefix sum of \(F_2\). Sibling slopes differ
by \(n\bmod2n\). Adding \(n\) changes this moment
by the sum of \(\binom k2+k(y+1+ck^2)\), zero by
the same odd pairing. This finishes (3).

### The linear part with both real cuts

Use \(T=T_h\). Write \(b_i\) for the bits of
the corresponding main or shifted intercept.
The five pure coordinates at \(8\mid n\) give
the terms linear in the floor. For the three
combinations needed in the [earlier readout](prime_norm_half_lottery_corners.md),
\[
 M_{01}=1+b_0,\qquad M_{11}=b_0+b_1,\qquad
 M_{21}+M_{31}=b_1+b_2.
\]
These are sums over all \(k\), odd \(k\) and
\(k=2\bmod4\), respectively. In each progression
use \(\sum_{k<L}\lfloor(ak+b)/L\rfloor
=b+(a-1)(L-1)/2\) for a unit slope.

For \(B_i(r)=\operatorname{bit}_i f(r)\), write
\(P,Q\) for the sums of \(B_{d+1},B_{d+2}\)
over \(0\le r<m\). Let \(O,O'\) be the sums of
bit \(d+1\) on odd \(r\) of \(f(r), f(r)-2/3\).
The linear part of the six totals is exactly
\[
                     (P,0,0,1+Q+O,O+O',O').                 \tag{5}
\]
Indeed the two intercepts modulo eight are the
quotients by \(m\) of these two functions. For
the shift use \(\lfloor M/3\rfloor=(M-2)/3\).
For the main quotient both the target and origin
changes vanish modulo \(8m\). On even \(r\) the
sum of \(B_d\) equals one by successive folding
using \(f(x+2^i)=f(x)-2^i\bmod 2^{i+2}\), ending
at \(f(0),f(2)=1,7\bmod8\). Substitution into
the three combinations gives (5).

For a shorter evaluation take \(S=2^{\lceil d/2\rceil}\),
\(l=m/S,\ 0\le x<S\). Let \(v\) denote \(f(x)\)
or \(f(x)-2/3\bmod8m\), and let
\(\alpha=f'(x)\bmod8l,\ \beta=\lfloor v/S\rfloor\).
On \(0\le k<l\) the quotient of the corresponding
function at \(x+Sk\) by \(m\) is
\[
 \left\lfloor\frac{\alpha k+\beta}{l}\right\rfloor+
 \begin{cases}6(k\bmod2)&d\text{ even},\\
               4(k\bmod2)&d\text{ odd}\end{cases}\pmod8.
\]
The quadratic Taylor coefficient is
\(-(6f'^2+8)/(12f-1)=6\bmod8\), and \(S^2/m\)
is one or two. Higher terms vanish at the required
precision. To take bit one, add the integer bend
divided by two on the odd indices. For bit two,
an even \(d\) needs separate even and odd floor
sums. At odd \(d\) the bend just toggles the
odd-index bit. This costs \(7S/2\) ordinary
floor calls at even \(d\) and \(5S/2\) at odd
\(d\), plus \(S\) roots, slopes and conversions.
Even this partial evaluation is exponential.

## Moving endpoints and translations

Set \(s=-a^{-1}\bmod8n\). At the increment
from \(j-1\) to \(j\) only \(k=sj\bmod n\)
crosses. Thus
\[
 F_i(a,b)+F_i(a,0)=
 \sum_{j=1}^b\binom{cj^2-a\lfloor sj/n\rfloor}{i-1}\pmod2.   \tag{6}
\]
Indeed \((ak+j)/n=-a\lfloor sj/n\rfloor\bmod8\)
and \(k^2=j^2\bmod8\). Use signed summation at
negative \(b\). The differences from (3) on the
prescribed panels \(7,9,\ldots,23\) as integers
with \(A_2\) the low bit are
\(43,38,3,32,25,49,36,3,26\).
The actual moving part survives.

### Inverting the first bit

Write \(\mathcal A(q)\) for \(A_2\) at \(T_h\)
with every main intercept increased by \(q\).
For \(G=f^{-1}\) there is the exact identity
\[
 \mathcal A(q)+\mathcal A(0)=
 \sum_{-mq\le x<0}\operatorname{bit}_h(G(x)+3M/2).             \tag{7}
\]
Reverse the endpoints for negative \(q\). Indeed
\(\Phi_{T_h}(t)+M/2=f(t)+M\bmod2M\) by the
[limiting-target lift](prime_norm_half_lottery_sines.md).
At a threshold \(x\) use the unique input
\(t=G(x)-M\lfloor(G(x)+M/2)/M\rfloor\) centered
modulo \(M\), with the floor understood on a
residue at sufficient precision. Since \(f'\)
is odd, the jump parity is one plus the subtracted
quotient modulo two. This gives (7).

For any of \(F=f,G\), write
\(P_j(F)=\sum_{0\le x<2^j}\operatorname{bit}_{j+1}F(x)\).
Then \(P_j(G)=P_j(f)\) for \(j\ge1\). For
\(R=2^j,\ f(t)=v+Ru,\ 0\le t,v<R\), use
\(G'=-1\bmod4\) to get \(G(v)=t+Ru\bmod4R\).
The two corresponding bits agree term by term
under the permutation. In (7) substitute
\(x=y-M/2\) to obtain
\(\mathcal A(n/2)+\mathcal A(0)=P_{h-1}(f)\).
The opposite half gives the complement. Indeed
the bit-\(h\) sum of \(G\) over a full low period
is odd by the same folding as for \(f\), or by
the corresponding bit-\(h\) permutation identity.
Consequently \(\mathcal A(q+n)=1+\mathcal A(q)\).

The first difference of \(\mathcal A\) on \(n\)
positions has odd weight. In
\(\mathbb F_2[z]/((1+z)^n)\) it is a unit and
its translates have rank \(n\). On \(2n\)
positions \((1+z^n)\mathcal A\) is the all-ones
word of order \(2n-1\) at \(z=1\). Hence
\(\mathcal A\) has order \(n-1\) and cyclic
rank \(n+1\). Even knowing all the differences
leaves a common complement undetermined. For
a control outside the canonical target range,
replacing \(T_h\) by \(T_h+M\) adds \(n\bmod2n\)
to all intercepts, preserving the slopes modulo
\(2n\) and flipping the entire profile.

### Each sibling interval and all common odd translations

Take the sibling at \(r+m/2\) for \(r<m/2\),
with slope \(a'\) and intercept \(b'\) in this
section. Set \(\delta=b'-b\), and write
\(S(j)=\lfloor sj/n\rfloor\bmod2\). Sibling
inverse slopes differ by \(n\bmod2n\). At common
intercept \(B\) the two \(F_2\) contributions sum
to \(\binom{B+1}2\) by (6) and the zero-intercept
pairing. Swapping the two real intercepts therefore
changes the total over all pairs by
\(\sum_r\binom{b_r+1}2=1+P_d(f)\), using the odd
full bit-\(d\) sum. The first difference of one
pair under the common shift is
\[
          S(b+q)+S(b'+q)+(q+b)\pmod2.                         \tag{8}
\]
On \(2n\) positions the order of \(S\) is \(n-1\)
by its complementary halves. For \(\delta\ne0\bmod m\)
the first two terms have order \(n-1+2^{\nu_2(\delta)}\).
The last term has order at least \(2n-2\). Thus the
pair profile has exact cyclic rank
\(n+2-2^{\nu_2(\delta)}\). The
[sibling formula](prime_norm_half_lottery_sines.md)
gives
\[
 \delta=(a-1)/2+m/2+[u\ge m/2]\pmod m .
\]
As \(a\bmod n\) runs over the slopes three modulo
four this picks one residue from each adjacent pair
\(\{2i+1,2i+2\}\bmod m\). At most one pair has
\(\delta=0\bmod m\).

A stronger obstruction applies at just one starting
shift. Give away the known corrections in (8) and
write each remaining interval as a binary mask over
the input of its slope's \(S\). Permit free whole
sweeps of length \(m\) and fold the masks modulo
\(m\), even if actual evaluation would require
additional corrections. For any common odd collection
of shifts, let \(C(z)\) be its binary polynomial
modulo \(z^m+1\). Define
\[
 V_k=1+\dots+z^{k-1},\qquad
 W(k)=\min\{\operatorname{wt}(CV_k),m-\operatorname{wt}(CV_k)\}.
\]
Use \(V_0=0\). Since \(CV_m\) is all ones, \(W\)
is periodic modulo \(m\). It is symmetric and
subadditive by concatenating intervals, allowing
a complement. At a pair the folded support costs
\(W(\delta)\) after free rotations and complements.
Arbitrary swaps add only the known binomial terms.

The two halves of \(CV_{m/2}\) are complementary,
so \(W(m/2)=m/2\) and \(W(m/4)\ge m/4\).
Group the \(m/2\) distinct distances by residue
modulo \(m/4\). Two in a group cost at least
\(m/4\) by their separation. Three contain an
antipodal pair and cost at least \(m/2\). Four
contain two such pairs and cost at least \(m\).
Thus \(t\ge1\) in a group cost at least
\((t-1)m/4\), proving
\[
                 \sum_{r<m/2} W(\delta_r)\ge m^2/16.          \tag{9}
\]
For \(L\) shifts there is a second bound
\(m^2/8-mL/4\). Indeed the sum over all residues
is at least \(m^2/4\) by antipodal pairing, and
adjacent values differ by at most \(W(1)\le L\).
Even collections of shifts erase the common bit.
The bounds concern explicit interval support after
the specified cancellations. They allow a faster
summation within a slope or an identity mixing
different slopes.

## Fixed endpoints and the missing state

### Ten dimensions occur in the signed moment problem

Hold \(n=2^w,\ a=n/8+15\) fixed. Use the key
from [the affine trace](prime_norm_half_lottery_corners.md)
with its exact level count, matrix and translation
modulo eight. The second column gives \(n,a\bmod8\)
and the translation and determinant determine
\(b\bmod8\). Thus by (1) the difference space has
dimension at most ten. For \(11\le w\le14\),
sweep \(0\le b<n\) by adding the single entering
cell at each step. The 30,720 intercepts give
64 keys per depth, **each** of affine dimension
ten in the original moment coordinates. Minimum
group sizes are 30, 62, 124 and 254.

The result extends through all higher \(w\).
Put \(U=15n/8\), a multiple of \(8\cdot120\).
Increase \(n\) to \(n+8U=16n\), \(a\) to \(a+U\).
The initial two centered quotients are zero and
eight with residuals \(a\) and \(-120\). Let
\(p=\lfloor(n-b+a-1)/a\rfloor\in[1,8]\).
Use \(b'=b+(9-p)U\). This stays in range, and
the first child intercept increases by \(pU\).
The second intercept quotient and remainder are
therefore preserved. At modulus 120 the slope
increases by \(U\), preserving its quotient
modulo eight and its remainder. Every boundary
and affine map agrees. All 64 translations are
already represented at the base, so the upper
and lower bounds agree for every \(w\ge11\).

### Prescribed targets

Within each prescribed target, use the ordered
list of the two or four full keys for a sibling
pair. Compare each extra occurrence with the first.
At depths 21, 23 and 25 there are respectively
1, 1 and 7 repeated keys counted with multiplicity.
Their differences in the four outputs have ranks
**1, 1 and 4**. In particular at depth 23 the
prefixes 712 and 876 both have the ordered keys
\[
 (6,1,0,1,7,0,7),\qquad (6,1,0,4,7,3,0)
\]
including the level count. Their raw six-bit
outputs are 000000 and 110000. This matches the
previous individual root checks. Rank four at
depth 25 concerns differences across several keys.

### All 64 words at a single key when thirteen target bits can vary

At **every \(w=\log_2 n\ge30\)** there is an odd pair
at \(r=1\) with all 64 raw outputs at the same
four affine keys, among canonical targets
\(0\le T<M,\ T=1\bmod4\) sharing their low
\(2w-14\) bits. This includes the two physical
depths as a varying-target statement. The targets
here are chosen by construction. This argument
does not give rank four at a particular large
prescribed \(T_h\).

Put \(D=5456,\ a=n/16-341,\ t=1-M/2\). Choose
\((c_*,b_0)\) in order of \(w\bmod10\) from
~~~text
(19815,5) (22695,7) (24135,4) (8487,3) (17031,6)
 (4935,4) (31623,6) (12231,0) (2535,1) (14055,1)
~~~
and set
\[
 u=\frac{c_* n+5760}{12D},\quad b=b_0+\frac{zn}{8192},
 \quad v=u+mb-M/2,\quad T=(A(v)+g(t))\bmod M.                \tag{10}
\]
Take \(0\le z<8192,\ 256\nmid z\). Direct substitution
at \(30\le w\le39\) gives \(0\le u<m,\ u=6\bmod8\)
and \(c_*=199+32b_0\bmod256\). Ten bits higher
\(u\) increases by \(c_*n/64\), so integrality and
the residues persist. The size bound follows
directly from (10). Write \(p_0=12u-1\), so
\(Dp_0=c_*n+304,\ p_0=199\bmod256\).
Distinct \(z\) give distinct targets, since
the difference in \(v\) is \(M\Delta z/8192\)
and the divided difference of \(A\) is odd.
They all agree modulo \(M/8192\).

The initial intercept needs a correction for the
canonical representative of the target. Put
\[
 H=\frac{6u^2-u+11}{M}+\frac{p_0 b}{n},\qquad
 \beta=3b_0^2-45+\lfloor H\rfloor\bmod8,\qquad B=b+\beta n.
\]
Expanding (10) gives the quotient of \(A(v)+g(t)\)
by \(M\) modulo eight as
\(3b^2-6u-9+\lfloor H\rfloor=\beta\bmod8\).
Since \(12v-1=-1\bmod8\), the canonical root is
\(V=v+\beta M\bmod8M\). Let \(P=12V-1\). Then
\[
       16(Pa+16t+3)=n(p_0-c_*-6Db)=0\pmod{256n}.
\]
Thus the slope is correct even modulo \(16n\).
For \(w_*=a+7m\), translating by
\((mw_*/2,m/2)\) changes the conic value by
\[
 \frac m2\left[Pa+16t+3+m(7P+3w_*^2+4)\right].
\]
The last parenthesis is zero modulo 32. The new
slope \(a+7n\) works modulo \(8n\), since
\(14P+6w_*(a+7n)+8=0\bmod16\). With
\(e=[u\ge m/2]\), the sibling intercept is
\(B+\delta,\ \delta=57n/32-171+e\). Use the
two actual cuts
\[
 J=\lfloor n/3+u/m\rfloor,\quad
 J'=\lfloor n/3+u/m+1/2-e\rfloor .
\]
These give all four intercepts in order
\(B,B+J,B+\delta,B+\delta+J'\).

To verify the ten-bit step, take
\(b_*=b\bmod 8D,\ x=z/8192\) and
\[
 H_*=\frac{c_*^2}{12D^2}+\frac{c_* b_*}{D}
                                  +\frac{19x}{341}.
\]
Modulo an integer multiple of eight, \(H-H_*\) is
\[
 \frac{19}{341n}\left(\frac{c_*}{6D}+b_0\right)
 +\frac{2(6(30/341)^2-30/341+11)}{n^2}.
\]
It is between zero and \(1/n\). Discard \(H_*\)
within \(1/200\) of an integer. The retained
floors are stable modulo eight. Indeed
\(2^{10}-1=3\cdot341\), so both \(n\) and \(b\)
retain their residues modulo \(8D=43648\).
The limiting fractional parts of the two gate
arguments have distance at least \(1/32736\)
from an integer by oddness of \(c_*\), and
the finite correction is \(60/(341n)\).
Both gates increase by \(341n\). The carry \(e\)
is fixed for the same reason.

After subtracting the initial integer parts,
the four limiting intercepts divided by \(n\)
are translates of \(x\) by a subset of
\(0,1/3,57/32,57/32+1/3\), modulo one.
They have distance at least \(1/24576\) from
every multiple of \(1/16\) by the exclusion on
\(z\). Intercept errors at most 180 and strip-edge
motion at most 5456 in integer units cannot bridge
that gap when \(w\ge30\). This fixes both the
initial intercept quotient and the next one at
modulus \(a\). The second slope quotient is 16
with positive remainder \(D\). All inputs to that
step retain their residues modulo \(8D\), hence
at modulus \(D\) the remaining quotients modulo
eight, remainders, boundaries and maps are fixed.
The same holds with the extra seven in the initial
sibling slope quotient.

For reproducibility, scan \(z\) in increasing order,
keying by the ordered four traces. Stop at the first
key with 64 distinct answers. For \(w=30,\ldots,39\)
the last indices are
~~~text
3345 4918 1965 2855 3553 3335 2713 4027 4661 3883
~~~
At both \(w\) and \(w+10\), for every retained
witness verify the original quadratic, slope,
two gates, distinct canonical targets and the
15-bit calculation. This gives 640 witnesses
replayed twice. An independent prime-researcher
verified the lift signs, floor margins, strip
bounds and all ten full groups in a separate
implementation.

## Reproduction, compute and discovery odds

Run [the replay](prime_norm_half_lottery_boundary.py)
on one low-priority Apple M4 CPU thread.

~~~sh
/usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_half_lottery_boundary.py
~~~

* The byte tables passed 8,832 point identities,
  113,174 signed primitive boards and 5,912
  readouts on the specified grid. The board
  control sums cells at the given signed height.
  The original 15-bit recurrence supplies a
  separate comparison.
* All six totals agreed on 190 target panels,
  3,760 pairs, 18,370 Euclidean levels and
  55,104 intercept updates. The small literal
  controls included 655,872 original branch
  lifts and 5,952 histogram bits. There were
  504 slope-shift checks, 1,216 crossed pairs
  and 520 ordinary floor calls in the shortened
  linear calculation. An independent derivation
  checked 508 slopes and 699,008 small addresses.
* The initial intercept-span diagnostic added
  the entire column moment at a crossing. It
  failed the fixed-linear-coordinate assertion.
  Switching to the single entering cell, the
  finite difference of that moment, gave the
  stated ranks. The failed run is charged.
* The translation control passed 480 signed
  shifts, 10,880 jumps, 60 pair ranks and all
  aggregate ranks and swaps. Separate controls
  checked 2,016 translations and 349,440 crossings.
  On the actual distances the smallest support
  after trying all 128 and 32,768 odd masks was
  **9 and 29** at \(m=8,16\), above the bounds
  4 and 16. An independent test on arbitrary
  adjacent selectors attained the bounds.
* At \(h=23\), both procedures performed 25,548
  divisions at 6,388 levels on 1,024 pairs. With
  tables present, three-repeat median CPU times
  were 10.727 ms for 15 bits and 12.207 ms for
  eight bits. The byte implementation also
  collects (5). Input preparation took 2.790 ms
  and table construction 21.596 and 8.151 ms,
  giving 35.113 and 23.148 ms with setup once.
  The previous replay gave warm medians 12.895
  and 14.293 ms. These are tiny Python operands.
  No large-integer throughput gain is inferred.
* Seven timed runs used 13.60 CPU seconds,
  14.20 summed wall seconds and 79,282,176 bytes
  peak RSS. The final replay used 3.54 CPU and
  3.58 wall seconds. A separate mask control used
  0.213 CPU and about 0.21 wall seconds with
  memory unmeasured. In-memory checks were
  untimed. No GPU, cloud computation, prime labels
  or production-size candidates were used.

The two [draws](prime_norm_half_lottery_runs.md)
each contain 1,024 by 32,767 positions, independent
with possible overlap and zero prior exclusions.
Keep the two and three conditions and the
[screen through \(2^{22}+1\)](prime_norm_half_lottery_sharing.md),
including prime generation, reductions, 2,048
starts per prime and all strikes. Under Dirichlet
GRH the lower supplies per slope and position
exceed \(2^{221461753}\) and \(2^{166096735}\)
proof-eligible prime starts for the two plans.

Use the [packet cost model](prime_norm_half_lottery_strands.md).
Charge 110,730,897 or 83,048,388 input bytes at
16–80 seconds per started 41,524,201 bytes, 10,800
seconds setup, four .001-second actions per
position, a 4,194,176-byte reusable bitmap,
selection, output and 75 reserve days. Charge
each deterministic proof and independent signed
replay at 553,654,609 or 498,289,591 squares plus
996,578,221 or 830,483,167 linear steps at
.0066899224 and 0–.001 T4 seconds respectively.
The conditional .52667404 and .52470821 floors
need exact acquisition within 15,375,589–17,368,916
or 16,448,608–18,109,703 seconds, including all
screening, calibration, final labels, retries and
handoff.

The present nonlinear calculation still visits
\(2^{55365497}\) or \(2^{83048006}\) pairs.
Charge a root lift, rotations, slope inversions,
transports, tables, divisions, ascents and output.
Even one operation per pair at \(10^{18}\) per
second exceeds both budgets. No demonstrated
enrichment or attainable annual probability follows.
The [direct model](prime_near_precision.md) gives
**139,017–159,354 years for 50%** on one M4
thread and one T4 at pilot rates with independent
final survivors, proof and replay.

The December 20 [EFF listing](https://www.eff.org/awards/coop)
and [rules](https://www.eff.org/awards/coop/rules)
checks apply. The $150,000 award requires a distinct
prime of at least 100 million decimal digits.
Priority uses the earliest verifiable UTC proof.
Supply a reproducible deterministic proof, public
methods and code, hardware and timing details,
unrestricted redistribution, independent checking
and the citation and abstract of a paper published
after EFF-approved refereed review. No qualifying
discovery or claim.

## Next decisive experiment

Equation (7) turns a common shift into an interval
on the inverse conic. Test a change of variables
that couples different slopes, using exact integral
conic symmetries on the direct and inverse intervals.
Require a value for the unknown absolute bit after
all boundary pieces, half turns and cuts are charged.
Reject any scheme leaving an independent interval
per prefix or needing an unknown bit at the same
depth. An improvement to calibration alone would
still require affordable acquisition of final labels.
