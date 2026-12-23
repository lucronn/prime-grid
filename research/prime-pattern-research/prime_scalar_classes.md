# Odd residue blocks of the quarter scalar

## Protocol · 2026-12-19

Use the [projected quarter scalar](prime_shared_scalar.md)
on its physical slope progression. Group both coordinates
modulo \(d=D/e\) and let the two contiguous lift
indices run from zero to \(e-1\). The test is whether
equal weights cancel in pairs, or a whole block vanishes
after the field sum. Compare a current divisor of the
actual stride with a grouping that would require a new
slope constraint. Keep both field phases and the parity
of the quotient. Count complete block sums separately
from coincidences between different blocks.

Write \(H=332192840,\ l=2^{21}-1=7^2\cdot127\cdot337\).
Here \(D=R/4\) is divisible by \(16l\) and by five.
At every sampled address,
\[
 r=5\bmod16,\qquad r=1\bmod5,\qquad
 r=-5/16\bmod p\quad(p=7,127,337).
\]
The second condition follows from \(A=2\bmod5\) and
\(r=(A-31)/96\). In particular \((r,l)=1\), and
\(\pm r\) are both nonsquares modulo 337.
Let \(U^4=\beta\) in the first phase. The second phase
is obtained by replacing \(U\) by \(U^3\). Both have
order \(l\). For \(n=1\bmod16,\ 0\le n,v<D,\ nv=r\bmod D\)
put \(c=(nv-r)/D\). We use
\[
 W(n,v,c)=
 \frac{U^c}{(1+U^n)^2(1+U^v)^2}
 \begin{cases}
 U^n+U^v,&c\text{ even},\\
 1+U^{n+v},&c\text{ odd}.
 \end{cases}                                                    \tag{1}
\]
This is the logarithmic derivative weight of the
original calculation, with its fractions combined.
All statements below apply to every physical address
under the stated divisibility conditions. They require
no distributional hypothesis on primes.

## Exact lift calculation

Assume \(e\) odd, \((e,l)=1,\ 16l\mid d\). Fix
\(0\le n_0,v_0<d,\ n_0=1\bmod16,\ n_0v_0=r\bmod d\).
Put \(a=(n_0v_0-r)/d\). For \(0\le x,y<e\),
\[
 n=n_0+dx,\qquad v=v_0+dy,\qquad
 ec=a+v_0x+n_0y+dxy .                                      \tag{2}
\]
Retain exactly the pairs where the right side is
divisible by \(e\). In particular
\[
 c=a+x+y\bmod2,\qquad
 c=e^{-1}(a+v_0 x+n_0 y)\bmod l.
\]
The denominator in (1) is common to the entire
block. Thus its sum, up to a common nonzero factor
\(U^{a/e}/((1+U^{n_0})^2(1+U^{v_0})^2)\), is
\[
 \sum_{x,y} X^yY^x
 \begin{cases}
 X^e+Y^e,&a+x+y\text{ even},\\
 1+X^eY^e,&a+x+y\text{ odd},
 \end{cases}
 \qquad X=U^{n_0/e},\quad Y=U^{v_0/e}.                       \tag{3}
\]
Division in the exponents of \(U\) is modulo \(l\).
The parity in (3) came from the integer equation,
before that reduction.

### Equal-weight cancellation within a block

Two original lifts of one block have the same
**pair of field values** precisely when their
quotients agree modulo \(2l\). To prove the only
difficult direction, put \(b=U^{n_0},\ f=U^{v_0}\).
Both \(b+f\) and \(1+bf\) are nonzero by the
nonsquare conditions at 337. Equality across
opposite parities in both phases would imply
\[
 \left(\frac{b+f}{1+bf}\right)^3
                      =\frac{b^3+f^3}{1+b^3f^3}.
\]
Clearing and dividing by \((b+f)(1+bf)\) leaves
\(bf(1+b)^2(1+f)^2=0\), impossible. At fixed
parity equality is just equality of powers of
\(U\), giving the criterion.

For \(e=3,5\), distinct lifts can **never** meet
that criterion. Indeed equality would give
\[
             r(x-x')+n_0^2(y-y')=0\bmod337
\]
by (2). A zero difference forces both differences
zero. All nonzero differences here are among
\(\pm1,\pm2,\pm3,\pm4\), all squares modulo 337
by quadratic reciprocity. The equation contradicts
the nonsquare character of \(r\). This applies
also to nonunit first coordinates. The divisor
five is always available. The divisor three can
be used when \(3\mid D\).

## A complete-sum obstruction for \(e=5\)

Now take \(d=D/5\). The lift set is a partial
permutation of the five possible \(x,y\).
If \(5\nmid d\), then
\((n_0+dx)(v_0+dy)=1\bmod5\) gives exactly four
pairs, omitting the unique zero of each factor.
If \(5\mid d\), both \(n_0,v_0\) are units at
five and (2) gives an affine permutation with
all five pairs. In either case the \(y\)'s are
distinct, and so are the \(x\)'s.

Take unit first coordinates \(n_0\bmod d\) and
first impose
\[
                         v_0=-5 n_0\bmod l .                \tag{4}
\]
Then \(Y=X^{-5}\). In (3), each pair contributes
one of the following two Laurent polynomials
with \(t=y-5x\):
\[
 \begin{array}{c|l}
 c\text{ even}&X^t(X^5+X^{-25})\\
 c\text{ odd}&X^t(1+X^{-20}).
 \end{array}
\]
Different pairs have disjoint exponent sets modulo
five since the exponent residue is \(y\). The
formal sum is therefore nonzero. Its exponents
all have parity \(a+1\bmod2\) and belong to
\([-45,9]\). Strip the lowest monomial, then
take the formal square root. The result has
degree at most 27. It cannot vanish at both
\(X\) and \(X^3\). These elements have order
\(l\) and disjoint Frobenius orbits of size 21
since three is not a power of two modulo \(l\).
Vanishing at both would require degree at
least 42. The same proof applies on imposing
\(n_0=-5v_0\bmod l\) instead, interchanging
the roles of \(x,y\) in the polynomial argument.

To count these blocks, (4) requires
\(n_0^2=-r/5\bmod l\). The right side equals
\(1/16\) at each underlying prime, yielding
two roots apiece, with unique lifts at \(7^2\).
The swapped condition has eight roots also,
disjoint since \(25\ne1\bmod337\).
Each root fixes a unit class modulo \(l\).
The extra condition \(n_0=1\bmod16\) gives
exactly \(\varphi(d)/(8\varphi(l))\) first
coordinates per root and \(v_0\) is unique.
The total guaranteed nonzero 42-bit blocks is
\[
                2\varphi(d)/\varphi(l)>2^{H-83}.            \tag{5}
\]
Here \(\varphi(d)\ge\varphi(D)/5\) and the
[scalar size bound](prime_shared_scalar.md)
gives \(\varphi(D)>2^{H-60}\).

### Surviving even in each component separately

Under (4) factor \(X^{-25}(1+X^{10})\) out of
the Laurent sum. It is nonzero at both phases.
The remaining terms are
\[
 \begin{array}{c|l}
 c\text{ even}&X^t(1+X^{10}+X^{20})\\
 c\text{ odd}&X^{t+5}(1+X^{10}) .
 \end{array}
\]
They still have distinct exponent residues for
different pairs, and one common parity. Their
total span can exceed 40 only when \(x=0\)
and \(x=4\) are both present with even \(c\).
Otherwise the maximum is at most 19 or the
minimum is at least \(-15\), compared with the
unrestricted endpoints \(-20,24\). With both
extremes present and even, a span above 40
requires \(y_0-y_4\in\{2,4\}\), where \(y_x\)
is the partner of \(x\).

* For \(5\nmid d\) restrict to \(5\mid n_0\).
  Then \(x=0\) is absent.
* For \(5\mid d\) restrict to \(n_0=\pm2\bmod5\).
  Then \(y_x=y_0+x\bmod5\), since the slope
  is \(-v_0/n_0=-1/n_0^2\bmod5\). Hence
  \(y_0-y_4\in\{1,-4\}\).

After the monomial shift and square root the
nonzero polynomial now has degree at most 20.
It cannot vanish in **either** field.
In the second case exactly half of the classes
in (4) survive the added selection. In the
first case the number is
\[
            \frac{\varphi(d)}{5\varphi(l)}
                    \ \pm\ 8\cdot2^{\omega(d)} .
\]
Indeed for each root use the CRT for its
class modulo \(16l\) and zero modulo five,
then inclusion and exclusion on primes of
\(d\) outside \(16l\). Each resulting count
has rounding error at most one. Since
\(\omega(d)\le 2+H/2\), this error is less
than \(\varphi(d)/(30\varphi(l))\). In both
cases the guaranteed number of blocks is at
least
\[
             \varphi(d)/(6\varphi(l))>2^{H-86}.             \tag{6}
\]
Every lifted first coordinate of these blocks
is a unit modulo \(D\), including when
\(5\mid n_0,\ 5\nmid d\).

## What can still cancel

These bounds price listing separate nonzero
block sums, even with free detection. At 320
decimal GB/s and one bit per block, (6) exceeds
\(2^{H-153}\) years. Equality between **different**
blocks is a separate issue. In fact one may
group the entire original sum by
\((n\bmod l,v\bmod l,c\bmod2l)\), yielding at
most \(2l\varphi(l)\) signatures since
\(v=r/n\bmod l\). Exchange and simultaneous
negation give four equal weights per orbit:
negation sends \(c\) to the class with the same
parity and residue \(c-n-v\bmod l\). Each orbit
has size four by the nonsquares at 337. Thus
after unrestricted pairwise cancellation across
all indices there need be at most
\(l\varphi(l)/2\) representative terms.
The bijections here are on the **signatures**.
They do not assume symmetric multiplicities in
the original oriented sum.

Computing just one signature parity still asks
for the parity in the box \(0\le n,v<D\) with
\(n=1\bmod16,\ n=n_*\bmod l\) and
\[
                 nv=r+D c_*\bmod 2lD .
\]
This retains the integer cutoff and the full
quotient parity. The signature count gives no
price for obtaining those parities. The separate
link to the clipped norm and the collective
evaluation both remain open. No change is made
to the 16,096,586–17,645,511 second allowance
or to the existing discovery estimates.

## Small controls proposed for replay

Try \(l=31,\ D=5\cdot128l,25\cdot128l\) with
\(r=5\bmod16,\ r=1\bmod5,\ r=-5/16\bmod l\).
For every unit \(n_0=1\bmod16\), find \(v_0\)
and compare direct lifting, (1) and (3).
Check the four- and five-pair counts. In (4)
form an exact binary exponent dictionary and
check its nonempty support, parity and span
after extracting the common factor on the
selected smaller sets. The small field has
degree five and need not have the physical
nonvanishing property.

At the actual \(l\) use the seven lifts of
\(-5/16\bmod(7\cdot127\cdot337)\) modulo \(l\).
Find the eight roots for each orientation by
CRT and check the public phases on small
patterns. In the \(5\nmid d\) branch vary
\(n_0,v_0\bmod5,\ d\bmod5\ne0\), using
\(a=(n_0v_0-1)/d\bmod5\). In the \(5\mid d\)
branch take \(n_0v_0=1\bmod5\) and vary
\(a\bmod5\). Test both possible parities of
\(a\). Reducing \(c\) modulo \(l\) before
extracting its parity is an adverse control.
This note is analytic and contains no timed runs.
