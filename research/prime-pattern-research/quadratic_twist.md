# Joint four-square extraction at the square target

## Protocol · 2026-12-18

Use the [one-layer family and schedules](quadratic_single.md).
Keep the same parameters, order proof, group queries and
cost scenarios, except when a test explicitly conditions
a start. The output is bit four of a count on one exact
four-square shell. Estimate the cost of recovering a
specific signed slope class after every transformation.

1. Form a single binary cube with simultaneous variables
   for the total squared length and the signed product.
   Check all \(A=7\bmod8\) through 511 against unrestricted
   four-square counts modulo 32. Compare the direct cube,
   binary Frobenius and the two oriented Gaussian lists.
   Retain the exact progression even for noncoprime
   controls, treating its interpretation as a prime bit
   only on the previously admitted inputs.
2. In characteristic two put \(h=Y+Y^{-1}\) and write
   Laurent polynomials as \(P(h)+YQ(h)\). Test extraction
   of an entire dyadic layer by one coefficient, then
   its signed refinement, including contamination from
   higher layers. Preserve the odd part of the group
   modulus in a separate variable. Compare with direct
   residue counting at all widths 1 through 12 on small
   shells, and on synthetic signed powers through 512.
   Include negative indices, zero, repeated values,
   odd child widths and mixed odd/dyadic widths. Count
   the required high coefficient indices, ordinary
   products and inverse transforms.

3. Test the prime-researcher linear twist at 17 and its
   variants on all shells through 511 and a larger
   subset with \(A=-1\bmod 64\). For the favorable
   \(A\) and \(17\mid Z\), check one slice per orbit
   and the reduction using two linear phases. Include
   square residues of \(A\), inputs off the progression
   and cells at multiples of \(17^2\). Price changes
   in sampling, precision, inverse evaluations and
   the remaining modulus. Require explicit treatment
   of any extra premise on the random start.
4. Try to cancel whole signed-permutation orbits after
   imposing the exact norm and progression. Examine
   whether several eligible cells can survive in one
   orbit at \(A=-1\bmod 2^m\). Check all odd/even
   patterns on the small shells and explicit examples
   at 8191. Require a proof or a finite risk bound
   before pruning any target cell.

Use single-core small arithmetic. No new prediction
holdouts or target-size modular powers. Retire explicit
tables whose construction alone exceeds the time bound,
including any tables needed before cancellations.

## A single binary cube

Let \(A=7\bmod8\), \(Z\) a multiple of eight and
\(s=1+4i\). In the binary field form
\[
 H(q,Y)=\sum_{u=1\bmod4,\ k\in\mathbb Z}
       q^{u^2+2k^2}Y^{uk}.
\]
Each coefficient of \(q\) is a finite Laurent polynomial.
Using \(H^3=H(q,Y)H(q^2,Y^2)\), write the second
pair as \(w,l\). At \(q^A\), the equation
\(3+2k^2+4l^2=7\bmod8\) makes \(k\) even and \(l\)
odd. At \(Y^e\) with \(4\mid e\), \(e=uk+2wl\)
also forces \(k/2\) odd. Put \(k=2T,\ l=V\).
This is precisely the [normalized count](quadratic_single.md)
at \(z=2e\). Thus for \(i=a\bmod b\) the desired
answer is the sum of coefficients of \(H^3\) at
\[
 q^A,\quad e=e_0\bmod 4Db,\qquad
 D=Z/2,\quad e_0=D(1+4a).
\]
The cube works for every start without a new wheel
condition. Its formal expansion still has large support.

### One coefficient for the entire dyadic condition

Write \(4Db=2pM\) with \(p\) a power of two and
\(M\) odd. Record \(e\bmod M\) by a cyclic variable
\(W\) via \(Y\mapsto YW\). At \(W^{e_0\bmod M}\)
and \(q^A\), write the remaining Laurent polynomial
as \(P(h)+YQ(h)\), \(h=Y+Y^{-1}\).
The relation \(Y^2=1+hY\) gives a two-coordinate
calculus over binary polynomials. Put
\(Y^j=P_j+YQ_j\). Then
\[
 Q_j=(Y^j+Y^{-j})/h,\qquad P_j=Q_{j-1}.
\]
For \(j\ne0\) write \(|j|=2^t m\) with \(m\) odd.
Every power in \(Y^m+Y^{-m}\) as a polynomial in
\(h\) is odd and the linear coefficient is one.
This follows from the two-term Chebyshev recurrence.
Frobenius multiplies the degrees by \(2^t\). Hence
\([h^{p-1}]Q_j\) is one exactly when \(v_2(j)=\log_2 p\).
For \(j=0\) it is zero.

Choose \(c=p-e_0\bmod 2p\). In the product
\(Y^c(P+YQ)\) take the coefficient of \(Y\) in
the two-coordinate basis. The answer is a **single**
coefficient
\[
 [h^{p-1}]\left(PQ_c+QP_c+hQQ_c\right).
\]
Indeed \(v_2(e+c)=\log_2 p\) selects precisely
\(e=e_0\bmod2p\). This also handles negative powers.
The full-block index \(p-1\) is at least
\(2^{55365475}-1\). Even with one requested coefficient,
a dense truncated product is out of range. The odd
projection can be done by cyclic convolution, or by
a full inverse sum over \(M\) characters in a suitable
binary extension. The latter has at least \(L\)
terms at the full block, where \(L\) is the split
primorial with more than a million distinct factors.
No sparse product oracle is assumed.

### Shared refinement and a failed shorter formula

For all dyadic children of a fixed odd projection,
write \(D=2^t m\) with \(m\) odd, \(2^k\parallel b\).
For \(r=0,\ldots,2^k-1\), put \(d=2^t(2r+1)\).
Two moments at this depth are
\[
 E_r=[h^{d-1}]Q,\qquad
 O_r=[h^d]P+\sum_{j=1}^t[h^{d+2^j-1}]Q .
\]
The first attempt kept only \(j=t\) in the correction.
For \(e=6,\ D=4,\ b=1,\ a=0\) the polynomial pair is
\((1+h^2+h^4,h+h^5)\). It needs the term at \(h^5\).
The shorter formula failed on 29,156 signed controls.

For a single power \(e=2^t(2v+1)\), these moments
are \(\binom{v+r}{2r}\) and \(\binom{v+r}{2r+1}\)
modulo two. They vanish at every other valuation.
To verify this, for \(e=2^a m'\), \(m'\) odd,
use \(Q_e=h^{2^a-1} Q_{m'}^{2^a}\) and
\[
 P_e=P_{m'}^{2^a}
   +Q_{m'}^{2^a}\sum_{j=1}^a h^{2^a-2^j}.
\]
At degree \(d\) the second sum contributes only for
\(j\le t\). Each such term cancels its shifted \(Q_e\)
coefficient. Terms with \(j>a\) in the correction
are zero by the support of \(Q_e\) when \(j\le t\).
What remains follows from the Chebyshev recurrence
\([h^l]Q_n=\binom{(n-1+l)/2}{l}\) when \(n-1,l\)
have equal parity, zero otherwise. For negative indices
use the generalized integer binomial identity, or
\(Q_{-n}=Q_n\). At \(e=0\) both moments vanish.

Let \(\delta=\lfloor m/2\rfloor\bmod2\). Use \(O_r\)
if \(\delta+r\) is odd and \(E_r+O_r\) otherwise.
This selects \(v=\delta\bmod2\) because \(O_r\)
equals \(E_r\) times the low bit of \(v+r\).
Writing \(v=\delta+2J\), the resulting moments have
matrix \(\binom{J+\lfloor(\delta+r)/2\rfloor}{r}\)
modulo two on \(J\bmod2^k\). The usual binomial basis
has unit triangular evaluation matrix. Each row shift
adds only lower-degree rows by Vandermonde, so inversion
is exact. The wanted class has
\(J=ma+\lfloor m/4\rfloor\bmod2^k\).
This reconstruction pays for \(2^k\) moments, up to
\(t\) corrections each and a binary matrix inverse.
The translated formula avoids those extra operations
for a single answer.

[The cube replay](quadratic_cube.py) compared direct
multiplication, Frobenius, the Gaussian enumeration
and 163,392 unrestricted points on 64 shells. For 20
odd projection moduli there were 4,828 occupied input
cells with 76,608 set bits, 83,613 two-coordinate
products and 21,611 occupied output cells summed over
the runs. Both reconstructions matched all 202,776
signed powers after the odd filter and all 39,936
group bits, including 5,710 ones.

## A linear phase at 17

The prime-researcher agent observed that \(\zeta_8\)
can be sent to \(2\bmod17\) and its inverse to 9.
For a four-square point \((a,b,c,d)\) with
\(z=a(b-d)+c(b+d)\), put
\[
 t=a+2b+4c+8d,\quad t'=a+9b+13c+15d\bmod17 .
\]
Then \(tt'=A+11z\bmod17\). Impose
\((A/17)=-1\). The wheel includes 17, so \(17\mid z\)
on every queried group. Rotation multiplies \(t\)
by 2, generating all eight nonzero squares. Reflection
swaps \(t,t'\). Since they have opposite quadratic
characters, every 16-point orbit sees every nonzero
value of \(t\) once. Restricting to \(t=1\), or
weighting by \(\xi^t\) at a primitive seventeenth
root in the field of 256 elements, gives exactly one
per orbit in characteristic two.

When 17 divides the progression modulus exactly once,
drop that factor and require \(t=1,\ t'=A\bmod17\).
On the coarser group these two linear conditions restore
the missing digit and select one point. To see the
transform cost, put \(S(r,s)=\sum\xi^{rt+st'}\)
over the coarse group at fixed shell. Rotation,
reflection and Frobenius give
\[
 S(r,s)=S(2r,9s)=S(s,r),\qquad S(r,s)^2=S(r,4s).
\]
The origin vanishes. If \(rs\) is a nonzero square,
a rotation-reflection fixes the frequency and acts
freely on points, giving zero. The two axis orbits are
represented by \((1,0),(3,0)\). For nonsquare products,
rotation and swap are transitive at fixed product.
Multiplication by four leaves two cycles of length
four, represented by \((1,3),(1,6)\).
Thus four twist sums recover all 160 potentially
nonzero frequencies. The inverse at \((1,A)\)
uses weights \(\xi^{-r-As}\), with normalization one
in the binary field. Higher powers of 17 require
additional information about the missing digit.

Conditioning costs half of the wheel classes at 17.
Use \(1/42\) as a lower bound for acceptance and
4,096 proposals, retaining the earlier exhaustion
allowance. At least \(2^{141096326}\) parameter pairs
remain. In the earlier false-hit Bonferroni proof,
replace the excluded fraction \(1/17\) by \(9/17\).
The main wheel factor halves on both sides, and the
tail \(27^{129}/129!\) remains below \(2^{-100}\).
The middle and large errors can double within the
same \(1/5000\) budget. Any prime moment assumptions
must apply to this new start law. The binary cube
and the [support estimate](quadratic_support.md) use
the original law and need no such condition.

[Checks](quadratic_linear.py) at \(A\le511\), then
\(A=-1\bmod64\) through 2047 and at 8191 found
651 uniform fibers with 15,008 points, including 24
at nonzero multiples of 289. The single twist failed
on 242 square-residue and 3,650 off-grid controls.
All 704 occupied coarse groups with one factor of 17
matched after the four-twist inverse, including 114
ones. Discarding a higher digit gave 320 failures in
461 controls. Independent agent enumeration using
\(\xi=53\) in the field with modulus 0x11b checked
1,002 coarse groups through 1023 with \(Z=136\) and
widths 1, 2, 3, 5 and 8. The primary replay used
\(\xi=47\) in the same field.

## Exact projective linearization

Let \(r=(a,c),\ s=(-b-d,b-d)\), with \(J\) the
quarter turn \((x,y)\mapsto(-y,x)\).
Then \(\det(r,s)=z\) and \(|r|^2+|s|^2/2=A\).
For a group \(z=z_0\bmod M\), \(M=4b_0Z\), choose
\(\lambda=z_0/A\bmod M\) even, assuming
\((A,M)=1\) and \(8b_0\mid Z^2\). These premises hold
for the whole block and its dyadic children. For general
widths take the largest divisor of the width satisfying
the premises, and test the remaining digits separately
on the resulting linear sections.

The transformed rows
\(r'=r+(\lambda/2)Js,\ s'=s-\lambda Jr\) satisfy
\[
 \det(r',s')=(1+\lambda^2/2)z-\lambda A
   =(1+\lambda^2/2)(z-z_0)\bmod M .
\]
Here \((\lambda^2/2)z_0\) vanishes by the divisibility
assumption, and \(1+\lambda^2/2\) is a unit at primes
dividing \(Z\). Use this reduction only where the
multiplier is a unit. At any such prime dividing the
modulus, a unit entry exists locally by the norm and
the invertible row transformation. At two, \(r\)
is primitive and \(\lambda/2\) even. Thus determinant
zero means the rows lie on a **unique** common projective
line, by a unit pivot over each prime power and CRT.
This gives two linear constraints per line. The replay
checked 44,992 comparisons with 992 hits.

Even the dyadic part has exponentially many locally
admissible directions. For \(K=2^{m/2}\mid Z\),
the desired shift vanishes modulo \(K\) in the
unshifted determinant. Each line \((1,k)\) with
\(k=2\bmod4\) admits \(r=u(1,k), s=2(1,k)\)
at the dyadic level. Solve
\(u^2=A/(1+k^2)-2\bmod K\), whose right side
is one modulo eight. This also makes \(b,d\) integral.
The norm is correct modulo \(K\). These give
\(2^{55365473}\) locally feasible directions before
the exact norm. The [small expected intersection](quadratic_support.md)
concerns the exact integer shell.

## Signed permutations at the exact norm

Let \(K=\sqrt F,\ U=\sqrt X\) for this section only.
Take one unordered multiset of four absolute coordinates.
It contains one even entry of valuation one and three
odd ones. In the canonical orientation the two entries
\(b,d\) are \(3\bmod4\) and differ by \(4\bmod8\).
They must have opposite square classes modulo 16.
Thus an orbit with all odd squares equal modulo 16
cannot contribute. Otherwise sign the odd entries to
be \(1\bmod4\), and let \(x\) have the unique square
class, with \(y,z\) the other two. Now
\(8\mid y-z,\ x-y=x-z=4\bmod8\).
For this section \(z\) denotes a coordinate.
Write \(e\) for the signed even entry. Up to the
overall slope sign the only possible values are
\[
 y(x-z)\pm e(x+z),\qquad z(x-y)\pm e(x+y).
\]
In either pair each summand has valuation two, so
one choice has valuation three and the other at least
four. At most two cells survive the initial test.
Repeated coordinates can duplicate a description.

### Why even a second surviving cell is rare

For two distinct normalized cells to survive, after
absorbing signs into \(e\) there must be
\[
 L_y=y(x-z)+e(x+z),\quad
 L_z=z(x-y)+\delta e(x+y),\qquad \delta=\pm1
\]
both divisible by \(K\). If \(\delta=1\), subtraction
gives \(y=z\bmod K\) since \(x-e\) is odd.
If \(\delta=-1\), eliminate \(e\) to get
\((y+z)(x^2-yz)+x(y-z)^2=0\bmod K\).
Writing \(t=y/z,\ v=x/z\bmod K\) gives
\[
 v^2+\frac{(t-1)^2}{t+1}v-t=0\bmod K/2.
\]
The linear coefficient is divisible by 32, so completing
the square leaves an odd right side. There are at most
eight possible \(v\bmod K\). Since \(x+z\) has valuation
one, \(L_y\) leaves at most two choices of \(e/z\).
The norm \(A=-1\bmod K\) determines the square of
the unit \(z\), giving at most four roots. Thus across
both cases there are at most \(65K\) residue pairs
\((y,z)\). Each coordinate has at most \(3U/K\)
integer lifts, giving fewer than \(2^{10}X/K\) pairs.

Fix two nonzero signed slope multipliers \(u,v\)
of absolute value below \(2R\) with \(uL_y=vL_z\).
There are fewer than \(2^{52}\) ordered choices.
Put \(t=u-\delta v,\ p=uz-\delta vy,\ r=uy-vz\).
If \(t\ne0\), the equality gives
\[
 (tx+p)(te+r)=pr-t(v-u)yz .
\]
The right side has magnitude below \(2^{53}X\).
When nonzero, there are at most twice its divisor
count solutions. The divisor count is below
\(2^{14000000}\) by charging 28 bits per prime below
\(2^{12}\) and at most \((n+53)/12\) factors with
multiplicity above it. For zero right side, the
coefficient of \(y^2\) is \(-\delta uv\ne0\).
There are at most \(6U\) pairs on the resulting two
lines. One of \(x,e\) is fixed, and the other's square
is fixed modulo \(K\). This leaves at most eight
residues since \(v_2(e)=1\), giving at most \(48U/K\)
choices for the two possible branches together.

If \(t=0,\delta=1\), then \(y=z\) and the two
descriptions coincide. If \(t=0,\delta=-1\), the
equation becomes
\(x(y+z)+e(z-y)=2yz\).
With \(g=\gcd(y,z)>0,\ M=\max(|y|,|z|)/g\),
the primitive step is
\((\kappa,\lambda)=((y-z)/(2g),(y+z)/(2g))\).
Here \(4\mid\kappa\) and \(\lambda\) is odd.
The quantity \(\lambda x-\kappa e\) is constant
on the line. Since
\[
 (\kappa^2+\lambda^2)(x^2+e^2)
  =(\kappa x+\lambda e)^2+(\lambda x-\kappa e)^2,
\]
the norm fixes the first square modulo \(K\).
Its root has valuation one, hence at most eight
parameter classes survive. The parameter interval
has length at most \(4U/M\). Sum the constant eight
over the \(2^{10}X/K\) eligible pairs and the remainder
over all pairs, using at most \(8M\) primitive pairs
of height \(M\) and \(U/M\) choices of \(g\). This costs
at most \((8192+256(1+\log U))X/K\).

Each surviving tuple with fixed slopes determines at
most one \((A,Z)\). All counts together, allowing 73
bits for slopes, signs and constants outside the divisor
bound, are below \(2^{124731020}\). Divide by the
original supply \(>2^{141096327}\). With probability
greater than \(1-2^{-16365300}\), no absolute
permutation orbit has two distinct surviving cells.
This rules out substantial cancellation by those
permutations within a block. No target is excluded
on this basis.

[The permutation replay](quadratic_permutation.py)
checked 751 absolute orbits across the small shells
and 8191, with 860 eligible cells at divisibility by
16 and nine repeated-slope doubles. At 8191, six
orbits still had two cells at \(K=64\) with coprime
values. For example \((3,39,81,10)\) gives two
at 2496. The opposite-sign elimination passed 62
small residue checks.

## Reproduction and decision

Use the [one-core command](quadratic_prefix.md).
The primary low-priority M4 runs were

| File | Wall seconds | CPU seconds | Peak RSS bytes |
|---|---:|---:|---:|
| quadratic_cube.py | 2.21 | 2.18 | 36,438,016 |
| quadratic_linear.py | 1.18 | 1.16 | 53,510,144 |
| quadratic_permutation.py | 0.61 | 0.52 | 49,758,208 |

Pilots and independent checks were additional. No
screened slot received a new target label. The original
direct search projection remains 400,722 T4-years at
the 1 ms doubling scenario. The main positive change
is the [upper bound on the number of outputs](quadratic_support.md)
when both conditions are imposed. Explicit directions,
permutations and dense high coefficients remain too costly.
