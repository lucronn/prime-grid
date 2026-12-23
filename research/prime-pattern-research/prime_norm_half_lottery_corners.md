# A corner of the conic and shorter simultaneous floor sums

## Protocol · 2026-12-20

Continue the [two cubic cycles](prime_norm_half_lottery_sines.md)
for \(f=\Phi_{-1/3}\) and the [four-bit
calibration](prime_norm_half_lottery_toggles.md) on the
two [packet plans](prime_norm_half_lottery_runs.md).
Here \(\Phi_T(t)\) is the 2-adic solution of
\(6v^2-v+8t^2+3t=T\). Keep the target \(T_h=(2^{h-1}-1)/3\)
at odd depths \(h=2d+1\ge5\), and use \(T=1\bmod4\)
as controls for the simultaneous calibration. Require
exact answers and compare independent implementations.
Any failed equality rejects a proposed exact shortcut.

* Split the cubic carry-pair count into two halves
  and subtract its fold to the previous depth. Test
  a direct shifted start and a formula dispensing
  with order by counting a single quarter of the
  output over one quarter of the inputs. Try
  recovering the remaining cross terms from segment
  endpoints, transition counts and lower-depth words.
  For an obstruction seek witnesses on actual orbits
  at both physical depths, including a bound for
  the number of distinct small segments. Check
  relative phases and their cyclic ranks separately.
  Use all integer depths 3 through 15 on the canonical
  orbit. Compare with a direct inverse table, check
  full relative phases at least through depth 8,
  and test the first small counterexamples. Require
  all terms, including the initial lift and the
  price of computing a jump or a segment reply.
* Move from one bit to all six moment sums used
  by the four calibration bits. On a progression
  with an odd slope and length \(m=2^d\) combine
  shifted floors of modulus \(8m\) when they are
  consecutive along that slope. Permit other
  dyadic moduli and lengths that are multiples of
  \(m\). Price the number and bit size of floor
  calls. Try sharing the same calls between output
  bits. Compare against the previous \(17m\) calls
  at every \(T=1\bmod4,\ 0\le T<2^h,\ h=5,7,9\),
  then \(T_h,1,5,-7,13,T_h+4\) at \(h=11,13,15\).
  Check through \(h=23\) on the prescribed targets.
  Audit the integer shifts in any concatenation,
  all odd slope classes and the real correction
  at the second-branch cut. Compare the cost of
  Euclidean steps as well as call counts. Credit
  no speedup to an unpriced decomposition.
* Focus on algebra and bounded integer controls.
  Use one low-priority M4 thread. No prime training,
  large label, GPU or cloud run. Reuse the full
  charged screen and direct model. Charge selection,
  deterministic proof and independent replay. Keep
  projected counts separate from measured work.

### Additional controls before the floor replay

A binary span search on the jump masks suggests
four concatenated calls for the main progression
and two more for the shifted cut. Test the implied
\(10m\) cost. Try to beat this by computing the
binary binomial moments of a whole affine period
in the Euclidean algorithm. Since the quadratic
lift contributes an integer \(c k^2\) to the high
quotient, charge it as a weight and try to avoid
even the parity split. Target one common slope
descent per prefix, with separate intercepts for
the real cut when required. Verify every binomial
moment of total degree at most five, initially for
all unit slopes and intercepts on small complete
periods and then signed cases. Check the handling
of negative values and reciprocal endpoints.
Reproduce all six scalars and all four calibration
bits on the same panels. Charge exact divisions,
multiplications on long arguments, the small
binary transforms and their construction. Try to
use exact reciprocity on the inverse column as
a check. No speed claim from counting calls alone.

### Sharing the descent between siblings

The first binary recursion controls passed.
Try visiting only \(m/2\) rotated points, each
with one long slope inversion. Derive its sibling
with a signed half step, then share the descent
since the two slopes agree modulo \(N=2m\).
Check both orientations, all carries through
\(8N\), gates on both sides of the cut and the
extra lift bit used before halving. Compare against
independent roots at every sampled prefix through
depth 15. Keep the two different shifts of the
slope quotient at the top step.

### Work controls after the scalar replay

The grouped moment recursion passed the initial panels.
Isolate the grouped routine so it can be run without
the controls. Measure its warm cost on the same rotated
pairs as the earlier floor formulas, omitting identical
preparation on both sides and reporting that time.
Use the prescribed depth 23. Verify the exact dyadic
slope census on each panel. Try a physical lower bound
on the number of Euclidean levels for this procedure
via the integer remainder attached to each convergent.
Count a large quotient by a congruence interval for
the actual power-of-two denominator. Check this bound
through 14 denominator bits. Compare the total
elementary work to the two packet budgets.

### Caching control

Test whether the exact sequences of small linear maps
can all be stored as a short collection of shared
substrings. Allow arbitrary reuse and any ordering.
Compare linear maps even when the boundary vector
is free. For a lower bound try the inverse branches
\(x\mapsto1/(q\pm x)\) of nearest-integer division,
using eight distinct quotient residues for each sign.
Check the derivative bounds and a finite rational
certificate for exponent .86. Compare complete
signed-quotient traces on small actual dyadic grids.
Allow the possibility that products or aggregate
actions could still be computed without constructing
their ordered factors.

## Result

A complete affine period supports a **15-bit binary
recursion** for the six required moments. One descent
serves two prefixes including their separate real
cuts. At \(h=23\) the calculation used 25,548 Euclidean
divisions versus 841,866 in the previous floor sums.
It also halves the number of long modular inverses
and visits. At the two prize depths that still means
\(2^{55365497}\) or \(2^{83048006}\) visits.

The cubic route yields an exact quarter-square test
for \(A_2\). Counting the points one by one would
cost substantially more. The proofs below distinguish
the cost of a specific representation from the cost
of determining its final bit.

## Canceling the ordered pairs

Write \(R=2^j,\ H=R/2,\ j\ge3\), and \(B_j(t)\)
for bit \(j\) of \(f(t)\), starting at zero. Recall
\[
 P_j=\sum_{0\le t<R} B_{j+1}(t),\quad
 C_j=\sum_{-H\le t<H}B_{j+1}(t)=1+P_j+P_{j-1}.
\]
Bit sums are binary unless specified otherwise.
The [limiting-target calculation](prime_norm_half_lottery_sines.md)
gives \(A_2=C_h\) at \(T_h\), and
\[
 \begin{split}
 U(v)&=5/3-51v+576v^2-2304v^3,\\
 V(t)&=-21-327t-1728t^2-3072t^3,\quad Uf=fV .
 \end{split}
\]
Both maps traverse one cycle at each dyadic precision.
For the unreduced iterates \(v_i=U^i(f(0)),\ t_i=V^i(0)\),
put
\[
 x_i^j=\operatorname{bit}_j(v_i)+\operatorname{bit}_j(t_i)
       = B_j(t_i\bmod R).
\]
The last equality uses the odd derivative of \(f\).
Write \(u_i,w_i\) for the low bits of the output
quotients by \(R\) of \(U,V\) applied to the least
input residues. Their sum \(d_i=x_i^j+x_{i+1}^j\)
is cyclic. For a binary word \(D\), let
\(\Omega(D)=\sum_{2b+1<2a}D_{2b+1}D_{2a}\) over
its positions. The previous formula was
\(P_j=B_j(0)+\Omega(d)\).

Let \(l,r\) be the two length-\(H\) halves of \(d\).
The quotient words fold separately to the lower
depth, since both derivatives are one modulo four.
Thus the lower word is \(l+r\). Subtracting its
ordered-pair statistic cancels both within-half
sums. What remains is the product of the odd sum
of \(l\) and the even sum of \(r\), plus
\(\sum_{2b+1<2a}(l_{2b+1}r_{2a}+r_{2b+1}l_{2a})\).

There is a stronger cancellation. The integer weight
\(W_j\) of \(x^j\) is odd by the folding of \(1+B_j\).
For any cyclic binary word \(x\) of odd weight,
\[
 \Omega(\Delta x)=x_0+\sum_{i\ \mathrm{even}}x_i+
                           \binom{\mathrm{wt}(x)}2\pmod2 .
\]
Indeed the odd prefix before \(2a\) telescopes to
\(\sum_{k=1}^{2a}x_k\). Expanding gives the pairs
among positions other than zero and the diagonal
on positive even positions. Removing position zero
preserves the pair parity at odd weight. Now
\[
 x_i^j+x_{i+H}^j=1+x_i^{j-1}
\]
because the inputs are paired by toggling \(H\) and
\(f(t+H)=f(t)-H\bmod4H\). Thus the even sums
cancel and, over the integers,
\[
 W_j+W_{j-1}=H+2\sum_{i<H} x_i^j x_{i+H}^j.
\]
Using \(4\mid H\) gives
\[
 \boxed{ C_j=\sum_{i<H} x_i^j x_{i+H}^j
      =\#\{0\le t<H: f(t)\bmod4H\in[3H,4H)\}\bmod2.}          \tag{1}
\]
Both bits are one exactly for that top quarter,
using the representative \(t<H\). One may equally
scan \(-H\le v<0\) and invert the other quadratic.
The square has half the side length of the original
centered cell, with a unique partner modulo \(4H\)
for each coordinate. This is an exact count parity
on an intermediate calibration input.

### One shifted walk

Let \(F_j(b)=\Omega(u+S^b w)\), for a left shift
\(S\). Then
\[
 C_j=B_j(0)+F_j(H),\qquad
 F_j(b)+F_j(b+H)=F_{j-1}(b)+1+
                     1_{\{b\ \mathrm{even}\}} B_{j-1}(0).    \tag{2}
\]
For the first equality take the vertical start
\(H\), which is \(V^H(0)\bmod R\). The function
\(t\mapsto f(t-H)\) still intertwines the two maps
modulo \(4R\) because \(V(t-H)=V(t)-H\bmod4R\).
Here \(V'=1\bmod8\) and its higher coefficients
are divisible by 16. Its initial root is \(f(0)\).

For the full identity, take \(g=fV^{-b}\) on
the 2-adic integers, \(z=V^b(0)\bmod R\),
\(c=b\bmod2,\ E=1-c\) and
\(L_j(g)=\sum_{0\le t<R}\operatorname{bit}_{j+1} g(t)\).
The sum of the two output quotients on even steps
is \(1+c\bmod4\). At even \(b\) use the previous
cubic power sum. At odd \(b\) the vertical inputs
switch from even to odd on those steps. The extra
sum is \(\sum_{m<H}(V(2m+1)-V(2m)+1)/R=1\bmod4\)
by substitution. Pairing neighboring steps as in
the derivation of (15) in the previous note gives
\[
 L_j(g)=F_j(b)+c+E\operatorname{bit}_j g(z),\qquad
 \sum_{0\le t<R}\operatorname{bit}_j g(t)=E .
\]
Centering \(g\) changes \(L_j(g)\) by \(E+L_{j-1}(g)\)
by moving the upper half back by \(R\). Its phase
becomes \(b+H\). The initial bit changes by
\(1_{\{z\ge H\}}\), and
\(\operatorname{bit}_{j-1}g(z\bmod H)=
 B_{j-1}(0)+1_{\{z\ge H\}}\). These two changes
cancel, giving (2). Each jump in either cubic can
also be computed on its conic orbit by powering
\(Z\mapsto Z^{-3}\) as below. A jump supplies an
endpoint, with the ordered count still to be priced.

At \(j=3\) the relative-phase word is 10100101,
of order three at one in the binary cyclic ring.
Its two parity subsequences each have order one.
In (2) the period-two correction at length \(H\)
has order at least \(H-2\), and a fold preserves
all orders below \(H\). Induction gives full-word
cyclic rank \(R-3\), and rank \(R/2-1\) on each
parity, at all \(j\ge3\). Only one specified phase
is required for (1).

## Why segment endpoints lose information

Even a very small segment can preserve both endpoint
windows and all lower carries but change the needed
ordered-pair result. Each row below gives the five
states before and after four transitions, on the
two halves, and then the lower states.
~~~text
01000    01110    11001
00010    00100    11001
~~~
Each half has one odd and one even transition.
Both first halves have ordered count zero. The
second halves have counts zero and one. The endpoint
bits and the cross-block count corrections agree.
The following finite bound places both examples on
the actual orbits at each target depth. In particular
the examples do not depend on treating the input
bits as independent labels.

### A bound for consecutive iterates

In this subsection \(j=h,\ s=2^d,\ d\ge2\) is
an arbitrary alignment, \(n=h-d+1,\ Q=2^n\).
Set \(\omega=\sqrt{-3}\) in the unramified quadratic
extension of the 2-adic field. For \(t=sy\) write
\[
 Z=2(12f(t)-1)+(16t+3)\omega,\qquad Z_*=Z(0).
\]
The norm is minus one. The next iterate is
\(-\overline Z^3=Z^{-3}\). At offset \(k\) the
two coordinates with their fixed low \(d\) bits
removed and divided by \(s\) are, up to constants,
\[
 T_k=(Z^{a_k}+Z^{-a_k})/(32s\omega),\qquad
 G_k=(Z^{a_k}-Z^{-a_k})/(48s),\qquad a_k=(-3)^k .
\]
Use the actual integral coordinate functions for
residue tests. The constants only drop out under
differentiation. To impose first-half order include
the index divided by \(s\), given by
\[
 I(y)=\frac{\log(\log Z/\log Z_*)}{s\log(-3)} .
\]
Indeed \(Z^2-1=4(12f-1)Z\), so
\(\nu(\log Z)=1\) using \(\log Z=\tfrac12\log Z^2\),
where \(\nu=\nu_2\). Also
\(\partial_y\log Z=8s\omega/(12f-1)\). The
coefficient of degree \(i\ge1\) of
\(\log Z-\log Z_*\) has valuation at least
\(di+3-\nu(i)\). Expanding the outer logarithm
with \(\nu(\log(-3))=2\), a product of \(k\) terms
of positive degrees \(i_l\) summing to \(i\) has
valuation after division at least
\[
 d(i-1)+2(k-1)-\sum_l\nu(i_l)-\nu(k)
                    \ \ge\ (d-1)(i-1)+2(k-1).
\]
The log ratio is rational over the base field
since conjugation negates both inner logs.
Thus \(I\) is integral and 1-Lipschitz. On orbit
points \(V^i(0)\) with \(s\mid i\) it is \(i/s\).
By the single cycle property this also holds
modulo \(Q\) for every \(y\bmod Q\). The condition
\(I\bmod Q<Q/4\) forces the desired first half.

Take \(L\) consecutive positions \(0\le k<L\).
For specifying \(u\ge2\) leading bits per coordinate
let \(q\) be the least power of two strictly above
\(2L\). Put
\[
 \begin{split}
 V_*&=1+3(L-1)+\nu((L-1)!),\\
 K&=q(d+3)+V_*+u-d-3,\qquad
 b=\lfloor(n-K-2)/q\rfloor .
 \end{split}
\]
Every prescription occurs on an aligned first-half
segment provided
\[
 b>2L(u+1)+3+\lceil\log_2(n+q)\rceil .                       \tag{3}
\]
To see this, take an integer linear combination of
the \(2L\) coordinates and the index. In the Fourier
test below all its nonzero frequencies have valuation
at most \(u\). For
\(D=Z\partial_Z=(12f-1)\partial_y/(8s\omega)\),
the Laurent part uses distinct powers \(\pm3^k\).
If a coordinate frequency occurs, at least one
Laurent coefficient has valuation at most \(u-d-3\)
by summing or subtracting the two at that position.
Derivatives \(D^j,\ 1\le j\le2L\) recover the
coefficients times units with valuation loss at most
\(V_*\). This is Vandermonde interpolation, since
the opposite sign at each offset contributes one
factor of two in the product of differences, and
the two signs at a different offset contribute
\(3+\nu(|k-l|)\) together by factoring \(9^{|k-l|}-1\).

For the index term,
\[
 D^j I=\frac{(-1)^{j-1}(j-1)!}{s\log(-3)(\log Z)^j}
\]
has valuation \(-d-3-\mathrm{wt}_2(j-1)\). It is
uniquely smallest at \(j=q\) among \(1\le j\le q\).
Apply \(D^{q-2L}\prod_{k<L}(D^2-9^k)\) to kill
the Laurent part and constants. Its leading index
term dominates. Thus if all the first \(q\)
derivatives under \(D\) had valuation above
\(V_*+u-d-3\), so would the separate index terms.
This contradicts interpolation, or the index bound
alone for a pure index frequency. Because
\(2^{d+3}D\) has integral analytic coefficients,
some ordinary derivative of order \(1,\ldots,q\)
has valuation at most \(K\).

The shifted sections have Taylor coefficient
valuations at least \(i-1\) in degree \(i\ge1\),
by composition and the index bound above.
As in [the finite sum proof](prime_norm_half_lottery_sines.md),
truncate through degree \(n+q\). Some divided
derivative of its derivative, of order at most
\(q-1\), has valuation at most \(K\). Remove
the balls of valuation at least \(b\) about the
derivative roots. Outside these balls the derivative
valuation \(v\) is at most \(K+(q-1)b\) by the
product formula. Translation by \(2^{n-1-v}\)
preserves each good valuation stratum and flips
the character, since \(n-1-v\ge b+1\). The
normalized sum has magnitude at most \((n+q)2^{-b}\).
On each prescribed interval use the triangular
autocorrelation of a half-length box, centered
on the interval and scaled to peak one. Its
Fourier absolute sum is one, its mean \(2^{-u-1}\)
and its nonzero frequencies have valuation at most
\(u\). The quarter index constraint costs three
more bits of mean. This proves (3).

For the two examples take \(L=5,\ d=\lfloor h/32\rfloor\)
and \(u=\lfloor h/1024\rfloor\). The margins in
(3) are 2,372,192 and 3,558,288 bits. Set the top
two vertical bits to zero and the horizontal bits
to the prescribed \(x^h,x^{h-1}\), with the other
window bits fixed. The XOR rule for the two
coordinates holds separately at each depth.
The second half is determined by the fold.
Both endpoints also agree in their second-half
coordinate windows. Indeed \(U^H,V^H\) shift
by \(H,3H\bmod4H\) respectively from
\(U^2(0)=2,\ V^2(0)=6\bmod8\) and doubling,
using the even iterates' derivatives one modulo
eight and nonlinear coefficients divisible by four.
The low \(d\) bits of each coordinate are fixed
at every offset by the alignment.

At \(L=2049,\ d=100,\ u=2\) the margins are
1,088 and 7,846 bits. Thus every pair of 2,048-bit
transition words at the two depths occurs with
these aligned starts. Listing all such words
would require at least \(2^{4096}\) entries. This
argument concerns local summaries and explicit
word tables, leaving (1) available for global
cancellation.

## All six moments in one Euclidean descent per pair

Return to \(h=2d+1,\ m=2^d,\ N=2m,\ M=mN\).
This section works at any odd \(T\). The four
bits describe the third-bit diagonal at \(T=1\bmod4\).
For a prefix \(t_0=-M/2+r,\ 0\le r<m\), set
\[
 \Phi_T(t_0)+M/2=u+mb,\quad 0\le u<m,\qquad
 p=12\Phi_T(t_0)-1,\quad D=-(16t_0+3)/p,\quad
 \epsilon=t_0\bmod2 .
\]
For \(0\le k<N,\ t=t_0+mk\), the
[quadratic lift and real cut](prime_norm_half_lottery_toggles.md)
give the two high displacements
\[
 \begin{split}
 K&=1+\lfloor((2M-1)/3-u)/m\rfloor,\qquad c=3+4\epsilon,\\
 X&=\lfloor(Dk+b)/N\rfloor+c k^2\pmod8,\\
 X'&=\lfloor(Dk+b+N-K)/N\rfloor+c k^2\pmod8.                 \tag{4}
 \end{split}
\]
Use \(D,b\bmod8N\). For each prefix let \(a_j\)
be the parity sum of \(\binom{X+1}j\), and \(a'_j\)
the corresponding sum on \(X'\). The contributions
to \(A_2,\ldots,A_5\) are \(a_2,\ldots,a_5\).
For \(B_2,B_3\) only odd \(t_0\) contribute, with
\[
         b_2=a_2+a'_2,\qquad b_3=a_3+a'_2+a'_3.              \tag{5}
\]
Indeed \(1_{\{X'=1\bmod4\}}=\binom{X'+1}2+\binom{X'+1}3\).
The four coefficients are \(A_2,A_3+1,A_4+B_2,A_5+B_3\),
in decreasing positive binomial order after the known
leading term. This preserves the original calibration
on both branches and the real boundary.

### Intermediate method using concatenation

For \(k=2j+e,\ e=0,1,\ 0\le j<m\), write
\(Y_j=\lfloor(\alpha j+\beta)/m\rfloor\), where
\[
 \alpha=D+2N(1-e),\qquad
 \beta=\lfloor(b+e(D+Nc))/2\rfloor .
\]
Equation (4) gives \(Y_j=X\bmod8\). For \(X'\)
add \(N-K\) inside the floor defining \(\beta\).
Use the following binary sums, extending the same
\(\alpha,\beta\) to longer intervals.
\[
 \begin{split}
 L&=\sum_{j<m}Y_j=\beta+(\alpha-1)/2\bmod2,\qquad
 S=\sum_{j<m}\lfloor Y_j/2\rfloor,\qquad
 Q=\sum_{j<m}\lfloor Y_j/4\rfloor,\\
 D_2&=\sum_{j<2m}\lfloor Y_j/4\rfloor,\qquad
 D_4=\sum_{j<4m}\lfloor Y_j/8\rfloor .
 \end{split}
\]
The linear sum uses permutation modulo \(m\). Since
\(Y_{j+m}=Y_j+\alpha\), checking \(Y_j\bmod8\)
and \(\alpha=3,7\bmod8\) gives, for this progression,
\[
 a_2=L+S,\quad a_3=L+D_2,\quad
 a_4=L+S+Q+D_2,\quad
 a_5=D_4+\begin{cases}S&\alpha=3\bmod8,\\L&\alpha=7\bmod8.\end{cases}
\]
Any constant per term sums to zero over even \(m\).
This uses four ordinary floor sums and on odd prefixes
two further sums \(S',D'_2\). Two progressions per
prefix cost **\(10m\)** floor calls in all.

### Complete periods eliminate the split

For positive \(n\) and signed integers \(a,b\) let
\[
 M_{ij}(n,a,b)=\sum_{0\le k<n}\binom ki
                \binom{\lfloor(ak+b)/n\rfloor}j\bmod2,
                  \qquad i+j\le5.                              \tag{6}
\]
The \(j=0\) entries equal \(\binom n{i+1}\). Only
15 bits remain. Take \(n=N,\ a=D\) and the two
intercepts in (4). For either choice let \(m_{ij}\)
denote its moments. Then
\[
 \begin{split}
 a_2&=m_{02}+m_{01}+m_{11},\\
 a_3&=m_{03}+m_{02}+m_{12},\\
 a_4&=m_{04}+m_{03}+m_{13},\\
 a_5&=m_{05}+m_{04}+m_{14}+m_{21}+m_{31}
                              +(1+\epsilon)m_{11}.            \tag{7}
 \end{split}
\]
For the shifted intercept read \(a'_j\).
To prove (7), multiply the binomial series for
the affine floor by \((1+z)^{1+ck^2}\).
With \(k_i\) denoting the low two bits of \(k\),
\(1+ck^2\) modulo eight is 1 or 5 on even \(k\)
and 4 or 0 on odd \(k\). The coefficients in
degrees 1 through 5 are \(1+k_0,0,0,\)
\((1+k_0)k_1+(1+\epsilon)k_0,\ (1+k_0)k_1\).
Use Lucas' theorem and the vanishing of all pure
clock sums of degrees at most five for \(8\mid N\).
This keeps the quadratic integer term without
splitting the interval.

### Reciprocity and lookup construction

Write \(a=qn+\sigma r,\ 0\le r\le n/2,\ \sigma=\pm1\),
taking the positive sign at a tie. Let \(b=pn+s\)
by ordinary floor division. Use \(s'=s\) if
\(\sigma=1\), \(s'=n-1-s\) otherwise. Then
\[
 \lfloor(ak+b)/n\rfloor=qk+p+
                           \sigma\lfloor(rk+s')/n\rfloor .
\]
For \(j>0\) the reduced moments satisfy
\[
 M_{ij}(n,r,s')=\binom n{i+1}\binom rj+
                     M_{j-1,i+1}(r,n,n-s'+r-1).              \tag{8}
\]
At \(r=0\) the child term is zero. For \(r>0\)
sum over thresholds \(l+1,\ 0\le l<r\) with
weight \(\binom l{j-1}\). Each threshold contributes
on the suffix starting at
\(\lceil(n(l+1)-s')/r\rceil\), possibly \(n\).
Summing \(\binom ki\) on that suffix proves (8).
The child length equals its modulus even when
the last suffix is empty. The index map permutes
the 15 stored coordinates.

To restore the integer parts use the Newton
coefficient of \(\binom ki\binom{qk+p+\sigma y}j\)
at \((l,t)\),
\[
 \sum_{k=0}^l\sum_{y=0}^t
 \binom lk\binom ty\binom ki\binom{qk+p+\sigma y}j\pmod2 .
\]
It vanishes above total degree \(i+j\). This exact
integer-valued polynomial identity also works for
negative arguments. Only \(q,p\bmod8\) and the sign
matter. Compose the map with (8). For each of 128
possibilities store the image of the first eight
state bits, the last seven bits and the boundary
indexed by \(n,r\bmod8\). Three 16-bit lookups
and two XORs restore a state. The payload is
\(128(256+128+64)2=114688\) bytes, with the
Python containers and table builder additional.
A descent record requires three bits each for
\(q,n,r\), one sign and three bits per intercept.
With at most four intercepts this gives a packed
upper bound of \(22(\log_2 N+1)\) bits plus the
initial slope shifts and working integers. The
replay stores records as Python tuples.

### One rotated point supplies two rows

Use the [signed rotation](prime_norm_half_lottery_lifts.md)
at precision \(8M\) for \(m/2\) consecutive points
after one initial root lift. Their \(t\)'s cover
all classes modulo \(m/2\). At a rotated point
\((v,t)\) write \(v+M/2=u+m z,\ t+M/2=r+m l\)
with low digits \(u,r\). Use **one** long inversion
to obtain \(D_* = -(16t+3)/(12v-1)\bmod16N\).
Then
\[
 \begin{split}
 b&=z-D_*l+Nc l^2\bmod8N,\qquad
 p=12(u+mb-M/2)-1\bmod32,\\
 D&=D_*+4m\,(4l+3D_*(z-b))/p\bmod16N.                        \tag{9}
 \end{split}
\]
The first line is the quadratic transport. The
second follows by subtracting the two exact slope
equations, so the quotient after \(4m\) needs only
three bits.

Use \(\eta=1\) for \(r<m/2\) and \(-1\) otherwise.
For the root displacement to \(r+\eta m/2\)
divided by \(\eta m/2\), solve
\[
 w=D-\eta m(3w^2+4)/p\bmod16N .
\]
Starting at \(D\), two substitutions suffice. The
initial error has valuation at least \(d\), and
each substitution gains at least \(d+1\) on odd
arguments. Since \(3d+2\ge d+5\), the extra bit
before halving is available. The sibling is
\[
 \begin{split}
 u'+mb'&=u+mb+\eta m w/2\bmod8M,\\
 D'&=D-\eta m(8+6Dw)/(p+6\eta m w)\bmod8N .
 \end{split}
\]
The other inverses here require only four or five
bits. In particular \(D'=D+N\bmod2N\). Both
slopes have the same residue modulo \(N\), hence
the same centered Euclidean descent. Only the
initial integer quotient changes. Use two parallel
intercepts for an even pair and four for an odd
pair. Each level costs one slope division and one
division per intercept. The initial dyadic divisions
can be shifts. The recursion contains no product
of two full-length integers. The transport, initial
slope and root lift still have size-dependent costs.

### Cost of the slope traversal

The pair residues run through all \(a=3\bmod4\)
in \([0,N)\). Indeed a change of \(t_0\) of
valuation \(k\) changes \(\Phi_T\) by exactly
that valuation, and \(D\) by \(k+2\) from the
denominator. Reflection to \(\min(a,N-a)\)
gives every odd \(r<N/2\) once. This census
holds for every tested target and theoretically
at every allowed depth.

Put \(w=\log_2 N\). The descent uses at most
\(w+1\) levels. For a lower estimate average over
the actual census. For each nonterminal pair
\((n,r)\) with \(r\le n/2\) set \(\rho=n/r\).
Then \(\sum\log_2\rho=w\) along each path. Write
\(r=ka\bmod N,\ n=la\bmod N\) using the signed
coefficients of the Euclidean remainders. Starting
with \(l=0,\ k=\pm1\), one has
\[
 |l|<|k|,\qquad |lr-kn|=N.
\]
The next coefficient is \(\pm(l-qk)\) for a nearest
quotient \(q\ge2\), proving the induction and strict
increase of \(|k|\). If \(\rho\ge x>2\) then
\(r\le N/((x-1)|k|)\). At a fixed positive \(|k|\)
the condition \(0<|\ |k|a\bmod N\ |_{\rm centered}
\le B\) has at most \(2B\) solutions over all
residues by counting multiples of \(\gcd(k,N)\)
and their preimages. Reflection splits odd residues
equally between classes one and three modulo four.
Thus the mean number of ratios at least \(x\)
is at most \(4(1+\ln N)/(x-1)\). Integrating above
16 bounds the mean excess \(\sum\log_2^+(\rho/16)\)
by \(4(1+\ln N)\ln(16/15)/\ln2\). The average
number of levels including the terminal one is
at least \(1+.18w\) at both physical depths.
The resulting floors are 9,965,790 and 14,948,642
levels **per pair** for this implementation.

### Which caching strategies can skip this work?

Even ignoring the boundary vector, all 128 linear
maps on the stored moments are different. After
undoing the fixed permutation of (8), the linear
part supplies all Newton coefficients involving
positive degree in \(y\). Differencing in \(y\)
therefore recovers \(\binom{qk+p+\sigma y-e}{j-1}\)
for \(j=2,3,5\) with \(e=1_{\{\sigma=-1\}}\).
These give the three bits of the linear argument,
identifying \(q,p\bmod8\) and \(\sigma\). Thus any
one sequence of linear updates reveals its signed
quotient residues, even when the intercept varies.

For the normalized remainder \(x\in(0,1/2)\),
take the inverse branches \(1/(q+x),\ q=2,\ldots,9\)
and \(1/(q-x),\ q=3,\ldots,10\). They have disjoint
open images and different signed quotient residues.
Their minimum derivative magnitudes are bounded
below by \(\lambda_k=(2/k)^2,\ k=5,\ldots,20\).
The integer test
\(\sum_k\lfloor10^6\lambda_k^{43/50}\rfloor=1025462\)
uses only powers and integer comparisons. Grow words
until the product of their bounds first falls to
\(2^{10-w}\) or below. Each interval still has length
at least \(2^{10-w}/200>2/N\), so contains a point
of the odd grid. The sum of the products raised
to \(43/50\) is at least one by induction. Thus
at least \(2^{.86(w-10)}\) distinct signed prefixes
occur. The words are prefix-free by construction.

Even a collection of binary concatenation rules
sharing arbitrary exact substrings across all such
traces must have at least \(2^{47614268}\) or
\(2^{71421224}\) rules, including terminals. Indeed
a length-\(l\) substring at its lowest spanning
rule has at most \(l-1\) possible crossing positions.
Sum through \(w+1\) and allow single terminals.
These bounds concern exact traces of update maps.
Their composed matrices are small, and computing
the aggregate action directly remains open.

### Follow-up protocol on composed maps

Identify the dual of a stored moment by taking
one binary difference in the floor direction.
Test whether all homogeneous linear updates then
act by affine substitutions on two coordinates
modulo eight. Compare all 128 table generators
with the substitutions. If this works, try to
recover the inhomogeneous term using the composed
map, the input and terminal residues and the
number of descent levels. Require a collision
with different scalar contributions before
rejecting that decoder on the prescribed inputs.
Check separate intercepts as well as a joint key
for the two or four intercepts in a real pair.
Use the already specified ten prescribed panels
and retain all six bits in the reference.

The first single-row and joint witnesses agree
in the first bit. Check specifically for a joint
difference in \(A_2\) through \(h=27\) if needed,
then stop. Validate every reported first witness
by direct lifts on its original input prefixes.
Record the actual raw row values. The larger
panels are separate from the timing comparison.

### A small composed map and the missing boundary

There is a positive compression of the homogeneous
part. Identify a dual test by differencing in the
second coordinate, so the 15 functions are just
\(\binom Xi\binom Y{j-1}\) of total degree at most
four. The Newton change followed by (8) acts
on points by
\[
     (X,Y)\longmapsto (Y,\ \sigma X+qY+p-e),\qquad
                     e=1_{\{\sigma=-1\}} .                    \tag{10}
\]
The difference in the old floor coordinate gives
the translated second binomial. The child permutation
in (8) swaps the differenced coordinates. All indices
are below eight, so the six entries of the affine
map modulo eight determine an arbitrary product of
homogeneous updates. There are at most 49,152 maps:
the invertible two-by-two matrices modulo eight
number \(6\cdot 2^8=1536\), half have determinant
\(\pm1\), and there are 64 translations. This is
independent of depth and compatible with the
exponential bound on writing the exact traces.

Write the composite as \((fX+gY+x,aX+kY+y)\)
temporarily using \(a\) for a matrix entry.
Its second column is the original modulus and
slope modulo eight, since each matrix sends the
child vector \((r,n)\) to \((n,qn+\sigma r)\).
At the terminal step this starts with \((0,1)\)
for the coprime inputs here. For initial slope
\(D\) and intercept \(b\), the translation obeys
\[
    D x-N y+b-N+1_{\{\det=-1\}}=0\bmod8.
\]
Indeed the parent form \(D X-NY+b-N+1/2\)
becomes \(-\sigma\) times the child's analogous
form under (10), and the terminal form is \(X+1/2\).

The boundary part is essential. Compare at fixed
\(h,T_h\), preserving parity, main or shifted
intercept, slope and intercept modulo eight, exact
level count and **all** composed homogeneous maps
in order, one per intercept. The first single-row
collision at \(h=15\) is between prefixes 19 and 73
with main bits 1100 and 1000. At \(h=21\) the pairs
starting at 450 and 262 give 1011 and 1000 for
\((A_2,A_3,A_4+B_2,A_5+B_3)\) restricted to the
pair. At \(h=23\) the pairs starting at **712 and
876** give **0000 and 1100**. In the latter case
both rows are even. The main intercepts are seven
and two modulo eight. Both descents have six
levels and the same ordered maps for both pairs,
\[
        (1,0,1,7,0,7),\qquad(1,0,4,7,3,0),
\]
listing the four matrix entries row by row then
the translation. The two raw six-bit results are
000000 and 110000. Independent lifts at each
original address on both branches verified these
witnesses. Thus the collision includes \(A_2\)
itself. The result applies to the specified key.
Only the six-entry description of the homogeneous
part has been established.

## Checks, time and discovery cost

Run the [integer replay](prime_norm_half_lottery_corners.py)
with
~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_half_lottery_corners.py
~~~
The entry point for the streamed six-bit answer is
\(\texttt{shared_calibration}\) with depth, target
and an empty Counter. Its optional control path
also computes both floor procedures and the slope
census. The matched timing panel materializes just
the 1,024 pairs at depth 23 so the three routines
consume the identical input.

* The cubic checks covered 65,532 transitions,
  32,764 folded state bits, 1,020 relative phases,
  508 relative folds and thirteen corner counts
  in both orientations. Independent in-memory
  prime-researcher checks covered 65,532 state bits,
  2,044 relative phases and 1,020 logarithmic
  index comparisons. The latter used 43-bit roots
  and thirty terms of the logarithm of \(Z^2\)
  modulo \(2^{60}\) at depths 3 through 10.
* The complete-period check covered 13,455 signed
  triples and 5,832 weighted bits. An independent
  Newton implementation verified 154,602 moments
  on 7,362 triples and 176,688 weighted moments
  for four quadratic coefficients. All 8,192 dual
  generator tests passed. The 2,046 prescribed pair
  keys produced two joint collisions with different
  four-bit contributions.
* The 190 calibration panels covered 3,760 paired
  descents, with 1,906 forward and 1,854 backward
  sibling steps. The direct checks used 3,680
  individually lifted prefixes, 655,872 original
  branch lifts and 5,952 histogram bits. Every
  pair matched both floor procedures. The combined
  answers matched the previous full calibration.
  The ordinary, concatenated and shared Euclidean
  division counts were 2,334,048, 1,443,777 and
  73,474. The shared descent had 18,370 levels
  and 55,104 intercept states.
* The continued-fraction check covered 8,190 slopes.
  At 10, 12, 14 and 16 denominator bits there were
  231, 957, 3,882 and 15,766 distinct signed residue
  traces among 256, 1,024, 4,096 and 16,384 slopes.

The counts below are divmod operations in the
Euclidean routines only. In the two scalar floor
methods count the slope, intercept and endpoint
divisions at each level as implemented in
[pell.py](pell.py). The shared method divides the
slope and all intercepts, avoiding the endpoint
product and division. Dyadic and one-word divisors
can be cheaper. Common preparation and table work
are charged separately.

| \(h\) | Four-bit word | Original | Concatenated | Shared |
|---:|:---:|---:|---:|---:|
| 5 | 0100 | 582 | 366 | 21 |
| 7 | 1001 | 1,404 | 870 | 48 |
| 9 | 0111 | 3,267 | 2,097 | 112 |
| 11 | 1001 | 7,398 | 4,698 | 240 |
| 13 | 0100 | 16,680 | 10,416 | 544 |
| 15 | 0101 | 37,359 | 23,004 | 1,184 |
| 17 | 0101 | 82,770 | 50,949 | 2,566 |
| 19 | 0001 | 179,967 | 110,922 | 5,542 |
| 21 | 1001 | 390,705 | 239,394 | 11,970 |
| 23 | 0111 | 841,866 | 514,230 | 25,548 |

At \(h=23\) the final three-repeat median CPU times
were **58.115, 42.526 and 15.734 ms** respectively
with tables available. The shared calculation used
32.95 times fewer divisions and ran 3.69 times as
fast as the ordinary one in that panel. Building
all 128 transforms with the small raw basis cached
cost 25.461 ms. Shared input preparation took
3.294 ms. Including both once gives 61.409 versus
44.489 ms for the ordinary and shared procedures.
Across the four timed replays with this comparison,
the warm median ratios ranged from 3.02 to 4.56.
These timings are specific to tiny operands and
the local Python implementations.

Seven timed runs including development used
**11.17 M4 CPU seconds**, 13.24 summed wall seconds
and 90,669,056 bytes peak RSS. The final replay
used 2.50 CPU and 2.61 wall seconds. Independent
in-memory controls were untimed. No GPU or cloud
work. No large candidate, production label or
prime ranking test.

### Physical budget

Charge one initial lift, \(m/2-1\) rotations,
\(m/2\) size-dependent slope inversions, transport
multiplications, small inverses, table construction,
all Euclidean stages, table access, memory and
output. Even one operation per pair at
\(10^{18}\) per second would exceed the available
time on either plan. The measured calibration
saving provides no demonstrated prime enrichment.

Keep two independent [draws](prime_norm_half_lottery_runs.md)
of 1,024 by 32,767 positions, with overlap allowed
between draws and zero prior exclusions. Include
the two and three conditions and the
[screen through \(2^{22}+1\)](prime_norm_half_lottery_sharing.md)
with prime generation, reductions, 2,048 starts per
prime and all strikes. Under Dirichlet GRH supply
per slope and position exceeds \(2^{221461753}\) or
\(2^{166096735}\) proof-eligible prime starts. Use the
[existing prices](prime_norm_half_lottery_strands.md)
for 110,730,897 or 83,048,388 input bytes at 16–80
seconds per 41,524,201 bytes rounded up, 10,800
seconds setup, four .001-second actions per position,
4,194,176 reusable bitmap bytes, selection, output
and 75 reserve days. Charge deterministic proof
and independent signed replay, each with 553,654,609
or 498,289,591 squares and 996,578,221 or 830,483,167
linear steps at .0066899224 and 0–.001 T4 seconds
respectively. The .52667404 and .52470821 floors
require exact acquisition within 15,375,589–17,368,916
or 16,448,608–18,109,703 seconds including screening,
all calibration, actual final bits, retries and handoff.
This bound on available time is still violated by
the calibration alone.

The [direct model](prime_near_precision.md) gives
**139,017–159,354 years for a 50% chance** on one
M4 thread and one T4 at pilot rates assuming
independent final survivors and including proof
and replay. The December 20 [EFF listing](https://www.eff.org/awards/coop)
and [rules](https://www.eff.org/awards/coop/rules)
checks apply. The $150,000 award requires at least
100 million decimal digits, earliest verifiable UTC
proof of a distinct integer, a reproducible deterministic
proof, public methods and code, hardware and time
details, unrestricted redistribution, independent
checking and a published citation after EFF-approved
refereed review. No qualifying discovery.

## Next decisive experiment

The homogeneous product has a small affine
description. Seek a comparably small correction
for the sum of transported boundary vectors.
At a fixed residue of the endpoint map, construct
closed sequences of Euclidean changes and measure
the span of their boundary changes. Test which
changes can occur with a power-of-two denominator,
the actual conic slope and both sibling cuts.
Try a reciprocity formula for the scalar on
the missing span or direct cancellation after
summing all slopes. Require the joint prescribed
answer, including the two depth-23 witnesses.
An algorithm visiting every slope even once
cannot meet the physical budget.
