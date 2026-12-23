# One weighted address at lag 24

## Protocol · 2026-12-19

For the [reflected theta product](quadratic_line_radius_strip_singular_grid_cmspinoddeisenstein.md)
try one signed root at lag 24. Preserve the 55M law, both
coordinate draws and the automatic selection at three.
Check the wider endpoints explicitly. Aim to recover an
eligible candidate from one weighted answer within a year
under the prior 5% adverse moment hypotheses at this new
lag. Include an output limit of \(2^{36}\) representations
for a listing method, the .002 acquisition risk, one setup
hour, an additional hour of decoding and checking, proof
and independent replay and a 75-day reserve. Reject a
plan with lower floor at most half. Compare a 64-bucket
random assignment, full offset parity table, fixed odd
power sums after a small sieve, and **unstruck** odd
power sums with the sieve delayed until after recovery.

Use the existing binary field locator, and encode a signed
index by its 28 bits with the sign bit flipped. Check
capacities 4, 6 and 9–12, the pointwise support and overflow
inequalities, post-recovery false price through 65,536 and
weight degrees. Compare to the identical support on small
complete progressions, negative positions, repeated and
cancelled hits, empty and overfull sets. Check the wider
endpoint and field arithmetic with small numbers. Test
removing the high tag bit and one odd power. Check the
cost of translating address bits to weights by a direct
binary expansion. No target powers, full lists, training
or accelerator work.

## A 280-bit answer without preliminary strikes

One evaluation returning **ten weighted sums** is enough
under the model below. These are 280 output bits, each
a linear function of the unknown offset parities. The
aim is to acquire them together. The allowance for a
whole vector does not apply to each component.

Use the [same independent draws](quadratic_line_radius_strip_singular_grid_cmspinoddthreeprice.md)
and notation \(K=166490646,\ H=2K+3,\ W=55000000,\ d=K-W\).
Increase the lag to 24. Write
\[
 k=K-25,\quad x_0=1+2^{d-1}(27+90v),\quad
 x_i=x_0+2^k i,\quad N_i=2y^2-x_i^2,\quad J=94906265 .
\]
Putting \(j=2^{25}\), integer comparisons give
\[
 \begin{aligned}
 2^{-24} &< 2(2-2^{-75})^2-(J/j+2^{-60})^2 <2^{-22},\\
           &((J+1)/j-2^{-60})^2>8 .
 \end{aligned}
\]
Thus the positive positions are precisely \(|i|\le J\).
The earlier stronger lower bound fails this endpoint test.
Use \(2^{H-27}<N_i<2^H\), giving 100,237,350–100,237,358
decimal digits. There are \(2^{54999925}\) distinct starts
at each center, with \(x_0<2^k\), and signed positions
are distinct since \(x_i=1\bmod4\). The
[distance proof](quadratic_line_radius_strip_singular_grid_cmspinoddsupply.md)
still charges below \(2^{-256}\). Its bound on
\(|27+90v+i2^{W-24}|<2^{W+3}\) holds at the new lag.
The odd multiplier of \(2^d\) in \(N_i+1\), exclusion of
proper powers and fixed trace-four proof all persist.

Keep the automatic selection \(x_i\ne0\bmod3\), or
\(i=0,2\bmod3\) since \(k\) is odd. The selected count is
\[
 n=2J-\lfloor(J+1)/3\rfloor-\lfloor(J-1)/3\rfloor
   =126541687 .
\]
Let \(T_i\) be the integer representation count in
[the product formula (1)](quadratic_line_radius_strip_singular_grid_cmspinoddeisenstein.md).
It vanishes at every rejected slot. Let \(Z\) count
selected primes, \(F\) composite positions with odd
\(T_i\), and \(F_L\) those of these left after deleting
multiples of all primes through \(L=65536\). The signal
support has size \(Z+F\), even if a marked integer occurs
several times among the representations of its position.

In \(\mathbb F_{2^{28}}\) with polynomial basis modulo
\(u^{28}+u^3+1\), let \(w_i\) have the binary coefficients
of the **integer** \(i+2^{27}\). These are distinct and
nonzero, with immediate recovery of the signed indices.
For capacity \(t=10\) request
\[
    p_e=\sum_{|i|\le J}(T_i\bmod2)\,w_i^e,
                   \qquad e=1,3,\ldots,2t-1 .                  \tag{1}
\]
Every term of the root contributes one vector by XOR.
This requires neither a strike nor a list of surviving
indices as input.

Squaring gives every even power sum through \(2t\).
If the support has size \(m\le t\), the matrix
\((p_{a+b+1})_{0\le a,b<m}\) factors as the Vandermonde
matrix, the diagonal of the nonzero tags, and its
transpose. Thus it is nonsingular, and all larger such
matrices are singular. Solve the order-\(m\) recurrence
to get the monic polynomial with those tags as roots.
The [existing decoder](theta_decode.py) separates its
roots by field traces, including the empty case. Verify
the vector again and check the recovered signed range and
selection. Delete the offsets with \(p\mid N_i\) for any
prime \(p\le L\) and choose the least remaining index.
A failed check or empty result terminates the attempt.
The post-screen needs only \(x_i,y\bmod p\), shared across
at most ten indices per prime. In particular \(y=2^{K+1}
\bmod p\) for odd \(p\le L\). Charge one proof attempt
and independent replay. Overfull sets can alias to a smaller
set and receive zero success credit.

## Price for retrieving the whole support

The [bivariate upper sieve](quadratic_line_radius_strip_singular_grid_cmspinoddmaskprice.md)
still applies at every selected slot. Its only use of
the lower endpoint in the small-cofactor range is that
\(P=N_i/b^2>2^{H-27-384}\) exceeds the sieve primes.
The large-square bounds use the same upper endpoint,
slopes and box widths. The elementary exclusions at
three and five hold throughout. In particular
\[
    \mathbb EF\le n(5.06\cdot10^{-9})=.64030093622,\qquad
    \mathbb EF_7\le n(1.38\cdot10^{-9})=.17462752806.
\]
To bound \(F_L\), drop all the positive-exponent Euler
terms through \(L\) for the square cofactor. Keep the
entire remaining tail from the sieve proof. With
\(B=2^{20},\ I_0=15981772.7206008\),
\[
 \begin{aligned}
 b_0&=4/(L-1)^2+1/(2(L-1))+4/B,\\
 \mathbb E F_L&\le n\left(
 \frac{1.154(1+2^{-256})b_0}{I_0(1-b_0)}
 +3\cdot2^{-64}+28\cdot2^{-96}+2^{-120}\right)
 <.000104579 .
 \end{aligned}
\]
Only recovered offsets incur this screen in (1).

The [mean (3)](quadratic_line_radius_strip_singular_grid_cmspinoddeisenstein.md)
extends to lag 24. The smaller endpoint still leaves both
squared radii positive even after enlarging the box,
since the relative displacement on the scale \(2^K\) is
below \(2^{-60}\), and the local and dual counts use
only \(3\nmid x_0+2^k i\) and the same frozen low bits.
Thus
\[
       \mathbb E\sum_i T_i <134217856 .
\]
For a method listing each representation once, cap the
total at \(2^{36}\), charging the mean divided by that
cap. The result below uses this loss even for the direct
weighted alternative. Together with .002 whole-answer
error and distance, the common debit is below .003953127.

**Unverified prime-count inputs.** Require the prior
adverse moments on this one wider draw, namely
\[
 \begin{aligned}
 \mathbb EZ&\ge A=\frac{.95\cdot3.6999 n}{H\log 2}
                      >1.927089620,\\
 \mathbb E Z(Z-1)&\le B_2=
 1.05\left(\frac{3.7003}{99999999\log10}\right)^2
          (n^2+3n/.0665848^2)(1+3\cdot10^{-12})
                      <4.342115430 .
 \end{aligned}
\]
This is a fresh assumption for lag 24. No independence
between positions or between the prime count and false
marks is required.

For integers \(r\ge1,\ t\ge2r\) set
\[
 h_r(z)=\frac{z(2r+1-z)}{r(r+1)},\qquad
 \lambda=\max_{1\le z\le2r}\frac{h_r(z)}{t+1-z}.
\]
Pointwise for nonnegative integer counts,
\[
        [Z>0,\ Z+F\le t]\ \ge\ h_r(Z)-\lambda F .
\]
The quadratic peaks at one on \(r,r+1\), vanishes
at zero and is nonpositive above \(2r\). If \(Z+F>t\)
in its positive range then \(F\ge t+1-Z\).
For ten tags and \(r=3\), \(\lambda=1/7\) at \(z=4\).
The success floor after the late strike and all charges
is therefore at least
\[
       \frac{6A-B_2}{12}-\frac{\mathbb E F}{7}
            -\mathbb E F_L-.003953127
                      > \boxed{.50617258}.                    \tag{2}
\]
This allows multiple prime marks and charges an unstruck
false mark only for its possible effect on capacity,
plus the full cost if it can survive the late screen.
A paper review independently checked the overflow inequality,
address shift and adverse charges.

### Comparisons on the same positions

The following values round down in the same model.
All include the post-recovery charge and the list cap.

| Required output | Preliminary strike | \(r\) | Bits | Conditional floor |
|---|---|---:|---:|---:|
| Selected parity table | None | 3 | 126,541,687 | .59764415 |
| 64 randomly assigned buckets | Through 65,536 | 3 | 1,856 | .56372137 |
| Four odd sums | Through 65,536 | 2 | 112 | .55698280 |
| Six odd sums | Seven | 2 | 168 | .51332592 |
| Nine odd sums | None | 3 | 252 | .49092732 |
| Ten odd sums | None | 3 | 280 | .50617259 |
| Eleven odd sums | None | 3 | 308 | .51760653 |
| Twelve odd sums | None | 3 | 336 | .52649960 |

The full table needs no overflow penalty. For the bucket
comparison choose six independent uniform binary linear
forms on the 28-bit tags and send count parity and tag XOR
in each bucket. Each pair of distinct primes collides
with probability \(1/64\). Subtract \(B_2/128\) for
any pair collision and charge all remaining false marks
as losses. With the full small-prime strike before the
four sums, any false mark is already charged in full,
so apply \(h_2\) with just \(Z\). Striking seven before
the six sums uses \(\lambda=1/4\) on \(F_7\). There is
no claim of optimality across other address weights or
choices of population.

## A single binary section with low-degree weights

Use the shifted product \(P=G(q,X)G(q^3,X^{-3})\)
from the [coefficient formula](quadratic_line_radius_strip_singular_grid_cmspinoddeisenstein.md).
Set \(S=2^{k-2},\ A_0=(x_0-1)/4,\ 0\le A_0<S\).
The required unwrapped exponents are \(A_0+Si\).
For \(0\le j<2^{28}\) let
\[
 d_j=[q^{y/2-1} T^{Sj+S-1}]
              (1+T)^{S-1-A_0} P(q,1+T) \bmod2 .              \tag{3}
\]
Lucas' identity shows that this is
\(\sum_i T_i\binom{i}{j}\bmod2\). The low all-ones
mask forces the original exponent to have residue \(A_0\).
On this residue the high word is exactly \(i\). For
negative exponents use the low bits of the signed integer,
since adding \(S2^{28}\) leaves all coefficients below
that degree unchanged. This also specifies how to read
(3) with the physical wrap.

The binary coefficients of \(w_i\) are the bits of
\(i\bmod2^{28}\) with the high bit flipped. Each Frobenius
power is affine in those bits, so \(w_i^e\) has Boolean
degree at most the binary weight of \(e\). A monomial on
a subset of the bits is exactly \(\binom i j\bmod2\)
for the corresponding mask \(j\). Thus (1) uses a linear
combination of at most **24,158** distinct \(d_j\) for
ten sums, since the largest weight through 19 is four.
Weights through 11 need at most 3,683 after the appropriate
strike. The finite-difference coefficient of each monomial
can be computed from just its subsets by evaluating (1)'s
tag formula. These are counts of scalar inputs to a linear
combination. A direct computation may propagate just the
280 output bits.

Degree four is necessary for this particular tag function
even restricted to the selected positions. Take
\(i=3\sum_{j=0}^{12}4^j b_j,\ b_j\in\{0,1\}\).
All indices are selected, and the two bits in each block
are equal. Then \(w_i=u^{27}+\sum_j b_j(u^{2j}+u^{2j+1})\)
in the field. For every choice of four variables the
coefficient in \(w_i^{15}=w_i w_i^2 w_i^4 w_i^8\)
is the Moore determinant of their four multipliers.
They are binary independent by their disjoint supports.
A dependent matrix would give a nonzero binary-linear
polynomial of degree at most eight vanishing on the
sixteen elements of their span, impossible. Thus all
715 quartics occur. This also bounds a literal monomial
decomposition restricted to this subcube. It leaves
shared evaluation and alternate weights open.

## Price and replay

Budget the [trace-four proof and independent replay](quadratic_line_radius_strip_singular_grid_cmspinoddthreeprice.md)
at 86.06894–109.21294 T4-days, one setup hour, one hour
for decoding and the small-prime screen, and 75 reserve
days. The resulting 365-day cap for the **whole** vector,
including construction of its weights, evaluation, any
repeated passes and retries, is **180.70372–203.84772
T4-days**. The rate is .12338–.13918 seconds per selected
slot, or 55,760–62,901 seconds per output bit if computed
individually. A tabulation method with the hit cap must
cover about 4,402 returned hits per second at the slow
proof price if it uses the entire cap. These are required
rates. The answer cost and setup allowance have yet to
be validated on the production input. The direct lists
of either factor still exceed \(2^{166490611}\) terms
at \(k=166490621\).

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddeisread.py
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -c 'from theta_check import field_check; field_check()'
~~~

The [replay](quadratic_line_radius_strip_singular_grid_cmspinoddeisread.py)
recovered all 58 planted supports through size twelve,
including repeated pairs that cancel. One fewer odd power
failed on all six full-capacity examples. The two disjoint
sets \(-8,\ldots,-5\) and \(-4,\ldots,-1\) have identical
first three odd sums and different fourth sums. Dropping
the high tag bit aliases \(\pm2^{26}\). Direct shifted
counts and (3) agreed on 602 small sections including
65 empty and 119 over capacity. Twenty-six in-range
stride-two sections also passed root recovery. All
715 fourth differences were nonzero on 1,093 evaluated
tags. The [independent modulus check](theta_check.py)
passed all fourteen fields including degree 28.
The field pilot, support and price run, independent check
and quartic extension used **.85 M4 CPU seconds**, .88
summed wall, peak RSS 24,805,376 bytes. No large
candidate powers, GPU or cloud.
