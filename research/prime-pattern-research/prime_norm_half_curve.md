# Higher-degree interpolation and clipping the dyadic norm graph

## Protocol · 2026-12-19

Continue the [affine graph jump](prime_norm_half_jump.md),
using the same positive norm and the signed coordinates.
Try one high-degree polynomial or a menu of moderate
degree maps for the second coordinate as the first
runs over its interval. Charge the preparation of
all required coefficients together with clipping and
counting. Test the density of a binary Newton expansion
of the clipped result as a separate possibility.

* Predict exact valuation \(m(3+\nu_2(h))-4+[m\text{
  odd}]\) for the order-\(m\) forward difference of
  the second-coordinate residue with step \(h\).
  Test the extra \(4+\nu_2(A-B)\) common digits
  when the target parameter changes from \(A\) to
  \(B\). Include consecutive and dyadic steps, shifts
  and negative arguments. Check the Newton interpolant
  and an omitted last term. Bound arbitrary assignment
  to a menu of degree \(<n\) at powers of two \(n\)
  by divided differences on a short interval. Reject
  a claimed exact degree or bound on any counterexample.
* Check orders 1 through 48 for targets
  \(0,1,3,9,51,99\), starts \(-19,0,7\) and steps
  \(1,2,3,8,-4\). Compare precision doubling with a
  direct inverse table through modulus 128. For the
  menu, test divided differences at orders 2, 4, 8
  on every subset of the appropriate size from
  \([-4,8]\). Include a non-power-of-two control
  where the lowest Taylor coefficient can cancel.
* Predict that a cyclic output clip of length \(L\)
  on a full binary modulus \(q\) needs binary
  Newton degree \(q-2^{\nu_2(L)}\). Test every
  positive length and start through \(q=32\) for
  \(A=0,1,3,5\) with at least two input origins.
  Exercise clipped-power aliases and a wrong low-bit
  shortcut. On \(N=31\bmod96\) in \([31,2^{16})\)
  compare a fixed signed dyadic box with direct
  positive norms and Euler parity. Check all primes
  by trial division, the support-size formula for
  singleton clips and a multiple-point control.
  Count exceptional positions by dyadic residues at
  fixed \(N=-1\bmod2^d\).
* Use the 100-million-digit width, the fixed TF25
  wheel and the current projected one-year budget.
  Reject any explicit list exceeding that budget at
  one bit per term and 320 GB/s. A compressed
  description needs a price for extracting the count.
  The checks are deterministic norm identities, with
  no fitted model, holdout selection, GPU or cloud.

### Expanded clipping tests before the replay

Use the [periodic Newton denominator](prime_norm_tree.md)
suggested in review to test the predicted top degree
\(q-2^{\nu_2(L)}+(u-1)q/2\) modulo \(2^u\) for
\(u=2,3,5\) and every proper length at \(q\le16\).
For the fixed signed dyadic box, extend the support
bound to sums across labels after cancellation.
Check the Boolean minimum-weight estimate at every
nonzero binary vector on three bits, all supports of
size at most three on four bits, and the seven
nonempty masks on consecutive triples of physical-style
toy labels. Include every multiple-point cancellation.
Test a shifted singleton that lands at the last
possible index as an adverse choice of origin.

### Finite-box correction

The first check of the number of positions at a fixed
first coordinate failed. The physical wheel has
\(\nu_2(N+1)=d\) exactly. Testing only divisibility
by \(2^d\) loses one congruence bit after dividing
by 32. Keep both the equality check and the weaker
condition and count failures of assigning the stronger
bound to the latter. Consecutive labels cannot share
a coordinate at distances 96 and 192 since two
different values of \(24s^2+9s\) differ by at least
nine. Also group labels five progression steps apart
to force common indices with \(s=0,-1\).

## What interpolation saves

One polynomial of degree **110,730,946** gives
the signed second-coordinate residue over the
whole physical input interval at full precision.
The [affine construction](prime_norm_half_jump.md)
would require more than \(2^{166096402}\) separate
patches. The polynomial solves the description
problem. Extracting the clipped count remains open.
In particular a complete binary Newton list of the
clipped answer has at least \(2^{32000000}\) nonzero
terms except on a draw of probability below
\(2^{-39128}\), whenever that answer is nonzero.
This last bound survives combining all slots with
arbitrary binary extension field weights.

### Exact forward differences

Write \(G(r)=2r^2+r,\ H(s)=24s^2+9s\),
\(A=(N-31)/32\), and let \(F_A(r)\) be the unique
2-adic integer satisfying \(G(r)+H(F_A(r))=A\).
Existence and uniqueness modulo every power of
two follow from the odd difference quotients of
\(H\). Write \(\nu\) for the 2-adic valuation and
\(w(j)\) for the binary popcount of \(j\).
For any integers \(a,h,\ h\ne0\), define
\(\Delta_h f(a)=f(a+h)-f(a)\). For \(m\ge1\)
we get exactly
\[
 \nu(\Delta_h^m F_A(a))=V_m(\nu(h)),\qquad
 V_m(l)=m(l+3)-4+[m\text{ odd}].
 \tag{1}
\]
For distinct targets the corresponding difference is
\[
 \nu(\Delta_h^m(F_A-F_B)(a))=V_m(\nu(h))+4+\nu(A-B).
 \tag{2}
\]
At order zero the valuation of the difference is
just \(\nu(A-B)\).

To prove these, put \(C=4a+1,\ D_A=9+48F_A(a)\).
The identity \(D_A^2=81+96(A-G(a))\) gives
\[
 F_A(a+t)-F_A(a)=\frac{D_A}{48}
   \left(\left(1-\frac{96(Ct+2t^2)}{D_A^2}\right)^{1/2}-1\right).
\]
The binomial series converges for all 2-adic
integral \(t\) and its root is one modulo 16.
Thus the resulting \(F_A(a+t)\) is integral and
satisfies the defining equation. In the coefficient
of \(t^j\), the binomial term at \(i\) has valuation
\[
       j+3i-4-\nu((j-i)!)-\nu((2i-j)!),
             \qquad \lceil j/2\rceil\le i\le j .
\]
Indeed \(\nu\binom{1/2}i=-i-\nu(i!)\), and the
quadratic expansion contributes
\(\binom i{j-i}2^{j-i}C^{2i-j}\).
Write \(j=2k+\delta,\ \delta\in\{0,1\}\).
Taking \(i=k+\delta+l\) instead of \(k+\delta\)
raises the valuation by
\(3l+\nu(k!/(k-l)!)-\nu((2l+\delta)!)>0\)
for \(l>0\). Thus the exact Taylor valuation is
\[
                    E_j=2j-4+w(j)+[j\text{ odd}].
\]
Each summand depends on \(A\) only via
\(D_A^{1-2i}\). The odd exponent preserves
\(\nu(D_A-D_B)=4+\nu(A-B)\) in the difference
because both bases are odd units. So the Taylor
difference valuation rises by exactly that amount.

For the order-\(m\) difference, the term at \(j\)
contributes its Taylor coefficient times
\(h^j m! S(j,m)\), with \(S\) a Stirling number
of the second kind. The integer \(m! S(j,m)\)
is a sum of multinomial coefficients over \(m\)
positive parts of \(j\). Each has valuation at
least \(m-w(j)\) by the binary factorial formula.
At \(j=m\) equality holds. The lower bound
\[
           j(\nu(h)+2)+m-4+[j\text{ odd}]
\]
is strictly increasing in \(j\), so the first
term alone sets the valuation. This proves (1)
and (2) for every \(m\).

## Degrees and the number of pieces

Use modulus \(2^b\) and \(L\) consecutive arguments
of \(F_A(a+hj)\), beginning at \(j=0\). The least
nonnegative degree of an integer-valued polynomial
on the index \(j\) agreeing modulo \(2^b\) is
\[
 \min\bigl(L-1,\ \max(\{0\}\cup\{m\ge1:V_m(\nu(h))<b\})\bigr).
\]
Indeed the Newton coefficients are precisely the
differences in (1), and a degree below a necessary
difference cannot reproduce it. The interpolant
\(\sum_m\Delta_h^m F_A(a)\binom jm\) is sufficient.
Its coefficients in the monomial basis are also
2-adic integers since \(V_m(\nu(h))\ge\nu(m!)\).
In terms of \(r=a+hj\) the factors \(h^m\) can
also be divided out since \(V_m(0)\ge\nu(m!)\).

For \(n=2^u,\ u\ge1\), set
\(l=\max(0,\lceil(b+4)/n\rceil-3)\).
An order below \(n\) suffices on every class
modulo \(2^l\). Even if assignments to formulas
are arbitrary and the formulas have rational
coefficients integral at their matched inputs,
at least
\[
          \left\lceil\frac{\min(L,n2^{l-1})}{n}\right\rceil
\]
pieces are necessary when \(l\ge1\). For long
intervals this matches the construction within
a factor of two.

For the proof take \(n+1\) distinct arguments
\(r_0,\ldots,r_n\). The \(n\)-th divided difference
of \(F_A\) has valuation **exactly** \(2n-3\).
The divided difference of \(r^j\) is zero for
\(j<n\), one for \(j=n\) and a complete homogeneous
symmetric polynomial with integral coefficients for
\(j>n\). The Taylor valuation \(E_n=2n-3\)
is strictly below all later valuations. The
power-of-two assumption matters for this step.
For matched inputs in fewer than or equal to
\(n2^{l-1}\) consecutive positions, the denominator
\(\prod_{j\ne i}(r_i-r_j)\) has valuation at most
\(n(l-1)+n-1\). The first \(l-1\) levels contribute
at most \(n\) each, and the higher levels sum to at
most \(n-1\) by counting the other arguments in the
same residue class. A degree below \(n\) has zero
divided difference. Any residual divisible by \(2^b\)
at these inputs would therefore give divided-difference
valuation at least \(b-n(l-1)-(n-1)>2n-3\).
This proves the bound.

At \(b=332192835\) the sufficient patch exponents
for degree below \(2,4,8,16\) are 166,096,417,
83,048,207, 41,524,102 and 20,762,050. For
degree below \(2^{20},2^{21},2^{22},2^{23}\)
they are 314, 156, 77 and 37. Even the arbitrary
menu at degree below \(2^{22}\) requires at least
\(2^{76}\) formulas on the physical interval.
These counts concern the whole graph before clipping.

### Coefficient traffic

For a unit step, both \(b=332192835\) and
\(332192838\) require degree \(D=110730946\).
A literal table storing each nonconstant Newton
coefficient after stripping its forced low zeros
and first one uses
\[
 \sum_{m=1}^D (b-V_m(0)-1)
       =(b+3)D-3D(D+1)/2-\lceil D/2\rceil
\]
bits. At the first precision this is
18,392,013,381,620,482 bits, or 7,184.38 seconds
at 320 GB/s per slot before computing the values.
The latter traffic is for writing the values once.

In the [three-row law](prime_norm_half_bases.md) write
\(k=166096420,\ m_0=2^{d+1}W\), with \(W\) odd.
For two different slots of the same row,
\(\nu(A_i-A_j)=d-4+\nu(\Delta)+\nu(i-j)\)
where the stride is \(m_0\Delta\). With probability
\(1-2^{-128}\) the common slope has valuation below 128.
The slot gaps have valuation at most 21. By (2)
the extra shared prefix after the fixed zeros has
length at most \(k+148\) bits. Grant that entire
prefix for free at each order, using the same Newton
origin across the row. The explicit table of the
remaining digits, even allowing the next one bit
for free, still takes 4,597,995,040,587,970 bits
per slot, over 238.88 years through the first
4,194,303 slots alone. This is a cost for the
specified digit tables. Algebraic regeneration,
different bases and compressed storage could
avoid materializing them.

## Clipping changes the degree

Fix \(Q=2^b\) and let \(f(r)\) indicate that
\(F_A(r)\bmod Q\) belongs to a given cyclic
interval of length \(0<L<Q\). For any input
origin the highest nonzero Newton coefficient
of the periodic function modulo \(2^u\) is
at degree
\[
               Q-2^{\nu(L)}+(u-1)Q/2.                     \tag{3}
\]
For parity set \(e=\nu(L)\). Since \(F_A\)
permutes every dyadic quotient, the selected
inputs contain exactly \(L/2^e\) elements in
each class modulo \(2^e\), an odd number.
By the binary binomial digit rule the Newton
coefficient at \(Q-1-j\), \(0\le j<2^e\), is
the parity of the selected inputs having zeros
in all one-bits of \(j\). This is the parity of
\(2^{e-w(j)}L/2^e\), odd only at \(j=2^e-1\).

For higher precision use the [periodic denominator](prime_norm_tree.md).
The coefficient series has denominator
\((1+T)^Q-T^Q\) and numerator
\(\sum_{a:f(a)=1,\ 0\le a<Q}T^a(1+T)^{Q-1-a}\).
The denominator is one modulo two, hence the
numerator has mod-two degree \(Q-2^e\). Every
higher coefficient is even and gains less than
\(Q/2\) degrees above that index. In the inverse
denominator, degree per unit of valuation is at
most \(Q/2\), achieved uniquely by the repeated
middle term. Thus the unique top term through
precision \(u\) uses the mod-two top numerator
and \(u-1\) middle factors. This proves (3).
The full clip \(L=Q\) is the constant one.

### Nonzero aggregate on the actual signed box

Take \(t=k-2\), \(b=2k-2\). Use every
\(-2^{k-3}\le r<2^{k-3}\) and
\(-2^{k-4}\le s<2^{k-4}\). This includes
all true solutions since \(4x^2+3y^2<2^{2k}\).
The box has \(0\le G+H<2^b\) and \(0<A<2^b\).
So the clipped residue indicator for each \(r\)
counts exactly the possible solution at that
first coordinate, either zero or one. Number the
inputs on \(t\) bits by \(x'=r+2^{k-3}\).

For a binary field weighted sum \(g(x')\) of these
indicators over the slots, the \(j\)-th Newton
coefficient on the finite box is
\[
  C(j)=\sum_{x'\subseteq j}g(x')
      =\sum_{x'}g(x')\prod_{i:\,(x')_i=1} j_i .
\]
Containment is bitwise. The multilinear polynomial
on the right has degree at most the largest popcount
of any occupied input. It is nonzero if \(g\) is
nonzero by triangularity. If all occupied inputs
have at least \(q\) zero bits, this polynomial
has at least \(2^q\) nonzero evaluations. Indeed
a nonzero multilinear polynomial of degree \(a\)
on \(t\) bits has weight at least \(2^{t-a}\).
Split on a variable. If independent of that variable
double the smaller weight. Otherwise the difference
of the restrictions is nonzero of degree at most
\(a-1\), and its weight lower-bounds the sum of
their weights. This proves the assertion by induction.
A singleton at \(x'\) attains \(2^{t-w(x')}\)
exactly. Its numerical Newton degree is \(2^t-1\)
even if the support is small.

For \(q=32000000\), the number of possible indices
with fewer than \(q\) zeros is at most
\[
         4^q(5/4)^t<2^{2q+.322t}.
\]
Freeze the slope, shared translation and wheel
residue in the [current law](prime_norm_half_bases.md).
At every slot \(\nu(N+1)=d\) exactly, so \(A\)
is fixed modulo \(2^{d-4}\). For every fixed \(r\),
\(H(s)\) fixes \(s\) in one class modulo \(2^{d-4}\).
The signed box has at most \(2^{k-d+1}\) such
values of \(s\), and each determines at most one
of the \(2^{k+400}\) possible anchor words. Across
all \(<2^{23}\) slots the chance that even one
actual solution has a bad index is therefore below
\[
       2^{2q+.322t-d-376}<2^{-39128}.
\]
This uses \(d\ge117521799\). Assuming only divisibility
of \(N+1\) by \(2^d\) would cost an additional bit.

Thus, except on the stated event, **every nonzero
aggregate** has at least \(2^{32000000}\) nonzero
Newton coefficients, even for weights chosen after
seeing all slots. The counting proof works with any
fixed bijection of the signed input indices per
slot. Granting a choice after the draw among
\(2^{39000}\) predeclared systems of such bijections
still leaves exception probability below \(2^{-128}\).
Unrestricted input-dependent renumbering can put a
singleton at the very last index with just one term.

The [mixed selector](prime_norm_half_mix.md) gives
every B position a nonzero address, so the all-zero
answer aborts. Listing all nonzero Newton coefficients
of any required nonzero component within one year is
therefore possible only on the exceptional event,
even with one bit per entry at 320 GB/s. The desired
sum is just the **last** Newton coefficient. Direct
evaluation of that single coefficient is outside
the list bound.

## Verification and cost

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_half_curve.py
~~~

The [replay](prime_norm_half_curve.py) checked 21,844
inverse residues, 4,320 forward differences, 11,025
target differences, 1,080 interpolations and 540
failures from dropping the last term. At orders 2,
4 and 8 all 2,288 divided differences had the predicted
valuation. Order three gave 350 instances of higher
valuation than the leading Taylor term.

All 10,912 binary clipping degrees and 7,440 lifted
degrees agreed. The guess \(Q-L\) failed 8,352 times.
The direct signed box matched the positive norm
count and Euler parity at 683 labels, with 196
trial-certified primes and 179 multiple-point labels.
The original weaker wheel condition violated the
stronger count 52 times. The support check included
951 binary vectors, 155 attaining the lower bound,
and 9,478 three-label masks with 162 cancellations
at spacing five. No prime predictor was fitted.
The two low-priority runs including the failed check
used 1.04 M4 CPU seconds, 1.13 summed wall seconds
and 33,456,128 bytes peak RSS.

With zero prior exclusions and Dirichlet GRH the
[three-row schedule](prime_norm_half_bases.md)
retains over \(2^{k+377}\) eligible prime anchors
per slot and slope. It has a conditional .50336160
floor if the remaining work fits 16,192,834–17,719,388
seconds after setup, input, 75 reserve days, one
T4 primary and independent signed replay. No
full-size evaluator, GPU or cloud run was used.
The [direct projection](prime_near_precision.md)
remains 139,017–159,354 years for half odds.
The next test is to sum the clipped interpolation
without producing its high-degree Newton expansion,
including the cost of deciding which residue classes
contain any hits.
