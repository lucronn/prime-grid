# Two ternary differences before the binary boundary

## Protocol · 2026-12-20

Continue the [rank-two dissection](prime_norm_window_dissections.md)
on the same signed representations at \(N=72t+17\). Try
moving in the ternary direction before taking the common
binary section. Require all four translate weights, the
rank tags and repeated requests. Keep the guarded sampler,
proof and replay charges. No production candidates,
historical exclusions, fitted labels, holdout, GPU or cloud.

* Write \(A\) for the triangular series, \(E\) for the
  sum of the positive square and triple-square series, and
  \(R=E+E^2\). Set \(K=E(q)+E(q^3)\). Test the matched
  difference \(R(q)=K+K^2+K^3,\ R(q^3)=K^3\) and
  \(A(q)^3=A(q^3)(1+K)^3\). Derive sections of
  \(A(1+E^2)\) using the cubic trace. Check every possible
  first digit and the second digit zero at the physical
  residue. Require a simpler paired expression with the
  original square channel cancelled.
* Transport the answer to the \(R\) coordinate. Predict
  a common input \(Z=A(q(R))^{1/9}\) and low weights
  \(a_{3j}\), where \(\sum a_n z^n=((1+z)(1+z^3))^{-1/3}\).
  Test the formula by triangular power-series reversion,
  direct signed enumeration and independent product
  arithmetic. Break one shift, the Jacobian and the
  high multiplier. Check the physical residue class and
  carry in every surviving lane.
* At \(M=2^{110730962}\), predict at most five common
  low-word masks with union proportional to
  \((1+\sqrt5)^{55365481}\). Check the binary transitions
  exhaustively on miniature words and test the lower
  bound on the last block of every nonempty real mask.
  Compare to the earlier \((M-1)/3\) taps. Price acquiring
  \(Z\) and the common high operator. Try further ternary
  digits and charge any necessary ramification separately.

Use fixed initial segments, all 729 signed coefficient
indices if possible and deterministic short masks. Reject
on any failed identity or missing negative control. One
offline low-priority M4 thread, at most two CPU seconds
over all tests. No physical power-series construction.

### Refinement before running

Use 6,561 coefficients before sectioning and 729 afterward.
Compare the full scalar in the \(R\) coordinate at all 729
positions. At powers of four through 4,096 check the
three nonzero dual states and every residue, including a
wrong ternary carry. Test the two-extension lower bound
on the last digit for all nine combinations of a nonzero
dual state and a residue modulo three. For the next levels
test the pole-valuation denominator on every ternary
prefix beginning with low digits two, zero, through depth
nine. Use a deterministic sparse-mask control on the
same levels, including repetitions. Compare exact output
before measuring either storage or the number of nodes.

## Result

Two ternary sections remove the square series exactly.
The remaining selector on a single common input has at
most four low masks at the physical split. Its last
block uses fewer than \(2^{93802519}\) positions, down
by a factor above \(2^{16928441}\) from the previous
coordinate. Even this smaller block needs more than
\(2^{93802517}\) positions when read explicitly.
The input and high multiplier still need to be evaluated.

## The ternary difference

Work in characteristic two. Use the notation
\(A_i=A(q^i)\), \(E=\sum_{m>0}(q^{m^2}+q^{3m^2})\)
and \(G(q)=1+E(q)^2\). The [paired dissection](prime_norm_window_dissections.md)
gave the answer at \(N=72t+17\) as
\([q^{9t+2}]D,\ D=AG\). It also gave
\[
 R=E+E^2=\frac{q A_3^3}{A},\qquad
 1+R=A^3/A_3,\qquad q=R(1+R)^3/A^8.
\]
Set \(K=E(q)+E(q^3)\). Cancellation leaves the squares
of positive integers prime to three. With \(y=q^3\)
and \(f_j=\prod_{\ell>0}(1+y^{j\ell})\), Jacobi's
triple product gives
\[
 K=q\sum_{n\in\mathbb Z} y^{3n^2+2n}
   =q\frac{f_6^2 f_1}{f_2 f_3}=q\frac{f_3^3}{f_1}.
\]
Indeed the product takes classes \(0,\pm1\bmod6\).
Since \(f_1^3=A(y)\), cubing gives \(K^3=R(q^3)\).
Taking the difference of the two \(R\)'s now gives
\[
 R=K+K^2+K^3,\qquad
 A=A_3^{1/3}(1+K),\quad
 q=K(1+K^3)A_3^{-8/3},\quad
 G(q)=G(q^3)+K^2 .
\]
All odd roots of units use the unique branch with
constant one.

For \(\Lambda_{3,d}\sum h_n q^n=\sum h_{3j+d}q^j\),
multiply by \(q^{-d}\), sum over \(q,\omega q,\omega^2q\)
with \(\omega\) a primitive cube root of unity and
rename \(q^3\) as \(q\). Cubic averaging equals summation
in this field. Since \(K(\omega q)=\omega K(q)\),
the section of \(A^\delta F(R)\) has the form
\(A^{(\delta+8d)/3}F_{\rm new}(R)\), where
\[
 F_{\rm new}(W)=(1+W)^{-d}
  \sum_{\kappa^3=W}\kappa^{-d}(1+\kappa)^\delta
               F(\kappa+\kappa^2+\kappa^3).
 \tag{1}
\]
On the first step use \(G(q^3)+\kappa^2\) in place
of \(F\) in the summand. The three residual factors
after renaming are \(G+R,\ G/(1+R),\ (1+R)^{-2}\).
The low digit two cancels \(G\) outright. For the next
digit zero the two factors in the trace combine to
\((1+\kappa)^{17/3-6}=(1+\kappa)^{-1/3}\). Thus
\[
  \Lambda_{9,2}D=A^{17/9}C(R),\qquad
  C(w)=\Lambda_{3,0}(1+w)^{-1/3}.
 \tag{2}
\]

## One common series

In the inverse variable let \(V(R)=A(q(R))\),
\(Z=V^{1/9}\) and \(P=R/q(R)=Z^{72}/(1+R)^3\).
Differentiating \(R=X/(1+X)\) with \(qX'/X=1\)
gives \(dq/q=dR/(R(1+R))\). Substitution into the
formal residue for (2) gives the scalar identity
\[
 [q^t]\sum_{x,v\in\mathbb Z} q^{2x^2+x+9v^2-2v}
      =[R^t] Z(R)\,U(R)\,P(R)^{t+2/9},
 \qquad
 U(R)=C(R)(1+R)^{-1/3}.
 \tag{3}
\]
Here \(V^{17/9}P^t/(1+R)=Z P^{t+2/9}(1+R)^{-1/3}\).
The shift \(2/9\) matters. All the guarded physical
levels have \(M=4^{55365481}\mid 9t+2\).
Hence every \(P^{t+2/9}\) is a series in \(R^M\)
by Frobenius. Equation (3) handles the full XOR by
linearity, separately for each bit of a positional tag.

## Low-word counts

The weights of \(U\) are \(a_{3n}\), where
\[
 H(z)=\sum_{n\ge0}a_n z^n=((1+z)(1+z^3))^{-1/3}
     =(1+z+z^3+z^4)H(z^4).
\]
Take \(a_n=0\) for \(n<0\). The four residues of
\(a_{4n+d}\) give \(a_n+a_{n-1},a_n,0,a_n\).
For \(M=4^m\), read the \(m\) digits of \(\rho\)
from low to high starting at \((x,y)=(1,0)\).
The transitions on digits 0 through 3 are
\[
   (x,x+y),\quad (x+y,y),\quad (y,0),\quad (x,0).
\]
The output is \(a_{Ms+\rho}=x a_s+y a_{s-1}\).

Write \(t=t_0+Mi\), \(0\le t_0<M\), source position
\(jM+r\) in \(Z\), and high multiplier degree \(bM\).
Put \(3(t_0-r)=c_rM+\rho_r,\ 0\le\rho_r<M\).
The applicable high index is \(s=3(i-j-b)+c_r\).
There are at most four consecutive carries. Group the
two taps by offset \(c_r,c_r-1\), giving at most five
common masks even after taking sums of distinct targets.
For the physical \(M=4\bmod9\), \(t_0=(5M-2)/9\)
and \(-2\le c_r\le1\). If \(c_r=-2\), then
\(\rho_r\ge (2M+7)/3>M/2\). Its most significant
digit forces \(y=0\). This removes offset \(-3\),
leaving at most four masks. This last tightening
followed the first replay.

As \(r\) varies, \(\rho_r\) permutes all words.
For states \((1,0),(0,1),(1,1)\) the numbers of
transitions among nonzero states are the rows of
\[
 \begin{pmatrix}2&0&1\\1&1&1\\3&1&0\end{pmatrix}.
\]
Consequently the number of viable words satisfies
\(W_0=1,\ W_1=3,\ W_m=2W_{m-1}+4W_{m-2}\).
For example, multiplication of the all-ones column
by the square of this matrix gives twice the first
product plus four times the column. Induction gives
\(3\lambda^{m-1}\le W_m\le\lambda^m\)
for \(\lambda=1+\sqrt5\).

After merging repeats, take the largest surviving
target \(t_*\). In the \(M\) positions ending at
\(t_*\), lower targets contribute nothing and the
high factor contributes just its constant. Thus the
number of live positions here is exactly
\(\#\{0\le n<M:a_{3n}=1\}\). For every viable
low prefix of \(m-1\) digits append a final digit \(d\).
If the prefix residue modulo three was \(u\), take
\(k=-(u+d)\bmod3\) in \(\{0,1,2\}\), so
\(kM+\rho=3n\). The three high pairs
\((a_k,a_{k-1})\) are \((1,0),(1,1),(0,1)\).
Testing each of the three possible prefix states
and three residues gives at least two good digits
out of four in every case. The count is therefore
between \(2W_{m-1}\) and \(W_m\). At physical depth
the log base two bounds from \(6\lambda^{m-2}\)
and \(\lambda^m\) are 93,802,517.67 and 93,802,518.48
rounded outwards.

## More ternary digits

Consider a prefix \(r\bmod 3^j\) starting with low
digits two, zero. Write the section of \(D\) as
\(A^{\delta_j}F_j(R)\) with
\(\delta_j=(8r+1)/3^j\). After \(F_1=(1+R)^{-2}\)
each step (1) is algebraic. At infinity take
\(z=1/R\) and valuation \(v(z)=1\). Each backward
cube root has valuation \(-1/3\) and the old argument
\(\kappa+\kappa^2+\kappa^3\) has valuation \(-1\).
These assertions persist down a whole backward path.
After stripping leading monomials, the units and their
odd roots are in \(\overline{\mathbb F}_2[[z^{1/3}]]\)
by simple-root lifting. Thus all summands share the
same valuation class modulo \(\tfrac13\mathbb Z\).
Writing \(d_j\) for the new digit, this class obeys
\[
 v_j\equiv v_{j-1}+(4d_j-\delta_{j-1})/3
     \equiv(\delta_j-1)/2\pmod{\tfrac13\mathbb Z}.
\]
The initial valuation is two. Cancellation leaves this
class unchanged for any nonzero sum. Each such section
is nonzero by Dirichlet's theorem on the reduced class
\(8r+1\bmod 8\cdot3^j\), which is \(17\bmod72\).
Primes in that class give one by the earlier divisor
identity. Since \(3\nmid 8r+1\), the valuation has
exact denominator \(3^j\) for \(j\ge2\). The extension
degree is at least \(3^j\) by ramification. At 43 digits
even one bit per entry of a full basis exceeds \(2^{67}\).
This argument prices a dense field representation only.
It leaves open implicit evaluation of a selected coefficient.

## Replay and cost

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B prime_norm_window_boundary_pairs.py
~~~

The [replay](prime_norm_window_boundary_pairs.py) matched
6,561 first-digit coefficients and 729 signed levels,
including 130 with multiple representations. The 36
translated and tagged masks gave 180 matching bits.
All 27,300 carry checks, nine final-digit cases and
3,280 prefix denominator calculations passed. The
wrong second digit changed 341 bits. Dropping the
Jacobian, the high multiplier or the carry changed
355, 352 or 3,504 bits respectively. For powers of four
from 4 to 4,096 the viable counts were 3, 10, 32, 104,
336, 1,088 and the last blocks gave 2, 8, 22, 70, 228,
726. The first offline M4 run took .15 CPU and .17
wall seconds, with 20,463,616 bytes peak RSS. Direct
signed enumeration checks the output independently
of the formal-series calculation. A separate physical
evaluation has yet to be demonstrated.

Constructing the dense input \(Z\) through a target
\(t\ge3636\cdot 2^{332192808-18}\) already exceeds
\(2^{332192801}\) coefficient positions. Building
the common base \(P\) from \(Z\) still leaves a high
series through \(\lfloor t/M\rfloor\) for each requested
power. Even free preparation would leave the explicit
last block above the annual \(2^{67}\)-bit transfer
budget at 320 GB/s. No training, inference, physical
testing, holdouts, GPU or Colab were used.

The [calendar](prime_norm_window_radix.md) after
deterministic proof and independent replay allows
19,018,314.47 seconds for 23 answers or 5,766,536.54
seconds for 75, including preparation, decoding and
overruns. The respective discovery floors .50002740
and .50047482 require timely exact answers and
Dirichlet GRH. The [direct estimate](prime_norm_window_reciprocal.md)
remains about 138,222 years for half odds on one T4
with one concurrent M4 thread. The next test is to
contract the four masks with \(Z\) by a recursion
that also generates its necessary sections. Charge
distinct sections reached and the high powers before
crediting any reduction in the number of taps.
