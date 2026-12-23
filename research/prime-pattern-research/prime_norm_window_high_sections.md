# Sharing the high powers by one inverse substitution

## Protocol · 2026-12-20

Continue the [two ternary sections](prime_norm_window_boundary_pairs.md).
The targets have \(t=t_0+Mi,\ t_0=(5M-2)/9\), with \(i\)
even. Put \(H=\Lambda_{M,t_0}(ZU)\). Remove the individual
powers \(P^{i+5/9}\) in one formal residue substitution.
Try splitting by \(d=i\bmod8\) before substitution. Predict
that for every \(d=0,2,4,6\) the result is
\[
 Y_d=\Lambda_{8,d}\big((1+R)^{d+1}H\big),\qquad
 B_d(q)=Z^{9d+5}(1+R)^{2/3-d/2}Y_d,\quad R=R(q).
\]
Require all rank and translate addresses, masks with repeated
requests, and cancellation of identical requests. Test all
high indices of the unsplit identity and all even indices
of the split identity in a width-4,096 signed example with
\(M=4,256\). Break the Jacobian, a lane shift, the low
polynomial and the carry at its upper endpoint.

Use the normalized theta action of the joint-section
calculation. Compare the \(R\)-coordinate trace into
level \(M\) with the native \(q\) sections, including
the \(R^M\) wrap for \(d+1\). Predict that no nonempty
merged mask of shifted \(B_d\)'s can descend to a
proper subfield after taking the \(8M\)-th power and
dividing by the signed series. Check uniqueness of the
resulting monomials on reduced weighted panels. Distinguish
the cost of a full field basis from the cost of a selected
coefficient. Also compare the number of fixed sparse
sections needed at splits 2, 4, 8 and 16.

Run one offline single-thread M4 replay at low priority,
at most two CPU seconds including any corrections. Reject
on any mismatch or ineffective specified control. No
production candidates, training, holdout, GPU or cloud.

## Result

One reversion suffices for every high index. If only the
physical indices are wanted, four fixed sections of the
same input, one common coordinate substitution and a
short recurrence between their multipliers suffice. There
are no target-dependent power series left to generate.
For a nonempty binary query the resulting shifted sum
retains the full degree \(8M\) of the normalized theta
extension. Forming a complete basis or a full series
prefix still exceeds the annual budget.

## Removing the target-dependent powers

Use the [previous notation](prime_norm_window_boundary_pairs.md)
\[
 F(q)=\sum_{x,v\in\mathbb Z}q^{2x^2+x+9v^2-2v},
 \quad P(R)=R/q(R)=Z^{72}/(1+R)^3,\quad
 Z(R)=A(q(R))^{1/9}.
\]
In particular \(F(q)=(1+R)P^{2/9}ZU\) at \(R=R(q)\).
All fractional unit powers use odd denominators and
constant one. Write \(M=2^{110730962}\), so \(M=4\bmod9\)
and \(t_0=(5M-2)/9\). The [guarded levels](prime_norm_window_strips.md)
have \(9t+2=(N-1)/8\) of valuation exactly \(\log_2 M\).
Hence \(t=t_0+Mi\) with \(i\) even. This persists under
the additional shifts by a multiple of \(2M\).

Let \(H=\Lambda_{M,t_0}(ZU)\). By the earlier scalar
formula and Frobenius,
\[
 [q^{t_0+Mi}]F=[R^i]H(R)P(R)^{i+5/9}.
\]
For any binary series \(G\), substituting \(R=R(q)\)
in the coefficient residue and using \(dR/R=(1+R)dq/q\)
gives
\[
             [R^i]G(R)P(R)^i=[q^i](1+R(q))G(R(q)).       \tag{1}
\]
Thus a single substitution with \(G=HP^{5/9}\) answers
every high index, including the odd ones. The factor
\((1+R)P^{5/9}ZU=F(q)\sum_{n\in\mathbb Z}q^{3n^2+2n}\)
also has a unary-product expression. Indeed the extra
factor \(P^{1/3}=A^{8/3}/(1+R)\) is \(f_3^3/f_1\)
by Jacobi, where \(f_j=\prod_{k>0}(1+q^{jk})\).
Dividing \(H\) by \(ZU\) in this variant still costs
a series division. The algebraic normalization below
uses \(H^M\) for the numerator.

### Four lanes with a common input

Write \(i=8j+d\), \(d=0,2,4,6\). Since
\(-3d-5/3\equiv d+1\bmod8\) in the binary integers,
\[
 P^{d+5/9}=(1+R)^{d+1}
           \left[Z^{9d+5}(1+R)^{-1/3-d/2}\right]^8.
\]
Taking the section first and applying (1) at index
\(j\) proves
\[
 \begin{aligned}
 Y_d(R)&=\Lambda_{8,d}\big((1+R)^{d+1}H\big),\\
 B_d(q)&=\left.Z^{9d+5}(1+R)^{2/3-d/2}Y_d(R)
                                      \right|_{R=R(q)},\\
 [q^j]B_d&=[q^{t_0+M(8j+d)}]F .
 \end{aligned}                                                   \tag{2}
\]
The four multipliers are a geometric progression with
ratio \(Z^{18}/(1+R)=A(q^3)/A(q)\), evaluated in the
same coordinate. A common binary transform handles the
four \(Y_d\)'s. Take \(g_k=H_{2k}+H_{2k-1}\) with
\(H_{-1}=0\). For \(h=0,1,2,3\),
\[
       Y_{2h}=\sum_{a\subseteq h}\Lambda_{4,a} g ,
\]
where the subset is on the two binary digits. This follows
from \((1+R)^{2h+1}=(1+R)(1+R^2)^h\). It takes four
pair sums and four further binary additions per block of
eight, retaining the preceding carry. The subset matrix
is triangular with diagonal ones, so these four outputs
can encode four arbitrary independent inputs.

For a general dyadic split \(L\ge2\), leave
\(Z^{(72d+40)\bmod L}\) inside the section as well as
\((1+R)^{(-3d-5/3)\bmod L}\). The latter exponents run
through all odd residues as \(d\) runs through the even
residues. The naive polynomial expansion uses
\(2\cdot3^{\log_2 L-1}\) terms across all lanes. The
residual \(Z\) powers are zero up through \(L=8\),
then a common eight at \(L=16\). Above 16 this direct
expansion needs \(L/16\) distinct powers since
\(\gcd(144,L)=16\).

## Effect on the normalized trace

Use the cyclic degree-\(D\) theta action and the
relative trace from the [joint sections](prime_norm_window_joint_sections.md)
over the odd extension containing the algebraic
selector \(U\). In that notation
\[
 N_{D,r}=\frac{R^r(\Lambda_{D,r}(ZU))^D}{ZU},
 \quad
 \operatorname{Tr}_{D:D/2}N_{D,r}
       =(1+R)^{-D/2}N_{D/2,r\bmod(D/2)} .
\]
Write \(D=8M\), \(r_d=t_0+Md\). The polynomial in
(2) gives the exact connection
\[
 \widehat N_d=\frac{R^{r_d}Y_d^D}{ZU}
      =\sum_{a\subseteq d+1} R^{Ma}
             N_{D,t_0+M((d-a)\bmod 8)}.
\]
When \(a=d+1\), the wrap contributes a full shift of
one in \(Y_d\). Its \(D\)-th power accounts for the
same formula at this endpoint. Tracing through the
three levels, the sum of the weights is
\((1+R)^{M(d+1)}\). Hence
\[
 \operatorname{Tr}_{D:M}\widehat N_d
          =(1+R)^{M(d-6)}N_{M,t_0}.                       \tag{3}
\]
In the original variable set \(T_{D,r}=q^r
(\Lambda_{D,r}F)^D/F\). Direct substitution from (2)
gives a second check,
\[
        \widehat N_d=(1+R)^{1+M(d-7)}T_{D,r_d},\qquad
        N_{M,t_0}=(1+R)^{1-M}T_{M,t_0}.
\]
Adding the eight native residue projections above
\(t_0\bmod M\) therefore recovers (3).

### Simultaneous shifted sums

The variable \(q\) is transcendental over the algebraic
function field in \(R\). To see this, the support of
\(R(q)\) is the disjoint union of positive squares
times \(1,2,3,6\). Its density is zero and it contains
every positive square. If it were algebraic over
\(\mathbb F_2(q)\), Christol's theorem would give a
finite automaton reading binary indices, which may
be taken most significant digit first. Arbitrarily
long gaps contain entire aligned dyadic blocks of
unbounded length. Replace the positive prefix of each
such block by a shortest positive prefix reaching the
same state. The new prefixes are bounded, and all
suffixes of the specified length still give zero.
But every interval \([k2^s,(k+1)2^s)\) with bounded
positive \(k\) contains a square for sufficiently
large \(s\), a contradiction. Algebraicity of \(q\)
over \(\mathbb F_2(R)\) would give the same polynomial
dependence. Since \(Z^{72}=R(1+R)^3/q\), adjoining
\(Z\) is a purely transcendental extension that fixes
both \(q\) and \(F=Z^{17}C(R)\) under the theta action.
It preserves the cyclic degree and trace.

For any actual binary mask cancel repeats. For each
remaining \(i=8j+d\) choose \(s=j_*-j\) with \(j_*\)
the largest remaining \(j\). The answer is the single
coefficient at \(j_*\) of
\[
           S(q)=\sum_{(d,s)}q^s B_d(q).
\]
An empty mask gives zero. Otherwise
\[
 \operatorname{Tr}_{D:1}\left(S^D/F\right)
      =\sum_{(d,s)}q^{Ds-r_d}.
\]
Indeed the full trace of each \(T_{D,r_d}\) is one
by (3) and the base trace of \(N_{M,t_0}\). The powers
are all distinct because \(0\le r_d<D\) and the
residues for the four \(d\)'s differ. This trace is
nonzero for every nonempty mask, including separate
address bits, without any independence assumption.
In a cyclic extension of 2-power degree in characteristic
two every proper intermediate field has zero full trace.
Thus \(S^D/F\) has full degree \(D\). The argument
leaves open a compact expression or an evaluator for
just the selected coefficient.

## Replay and cost

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B prime_norm_window_high_sections.py
~~~

The [first replay](prime_norm_window_high_sections.py)
used .51 CPU seconds and .55 wall seconds on one M4
thread with peak RSS 23,052,288 bytes. Direct signed
enumeration matched 1,040 high coefficients and 520
even outputs. It checked 36 mixed taps, 32,768 normalized
and 32,768 relative-trace coefficients. The trace check
uses the known permutation action by summing native
residues. The miniature rank and translate panels gave
252 matching bit replies, including 28 empty masks and
3,482 surviving monomials. Omitting the Jacobian,
using the next lane, omitting the polynomial and losing
the carry changed 515, 234, 262 and 243 bits respectively.
The four split sizes gave 2, 6, 18 and 54 raw taps.

This removes the need for a separate power per target.
A complete \(B_d\) prefix would still exceed
\(2^{221461836}\) coefficients for a physical target
\(t\ge3636\cdot2^{332192808-18}\). A full extension basis
needs \(8M=2^{110730965}\) entries even before charging
their representation. Either explicit approach exceeds
the \(2^{67}\)-bit annual transfer ceiling. Generating
\(H\), substituting \(R(q)\), obtaining the common units,
and extracting the masked coefficient still require a
priced implicit method. The [23-answer calendar](prime_norm_window_zero.md)
leaves 19,018,314.47 seconds after the stated execution,
proof, independent replay and reserve charges. The
.500027405556 floor requires timely answers and Dirichlet
GRH. The [direct estimate](prime_norm_window_reciprocal.md)
remains about 138,222 years for half odds on one T4
and one concurrent M4 thread. No training, inference,
production tests or holdouts were used.

The next test is to combine sparse substitution of
\(R(q)\) with a recursion for a requested coefficient
of the four \(Y_d\)'s. Count the distinct source
coefficients touched after summing the actual mask.
The full-field trace obstruction alone gives no such
count.
