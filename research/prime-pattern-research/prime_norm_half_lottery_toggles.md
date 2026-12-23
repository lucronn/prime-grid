# Odd carries, four calibration bits and translated bins

## Protocol · 2026-12-20

Continue the [third-bit experiment](prime_norm_half_lottery_doubling.md)
on the same [screened packets](prime_norm_half_lottery_runs.md).
Set \(M=2^h\), \(I=[-M/2,M/2)\) on the integers and
\[
 A_e(v)=6v^2+(6e-1)v+e,\qquad g(t)=8t^2+3t,\qquad
 \Phi_e(t)=A_e^{-1}(T-g(t)).
\]
Both maps being inverted have odd divided differences.
Use the 2-adic root with its low representative \(r_e\)
in \(I\) and \(X_e=(\Phi_e-r_e)/M\). The main target
is \(T=(M/2-1)/3\) at odd \(h\), common to all draws
of the plan at that depth. A calculation at this
precision supplies an intermediate bit of a congruence
reader. Discovery requires the exact signed test and
then a proof.

* Try to compute \(A_2=\sum_{t\in I}\binom{X_0+1}2\bmod2\)
  from the [cheap first sum](prime_norm_half_lottery_prefixes.md)
  and the number of odd \(X_0\) modulo four. Decompose
  the latter into two marginal counts and one intersection
  parity. Test whether the marginals, including the known
  first sum, suffice. Look for equal summaries requiring
  different answers. Derive an affine floor-sum step,
  the depth where it first works on every prefix and
  the number of distinct slope problems.
* For the intersection word over varying targets,
  test whether a half-shift at one depth reduces to
  the previous depth. Measure the rank after restriction
  to the legal low residue \(1\bmod4\). At the fixed
  prescribed target allow a correction only on the
  support of the second mask. Bound how many separate
  address corrections a short periodic approximation
  would need there.
* Try to obtain **all four** calibration bits with one
  forward root per prefix at depth \((h-1)/2\). Charge
  all branches, cuts and carries. Compare with the two
  separate sets of direct lifts, the four reference
  moments, a direct diagonal histogram and the old
  grouped method. Reject on one disagreement.
* Measure the effect of separate phase choices on the
  affine profiles, then take the sum over every prefix
  before testing for an obstruction. At a fixed target
  and arbitrary dyadic precision, slide the whole pair
  of bins by strides dividing \(M\), retaining both
  branches. Predict the exact binary degree of the
  diagonal difference on consecutive bins, including
  beyond the affine precision. Determine the work saved
  by summing a dyadic rectangle directly. Verify the
  restrictions for applying any rank statement to an
  actual draw and to a final scalar.

### Local controls fixed before replay

Use one low-priority M4 thread. Take all \(3\le h\le10\)
and every \(0\le T<M\) for the marginal decomposition,
the intersection recurrence and cyclic orders. Compare
with a separate modular table of the forward root.
For each odd \(5\le h\le11\) use all \(T=1\bmod4\)
in \([0,M)\) through \(h=9\), then use the prescribed
target, 1, 5, 13, 33 and \(-7\). Extend these six
controls through \(h=15\). At every depth compare
all four moments and the two contributions from the
conjugate branch. Check the supplied word at the four
cell origins of the [previous replay](prime_norm_half_lottery_doubling.py).
For additional scaling, use just the one-branch method
on the prescribed targets through \(h=23\) odd.

For affine counts take all odd slopes, all offsets
and widths \(4,8,\ldots,64\). Test the composition
and the separate quadratic marginals on the odd panels.
For profiles use powers of five for the odd slope
classes. Keep the final term of the norm after dividing
out its zero at one, including independent phase,
reflection and complement choices.

For row orders take \(3\le h\le6\), stride \(2^d\)
for \(0\le d\le h\), precision \(M2^s\) for
\(s=3,4,5,7,9\), period \(2^{h+s-d}\le512\), and
\(T=1,5,13,-7\). Check the single diagonal and
complementary stencil by direct modular evaluation
on the full period. Include independent rectangle
counts on the short cases. Compute the order after
each successive row difference and the actual ranks.
No fitting or prime-label holdout is involved. All
random controls, if used, have seed 181.

### Refinement after the first replay

The direct split passed, including all six separate
moment bits. Replace the \(2^{(h-1)/2}\) root lifts
by one initial lift and the [signed rotation](prime_norm_half_lottery_lifts.md).
Use the first half of the rotation at twice the
prefix modulus. Recover the canonical origin and slope
from the rotated point, and use shifted quotients to
share floor sums between calibration bits. Predict at
most seventeen ordinary floor sums per prefix on
average, counting all six moments. Keep the independent
one-floor check of the odd count as a separate control.
Replay every previous calibration target and compare
the old grouped cell reader at \(h=5,7,9,11\). Test the
periodic correction cost at every prescribed odd
\(5\le h\le15\), recording the minimum over all
functions of the selected low bits.

## What the two marginal counts lose

For a compatible isometry \(f\), use
\(\bar f(x)\in I\) for its representative modulo \(M\),
and \(d_f(x)=(f(x)-\bar f(x))/M\bmod2\) on \(I\).
An input shift of \(M\) changes that bit. Composition
therefore takes XOR of the bits, with the outer bit
read at the inner low representative. Inversion just
permutes the bit list. Index the mask of \(A_0\) by
its **output** \(y=\bar A_0(v)+M/2\), calling it \(U_h(y)\).
Use \(V_h(y)\) for the output-indexed mask of \(-g\),
extended by \(V_h(y+M)=1+V_h(y)\) over the binary field.
The mask of \(T-g\) is \(V_h(y-T)\). Hence, as integers,
\[
 J(T)=\#\{t:X_0(t)\text{ odd}\}
      =w(U_h)+w(V_h(\cdot-T))-2\sum_{y<M}U_h(y)V_h(y-T).     \tag{1}
\]
Here \(w\) is the number of ones on \([0,M)\).
For \(S_1=\sum X_0\bmod4\) the required bit is
\[
                A_2=(J+S_1)/2\bmod2,
\]
since a square modulo four is its oddness indicator.
At \(h=5\), targets 5 and 9 both have marginal
counts 20 and 19 and \(S_1=3\bmod4\). They give
\(A_2=0,1\) respectively. This defeats even a decoder
using exact marginal counts and the low first sum.

### A recursion on the missing intersection

Let \(I_h(T)\) be the parity of the product sum in (1).
The weight of \(U_h\) is even, as follows by summing
\((6v^2-2v)/M\) over centered \(v\) modulo two.
Thus \(I_h\) has period \(M\). For \(C=M/2,\ h\ge3\)
the two masks obey
\[
 U_h(y)+U_h(y+C)=U_{h-1}(y),\qquad
 V_h(y)+V_h(y+C)=V_{h-1}(y),\qquad 0\le y<C .
\]
Indeed in nonnegative input coordinates \(b=v+M/2\)
or \(t+M/2\), the shifted outputs modulo \(2M\) are
\(6b^2-b+M\) and \(-8b^2-3b\). Increasing \(b\) by
\(C\) moves these by \(-C,+C\) respectively. Pairing
the high bits gives bit \(\log_2 C\) of each original
quadratic, complemented for the first. These are
exactly the masks for size \(C\).

On the anti-periodic extension,
\(V_h(y)+V_h(y-C)=1+V_{h-1}(y)\). Therefore
\[
 I_h(T)+I_h(T+C)= I_{h-1}(T)+c_h,\quad
 c_h=\sum_{y<C}U_h(y)=1+w(U_{h-1})/2\pmod2 .                \tag{2}
\]
To see the last equality set \(k_b=\lfloor(6b^2-b)/C\rfloor\)
for \(0\le b<C\). The first half of the mask has the
values \(1+\lfloor k_b/2\rfloor\bmod2\) in some order.
The sum of the \(k_b\) is \(2(C-1)^2\) by the low
permutation, and \(C-w(U_{h-1})\) of them are odd.

At \(h=5\) the words for \(T=j+4n,\ j=0,1,2,3\)
in increasing \(n\) are 10101101, 11001100,
11110011 and 11011101. Their binary Newton degrees
are 7, 2, 6, 3. Since a half-period difference
is the consecutive difference raised to that power,
(2) proves the exact cyclic ranks for every \(h\ge5\).
With \(L'=M/4\) these are
\[
                  L',\quad L'-5,\quad L'-1,\quad L'-4.
\]
In particular the legal residue one still has rank
\(L'-5\). On all targets the rank is \(M\), since
the sum over all four residue words is odd in total.
The recursion supplies a difference and leaves a half
of the word to determine. An initial independent
guess that this difference was always one failed on
277 of 539 controls. Rank alone gives no cost for
reading the one prescribed coefficient.

### At one target, even after dropping the zero addresses

Take odd \(h=2d+1\), \(m=2^d\ge8,\ N=2m,\ M=mN\).
Try to replace \(U_h\) by **any** function of \(y\bmod N\)
and correct individual addresses only where
\(V_h(y-T)=1\). For every fixed \(T\) the necessary
number of corrections is at least
\[
      \frac M4\left(1-\frac{6(2+\log(2m))^2}{m}\right).       \tag{3}
\]
Here \(\log\) is natural. This bound concerns exact
mask values on the retained addresses. Errors in
pairs may cancel in the final parity.

To prove it, work on \(y=c+Nj,\ 0\le j<m\). Both
signs \(s_U=(-1)^{U_h}, s_V=(-1)^{V_h(\cdot-T)}\)
are translates of \(S(\lambda j)\), where
\(S(j)=(-1)^{\lfloor j/m\rfloor}\) has period \(2m\).
Indeed lifting either quadratic at stride \(N\)
kills the quadratic term modulo \(2M\). The slopes
are \((12v-1)^{-1}\) and \((-16t-3)^{-1}\) modulo
\(2m\), at the corresponding first residues. As the
class changes, \(v,t\) are permutations modulo \(N\)
and their gaps have the same valuation. Hence the
first slope and the ratio of slopes run uniformly
over a class modulo four, since their differences
have exactly the input gap valuation plus two up to
truncation. The second slope is uniform on its class
modulo sixteen.

Write \(W(k)\) for the absolute normalized Fourier
coefficients of \(S\). They vanish at even frequencies
and equal \(1/(m|\sin(\pi k/(2m))|)\) at odd ones,
so \(\sum W\le2+\log(2m)\) by the sine chord bound.
The absolute mean over the first half of a translated
sign is at most \(\sum_k W(k)W(\lambda k)\), by
geometric summation. Averaging over a class modulo
four gives \((\sum W)^2/m\) by reflection symmetry.
A class modulo sixteen costs at most four times this.
The product of the two signs has period \(m\), so
the same bound for a class modulo four applies to
its mean by the ratio rule. In one class the best
constant on \(V=1\) has errors
\[
 \frac12\left(\#\{V=1\}
          -\left|\sum_{V=1}s_U\right|\right).
\]
Insert \(1_{\{V=1\}}=(1-s_V)/2\) and average to get
(3). At the physical depths the relative error term
is less than \(2^{60-d}\).

## A single floor sum for an affine leaf

For \(n=2^\ell\ge4\), \(a\) odd and \(0\le b<2n\), put
\(J_n(a,b)=\#\{0\le y<n:\lfloor(ay+b)/n\rfloor\text{ odd}\}\).
Then, modulo four,
\[
 \begin{aligned}
 J_n(a,0)&=
 \begin{cases}
 (a-1)/2&\ell\text{ even},\\
 -((a-1)/2)^2&\ell\text{ odd},
 \end{cases}\\
 J_n(a,b)&=J_n(a,0)-b+
       2\sum_{j=1}^b\left\lfloor\frac{-a^{-1}j}{n}\right\rfloor ,
                                                               \tag{4}
 \end{aligned}
\]
where the inverse is modulo \(2n\). At each increment
of \(b\) precisely one input crosses a boundary.
The new high bit is the parity of the displayed floor.
It contributes \(+1\) when set and \(-1\) otherwise.
Use the [ordinary Euclidean floor sum](pell.py).

For zero intercept, even inputs give the previous
width and odd inputs pair as \(y,n-y\) with equal
high bits. For \(n\ge8\) the parity on odd \(0<y<n/2\)
is the sign bit of
\(\prod_{y}2\sin(\pi a y/n)\) over these inputs.
At \(a=1\) the product is \(\sqrt2\), by evaluating
\(X^{n/2}+1\) at one and pairing conjugates.
Under \(\zeta_{2n}\mapsto\zeta_{2n}^a\) the powers of
\(i\) in the sine product cancel since \(n/4\) is
even. The sign is \((2/a)=(-1)^{(a^2-1)/8}\) by
writing \(\sqrt2=\zeta_8+\zeta_8^{-1}\). Starting
at width four, this gives exactly (4).

For a single quadratic \(a x^2+b x+c\) with \(a\)
even, \(b\) odd and \(w=\nu_2 a\) odd, let
\(D=2^{(h-w)/2}\) at odd \(h\ge w\), and \(n=M/D\).
Split \(x=x_0+D y,\ x_0\in[-M/2,-M/2+D)\).
After removing the low digit, the high variable has
slope \(2a x_0+b+aD\bmod2n\), since \(aD\) is an
odd multiple of \(n\) and \(y^2=y\bmod2\). Its
intercept is the ordinary shifted quotient at \(x_0\).
These are \(D\) different slopes by their exact gap
valuations. At a smaller dyadic stride the second
difference \(2aD\) no longer vanishes modulo \(2n\)
with the corresponding \(n\). Thus the first and second
marginals of (1) use \(m\) and \(m/2\) affine leaves
in this split.

## One initial root for the four calibration bits

The previous [third-bit formula](prime_norm_half_lottery_doubling.md)
uses \(A_j=\sum_t\binom{X_0+1}j\), and \(B_j\) given
by the branch-zero sum on even \(r_0\) plus the
branch-one sum on odd \(r_1\), all modulo two.
For \(T=1\bmod4\), the diagonal at offset \(u\) is
\[
 \binom{-u}4+A_2\binom{-u}3+(A_3+1)\binom{-u}2+
          (A_4+B_2)\binom{-u}1+A_5+B_3.                     \tag{5}
\]
Here \(h=2d+1\ge5\), \(m=2^d,\ N=2m\). The following
procedure computes the six moment bits for odd \(T\)
using a single initial root and \(m\) successive
prefixes. None of the steps requires a table of length
\(M\).

### Removing the second branch

The identity \(A_1(-1/3-v)=A_0(v)\), here using the
quadratic subscripts, gives \(\Phi_1+\Phi_0=-1/3\).
Since \(M=2\bmod3\), the centered sum \(r_0+r_1\)
is \((-M-1)/3\) or that number plus \(M\). Define
\(\chi=1_{\{r_0>(M-2)/6\}}\). Then
\[
 X_1=1/3-\chi-X_0,\qquad r_1\bmod2=1-r_0\bmod2 .
\]
Both selections for \(B_j\) are exactly the odd
\(t\). Write \(X=X_0,\ X'=X+\chi\), and
\(a_j(X)=\binom{X+1}j\bmod2\). The four residues
of \(X\) modulo four give the identities on that set
\[
 \begin{aligned}
 a_2(X)+a_2(X_1)&=a_2(X)+a_2(X'),\\
 a_3(X)+a_3(X_1)&=a_3(X)+1_{\{X'=1\bmod4\}} .
 \end{aligned}                                                \tag{6}
\]
The first is also \(\chi\,1_{\{X\text{ even}\}}\).
This keeps the discontinuity of the real cut.

### One quadratic lift at each prefix

Take \(t=t_0+m y,\ -M/2\le t_0<-M/2+m,\ 0\le y<N\).
Write \(\Phi_0(t)+M/2=u_0+m Z(y)\) with \(0\le u_0<m\).
Set \(v_0=\Phi_0(t_0),\ p=12v_0-1,\ D=-(16t_0+3)/p\).
Direct substitution of \(w=Z(y)-Z(0)\) gives
\[
 p w+(16t_0+3)y+N(3w^2+4y^2)=0 .
\]
Thus \(w=Dy\bmod N\) and \(w^2=D^2y^2\bmod2N\).
As \(N\ge8\), the complete lift through \(8N\) is
\[
 Z(y)=Z(0)+Dy+Nc y^2\pmod{8N},\qquad
 c=-(3D^2+4)/p=3+4(t_0\bmod2)\pmod8.                         \tag{7}
\]
For the odd count alone, \(Z(y)\) is affine modulo
\(2N\) with slope \(D+N\). Its slopes over the
prefixes are exactly the \(m\) residues three modulo
four, since a change of \(t_0\) changes \(v_0\) by
the same valuation and \(D\) by that valuation plus
two. The quadratic term is essential. Halving the
prefix stride leaves a second difference of valuation
\(d+1\) after removing the low digit at the new stride,
below the required \(d+3\) bits. Indeed the quadratic
Taylor coefficient of \(\Phi_0\) has valuation one and
higher coefficients have valuation at least their
degree minus one. The additional factor \(2^j-2\)
in a second difference at zero contributes one bit
at every degree \(j\ge2\).

For all six moments split \(y=2j+\epsilon\), \(j<m\).
The two progressions have respective intercepts
\(Z(0)\) and \(Z(0)+D+Nc\) and strides \(2D+4N\)
and \(2D\). This uses \(4c j^2=4j\bmod8\).
From each term \(Z\) read
\[
 X=\lfloor Z/N\rfloor\bmod8,\qquad
 K=1+\left\lfloor\frac{(2M-1)/3-u_0}{m}\right\rfloor,\quad
 X'=\lfloor(Z+N-K)/N\rfloor\bmod8 .
\]
Indeed \(Z\bmod N\ge K\) is the centered correction
\(\chi\).

Use \(S(l,b)=\sum_{j<m}\lfloor(Z+b)/(lN)\rfloor\bmod2\)
for each progression. In the next equations \(a_j\)
denotes its sum over that progression. The needed
tests are
\[
 \begin{aligned}
 a_2&=S(2,N),\qquad a_4=S(4,N),\qquad a_3=a_4+S(4,2N),\\
 a_5&=\sum_{i=4,6}\big(S(8,-iN)+S(8,-(i+1)N)\big),\\
 b_2&=a_2+S(2,2N-K),\\
 b_3&=a_3+S(4,4N-K)+S(4,3N-K).
 \end{aligned}                                                \tag{8}
\]
For example \(a_5\) selects \(X=4,6\bmod8\). Use the
last two lines only on odd \(t_0\). Thus (8) needs
\(2m\cdot7+m\cdot3=17m\) ordinary floor sums.
The independent check via (4) uses another \(m\).

### Transporting the origin

The first run computed each \(v_0\) separately.
Instead start at \(v=0,\ g(t)=T\bmod8M\) with one
simple root lift. Reuse the [signed rotation](prime_norm_half_lottery_lifts.md)
on the first branch at base \(2m\), precision
\(4(2m)^2=8M\). Its first \(m\) points visit all
classes modulo \(m\) on either axis. The step is
\[
 (v,t)\longmapsto
 (v-(8p+q)/49,\ t+(p-6q)/49),\qquad p=12v-1,\ q=16t+3 .
\]
The rational denominators are units. Both changes are
odd, and the linear part is the identity modulo four,
so doubling a step raises each displacement valuation
by exactly one. These two coordinates supply both
the prefix and a lifted point on it.

At a transported point write \(j_0=\lfloor(t+M/2)/m\rfloor\)
and \(z_0=\lfloor(v+M/2)/m\rfloor\). Apply (7) with
\(y-j_0\) in place of \(y\), using \(D=-q/p\) there.
The canonical intercept and slope are
\(z_0-Dj_0+Nc j_0^2,\ D-2Nc j_0\bmod8N\).
Apart from the initial lift this needs \(m-1\)
rotations, \(m\) odd modular inversions for slopes,
the stated floor sums and linear bookkeeping, all
on \(O(h)\)-bit numbers. Working memory for the
streamed calculation is a bounded number of these
integers. Each Euclidean floor sum has \(O(h)\)
iterations. A modular inverse and a Euclidean step
both carry a size-dependent cost.

For comparison, obtaining four entries of (5)
separately with the earlier [grouped counter](prime_norm_half_lottery_pool.py)
at period eight uses \(4\cdot2\cdot2\cdot4m=64m\)
root groups, each with two floor sums. The faster
calibration still requires **\(2^{55365498}\)** or
**\(2^{83048007}\)** prefixes. Even one visit per
prefix at a hypothetical \(10^{18}\) visits per
second exceeds the entire acquisition budget by
many orders of magnitude.

## How much can the affine profiles share?

In this section the profile includes all offsets of an
affine leaf. It can be used for repeated calls to (4).
In a ring of binary words of dyadic length \(P\), put
\(z^P=1,\ \tau=1+z\). The order is the first nonzero
power of \(\tau\), with order \(P\) for zero. The
first difference of \(J_N(a,b)\bmod4\) in \(b\) is
one or minus one. Encoding its sign gives a shifted
or complemented word of the form
\[
 V_s(z)=\sum_{0\le j<N}z^{s j},\qquad P=2N ,
\]
with odd \(s\) equal up to sign to the slope. These
are the positions of a crossing in the first half.
The high bit along an affine input uses the inverse
slope and gives the same slope family.

All \(V_s\) have order \(N-1\). Divide by
\(\tau^{N-1}\), keeping through degree \(N\), and
call the unit \(W_s\). Reflection is substitution
\(z\mapsto z^{-1}\), denoted by a star. The product
\(Q_s=W_s W_s^*\) is invariant under arbitrary shifts,
reflection and complement of a word. The first two
operations introduce cancelling monomials. Complement
adds \(\tau^N\) to the unit, with the two cross terms
cancelling at degree \(N\). Geometric summation gives
\[
    Q_s=\frac{X}{z^s+z^{-s}}\pmod{\tau^{N+1}},
          \qquad X=z+z^{-1}=\tau^2/z .
\]
Indeed \((1+z^{sN})/\tau^N\) can contribute a term
at degree \(N\) in the unit, but the same term occurs
in its reflection. Keeping this last degree matters.

Use \(s_j=s_0 5^{j2^w}\) for fixed odd \(s_0\)
and \(4\cdot2^w\le N\). Then
\[
         \operatorname{ord}_\tau\Delta_j^k Q_{s_0}
                    = 4\cdot2^w k,\quad 0\le k\le N/(4\cdot2^w).
                                                               \tag{9}
\]
To see this, factor out the common \(X\) and consider
\(1/(z^{s_0}+z^{-s_0})\) as a Laurent series in \(X\).
It begins at \(X^{-1}\) by the two-term recurrence
for \(z^s+z^{-s}\). With \(t=5^{2^w}\), replacing
\(z\) by \(z^t\) changes \(X\) by
\(z^{-t}(1+z^{t-1})(1+z^{t+1})\) of order
\(4\cdot2^w+2\) in \(\tau\). The difference of
the substitution and identity thus raises an odd
leading Laurent exponent by exactly \(2\cdot2^w\)
in \(X\), which keeps it odd. Multiplying back by
\(X\) proves (9).

At \(w=0\) the slopes in (7) cover the whole coset.
The distinct orders give rank at least \(N/4+1\)
for the norm words. If any independently realigned
original family has rank \(r\), all its norms are
in the span of the \(r\) diagonal and \(\binom r2\)
symmetric cross products of a basis. Therefore
\[
                  r(r+1)/2\ \ge\ N/4+1.
\]
The physical ranks are at least \(2^{27682749}\)
and \(2^{41524003}\) for this representation. This
argument allows arbitrary phases. A formula evaluating
only the needed offset of each leaf has a weaker
output requirement.

## After adding every prefix, at any degree precision

The next result uses actual sums at one fixed odd \(T\).
It also covers whole-bin steps and includes the nonlinear
lift at high precision. Here take arbitrary \(0\le d\le h\),
\(m=2^d,\ N=M/m,\ P=2^s N,\ s\ge3\). Let \(H(x,y)\)
be the parity of the full two-branch count with
\[
 \begin{split}
 &v\in mx+I,\quad t\in my+I,\\
 &A_e(v)+g(t)=T\pmod{mP}.
 \end{split}
\]
Let \(F(x,y)=H(x,y)+H(x+N,y+N)\) be the diagonal
difference. Define \(F_{\rm long}\) by adding \(F\)
at horizontal shifts \(4Ni,\ 0\le i<2^{s-3}\).
All inputs have period \(P\) in both \(x,y\).
For a fixed \(y\) encode the row in powers of \(z\)
with horizontal index as exponent.

### Exact finite differences

Write \(\delta=1_{\{d=0\}}\). For every origin and
\(j\ge0\),
\[
 \begin{aligned}
 \operatorname{ord}_\tau \Delta_y^j F
      &=\min(P,4N-1-\delta+j),\\
 \operatorname{ord}_\tau \Delta_y^j F_{\rm long}
      &=\min(P,P/2-1-\delta+j).
 \end{aligned}                                                \tag{10}
\]
In particular no bound \(s\le h+1\) is needed.

For the proof write \(L_0=-M/2\) and \(0\le r<m\).
For each branch define
\[
 C_{er}(Y)=\frac{\Phi_e(L_0+r+mY)-v_{er}}m,\qquad
 D_{er}(Y)=\frac{C_{er}(Y+N)-C_{er}(Y)}N ,
\]
where \(v_{er}\in[L_0,L_0+m)\) is the unique compatible
low coordinate. A point at horizontal coordinate \(C\)
belongs to windows with start indices \(C-N+1,\ldots,C\).
In characteristic two the length-\(N\) box sum is the
\((N-1)\)-st consecutive difference. Hence the exact
row identity is
\[
 F(z,y)= z^{1-N}\tau^{N-1}\Delta_y^{N-1}G(y),\qquad
 G(Y)=\sum_{e,r} z^{C_{er}(Y)}
                       \left(1+z^{N(D_{er}(Y)-1)}\right).     \tag{11}
\]
All exponents are integral 2-adics, reduced modulo
\(P\) for the tests. Formal powers in \(\tau\) give the
same truncation.

Write \(C=c_0+c_1Y+\cdots\). By the [implicit quadratic
expansion](prime_norm_half_lottery_prefixes.md),
\(\nu_2 c_i\ge(d+1)(i-1)\) for \(i\ge1\);
\(c_1\) is three modulo four on branch zero and one
on branch one. For \(D\) the positive-degree coefficient
at \(i\) has valuation at least \((d+1)i\) by expanding
the divided difference. At \(i=1\) the first term
\(2c_2\) gives the improved bound \(d+2\).
Also \(D(0)=c_1\bmod4\) since \(mN=M\) and \(h\ge3\).

Use binary Newton degree in \(Y\). In a factor
\(z^{uY^i}\) the expansion
\[
           \sum_{a\ge0}\binom{Y^i}a(z^u+1)^a
\]
spends at least \(a\,2^{\nu_2 u}\) powers of \(\tau\)
at degree at most \(ia\). Degrees add as upper bounds
under multiplication. If \(d\ge1\), every nonconstant
term from a nonlinear power in \(C\) has at least
two more powers of \(\tau\) than its possible degree,
because \(2^{2(i-1)}\ge i+2\) for \(i\ge2\).
For \(d=0\) one extra power suffices. At \(i=2\)
the apparent equality is resolved by the even top
Newton coefficient \((2a)!/a!\) for \(a>0\). At
\(i\ge3\), \(2^{i-1}>i\). Thus in \(z^C\) the top
degree, and for \(d\ge1\) the next degree, come
entirely from \(z^{c_0+c_1Y}\).

For the filter in (11) every variable term from
\(N(D-D(0))\) has excess of powers over degree at
least \(2N+2\) when \(d\ge1\), using the extra bit
at \(i=1\). For \(d=0\) it is at least \(2N+1\)
because \(N=M\ge8\). The constant filter begins
at order \(2N\) on branch zero, with next possible
term at \(4N\). Branch one starts at \(4N\) or higher.
It follows that through order \(2N+j+1\) when
\(d\ge1\), \(\Delta^jG\) is given by the sum on branch
zero of
\[
           \tau^{2N}z^{c_0+c_1Y}(1+z^{c_1})^j .
\]
Its two leading coefficients at each address are
\(1,c_0+Y+j\bmod2\). The first sums to zero.
For the second, the \(v_{0r}\) permute the same
interval as the \(L_0+r\). Subtract the low degree
equations and use the odd derivative to get
\[
  \sum_r c_0\equiv
    T-\frac1m\sum_{u=L_0}^{L_0+m-1}(14u^2+2u)
     \equiv1\pmod2 .
\]
The mean in this formula is even by the linear and
quadratic power sums. If \(d=0\) the unique leading
coefficient already survives at \(2N+j\). Putting
the two box sums back into (11) proves the first of
(10). The longer stencil multiplies by a monomial
times \(\tau^{P/2-4N}\), proving the second.

### Rank and a rectangle rule

For either word let \(B\) be its initial order in
(10) and \(D=P-1-B\). It follows that
\[
 \Delta_x^i\Delta_y^j F=
 \begin{cases}
  1&i+j=D,\\
  0&i+j>D
 \end{cases}                                                  \tag{12}
\]
at every origin, with the corresponding \(D\) for
the longer stencil. Indeed horizontal differencing
multiplies by \(\tau\) up to a unit and the unique
word of order \(P-1\) is constant one. The Newton
coefficient matrix is thus triangular after reversing
its first \(D+1\) columns, with ones on the diagonal.
It follows by the invertible Pascal transform that
**any** \(D+1\) consecutive rows against \(D+1\)
consecutive columns give full rank. This is also the
rank of the entire answer, respectively
\(P-4N+1+\delta\) and \(P/2+1+\delta\).
The leading terms agree with \(\binom{x+y}D\).
The coefficients below this boundary still have to
be acquired.

A dyadic \(U\)-by-\(V\) rectangle sum uses
\(i=U-1,\ j=V-1\) in (12). At or above the degree
threshold its parity is known without reading the
entries. This applies to the expanded diagonal with
every indicated bin present. The test does not supply
general clipped edges or promise a saving at every
precision.

### Independent realignment after summing

Even after separately shifting, reflecting and
complementing each row, for \(d\ge2,\ T=1\bmod4\),
a rank \(r\) has to satisfy
\[
 \frac{r(r+1)}2\ge
 \begin{cases}
 P/4-2N &\text{single diagonal},\\
 P/8-N  &\text{longer stencil}.
 \end{cases}                                                  \tag{13}
\]
This extension of the [earlier shear](prime_norm_half_lottery_doubling.md)
uses the exact high-precision rows. The two independent
researchers derived overlapping versions of the proof.

Divide out the common \(\tau^B\) from (10), and shear by
\(z^{-3y}\), calling the resulting unit \(W_y\). Work
modulo \(\tau^K,\ K=P-B\). Both choices use the same
unit up to a common monomial and truncation. For
\(Q_y=W_y W_y^*\) the invariances are as in (9).
We show for \(j\ge1\) that
\[
  \operatorname{ord}\Delta^j W_y\ge
        \min(K,4j,2N+2j).
\]
For \(j\ge N+2\) before truncation its expansion is
\(\tau^{2N+2j}(1+\gamma_y\tau+O(\tau^2))\), with
\(\gamma_y\) independent of \(j\).

In (11) shear \(G\) first. The vertical box operator
becomes \((z^3-1+z^3\Delta)^{N-1}\).
On branch zero put \(C-3Y=c_0+4B_0(Y)\).
The linear coefficient of \(B_0\) is \(v_{0r}\bmod2\)
modulo two, and its coefficients at \(i\ge2\)
have valuation at least \(3(i-1)-2\ge i-1\).
The degree argument of (11) thus gives the leading
term of \(\Delta^j z^{4B_0}\) at order \(4j\),
coefficient \(1_{\{v_{0r}\ {\rm odd}\}}\) for \(j>0\).
There are no intervening powers before \(4j+4\).
In the filter the coefficients of \((D-3)/4\) at
positive \(i\) have valuation at least \(3i-2\ge i\).
Its \(k\)-th binomial has binary degree at most
\(k-1\) for \(k\ge1\), by the same expansion with
even linear term. Thus the filter corrections cost
at least \(4Nk-4(k-1)\ge4N\) above the derivative
order. The main term costs \(2N\). Using an extra
difference in the box operator costs at least three
more powers.

On branch one \(C-3Y=c_0+2B_1(Y)\). Now \(D=c_1\bmod8\).
Only odd \(v_{1r}\) have \(c_1=5\bmod8\) and contribute
to the filter at order \(4N\). Removing this constant
part, \((D-1-4(v_{1r}\bmod2))/8\) has positive
coefficients of valuation at least \(i\) in degree
\(i\), including the extra bit at \(i=1\).
Thus the corrections cost at least \(8N\).
On the active subset \(B_1=Y+4B'\), with \(B'\)
integral and higher coefficients of valuation at
least \(3(i-2)\) at \(i\ge2\). The degree of its
\(k\)-th binomial is at most \(2k\), directly from
the same expansion. Hence
\[
       \Delta^j z^{2B_1}=\tau^{2j}z^{2Y}+O(\tau^{2j+4}).
\]
Here each correction of positive index \(k\) has
excess at least \(8k-2(2k)\). On the inactive subset
the bound \(2j\) on the order follows from the odd
linear coefficient and the high coefficient bounds.
Applying the box operator to the main term multiplies
it by \((z^3-1+z^3\tau^2)^{N-1}\), independent of \(j\).

In each branch the active subset has even size
\(m/2\), with \(\sum c_0=1\bmod2\). To verify this
on branch zero pair the odd low \(v\)'s with the
even low \(t\)'s as \(v,v-1\) in the separate
power sums. The mean of \(14v^2-14v+5\) over the
odd representatives is three modulo four. On branch
one both sets are odd and the mean of \(14v^2+8v+1\)
is three modulo four. Subtract from \(T=1\bmod4\)
and divide by two. Thus each active sum gains one
power. The resulting branch orders after removing
\(4N-1\) are \(4j\) and \(2N+2j\). Their tie at
\(j=N\) may cancel. For \(j\ge N+2\) the second
branch supplies both leading coefficients as claimed.

In a binary difference of a product use all pairs
of orders \(i,k\) with bitwise OR equal to \(j\).
This follows by expanding the product rule for each
dyadic difference in \(j\). For \(j\ge N+2\), terms
with both indices positive have order at least
\(2N+2j+2\). Indeed if both are at most \(N\) they
cost at least \(4j\). With one larger the excess is
at least twice the smaller positive index. With
both larger the excess is at least \(2N\), and
equality at excess two cannot occur on the diagonal.
Pairs at equality cancel on exchanging the indices.
In the two remaining linear terms divide by \(Q_y\).
If \(\Delta^j W_y/W_y=\tau^{2N+2j}(1+\gamma'_y\tau+\cdots)\),
the sum with its reflection has coefficient
\(N+j+\gamma'_y\bmod2\) two powers later and zero
below. Thus one parity of \(j\) gives distinct orders
\(2N+2j+2<K\). Counting these and \(Q_y\) itself
gives (13) by the symmetric product argument.

### Which windows are physical?

Let \(L=166096399,\ A=2^L\). At \(h=b\) take
\(s=L-h-4\), so \(mP=A/16\). The resulting
consecutive positions and their taps from small
positive origins fit inside \(|v|,|t|<A/8\) for
the actual packets. In particular \(T\ge401408 A^2/2^{17}\)
is above every degree there. For \(m=M\), the
natural disjoint-bin step, the period exponents are
55,365,398 and 380. The one-tap matrix has rank
\(P-3\) at **every** actual start and this precision.
For the unit stride the period exponent is 166,096,395,
but these are overlapping windows. The proof also
permits e.g. \(h=40,\ d=h,\ s=L-h-4\), far above
the earlier affine precision on the same interior.

At the single near-final spacing \(2^{2L-64}\) the
full rank statement would require a period much
longer than the available interior. At sufficient
precision the actual integer count at a prime has
only one site. Neither the intermediate table ranks
nor the rectangle rule provide its location. A
method needing only one scalar or permitting
nonlinear reconstruction can avoid these explicit
matrix requirements.

### Final reduction to one triangular sum

The first two equations give a tighter first-bit problem
for the next experiment. Use the affine slope
\(a_r=D+N\bmod2N\) and intercept \(b_r=Z(0)\bmod2N\)
on the \(r\)-th prefix of (7). Take residues in
\([0,2N)\). Replacing the quadratic lift by this affine
one changes \(X\) by \(c y^2-y\bmod4\), apart from
even multiples of \(y\) and even constants. All
these changes are even and their sum is zero modulo
four since \(8\mid N\). Thus both \(J\) and \(S_1\)
modulo four can use the affine lift. Its first sum
is \((a_r-1)(N-1)/2+b_r\) by permutation of the low
residues. The \(b_r\) cancels in (4). The residual
term \((J_N(a_r,0)+(a_r-1)(N-1)/2)/2\bmod2\) depends
only on the slope modulo eight and the width. Both
slope classes occur \(m/2\) times, even. Therefore
\[
 \boxed{ A_2=\sum_{r<m}\sum_{j=1}^{b_r}
            \left\lfloor \frac{s_r j}{N}\right\rfloor\bmod2,
       \qquad s_r=-a_r^{-1}\bmod 2N.}                         \tag{14}
\]
The slopes \(s_r\) run over the entire class one modulo
four. The offsets sum to an odd number by the same
low-mean calculation as in (11). Check this independently
on every calibration panel and the ten prescribed
targets. In addition compare the sign product description
below against literal integer residues for \(h\le11\).

For \(\theta=\pi/(2N)\) the sign of the real algebraic number
\[
      \mathcal P=\prod_{r<m}\prod_{j=1}^{b_r}
                         2\sin((2s_r j+1)\theta)
\]
is exactly \((-1)^{A_2}\). The half-unit offset avoids
a zero at the boundary. This identity uses only integer
residues in the replay. For \(\zeta=\exp(i\theta)\)
the automorphisms \(\zeta\mapsto\zeta^{5^k}\) fix \(i\).
Because \(5^{N/2}=1+2N\bmod4N\), increasing \(k\) by
\(N/2\) negates every factor. There are an odd number
of factors. Thus the signs as a binary word of length
\(N\) have cyclic rank \(N/2+1\), even if taken relative
to the first sign. This rules out descent of the whole
product through the first quadratic subfield step.
Removing one known sine factor can cancel that obstruction.
The first sign itself is the desired bit.

## Verification and discovery cost

Use the [local replay](prime_norm_half_lottery_toggles.py)
with the previous offline dependencies.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_half_lottery_toggles.py
~~~

* The 2,040 target panels supplied 1,398,080 address
  checks, 1,016 intersection recurrences and 24
  decimated ranks. At the six odd depths 5 through 15
  the minimum corrections in (3) were 3, 18, 92, 438,
  1,807 and 7,639. Even allowing any period-\(M/2\)
  mask required
  1, 5, 29, 119, 520 and 1,992 pair corrections on
  the retained addresses. The independent replay
  checked 16,376 individual mask folds and 2,130
  intersection recurrences.
* The one-floor formula passed all 10,912 affine
  cases. Independent centered and noncentered tests
  included 43,688 affine triples, 1,080 quadratic
  panels, 23,568 leaves and 2,247,168 direct inputs.
  Separate checks of the two-branch reduction used
  357 odd targets, 6,240 prefixes, 440,832 addresses
  and 1,428 aggregate calibration bits.
* The direct split at 186 targets took 3,680 roots
  and 80,960 moment floor sums. The rotation used
  186 initial roots and 62,560 moment floor sums.
  The six moments from 655,872 direct branch lifts
  agreed, as did 5,952 histogram bits and sixteen
  comparisons with the earlier grouped method.
  The latter needed 3,840
  groups. The extra triangular test (14) passed on
  these 186 panels and ten prescribed cases. Its
  separate sign checks used 5,176 conjugate bits
  including the repeated prescribed panels.
* The affine norm replay checked 1,092 rows on 108
  panels including the last coefficient. An independent
  replay included 3,276 changes of phase or orientation.
  For the two-dimensional test all 149,840 difference
  orders, 1,248 ranks, 560 direct window parities and
  4,648 rectangle answers passed, with 144 rectangles
  exactly on the nonzero boundary. Of 312 panels,
  68 had \(s>h+1\). A further 632 sheared coefficients
  passed on 28 panels. Independent implementations
  checked 1,800,000 orders including unit stride and
  586,752 more at positive stride exponent. An
  independent shear replay for \(d\ge2\) checked
  196 panels, 16,640 norm invariances and 392 rank
  bounds. An exploratory odd-order formula for the
  shear at \(d=0\) failed at \(h=s=3,T=1,y=0,j=9\).
  Equation (13) is stated for \(d\ge2\).

The prescribed calibration words at \(u=0,1,2,3\)
from (5) were as follows. The last four use the
single-branch calculation with two independent ways
to recover \(A_2\).

| \(h\) | Prefixes | \(J\bmod4\) | Word |
|---:|---:|---:|:---:|
| 5 | 4 | 1 | 0100 |
| 7 | 8 | 3 | 1001 |
| 9 | 16 | 1 | 0111 |
| 11 | 32 | 3 | 1001 |
| 13 | 64 | 1 | 0100 |
| 15 | 128 | 3 | 0101 |
| 17 | 256 | 3 | 0101 |
| 19 | 512 | 1 | 0001 |
| 21 | 1,024 | 3 | 1001 |
| 23 | 2,048 | 1 | 0111 |

Six timed runs including diagnostics used **12.68 M4
CPU seconds**, 14.28 summed wall seconds and 79,429,632
bytes peak RSS. The final replay used 2.03 CPU and 2.14
wall seconds. Independent in-memory checks were untimed.
No GPU or cloud work. These small depths test identities
and costs. They supply no statistical evidence about
prime enrichment.

Keep two independent [packets](prime_norm_half_lottery_runs.md)
of 1,024 by 32,767 distinct positions each. They may
overlap. Use zero prior exclusions, the two and three
conditions and the [charged small-prime screen](prime_norm_half_lottery_sharing.md)
through \(2^{22}+1\) with prime generation, reductions,
2,048 starts per prime and all strikes. Under Dirichlet
GRH the supply per slope and position exceeds
\(2^{221461753}\) or \(2^{166096735}\) proof-eligible
prime starts. The .52667404 and .52470821 floors require
exact acquisition within the [earlier budget](prime_norm_half_lottery_strands.md).
Charge 110,730,897 or 83,048,388 input bytes at 16–80
seconds per 41,524,201 bytes rounded up, 10,800 seconds
setup, four .001-second actions per position, 4,194,176
bytes of reusable bitmap storage, selection, output,
75 reserve days, one deterministic proof and independent
signed replay. Each proof path uses 553,654,609 or
498,289,591 squares and 996,578,221 or 830,483,167 linear
steps at .0066899224 and 0–.001 T4 seconds respectively.
This leaves 15,375,589–17,368,916 or 16,448,608–18,109,703
seconds for the screen, all visits, rotations, divisions,
precision, final scalar parities, memory, retries and
handoff. The calibration alone exceeds that budget
in either plan.

The [direct projection](prime_near_precision.md) stays at
**139,017–159,354 years for a 50% chance** on one M4
thread and one T4, including proof and independent
replay, assuming independent prime flags on the final
list. The endpoints reflect pilot operation prices.
No qualifying discovery. The December 20, 2026
[EFF listing](https://www.eff.org/awards/coop) and
[official rules](https://www.eff.org/awards/coop/rules)
checks in the [earlier note](prime_norm_half_lottery_balls.md)
apply. The $150,000 tier requires at least 100 million
digits and earliest verifiable UTC proof of a distinct
integer, a reproducible deterministic proof, open methods
and code, hardware and timing details, unrestricted
redistribution, independent checking and a published
citation after EFF-approved refereed review.

## Next decisive experiment

Normalize \(\mathcal P\) by a known positive sine factor.
Fold the odd angles using reflection and pair equal
factors modulo squares. Then try the duplication relation
\((2\sin u)(2\cos u)=2\sin(2u)\) before forming the
next sign. At the first descent measure which unpaired
classes remain on the prescribed targets. Seek a direct
way to obtain their signs or a recurrence for the folded
multiplicities from the rotated low points, including
the sign of every reflection. A procedure that starts
by enumerating the \(m\) endpoints still needs a
compression of the outer sum. Compare against (14),
use shifted low targets as controls, and require either
a proven reduction in the number of surviving classes
or a witness that the proposed descent loses the bit.
