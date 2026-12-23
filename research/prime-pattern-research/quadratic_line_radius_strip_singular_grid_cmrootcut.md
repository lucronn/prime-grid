# Removing the predictable group shift of a spectral pair

## Protocol · 2026-12-19

The [spectral shift](quadratic_line_radius_strip_singular_grid_cmslope.md)
has leading term \(\omega z^L\) after a dyadic index
increment \(L\ge2\). Put \(Y=1+z=[5]\), and remove
the corresponding **group translation** by considering
\(Y^{-i}\gamma_i\). A previous independent nine-digit
audit of the first thirteen roots suggests the residual
changes only at degree at least \(2L\), with equality
at \(L=2\). Test this stronger shift at \(L=2,4,8,16\)
to 40 digits on indices 0 through 19. Also test
raw Mahler differences of the roots for valuation
at least the order of differencing. Reject a proposed
identity on its first discrepancy. If the shift survives,
seek a proof from the normalized eigenvector equations
and check a new range independently where inexpensive.

For the requested coefficient, fold any proved group
translation into the index progression. Test low-digit
Cartier sections of the resulting formula against
the actual cyclic trace, both on the prescribed low-zero
address classes and general unit coordinates, including
a control omitting the group translation. Price the
terms or required precision at the TF39 width. A savings
claim must include computing the root or its sections,
not only summing the translates. No large powers,
sieve, label data, fitted predictor or accelerator.

### Refinement after the first jet test

At 40 digits on the first twenty roots, the group-shift
residual had orders 4, 12, 24 and at least 40 for the
four spacings. The \(r\)-th differences had order
\(2\lceil r/2\rceil\) through 19. Test these observations
on 24 roots at 50 digits, including whether spacing
16 gives order 48. Prove only the shift through
\(2L-1\) unless more follows from the equations.
At depths one through four test every group coefficient
at odd lengths through 15, then 17 and 19, against
a direct closed walk of the original cone graph.
Test the nonzero-mask count independently for all
high parts at small periods two modulo seven. The
target cost will count the masks retained by this
specific section formula.

## The translated shift

Write \(Y=1+z\). The normalized roots of the earlier
transfer satisfy the stronger congruence
\[
       \boxed{\gamma_{i+L}=Y^L\gamma_i\bmod z^{2L}}
          \qquad (i\ge0,\ L=2,4,8,\ldots).                  \tag{1}
\]
Thus \(G_i=Y^{-i}\gamma_i\) has period dividing \(L\)
through twice the previous precision. The shift translates
the group coordinate by one step per index.

Use \(T(X)=X(X+1)\), \(Z=z^2\), \(H_0,H_1,E,O,B_m\)
and the normalized homogeneous equations from the
[spectral-pair proof](quadratic_line_radius_strip_singular_grid_cmslope.md).
Let \(P=P(X)\) be the full left eigenvector polynomial
series at \(i\), including its central equation. Put
\(u=\gamma_i,\ s=2i+1,\ d_m=2\lceil m/2\rceil\).
For every \(m\ge0\) in Laurent notation,
\[
 B_m(P)=u z^{s-d_m}p_m,\quad P_0=T^i,\quad
 p_{2i}=1,\quad v_z p_m\ge\max(0,m-2i).
\]
At a new index \(I\) compare low and central columns by
subtracting their right-hand sides and high columns by
first multiplying both sides by \(z^{d_m-2I-1}/u'\),
where \(u'\) is the trial normalized unit. All negative
input subscripts have coefficient zero.

### One further order of the branch identity

For every power of two \(r\ge1\), there is a binary
constant \(c_r\) such that, modulo \(z^{2r+1}\),
\[
\begin{aligned}
 H_0(T^rP)&=T(t)^r H_0(P),\\
 H_1(T^rP)&=T(t)^r H_1(P)
       +z^{2r}(t^r+c_r)P_0(1+t).
\end{aligned}                                                   \tag{2}
\]
For the affine branch \(\rho=c/2=1\bmod4\). Its substitution
\(((1+Zt)^\rho-1)/Z\) equals \(t+O(Z^3)\).
For the other branch, use the Hasse formula with
\(\theta=1+t+Zt\). Passing \(T^r\) through the substitution
produces the extra \(Z^r t^r\) at this order. The first
positive Hasse derivative of \(T^r\) is at order \(r\)
and is one. Its contribution at this precision comes
only from derivative \(r\), with multiplier
\(c_r=[Z^{2r}]U_r\) in the notation of that proof.

To check that \(c_r\) is independent of \(t\), the
\(k\)-th forward difference, \(k\ge1\), of the
rational exponent \(g_1(x)-x\) has valuation at least
\(k+1\). For \(k=1\) it is \(-4/5\). For \(k\ge2\)
use \(2(k-1)+v_2(k!)\ge k+1\).
A positive-degree Mahler term from this exponent therefore
costs at least four times its degree in \(Z\), by the
same binomial expansion as before. The logarithmic
exponent costs at least twice its degree. Any positive
\(t\)-power from the constant Mahler term also costs
positive \(Z\)-degree. Thus at \(Z^{2r}\) a term carrying
\(t\) cannot have Mahler degree \(r\). Its \(r\)-th
difference vanishes. This proves (2).

### Matching the homogeneous equations

Put \(I=i+L,\ R=L/2,\ u'=Y^L u\), and define
\[
 F(X)=T(X)^L+z^L T(X)^R,\qquad
 \widehat F(X)=F(X)+z^{2L}Y^{-L}(X^L+X^{4L}).
\]
First suppose both old output series were simply
multiplied by \(F(t)\). The matching input at \(I,u'\)
would be \(KP\), with
\[
 K(X)=Y^{-L}z^{-2L}F(z^2 X^2)
     =X^{2L}+Y^{-L}X^L+z^{2L}Y^{-L}X^{4L}.
\]
Indeed an output shift by \(t^a\) contributes the
old column \(m-2a\) and \(d_m-d_{m-2a}=2a\).
Since \(Y^L=1+z^L\), the actual trial input
\(\widehat F P\) differs from \(KP\) only by
\(z^L X^R P\). On a low or central column its input
cost is at least
\[
       L+2I-m+\max(0,m-R-2i)\ \ge\ 2L+R .
\]
At a high column the cost is at least \(2L+R+1\).
Both exceed the precision of interest.

By (2), the actual branch outputs first differ from
\(F(t)H_e(P)\) at order \(2L\) or later. The added
\(X^L+X^{4L}\) is invariant under \(X\mapsto X+1\)
and \(P_0=T^i\), so this addition cancels in the even
output \(E\) at order \(2L\). The remaining even
discrepancy there is precisely
\[
         V(T)=(T^R+c_L+c_R)\,T^i,
\]
since \(t^L+t^R=T(t)^R\). All high discrepancies vanish
through that order because the high residual multiplies
the output by at least one power of \(z\).

Add \(z^{2L}Q(X)\) to the trial input with
\(Q=XV(T)+W(T)\), \(\deg W<I\). This has degree below
\(2I\), since \(i+R<I\). Its leading even output is
\(Q(X)+Q(1+X)=V(T)\), which cancels the entire even
error, including the central coefficient. The remaining
low odd conditions prescribe \(W(T(t))\bmod t^I\);
they have a unique solution since \(T(t)=t+O(t^2)\).
The input side of this correction has an extra factor
of \(z\) in all low and central equations. The new
central input is a unit with constant one, so divide
by that unit to restore the normalization.

All equations now hold through order \(2L\).
The noncentral system has unit determinant at each
precision, so the remaining scalar residual divided
by \(z\) vanishes modulo \(z^{2L}\). Its derivative
at \(u'(0)=\omega\) is nonzero. This proves (1).

## A two-mask extraction at any group coordinate

Let \(D=2^{h+1}\). Work modulo \(z^D=Y^D+1\).
The target is a coordinate \(r\) in powers of \(Y=[5]\).
For small \(n\) invert the correction \(f_n\) from the
[cyclic formula](quadratic_line_radius_strip_singular_grid_cmcycle.md)
before choosing the coordinate. At the planned height
\(r=\log_5(w^2)\bmod D\). For a positive odd word length
\(n\) write \(V_i=G_i^n+\overline{G_i}^n\). The trace is
\[
       \sum_{i\ge0}z^{(2i+1)n}Y^{ni} V_i .
\]
Separate the additive degrees of \(V_i\) into the prefix
\([0,2)\) and bands \([M,2M)\) for powers of two
\(2\le M<D\). Use start \(S=M\) in each band and
\(S=0,M=2\) for the prefix. By (1), the band coefficients
\(v_{ia}=[z^{S+a}]V_i\) for \(0\le a<M\) repeat in
\(i\) with period \(M\). Hence for each \(0\le i<M\)
the entire progression \(i+M\mathbb N\) contributes
\[
 \frac{Y^{ni}z^{(2i+1)n+S}\sum_{a<M}v_{ia}z^a}
      {1+T^n(1+T)^{2n}},\qquad T=Y^M .
\]
The geometric series terminates in the nilpotent
variable \(1+T\). Put \(B=D/M\), and take Euclidean
divisions, also when the first dividend is negative,
\[
 r-ni=MR+r_i,\qquad (2i+1)n+S=MA+b,\qquad 0\le r_i,b<M.
\]
For each \(\epsilon=0,1\) take the XOR of just the
\(v_{ia}\) for which
\[
       b+a=M\epsilon+v,\quad 0\le v<M,\quad v\ \&\ r_i=r_i.
\]
Multiply that bit by
\[
 R_n(A+\epsilon,R,B)=[T^{R\bmod B}]
      \frac{(1+T)^{A+\epsilon}}{1+T^n(1+T)^{2n}}
                                      \pmod {T^B+1}.           \tag{3}
\]
XOR the two products. This follows from
\(z^{b+a}=(1+T)^\epsilon(1+Y)^v\) and Lucas's rule.
Thus two masks per residue class of indices replace
a separate group projection for every spectral pair.

To compute (3), let \(Q=1+T^n(1+T)^{2n}\). Start
with numerator \(P=1\) beside the displayed power
\((1+T)^e\). For each low digit \(j=R\bmod2\), update
\[
 P\gets\mathcal C_j\big(P(1+T)^{e\bmod2}Q\big),\qquad
 (e,R,B)\gets(\lfloor e/2\rfloor,\lfloor R/2\rfloor,B/2)
\]
using \(R\bmod B\) at entry. The operator \(\mathcal C_j\)
retains degrees \(2a+j\) and replaces them by \(a\).
Indeed \(Q(T)^2=Q(T^2)\); cyclic reduction commutes
with this section at even period. At \(B=1\) return
\(P(1)\) if \(e=0\), otherwise zero. The numerator degree
never exceeds \(3n+1\) after a section. This part of
the calculation needs no series of length \(D\).

## A band with many nonzero masks for the actual target

At lag 22 take \(k=166096422,\ n=332192845,\ h=k-25\).
At the [TF39 width](quadratic_line_radius_strip_singular_grid_cmdeep.md)
we have \(d=164915750,\ w=1\bmod2^{d-1}\).
Consequently \(2^{d-2}\mid r\) by the order of five.
Choose
\[
             M=2^{d-3},\qquad B=D/M=2^{1180651}=2\bmod7 .
\]
Write \(r=MH\). For \(ni=tM+x\), \(0<x<M\),
we have \(r_i=M-x,\ R=H-t-1\) and
\(A=1+2t+\lfloor(2x+n)/M\rfloor\).
For \(s=0,1,2\) sum the relevant outer weights over
\(t\) before looking at individual masks. In the
ring \(T^B=1\), putting \(X=T(1+T)^2\) gives
\[
 \begin{aligned}
 \sum_{t=0}^{n-1} R_n(1+2t+s,H-t-1,B)
 &= [T^{H-1}]\frac{(1+T)^{1+s}}{1+X^n}
                                  \sum_{t=0}^{n-1}X^t\\
 &= [T^{H-1}]\frac{(1+T)^{1+s}}{1+T+T^3}.
 \end{aligned}
\]
The coefficients of \((1+T)/(1+T+T^3)\) in this
ring are the first \(B\) bits of the repeating word
\(1101001\), low index first. Multiplication by the
denominator verifies the recurrence at interior
positions and the three wrap positions since
\(B=2\bmod7\). No cyclic triple is zero. Thus at
least one of the sums for \(s=0,1,2\) is one, because
these three tests are an invertible triangular change
of the three consecutive coefficients. Some \(t,s\)
has outer weight one.

For this \(t\) take \(M/8\le x<M/4\) if \(s=0\), or
\(3M/4\le x<7M/8\) otherwise. Require \(x+tM\) divisible
by \(n\). Each choice yields a distinct \(0<i<M\)
and there are at least \(\lfloor M/(8n)\rfloor\)
choices. Since \(8n<M\), the extra floor in \(A\)
is zero for the first interval and one for the other.
For \(s=0,1\) use \(v=M-1\) in the mask, giving
\(\epsilon=0\) by \(a=v-b\). For \(s=2\) use
\(v=M-x=r_i<b\), giving \(\epsilon=1\) by
\(a=M+v-b\). The masks for the two carries are
disjoint. Each selected index therefore has a
nonzero mask with a nonzero outer weight.

At least **\(2^{164915715}\)** distinct index rows
survive in this one band for every target of the
specified kind, even with the rational weights known.
This counts nonzero linear masks on the translated
root bands. It does not assert that their actual bits
are all one or independent. A procedure visiting these
rows one by one exceeds the previous \(2^{61}\)-bit
allowance at 8.77995 T4-days per answer. The rational
weight alone can use up to 996,578,537 numerator bits
after each of 1,180,651 sections. Constructing the
requested spectral bands themselves remains unpriced
at target precision. Joint identities between masks
and the structured roots could bypass this enumeration.

## Checks and cost

The [replay](quadratic_line_radius_strip_singular_grid_cmrootcut.py)
gave translated orders \(4,12,24,48\) at spacings
\(2,4,8,16\) on all 66 comparisons of the first 24
roots at 50 digits. The bound (1) suffices for the
contraction. The stronger order \(3L\) from spacing
four on is experimental. Every available \(r\)-th
forward difference of the unmodified roots had order
\(2\lceil r/2\rceil\) through 23. The [next-digit
argument](quadratic_line_radius_strip_singular_grid_cmjetshift.md)
subsequently proved this second observation.

The contraction matched all 600 coordinates of the
original cone transfer, including 120 fresh-length
coordinates, 160 low-zero coordinates, and 178 odd
answers. Omitting the group translation caused 86
errors. All 1,728 small outer-weight sums matched the
order-seven formula, including the nonempty-mask
witnesses for each nonzero weight. The coefficient
test uses the original spectral solver for the roots
and independently computed closed walks for the answers.
Independent review checked (1), the boundary at
\(L=2\), the cyclic wrap positions and the active
mask count without further timed runs.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmrootcut.py
~~~

The 40-digit pilot and 50-digit replay used .24 and
.64 M4 CPU seconds, **.88 M4 CPU seconds** total,
.94 summed wall, peak RSS 20,807,680 bytes. No
prime tests, fit, production powers or accelerator.
The next test is whether the forward differences
can be combined *across* indices before the low-zero
section.
