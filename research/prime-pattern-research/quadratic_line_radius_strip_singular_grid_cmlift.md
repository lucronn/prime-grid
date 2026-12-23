# Combining all signed offsets before the final extraction

## Protocol · 2026-12-19

Apply the [addition formula](quadratic_line_radius_strip_singular_grid_cmratio.md)
after specializing \(Z=t^{2q}\). Try to sum *all*
positive and negative offsets with a single matching
small tower mask first. Predict that every such pair
becomes a sum of two binary Lambert series on signed
progressions and a boundary constant. Seek a closed
tower expression using the partial sums of the
Artin–Schreier generators. Multiply by the actual
common input \(U^s((X+Y)R_{s,1})\) and carry out
the last coefficient at \(K=s+r,\ q=2^s\).

Expect exactly \(W/2\) paired terms for \(W=M/q\).
Prove or refute their independence through the
required finite precision, including the cancellation
among the leading shifted terms. Test a prefix basis
for these terms on all addresses. Check whether
retaining only the leading part, the constant term,
or one signed side gives the right scalar output.
Count nonzero contributions to the one bit after
pairing. A large rank for the prefix alone does
not imply a price for the requested scalar.

Use \(s=1,2,3\), then \(4,5\), at \(r=2,3,4\).
Use all \(W=2,4,\ldots,2^r\) that are powers of two,
every starting residue, the full signed range and
the exact five-witness selection. Compare whole
products through degree \(q4^r\) against the
uncombined shifted-square progression. At the last
bit use independent integer divisor counts, then
separate the result on nonzero starts. Check the
identity giving the paired Lambert functions from
the ordinary tower on all the small levels.
No fitted labels, paid accelerator or target powers.

### Follow-up on the whole orbit

The prefix-basis checks passed. For all \(h,s\)
test the resulting product \(U^s((X+Y)R_{h,w})\)
as one function over the rational \(v\) coordinate.
Predict the additive equation needs \(M-\mu_s\)
Frobenius levels when \(\mu_s<M\), where
\(\mu_s=\lceil s/2\rceil+[s=2\bmod6]\).
Require the checked rank already on the first
1,024 terms for \(1\le h,s\le5\), allowing a zero
rank when the formula is nonpositive. Separately
check the one-bit circulant after \(2K\) steps
through \(K=7\), using the leading-offset formula
in the multiplicative transfer. Do not infer a
lower bound on random access from a row rank.

## The two signs give one pair of Lambert series

Use \(D=X+Y,\ Q=4^K,\ K=s+r,\ q=2^s,\ M=2^h\),
\(W=M/q=2^H\ge2,\ N=Q/q=q4^r\). The address
\(w=1+4qA\) has \(0\le A<W\). Write
\[
 S_A(t)=\sum_{z=A\bmod W} t^{z+2qz^2},\qquad
 S=\sum_A S_A,\qquad
 C_s=U^s(DR_{s,1})=S\, U^s(D/L).
\]
Here \(U\) is the even section in \(t\).
The identity follows from \(R_{s,1}=S^q/L\).
The product at the actual address satisfies
\[
         U^s(DR_{h,w})=C_s\, f_A,\qquad f_A=S_A/S .
\]
Its coefficient of \(t^N\) is the requested bit.
Equivalently the [pullback](quadratic_line_radius_strip_singular_grid_cmdual.md)
gives this bit by evaluating the \(v^{N-1}\)
coefficient after division by \(D\) and composition
with \(T(v)\).

Define the binary Lambert progression
\[
 \beta_h(b)=\sum_{\ell>0,\ \ell=\pm b\bmod4M}
                        \frac{t^\ell}{1+t^\ell},\qquad
       r_i=1+2q(2i+1),\quad B_i=\beta_h(r_i).
\]
As \(r_{i+W}=r_i+4M\), \(B_i\) has period \(W\).
Write \(a=\min(A,W-A)\), \(p=t^{4q}\) and take
\(E_j(p)=R_{H-1,\,\pm(2j+1)}(p)\) with the sign
one modulo four. Then
\[
 \boxed{f_A=\sum_{j=0}^{W/2-1} E_j(p)
             \left([j\ge a]+B_{A+j}+B_{A-1-j}\right).}       \tag{1}
\]

Indeed expand the denominators of the
[Laurent addition law](quadratic_line_radius_strip_singular_grid_cmratio.md)
as geometric series. For positive offsets \(d\),
at each \(i\ge0\) the summand is \(E_{i-A}(p)t^{d r_i}\).
For the negative offsets the corresponding term is
\(E_{i+A}(p)t^{d(2q(2i+1)-1)}\).
Put \(k=-1-i\) in this latter term, so its power
is \(-d r_k\) and its factor is \(E_{k-A}(p)\)
by reflection. Summing \(d\ge1\) and grouping
\(k\in\mathbb Z\) by its residue modulo \(W\)
gives one \(B_k\) for each residue. All series
converge coefficientwise. Pair the two occurrences
of \(E_j\) and add the central term to obtain (1).

### The Lambert series require only tower generators

Use the [Tate coordinates](quadratic_line_radius_strip_singular_grid_cmdyadic.md)
\(u_1=0,\ u_2=X,\ s_{i+1}^2+s_{i+1}=u_i+u_{i-1}\)
on the branch \(b\). Then
\[
 \beta_h(b)^2+\beta_h(b)
   =\sum_{\ell>0,\ \ell=\pm b\bmod4M}
                         \frac{t^\ell}{(1+t^\ell)^2}
   = u_{h+2}(b).
\]
The unique solution with zero constant term is
\[
             \beta_h(b)=\sum_{j=3}^{h+3}
                              (s_j(b)+s_j(b)(0)).
\]
The right side telescopes under squaring and adding.
One may choose either lift above \(b\bmod4M\) for
the last term since adding one also toggles its
constant term. In each pair in (1) the branches
agree modulo \(4q\), so every term through \(j=s+3\)
cancels after normalization. In particular when the
two lifts of \(s_{s+3}\) differ, that difference is
a constant. Thus just **\(H\) levels per side**
remain in the difference, with the values inherited
from the common low branch.

## Exact leading cancellations in the product

Write \(Y_j\) for the summand of (1) and put
\(\epsilon=1\) for \(A<W/2\), \(-1\) otherwise.
If \(j\ge a\), the bracket is a unit, so the
leading order in \(t\) is \(2qj(j+1)\). At
\(j<a\), the two different signed classes have
closest positive representative of magnitude
\(2q(2(a-j)-1)+\epsilon\) between them. This follows
by comparing \(1+2q(2A+2j+1)\) and
\(1+2q(2A-2j-1)\) with zero and \(4M\), taking
the negative side at \(A=W/2\). No tie is possible,
since the two classes are distinct even up to sign.
Together with the leading shift of \(E_j\) this gives
\[
      \operatorname{ord}_t Y_j =
                2q(j(j-1)+2a-1)+\epsilon\qquad(j<a).
\]
The orders at zero and one collide when \(a\ge2\).

Replace the first \(a\) columns by their successive
partial sums \(Z_j=\sum_{i=0}^jY_i\), leaving
\(Z_j=Y_j\) for \(j\ge a\). Then
\[
 \operatorname{ord}_t Z_j=
 \begin{cases}
   2q(j(j+1)+2a-1)+\epsilon & j<a-1,\\
   2qa^2+\epsilon a & j=a-1,\\
   2qj(j+1)& j\ge a .
 \end{cases}                                                   \tag{2}
\]
To see this, \(f_A\) starts at \(2qa^2+\epsilon a\)
by its defining numerator. For \(j<a-1\) the first
omitted term \(Y_{j+1}\) has strictly smaller order
than \(f_A\) and every later term. For \(j=a-1\)
the remaining terms have larger order than \(f_A\).
This proves (2), including the half-width address.
At \(a=0\) only the last case occurs.

The orders in (2) strictly increase. The common
factor \(C_s\) adds \(b_0+1\le14q-6\) to every one
by the [seven-square witness](quadratic_line_radius_strip_singular_grid_cmdual.md).
At both production lags even
\(14q+qW^2/2+W/2<N\). Thus the \(W/2\) products
\(C_sY_j\) are linearly independent over the binary
field **through the finite precision of the query**.
All signed Laurent offsets have been summed, yet an
explicit expansion of these products still has
\(2^{2090}\) terms at lag 21 or \(2^{2089}\) at
lag 22. This prices the expansion of the prefix.
The requested scalar could admit further cancellations.

## The orbit of the combined function

Write \(F=\sum_w[w]R_{h,w}\) with \([5]=1+z\).
Use the [multiplicative transfer](quadratic_line_radius_strip_singular_grid_cmdyadic.md)
\[
 \sum_w [w]U^s(DR_{h,w})=F\,\mathcal T^s(D),\qquad
                 \mathcal T(J)=U\!\left(\frac{F}{F(X^2,z)}J\right).
\]
The exact \(z\)-order of \(\mathcal T^s(D)\) before
the width cutoff is
\[
                    \mu_s=\lceil s/2\rceil+[s=2\bmod6].
\]
Indeed the excess is nonnegative and the excess-zero
indices cycle through \(1,3,4,2,1+4,2+3\) from step
zero. At even steps the lowest possible column \(s/2\)
can contain only index one, present except at two
modulo six. There index four occurs in the next
column. At odd steps index two or three is present
at \((s+1)/2\). No term of greater excess can cancel
the displayed terms at their own indices.

Multiplication by the unit \(F\) preserves that
order. On the address word, the generator \(\sigma\)
acts by multiplication by \([5]^{-1}\). Therefore
\(1+\sigma\) acts by \(z/(1+z)\) and has exact
nilpotence length \((M-\mu_s)_+\) on the word.
The entries form one orbit, so each has that same
length. Its binary span has dimension
\((M-\mu_s)_+\), since successive applications of
\(1+\sigma\) until zero give a triangular basis.
Over \(\mathbb F_2(v)\) the tower retains its full
Galois group by the [ramification argument](quadratic_line_radius_strip_singular_grid_cmratio.md).
The conjugate-span polynomial there gives the exact
minimum order of a homogeneous additive equation
in Frobenius powers, by the same root count.
These statements also apply after dividing by \(D\)
and composing with \(T(v)\).

At production \(s=166094307\) the loss is just
\(\mu_s=83047154\) dimensions out of \(M\).
At the **last bit** the unrestricted signed circulant
has rank \((M-K-\delta_K)_+\) using the proved
multiplicative order, since its row is the word
of those scalar bits. Here \(\delta_K=0\). This
last rank concerns shifting the full set of addresses.
It does not give the individual value on the low
prefix of the search.

## Checks and price

The [replay](quadratic_line_radius_strip_singular_grid_cmlift.py)
verified 127 Lambert progressions against the
telescoping tower through degree 1,024, 25 functional
ranks and 35 scalar ranks. The first three levels
gave 150 products with 121,558 checked coefficients.
The last two gave 100 products with 416,356 checked
coefficients. All 1,110 leading orders agreed, as
did the full prefixes and independent divisor counts.
Of 250 parents, 107 were odd. Of 205 with a nonzero
origin, 89 were odd. A total of 553 paired terms
contributed one to the final bit. Omitting the
reflected contribution gave 114 wrong answers,
keeping the central term gave 126, and keeping the
first block through \(a-1\) (first term for zero)
gave 102. These are complete small windows, with
overlapping addresses and no statistical extrapolation.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmlift.py
~~~

The initial replay used .14 M4 CPU and .16 wall seconds.
The rank extension including the full replay used .21
CPU and .22 wall. Total **.35 CPU seconds**, .38 summed
wall, peak RSS 20,086,784 bytes. No production powers,
cloud or accelerator. The 26-answer price remains
unmeasured. The next step is to keep only multiples
of \(4q\) in \(C_s([j\ge a]+B_{A+j}+B_{A-1-j})\)
before multiplication by \(E_j(t^{4q})\). This
leaves a coefficient at \(4^{r-1}\) using a common
section operator, with no claim yet about its cost.
