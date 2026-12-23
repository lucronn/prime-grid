# Moving the requested coordinate inside the spectral sum

## Protocol · 2026-12-19

Test a change in the order of the contraction for the
[translated roots](quadratic_line_radius_strip_singular_grid_cmrootcut.md).
First shift the requested coordinate to the top additive
degree. Then try to combine all indices of a band into
three binary polynomials of degree below \(n\), combine
all bands by squaring, and take one final trace. Require
an explicit treatment of the polynomial part at infinity,
including the last band and the prefix. Try to eliminate
individual evaluations of the cubic outer weights. Charge
the construction of the new input to the contraction.

Compare the full cubic element from a single large
section with the sum of smaller sections. Check the
scalar against direct closed walks on every coordinate
at heights 1 through 4. Use odd lengths 1, 3, 5, 7 for
development and 9, 11, 13, 19 for confirmation. Check
signed-square slots against integer paths at small
lengths. Omit the shift, the prefix and the squaring
between bands separately as negative controls. Reject
an identity on any disagreement. Also check an independent
Newton expansion or a local inverse at the poles.
Measure working space and optimistic traffic on the
[alternate population](quadratic_line_radius_strip_singular_grid_cmlength.md).
No production powers, GPU, cloud, fitted predictor or
new primality labels.

## One requested coefficient and one trace

Let \(D=2^e,\ e\ge2,\ 0\le r<D,\ n\) positive and odd.
Use \(Y=1+z,\ X=Y^3+Y=z^2 Y,\ Q(Y)=1+X^n\)
and the translated pair traces
\(V_i=\operatorname{Tr}_{4/2}((\gamma_i/Y^i)^n)\).
The original cone walk gives \(z^n\sum_{i\ge0}X^{ni}V_i\).
Use the ordinary polynomial representatives
\[
 H_i=(z^nY^{D-1-r}V_i)\bmod z^D,\qquad
 \text{answer}=[z^{D-1}]\sum_{i\ge0}X^{ni}H_i.                \tag{1}
\]
Indeed \(Y^D=1\bmod z^D\). Cyclically move slot \(r\)
to \(D-1\), then translate to \(z\), which preserves
the leading coefficient at that degree. For an integer
label at small height, first invert the
[unit correction](quadratic_line_radius_strip_singular_grid_cmcycle.md).

Split the **shifted** polynomials into the prefix
\([0,2)\) of period two and bands \([M,2M)\) of period
\(M=2^m,\ 1\le m<e\) in \(i\). The period follows from
the translated-root theorem since multiplication is by
a common polynomial with nonnegative degrees. Denote
one such part by \(H_{i,M}\), retaining its actual
degrees. Write
\[
 F_M(z)=\sum_{i<M}X^{ni}H_{i,M}(z),\qquad
 N_M(t)=\sum_{j\ge0}[z^{Mj+M-1}]F_M(z)\,t^j .
\]
The same definitions allow all digits below \(2M\)
together, or the entire polynomial with \(M=D\).
The part contributes
\[
 [z^{D-1}]\frac{F_M(z)}{Q(Y)^M}
   =[t^{D/M-1}]\frac{N_M(t)}{Q(1+t)}.                         \tag{2}
\]
The first equality to the desired contribution uses
the index progression. The second uses \(Q(Y)^M=Q(1+z^M)\).

Let \(T\) be the class of \(Y\) in the
[cubic algebra](quadratic_line_radius_strip_singular_grid_cmcubic.md)
\[
 {\cal A}=\mathbb F_2[U,T]/(U^n+1,T^3+T+U).
\]
Write \(\operatorname{Tr}_Q\) for the sum over the roots
of \(Q\). They are simple since \(Q'(T)=1/T\) there.
Define \(J_M=T N_M(1+T)\). Then (2) is
\[
 \boxed{\displaystyle
 \operatorname{Tr}_Q\!\left((1+T)^{-D}J_M^{\,M}\right).}        \tag{3}
\]
In fact \(\deg F_M\le3n(M-1)+D-1\), so
\(\deg N_M\le 3n+D/M-1-\lceil3n/M\rceil\).
The polynomial quotient in (2) has degree strictly
below \(D/M-1\), including \(M=D\). The simple fraction
at \(t=1+\alpha\) has numerator
\(\alpha N_M(1+\alpha)\) for \(Q(\alpha)=0\).
Its coefficient at degree \(D/M-1\) divides this by
\((1+\alpha)^{D/M}\). Sum, then raise to power \(M\)
inside the binary trace. This accounts for the entire
polynomial part even at the cyclic boundary.

The inner element \(J=\sum_M J_M^M\), with the prefix
included once, is identical to the single-section
element \(J_D^D\) before taking a trace. At each pole
\(\alpha\),
\[
 J_M^M=\alpha^M[s^{M-1}]F_M(1+\alpha+s).
\]
Indeed on separating the powers modulo \(M\) only
the residue \(M-1\) can contribute. To enlarge a period
from \(M\) to \(D\), multiply \(F_M\) by \(Q^{D-M}\)
by the finite geometric sum. Locally this multiplier
equals \((s/\alpha)^{D-M}\bmod s^D\). That proves
the equality, including sums of parts at different
periods.

## Diagonal at a simple pole

This gives a second formulation of the missing joint
calculation. Put \(Z=Q(Y)\) and \(v=Z/(1+Z)\).
Write \(y(v)\) for the unique branch with \(y(0)=\alpha\)
and \(X(y)^n=(1+v)^{-1}\). For the full shifted input,
\[
 J(\alpha)=\sum_{k<D}[v^k]\,
              y(v)(\Delta^k H_0)(1+y(v)),                      \tag{4}
\]
where \(\Delta\) is the forward difference in \(i\).
For a periodic part use \(k<M\). Its higher differences
vanish since \(\Delta^M\) is the shift by \(M\) plus
the identity. To prove (4), take the residue of
\(F_M(1+Y)\,dY/Q(Y)^M\) at \(\alpha\). In \(s=Y+\alpha\)
this equals \(J_M^M\) because \(Q^{-M}\) starts with
\(\alpha^M s^{-M}\) and has no further negative terms.
Use \(dY=Y\,dZ/(1+Z)\) and
\[
 \sum_{i<M}(1+Z)^i h_i
    =\sum_{k<M}(1+Z)^k Z^{M-1-k}\Delta^k h_0.
\]
This last identity follows by expanding \(h_i\) in
binomial coefficients and taking the coefficient of
\(a^k\) in \(\sum_{i<M}(1+Z+a)^i=(Z+a)^{M-1}\).
In the residue for term \(k\), the factor
\((1+Z)^{k-1} Z^{-k-1}dZ\) becomes \(v^{-k-1}dv\).
Only the inner series in (4) remains. This derivation
requires no analytic convergence.

## Only two rows survive

The cubic trace is the constant \(U\)-bit of the
constant \(T\)-coordinate. Work modulo the subspace
\({\cal R}=\mathbb F_2[U]/(U^n+1)\) in \({\cal A}\),
retaining only the coefficients \((b,c)\) of \(T,T^2\).
Indeed \(W=(1+T)^{-D}\) has zero constant \(T\)-coordinate
since \((1+T)^{-1}=(T+T^2)/U\) and squaring preserves
this property. The discarded coordinate never affects the
other two under addition or squaring. For \(W=pT+qT^2\)
the final bit is
\[
                  [U^0]\,U(pc+qb).                            \tag{5}
\]
This needs two cyclic reversed dot products.

Here is a formula for the two rows of a band. Write
\(H_{i,M}=z^S h_i,\ \deg h_i<M\) where \(S=M\) for
a band and \(S=0\) for the prefix. For \(ni=tM+x\),
\(0\le x<M\), set
\[
 P_j(U)=\sum_{i<M} U^t [z^{(j+1)M-1}]
                   z^{2x}(1+z)^x h_i(z),\qquad j=0,1,2 .
\]
There are no higher sections by degree. Substituting
into \(J_M\) gives \(T(1+T)^{S/M}\sum_j(1+T)^jP_j\).
The retained pair is therefore
\[
 \begin{array}{c|cc}
 &b&c\\ \hline
 S=M &P_0+UP_2&P_0\\
 S=0 &P_0+P_1&P_1 .
 \end{array}                                                  \tag{6}
\]
For ordinary bands the middle section contributes
only to the discarded coordinate. The other sections
can be active only for \(2x<M\) and \(3x\ge2M\),
respectively. Thus every individual row in
\(M/2\le x<2M/3\) disappears identically. Since \(n\)
is odd, \(x\) runs through all residues. This saves
about one sixth of the possible rows of the *shifted*
band in an explicit implementation.

From the largest \(m=e-1\) down to one, update a running
pair initially zero by
\[
   (b,c)\ \longleftarrow\ (Uc^2,b^2+c^2)+(b_M,c_M).
\]
Add the prefix alongside \(m=1\), then square once
more. This is Horner evaluation of the sum in (3)
with squaring in place of multiplication by the base.
One can relabel \(U\)-positions by inverse powers of
two after each step to replace the permutation by
rotations, provided the incoming rows use the same
labels. The last dot product must undo that relabeling.

### Reuse for low-zero addresses

Let \(L=2^\ell\mid r,\ 2\le\ell\le e\). All shifted
parts below \(L\) use \(H_i=z^n V_i/Y\bmod z^L\),
independent of the higher bits of \(r\) and of \(e\).
If \(e-\ell\) is a multiple of the field period, then
\((1+T)^{-D}=(1+T)^{-L}\). Therefore **the entire
contribution from degrees below \(L\)** is exactly the
original closed-walk coordinate zero at width \(L\).
It is zero for \(n\ge L\). More generally, the inner
pair below \(L\) is shared even when the outer weights
differ. It can be accumulated separately by starting
the Horner pass at \(\ell-1\).

An independent proof sums the first \(L\) truncated
rows with denominator \(Q^L\). The numerator degree
is at most \(3n(L-1)+L-1\), so the polynomial part
ends before degree \(L-1\). The denominator divides
\(1+z^{L(2^p-1)}\) for field period \(p\), since the
roots \(1+\alpha\) are nonzero and simple before
raising to \(L\). The proper fraction repeats from
degree zero with that period. It divides \(D-L\) if
\(p\mid e-\ell\). Hence the \(D-1\) and \(L-1\)
coefficients agree.

At the alternate length and lag 22, \(e=166490622\)
and every requested exponent is divisible by
\(2^{165309972}\). The largest aligned \(\ell\) is
\(165309750\), with \(e-\ell=1180872=2343\cdot504\).
Lag 21 and lag 20 allow \(\ell\) larger by one and
two respectively. This is a statement about a part
of (1). Contributions above the cutoff can change
the final bit.

## Cost of the contraction

At \(n=332981293\) a packed row needs 41,622,662
bytes. Six rows for current, incoming and next pairs
need **249,735,972 bytes** before overhead. A retained
common pair needs another 83,245,324 bytes if resident
during the high pass. There is no 336-row cycle cache
in this algorithm. Streaming those six rows per band
at the nominal T4 peak of 320 GB/s gives 1.50386 days
for one lag-22 question. For a common cutoff at
\(k=165309972\), the \(k-1\) low passes would cost
1.49320 days once. At \(e\le K+2\) the remaining
\(e-k\) passes for 26 queries together would cost at
most .27729 days in the same ideal model, about
**.06810 days per query** amortized including the shared
pass. Each high subtotal must be squared \(k\) more
times if stopped immediately after adding band \(k\).
The exponent of squaring reduces modulo 504. The low
subtotal needs its final square, the weight needs at
most 503 squarings from the inverse, and combining
the two subtotals and applying (5) takes a bounded
number of row operations. Even charging 1,020 extra
six-row passes per query adds less than one second
per query at peak. This assumes row production in
the required rotated order, perfect packing, fused
operations and bandwidth saturation.

These figures price the outer operations **once (6)
is supplied**. A direct construction using the displayed
masks would visit order \(M\) inputs in a large band.
Even for \(x<M/2\) the input linear form has a nonzero
digit at \(M-1-2x\) from the constant of \(Y^x\).
This alone gives \(M/2\) nonzero input masks on
arbitrary shifted rows. Forming those rows, the
address convolution, memory transactions beyond the
ideal model and kernel overhead have no production
timing. The retained masks and the separately studied
[absolute cutoffs](quadratic_line_radius_strip_singular_grid_cmartin.md)
use different truncations. Their projected costs cannot
be multiplied into an end-to-end gain.

## Replay and controls

The [replay](quadratic_line_radius_strip_singular_grid_cmcontract.py)
matched all 480 coordinates of direct cone walks,
240 on the fresh lengths. There were 148 ones.
The two-coordinate formulas matched 2,048 full band
elements after discarding the constant coordinate.
The full single section and the accumulated triple
agreed before the projection for all 480 slots.
A separate forward-difference series computation
matched every scalar. The unit correction matched
240 signed integer path counts. Omitting the prefix
changed 52 bits, all at length one. Deleting the
squaring between bands changed 188 and omitting the
address shift changed 128. Direct binary rational
sections matched 96 period-aligned samples. Moving
one step past alignment changed 45. Independent
paper review checked the pole normalization, both
boundary cases, (6), the separate low pass, the
congruent-width identity and the traffic assumptions.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmcontract.py
~~~

The replay and rerun using the full \(K+2\) child
width in the traffic bound used .22 and .20 M4 CPU
seconds, **.42 CPU seconds** total, .45 summed wall,
peak RSS 19,513,344 bytes. No production powers,
accelerator, cloud, training or prime-label data.
