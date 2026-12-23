# An inert square lift at one cube anchor

## Result and scope · 2026-12-19

Fix one anchor and the [restricted grid](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcubegrid.md).
Change the stretch and the reciprocal in
[the one-coefficient identity, equation (3)](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearbridgephase.md).
The construction below operates on the original
ordinary Euler product. It uses only the 24 existing
draws and a fixed subset of the wheel primes.

* The reciprocal can delete a single Euler factor.
  The tags can instead move entirely into the
  reciprocal. In that form all 24 unweighted binomials
  delete disjoint doubling sequences of Euler factors.
* Through the requested degree one Euler copy loses
  at most 65,401 factors. The residual geometric
  polynomial has \(2^{24}+1\) positions. The needed
  coefficients of the altered product in those
  positions are precisely the original \(2^{24}\)
  marker bits in a new order, plus one forced zero.
* Removing a degree-48 binary polynomial instead
  reduces the final read to 48 binary coefficients.
  Their preparation by the resulting recurrence
  regroups the entire preceding list. The same
  48-coefficient interface works for the primitive
  bit with a separate content correction.

These identities are for a **single** requested
anchor. They do not require varying that anchor
or a supplied representation of any label.

## Fixed multiplier and a free integer lift

Use the [wheel bounds](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearband.md)
\[
    k=166096404,\quad X=2^{2k},\quad Y=2^{k+180},
    \quad 2^{k-457}\le m<2^{k-456},\quad w=m/24 .
\]
Write \(A=A_0+ma\), with \(0\le a<2^{k+300}\).
For the 24 distinct inert primes \(r_j\) put
\[
 P=\prod_j r_j,\quad h_j=(P/r_j)b_j,\quad
 l_j=(P/r_j)\rho_j,\quad P\Delta_j=Yh_j-l_j .
\]
Here \(2^{2448}<P<2^{2472}\),
\(0<h_j<P,\ 0<l_j<P/64\). For subsets \(S\) of
\(\{0,\ldots,23\}\) write \(I(S)=\sum_{j\in S}2^j\),
\(N_S=A+m\sum_{j\in S}\Delta_j\). All labels are
between \(3X/4\) and \(7X/8\), seven modulo 24,
and one modulo the odd primorial through 1,129.
The tags use \(\zeta\) of order
\[
                 q=2^{24}+1=97\cdot257\cdot673
\]
in the field of \(2^{48}\) elements. In particular
\(q\mid w\). Write \(O(N)\) for the ordinary
positive norm parity, with negative indices zero.

Let \(s\) be the product of the following 35 primes:

~~~text
263 269 281 293 311 317 347 353 359 383 389
401 419 431 443 449 461 467 479 491 503 509
521 557 563 569 587 593 599 617 641 647 653 659 677
~~~

These can be verified by trial division through 26.
All are five modulo six, in the wheel, and prime to
\(qP\). Since the first 22 are below 512,
\(2^{280}<s<2^{328}\). Put \(t=sP\), a squarefree
integer below \(2^{2800}\). Choose
\[
       c=2^\nu\ \ (0\le \nu\le24),\qquad
       \omega=wsY+c,\qquad \Omega=24\omega ,
       \qquad (t,\Omega)=1 .                                \tag{1}
\]
Each \(r_j\) excludes at
most one of the 25 powers, which are distinct modulo
\(r_j\). Every divisor of \(s\) is automatically
coprime to \(\Omega\). Take the first admissible power.
Thus the extra condition on the grid denominators
in the previous reciprocal is unnecessary here.
Testing (1) uses only small modular powers.
In particular
\[
              8X<msY<\Omega<2msY,\qquad (t\omega,q)=1 .
\]
The last coprimality uses \(q\mid w\) and \(c\)
a power of two.

For each \(j\) take a nonnegative integer \(d_j<3q\),
to be specified below, and define
\[
 \begin{split}
  H_j&=h_j+d_j,\qquad V_j=ws l_j+c h_j+\omega d_j,\\
  B&=t\omega,\qquad B_j=tV_j,\qquad
               \Omega H_j=tm\Delta_j+24V_j .                \tag{2}
 \end{split}
\]
Use subscripts \(S,*\) for subset and full sums.
The choices can be made independently since
\(H_*<25P<t\). The target degree is
\[
         J=t^2 A+t\Omega H_*,\qquad G=(J-7)/24 .
\]
It is integral since \(t^2=1\bmod24\). Also
\[
  J/t^2=A+\Omega H_*/t<A+50mY<X,\qquad
                     2^{2722}<G/B<2^{2749} .               \tag{3}
\]
For the lower bound use
\(G/B=tA/\Omega+H_*-7/(t\Omega)>
3PX/(8mY)\). The upper follows from
\(G/B<tX/\Omega<PX/(mY)\).

## Why an unstretched ordinary product suffices

Take \(E(v)=\prod_{n\ge1}(1+v^n)\) in characteristic
two. The [unary product identity](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcubesection.md)
states that \(x^7E(x^{24})^7\) counts
\(4x_1^2+3y_1^2\) with \(x_1,y_1>0,\ (x_1,6)=1,\ y_1\) odd,
modulo two. In particular its coefficients give
the ordinary bit on the labels being used. Then
\[
 \boxed{\displaystyle
    \mathcal W=\sum_S\zeta^{I(S)}O(N_S)
       =[v^G]\frac{E(v)^7}{1+v^B}
                          \prod_j(1+\zeta^{2^j}v^{B_j}).}   \tag{4}
\]
For subset \(S\) and geometric index \(b\ge0\)
the underlying norm is
\[
 24(G-B_S-bB)+7
           =t^2N_S+t\Omega(H_*-H_S-b).                     \tag{5}
\]
If \(b\ne H_*-H_S\bmod t\), some prime of \(t\)
divides the right side exactly once, by squarefreeness
and (1). At every such prime the form is anisotropic
modulo that prime: \(-3\) is a nonsquare. Any divisible
norm must therefore have both coordinates divisible,
which forces valuation at least two. This kills each
mismatched term individually.

Since \(0\le H_*-H_S<t\), the first possible
nonnegative index is \(b=H_*-H_S\). Later ones
decrease \(N_S\) after rescaling by at least
\(\Omega>X\), so give no term. At the first index
the norm is exactly \(t^2N_S\). Division of both
coordinates by the inert product \(t\) is a bijection
onto the original representations, including when
a selected prime divides the original norm.
This proves (4) even though the wheel shares the
factor \(s\) with the lift. The crucial unit in
(5) is \(\Omega\bmod t\).

The denominator of (4) cancels the factor of
index \(B\) in one Euler copy. Constructing the
modified Euler coefficients by division at this
stage would still use the recurrence
\(a_n=[v^n]E(v)^7+a_{n-B}\), with negative
indices zero. Its unrestricted prefix at the
target alone has more than \(2^{2722}\) indices
by (3).

## Move all phases to one factor

Choose the unique \(d_j\in[q,3q)\) satisfying
\[
             B_j=2^j\bmod q,\qquad B_j/c\ \text{odd}.
\]
The first condition fixes one class modulo \(q\)
because the increment is \(B\), a unit there.
In the second condition \(c\) divides \(ws\)
and \(\omega/c\) is odd. Thus the second fixes
one parity, and the interval contains exactly
two representatives of the first class. Also
\[
               qB<B_j<3qB .
\]
Indeed \(0<ws l_j+c h_j<\omega\) by the bounds
on \(P,c,Y\). The \(B_j\) have the same two-adic
valuation and distinct residues modulo \(q\).

The surviving index in \(E^7\) in (5) satisfies
\[
       (t^2N_S-7)/24=C\bmod q,\qquad
                  C=(t^2-7)24^{-1}\bmod q ,
\]
because \(N_S=1\bmod q\). Hence at a contributing
term \(\zeta^{I(S)}=\zeta^{B_S}=\zeta^{G-C-bB}\).
With \(\alpha=\zeta^{-B}\) we get
\[
 \mathcal W=\zeta^{G-C}[v^G]\,
     \frac{E(v)^7\prod_j(1+v^{B_j})}{1+\alpha v^B}.          \tag{6}
\]
This change of weights uses the support in (5).
It avoids any claim that arbitrary coefficients of
the two rational products agree.

Let \(\mathcal D=\{2^a B_j:a\ge0,\ 0\le j<24\}\).
The 24 sequences are disjoint by the common
valuation. None contains \(qB\), since \(q\)
is odd and every \(B_j\) is prime to \(q\).
In the formal power series ring,
\[
       (1+v^b)^{-1}=\prod_{a\ge0}(1+v^{2^a b}) .
\]
Consequently the unweighted numerator factors in
(6) remove \(\mathcal D\) from one Euler copy.
Separate its factor \(1+v^{qB}\) as well. Write
\[
          R(v)= E(v)^6\!\!
               \prod_{n\ge1,\ n\notin\mathcal D\cup\{qB\}}
                    (1+v^n).
\]
Since \(\alpha^q=1\), (6) becomes the finite read
\[
 \boxed{\displaystyle
       \mathcal W=\zeta^{G-C}\sum_{i=0}^{q-1}
                 \alpha^i [v^{G-iB}]R(v).}                 \tag{7}
\]
By (3) and \(B_j>2^{24}B\), at most 2,725 factors
per doubling sequence lie through \(G\). Thus at
most **65,401** Euler indices are omitted in \(R\).
The 24 starts, the doubling rule and the single
index \(qB\) specify them all.

### Exact cost of the new coefficient list

To identify the coefficients in (7), write instead
\[
       R(v)=E(v)^7\prod_j(1+v^{B_j})/(1+v^{qB}).
\]
At \(G-iB\), the geometric indices of (5) now
have the form \(b=i+q d\), \(d\ge0\). The only
surviving possibility for subset \(S\) is still
\(b=H_*-H_S\). From (2) and \(q\mid w\),
\(B_S=BH_S\bmod q\). Hence
\[
          i=H_*-B^{-1}I(S)\bmod q .                          \tag{8}
\]
The \(I(S)\)'s are all the integers from zero to
\(q-2\). Thus the \(q\) requested bits of \(R\)
are the \(2^{24}\) original bits, **in a permutation
with exactly one additional zero position**. This
is an equality at the fixed anchor; it requires
no independence or nonvanishing of the original
ordinary bits. It also shows why deleting the
Euler factors has not evaluated their coefficients.

## A 48-bit output interface

The order of two modulo \(q\) is 48. Indeed
\(2^{24}=-1\bmod q\) and no smaller positive
power is either sign; an earlier return between
24 and 48 would also give a smaller such power.
Since \(\alpha\) has order \(q\), the polynomial
\[
             D_0(T)=\prod_{a=0}^{47}(1+\alpha^{2^a}T)
                    \in\mathbb F_2[T]
\]
has degree 48 and divides \(1+T^q\). It can be
prepared by 48 conjugations and successive small
polynomial multiplications, without a length-\(q\)
table. Set
\[
  C_0(T)=\frac{1+T^q}{D_0(T)},\qquad
  \sum_{i=0}^{47}w_iT^i=\frac{D_0(T)}{1+\alpha T}.
\]
Then
\[
 \boxed{\displaystyle
  \mathcal W=\zeta^{G-C}\sum_{i=0}^{47}
                   w_i[v^{G-iB}]R(v)C_0(v^B).}             \tag{9}
\]
The weights \(w_i\) equal \(\alpha^i\) plus a binary
combination of earlier powers, by the constant one
of \(D_0\). They form a basis. The 48 binary reads
therefore give exactly the coordinates needed to
reconstruct the word.

The coefficients of \(C_0\) can be streamed by
the order-48 binary recurrence from \(D_0 C_0=1+T^q\)
through its degree \(q-48\). Preparing the 48
parities by convolution still uses all the inputs
in (7) apart from its known zero. In fact the
coefficient of every \(T^j,\ 0\le j<q\), in
\(C_0(T)\sum_i w_i T^i\) is \(\alpha^j\ne0\).
Thus every position enters at least one of these
parities. For example one may stream the \(q\)
statuses with a 48-bit sliding register and XOR
their binary contributions, or accumulate the
field elements in (7) directly. Both prices must
include obtaining the statuses.

## Primitive version

The unmodified primitive series at \(t^2N_S\)
would reject every representation. Instead, in
the lifted coordinates use the indicator
\(\gcd(x_1,y_1)\mid t\). At the unique surviving
geometric index both coordinates are multiples
of \(t\), so this selects exactly the original
coprime pairs. The mismatched terms already have
no representations. An explicit replacement for
\(E(v)^7\) in (4) and (6) is
\[
   E_t^{\rm prim}(v)
     =\sum_{\substack{d\ge1\\(d,6)=1}}\mu(d)\,
             v^{7(a_d-1)/24} E(v^{a_d})^7,\qquad
                  a_d=(d\gcd(d,t))^2 .                     \tag{10}
\]
For squarefree \(d\) the coordinate divisor
\(d\gcd(d,t)\) tests one power at primes outside
\(t\) and two powers at primes of \(t\). Inclusion
and exclusion therefore impose exactly the stated
indicator. The exponents are integral because
\((d,6)=1\). Reduction to characteristic two is
valid after the integer count. In (7)–(9) replace
\(R\) by \(E_t^{\rm prim}(v)\prod_j(1+v^{B_j})/(1+v^{qB})\).
The permutation proof is unchanged. Its surviving
bits are now the [exact prime markers](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnear.md).

The small deletion list applies directly to \(d=1\)
in (10). For another dilation, the factor at \(qB\)
of an Euler copy is present only if \(a_d\mid qB\).
Using instead the factor at
\(\operatorname{lcm}(a_d,qB)\) to cancel the twisted
reciprocal leaves a geometric list of length
\(q a_d/\gcd(a_d,qB)\). Similarly each full doubling
sequence needs \(a_d\mid B_j\) because \(a_d\)
is odd. The content correction cannot be priced
as the same 65,401 deletions. At a matched label
one can equivalently apply the ordinary Möbius
filter over \(d^2\mid N_S\), \(d\le\sqrt{X/7}\),
or test a gcd at every recovered point. A direct
scan to this divisor bound has order \(2^k\)
indices. The gcd route requires finding the points.

## Preparation and status

The extra data use a fixed small product, at most
25 choices in (1), and 24 congruences modulo \(2q\).
Large exponents are formed by shifts and products
with the original anchor. The bound \(J<t^2X\)
gives at most \(2k+5600\) bits. The doubling
sequences need only their starting indices and
cutoffs. Formula (9) requires 48 fixed-size field
weights after the grid is known. There is no
additional random draw or supplier of norm points.

The remaining cost is a direct way to compute the
48 binary coefficients in (9) *before* regenerating
its input vector in (8). The straightforward
Euler scan would reach degree \(G\), and expanding
the deleted factors back gives the full set of
original reads. This paper derivation supplies
no measured annual acquisition rate. The existing
[16,720,764–18,381,740 T4 seconds](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearbridgephase.md)
for acquisition must also cover validation, retries
and setup overruns, with the original proof and
independent replay charged separately.
