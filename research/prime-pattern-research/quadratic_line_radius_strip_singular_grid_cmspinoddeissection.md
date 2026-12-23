# A split odd projection and a cyclic first-order sum

## Protocol · 2026-12-19

On the [681-grid word](quadratic_line_radius_strip_singular_grid_cmspinoddeiscircle.md)
test a dyadic address section followed by a partial
odd section. Check the interaction of the actual
wheel primes and the order of the field tag.
Try scalar substitution at a pole of the geometric
sum, then a projection by untwisted field roots and
a cyclic geometric inverse. Require the projection
to sum the theta factors before the signed interval
is known. Keep all ranks, including the zero
coefficients at multiples of three. Count full
orbits under binary Frobenius, conjugations, needed
high sections and the remaining input size.

For a finite control take the circle of order
17 over the field of order 256, \(q=4,\ B=2\),
\(T'=M2^6,\ d=3\), first \(M=17\) then \(M=85\).
Use the first and last valid starts at each of the
first and last four possible first-band heights.
Compare the factor-by-factor section to the original
product at all addressed slots. Test every interval
within \([-q,q)\), the actual centered intervals,
the conjugate geometric response, the direct pole
degree and the number of Frobenius orbits. Compare
the full field value. Try omitting the odd projection,
tracing the already weighted answers and shortening
the cyclic period to \(2q\). Reject a proposed
identity on one mismatch. Use one low-priority
core and no production powers.

## The wheel contains the circle

For the [wheel law](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheel.md)
put \(q=2^{14},\ B=2,\ N=4q=2^{16},\ K=166490646\).
The height bound is \(T'=M2^{K-47693}\).
Write \(a\in E=\mathbb F_{2^{48}}\) for the tag
of order \(Q=2^{24}+1\). Here
\[
 Q=97\cdot257\cdot673,\qquad Q\mid M,\qquad
 L=R'/4=T'/N=2^\nu M,\quad \nu=166442937 .
\]
Indeed all three factors are split primes below
65,536. The wheel is squarefree. Write \(M_0=M/Q\)
and \(J=L/Q=2^\nu M_0\).

The geometric denominator \(1+a V^{-L}\) has no
scalar pole of degree less than \(Q\) over \(E\).
If \(w^L=a\), the order of \(w\) must contain
\(p^2\) for each \(p\mid Q\). Since \(2^{48}-1\)
contains each of these primes exactly once,
\[
       v_p(2^{48h}-1)=1+v_p(h).
\]
This follows by binomial expansion on taking
successive \(p\)-th powers. Hence \(Q\mid h\)
in any field of degree \(h\) containing a pole.
Conversely, \(Q^2\mid 2^{48Q}-1\). On the
subgroup of order \(Q^2\), raising to \(L\)
maps onto the entire circle, proving attainability.
The same argument applies after removing the
dyadic part of \(L\). A pole gives the degenerate
geometric value \(N=0\) in characteristic two.

## Project before taking the geometric sum

Fix a draw and one of its two heights \(y\).
Let \(\beta=(x_0-1)/4,\ n=y/2-1\), and define
the binary Laurent polynomial
\[
 F_y(V)=[U^n]G(U,V)G(U^3,V^{-3}),\qquad
 P(Z)=\sum_{h\in\mathbb Z}[V^{\beta+Jh}]F_y(V)\,Z^h .
\]
The second operation takes one dyadic section
and then the remaining odd section modulo \(M_0\),
with the carry in \(\beta\) retained. The final
wheel part \(Q\) is still free. In the ring
\(E[t]/(t^N-1)\), form
\[
        C(t)=\sum_{\zeta^Q=1} P(\zeta t).
                                                               \tag{1}
\]
These untwisted roots all lie in \(E\).
Orthogonality selects \(Q\mid h\) with multiplier
one. At those terms \(h=Qi\), and \(Q=1\bmod N\).
Therefore
\[
        C(t)=\sum_{-2q\le i<2q}
               [V^{\beta+Li}]F_y(V)\ t^i .
\]
Indeed the integer theta support has
\(|x|<\sqrt2 y\), so every possibly contributing
\(h\) satisfies \(|h|<Q(\sqrt2 q+1)<QN/2\).
The cyclic indices are unambiguous on the signed
support. This use of the extra binary digits is
what lets the odd projection use ordinary roots.

For a direct evaluation on the two factors put
\(G_k(V)=[U^k]G(U,V)\). In each height split
\(n=k+3j\) take a common residue \(0\le r<J\)
and form
\[
 \begin{aligned}
 A_{k,r}(Z)&=\sum_u [V^{\beta+r+Ju}]G_k(V)\, Z^u,\\
 B_{j,r}(Z)&=\sum_v [V^{r+Jv}]G_j(V^3)\, Z^{-v}.
 \end{aligned}
\]
Then \(P(Z)=\sum_{k+3j=n,r} A_{k,r}(Z)B_{j,r}(Z)\).
The equality follows from Euclidean division of
the two addresses \(e_1-\beta\) and \(3e_2\).
It handles negative exponents and the reflection.
At a fixed \(\zeta\), the two cyclic polynomials
can be multiplied without enumerating their
individual pairs or testing the final \(Q\) condition.
The needed sections themselves are costly below.

## Binary Frobenius and the interval endpoints

Compute one \(P(\zeta t)\) per orbit under
\(\zeta\mapsto\zeta^2\). Its other images are
obtained by squaring **coefficients only**, fixing
\(t\). For an orbit of length \(h\) take the
coefficientwise trace from \(\mathbb F_{2^h}\) to
\(\mathbb F_2\). Sum these traces to get (1).
All nontrivial orders divide \(Q\). The orders
of two at \(97,257,673\) are \(48,16,48\),
since \(2^{24}=-1\) at each and \(2^8=-1\)
only at 257 among them. Thus there are
\[
              1+256/16+(Q-257)/48=349537
\]
orbits. The \(2^{24}\)-th power within each
orbit takes \(\zeta\) to its inverse.

On the projected binary \(C\) take the original
geometric factor and its response
\[
 \Delta_a(t)=\sum_{j=0}^{N-1} a^j t^{-j}
             =(1+a t^{-1})^{N-1},\qquad
 H_v=[t^v]C(t)\Delta_a(t),\qquad c_v=[t^v]C(t).
\]
Since \(a^N\ne1\), the factor \(1+a t^{-1}\)
is invertible in the cyclic ring and
\[
          H_v+aH_{v+1}=(1+a^N)c_v .                            \tag{2}
\]
Initialize \(H_0=\sum_{j=0}^{N-1}a^j c_j\).
For a nonempty signed run \([v,w)\subseteq[-q,q)\)
with first rank \(l\), add exactly
\[
                 \boxed{a^l\,\frac{H_v+a^{w-v}H_w}{1+a^N}.}    \tag{3}
\]
The denominator corrects the wrap of the
geometric recurrence. Summing (2) telescopes
to (3). The real cuts enter only through the
up to six endpoints per grid in the 681-grid
plan. Count multiples of three in the ranks,
as in that plan. Repeated visits get their own
first ranks even when the two \(C\)'s coincide.

The field conjugate satisfies
\(\overline{\Delta_a(t)}=a^{1-N}t\,\Delta_a(t^{-1})\).
If \(H^{\rm rev}\) uses \(C(t^{-1})\) in place of
\(C(t)\), this gives
\(\overline{H_v}=a^{1-N}H^{\rm rev}_{1-v}\).
Tracing an already weighted response would
conjugate the field tag as well. The trace in
(1) precedes application of the tag.

## Remaining work on the actual theta series

The collection of complete orbit representatives
has exactly \(NQ\) binary dimensions per row if
stored at the minimal field degrees, just over
128 GiB. In fact (1) before summing the traces is
an invertible change of coordinates on binary
Laurent polynomials modulo \(Z^{NQ}-1\).
The factors \((Z-\zeta)^N\) are coprime for
different \(\zeta\). Substituting \(\zeta t\)
realizes the corresponding quotient, and the
other orbit entries follow by Frobenius.
Streaming one orbit into the binary accumulator
uses \(N\) field entries per cyclic vector.
These dimension counts concern the complete
representation. A scalar trace can be cheaper.

There is a further restriction from the exact
theta inputs. For a fixed height split and
residue \(r\), **each of the two sections in
the factor formula contains at most one term**.
Use the [oriented square map](quadratic_line_radius_strip_singular_grid_cmspinoddeistwist.md)
with \(m=2^{\nu+2}\). Equality of first exponents
and equality of the second exponents modulo
\(2^\nu\) force identical oriented coordinates
modulo \(m\). Multiplication by three on the
second side is invertible there. All coordinates
have magnitude below \(\sqrt{2T'}<m/2\), forcing
equality over the integers. The same argument
works before the \(M_0\) section, and with just
the two low height residues modulo \(2^{\nu+1}\).
Both requested heights of a draw have this same
residue because \(C'/2=3\cdot2^{12}L\).

This much precision also separates the 681
draws with an unconditional probability bound.
Conditional on the wheel digits and the residue
modulo six, the first height uses
\(2^{K-47693-4}=2^{\nu+12}\) consecutive lifts by
\(6M\). Its \(y_0/2-1\) is uniform modulo
\(2^{\nu+1}\) since the step \(3M\) is odd.
Before any implementation skips, a repeated
low height among the draws therefore costs at most
\(\binom{681}{2}2^{-\nu-1}<2^{-166442920}\).
Outside that event, different draws cannot share
even an ordered pair of low factor sections, as
their summed height residues would then agree.
Within a draw the two exact heights differ, and
the merged, disjoint runs on a single row have
distinct endpoint indices modulo \(N\). Conjugating
the field coefficients preserves the height.
These facts prevent cancellation by literal
identification of shifted boundary terms. The
evaluation formulas still hold on repeated draws.

Thus multiplying these exact sections termwise
leaves one monomial or zero per matched key.
For a monomial the trace sum simply tests
\(Q\mid h\). The high dyadic matching and the
remaining \(M_0\) condition must still be found.
Even a scan of the smaller factor for one row
visits at least \(2^{K-8}\) terms. In the
orientation \(c=1\bmod4,\ z\) even, take
\(0<c<2^{K/2-2},\ 0\le z<2^{K/2-3}\).
Each interval has \(2^{K/2-4}\) permitted
values, and \(3(c^2+z^2)<15T/64<T'/2\le2y\)
for \(T=2^K\).

The [one-call price](quadratic_line_radius_strip_singular_grid_cmspinoddeiscircle.md)
allows 15,612,801–17,612,443 T4 seconds for
all 681 inputs, high sections, projections,
physical endpoints, validation and retries.
Even \(10^{15}\) visits per second cannot scan
that rectangle. With the sections supplied,
the two final words for conjugate decoding
come from one sum and 24 squarings. Match the
decoded roots in one pass through at most
\(Q\) consecutive powers, then validate the
selected label and run the deterministic proof
and independent replay already priced at
86.06894–109.21294 modeled T4-days. The
projected geometric recurrence has no measured
production speedup. An aggregate section method
would have to act across different low keys.

## Replay

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddeissection.py
~~~

The [small check](quadratic_line_radius_strip_singular_grid_cmspinoddeissection.py)
used three Frobenius orbits of lengths \(1,8,8\).
For each wheel, 512 physical coefficients and
512 conjugate responses matched, with 1,152
interval checks and 24 centered runs over 16
grids. Omitting the odd projection broke 963
then 852 interval answers. A \(2q\) cyclic
period broke 42 then 30. Tracing the weighted
responses broke 1,108 then 1,068. The direct
reference uses the same theta generator and
field arithmetic with independent coefficient
extraction. One run took **.25 M4 CPU seconds**,
.28 wall and 24,313,856 bytes peak RSS. No
production powers, fitted model, accelerator
or cloud use.
