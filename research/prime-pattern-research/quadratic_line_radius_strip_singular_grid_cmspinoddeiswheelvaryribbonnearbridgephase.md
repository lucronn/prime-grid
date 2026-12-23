# At most 24 geometric sums after changing the low factor

## Protocol · 2026-12-19

The [high recurrence obstruction](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearbridgecut.md)
keeps a fixed full interval of low weights. Change
both sides now. Use the restricted grids and retain
only the low subset sums \(l_e\), tagging them with
\(z^{I(e)}\). Give each such term a residue \(h_e\bmod c\),
where \(c=1+\lfloor h_*/P\rfloor\le24\). On the
high side use all \(0\le h<cP\), split by \(h\bmod c\).
Select equal residues by working in a cyclic register
of length \(c\), including when \(c\) is even.
Test whether the two conditions modulo \(P\) and
\(c\) remove every extra label exactly. Compare the
cost with the direct \(2^{24}\) distinct inputs.
Investigate whether a shorter register or the wrong
period can give the same result, and whether any
obstruction persists even for arbitrary weights
of the low factors in that periodic model.

Use grids of two through six primes, including
cases with \(c=1\), odd and even \(c\), with a
noninvertible toy period as an adverse control.
Compare literal products for small sizes and
integer address lists for all grids with direct
weighted counts on arbitrary tapes. Check one
original norm series path and a deliberately
misaligned residue. Record what remains if the
geometric factor is read as a prefix difference.
Reject a computational improvement if skipping
the zeros recovers precisely the old work.

## Additional one-progression test before replay

Replace the stretch by \(L=64P\), the stride by
\(\omega=64Y+1\) and the low exponents by
\(u_j=64l_j+h_j\). Then
\(\omega h_e=L\sum e_j\Delta_j+u_e\) and
\(u_e<48P<L\). Exclude prime denominators dividing
\(\omega\), charging the exact loss. Test a single
geometric run of length \(L\) instead of the
cyclic register. Compare also the prefix on the
series of all norm exponents without first taking
the wheel section. Account for common factors
of \(m\) with the new stretch. If direct use of
64 fails, seek a deterministic coprime replacement
and check its size. Test finite versus unrestricted
prefixes and exact clipping at the actual input
height.

## One infinite factor at the original height

Also test \(\lambda=2^{512}+1,\ L=\lambda P,\
\omega=\lambda Y+1,\ u_j=\lambda l_j+h_j\).
The order of two at any prime of \(\lambda\)
is 1,024 and \(1+1024\) is composite. Thus the
entire old wheel is coprime to \(L\). The stride
\(m\omega\) should exceed the maximum original
label. Use the target
\(L(A_0+ma)+m\omega h_*\) and just
\((1+x^{m\omega})^{-1}\) times the low binomials
and \(U(x^L)\). Check the one nonnegative lift
and the first forbidden lift with exact integers
on every toy subset. Use a small stretch as a
control. No explicit expansion up to the target.

## Cyclic comparison with at most 24 phases

Use the [restricted sampler](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcubegrid.md) with
\(P=\prod r_j,\ h_j=(P/r_j)b_j,\ l_j=(P/r_j)\rho_j\).
Use subset sums \(h_e,l_e\), full sum \(h_*\),
\(d_e=\sum e_j\Delta_j=(Yh_e-l_e)/P\), and
\(F(T)=\sum_{v\ge0} A(A_0+mv)T^v\) as in the
[stretched identity](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearbridge.md). In particular
\(0\le l_e<3P/8,\ 0\le h_e\le h_*<24P\).
Write \(c=1+\lfloor h_*/P\rfloor\le24\). Then
\((P,c)=1\). In the cyclic ring \(g^c=1\), the word is
\[
 [g^0T^{Pa+Y(cP-1)}]\,F(T^P)
    \prod_j(1+z^{2^j}g^{h_j}T^{l_j})
    \sum_{h=0}^{cP-1}g^{-h}T^{Y(cP-1-h)}.                    \tag{1}
\]
Here \([g^0]\) means the identity coordinate after
reduction modulo \(g^c-1\), also when \(c\) is even.
For any low subset the remaining degree in the
stretched series is \(Pa+Yh-l_e\). Divisibility
by \(P\) forces \(h=h_e\bmod P\) as \(Y\) is a unit.
The cyclic coordinate forces \(h=h_e\bmod c\), so
the only term is \(h_e\). This proves (1). Grouping
by the residue of \(h\) yields \(c\) geometric runs
of step \(cY\) and length \(P\).

For the interval \(0\le h\le h_*\) this register
is minimal in the following periodic model. Allow
any table of low coefficients on \(0\le l<P\) as
a function of \(h\bmod b\), repeated unchanged.
If \(b<c\), the term at \(h=0,l=0\) is required.
It repeats at \(h=bP\le h_*,l=0\), addressing
\(a+bY\). No nonempty subset has \(l_e=0\) and
the high sums are distinct modulo \(P\), so this
is an extra label. No other term can address it
since \(Y>P\). This excludes the shorter period
on arbitrary tapes, and by the [same shift
independence](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearbridgecut.md) on either norm tape
for all anchors under GRH. The geometries below
change the stride and stretch simultaneously.

## A single geometric progression

For an integer \(\lambda\ge64\) put
\[
     L=\lambda P,\quad \omega=\lambda Y+1,\quad
     u_j=\lambda l_j+h_j,\qquad
     \omega h_e=Ld_e+u_e .
\]
Here \(u_e=\sum e_ju_j\) lies in \([0,3L/4)\):
\(\lambda l_e<3L/8,\ h_e<24P\le3L/8\).
Require \((P,\omega)=1\), giving \((L,\omega)=1\).
Let \(G_L(v)=1+\cdots+v^{L-1}\). Then
\[
 [T^{La+\omega h_*}] F(T^L)
      \prod_j(1+z^{2^j}T^{u_j}) G_L(T^\omega)
       =\sum_e z^{I(e)} A(A_0+m(a+d_e)) .                    \tag{2}
\]
Indeed the geometric index \(q\) on the left
must satisfy \(q=h_*-h_e\bmod L\).
There is exactly one such \(0\le q<L\), since
\(h_*<L\). Taking it gives the desired input.
This works with \(\lambda=64\) in the progression
variable, with \(L<2^{2478}\). In the original
variable a direct multiplication of the mask
exponents by \(m\) would lose invertibility
modulo \(L\) because \(64\mid m\).

## One reciprocal in the original norm variable

Choose \(\lambda=2^{512}+1\). Each prime divisor
is odd and the multiplicative order of two there
is 1,024. The first candidate \(1+1024=1025\)
is composite. Hence \((m,\lambda)=1\) by the
wheel endpoint 1,129, and \((m,L)=1\). This
argument needs no primality claim about \(\lambda\).
The [wheel bounds](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearband.md) give
\[
             m\omega>2^{k-457+512+k+180}=2^{235}X .
\]
For \(U(x)=\sum_{N\ge0} A(N)x^N\) set
\(J=L(A_0+ma)+m\omega h_*\). The word equals
\[
  \boxed{\displaystyle
       [x^J]\frac{U(x^L)}{1+x^{m\omega}}\,
                     \prod_{j=0}^{23}(1+z^{2^j}x^{m u_j}) .}  \tag{3}
\]
In characteristic two the reciprocal contributes
all nonnegative geometric indices. The same two
units \(m,\omega\bmod L\) force the first possible
index to be \(h_*-h_e\). Each subsequent index
adds \(L\) and decreases the unscaled argument
by \(m\omega>X\), making it negative. Thus no
endpoint subtraction is needed. This clipping
uses the entire original height bound. The high
sum and the low shifts are computed from the
small \(b_j,\rho_j,P\) with no long quotient
\(\Delta_j\) required to construct the mask.

The stretch and all \(u_e\) fit 2,985 bits.
The target satisfies \(J/L=N_{\rm all}+mu_*/L<X\)
by the upper margin on the full slot, so it fits
332,195,793 bits, also within the coarser replay
bound. For the ordinary case \(U=\mathcal X^7\)
all desired labels are seven modulo 24.
Since \(24\mid m\), write \(w=m/24\) and
\(E(v)=\prod_{i\ge1}(1+v^i)\). The same word is
\[
 [v^{(J-7L)/24}]\,
    \frac{E(v^L)^7}{1+v^{w\omega}}
                 \prod_j(1+z^{2^j}v^{w u_j}) .              \tag{4}
\]
For the exact option use the primitive norm series
in (3) instead. Its input is the original integer.
No square-scaling property of this marker is needed.

### Cost of the new condition

Reject a denominator if it divides \(\omega\).
This can be checked with small modular powers.
Fewer than \(2^{21}\) eligible primes divide
\(\omega\) since \(k+180+514<102\cdot2^{21}\).
The [pool bound](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcubegrid.md) and a union over
24 draws charge less than \(2^{-68}\) for this
change. Rejection among the remaining eligible
primes still has acceptance above \(2^{-7}\)
per odd proposal. The caps, 200 bits per accepted
shift, anchor, candidate supply, sieve and all
other charges are as in the [exact option](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearbridge.md).
The total rounded \(2^{-49}\) allowance there
covers this change. Conditional on Dirichlet GRH
and the same execution assumptions, before the
prior-discovery debit \(2^{24}w_0/K\), the floors
are still **.52635592602** for primitive and
**.52607592602** for ordinary parity.

### Reading the reciprocal

Expansion of the reciprocal alone through \(J\)
would take more than \(2^{2721}\) indices. Indeed
\(A_0>3X/4,\ m<2^{k-456},\
\omega<2\lambda Y,\ P>2^{2448}\), so
\(L A_0/(m\omega)>(3/8)2^{2448+276}\).
Using the congruence on each low term leaves
one distinct original read per subset. Thus
(3) compresses the **description** of the full
query, and directly expanding either side still
misses the required improvement. The total
annual time left after setup, reserves, proof
and independent replay stays 16,720,764–18,381,740
T4 seconds for all acquisition work. No acquisition
time at the physical height has been measured.

## Exact controls

~~~sh
uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearbridgephase.py
~~~

The [replay](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearbridgephase.py) checked 30 panels
of two through six primes. The periods one through
four occurred 4, 13, 10 and three times. All 744
residue reads and 419,628 literal low/high pairs
passed. A phase error gave 60 extra positions.
All 26 nontrivial periods had the predicted shorter
collision. A noncoprime register gave five simultaneous
lifts. The two choices of stretch together had 14
rejected toy grids and 3,312 accepted address checks.
The small stretch shared a wheel factor in all 23
of its accepted panels and permitted 540 unwanted
next lifts when used with an unlimited prefix on
the progression. The large stretch had a unique
nonnegative lift on all 1,692 reads. The smallest
norm words matched direct divisor parity. Small
panels test integer identities, with no statistical
extrapolation of their rejection frequencies.
