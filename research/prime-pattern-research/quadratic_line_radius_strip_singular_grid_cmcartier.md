# The projected Lambert terms and their differences

## Protocol · 2026-12-19

Start with the [paired addition formula](quadratic_line_radius_strip_singular_grid_cmlift.md).
For \(q=2^s,\ W=2^H,\ M=qW,\ h=s+H,\ 1\le H\le s\), put
\(D=X+Y,\ C_s=U^s(DR_{s,1}),\ C'=U^{s+2} C_s\).
Predict a shared Cartier recurrence for the one-sided
\(J_i=U^{s+2}(C_s B_i)\), with \(B_i=\beta_h(1+2q(2i+1))\)
for \(0\le i<W\). Test an affine wrap \(J_W=J_0+C'\)
for the Galois conjugates. For \(s\ge2\) predict the \(W\)
consecutive differences give a normal basis over the depth
\(s\) field. Seek the exact orbit spans over that field and
the rational base, and the coordinates of every projected
parent. Check whether this simplifies random access to the
one required coefficient.

Use \(s=2,3\), then \(4,5\), all \(H\le\min(s,4)\).
Use \(s=1,\ H=1\) as a separate zero-trace control. Take
\(r=4\), all addresses and coefficients through \(4^{r-1}=64\)
after the section. Compare the recurrence with direct Lambert
multiplication, the interval formula with both signed terms,
the rotated coordinates with direct restricted square sums
and the last bit with individual integer divisor counts.
Check omissions of the inhomogeneous term and wrap correction.
Reject identities on the first discrepancy. Measure how often
the full binary ranks of the differences and parents already
appear in this prefix. Independently enumerate absolute orbits
for \(s=2,3,\ H=1,2\) through degree 128, measuring any
shortfall of these finite ranks from the predicted function
ranks. These exhaustive algebra checks use no fitted labels,
production powers, accelerator or cloud.

### Follow-up on the rotation

The interval replay passed. Before reducing the shift \(T\)
modulo \(T^W-1\), use the bilateral Jacobi product to seek a
factorization of the map from differences to parents. Predict
that it is a product of linear factors in \(T+T^{-1}\) and
has exact order \(W/2\). Check full kernels at \(W=2,4,8\),
then 16 and 32, through degree 128. Require a discrepancy on
omitting the even factors whenever \(W>2\).

## A common recurrence for the section

Work over the binary field. Write \(L_b\) for the
[ordinary tower](quadratic_line_radius_strip_singular_grid_cmdyadic.md)
of depth \(b\) over \(L_0=\mathbb F_2(v)\), so its degree
is \(2^b\) by the [base change](quadratic_line_radius_strip_singular_grid_cmratio.md).
Here \(X=\Delta(t)=v(1+v)^5,\ D=v(1+v)\).
The automorphisms multiply the branch labels by units
one modulo four, read modulo \(2^{b+2}\). They commute
with the even section \(U\). Indeed \(t\,dX/dt=X\), so
\((Uf)^2=f+X\partial_X f\). The derivation extends
uniquely over the separable tower. Since \(X\) is a
separating variable, \(1,X\) form a basis over \(L_b^2\).
Writing \(f=a^2+Xb_1^2\) gives \(Uf=a\) in the same field.

Put \(r_i=1+2q(2i+1)\) and recall the branch coordinates
\(u_2=X,\ u_m=u_{m-1}s_m^2\). For \(0\le i<W\),
\[
 B_i=\sum_{\ell>0,\ \ell=\pm r_i\bmod4M}
             \frac{t^\ell}{1+t^\ell},\qquad
 B_i^2+B_i=u_{h+2}(r_i)=X P_i^2,\qquad
 P_i=\prod_{m=3}^{h+2}s_m(r_i).
\]
Consequently \(U(C B_i)=B_iU(C)+P_iU(XC)\) for every
input \(C\). Use the same low-field sequence on all sides
and start each correction at zero,
\[
 c_0=C_s,\quad c_{n+1}=U(c_n),\qquad
 d_{i,0}=0,\quad d_{i,n+1}=U(d_{i,n})+P_i U(Xc_n).
\]
The result is
\[
                 J_i=B_i C'+d_{i,s+2},\quad
 C'=c_{s+2}=U^{2s+2}(DR_{s,1}),\quad d_{i,s+2}\in L_h .
\]
Formula (6) of the [terminal calculation](quadratic_line_radius_strip_singular_grid_cmdyadic.md)
puts the last nonzero section of \(DR_{s,1}\) at
\(2q-2-[s\text{ odd}]\). Thus \(C'\ne0\) for \(s\ge2\)
including equality at \(s=2\). It vanishes for \(s=1\).

## Why the wrap contributes a constant

The Lambert definition has period \(W\) on integer indices.
To follow its *conjugates*, retain the lift modulo \(8M\).
On branch \(b=1\bmod4\) the constant term of \(s_m\)
indicates whether the least absolute representative modulo
\(2^{m-1}\) lies in that child. Equivalently it is
\(1+\operatorname{bit}_{m-1}(b)+\operatorname{bit}_{m-2}(b)\)
in the binary field. Indeed the two leading bits of the
residue modulo \(2^m\) must agree. Summing from \(m=3\)
through \(h+3\) telescopes to \(h+1+\operatorname{bit}_{h+2}(b)\).
The [Lambert identity](quadratic_line_radius_strip_singular_grid_cmlift.md)
therefore gives
\[
 \sum_{m=3}^{h+3}s_m(b)+(h+1)=\beta_h(b)+\operatorname{bit}_{h+2}(b).
\]
All canonical \(r_i\) lie below \(4M\). Let \(\tau\)
multiply branch labels by \(1+4q\). Its order modulo
\(8M\) is \(2W\), as squaring increases the valuation
of the difference from one by exactly one. It generates
the group of \(L_{h+1}/L_s\). Since \(q\) is divisible
by \(W\),
\[
 (1+4q)r_i=r_{i+1}+8q^2(2i+1)\equiv r_{i+1}\pmod{8M}.
\]
This fixes the correction to a periodic shift. The algebraic
orbit extends the canonical list by
\[
 \widetilde B_{i+W}=\widetilde B_i+1,\qquad
 \widetilde J_{i+W}=\widetilde J_i+C',
 \qquad \tau\widetilde J_i=\widetilde J_{i+1}.
\]
Define \(Z_i=\widetilde J_i+\widetilde J_{i+1}\). These
differences are \(W\)-periodic, belong to \(L_h\) by
invariance under \(\tau^W\), and satisfy
\[
              \sum_{i=0}^{W-1} Z_i=C'.
\]

For \(s\ge2\) this proves the \(Z_i\) form a **normal
basis of \(L_h/L_s\)**. The annihilator of a cyclic vector
divides \(x^W+1=(x+1)^W\), and
\((1+\tau)^{W-1} Z_0=\sum_i Z_i\ne0\).
Also \((1+\tau)^W J_0=C'\) and \((1+\tau)C'=0\),
so the conjugates of \(J_0\) span exactly \(W+1\)
dimensions over \(L_s\). Its field degree there is \(2W\)
because the unique involution moves it.

For the rational base use \(\sigma\) multiplying labels
by five. The top involution again gives
\((1+\sigma)^M J_i=C'\). The [whole orbit calculation](quadratic_line_radius_strip_singular_grid_cmlift.md)
on depth \(s\) gives the nilpotence length of \(C'\)
as \(q-\mu_{2s+2}\), with
\(\mu_n=\lceil n/2\rceil+[n=2\bmod6]\). Thus over
\(L_0\) the exact conjugate dimension of a single \(J_i\)
is \(M+q-\mu_{2s+2}\). Each dimension is also the
minimum order of a homogeneous equation in Frobenius
powers over the corresponding base. An equation of
order \(d\) contains the binary span of the conjugates
among its at most \(2^d\) roots. The binary and base-field
dimensions here agree by the same cyclic annihilator
argument. The product over that binary span gives the
matching additive polynomial, with coefficients fixed
by the group.

## Projected pairs in the difference basis

Apply \(U^{s+2}\) to the earlier paired formula. The masks
\(E_j(t^{4q})\) pull through to \(E_j(t)=R_{H-1,\pm(2j+1)}(t)\)
where the sign is one modulo four. They belong to \(L_s\).
At address \(0\le A<W\), write \(a=\min(A,W-A)\).
For \(0\le j<W/2\) the bracket becomes
\[
 [j\ge a] C'+J_{(A+j)\bmod W}+J_{(A-1-j)\bmod W}
             =\sum_{i=A-1-j}^{A-1+j} Z_i .                 \tag{1}
\]
The endpoints of the telescoping sum cross precisely
one boundary if \(j\ge a\), and none otherwise.
These nested odd intervals are independent over \(L_s\)
because each strictly enlarges the support. Define
\(V_d=\sum_{j=d}^{W/2-1}E_j(t)\) for \(0\le d\le W/2\).
Consequently
\[
 F_A=U^{2s+2}(DR_{h,1+4qA})
    =\sum_{i\bmod W} V_{\operatorname{dist}_W(i,A-1)} Z_i .      \tag{2}
\]
Here the distance is shortest cyclic distance. The orders
of \(E_j\) are the strictly increasing triangular numbers
\(j(j+1)/2\). Exactly \(W-1\) coordinates in (2) are
nonzero, omitting the point opposite \(A-1\).
The \(F_A\) form a second normal basis since they rotate
and their trace is \(C'\sum_j(2j+1)E_j=C'\).

### Factoring the rotation

Let \(T\) shift \(Z_i\) to \(Z_{i+1}\). Then (2) reads
\(F_A=G(T)Z_{A-1}\), where
\[
 G(T)=\sum_{j=0}^{W/2-1} E_j(t)\sum_{k=-j}^{j}T^k
     =\prod_{n\ge1}\left(1+(T+T^{-1})
                  \frac{t^n}{(1+t^n)^2}\right)\pmod{T^W-1}.
\]
To prove this, first use an indeterminate \(T\). Multiply
\(\sum_{j\ge0} t^{j(j+1)/2}\sum_{k=-j}^{j}T^k\)
by \(1+T\). The result is the bilateral theta series
\(\sum_{m\in\mathbb Z}t^{m(m-1)/2}T^m\).
Jacobi's triple product gives
\((1+T)\prod_{n\ge1}(1+t^n)(1+Tt^n)(1+T^{-1}t^n)\).
Cancel \(1+T\) **before** cyclic reduction. Setting
\(T=1\) now gives \(L(t)=\prod_{n\ge1}(1+t^n)^3\).
Divide by \(L(t)\) and reduce. The interval sum is periodic
in \(j\) modulo \(W\), since growing by \(W\) adds two
complete cycles. Indices \(j,W-1-j\) give the same sum
because their intervals together cover two cycles.
This yields the displayed masks and factorization.

For \(W>2\), \(G-1\) has exact \(1+T\) order two since
\(T+T^{-1}=(1+T)^2/T\) and its linear coefficient in
the product starts with \(t\). Since \(T^W-1=(1+T)^W\),
successive squaring gives exact convolution order \(W/2\).
At \(W=2\), \(G=1\).

## Replay and price

The [small replay](quadratic_line_radius_strip_singular_grid_cmcartier.py)
checked 82 one-sided sections, 394 intervals and 82 parent
prefixes through degree 64, including 40 odd final bits
by direct integer counts. Of these, the fresh levels
\(s=4,5\) gave 60 sides, 340 intervals and 28 odd parents.
Dropping the correction changed every parent prefix and
40 final bits. Omitting the wrap changed 67 prefixes and
34 final bits. All 13 nonzero-trace windows reached both
full binary ranks in that precision. The zero-trace control
reached neither. Independent direct triangular ratios gave
absolute ranks \(9,17,19,35\) through degree 128 on
\(16,32,32,64\) conjugates. The product kernels agreed
through degree 128 at widths \(2,4,8,16,32\) with orders
\(1,2,4,8,16\). Dropping even factors failed at every
width greater than two.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmcartier.py
~~~

The initial replay used .86 M4 CPU and .93 wall seconds.
The separate kernel check added .03 CPU and .05 wall.
Total **.89 M4 CPU seconds**, .98 summed wall, peak RSS
19,398,656 bytes. These are algebra checks on overlapping
small inputs. No ranking, training or prime enrichment
was measured.

At the production \(K=s+r=166096422,\ s=166094307\),
the root lags \(22,21,20\) give \(H=2090,2091,2092\).
Explicit use of (2) entails \(2^H-1\) nonzero coordinates
per parent. The product makes the transformation implicit,
but there is still no price for extracting
\([t^{4^{r-1}}]F_A\).
The rank concerns whole functions. A next test is to
propagate sections of the factored rotation and the
difference vector jointly, seeking a way to obtain that
single coefficient without expanding either vector.
