# Binary sections of the projective line trace

## Protocol · 2026-12-18

Use the exact [projective theta sum](quadratic_line_theta.md)
at the same accepted starts. The coefficient index has
110,730,950 low ones. Test whether these bits leave a
small linear representation, including carries in the
actual input theta series. Keep the sieve, label queries,
recovery, proof and independent replay costs of the
[one-layer family](quadratic_single.md). No fresh prime
holdout, large wheel, GPU or target-size powers.

1. Set \(b=e^4,\ w=yb,\ z=(y+b)^4\). Test the
   prime-researcher proposal to write
   \(\Phi_n=xw^2\Psi_n^2\). For \(t^2=xt+xw\)
   take the constant coordinate of
   \(z\Psi_n(w+t,w+x+t,z)\) in the basis \(1,t\).
   Compare with the expanded trace through depth four,
   with the \(x=b=1,\ y=T\) polynomial and with a
   negative control that substitutes zero for \(t\).
   Test whether bounded-degree, fixed-order Frobenius-linear
   recurrences can continue to hold at large depths.
   Charge both coordinates in products.
2. Use \(M\) a power of two. Write each three-variable
   exponent as \(l+Mh\), with \(0\le l_i<M\). Evaluate
   all low factors at the three actual series and
   retain the \(M-1\) section, combining **all** terms
   with the same \(h\). Record rank over the binary field
   of these section series, and compare with the rank
   of the formal residue-by-tail matrix. Substitute the
   high factors too and compare against the original
   trace including truncation, carries and cancellations.
   Use depths zero through four, small odd moduli
   \(1,3,5,7\), all projective directions and
   \(M=8,16,32,64\). Include empty levels. Recover the
   original 526 small slot parities through the section
   path. Measure setup, evaluation and recovery.
3. Try to prove an exponential lower bound on intermediate
   rank for \(M=2^{1000000}\) on at least one admissible
   direction in every block. Use a physical metric near
   \(\left(\begin{smallmatrix}1&-\gamma\\-\gamma&16+\gamma^2\end{smallmatrix}\right)\),
   \(\gamma=\sqrt[3]2-1\). Perturb the exposed pair
   construction to hit the correct residue modulo \(M\)
   while varying the exponent residues. Check the small
   arithmetic of the projection, the metric bound and
   determinant examples separately. Distinguish a lower
   bound before high specialization from one after
   contraction to a single bit. A compact nonlinear
   algorithm and a joint treatment of odd lines would
   require separate tests.

### Strengthening before the metric controls

The first small contractions passed. The prime-researcher
review suggests using **all** even ratios \(\eta\bmod M\)
by varying the second component of a primitive vector.
Check both the initial \(M=2^{1000000}\) and the sharper
\(M=2^{2000000}\) with tolerance \(2^{-18}M^{-3}\).
Verify the exact arithmetic at \(M=8,16,32,64,128,256\)
on synthetic odd moduli of a few hundred bits and
determinants with both exponent parities. Test every even
ratio, CRT congruence, positivity, equality of the
exposing determinant and separation of the leading low
orders. Use scaled integers for the real comparisons.
Check the Frobenius-linear coefficient bound separately.

## One quadratic remainder instead of two child evaluations

Write the three inputs as \(x,y,b=e^4\), so the third
variable now has the same metric convention as the first
two. Throughout this note \(\Phi_n\) uses these variables.
Put \(w=yb,\ z=(y+b)^4\). The normalized trace is
\[
 \Phi_n=xw^2\Psi_n^2,\qquad \Psi_0=1.
\]
Use the ring with \(t^2=xt+xw\), and set
\(u=w+t,\ v=w+x+t\). These have sum \(x\) and product
\(w^2\). Write \(\pi(A+Bt)=A\) in the free basis \(1,t\).
The prime-researcher recurrence is
\[
 \Psi_{n+1}=z\,\pi\big(\Psi_n(u,v,z)\big).
\]
Indeed if \(f=\Psi_n(u,v,z)=A+Bt\), its conjugate
\(\bar f\) interchanges \(u,v\) by adding \(x\) to \(t\).
Then \(v f^2+u\bar f^2=xA^2\) since
\(vt^2+u(t+x)^2=0\). Factoring \(w^2 z^2\) from the
two child terms proves the formula without division.

A product needs the correction
\(\pi(fg)=A_f A_g+xw B_f B_g\).
For example
\[
 \Psi_1=z,\qquad
 \Psi_2=z\big((x+w+z)^4+x^3w+x^2w^2\big).
\]
At \(x=b=1,\ y=T\), substituting \(t=0\) before reduction
misses \((1+T^4)(T+T^2)\) in \(\Psi_2\).
The eight surviving powers of \(T\) in \(\Phi_2\)
are 4, 6, 10, 12, 14, 18, 34 and 42.
The replay computes constant coordinates of powers via
\(u^j=xu^{j-1}+w^2u^{j-2}\), and similarly for \(v\).
Nested quadratic algebras can still require many coordinates.

## No universal low-degree Frobenius-linear recurrence

Consider any finite nontrivial polynomial identity
\[
  \sum_{i,j\ge0} A_{ij}(x,y,b)\,\Phi_{n+i}^{2^j}=0
\]
with distinct pairs of indices after collecting terms.
Clear common rational denominators first and let \(d\)
be the maximum total degree of the resulting coefficients.
A prime-researcher argument gives the explicit bound
\[
 d\ \ge\ \frac{(K/16)^{1/3}-1}{36},\qquad
 K=2^{\lceil(n+i+1)/2\rceil},
\]
where \((i,j)\) is any participating pair minimizing
\(i+j\), and \(K\ge8\). In particular no fixed set of
rational coefficients works for all large \(n\). At the
minimum target depth \(n=55365471\) this requires
\(d>2^{9227572}\), using \(16\cdot37^3<2^{20}\).
The bound concerns universal identities. A single
specialized triple may obey more relations.

**Proof.** Substitute unsigned theta series of the three
parity classes \((1,0),(1,1),(0,1)\) on an abstract plane.
Index each series by the integer symmetric matrix \(vv^t\)
of a vector modulo sign, adding matrices in products.
At bounded trace there are finitely many contributing
vectors. Under the metric
\(\left(\begin{smallmatrix}1&-1/2\\-1/2&1\end{smallmatrix}\right)\)
the three shortest classes have squared length one,
each uniquely up to sign. Their rank-one matrices are
linearly independent. Thus a minimum-degree monomial
of \(A_{ij}\) has a surviving leading matrix \(H_0\)
with ordinary trace at most \(2d\). This also proves
injectivity of the substitution.

The [duplication identity](quadratic_line_theta.md)
works with these matrix exponents. Every supported
matrix in \(\Phi_{n+i}\) comes from
\(B=rr^t+2ss^t\), with \(r,s\) of parity \((1,0)\)
and \(|\det(r,s)|\) an odd multiple of \(D=2^{n+i+1}\).
In particular \(B_{11}\) is odd. This determinant
property applies after the theta substitution. Individual
formal monomials need not have it.

Put \(L=D/K,\ R=2^jD\). Use the exposed family
\(r=(a,L)^t,\ s=(a-K,L)^t\) for odd \(2K/3<a<K\).
Each such matrix occurs once modulo two, by the
dyadic isometry argument in the duplication proof.
Its metric \(G_a=DB^{-1}\) satisfies
\(I/6\prec G_a\prec3I\), since
\(\det(B/D)=2\) and
\(\operatorname{tr}(B/D)\le2K/L+3L/K\le11/2\).

For cancellation of \(2^j B+H_0\) some other contribution
\(2^{j'}B'+H\) must equal it. The trace in \(G_a\) is
at most \(2R+6d\). The trace-determinant inequality
bounds the weight of \(2^{j'}B'\) below by
\(2R\,2^{i'+j'-i-j}\) times its odd determinant multiplier.
When \(6d<2R\), equality of scales and multiplier one
are forced. Also \(\operatorname{tr}H\le36d\).
Otherwise \(d\ge R/3\) already suffices.

There are at most \((36d+1)^3\) positive semidefinite
integer matrices with this trace bound, since
\(|H_{12}|\le18d\). For each nonzero shift
\(\Delta=H_0-H\), the equation
\[
 \det(2^j B(a)+\Delta)=\det(2^j B(a))
\]
excludes at most two values of \(a\). Its quadratic
coefficient is \(3\cdot2^j\Delta_{22}\). If this
vanishes the linear coefficient is
\(-6\cdot2^j L\Delta_{12}\), and if both vanish the
constant is \(3\cdot2^j L^2\Delta_{11}\).
For zero shift, odd first entries force \(j=j'\),
then \(i=i'\) and the surviving term is the same one.
The at least \(K/8\) choices of \(a\) must therefore
fit among at most \(2(36d+1)^3\) roots. This proves
the degree bound independently of the number of shifts.

For \(\Psi\), square any proposed relation and multiply
by \((xw^2)^{2^{j_{\max}}}\). Its translated degree is at
most \(2d+5\cdot2^{j_{\max}}\). The same fixed-order
obstruction follows. Large degrees alone give no
comparable lower bound for nonlinear circuits with
cheap squaring.

## What survives a section at the actual input

For \(M\) a power of two, let
\(\mathcal C_{M-1}\sum a_i q^i=\sum_{j\ge0}a_{Mj+M-1}q^j\).
Write \(F=(x(q),y(q),b(q))\) for the physical series on
one odd line. Split the polynomial into exponent triples
\(l+Mh\) with \(0\le l_i<M\), using coefficients
\(c_{lh}\in\mathbb F_2\). Define
\[
 U_h(q)=\mathcal C_{M-1}\left(\sum_l c_{lh}F^l\right),
 \qquad
 \mathcal C_{M-1}\Phi_n(F)=\sum_h U_h(q) F^h .
\]
The second equality uses Frobenius. The full low product
is sectioned, so carries into the high index are included.

**Rank statement.** For \(M=2^{2000000}\), on at least
one locally possible odd direction of every accepted
block, the series \(U_h(q)\) have binary linear rank at
least **\(M/2=2^{1999999}\)**. The result also holds at
\(M=2^{1000000}\). One can omit in each column all degrees
above \(\lfloor A/M\rfloor-\operatorname{ord}_q(F^h)\)
and retain the bound. Equivalently a representation of
\(\sum_h U_h(q)X^h\) as \(\sum_i V_i(q)W_i(X)\), with
binary coefficients and three formal high variables,
requires at least that many summands. This is an
intermediate constraint. Further fixed bits, specialization
of \(X\), or summing over odd directions can cause
additional cancellations.

### A common ordering of low powers

Use the three shortest-vector representatives in a basis
\(g,h_0\) as in the [odd line construction](quadratic_line_theta.md).
For a positive definite metric \(G\) with
\(0<-G_{12}<\min(G_{11},G_{22})\) they are uniquely
\(g,g+h_0,h_0\) up to sign. The weight of a monomial
with exponents \(p\) is \(\operatorname{tr}(G H(p))\), with
\[
 H(p)=\begin{pmatrix}p_1+p_2&p_2\\p_2&p_2+p_3\end{pmatrix}.
\]
Let \(\gamma=\sqrt[3]2-1,\ \delta=2^{-18}M^{-3}\) and
\[
 G_*=\begin{pmatrix}1&-\gamma\\-\gamma&16+\gamma^2\end{pmatrix}.
\]
All metrics within \(\delta\) entrywise of \(G_*\) give
the same strict order on distinct low triples. For
difference \((u,v,w)\) the weight at the center is
\[
 P(\gamma)=u+17v+16w-2v\gamma+(v+w)\gamma^2 .
\]
It is nonzero by the cubic degree and has nonzero
integer norm. Both conjugate values have magnitude below
\(64M\), since every conjugate of \(\gamma\) has magnitude
less than three. Thus \(|P(\gamma)|\ge1/(4096M^2)\).
A perturbation changes the weight by at most \(6M\delta\).

### Placing the physical line

Write \(Z/2=2^k m\) as before, with \(m\) odd. We have
\(m>2^{24140073}\). Choose \(a_0=1\bmod4\) of the form
\(\sqrt m+t\), \(m^{1/4}<t<2m^{1/4}\). Use
\(g=(a_0,2),\ R_0=a_0^2+4\) and
\(h_0=(2a_0j-2m,4j)\). The determinant is \(4m\).
The identity
\[
 a_0+\frac{ma_0}{R_0}
 =2\sqrt m+\frac{t^2}{a_0}-\frac{4m}{a_0R_0}
\]
differs from \(2\sqrt m+t^2/\sqrt m\) by less than
\(12m^{-1/4}\). Center a subinterval on a value
\(N+\gamma/2\) of the latter expression with \(N\)
integral and \(3/2\le t^2/\sqrt m\le5/2\).
Allow error \(\delta/64\) in that expression. Its
derivative is at most \(4m^{-1/4}\), so the progression
contains more than \(m^{1/4}/(2^{40}M^3)>2^{15000}\)
choices. The previous order-511 Bonferroni bound gives
one with \((R_0,m)=1\). Put \(j=N-a_0\).
Then \(R_0/m=1+O(m^{-1/4})\), with error below
\(6m^{-1/4}\), and
\(g\cdot h_0=2R_0(j-ma_0/R_0)\). These give first and
off-diagonal errors below \(\delta/16\) relative to
the desired entries after dividing by \(m\).
For the last entry use
\(|h_0|^2/m=(16+(g\cdot h_0/m)^2)/(R_0/m)\)
and the sharper first-entry error \(6m^{-1/4}\).
Thus the physical Gram matrix \(G_{\rm phys}\) divided
by \(m\) is within \(\delta\) of \(G_*\). The direction
through \(g\) is nonisotropic at every odd factor.
The basis gives exactly the required three classes
because \(g_2-2g_1=0\bmod8,\ h_{0,2}-2h_{0,1}=4\bmod8\).

### Exposing every even ratio

Use \(n=k-3,\ D=2^{n+1}\). Write
\(P=2^{\lfloor(n+1)/4\rfloor},\
 K=\sqrt{6\sqrt2 D},\ L=D/K\) locally in this construction.
The real vectors \(r_*=(2K/3+\gamma L,L)^t\) and
\(s_*=r_*-(K,0)^t\) have determinant \(D\).
For \(B_*=r_*r_*^t+2s_*s_*^t\) one has
\(4\sqrt2 D B_*^{-1}=G_*\).

For each even \(\eta\bmod M\) choose \(v_2\) the power
of two exactly dividing its nonzero representative,
or \(M\) at zero. Take \(v_1\) odd within \(M\) of
\(K/P\) satisfying \(\eta v_1=v_2\bmod M\). This is
possible by inversion after removing \(v_2\) at nonzero
ratios. Then \((v_1,v_2)=1\). Set
\[
 U=G_{\rm phys}[(1,\eta)^t]\equiv5\bmod8 .
\]
Here \(G[v]=v^tGv\), and the congruence follows from
\(R_0=5\bmod8\), even dot product and \(4\mid|h_0|^2\).
Since \(-1/(3U)=1\bmod8\), take an odd root of
\(3U r_1^2=-1\bmod M\). Simultaneously impose
\(v_2r_1=-D/P\bmod v_1\) by CRT. Choose \(r_1\) within
\(Mv_1\) of the desired first coordinate, then set
\[
 r_2=(D/P+v_2r_1)/v_1,\qquad s=r-Pv .
\]
Both rows have parity \((1,0)\), and
\(\det(r,s)=D\). Also \(s=r\bmod M,\ r_2=\eta r_1\bmod M\).
Consequently \(B=rr^t+2ss^t\) satisfies
\[
 \operatorname{tr}(G_{\rm phys}B)=-1\bmod M,\qquad
 B_{12}/B_{11}=\eta\bmod M .
\]

For quantitative control write \(d=D^{1/4}\).
Then \(d/2<P\le d,\ 2d^2<K<3d^2\) and
\(d<v_1<7d\). The first coordinate error is below
\(7Md\). In the second use
\(r_2-L=(v_2r_1+(K/P-v_1)L)/v_1\), giving error
below \(5Md\). Both errors for \(s\) are below \(8Md\).
Hence every entry of \(B-B_*\) has magnitude below
\(256Md^3\). Since \(\det B=2D^2\), the exposing
metric \(G_i=4\sqrt2 D B^{-1}\) differs from \(G_*\)
by less than \(1024M/d<\delta\). The last inequality
uses \(\lfloor55365472/4\rfloor-4\log_2 M>60\).

### Why the full low column keeps the leading order

For \(G_i\) the pair \(r,s\) has minimum weight among
all pairs in the matrix theta sum, with equality only
at matrix \(B\), by the trace-determinant inequality.
The dyadic isometry argument gives a unique pair there
up to the two signs. The metric belongs to the strict
shortest-vector cone, so the exposed exponent
\(p=(B_{11}-B_{12},B_{12},B_{22}-B_{12})\) occurs.
Moreover every supported monomial has weight at least
that of \(p\) at \(G_i\). To see this last assertion,
perturb the metric generically within the cone. The
least monomial has a unique leading term by independence
of the three shortest matrices. Its weight must be at
least the determinant lower bound for the theta sum.
Pass to the limit at \(G_i\).

In the column \(h=\lfloor p/M\rfloor\) only the low
triple varies. Thus \(p\bmod M\) is uniquely least in
this column, both at \(G_i\) and at \(G_{\rm phys}\).
Its leading order is \(-1\bmod M\), so the section
retains it. Different ratios give different low triples
because \(H(p)=B\) and \(B_{11}\) is odd. They also
give different columns by uniqueness of the least
low term. Their leading orders are distinct, proving
linear independence. Finally
\(\operatorname{tr}(G_{\rm phys} B)<16mD=2Z<A\)
by the two metric bounds and
\(\operatorname{tr}(G_i B)=8\sqrt2 D\). Thus even
truncation by the high factor's order keeps each of
these witnesses. The argument does not assume they
contribute to the final single coefficient.

## Measurements

Run [quadratic_trace_sections.py](quadratic_trace_sections.py)
on one low-priority M4 thread.

~~~sh
/usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_trace_sections.py
~~~

The normalized projection matched the original polynomials
of sizes 1, 2, 12, 138 and 2,914 through depth four
in 0.002523 CPU seconds. At depth four the formal ranks
for \(M=8,16,32,64\) were 4, 16, 39 and 22. The maximum
ranks after low specialization on the 19 tested directions
through degree 1,023 were 4, 16, 31 and 16. All 380
contractions matched direct specialization. Of 58,520
columns, 47,599 had nonzero low series. Of the 150 zero
outputs, 101 retained positive intermediate rank. This
includes truncation by high factors. The comparison used
0.390422 CPU seconds.

At \(M=8\), 21 levels, 206 directions and 319 XORs
recovered all 526 original slots in 252 blocks, including
209 odd slots. Additional formal setup including depth
five took 0.060452 CPU seconds, the 18,835-column
calculation with ranks took 0.267965, recovery 0.000150
and the direct square-pair check 0.003520. The earlier
three-series evaluation used 0.062777 seconds in its
own replay. These small timings include different checks.

The 1,008 CRT placements used odd moduli \(2^{320}+1\)
and \(2^{336}+3\), \(D=2^{288},2^{289}\), and every
even ratio at the six small powers of two. All prescribed
orders, determinant and separation checks passed in
0.008825 CPU seconds. These synthetic controls exercise
the arithmetic. The target statement follows from the
bounds, with independent prime-researcher reviews of
the metric construction and recurrence. The full run
used 0.96 CPU seconds, 1.08 wall seconds and 67,026,944
bytes peak. The initial contraction pilot was extra.

The [selection and proof budget](quadratic_reverse.md)
still requires a way to evaluate the fully contracted
answer and generate the inputs at target scale. No
speedup accrues from the linear rank bound.



