# Pure dilation and dyadic children for an exact square row

## Claim and scope · 2026-12-19

In the [complete-coset construction](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarycomplete.md)
replace the two random affine coefficients by a single multiplier
of \(4i+1\). Use a fresh center in each group with **the same
fixed CRT class**. Force a further factor \(2^{12000000}\)
in the multiplier. The complete root is now a product of two
Euler powers. After extracting the common scale every child is a
single coset modulo a power of two. The following pair calculation
justifies the independent-group schedule under Dirichlet GRH.
The two positions in the pair share both the center and the
multiplier. An upper estimate for their joint prime probability
is needed even though they are different inputs.

The argument uses the [explicit cyclotomic GRH estimate](quadratic_line_radius_strip_grh.md),
the [finite wheel enclosure](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryanchor.py)
and the ordinary parity marker. It needs no conjecture on prime
tuples. The resulting high coefficient still needs an evaluator.

## Fixed class, two independent indices per group

Let
\[
\begin{gathered}
 X=2^{332981292},\quad D=2^{111490646},\quad
 Z=X/D,\quad R_0=\sqrt Z,\quad H=3R_0/16,\quad A_0=6DH^2,\\
 e_0=12000000,\quad F=2^{e_0},\quad R=R_0/F,\quad
 B=2^{23},\quad M=\prod_{5\le p\le B}p,\quad
 L=6DF^2 M,\quad T=R^2/M,\\
 G=2^{\lfloor\log_2(T/2^{44})\rfloor},\qquad
 Y=2^{\lfloor\log_2(R/(2^{251} M))\rfloor}.
\end{gathered}
\]
Here and below products indexed by \(p\) are over primes.
Use \(M<2^{12349271}\) from the [wheel count](quadratic_line_radius_strip_short_center.md).
In particular
\[
 T>2^{185141375},\quad G>T/2^{45},\quad
 Y>R/(2^{252}M)>2^{86395800},\qquad
 28.39506469<Q=L/\varphi(L)<28.39506470.
\]

Choose one class \(A_*\bmod L\) by CRT with
\[
 A_*=5D-1\bmod 6DF^2,\qquad
               (6DA_*\mid p)=-1\quad (p\mid M).              \tag{1}
\]
Take its first lift at least \(A_0\). These choices can be
deterministic. Any of the \((p-1)/2\) permitted classes works
at each \(p\). Thus one may also sample them with the capped
small-prime procedure of the [original construction](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryproofshift.md).
All estimates are uniform in the resulting choices.

For each group \(n=2^j\), \(j=22,21,20,19,18\), draw independent
integers \(0\le k<G\), \(0\le t<Y\), uniformly and afresh.
Define
\[
\begin{aligned}
 A&=A_*+Lk,\qquad w_*=H/(2nF)+1,\qquad w=w_*+2Mt,\qquad b=Fw,\\
 d_i&=(4i+1)^2,\qquad
 N_i=A-6Db^2 d_i,\qquad -n/2\le i<n/2 .
\end{aligned}                                                   \tag{2}
\]
The chosen \(w_*\) is odd. Since \(LG\le 6X/2^{44}\),
\(A_0\le A<A_0+X/2^{40}\). For \(U=R_0/2^{250}\),
\[
 H/(2n)<b<H/(2n)+2U,\qquad
              H\le\sqrt{A/(6D)}<H(1+2^{-37}).
\]
The selected indices have \(|4i+1|\le2n-1\), the exterior
indices have \(|4i+1|\ge2n+1\), and \(4nU<H/(8n)\).
It follows that **exactly** the indices in (2) satisfy
\(6Db^2 d_i<A\). On the interior,
\[
 |(4i+1)b|<H(1-3/(8n)),\qquad
         X/2^{26}< A_0/(2n)<N_i<X/4.
\]
Every label has at least 100 million digits, is a unit
modulo \(L\) and is \(7\bmod24,\ D-1\bmod2D\).
Indeed the shift need not have odd square root because
\(24\mid6D\) and \(2D\mid6D\). The wheel follows from
\(6DN_i=6DA-(6Db(4i+1))^2\) and (1). The absolute roots
are all distinct, since \(4i+1\) and \(-4i'-1\) have
different residues modulo four.

## First moment and pair reduction

For fixed \(t,i\), varying \(k\) gives \(G\) consecutive
points of a reduced progression of step \(L\). Apply the
cyclotomic estimate at the two endpoints, allowing one extra
step at the lower end. Both endpoints exceed \(X/2^{27}\).
The unweighted prime probability is at least
\[
                Q/\log X - 2^{90}\sqrt X/G
                      > Q/\log X-2^{-1000}.                 \tag{3}
\]
The logarithms of the endpoints and modulus are below \(2^{28}\).
In particular at every fixed \(t,i\) more than \(2^{185141300}\)
distinct prime inputs occur among the possible centers, before
the distance cut.

For distinct positions \(i,j\) put \(\delta=d_i-d_j\). Then
\[
 \delta=8(i-j)(2(i+j)+1),\qquad 0<|\delta|<2^{46},\qquad
                     p\mid\delta\ \Longrightarrow\ p\mid L.  \tag{4}
\]
Indeed \(|i-j|<n\), \(|2(i+j)+1|<2n\le B\).
With
\[
 C_i=A_*-6DF^2 w_*^2 d_i,\qquad
 h(t)=(w^2-w_*^2)/M=4w_*t+4Mt^2,\qquad
 J=\lfloor T/2^{200}\rfloor,
\]
one has \(N_i=C_i+L(k-d_i h(t))\). Here \(w,w_*<R\)
and \(w-w_*<R/2^{250}\) up to the permitted weak endpoint,
so \(0\le d_i h(t)<2^{-203}T\le J\). Enlarge the index
range for each prime to \([-J,G)\), keeping the same
progression and charging \(J/G<2^{-155}\).
The enlarged inputs all lie in \((X/2^{27},X)\).

Write \(\mathrm e(u)=\exp(2\pi\mathrm i u)\), and form
\[
 S_i(\alpha)=\sum_{\substack{-J\le l<G\\ C_i+Ll\ {\rm prime}}}
    \log(C_i+Ll)\,\mathrm e(l\alpha),\qquad
 W(\alpha)=\sum_{0\le t<Y}\mathrm e(\delta h(t)\alpha).
\]
Each original ordered prime pair, weighted by the product of
its logs, is counted in
\[
             \int_0^1 S_i(\alpha)\overline{S_j(\alpha)}
                                           W(\alpha)\,d\alpha. \tag{5}
\]
In fact \(l_i-l_j+\delta h(t)=0\) and the enlargement
only introduces extra nonnegative terms. There is no pair
independence in this reduction.

## Minor arcs

Set \(P=2^{12400000}\) and \(T_1=2^{\lfloor\log_2 T\rfloor}\).
Use reduced major intervals \(a/q+\beta\) on the unit circle,
\(q\le P,\ |\beta|\le P/(qT_1)\), disjoint by \(2P^2<T_1\).
On the complement Dirichlet approximation gives
\(P<q\le T_1/P\) and \(|\alpha-a/q|\le1/q^2\).
Put \(C=8|\delta|M<2^{49}M\).
One differencing step as in the [square estimate](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarycircle.md)
gives
\[
 |W|^2
 \le Y+2\sum_{s=1}^{Y-1}\min(Y,1/(2\|Cs\alpha\|))
 \le 2^{40}(Y+q+CY^2/q+CY).
\]
For the second inequality enlarge to consecutive indices
through \(CY\). Each block of length \(\lfloor q/2\rfloor\)
has spacing at least \(1/(2q)\). Its sum is at most
\(4Y+4q(1+\log q)\), and there are at most \(1+3CY/q\)
blocks. Since
\[
 q/Y^2<2^{504}M/P<2^{-50225},\qquad C/q<2^{49}M/P,\qquad
 C/Y<2^{-74000000},
\]
we have \(|W|<2^{-25000}Y\) off the major intervals.
By Parseval \(\int|S_i|^2<2^{60}G\) and likewise for \(j\).
The absolute contribution to (5) on this complement is
less than \(2^{-24940}GY\).

## Major intervals and the exact local cancellation

For \(v=T_1|\beta|\), write
\[
\begin{aligned}
 V(\beta)&=\int_{-J}^{G}\mathrm e(x\beta)\,dx,&
 I(\beta)&=\int_0^Y\mathrm e(\delta h(x)\beta)\,dx,\\
 B_i(a,q)&=Q\frac{\mu(q)}{\varphi(q)}
              \mathrm e(-a\overline L C_i/q),&
 H(a,q)&=q^{-1}\sum_{t\bmod q}\mathrm e(a\delta h(t)/q).
\end{aligned}
\]
Use \(B_i=0\) for \((q,L)>1\), the inverse \(\overline L\)
otherwise, and phase one at \(q=1\). Put \(E_i=S_i-B_iV\)
on the arcs. For each \(l\bmod q\), apply the cyclotomic
estimate in modulus \(Lq\), as in the
[affine prime estimate](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryproofshift.md).
The log-weighted count through any partial interval of length
\(x\) differs from
\[
         [(C_i+Ll,Lq)=1]\, Lx/\varphi(Lq)
\]
by less than \(2^{90}\sqrt X\). This includes endpoint
rounding and the possible primes dividing \(Lq\).
Here \(\log(Lq)<2^{28}\), and every endpoint lies in
\((X/2^{27},X)\) with room for the adjacent step.
The finite additive transform of this density is \(B_i\).
For \(p\mid(q,L)\) the indicator has period \(q/p\), so
its transform vanishes on reduced numerators. Otherwise
change variables to \(C_i+Ll\bmod q\) and use the
Ramanujan sum on units. Partial summation costs at most
\(1+2\pi (G+J)|\beta|\le8(1+v)\).
Orthogonality over all numerators then restriction to
reduced ones gives
\[
         \sum_{(a,q)=1}|E_i(a/q+\beta)|^2
                         \le 2^{200}Xq^2(1+v)^2 .
\]
Integrate with \(0\le v\le P/q\), counting both signs.
As \(\sum_{q\le P}1/q\le1+\log P<2^{24}\),
\[
 \int_{\rm major}|E_i|^2
       <2^{240}XP^3/T < 2^{-101000}G .                       \tag{6}
\]
The last comparison uses \(G>T/2^{45}\) and
\(2\log_2 T-\log_2 X-3\log_2 P>101458\).
With \(|W|\le Y\), Cauchy and the Parseval bound for each
\(S_i\) show that replacing both prime sums by their major
terms costs less than \(2^{-50460}GY\) in (5).

Period summation and monotonicity of \(\delta h(x)\) give
\[
      |W(a/q+\beta)-H(a,q)I(\beta)|
                    \le2^8 q(1+v)\le2^{9}P .
\]
Indeed the periodic discrepancy of the rational phase is
at most \(2q\) and \(|\delta| h(Y)<T_1\). Since
\(Y>2^{86395800}\), (6) and Parseval put the resulting
error below \(2^{-70000000}GY\).

For \(q>1\) only squarefree \(q\) coprime to \(L\) can
contribute to the remaining main term. All intervals for
one denominator have the same \(\beta\) range. The sum
of the arithmetic factors at this denominator is
\[
 \sum_{(a,q)=1} B_i(a,q)\overline{B_j(a,q)} H(a,q)
  =\frac{Q^2}{\varphi(q)^2}\frac1q
        \sum_{t\bmod q} c_q\big(\delta\overline M
                                           (w_*+2Mt)^2\big),
                                                               \tag{7}
\]
where \(c_q\) is the Ramanujan sum. This follows from
\(\delta h(t)-\overline L(C_i-C_j)
 =\delta\overline M(w_*+2Mt)^2\bmod q\).
By (4), at each \(p\mid q\) the argument vanishes at
exactly one residue and is nonzero at the other \(p-1\).
Thus its local sum is \((p-1)-(p-1)=0\). CRT proves
that **every** expression (7) is zero.

At \(q=1\), use \(|I|\le Y\) and the real-line Plancherel
identity \(\int_{\mathbb R}|V|^2=G+J\). This contributes
at most \(Q^2Y(G+J)\) in absolute value. There is no
singular-series truncation or unproved tail. Combining the
errors, dividing by \(GY\) and removing the prime weights,
\[
      \Pr(N_i,N_j\text{ both prime})
              \le (1+2^{-150})
                  \left(\frac Q{\log(X/2^{27})}\right)^2 .   \tag{8}
\]

## Proof distance, false marks and success accounting

For each fixed \(t,i\), \(c=(N_i+1)/D\) runs in one
progression of stride \(6F^2 M\). A failed
[trace-four distance condition](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelcount.md)
requires \(c=uD+v\), with \(0\le u\le X/D^2+1\)
and \(|v|\le2X/D^2\). Count the permitted \(v\)'s for
each \(u\) before dividing by \(G\). The failure probability
over fewer than \(2^{23}\) visits is at most
\[
 \frac{2^{23}}G (X/D^2+2)
             \left(1+\frac{4X}{6D^2F^2M}\right)
                      < 2^{-1400000}.
\]
Indeed \(F^2M<2^{36349271}\), \(X/D^2=2^{110000000}\)
and \(G>Z/(2^{45}F^2M)\). Counting every possible \(v\)
without its progression would lose the required saving.

Any [ordinary false mark](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelearlypool.md)
has \(N_i=p u^2\) for a prime \(p\) and \(u>B\), with
\((u,L)=1\). At fixed \(t,i\), the possible primes for
\(u\le2^{1000000}\) belong to one reduced class modulo
\(L\) on an interval of length \(LG/u^2\). As in the
original false-mark proof, the resulting probability per
\(u\) is at most
\[
   \frac{Q}{u^2\log(X/(2^{27}u^2))}
      +\frac{2^{90}\sqrt X}{uG}
   < \frac{1.3\cdot10^{-7}}{u^2}
      +\frac{2^{90}\sqrt X}{uG}.
\]
The sum of the second terms is below \(2^{-18000000}\).
For larger \(u\) count every multiple of \(u^2\) at cost
at most \(2^{-1000000}+\sqrt X/G\) in total. Since
\(\sum_{u>B}u^{-2}\le1/B\), fewer than \(2^{23}\)
visits cost below \(2\cdot10^{-7}\). For \(w_{\rm old}\)
prior discoveries the additional union bound is
\(2^{23}w_{\rm old}/G\). These statements use no
independence among visits.

For instance (3) and (8) allow
\(a=1.229\cdot10^{-7}\), \(b_+=1.231\cdot10^{-7}\).
For \(W_n\) prime visits the pointwise lower
\([W_n\ {\rm odd}]\ge W_n-2\binom{W_n}2\) yields
\[
 f_n=n a-2\binom n2 b_+^2,\qquad
 \Pr(\text{some odd prime group})\ge
                1-\prod_{j=18}^{22}(1-f_{2^j}).
\]
The independent \(k,t\) for each group permit this product
even after fixing the CRT class. There is no exceptional
center debit. Deduct the false marks, distance, previous
discoveries, sampling, reader and execution losses separately.
The [group pricing](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryanchor.md)
with the earlier .000003 loss is conservative here.

## Complete dyadic reads

Let \(\mathcal X(q)=q\prod_{m\ge1}(1+q^{24m})\) in
\(\mathbb F_2[[q]]\). At depth \(h\) and residue
\(c\bmod 2^h\), request
\[
 [q^A]\,\mathcal X(q)^7
       \sum_{s\in\mathbb Z}
          q^{6Db^2(4c+1+2^{h+2}s)^2}.                        \tag{9}
\]
The height bound selects (2) exactly. At the root the map
\(s\mapsto |4s+1|\) visits every positive odd integer once.
By Jacobi's identity the root simplifies to
\[
           [q^A]\,\mathcal X(q)^7
                    \mathcal X(q^{2DF^2w^2})^3 .             \tag{10}
\]
Each deeper coset has pure dyadic modulus in the unscaled
variable, and the same dilation \(6Db^2\) throughout its
group. At odd parents one child answer determines which
child is odd. After \(j\) descents the unique signed index
in (2) is determined. Query groups from largest to smallest,
stopping at the first odd root. This takes at most 23
answers. Every group uses exactly \(\log_2 G+\log_2 Y\)
uniform bits beyond the shared fixed CRT class.

The remaining cost is evaluating (9) and (10), including
reliable acquisition, retries, reconstruction, the trace-four
proof and its independent replay. The large odd part \(w^2\)
of the dilation is explicit. The probability calculation
alone gives no speedup for obtaining the coefficients. This
derivation ran no arithmetic jobs, trained no predictor and
generated no target labels.
