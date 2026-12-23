# Averaging the center and the first multiplier over their classes

## Conditional result · 2026-12-19

Keep the [pure dilation sampler](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarypure.md)
and [small major arcs](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryweyl.md).
Vary the dyadic lift of the center in every group. Also sample
the allowed wheel residues of the center and the multiplier.
Use Dirichlet GRH through the [simultaneous character estimate](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarycharacter.md).
The first and second moment bounds of the [smaller wheel plan](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarythin.md)
then apply at the larger exponents below. The cost of evaluating
the resulting series is still open.

The first change allows some individual center classes to have
large prime errors. The second spreads the shifted label of
each position over almost all residues of the wheel, even
though the center itself uses a small fraction of them. We
control each prime sum in mean square before bounding a joint
count by Cauchy. The two prime sums need no independence.

## Parameters

Use
\[
\begin{gathered}
 X=2^{332981292},\quad D=2^{111490646},\quad Z=X/D,\quad
 R_0=\sqrt Z,\quad H=3R_0/16,\quad A_0=6DH^2,\\
 M=\prod_{5\le p\le B}p,\quad m=\lceil\log_2 M\rceil,\quad
 Q=\prod_{p\le B}(1-1/p)^{-1},\\
 e_0=\left\lfloor(109960000-m)/2\right\rfloor,\quad
 F=2^{e_0},\quad R=R_0/F,\quad
 T=R^2/M,\quad L=6DF^2M,\\
 G=2^{\lfloor\log_2(T/2^{44})\rfloor},\qquad
 Y=2^{\lfloor\log_2(R/(2^{251}M))\rfloor},\qquad
 T_1=2^{\lfloor\log_2 T\rfloor},\quad P=2^{5504}.
\end{gathered}
\]
The [directed integer wheel calculation](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarythintest.py)
supplies \(m\). Since \(M>1\) is odd,
\(\log_2 G=221490602-2e_0-m\) and
\(\log_2 Y=110745072-e_0-m\).

| \(B\) | \(m\) | \(e_0\) | \(\log_2 G\) | \(\log_2 Y\) | Groups |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1,376,256 | 1,983,340 | 53,988,330 | 111,530,602 | 54,773,402 | 10 |
| \(2^{21}\) | 3,023,361 | 53,468,319 | 111,530,603 | 54,253,392 | 7 |
| \(2^{22}\) | 6,048,103 | 51,955,948 | 111,530,603 | 52,741,021 | 5 |
| \(2^{23}\) | 12,097,363 | 48,931,318 | 111,530,603 | 49,716,391 | 5 |

For each group of length \(n=2^j\), in decreasing order starting
at \(j=22\), make the following fresh independent draws.

* Let \(A_{\rm base}\) be the first lift at least \(A_0\) of
  a class modulo \(6DM\) with \(A_{\rm base}=5D-1\bmod6D\)
  and \((6D A_{\rm base}\mid p)=-1\) for each \(p\mid M\).
  Choose uniformly among the \((p-1)/2\) residues at each
  wheel prime, independently. Draw \(\rho\) uniformly in
  \([0,F^2)\). Put \(A_*=A_{\rm base}+6DM\rho\).
* Write \(w_0=H/(2nF)\), an even integer. Choose \(w_*\)
  uniformly among the integers coprime to \(2M\) in
  \((w_0,w_0+2M]\). This gives independent uniform unit
  classes modulo the wheel primes. In particular
  \(\gcd(M,w_*)=1\), as required for the Weyl split.
* Independently choose \(0\le k<G,\ 0\le t<Y\) uniformly.
  Put
  \[
  A=A_*+Lk,\quad w=w_*+2Mt,\quad
  d_i=(4i+1)^2,\quad N_i=A-6DF^2 w^2 d_i,\quad
                         -n/2\le i<n/2 .
  \]

Here \(A_*\in[A_0,A_0+L)\) and
\(0<w-w_0<2MY\le R/2^{250}\). The endpoint argument
of the small-arc proof retains exactly these \(n\) signed
positions in the complete unary series. All selected inputs
are in \((X/2^{26},X/4)\), units modulo \(L\), congruent
to \(7\bmod24\) and \(D-1\bmod2D\). The largest exterior
allowance in \(A\) is still \(X/2^{40}\). The row and
all its descendants have the same scale \(6DF^2w^2\).

For the small CRT draws a uniform \(\lceil\log_2 p\rceil\)-bit
word is accepted for the center on a prescribed set of size
\((p-1)/2\) and for the multiplier on the units. Either
acceptance probability exceeds \(1/5\). Capping at 512
attempts per draw across at most ten groups and two lists
of fewer than 565,000 primes costs below \(2^{-130}\).
The accepted conditional law is uniform and independent.
The remaining draws need exactly \(2e_0+\log_2 G+\log_2 Y\)
random bits per group. Charge also both prime lists, residue
tests, construction of \(M\), CRT, the lifts, full-size
arithmetic, and extraction and replay of all requested bits.

## The first moment and the supply of candidates

Fix the wheel class of the center, \(w_*,t,i\). The variable
\(\rho+F^2k\) is uniform on \([0,F^2G)\). Consequently each
position samples an ordinary progression of step \(6DM\)
and length
\[
                  G'=F^2G>Z/(2^{45}M)>2^{209000000}.
\]
The explicit cyclotomic GRH bound of the pure proof gives
\[
           \Pr(N_i\ {\rm prime})\ge Q/\log X-2^{-1000}.
                                                               \tag{1}
\]
This is already more than \(2^{208999970}\) distinct prime
inputs per such progression before the distance cut. Independence
between positions is unnecessary. The finer step \(L\) used
below for joint counts has only \(G\) points per class.

## Maximum probability of a shifted residue

For the pair calculation put \(C_i=A_*-6DF^2d_iw_*^2\).
The following estimate is uniform in the position and every
residue \(c\bmod L\):
\[
               \Pr(C_i=c\bmod L)\le \frac{2^{40}}{F^2 M}.
                                                               \tag{2}
\]
Indeed the uniform lift \(\rho\) gives mass \(1/F^2\) at
each compatible class modulo \(6DF^2\), conditionally on the
wheel and \(w_*\). At \(p\mid M\), normalize by \(6DF^2\),
which is a unit. The local random variable is \(a-d_i u^2\),
where \(a\) is uniform among nonsquares, \(u\) uniform among
units, independently. The nonsquare condition follows since
\((6D)(6DF^2)\) is a square. Zero is impossible.

If \(p\nmid d_i\), then \(d_i\) is a nonzero square. For a
nonzero specified value \(x\),
\(\sum_{u\bmod p}\chi(x+d_i u^2)=-1\) by counting a
difference of two squares. Removing \(u=0\) leaves
\(-1-\chi(x)\). Thus at most \((p+1)/2\) units give a
nonsquare, and the mass at \(x\) is at most
\((p+1)/(p-1)^2\). Relative to \(1/p\) this is at most
\((1-1/p)^{-3}\). If \(p\mid d_i\) the mass is at most
\(2/(p-1)\). There are at most 23 such distinct primes
because \(|4i+1|<2^{23}\). Multiplying the relative bounds
costs at most \(2^{23}Q^3<2^{40}\), proving (2).

## A common endpoint for the prime errors

Use the [pair reduction](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarypure.md)
with
\[
  J=\lfloor T/2^{200}\rfloor,\quad
  h(t)=4w_*t+4Mt^2,\quad \delta=d_i-d_j,\quad
  N_i=C_i+L(k-d_i h(t)).
\]
For distinct positions \(i,j\), \(0<|\delta|<2^{46}\),
\(0\le d_i h(t)<J\), and \(|\delta|h(Y)<T_1\).
For each draw of \(A_*,w_*\) use prime sums \(S_i\) on
\(-J\le l<G\) in the prime progression \(C_i+Ll\),
weighted by \(\log(C_i+Ll)\mathrm e(l\alpha)\). Write
\(\mathrm e(u)=\exp(2\pi\mathrm i u)\) and
\(W(\alpha)=\sum_{t<Y,\ t\ge0}\mathrm e(\delta h(t)\alpha)\).
Then the integrated product \(S_i\overline{S_j} W\)
is an upper for the log-weighted pair count over \(k,t\).

The endpoints of \(C_i+Ll\) depend on both random classes.
For each real \(-J\le x\le G\) compare its partial sum
through \(x\) to the one using the common endpoints
\[
 C_i^0-LJ,\qquad C_i^0+Lx,\qquad
                 C_i^0=A_0-6DF^2 d_i w_0^2.
\]
Both intervals have length \(L(x+J)\). All endpoints lie
in \([X/2^{35},X]\) by the clipping bounds and the enlargement
\(LJ\le6X/2^{200}\). Since \(A_*-A_0<L\) and
\(w_*^2-w_0^2<4MR\), we have
\[
                        |C_i-C_i^0|<2^{50}LR .
\]
In any residue \(C_i+Ll\bmod Lq\), changing both endpoints
and their open or closed conventions therefore costs at most
\(2^{82}R\) in log weight, using \(\log X<2^{28}\).
The main term is unchanged because the lengths are equal.

For \(q\le P\), let \(D_l(x)\) be the log-weighted
progression discrepancy for this partial interval and
\(l\bmod q\). Its main term is
\([(C_i+Ll,Lq)=1]\,L(x+J)/\varphi(Lq)\). For distinct
residues \(C_i\bmod L\) the \(q\)-element lists of lifted
residues modulo \(Lq\) are disjoint. Also \(Lq<X\).
Apply the simultaneous squared bound at the common endpoints,
then use (2) and the endpoint correction by the norm triangle
inequality. With expectation over \(A_*,w_*\) this gives
\[
 \left(\mathbb E\sum_{l\bmod q}|D_l(x)|^2\right)^{1/2}
 \le 2^{125}\sqrt{\frac X{F^2 M}} + 2^{82} R\sqrt q
 < 2^{126}\sqrt{\frac X{F^2 M}} .                            \tag{3}
\]
The second term fits because \(R^2F^2M/X=M/D\) and
\(q\le2^{5504}\). This handles coincident \(C_i\) residues
from different choices of the two classes, even when their
actual endpoints differ by many steps.

## Integrated joint estimate

For a reduced arc \(\alpha=a/q+\beta\),
\(q\le P,\ |\beta|\le P/(qT_1)\), let \(v=T_1|\beta|\),
\(V=\int_{-J}^G\mathrm e(x\beta)\,dx\), and
\[
 E_i=S_i-B_i V,\qquad
 B_i= Q\,\frac{\mu(q)}{\varphi(q)}
                         \mathrm e(-a\overline L C_i/q)
\]
for \((q,L)=1\), with phase one at \(q=1\) and \(B_i=0\)
otherwise. These are the finite transforms of the main terms
in (3). Partial summation on the vector of weighted residue
errors costs at most \(8(1+v)\) in norm since \(G+J<T_1\).
Orthogonality over all \(a\bmod q\), followed by restriction
to reduced numerators, gives
\[
  \mathbb E\sum_{(a,q)=1}|E_i|^2
            \le 2^{260}\frac X{F^2 M}\,q(1+v)^2 .
\]
Integration over both sides of the arcs uses
\(\int_0^{P/q}(1+v)^2\,dv\le 4(P/q)^3\) and
\(\sum_{q\ge1}q^{-2}<2\). Hence
\[
 \mathbb E\int_{\rm major}|E_i|^2
       \le \frac{2^{270}XP^3}{F^2 M T}<2^{-23000}G .          \tag{4}
\]
Indeed \(F^2MG^2/X>2^{110000000-2e_0-m-90}\ge2^{39910}\)
and \(P^3=2^{16512}\). The bound applies to either position
under the **same** joint drawing law.

Each individual \(\int|S_i|^2\) is at most \(2^{60}G\).
Use Cauchy on the product of the class probability space
and the major intervals, with \(|W|\le Y\). By (4) the
total cost of replacing the two prime sums by their main
terms in the expected integral is below \(2^{-11460}GY\).
In particular no step multiplies probabilities of the two
prime outcomes. The remaining bounds from the small-arc
proof apply as follows.

* Its minor estimate \(|W|<2^{-2470}Y\) uses only
  \(\gcd(w_*,M)=1\) in the complete-sum cancellation.
  The grid has \(\log_2Y>43000000\), \(m<12349271\),
  \(T/Y^2<2^{504}M\), \(2P^2<T_1\) and
  \(|\delta|h(Y)<T_1\). Thus the minor contribution is
  below \(2^{-2410}GY\) before or after taking expectations.
* The periodic approximation to \(W\) costs at most \(2^9P\)
  pointwise. The expected integrated absolute product of
  the two main prime sums is below \(2^{62}G\) by (4)
  and Parseval. This error is negligible compared with
  \(2^{-200}GY\).
* At each fixed pair of classes the Ramanujan average in
  equation (7) of the pure proof has the same argument
  \(\delta\overline M(w_*+2Mt)^2\) modulo \(q\) coprime
  to \(L\). The center cancels and \(2M\) is invertible
  modulo \(q\). The local bound is therefore unchanged
  when \(w_*\) varies. Plancherel still gives \(Y(G+J)\)
  on each surviving integral, with \(J/G<2^{-155}\).

Combining the estimates and dividing by \(GY\) and the two
minimum log weights yields
\[
 \Pr(N_i,N_j\ {\rm both\ prime})\le
  (1+2^{-150})\left(\frac Q{\log(X/2^{27})}\right)^2
   \prod_{\substack{p>B\\p\mid\delta}}\frac p{p-1}.           \tag{5}
\]
As in the smaller wheel proof the product is one at \(2^{23}\)
and at most \((1+1/B)^2\) otherwise. This is an averaged
pair bound over the prescribed class sampler, with no claim
of uniformity conditional on a particular center.

## Other class laws and charges

For comparison, fix \(w_*\) prime to \(2M\) as in the small-arc
construction. Sampling only \(A_*\) gives exactly
\(K=F^2\varphi(M)2^{-\omega(M)}\) classes with mass \(1/K\).
They translate both \(C_i,C_j\) together and move endpoints
by less than \(L\) from a common one using the fixed \(w_*\).
The same proof replaces (2) by
\(1/K<2^{\omega(M)+4}/(F^2 M)\). It suffices to set
\[
       e_0=\left\lfloor(109960000-m-\omega(M))/2\right\rfloor .
\]
If only the dyadic lift varies, use mass \(1/F^2\)
instead and \(e_0=\lfloor(109960000-2m)/2\rfloor\).
These alternatives keep the original prime-rate bounds and
omit some of the CRT draws. The table uses both varying
classes, so all its estimates include the additional setup.

For the false-mark, previous-discovery and proof-distance
charges fix the same variables as in the first-moment proof.
Use \(G'\) consecutive terms of step \(6DM\).
In the [false-mark bound](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarypure.md)
replace \(G,L\) by \(G',6DM\). The main charge over the
whole plan is bounded by \(1.3\cdot10^{-7}\,2^{23}/B\),
below \(8\cdot10^{-7}\). All other terms together cost
less than \(2^{-900000}\) by \(G'>2^{209000000}\).
The distance count uses \(c=(N_i+1)/D\) of step \(6M\),
so its union bound is
\[
 \frac{2^{23}}{G'}(X/D^2+2)
                      \left(1+\frac{4X}{6D^2 M}\right)
               <2^{-1400000}.
\]
The possible prior-discovery debit is
\(2^{23} w_{\rm old}/G'\). None of these estimates uses
conditional independence of the visits in a group.

Use fresh groups as specified above, with the same decreasing
lengths, pointwise odd-count lower and 23-answer descent as
in the pure construction. Equations (1) and (5) give the
[directed group prices](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarythintest.md)
under the same .002002 combined allowance. The first row now
has root coefficient
\[
              [q^A]\mathcal X(q)^7
                   \mathcal X(q^{\,2^{219467307} w^2})^3 ,
\]
with \(\mathcal X(q)=q\prod_{j\ge1}(1+q^{24j})\) over the
binary field. Its descendants impose a single dyadic coset on
the odd-square variable as in the pure proof. The large odd
part \(w\), the coefficient evaluation, reliable replay,
decoding, final deterministic proof and independent verification
all remain part of the price. This is a conditional reduction
of the odd multiplier size without new production arithmetic,
labels or training.
