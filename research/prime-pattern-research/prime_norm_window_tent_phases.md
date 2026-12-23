# Averaging the extra dyadic target bits

## Result · 2026-12-20

For the [progression decoder](prime_norm_window_progressions.md),
averaging over the actual free high word gives a normalized tent
variance below \(2^{158}A/h^4\). Each extra bit in the low step
costs four exponent bits in this bound. At \(b=27,682,500\), the
variance is below \(2^{-631}\). Enforcing the extra \(2b\) dyadic
target bits still leaves more than \(2^{55365893}\) distinct old
addresses in the first 24 quartets, with the safety assumption
and error debit below. This measures the work facing explicit
enumeration before the odd condition and final integer equality.

Use the [guarded draw](prime_norm_window_zero.md) with
\(T=2^{166096404}\), \(A=2^{110730963}\), \(R=T/8\),
\(s=A2^b,\ 0\le b\le27682500,\ h=R/s,\ M=s^2,\ C=M/R\).
Here \(C\) denotes only the frequency cutoff. For a fixed
accepted wheel word and rank, the high word shifts the target
by \(AM_0\) per increment, \(M_0=WJ\) odd. Its uniform range
has power-of-two length at least \(2^{172113658}\), whereas
\(M/A\le2^{166095963}\). Thus \(t\) is uniform on
\(t_*\bmod A\) modulo \(M\). The four translates differ by
multiples of \(P=T^2/2^{18}\), divisible by \(M\). They yield
identical dyadic histograms. Ranks share a draw, and only
different quartets use independent high words.

## Frequencies and the conditional mean

Let \(e_q(u)=\exp(2\pi i u/q)\), \(F(x,v)=2x^2+x+9v^2-2v\)
and \(u(x)=(1-|x|/R)_+\). Set
\[
 Z(t)=\frac M{R^2}\sum_{x,v}u(x)u(v)[F(x,v)=t\bmod M],
 \qquad
 H(k)=\frac1{R^2}\sum_{x,v}u(x)u(v)e_M(kF(x,v)).
\]
Thus \(Z(t)=\sum_k H(k)e_M(-kt)\), \(H(0)=1\).
For nonzero \(k\bmod M\) write \(g=(k,M)\), \(Q=M/g\),
\(k=gz\) with \(z\) odd modulo \(Q\). When \(Q\le R\),
the tent is uniform after folding modulo \(Q\), since it is a
normalized autocorrelation of an interval of length \(R\).
The map \(x\mapsto 2x^2+x\) permutes residues modulo \(Q\)
by factoring differences. Consequently \(H(k)=0\) there.

Only dyadic \(g<C\) remain. Since \(C\le M/A\), each surviving
mode has zero conditional mean. Their sums \(P_g(t)\) at
different \(g\) are orthogonal on the class modulo \(A\).
Indeed frequencies must agree modulo \(M/A\) for a nonzero
inner product, which preserves their valuation. Hence
\(\operatorname{Var}_A Z=\sum_{g<C}\mathbb E_A|P_g|^2\),
where the subscript fixes the class of \(t_*\).

## Completing both sums

Use centered spatial residues \(-Q/2\le a,c<Q/2\) and
\[
 w(a)=\frac1R\sum_x u(x)e_Q(-ax)
     =\left|\frac1R\sum_{j=0}^{R-1}e_Q(aj)\right|^2
     \le\min\left(1,\frac{Q^2}{4R^2 a^2}\right)
\]
with \(w(0)=1\). Inversion uses **positive** \(ax+cv\).
Writing \(G_q(d,l)=\sum_{x\bmod q}e_q(dx^2+lx)\),
the contribution at \(z,a,c\), before the factor \(w(a)w(c)\), is
\[
 Q^{-2}e_Q(-zt_*)G_Q(2z,z+a)G_Q(9z,c-2z).
\]
Shifts by \(Q/4\) and \(Q/2\) in the two sums force
\(a\equiv-z\bmod4\) and \(c\) even. Put \(N=72t_*+17\),
\(m=9a^2+2c^2\) and denote odd inverses modulo \(8Q\)
by bars. On the permitted classes the expression equals
\[
 \frac{\sqrt8}{Q}\epsilon(z)
 e_{8Q}\!\left(-\bar9\{Nz+18a-8c+m\bar z\}\right),        \tag{1}
\]
where \(\epsilon(z)=i\) for \(z=1,3\bmod8\) and \(-i\)
for \(z=5,7\bmod8\). The cross terms follow by expanding
\(9(z+a)^2+2(c-2z)^2\). The two square completions use the
allowed integral shifts \((z+a)/4\) times \(\bar z\) and
\((c-2z)/2\) times \(\overline{9z}\). For the constant use
\(G_Q(2z,0)=2G_{Q/2}(z,0)\). For odd \(d\), the base sums
at 4 and 8 are \(2(1+i^d)\) and \(4e_8(d)\), respectively.
For \(q\ge16\) a power of two, the odd inputs cancel in
pairs under the shift \(q/4\) and the even inputs give
\(G_q(d,0)=2G_{q/4}(d,0)\). These formulas cover both
parities of \(\log_2 Q\), including even \(g\).

## A different conditioning depth for each valuation

Use
\[
 B=\min\{A,2^{\lfloor(\log_2 Q-3)/2\rfloor}\},\qquad D=Q/B .
\]
Then \(8B\mid D\), \(8Q\mid D^2\) and \(A/B\le4\sqrt g\).
The last inequality uses \(A\le s\) and the uncapped value
of \(B\) being at least \(\sqrt Q/4\). By nonnegativity,
\(\mathbb E_A|P_g|^2\le(A/B)\mathbb E_B|P_g|^2\).
This handles \(g>(s/A)^2/8\) where lifting directly with
\(B=A\) can fail. For example \(Q=64,A=8,z=1,a=-1,c=0,t_*=-1\)
satisfies \(m=Nz^2\bmod8A\). The sum over \(z+8j\),
\(0\le j<8\), differs from eight times the first term.

On the coarser class write \(t=t_*+By\). Fourier coefficients
in \(y\bmod D\) group \(z=z_0+jD\), \(0\le j<B\). Here
\(\overline{z_0+jD}=\bar z_0-jD\bar z_0^2\bmod8Q\).
The signs and allowed spatial classes stay fixed. Since
\(N-m\bar z_0^2=0\bmod8\), the \(j\) phases form a full
character sum modulo \(B\). They give \(B\) precisely if
\[
                    m=Nz_0^2\bmod8B,                         \tag{2}
\]
and zero otherwise.

For each odd class \(u\bmod8B\), sum squared coefficients
over \(z_0=u\bmod8B\) modulo \(D\). In a cross term,
the common \(Nz_0\) cancels and \(m-m'=8B l\) by (2).
The only remaining dependence on \(z_0\) is
\(e_D(-\bar9 l\bar z_0)\). Inversion permutes the class
onto \(u^{-1}\bmod8B\) modulo \(D\). Orthogonality on
this progression forces \(D/(8B)\mid l\), equivalently
\(m=m'\bmod D\). Within each surviving bin the relative
phases can be evaluated at \(z_0=u\).

## Bounding the surviving energy

Write \(L=Q/R,\ L_j=2^jL\). Split by the larger absolute
spatial index, starting with the centered square of radius
\(L\) and ending at \(Q/2\). On shell \(j\) the product of
weights is at most \(4^{-j}\). Each positive integer \(m\)
has at most \(2\tau(m)\) representations by \(9a^2+2c^2\).
Indeed they embed into representations by \(x^2+2y^2\).
The ring \(\mathbb Z[\sqrt{-2}]\) is norm-Euclidean by rounding
both coordinates, with remainder ratio at most \(3/4\).
There are two units and each split prime of multiplicity
\(e\) contributes at most \(e+1\) choices. For
\(\Lambda=1+\ln(11Q^2/4)<2^{29}\),
\[
 \sum_{m\le11L_j^2} r(m)^2\le44L_j^2\Lambda^3 .
\]
This uses \(\tau^2\le\tau_4\) prime power by prime power
and the three harmonic sums bounding the summatory
four-fold divisor function.

Each bin modulo \(D\) contains at most \(1+11L_j^2/D\)
possible norms. Apply Cauchy to that bin after bounding
each norm contribution by its representation count times
the weight bound. Equation (2) permits at most four odd
classes \(u\) per norm, by the square roots of a unit
modulo a power of two. Thus the squared conditional norm
of shell \(j\) is at most
\[
 4^{-2j}\frac{8B^2}{Q^2}\frac D{8B}\cdot4
 (1+11L_j^2/D)\,44L_j^2\Lambda^3
 =4^{-2j}\frac{176L_j^2\Lambda^3}{Q}(1+11L_j^2/D).
\]
Sum square roots over the \(\log_2 R<2^{28}\) shells.
The linear and quadratic radius sums are bounded by
\(2L\) and \(2^{28}L^2\) after weighting. Consequently
\[
 \begin{aligned}
 \mathbb E_B|P_g|^2
 &\le\frac{176\Lambda^3}{Q}
       (2L+2^{30}L^2/\sqrt D)^2\\
 &\le2^{96}\left(\frac4{g h^2}+\frac{2^{60}B}{g^2 h^4}\right).
 \end{aligned}
\]
Return to \(A\) and sum over dyadic \(g\). The first term
uses \(16\sum_g g^{-1/2}<64\), the second uses
\(\sum_g g^{-2}<2\). Since \(h^2/A=2^{-87-2b}\),
\[
 \operatorname{Var}_A Z
 <2^{102}/h^2+2^{157}A/h^4
 <2^{158}A/h^4=2^{-110730631+4b}.
\]

## Distinct old addresses

For \(n=32768\), Chebyshev and a union bound over \(24n\)
rank draws cost less than \(2^{-609}\) at the endpoint.
On success \(Z\ge1/2\) everywhere, so the signed boxes
contain at least \(12nh^2\) total occurrences, counting
each quartet once. The tent counts only locations inside
\([-R,R)^2\), each with weight at most one.

For each \(v\bmod A\) and rank the unrestricted box has
mean \(4h^2/A\) occurrences. Indeed \(x\bmod A\) is fixed
by \(v\) and \(t_*\), and each of the \((2R/A)^2\) pairs
in these classes has probability \(A/M\) to pass. Use the
[original decoder](prime_norm_window_progressions.md) at
step \(A\), with unsafe fraction bounded by \(25\cdot2^{-64}\)
and at most one occurrence per safe address per quartet
over all ranks. Markov at \(3nh^2\) charges at most
\(800\cdot2^{-64}\) for unsafe occurrences. Independence
across quartets gives an expected count of at most
\(2\binom{24}2 A(4nh^2/A)^2\) occurrences on repeated
safe addresses, charging both ends of each pair. Markov
at the same threshold costs at most
\(96468992\cdot2^{-87-2b}\). The total error is below
\(2^{-54}\), leaving at least \(6nh^2>2^{55365893}\)
distinct old addresses. This last deduction uses the
decoder's safety estimate separately from the phase proof.

## Replay

Run the standard-library [control](prime_norm_window_tent_phases.py)
with the command below.

~~~sh
/usr/bin/time -l nice -n 10 python3 -B prime_norm_window_tent_phases.py
~~~

The independent integer histogram uses
\(72F+17=9(4x+1)^2+8(9v-1)^2\). The replay passed 384
direct Gauss cases including 170 zeros, 1,232 grouped
modes, 608 inversion classes and 52 valuation groups.
Of the 30 coarsened groups, 18 had even \(g\). All 22
conditional histograms on \(s=8,16\) refuted the variance
division by four for independent translates. The miniature
replay took .22 CPU and .23 wall seconds on one low-priority
M4 thread, peak RSS 18,612,224 bytes. These are identity
checks without prime labels, model training or production
tests. The bound gives no measured discovery-time gain.
