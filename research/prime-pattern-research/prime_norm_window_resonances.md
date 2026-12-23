# Summing whole neighborhoods of rational frequencies

## Protocol · 2026-12-20

Continue the [ternary projection](prime_norm_window_triad.md)
with the same wide draw, signed compact weight and complete
squared-radius classes. Include the full set of neighboring
frequencies for every reduced angle of denominator through
\(2^{850}\) coprime to the wheel. Use half-width \(2^{970}\)
and truncate the auxiliary Ramanujan series at \(2^{6800}\).
Bound the **total signed error** at the actual centers.
Treat the case where the center and spacing have a common
prime separately. Check the lift of nonunit frequencies
before summing any subset.

Test two choices of weight per denominator. Retain the
original sign, then change it to turn the resulting
Ramanujan coefficients into the linear Selberg score.
Compare the finite transform, summed spatial series,
complete numerator identity and actual marked counts
on the same small rows. Challenge the raw approximation
against the next band of primes by a signed covariance
test, allowing every position in a mask. Separate a
bound for squared error from a conclusion about parity.
Use a low-priority M4 thread with offline miniature
inputs, no physical labels, prediction holdouts or GPU.

## Result on the wide draw

Use the [ternary projection](prime_norm_window_triad.md),
especially (1)–(5), (7), (8) and the proof of (12).
Keep its \(A,S=m\Delta,K,N,U,W_U\) and \(R=3^{34931725}\).
The \(n=|U|\) sites are \(M_i=A+iS,\ i\in U\), with
\(n\le N\le2^{22}\). Write \(\chi=\chi_{-4}\) and
\(e(t)=\exp(2\pi i t)\). Define
\[
 B=2^{850},\quad W=2^{970},\quad C=2^{6800}.
\]
Take every lift \(h\bmod R\) with circular distance at most
\(W\) from \(Ra/r\) for a reduced \(a/r,\ r\le B,\ (r,m)=1\).
Include zero. Give the **whole** group \(G_{4Ah^2\bmod R}\)
weight \(b_r=1\) or \(b_r=\chi(r)\mu(r)r/\varphi(r)\),
counting each group only once. Call the sum \(Z_b\).
With \(c_S=2\pi\prod_{p\mid S,\ p\ {\rm odd}}(1-\chi(p)/p)\)
and \(c_r(t)\) the Ramanujan sum, put
\[
 F_b=c_S\sum_{i\in U}\sum_{\substack{r\le B\\ (r,S)=1}}
                \frac{b_r\chi(r)}r c_r(M_i).
\]
On unit rows \(I=[(A,S)=1]\), the whole collection obeys
\[
 \mathbb E I|Z_b-F_b|<2^{-210},\qquad
 \Pr(\exists U,b:\ I=1,\ |Z_b-F_b|\ge2^{-80})<2^{-250}.
\]
The second estimate uses the stronger moment estimates below.
Every prime-bearing row is a unit row since \(S<M_i\).
The second weight produces the linear
[Selberg score](prime_norm_window_sampler.md) for the
prime support of \(S\). Its separate sampling experiment
uses fixed moduli and different levels.

For the first weight the omitted groups still carry a
large squared residual. With \(Y_U=\sum_{i\in U}r_2(M_i)\),
\[
                 \mathbb E I(Y_U-Z_1)^2>53n .
\]
This tests the raw approximation in mean square. Rare
large residuals could coexist with accurate rounding on
most draws, and a large residual can have even parity.

## Which groups enter

There are fewer than \(M=2^{2672}\) hits by counting
fractions and integers around each one. Spacing gives a
unique fraction for each hit. For the second weight,
\(|b_r|\le2\) since at most 34 distinct primes, each
above \(2^{25}\), occur in \(r\). For \(h\ne0\),
\(d=\nu_3(h)\) satisfies \(3^d\le WB\) by the nonzero
difference \(hr-Ra\) on the closest lift. In particular
\(2d<34931725\). Two hits in one group have the same
\(d\) and agree up to sign modulo \(R/3^d\). If they
differ up to sign modulo \(R\), the corresponding
fractions differ up to sign from a nonzero multiple of
\(1/3^d\) modulo one by at most \(2W/R\). Exact equality
is impossible since both denominators are prime to three.
Any nonzero discrepancy is at least \(1/(3^dB^2)\), a
contradiction. Thus each nonzero group has just the two
opposite hits and their common weight.

For fixed \(d\) the frequencies stay distinct modulo
\(R'=R/3^d\). By (3) sum over **both** hits using
\(X_{R',h}\). The reduced angle is \(3^d a/r\bmod1\)
and the detuning \(h-Ra/r\) stays the same. With
\(T'=S/R'=3^dT\) the phase at a unit denominator
is unchanged. The zero group reduces to \(H_{\lceil s/2\rceil}\)
in (5), negligible in second moment. Its continuous zero
term vanishes by the partition identity.

In the earlier note (3) originally dropped a factor of \(3^d\)
from the reduced frequency. The corrected expression is
\(2\Re X_{R/3^d,3^d h_0}\) for \(h=3^dh_0\).
At \(R=27,\ A=1,\ t=9\) with a single unit spike at
\(k=3\) the answer is \(-1/9\) instead of approximately
.1702. The earlier direct lift enumeration already used
the surviving phase. The [regression check](prime_norm_window_triad.py)
now tests this example.

## Aggregate the weights before taking absolute errors

For a layer with \(J\) hits use
\[
 v_k=W_U(k/R')\sum_{h}b_{r(h)}e(hk/R').
\]
By Parseval on each period, \(\sum|v_k|^2\le4NR'J\).
Cauchy gives the same bound for the sum of absolute
products at any fixed displacement. Replace \(r_2\) by
\[
 P_C(t)=c_m\sum_{\substack{q\le C\\ (q,m)=1}}
                      \frac{\chi(q)}q c_q(t)
\]
in the normalized mesh sum with weight \(v_k\). Its indicator
coefficients are bounded by \(c_m(1+\log C)<2^{24}\).
In the mixed-moment proof of (12), only divisors above
\(C\) survive in the off-diagonal main term. Charge the
lattice error, main-term tail and diagonal respectively at most
\[
 2^{-3300+48+100}J,\qquad 2^{70}J/C,\qquad
                   2^{60}C^2J/R'.
\]
For the first bound use (8), the two coefficient factors,
\(\sum_{h\le NR'}\tau(h)\le NR'(1+\log(NR'))\)
and the displacement bound. For the second, count at most
\(2NR'/q\) nonzero displacements divisible by each \(q>C\)
and use \(\varphi(q)/q^2\le1/q\). For the last use (7)
and \(|P_C|\le c_mC\). Each layer costs below \(2^{-470}\)
in mean square even for \(J=M\). Summing fewer than \(2^{11}\)
layers in norm, including the zero group separately, costs
less than \(2^{-440}\) in mean square. This step uses the
unconditioned draw. Restriction to unit rows can only
decrease the integral of the squared error.

On unit rows write \(q=gr\) for contributing terms with
\(g\mid T'\) squarefree, \((r,T')=1\), as in (11).
Each \(h\) can see only its own reduced angle. All other
angles with denominators at most \(C\) are at distance
at least \(1/(2BC)\) from \(h/R'\), by rational spacing.
Partial summation with the spatial variation bounds the
total far cost by \(2^{64}MB^2C^2/\min R'\), below
\(2^{-5000}\). The corresponding Riemann sum replacement
costs at most \(2N(8+2\pi W)/R'\) per hit before the
coefficient sum, also negligible even using \(c_m C\)
for that sum. If \((r,S)>1\) there is no retained term.
Otherwise its phase is \(e(-aA\bar T/r)\), with
\(T\bar T=1\bmod r\).

Extending the \(g\)-sum from \(g\le C/r\) to the full
product gives \(c_S\). As in (11),
\(\mathbb E\sum_{g\mid\Delta,(g,m)=1}g^{-1/2}<4\)
by slope counting. The total expected absolute extension
error on unit rows is bounded by \(M2^{36}/\sqrt C<2^{-680}\).
For all slopes \(c_S<2c_m\) since the extra primes are
above \(2^{25}\), at most \(332192840/25\) of them.

Write \(\Phi(u)=\int W_U(x)e(ux)\,dx\). Integrating
three times gives \(|\Phi(u)|\le2^{35}|u|^{-3}\)
from the quintic bump and the cosine. For example the
third weak derivative of one modulated bump has integral
of absolute value below \(2^{16}\), before division by
\((2\pi)^3\). Extending all neighborhoods to infinite
integer translates costs at most \(2^{60}B/W^2\), since
the \(1/r\) pays for the primitive numerators. Poisson
summation gives
\[
 \sum_{h\in\mathbb Z}\Phi(h-aR/r)
          =\sum_{i\in U}e(-aRi/r).
\]
Multiply by the phase and sum the primitive numerators.
Since \(S=RT\) this gives \(c_r(M_i)\), proving the formula.
Cauchy gives the stated first moment. For the probability
bound use a half-threshold for the mean-square term and
a quarter for the product extension. Markov and a union
bound over 67 masks and two weights give less than
\(134(2^{162-440}+2^{82-680})<2^{-250}\).

## A witness from the next prime band

Let \(B<p\le P=2^{3000},\ p\nmid S\) throughout this
section. At fixed slope put
\[
 Q=\sum_p\chi(p)\sum_{i\in U}([p\mid M_i]-1/p),\qquad
 V_S=\sum_p(n/p-n^2/p^2).
\]
Each prime hits at most one site. For distinct primes
the centered factors have zero mean product over a common
period by CRT. Thus \(\mathbb E_x Q^2=V_S\) up to less
than \(2^{-500}\) by counting the endpoints of the
\(O(N^2P^2)\) congruences over \(K\) starts. Also
\(|Q|<2^{42}\) by the bit length of each \(M_i\) and
the harmonic bound through \(P\).

First insert a divisor \(g\mid\Delta,\ (g,m)=1\),
squarefree and \(g\le L_0=2^{240}\), with indicator
\([g\mid A]=[g\mid M_i]\). In the product with \(F_1\)
the mean of \(Q\) times that indicator and every term
of the divisor expansion vanishes on a full period
since \(p\) is coprime to \(g\) and to every denominator
through \(B\). Each joint congruence costs at most \(1/K\)
at the endpoints, negligible even summed over \(L_0\)
values, \(N^2PB\) terms and coefficients below \(2^{24}\).

For \(Y_U\), pair the divisors at each nonsquare site to
write \(r_2(M_i)=8\sum_{d\mid M_i,\ d^2<M_i}\chi(d)\).
The clipping of each \(d\) gives a consecutive interval
of starts. If \(p\nmid d\), the mean contribution cancels
over full periods. For \(d=pv\) the sum of the centered
indicators at that prime is \(1-n/p\) whenever \(d\mid M_i\),
and the density including \(g\) is \((g,v)/(pgv)\).
Expand \((g,v)=\sum_{\ell\mid g,v}\varphi(\ell)\).
The remaining harmonic sum over \(v/\ell\) coprime to
\(m\) gives \(c_m/8\) with the same alternating-tail bound
as in (8), since \(p\ell\le2^{3240}\). Thus the main term is
\[
 \mathbb E_x\big([g\mid A]QY_U\big)
   \ \simeq\ \frac{c_m V_S}g
       \prod_{\ell\mid g,\ \ell\ {\rm prime}}
                (1+\chi(\ell)(1-1/\ell)).
\]
Across the truncated sum, the congruence endpoint error
is at most \(64N^2\,2^{166096424}PL_0/K<2^{-275}\).
The harmonic error is below \(2^{-90000000}\), allowing
all the displayed factors.

Now sum with \(\mu(g)\) to insert \(I\). Completing the
product gives
\[
 c_S V_S\prod_{\ell\mid\Delta,\ \ell\nmid m,\ \ell\ {\rm prime}}
                          (1-1/\ell).
\]
For clarity, the truncation of this inclusion-exclusion
can be removed in expectation. At fixed slope,
\[
 \mathbb E_x\big([g\mid A]\,r_2(M_i)\big)
 \le 8\left(\tau(g)(1+\log U_0)/g+U_0/K\right),
 \qquad U_0=2^{166096424}.
\]
This follows by summing \((g,d)/(gd)+1/K\) and expanding
the gcd. For \(F_1\) use the same estimate with \(B\)
in place of \(U_0\) and \(2^{24}\) in place of eight.
For the main term use the bound \(\tau(g)\) for the
local product. The slope mean of
\(\sum_{g\mid\Delta,\ g>L_0}\tau(g)/g\) is bounded by
\[
 4(1+\log L_0)/L_0+(1+\log X)^2 2^{66}/K<2^{-230}.
\]
Indeed \((Z,\Delta)=1\) for the fixed stride multiplier \(Z\)
of the draw. Each admissible \(g\) therefore costs at most
\(1/g+2^{66}/K\). Sum the first part by partial summation
of the divisor count. For the endpoint terms use
\(\mathbb E\tau(\Delta)\le2(1+\log\sqrt X+\sqrt X\,2^{66}/K)
<2^{30}\). With \(|Q|<2^{42}\) the resulting total error
is below \(2^{-100}\). Replacing \(F_1\) by \(Z_1\) in
this covariance costs less than \(2^{-168}\) by the
first-moment estimate.

Finally \(\pi(x)\ge.69x/\log x\) for \(x\ge B\) follows
from the central binomial coefficient, whose prime powers
each contribute at most \(\log x\) in the logarithm.
The upper \(\pi(B)/B<.005\) follows by summing the dyadic
binomial bounds \(2^j/(j-1)\) for \(426\le j\le850\)
and counting the smaller integers directly. Partial
summation gives \(\sum_{B<p\le P}1/p\ge
.69\log(3000/850)-.005>.86\) with room for the primes
of \(S\) and the quadratic correction. In particular
\(V_S>.86n\), and deleting the primes of \(S\) changes
the unrestricted sum \(V_*\) by at most \(nH/B\)
with \(H=332192840\).
The slope mean of \(\sum_{\ell\mid\Delta,\ \ell>2^{25},
\ \ell\ {\rm prime}}1/\ell\) is below \(2^{-25}\)
as in the [wheel calculation](prime_norm_window_triad.md).
The two local factors together are at least one minus
twice that sum. Therefore
\[
 \mathbb E I Q(Y_U-Z_1)\ge c_m(1-2^{-22})V_*-2^{-99},
 \qquad \mathbb E I Q^2\le V_*+2^{-500}.
\]
Cauchy and \(c_m>7.9999334\) yield the claimed lower bound.

## Explicit checks

~~~sh
nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_triad.py
nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_resonances.py
~~~

The corrected projection replay matched 288 projections,
42 valuation totals, 48 matrices and 153 masks, peak
discrepancy \(8.95\cdot10^{-13}\). The [neighborhood replay](prime_norm_window_resonances.py)
checks both weights on three masks, dividing out the local
density in the actual two-square examples. The synthetic
mesh uses a finite series through 35 with angles through 11.
The actual mesh uses angles through five.

| Mesh | Width | Offset | Groups | Nonunit groups | Neighbors | Finite width cost | Group error vs finite prediction | Raw center residual |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 177147 | 2 | 13 | 53 | 19 | 105 | .011217 | .000000042 | .791 |
| 177147 | 4 | 13 | 95 | 32 | 189 | .001117 | .000000051 | .801 |
| 81 | 1 | 13 | 8 |  — | 15 | — | .759 | 1.634 |
| 81 | 1 | 7 | 8 | — | 15 | — | 3.359 | 0 |

The primitive numerator identity matched within
\(1.81\cdot10^{-15}\). A reversed phase was invisible
at offset 13 on the small mesh because the start is a
multiple of five. At offset seven it gave error 1.25.
These actual miniature rows show why individual finite-size
approximations require checks. The three runs including
the added sign control used 1.86 CPU seconds, 2.08 summed
wall seconds and 199,770,112 bytes peak RSS. Zero GPU,
cloud, production labels or holdouts.

The next test takes the alternative weights directly to
[candidate sampling](prime_norm_window_sampler.md). The raw
low-denominator estimate still leaves a large omitted term.
