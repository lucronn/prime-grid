# A fixed stride and the first nonzero coefficient

All positions on a new random grid share an entire binary projection.
The width of the terminal calculation can be **25 bits of index**.
Given its 4 MiB input, a packed implementation restored all 33,554,432
parities in 0.503861 CPU seconds on a dense control. Computing that
input for a prize grid is still open.

There is a smaller request if the evaluator can find leading terms.
Twenty independent queries for the first nonzero coefficient on a
23-bit row suffice for a **51.5039%** selection floor under Dirichlet
GRH. One can also combine many rows in [one order of vanishing](proth_diffusion_pascalorbit.md).
The probability statements assume exact answers and fresh uniform
draws. The actual estimates of how long it takes to find a prime still
come from [direct testing](grid_inspector.md).

[Replay and probability checks](proth_diffusion_pascalrow.py) ·
[Packed readout](proth_diffusion_pascalrestore.cpp) ·
[Earlier randomized wheel](proth_diffusion_pascalwheel.md)

## Grid and proof

Use
\[
 m=332192809,\quad s=110730947,\quad L=2^{m-s}=2^{221461862},
 \quad H=36,\quad T=2^b,\quad b\le26.
\]
Draw \(u\) uniformly in \([0,L)\) and take
\[
 N_t=1+2^s(2+3u+3Lt),\qquad 0\le t<T.
\]
All are \(17\bmod24\). Reserve \(t=0\) because it can be small.
For every \(t\ge1\),
\[
 10^{100000000}<2^{m+1}<N_t<3T2^m<2^{m+29}<2^{3s-1}.
\]
This raises the earlier exponent by two to put even the first
eligible position over the threshold. The [base-three certificate](proth_diffusion_pascalwheel.md)
applies unconditionally. Require \(3^{(N-1)/2}\equiv-1\bmod N\).
With \(D=2^s\) divide \((N-1)/D=x+Dy,\ 0\le x<D\).
Accept if \(y=0\) or \(x^2-4y\) is negative or nonsquare.
Indeed each prime divisor of a modular pass is one modulo \(D\)
by the order of three. A composite would give two factors
\(1+Da,1+Dc\) with \(a+c\le ac+1<D\), hence \(x=a+c,y=ac\).
Conversely a nonnegative square discriminant at positive \(y\)
gives those positive integers. Each prime passes by quadratic
reciprocity. Repeat any proof independently.

## The common series and the remaining address

Work over the binary field. Let \(c_t\) be the parity of positive
representations \(N_t=X_0^2+Y_0^2\) with \(2\le\nu_2(Y_0)<H+2\).
Put \(E(z)=\prod_{n>0}(1+z^n)\),
\(\Delta(z)=z E(z)^{24}=\sum_{j>0,\ j\ {\rm odd}}z^{j^2}\).
Let \(Q\) invert \(\Delta\) under composition and \(f=E(Q)\).
Define \(S_{p,r}F=\sum_{j\ge0} F_{pj+r}X^j\),
\(\Lambda_i=S_{2,i}\) and
\[
 P=2^{s-3},\quad e=2(P-1)/3,\quad e_a=2(4^a-1)/3,\qquad
 A_H(X)=\sum_{a=0}^{H-1}X^{e_a}.
\]
The [pentagonal identity](proth_diffusion_pascalwheel.md) reads
\[
 c_t=[z^{e+P(u+Lt)}]E(z)^{17} A_H(\Delta(z)).
\]
It uses the fact that neither coordinate can be divisible by three.
For one shared series and two transitions take
\[
 B=f^{16} S_{P,e}(f A_H),\qquad
 \Gamma_0 F=\Lambda_0 F,\quad
 \Gamma_1 F=f^{12}\Lambda_1 F.
\]
Writing \(u_i\) for bit \(i\) of \(u\), compute
\[
 V_u=\Gamma_{u_{m-s-1}}\cdots\Gamma_{u_1}\Gamma_{u_0}B,\qquad
 \boxed{\displaystyle c_t=[z^t]V_u(\Delta(z)).}                     \tag{1}
\]

For a proof, substitution of \(\Delta\) preserves a Laurent constant
term. Each nonzero integer power of \(\Delta\) has all its degrees
of the same two-adic valuation as the power, by Frobenius and odd
support. Thus the coefficient at \(n=e+Pj\) equals
\([X^n]f^{17+24n} A_H\). Now \(17+24n=1+P(16+24j)\).
Pull the powers of \(P\) through the section to obtain
\([X^j]f^{24j} B=[z^j]B(\Delta(z))\). Finally split
\(F=F_0^2+XF_1^2\). The odd part after substitution and division
by \(z\) has square root \(E^{12}F_1(\Delta)\), giving (1).

The first 110,730,944 bits in (1) follow the alternating digits
of \(e\), with only 36 input shifts. The next **221,461,862**
bits specify a random address. For any row the first occupied bit
of \(V_u\) equals the first nonzero \(c_t\), since \(\Delta=z+O(z^9)\).
This leads to two ways of using (1).

* For the leading term alone, request the order of \(V_u\) capped at
  \(T\). Discard the row on zero order, no term below \(T\), or a
  selected number divisible by a prime through 4,096.
* For a full row restore (1) through degree \(T-1\). Ignore position
  zero and skip every marked number failing the same small-prime screen.
  Take the first remaining mark.

Stop at the first proposal across rows and allow one proof attempt.
Even under the first rule, a row rejected on a composite could have
contained a prime. The probability calculation pays for this.

### Restoring a supplied row in place

For a descending power of two \(h=T/2,\ldots,1\), multiply just
the terms with bit \(h\) set in their index by
\[
          (\Delta/z)^h=\sum_{n\ge0}z^{4h n(n+1)}.
\]
The positive shifts are multiples of \(8h\), so every lower bit
is preserved for its future turn. Each original monomial \(X^i\)
therefore becomes \(\Delta^i\). Skip shifts beyond the precision.
Process tiles from high indices to low, committing a tile after
all its sources have been used. A tile takes 1,024 machine words
of scratch space. The total is \(O(T^{3/2}/64)\) packed word shifts
plus the tile and mask work.

## Prime probability with a fixed step

Unlike the wheel, this grid fixes the slope. To bound dependence
we use a Selberg upper bound on one prime given the other.
Use \(n=T-1\) and throughout the estimates allow
\(\epsilon=2^{-80}\) at the indicated aggregated steps.
For \(Z\) the prime count at \(t\ge1\) put
\[
 \lambda=\frac{3n}{(m+29)\log2}-\epsilon,\qquad
 \lambda_+=\frac{3n}{(m+1)\log2}+\epsilon,\qquad
 \nu=\frac{1.112\cdot9 n(n-1)}{(m+1)\,27680000\,(\log2)^2}+\epsilon .
\]
Then
\[
 \lambda\le\mathbb E Z\le\lambda_+,\qquad
 \mathbb E[Z(Z-1)]\le\nu,\qquad
 \Pr(Z>0)\ge B_k=\frac{2k\lambda-\nu}{k(k+1)}.                    \tag{2}
\]
The last inequality follows from
\((Z-k)(Z-k-1)\ge0\) for integers \(Z\) and positive \(k\),
with equality in the indicator bound also at zero.

Use the explicit Dirichlet-GRH estimate in [Lee, Appendix A (39)](https://arxiv.org/pdf/2301.13457v2#page=24),
as specialized in the [wheel derivation](proth_diffusion_pascalwheel.md).
For a reduced class modulo \(q\), subtract \({\rm Li}(y)/\varphi(q)\)
from the prime count through \(y\). The error in absolute value is at most
\[
 \sqrt y\left(\frac{\log y}{8\pi}+\frac1{4\pi}+\frac6{\log y}
       +\left(\frac1{2\pi}+\frac3{\log y}\right)\log q\right).
\]
Here \(\log_2 q<166096419\), and all logarithms of endpoints in
base two are between \(m-200\) and \(m+29\). Thus the two-endpoint
error is below \(E_*=2^{166096419+30}\). Varying \(u\) at any fixed
eligible position gives a reduced progression modulo \(3\cdot2^s\)
of totient ratio \(1/3\). Use the interval from one step before the
first number, exclusive, to the last number, inclusive. Both endpoints
exceed \(2^{m+1}\). This proves the bounds for \(\mathbb E Z\).

For positions \(i\ne j\) put \(\delta=|i-j|\) and \(z_*=2^{27680000}\).
Among prime \(N_i\), impose \(r\mid N_j\) with squarefree \(r\le z_*^2\)
coprime to \(6\delta\). The difference is \(\pm3\cdot2^m\delta\).
CRT therefore selects one reduced class of \(N_i\) modulo
\(3\cdot2^s r\) on exactly the same interval. Its main term relative
to the original main term is \(\alpha(r)=1/\varphi(r)\).

Take squarefree \(d\le z_*\) coprime to \(6\delta\).
Put \(h(p)=1/(p-2)\) multiplicatively on that support and
\(G=\sum_d h(d)\). The [Selberg square](proth_diffusion_fareythin.md)
uses
\[
 w_d=\frac{\mu(d)h(d)}{G\alpha(d)}
      \sum_{\substack{j\le z_*/d\\(j,6\delta d)=1\\ j\ {\rm squarefree}}} h(j).
\]
It has \(w_1=1,\ |w_d|\le1\) and
\(\sum_{d,e} w_dw_e\alpha([d,e])=1/G\).
Indeed \(\alpha([d,e])=\alpha(d)\alpha(e)\sum_{r\mid(d,e)}1/h(r)\)
and the inner sum of \(w_d\alpha(d)\) over \(r\mid d\) is
\(\mu(r)h(r)/G\) by inversion. The square of the sum over
\(d\mid N_j\) bounds the prime indicator from above.
Keep the common logarithmic integral through this signed sum.
After collapsing it, the per-pair estimate is
\[
       \Pr(N_i,N_j\text{ prime})\le
       \frac{3}{(m+1)\log2}\frac1G + z_*^2 E_*/L .
\]
Even after summing over \(T^2\) pairs the error is below \(\epsilon\).

Grouping integers by radical gives
\[
 G\ge\sum_{\substack{d\le z_*\\(d,6\delta)=1}}\frac1d
 \ge\frac{\varphi(6\delta)}{6\delta}\log z_* .
\]
The second step strips powers of primes dividing \(6\delta\)
from the harmonic sum. Write \(g(\delta)=\prod_{p\mid\delta,p\ge5}p/(p-1)\).
For either side of a fixed position, the mean of \(g\) over a prefix
of positive gaps is at most
\(\prod_{p\ge5}(1+1/(p(p-1)))<1.112\) by expanding over squarefree
divisors. The replay uses primes through 997 and bounds the tail
by \(\exp(1/997)\). This proves (2). The deep sieve enters only
the mathematical bound.

## Which errors can change the choice?

Let \(p_*=3/((m-200)\log 2)\). Across all \(T\) positions the expected
numbers of composite full-parity marks and of such marks passing
the screen are bounded respectively by
\[
 F=T\left(p_*(\pi^2/9-1)+2^{-50}\right)+\epsilon,\qquad
 F_*=T\left(p_*/4096+2^{-50}\right)+\epsilon.                       \tag{3}
\]
The prime probability at position zero is at most \(p_*+\epsilon\).
Indeed all norms below \(2^{m-100}\) occupy less than \(2^{-100}\)
of a draw at position zero, and the other positions lie above it.
For the remaining interval a composite full mark must have form
\(p w^2\) with \(p\) prime and \(w>1\) coprime to six, by the
[two-square theorem](proth_eta.md). The norms are nonsquare modulo
three. For each \(w\le2^{50}\) the prime lies in one reduced class
modulo \(3\cdot2^s\). Divide the interval by \(w^2\), using lower
endpoint \(2^{m-100}/w^2\) and upper endpoint at most
\(3T2^m/w^2\). The mean is at most \(Tp_*/w^2+E_*/L\).
Sum over \(w\) using
\(\sum_{(w,6)=1}w^{-2}=\pi^2/9\), or over \(w>4096\) for
a screened mark. For larger \(w\) there are at most \(TL/w^2+1\)
possible addresses over the concatenated interval. The extra
\(\sqrt{3T2^m}/L\), GRH errors and discarded small interval fit
inside the indicated slack.

The probability of any omitted point is at most
\[
                         U_H=\frac{\pi T}{3\cdot2^H}+\epsilon.       \tag{4}
\]
Use the [signed circle count](proth_diffusion_pascalwheel.md) with
no odd wheel. Choose the sign of \(X_0\) to be one modulo four
and \(Y_0>0\). For \(A=2^{H+2}\) and \(Q_0=2^{s-1}\), each of
\(Q_0/A\) allowed values of \(Y_0\bmod Q_0\) has one signed odd
square root modulo \(Q_0\) satisfying the norm condition modulo \(2^s\).
There are four pairs modulo three. In the upper half disk of radius
\(R=\sqrt{3T2^m}\) the mean bound is
\(4(Q_0/A)(\pi R^2/2+128R\cdot3Q_0)/(L(3Q_0)^2)\).
The boundary contribution is below \(\epsilon\). Each point gives
at most one pair \((u,t)\).

## One attempt over independent rows

For a correct proposal use \(p=B_k-U_H-F-p_*-\epsilon\) for the
leading term only, or \(p=B_k-U_H-F_*\) for the full readout.
An incorrect proposal in either case has probability at most
\(q=U_H+F_*\). With \(j\) independent rows, stop at the first proposal.
The lower bound is \(p(1-(1-p-q)^j)/(p+q)\), by summing a geometric
series and monotonicity in the two proposal probabilities.

| Input | \(b\) | \(k\) | Rows | Selection floor | Seconds per row at 3× / 4× |
|---|---:|---:|---:|---:|---:|
| First term | 23 | 2 | 20 | 51.5039% | 899,949 / 674,349 |
| Complete | 25 | 6 | 11 | 51.2930% | 1,636,272 / 1,226,090 |
| Complete | 26 | 12 | 10 | 50.2249% | 1,799,899 / 1,348,699 |

The last column assumes 1,000 setup seconds and two proof runs each
costing three or four times the 2,256,001-second Mersenne reference.
These are budget limits for acquisition and all remaining overhead.
The proof time on this family and the central projection time are
unmeasured. A successful claim also requires priority and publication.
[EFF rules](https://www.eff.org/awards/coop/rules)

## Checks

The replay matched 9,984 parity bits over 432 reduced rows using (1),
pentagonal multiplication, rotated theta classes and direct square
enumeration. Base-three proof decisions agreed with FLINT throughout.
The 2,564 prime occurrences include repeated inputs under different
cutoffs. The trial bound on these small examples was 31. There were
1,816 nonempty positions of even multiplicity. In **137 rows** the
first occupied position canceled. There were 10 empty rows and 182
with a mark at zero. The two rules produced different proposals on
212 rows. The small success counts have no role in (2)–(4).
The signed Selberg calculation included 2,747 exact weight pairs.
Independent review checked the address positions and probability bounds.

On the M4, reversion used 0.29286 CPU seconds, shared sections
0.31541, branches and readout 0.07304, direct enumeration 0.05984
and direct certificates 0.00527. The direct route was faster.

The packed decoder matched 4,032 scalar Horner coefficients. For the
25-bit test the input was \(1/(1+X+X^2)\) through 33,554,432 bits.
The input and output had weights 22,369,622 and 16,776,826. A separate
tiled multiplication verified every bit of
\(Y(1+\Delta+\Delta^2)=1\) through that precision in 1.98654 CPU
seconds. The full replay took 2.83391 Python CPU seconds, 4.07 elapsed
including compilation. Peak Python and child memory were 96,059,392
and 110,657,536 bytes. This run used one low-priority thread and zero
GPU or cloud time. Exploratory checks were additional.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_diffusion_pascalrow.py
~~~
