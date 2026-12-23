# Two neighboring traces after the second reduction

## Adaptive observations on every rounded grid · 2026-12-19

Freeze the offsets of any [dyadic grid](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcycle.md).
Draw only the common anchor uniformly. At prefix length 29,
write \(j_e\) for the current index on the [trace-four ladder](quadratic_line_radius_strip_singular_grid_cmspinoddthreeprice.md).
Give the ranker **all** these indices and the ability to query
the low \(b\) bits of both actual Euclidean remainders
\[
           U_{j_e}\bmod N_e,\qquad U_{j_e+1}\bmod N_e
\]
at up to \(s\) distinct slots. Slots can be chosen adaptively,
including slots whose indices coincide. Interleave arbitrary
anchor remainder queries with lcm at most \(2^{1024}\) on
each path. Allow independent training, unrestricted processing
of the answers and six proof attempts with pass/fail feedback.
The selected slots need not be queried slots.

| Slots \(s\) | Bits per neighbor \(b\) | Fourier cost \(d_0\) | Cancellation \(E\) | Sieve \(z\) | Chance of at least one prime below |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 2,048 | 1 | 4 | 25,950 | 2,000 | .079 |
| 1,024 | 8 | 5 | 54,500 | 13,000 | .0121 |
| 512 | 32 | 5 | 111,600 | 35,000 | .0045 |
| 256 | 256 | 8 | 226,400 | 44,000 | .00356 |
| 32 | 8,192 | 12 | 1,880,000 | 650,000 | .000241 |
| 1 | 1,000,000 | 19 | 3,999,900 | 950,000 | .000165 |

These are upper bounds averaged over the actual anchor. They
require neither independent labels nor a prime density model.
The [first-reduction analysis](prime_trace_feature.md) covers
a separate information set. Here the earlier prefix indices
are available, with no extra oracle for the first quotients.

## Phases and spacing

Use \(H=332192808,\ X=2^H,\ n=166096853,\ K=2^n\),
\(D=2^{166094357}\), \(m=2DW\) for the odd primorial
through 1129. Write \(a\in[0,K)\) for the integer anchor,
\(N_e=A_e+ma,\ x_e=A_e/X,\ t=ma/X,\ \kappa=mK/X\).
Then \(2^{-8}\le\kappa<2^{-7}\) and
\(3/4<x_e+t<7/8\). For distinct slots,
\[
                         |x_e-x_f|>2^{-2472}.               \tag{1}
\]
Indeed the [rounding formula](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcycle.md)
gives \(P(A_e-A_f)=8X(h_e-h_f)-(u_e-u_f)\)
with \(P<2^{2472}\), \(|u_e-u_f|<48mP<X\).
The integers \(h_e,h_f\) differ modulo every changed
denominator prime since its own numerator is nonzero
there and every other summand vanishes there.

Set \(\alpha=2+\sqrt3,\ U_j=(\alpha^j+\alpha^{-j})/2\).
The index \(j_e=\lfloor 2^{29}(N_e+1)/X\rfloor\)
is at least 402653184 and \(j_e+1\le469762049\).
Across all slots the index vector has at most \(2^{54}\)
intervals of constancy, by adding the cuts on the line.
As \(N_e=-1\bmod D\) and \(b\le\log_2 D\), the low
bits sought are \(U_i+\lfloor U_i/N_e\rfloor\bmod2^b\).
A specified answer therefore asks whether
\(\{U_i/(2^bN_e)\}\) lies in a specified half-open
interval of width \(2^{-b}\). This reformulation is valid
even though the quotient has more than \(\log_2 D\) bits.

On one index interval consider a nonempty set of \(v\le s\)
active slots and any real \(\xi\). Put \(L=2^{b+30}\),
choose integers \(|h_i|,|k_i|<L\) with each pair nonzero
as a vector, and set
\[
  w_i=\frac{h_i U_{j_i}+k_i U_{j_i+1}}{2^bX},\qquad
  f(a)=\xi a+\sum_{i=1}^v\frac{w_i}{x_i+t}.
\]
The integer norm
\((h_i+k_i\alpha)(h_i+k_i/\alpha)=h_i^2+4h_ik_i+k_i^2\)
is nonzero, so \(|h_i+k_i\alpha|>1/(2L)\).
The conjugate term in the trace has magnitude at most
\(2L\alpha^{-j_i}\) before halving. Consequently
\[
     |w_i|>\frac{\alpha^{j_i}}{8L\,2^b X}
               >2^{422781870-2b},\qquad |w_i|<2^{560355120}.
                                                               \tag{2}
\]
Use \(2^{15/8}<\alpha<2^{19/10}\) by taking eighth
and tenth powers. The endpoints in (2) use \(b\le10^6\).
This step prevents cancellation between neighbors even
when the retained Fourier frequencies are very large.

The fourth derivative is
\[
              f^{(4)}(a)=24(m/X)^4
                            \sum_i w_i(x_i+t)^{-5}.          \tag{3}
\]
It has magnitude below \(2^{-100000000}\) by (2).
Third derivatives can exceed one. For example, take
every numerator at its permitted maximum and the all-one
slot. Each offset then exceeds \(.99Y\), so \(N_e>5X/6\).
For the single trace with \(h=1,\ k=0,\ b=1\),
the index exceeds \(447392425\). The lower estimate
\(\alpha>2^{15/8}\) gives \(|f^{(3)}|>1\).

## Fourth derivative estimate with an arbitrary linear twist

Write \({\rm e}(y)=\exp(2\pi i y)\). On any subinterval
\(I\subset[0,K)\) where a real \(C^4\) phase satisfies
\[
  2^{-300000000}\le\lambda\le |f^{(4)}|\le2\lambda
                                            \le2^{-100000000},
\]
one has
\[
      K^{-1}\left|\sum_{a\in I\cap\mathbb Z}{\rm e}(f(a))\right|
                                               <2^{-4000000}. \tag{4}
\]
The normalization is by the full \(K\) even on short intervals.

First, if \(\mu\le |g''|\le2\mu\) with
\(\tau=\sqrt\mu<1/4\), the unnormalized sum on any such
interval is bounded by \(100(K\sqrt\mu+1/\sqrt\mu)\).
In fact \(g'\) is monotone with range at most \(2\mu K\).
The part within \(\tau\) of an integer has at most
\(2\mu K+2\) components, each of length at most \(2/\tau\).
Each remaining component has consecutive phase increments
\(\delta_j=g(j+1)-g(j)\) monotone in
\([k+\tau,k+1-\tau]\) for a fixed integer \(k\).
Telescope \({\rm e}(g(j))-{\rm e}(g(j+1))\) against
\[
             (1-{\rm e}(\delta_j))^{-1}
                      =\tfrac12+\tfrac i2\cot(\pi\delta_j).
\]
The endpoint moduli are at most \(1/(4\tau)\), and total
variation is at most \(1/(2\tau)\). Including the last
term gives at most \(2/\tau\) on that component. Adding
the bad points proves the stated estimate.

For a unit-modulus sequence supported on an integer
interval of at most \(K\) positions, let \(S\) denote its
sum and \(S_u\) the sum of its products with the conjugate
shift by \(u\), extending by zero. Cauchy–Schwarz on
\(B=2^{20000000}\) translated copies gives
\[
        |S/K|^2\le 2/B+4\max_{1\le u<B}|S_u/K|.
\]
Indeed the summed copies have support at most \(K+B\),
diagonal contribution at most \(BK\), and off-diagonal
contribution at most \(2\sum_{u=1}^{B-1}(B-u)|S_u|\).
Apply this twice. Each nonempty double shift \(u,v\)
has phase with second derivative equal up to sign to
the integral of the fourth derivative on a rectangle
of side lengths \(u,v\), evaluated at translated arguments.
All those arguments are in \(I\), so the derivative has
constant sign and magnitude between \(uv\lambda\) and
\(2uv\lambda\). Here
\(2^{-300000000}\le uv\lambda\le2^{-60000000}\).
The preceding second derivative bound divided by \(K\)
is below \(2^{-16090000}\). Taking the two square roots
proves (4). The linear term never affects the bounds.

## Close slots and small fourth derivatives

Put \(A=364387444\). When \(|f^{(4)}|<2^{-300000000}\),
the polynomial
\[
       P_0(t)=\sum_i w_i\prod_{j\ne i}(x_j+t)^5
\]
satisfies \(|P_0(t)|\le 2^A\) by (3), since
\(4n+32-300000000=A\) and all denominators before
clearing are below one. Its degree is at most \(D_0=5(v-1)\).
For \(v=1\), (2) already rules out this case.

Suppose \(|P_0|\le2^A\) on an interval
\([t_0,t_0+\ell]\) of positive length in the physical range.
Interpolate \(P_0(t_0+\ell u)\) at \(u=j/D_0\),
\(0\le j\le D_0\). The sum of absolute coefficients
is at most
\[
     2^A\,2^{D_0} D_0^{D_0}
                 \sum_{j=0}^{D_0}\frac1{j!(D_0-j)!}
                   \le 2^A\,12^{D_0}.
\]
This is the product bound for the Lagrange numerators,
using \(D_0!\ge(D_0/{\rm e})^{D_0}\) with Euler's number.
Write \(y_i=x_i+t_0\). The power series of
\(\prod_i(y_i+\ell u)^{-5}\) has absolute coefficient
sum at most \(\prod_i(y_i-\ell)^{-5}<2^{5v}\) since
\(\ell<2^{-7}\). Multiplication and comparison of the first
\(v\) Taylor coefficients gives
\[
   \left|\sum_i w_i y_i^{-5-r}\right|
       \le 2^{A+25v}\ell^{-r}\qquad(0\le r<v).
\]
The omitted divisor \(\binom{4+r}4\) only improves the bound.

To isolate term \(i\), combine these moments with the
coefficients of \(\prod_{j\ne i}(u-1/y_j)\).
Their absolute sum is below \(3^{v-1}\) for \(v\ge2\).
By (1) each \(|1/y_i-1/y_j|>2^{-2472}\).
Consequently
\[
      |w_i|\le 2^{A+2500v}\ell^{-(v-1)}.
\]
In particular for \(s\ge2\) all such intervals have length
at most \(2^{-T}\) where
\[
                T=\frac{58394000-2b-2500s}{s-1}.
\]
Using only \(v\) moments here avoids multiplying the
denominator of this exponent by five.

The set \(|P_0|\le2^A\) has at most \(2D_0+1\) interval
components including isolated points. Its fraction of integer
anchors, normalized by \(K\), is at most
\((10s+1)(2^{8-T}+1/K)\). For the remaining points use
the dyadic fourth derivative ranges from (4). There are
fewer than \(2^{28}\) such ranges. Equating (3) to a signed
endpoint clears to a polynomial of degree at most \(5v\);
each range takes fewer than \(2^{17}\) intervals counting
boundary ties separately. One can apply (4) on the full
bands \(|f^{(4)}|\ge2^{-300000000}\), bounding the omitted
smaller-derivative part by the polynomial sublevel count.
Thus on any index interval, for any one active harmonic
combination, the sum divided by \(K\) is bounded in modulus
by \(2^{-E}\) for the tabulated \(E\). It suffices to use
\(\min(3999900,\lfloor T\rfloor-50)\) for \(s\ge2\),
and \(3999900\) for \(s=1\).

## Majorizing all adaptive answers and actual prime incidence

For one interval of width \(2^{-b}\) on the circle,
enlarge it by \(\rho=2^{-b-16}\) at both ends. Convolve
its indicator with
\[
          F_L(u)=L^{-1}\left|\sum_{j=0}^{L-1}{\rm e}(ju)\right|^2
\]
and divide by \(1-2^{-15}\). The result is a nonnegative
majorant since \(F_L\) integrates to one and its tail for
\(\|u\|\ge\rho\) integrates to at most \(1/(2L\rho)=2^{-15}\)
by \(|\sin\pi u|\ge2\|u\|\). Its mean is
\(2^{-b}(1+2^{-15})/(1-2^{-15})\). Across at most 4,096
words the correction factor stays below 1.29. Its Fourier
absolute coefficient sum is at most
\[
       \frac{1+(2/\pi)(1+\log L)}{1-2^{-15}}<2^{d_0}
\]
by integrating the nonconstant interval characters. Every
frequency has magnitude below \(L\) as required in (2).

Freeze independent coins and follow the all-failure proof
path. A first prime attempted must be on its list. On one
index interval and leaf, let \(p\le s\) be the number of
distinct slots queried and let \(a=c\bmod q\) be the
resulting remainder condition. The reference masses
\(2^{-2bp}/q\) sum to at most one on the tree. Indeed one
may simulate the two words at each new slot by independent
fair bits and the remainder answers by a separate uniform
integer modulo the lcm of all moduli in the finite tree.
Inconsistent leaves can be discarded. This argument
allows each answer to determine the next query.

For one selected label \(N=A_e+ma\), use the
[Ramanujan square](selector_sieve.md) over squarefree
\(d\le Z=2^z\) coprime to \(mq\),
\[
        U(N)=\left(\frac1G\sum_d\frac{\mu(d)c_d(N)}{\varphi(d)}
              \right)^2,\qquad G=\sum_d\frac1{\varphi(d)} .
\]
Here \(c_d\) is the sum of primitive additive characters
modulo \(d\). This square is one at prime labels, with
constant Fourier coefficient \(1/G\) and absolute coefficient
sum at most \(Z^2\). The constant follows by pairing opposite
reduced fractions, and each inner summand before normalization
has absolute coefficient sum one. Grouping the harmonic sum
through \(Z\) by its radical gives
\[
      1/G\le\frac{mq}{\varphi(mq)\log Z}<\frac{14}{z\log 2}.
\]
Indeed \(m/\varphi(m)<12.59690\) and \(q\le2^{1024}\)
adds at most 102 primes above 1129, at a cost below
\(\exp(102/1129)\).

Multiply \(U\) by the word majorants and the exact
remainder indicator. Expand the latter as an average of
\(q\) characters. With a nonzero word harmonic the added
linear frequencies preserve the bound \(2^{-E}\).
With all word harmonics zero, the only constant comes from
the zero sieve and remainder frequencies since the sieve
denominators are coprime to \(mq\). Other linear phases
have denominator at most \(qZ^2\), hence geometric sum
divided by \(K\) at most \(qZ^2/K<2^{-E}\).

For an index interval with \(l\) integer anchors the
constant contribution is at most
\((l/K)1.29\,2^{-2bp}/(qG)\).
The total error per leaf is at most
\(2^{2p d_0+2z-E}\). Divide by the reference mass
and sum over the at most \(2^{54}\) index intervals.
The resulting unconditional bound per choice is
\[
       1.29\,\frac{14}{z\log2}
          +2^{54+1024+2s(b+d_0)+2z-E}.
\]
The error exponent is below \(-300\) throughout the
table. Multiplication by six gives the stated ceilings.

## Cost and scope

The ordinary ladder through bit 29 takes 28 updates,
56 squares and 112 linear operations. The [full-width
proxy](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearband.md)
gives .3746–.4866 T4 seconds per queried slot for that
arithmetic, or under 997 seconds for 2,048 slots at the
upper rate. Reuse and shorter early arithmetic could
reduce this component. Extraction, traffic, ranking,
retries, the 77.165–96.389 projected proof and replay
days and the reserves still enter a complete price. The
ceiling grants every observation for free. No training,
hardware trials, holdout labels or independent numerical
replay entered these analytic bounds.

The result leaves open a ranker that queries many more
closely spaced slots, returns data beyond the two low
words or uses later modular steps. Its close-slot estimate
uses only (1). A stronger typical-grid spacing estimate or
a separate treatment of small clusters could extend it.
