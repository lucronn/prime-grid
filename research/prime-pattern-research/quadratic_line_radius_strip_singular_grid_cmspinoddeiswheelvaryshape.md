# Two short pieces of a long triangular stride

## Paper proposal · 2026-12-19

In [the shared twisted word](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarytwist.md)
the Jacobi cube needs an integer dilation. Its multiplier can be a
general positive integer \(W\) in place of the square \(w^2\).
This makes the two-position displacement **linear** in a random
parameter. It then suffices to reproduce geometric sums to small
absolute error at all real frequencies. A random small denominator
gives a multiplier with two short pieces after one exact change of
variable.

The prediction is a fixed middle string of more than 111 million
bits in the section addresses of each row, with at most one borrow
threshold. The construction retains the two-center probability
bound under Dirichlet GRH. It simplifies generating the addresses
and allows the same long sequence of binary sections at each
address within a piece. Computing that sequence on the required
inputs remains open.

## Dilation and centers

Use the notation of the [averaged sampler](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryaverage.md)
and the six [twisted-word prices](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarytwist.md).
In particular
\[
\begin{gathered}
 X=2^{332981292},\quad D=2^{111490646},\quad Z=X/D,\quad
 H=3\sqrt Z/16,\quad A_{\rm ref}=6DH^2,\quad n=2^{22},\\
 M=\prod_{5\le p\le B}p,\quad m=\lceil\log_2 M\rceil,\quad
 Q=3M/\varphi(M),\quad e=\lfloor(109960000-m)/2\rfloor,\quad
 F=2^e,\quad L=6DF^2 M,\quad T=Z/(F^2 M),\\
 G=2^{\lfloor\log_2 T\rfloor-44},\quad
 T_1=2^{\lfloor\log_2 T\rfloor},\qquad
 Y=2^\ell=T_1/2^{250},\qquad P=2^{5504}.
\end{gathered}
\]
Here \(\log_2 G\) equals 111,530,602 or 111,530,603,
and \(\ell\) equals 111,530,396 or 111,530,397.
Put the entire wheel in the dilation. Choose \(A_*\) uniformly
from lifts in \([A_{\rm ref},A_{\rm ref}+L)\) of the classes
\[
             A_*=5D-1\bmod6D,\qquad (A_*,M)=1.
\]
Choose a uniform unit independently at each wheel prime and
a uniform lift among the \(F^2\) choices over the class modulo
\(6DM\). This needs one CRT list. Independently draw uniform
\(\kappa\bmod8\) and \(u_0,u_1\in[0,G/8)\). Use
\[
 A_j=A_*+L(\kappa+8u_j),\quad
 d_i=(4i+1)^2,\quad N_{ji}=A_j-LW d_i,\quad -n/2\le i<n/2.
\]
The multiplier draw is independent of these variables. Define
\[
 W_{\rm ref}=\frac{A_{\rm ref}}{4n^2 L}=\frac{9T}{2^{54}},
 \quad c=\left\lceil\frac{W_{\rm ref}}{2Y}\right\rceil,\quad
 W_*=2Yc+3,\qquad W=W_*+2t,\quad 0\le t<Y .                \tag{1}
\]
First consider uniform \(t\). The shorter draw below uses the
same range. Since \(0<W-W_{\rm ref}<5Y\), we have
\(W/W_{\rm ref}<1+2^{-190}\).
Also \(A_{\rm ref}\le A_j<A_{\rm ref}+X/2^{40}\).
The inner absolute roots are at most \(2n-1\) and all exterior
ones at least \(2n+1\). Thus \(LW d_i<A_j\) selects exactly
the specified indices and
\[
       X/2^{26}< A_{\rm ref}/(2n)<N_{ji}<X/4.
\]
Every label is a unit modulo \(L\), lies in the classes
\(7\bmod24\), \(D-1\bmod2D\), and clears the digit threshold.
No quadratic nonresidue condition is needed on the center.

## A short draw with uniformly small additive error

Independently sample eight uniform primes congruent to five
modulo six in \([2^{62},2^{63})\), with replacement. Let
\(b\) be the **square** of their product. Draw \(a\)
uniformly modulo \(b\) in \([0,b)\), and set
\[
                 t=\lfloor Ya/b\rfloor,\qquad v=Ya\bmod b.
\]
The odd integer \(b\) is between \(2^{992}\) and \(2^{1008}\).
There is no primality requirement on the product. For every
real \(\theta\), writing \(\mathrm e(x)=\exp(2\pi\mathrm i x)\),
\[
 \left|\mathbb E\,\mathrm e(\theta t)
        -\frac1Y\sum_{l=0}^{Y-1}\mathrm e(\theta l)\right|
                                                 <2^{-232}. \tag{2}
\]
The expectation here is over the whole draw, including the
denominator. This controls the particular exponential tests
used in the pair proof. The distribution on the full interval
can still have very small support.

To see (2), fix \(1\le j<Y\). Given \(b\), \(v\) is uniform
modulo \(b\) and \(t=-\overline b v\bmod Y\), with
\(b\overline b=1+sY\). The mean of \(\mathrm e(jt/Y)\) is
therefore the length-\(b\) geometric mean with frequency
\(-(js+j/Y)/b\). Let \(k\) be the least absolute residue
of \(js\bmod b\). For \(|k|\ge2\), the distance of
\(js+j/Y\) from \(b\mathbb Z\) is at least \(|k|-1\).
The geometric mean therefore has magnitude at most
\(1/\max(1,|k|)\) in every case. Necessarily
\(b\mid j+kY\) with \(|k|<2^{1008}\).

Each such integer \(j+kY\) is nonzero with absolute value
below \(2^{\ell+1009}\) and has fewer than \(2^{21}\)
distinct prime divisors of size at least \(2^{62}\).
For the supply of primes use the
[explicit cyclotomic estimate, equation (39)](https://arxiv.org/pdf/2301.13457v2#page=24)
for \(\mathbb Q(\zeta_3)\), in the class two modulo three.
At either endpoint \(x\) the error relative to
\(\operatorname{Li}(x)/2\) is bounded in absolute value by
\[
 \sqrt{x}\left(\frac{\log x}{8\pi}+\frac1{4\pi}+\frac6{\log x}
    +\left(\frac1{2\pi}+\frac3{\log x}\right)\log3\right)
       <4\sqrt{x}.
\]
The main term for the interval is at least
\(2^{62}/(2\log(2^{63}))\), leaving more than \(2^{55}\)
primes after both errors. All are five modulo six.
For a fixed \(k\), all eight prime draws must divide \(j+kY\),
with probability at most \(2^{-272}\). Sum with the geometric
weight just obtained. The factor is bounded by
\(1+2(1+1008\log 2)<2^{12}\), so every nonconstant discrete
Fourier mean is below \(2^{-260}\) in magnitude.
Expand the real twist on
\(\mathbb Z/Y\mathbb Z\). The normalized coefficient at
\(j\) has magnitude at most
\(\min(1,1/(2Y\|\theta-j/Y\|))\), taking one at zero
distance. Ordering on both sides of \(\theta\) costs at
most \(2+2(1+\log Y)<2^{28}\) in total. Subtracting
the constant coefficient gives (2).

For implementation, uniform rejection on odd 63-bit integers
in that interval, testing the residue before primality, has
acceptance probability above \(1/64\). A cap of
\(2^{14}\) candidates for each prime loses less than
\(8\exp(-256)\). One may test the small candidates exactly
or couple this ideal draw to 128 independent uniform strong
probable-prime tests on each surviving candidate. The latter
adds at most \(8\cdot 2^{14}4^{-128}<2^{-237}\) by the
usual one-quarter bound for odd composites. This debit concerns
sampling only. Proof of a discovered prime still uses the
deterministic certificate. Uniform integer ranks can use
bit-length rejection with 512 attempts, including cap losses
for the small tests, \(a\), and the CRT unit draws. The
combined additional loss is below \(2^{-200}\).

## Why the prime moment certificate survives

The local distribution is simpler here than in the averaged
square proof. For any \(t\), the probabilities on the shifted
classes \(A_*-LW d_i\bmod L\) are exactly
\(1/(F^2\varphi(M))<2^4/(F^2 M)\) on the allowed classes.
The reference endpoints for different \(A_*\) are within
one step of \(L\). At fixed \(t\), adjoining \(\kappa\)
divides the maximum mass by eight. Thus the
[common-class first-moment proof](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarytwist.md)
applies with these smaller constants. In detail, take the
reference endpoint \(A_{\rm ref}-LW d_i\) and an interval
of length \(LG\). Each actual initial term moves by less
than \(8L\). The [simultaneous discrepancy bound](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarycharacter.md)
at modulus \(8L\) gives root mean square of the per-visit
log-weight error at most
\[
       \frac 8G\left(2^{107}\sqrt{X/(8F^2 M)}+2^{30}\right)
                                                    <2^{-19000}.
\]
Use \(F^2 M G^2/X>2^{39910}\). The original union
at threshold \(2^{-1500}\) costs below \(2^{-17000}\).
Since this holds for every fixed \(t\), it holds for the
short draw as well. The conditional supply on good shared
classes remains above \(2^{111530570}\) primes per position
before the distance cut.

For distinct \(i,j\) in one row, write \(\delta=d_i-d_j\),
\(J=\lfloor T/2^{200}\rfloor\), \(C_i=A_*-LW_*d_i\).
For the marginal row \(k=\kappa+8u\) is uniform below \(G\).
Then \(N_i=C_i+L(k-2d_i t)\), with \(2d_i t<J\).
The [pair integral](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarypure.md)
on the enlarged prime index interval \([-J,G)\) uses
the same prime sums \(S_i,S_j\) independent of \(t\), and
the third factor is now \(Y\mathbb E\,\mathrm e(2\delta t\alpha)\).
By (2) and \(\int|S_i|^2<2^{60}G\), replacing this third
factor by the uniform geometric sum changes the integral
by less than \(2^{-172}GY\). This is a bound on the
enlarged integral. The original weighted count is at
most that integral by nonnegativity before replacement.

Use the same reduced arcs \(|\beta|\le P/(qT_1)\),
\(q\le P\). Off these arcs, the nearest point to \(\alpha\)
of the form \(a/(2|\delta|)\) has reduced denominator
\(q\le 2|\delta|<2^{47}\). Thus
\(\|2\delta\alpha\|>P/T_1\), and the geometric sum has
magnitude below \(T_1/(2P)<2^{-5200}Y\). On the arcs
the uniform sum differs from
\[
       [q\mid 2\delta]\int_0^Y \mathrm e(2\delta x\beta)\,dx
\]
by at most \(2^8 q(1+T_1|\beta|)\), by periodic averaging
and \(2|\delta|Y<T_1\). Disjointness and the integrated
prime-error estimate (4) of the averaged proof still hold.
In that proof the class bound is now \(2^4/(F^2M)\) and
the endpoints move by less than \(L\).

At a surviving denominator \(q\) coprime to \(L\), the two
prime main terms require squarefree \(q\) and \(q\mid\delta\).
Here \(C_i-C_j=-LW_*\delta\), so the relative phase is
one for every numerator. Summing over reduced numerators
gives \(Q^2/\varphi(q)\). Plancherel costs \(Y(G+J)\)
per surviving integral. This is precisely the earlier factor
\(\prod_{p>B,\ p\mid\delta}p/(p-1)\). Since \(J/G<2^{-155}\),
the extra \(2^{-172}\) still fits the \(1+2^{-150}\)
joint upper. No pair asymptotic has been assumed.

For false marks and proof distance, condition on the wheel
class and the entire multiplier draw. The lift and the row
index together give \(F^2 G\) consecutive values of step
\(6DM\). The [averaged proof's charges](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryaverage.md)
therefore apply, with the original \(B=2^{19}\) allowance
at the smallest cutoff. Conditional on the shared variables
the two high indices are still iid. The tangent bound of the
twisted proof gives the same floors, including .5036524687
at \(2^{19}\) and .5329340506 at \(2^{23}\), subject to
the same execution, prior-discovery and reader conditions.

## Exact short-endpoint layout for the tagged answer

First form the tagged word with \(\mathcal X(\alpha q^{LW/3})^3\)
in place of the previous cube and the same tag parameters.
For every \(N=7\bmod24\), the [ordinary coefficient](quadratic_line_radius_strip_singular_grid_cmspinoddeisternary.md)
is \([q^N]\mathcal X(q)^7=\tau(N)/2\bmod2\).
For any sampled prime \(p\), write \(N=p^j m'\) with
\(p\nmid m'\). Then \(\tau(p^2N)-\tau(N)=2\tau(m')\).
If \(m'\) were a square, it would be one modulo 24.
Since \(p^2=1\bmod24\), this would give \(N=1\) or
\(p\bmod24\), impossible for \(p=5\bmod6\).
Thus \(\tau(m')\) is even. Iterating, including repeated
primes, proves
\[
           [q^{bN}]\mathcal X(q)^7=[q^N]\mathcal X(q)^7 .
\]
An alternative using the fourth power of any product coprime
to six has the same property by adding multiples of four
to the valuations. The square here halves the bit cost.

Consequently one can scale both centers and the cube
dilation by \(b\) while keeping the ordinary series itself
unchanged. The exact word at \(A_+=\max(A_0,A_1)\) is
\[
 [q^{bA_+}](q^{b(A_+-A_0)}+zq^{b(A_+-A_1)})
               \mathcal X(q)^7\mathcal X(\alpha q^{LbW/3})^3 .
\]
The cutoff is identical and the proof candidates are still
the original \(N_{ji}\). For \(P'=8L,\ r=(bA_0-L)\bmod P'\), define
\[
 U_r(s)=\sum_{\ell'\ge0}
      ([q^{r+P'\ell'}]\mathcal X(q)^7)s^{\ell'},\qquad
     H_j=(bA_j-LbW-r)/P',\quad H_+=\max_j H_j .
\]
This section includes the wheel. The two centers agree
modulo \(P'\) and \(W\) is odd. From (1),
\[
 bW=2Y C+D',\qquad C=bc+a<2^{1209},\quad
       D'=3b-2v\in(0,2^{1010}).
\]
Here \(c<2^{200}\). The common section gives the exact answer
\[
 \alpha^3 [s^{H_+}]
  (s^{H_+-H_0}+z s^{H_+-H_1})
           U_r(s)\,\Phi(\alpha^{24}s^{2YC+D'}).              \tag{3}
\]
The field tags are unchanged. An implementation retaining the previous section
of step \(48DF^2\) may instead include \(M\) in both
pieces of the stride and use its corresponding endpoints.
That version adds up to \(m\) bits to each piece.

Write \(T_k=k(k+1)/2\) for \(0\le k<n\), so
\(T_k<2^{43}\). The \(k\)-th address at row \(j\)
in \(U_r(s)\) is
\[
        H_j-2Y C T_k-D'T_k .
\]
Put \(J_0=2^{1200}\), \(J_1=2Y/J_0\), and split
\[
 H_j=2Y C_j+J_0D_j+E_j,\quad
       0\le D_j<J_1,\quad 0\le E_j<J_0.
\]
Since \(D'T_k<2^{1053}\), set
\(\epsilon_{jk}=[D'T_k>E_j]\), which changes at most
once as \(k\) increases. The three successive digits
from low to high have values
\[
\begin{aligned}
 &E_j-D'T_k+\epsilon_{jk}J_0,\\
 &(D_j-\epsilon_{jk})\bmod J_1,\\
 &C_j-C T_k-[D_j<\epsilon_{jk}].
\end{aligned}
\]
Thus all addresses in a row have one of at most two
middle strings, each of length \(\ell+1-1200\), greater
than 111,529,190 bits. The threshold formula is exact
even when the middle string borrows from the high one.
At a fixed multiplier and shared center class, \(H_j\)
equals a constant plus \(b u_j\) with uniform \(u_j<G/8\). Because
\(b\) is odd, \(E_j\) is uniform modulo \(J_0\). The
probability of any borrow in a row is below \(2^{-147}\).
No exception charge is needed when both cases are used.

## Price and next control

Once the section descriptors and the two endpoints
\(H_j\) are available, generating the changing parts of
each address takes only additions on at most 1,280-bit
words by the first and second differences of \(T_k\).
Each row stores its long middle word once. The pivot here
is the indexing cost. The \(2^{23}\) ordinary inputs,
their actual heights, and their field tags remain in the
answer. Forming an explicit dense series in (3) would
even increase its index by the factor \(b\).

For a cost control compare a streamed ordinary-address loop,
including any existing implicit addressing, with the exact
three-digit loop. In small examples verify both sides of
the borrow boundary and a borrow through a zero middle word.
For the actual reader a next test is whether the composed
Cartier operator on the common middle string can act on
the varying low sections of \(U_r(s)\) in bulk. Its input
cost and first scalar are unresolved. No acquisition,
proof-latency or end-to-end gain follows from addressing
alone. This paper proposal used no arithmetic runs, model
fitting, production labels or accelerators.
