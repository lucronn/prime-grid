# Evaluating the entire weighted interval

## Protocol · 2026-12-20

Continue the [Dolph window](prime_norm_window_moments.md)
on the scale-one [wide draw](prime_norm_window_wide.md).
Use the same three rows, positions, unit masks, one-based XOR
address, primary proof and independent replay. Keep the
probabilistic charge for all the spatial errors together.
Charge every new sum and any increased precision inside it.

* Cut the positive series in (4) at 256 before convolution
  and normalization. Keep both endpoint masses. Derive
  polynomial pieces without tabulating every index. Remove
  the whole interval by finite differences and, separately,
  by a residue contour through the two ends. Test a small
  radial shift that removes the apparent pole at the desired
  center. Price the contour edge integrals separately from
  the long arc. Check whether a deformed arc can lower the
  absolute integral after combining the masks.
* Test a direct rational replacement. Try using only a
  simple pole, its conjugate and the constant term.
  Combine a row and all its addresses by clearing one
  common denominator. Try an independent evaluator with
  a few moments of well-separated blocks and explicit
  treatment of nearby poles. Check inexpensive broad
  poles against the actual lattice support, even if the
  poles and coefficients may depend on the draw.
* Use exact or interval comparisons with the two-state
  recurrence, direct theta values, finite histograms and
  independent positive counts. Test endpoints, shifts,
  signs, the original center and all masks. Check smaller
  complete selections and both proof ladders. Include
  a repeatable control for all 67 production-size masks
  without generating any production-size labels. Run
  offline on a low-priority M4 thread. Record probes,
  failures and repeats. Retain the direct discovery
  estimate unless a full implementation beats it.

## Outcome

The finite sum through more than \(2^{332192793}\) angles
can be replaced to rounding accuracy by **nine integrals**
with degree at most 514. The endpoint contribution cancels
to sufficient accuracy after the four convolutions. This
saves the need to integrate the short edges at physical
size. A bounded analytic test still forces a large complex
absolute integral on every deformation of each long piece
in the right half-plane, even after combining the labels.

A different formula takes one common denominator for all
the addresses of a row. Only one simple pole pair per
slot needs to be near the real axis. All selector poles
can be moved far away or removed entirely. On two small
unmodified input histograms the rational reader matched
234 mask totals and all 6,174 candidate selections. The
histogram itself is expensive. Both the sharp poles and
the long integrals still lack an affordable evaluator.

## From the original angular weights to ten knots

Use \(H=332192840,\ X=2^H,\ Y=8\cdot3^{209590327}\),
\(2^{H-30}<Y\le M<2Y<X,\ G=4210802\). With the
[scale-one wheel](prime_norm_window_wide.md) \(m\),
let \(P=m\lceil4Y/m\rceil\) and
\[
 \alpha=\pi G/P,\quad \eta=\sin^2\alpha,\quad
 d=16P/G,\qquad b=3P/(4G),\qquad D=d+2(b-1).
\]
These are integer widths. In fact \(4G=8\cdot1451^2\)
divides \(m\), since 1451 is inert and its square lies
below 8,552,724 while its cube exceeds this bound.
The wheel gives \(r_2(M+h+\ell P)=0\) for every
\(0<|h|<G\). Here \(r_2(n)\) counts signed ordered
pairs of squares, with \(r_2(0)=1\), zero at negative
arguments. For each position conditional on its spacing,
the averaging argument in [the previous calculation](prime_norm_window_moments.md)
gives
\[
 \mathbb E r_2(M+h+\ell P)\le 2^{30}(\ell+1)\tau(|h+1|)
 \quad(-P/2<h\le P/2,\ \ell\ge0,\ h\ne-1).                 \tag{1}
\]
The same argument works for any multiple of \(m\) in
\([4Y,5Y]\). Throughout we charge the absolute error
across all positions once before reading the 67 unit masks.

Truncate the two-sided coefficients before convolution.
Put \(A_{\pm d}=1/2\), and for \(-d<k<d\) put
\[
 p(k)=d\sum_{s=0}^{R-1}\frac{\eta^{s+1}}{s+1}
          \binom{d-k-1}s\binom{d+k-1}s,\qquad R=256.
\]
This is one polynomial of degree \(J=2R-2=510\).
The retained mass is \(Z=\sum_{l=0}^R\binom{2d}{2l}\eta^l\).
Since \(2d\sqrt\eta<110\), the omitted mass is at most
\(\sum_{l>256}110^{2l}/(2l)!<2^{-405}\), using the
first term and the ratio of successive terms. Renormalizing
changes the trigonometric factor uniformly by less than
\(2^{-404}\). Keep the fourth power of the sine quotient
in the [Dolph window](prime_norm_window_moments.md) intact.
Its summable envelope is needed when multiplying the
uniform error by all lattice coefficients.

For \(c_j=\Delta^jp(1-d)\), the Newton coefficients are
\[
 c_j=d\sum_{\lceil j/2\rceil\le s\le\min(j,R-1)}
 \frac{\eta^{s+1}}{s+1}(-1)^{j-s}\binom js
                     \binom{2d-2-j}{2s-j}.                  \tag{2}
\]
Expand the difference and use
\(\binom jt\binom ts=\binom js\binom{j-s}{t-s}\).
The remaining difference of the descending binomial
gives the last factor. Thus \(p(1-d+t)=\sum_j c_j\binom tj\)
without a table indexed by the length of the interval.

Let \(Q(v)\) be the fourth cumulative sum of the two
endpoints and the interior. It is zero below \(-d\).
For \(-d\le v<d\) it is
\[
 \tfrac12\binom{v+d+3}3+\sum_j c_j\binom{v+d+3}{j+4}.
\]
For \(v\ge d\) it is the cubic
\[
 \tfrac12\left[\binom{v+d+3}3+\binom{v-d+3}3\right]
 +\sum_{r=0}^3\binom{v-d+4}{3-r}
                  \sum_j c_j\binom{2d-1}{j+r+1}.
\]
Both formulas follow by summing against
\(\binom{v-k+3}3\) and using Vandermonde. The normalized
frequency weight is
\[
  w(k)=\frac1{Z b^4}\sum_{i=0}^4(-1)^i\binom4i
                         Q(k+2(b-1)-ib).                   \tag{3}
\]
The knots are \(K_{\pm,i}=\pm d+(i-2)b+2\).
Between these ten knots there are nine polynomials of
degree at most 514. The last interval includes three
integer zeros after \(D\). Stopping at \(D\) instead
would move an edge in the contour calculation.

### A rational evaluation with no singular center

Put \(z=\exp[-2\pi(1+ih)/P]\).
On the interior one may sum from the left endpoint to
infinity and add the reflected tail as rational functions:
\[
 A(z)=\sum_{v=z,z^{-1}} v^{-d}
     \left[\tfrac12+\sum_{j=0}^J c_j
                              \left(\frac{v}{1-v}\right)^{j+1}\right].
                                                               \tag{4}
\]
Indeed the bilateral polynomial sequence has zero rational
sum. This holds for the constant sequence by the two
geometric sums, and hence for every polynomial by
\(z\partial_z\). The two tails left over from \(p(k)=p(-k)\)
therefore give exactly the interior. Multiply (4) by
\[
 z^{-2(b-1)}\left(\frac{1-z^b}{b(1-z)}\right)^4
\]
and divide by this combined value at \(h=0\). No unknown
central coefficient has to be supplied to perform this step.
The new tilt \(e^{-2\pi k/P}\) increases the mass at zero
by symmetry and positivity.

The true Chebyshev factor at \(\theta+i\pi/P\),
\(\theta=\pi h/P\), retains the off-center bound with
slack. Put \(\delta_0=\pi/P\), \(\sinh^2 u=4\alpha\delta_0\).
For \(G\le |h|\le P/2\) the number
\(\cos(\theta+i\delta_0)/\cos\alpha\) is in the ellipse
with semiaxes \(\cosh u,\sinh u\). The ellipse norm
squared is largest at \(|\theta|=\alpha\), where it is
\(\cosh^2\delta_0/\cosh^2 u+
\tan^2\alpha\,\sinh^2\delta_0/\sinh^2 u\le1\).
For example the deficit in the first term exceeds
\(2\alpha\delta_0\) and the second is below
\(\alpha\delta_0\) at these parameters.
The numerator costs at most \(\cosh(2du)\) and
\(2du<64\pi/\sqrt G<.1\). The sine quotient estimate
grows by at most \(\cosh^4(b\delta_0)\).
The truncation error grows by at most \(e^{2\pi D/P}\)
before normalization. The combined sidelobe coefficient
is below \(1.006\cdot2e^{-32\pi}+2^{-380}<2^{-144}\).
Consequently the [earlier leakage budget](prime_norm_window_moments.md)
still applies at \(\beta P=192\log 2\).

Expanding the numerator powers of \(z\) in \(1-z\) gives
only the ten phases from \(\pm d+(i-2)b\), and powers
2 through 515 of the reciprocal of \(P(1-z)\). This is
at most 5,140 weighted lattice sums per mask. All phases
have denominator dividing \(4G\). To scale (2), use
\(d^{j+1}c_j\), replacing the last binomial and the
associated inverse power of \(d\) by
\(\prod_{v=0}^{2s-j-1}(2-(2+j+v)/d)/(2s-j)!\).
The reciprocal is evaluated using the exponential minus
one. Even at zero displacement the cancellation is
substantial. The limiting response at fixed \(G\) was
tested at 14,000 bits, not priced as a machine word.

## Removing the grid by a contour

There is an alternative avoiding the rational expansion.
For this calculation use the untilted coefficients (3),
but increase the grid damping to \(B=\beta P=2H\log 2\).
The original coalesced weight on \(r_2(n)\) for label
\(M\) is \(e^{-\beta(n-M)}\sum_k w(k)e^{-2\pi i k(n-M)/P}\).

The stronger damping still meets the joint spatial error
budget. In the dyadic proof of (1)'s application, on
\(2^jG\le |h|<2^{j+1}G,\ j<100\), the factor
\(e^{-\beta h}<1.01\) is unchanged. From there through
\(|h|\le P/(2H)\) use 2. Farther out use \(X\);
the fourth-power factor bounds the weighted divisor sum
there by \(2^{20}XG^4(2H/P)^3(1+\log P)\), negligible
at \(P>2^{H-28}\). The weighted divisor sum off the
guard is again below \(2^{24}\) before the Chebyshev
factor. Wraps cost \(X^{-2\ell}\). Thus
\[
 \mathbb E\,E
 \le 8388605\cdot 2^{31}(2^{-144}2^{24}+2X^{-2})
\]
for all the unwanted spatial terms together. The first
term has enough slack from \(8388605<2^{23}\) to give
\(\Pr(E\ge1/4)<2^{-64}\).

Let \(\Theta(s)=\sum_{n\ge0}r_2(n)e^{-sn}\).
For a mask with coefficients \(a_M\) use
\(T(s)=\Theta(s)\sum_M a_Me^{Ms}\), coalescing repetitions.
For one polynomial \(p_I\) in (3) on integer indices
\(a\le k<c\), write \(v=Ps,\ L_0=2\pi(a-1/2)\),
\(L_1=2\pi(c-1/2)\) and
\(F(v)=p_I((v-B)/(2\pi i))T(v/P)\). The exact sum is
\[
 \begin{split}
 \sum_{k=a}^{c-1}F(B+2\pi i k)
  ={}&\frac1{2\pi}\int_{L_0}^{L_1}
                 \frac{F(1+it)}{1-e^{1+it-B}}\,dt\\
   &+\frac1{2\pi i}\int_1^\infty
         \frac{F(x+iL_1)-F(x+iL_0)}{1+e^{x-B}}\,dx .         \tag{5}
 \end{split}
\]
Integrate \(F(v)/(e^{v-B}-1)\) on the rectangle with
left edge at one and right edge tending to infinity.
The right edge vanishes since \(M<P/2\). At half-integer
endpoints the denominator has the stated plus sign.

### The shared boundaries

For \(k=K_{\pm,i}+x\) the jump of the polynomial in (3)
is \((-1)^i\binom4i/(Z b^4)\) times, respectively,
\[
 \begin{aligned}
 J_-(x)&=\tfrac12\binom{x+3}3+
                  \sum_{j=0}^J c_j\binom{x+3}{j+4},\\
 J_+(x)&=\tfrac12\binom{x+3}3-
                  \sum_{j=0}^J \Delta^j p(d)\binom{x+4}{j+4}.
 \end{aligned}                                             \tag{6}
\]
The right jump subtracts the continuation from \(d\)
onwards. The endpoint integral of the **sum** of all
pieces has the negative jumps at
\(x=-1/2-i(v_{\rm real}-B)/(2\pi)\).
This retains both exterior edges. In particular, ignoring
the ends before summing generally fails.

For a quantitative bound, on \(|w|\le3d\) the interior
polynomial is at most \(d\eta\exp(10d\sqrt\eta)<2^{806}/d\).
Use \((5d)^s/s!\) for the two binomials. Cauchy's estimate
on circles of radius \(d\) and the repeated integral for
a forward difference then give
\(|\Delta^j p|\le2^{806}j!/d^{j+1}\) at either starting
point. The binomials in (6) on the integration path
are bounded by \(2^{5200}(1+|v_{\rm real}-B|)^{514}\).
Further \(b^{-4}<2^{92}P^{-4}\),
\(|\Theta(v/P)|\le(1+\sqrt{\pi P})^2<10P\) for
\(\Re v\ge1\), and
\[
 \frac{|e^{Mv/P}|}{1+e^{\Re v-B}}
       \le X\exp(-\max(0,\Re v-B)/2).
\]
Integrating the resulting polynomial times this bound,
including \(B<2^{29}\), all ten edges and \(2^{23}\)
labels, costs less than \(2^{30000}X P^{-3}\).

On the first line of (5) the denominator can be replaced
by one. Each piece has sup norm at most \(2/b\) on its
real half-integer interval, since integer samples are
bounded by \(1/b\) by positivity and convolution. Apply
Markov's polynomial derivative inequality on an interval
of length at least \(b\), then take the closest sample.
Moving the argument vertically by at most \(B\) costs
a factor at most \(\exp(2\cdot514^2 B/b)<2\) by repeated
Markov bounds. The reciprocal denominator changes by
at most \(2e X^{-2}\). The full change is below
\(2^{60} P X^{-2}\) by the uniform theta bound and
total interval length. Thus the nine remaining **ordinary
integrals** give the counts within the rounding budget.

### Cost of moving the long arcs

For an individual interval in turns write
\(I=[L_0/(2\pi P),L_1/(2\pi P)]\), \(\sigma=1/P\),
and \(p(t)=p_I(Pt+i(B-1)/(2\pi))\), \(U=\max_I|p|\).
Then \(|I|\ge b/P>2^{-23}\). For every rectifiable
deformation \(\mathcal C\) of this segment in \(\Re s>0\)
with the same endpoints, and any nonempty unit mask,
\[
 \int_{\mathcal C}
 \left|p\left(\frac{s-\sigma}{2\pi i}\right) T(s)\right|
                  \frac{|ds|}{2\pi}
              >2^{-90} U\sqrt P .                           \tag{7}
\]
Here the factor \(P\) from changing variables in (5) is
outside the displayed integral. The statement permits
signed integer masks of absolute coefficient sum below
\(2^{23}\) after coalescing. It concerns **complex absolute
mass**. A scheme computing whole signed subintegrals
could avoid this price.

To verify (7), write \(e(t)=e^{2\pi it}\). Let \(M_*\)
be the largest surviving label, \(\rho=4096/P\).
By Markov there is an interval \(J_0\subset I\) of length
and distance from both ends at least
\(|I|/(32\cdot515^2)>2^{-47}\) on which \(|p|\ge U/2\).
For any \(|S(v)|\le1\) supported there use the analytic
test function
\[
 A(s)=e^{-M_*s}\sum_{|k|\le M_*}
              \widehat S(k)e^{-\rho|k|+ks}.
\]
It is a polynomial in \(e^{-s}\). Its modulus is below
two in the whole right half-plane. On the imaginary axis
the untruncated Poisson convolution is a contraction.
The \(L^1\) norm of the omitted geometric kernels there
or on the evaluation line is bounded by
\(2^{32} e^{-(\rho-\sigma)M_*}\), by integrating
\(1/|1-e^{-(\rho\pm\sigma)}e(t)|\) and
\(1+\log P<2^{28}\). Apply the maximum principle.

Integrate \(A(s)p T\) on the original segment. The value
is invariant under deformation. On that segment the
untruncated convolution kernel is
\[
 K(t)=\frac{1-e^{-2\rho}}
 {(1-e^{-\rho+\sigma}e(t))(1-e^{-\rho-\sigma}e(-t))}.
\]
Freeze \(p(t)\) at \(p(v)\) in the convolution and
extend the inner integral in \(t\) to a whole period.
Markov's inequality and the distance to the ends bound
the cost by
\[
 2^{23+50}U\sqrt P\int_{\mathbb T}\|t\|\,|K(t)|dt .
\]
Here \(\|t\|\) is distance to an integer and
\(\int|\Theta(\sigma+2\pi it)|dt=\sum_x e^{-2\sigma x^2}
<3\sqrt P\) by expanding the absolute square of the
one-dimensional theta series. The kernel integral is
at most \(100\rho(1+\log P)\) by its two denominators.
Together with the truncation cost the errors are below
\(2^{-500}U\sqrt P\). Since \(n+M_*-M\ge0\), Fourier
orthogonality leaves exactly
\[
 \int_{J_0} S(v)p(v)\Theta(\rho+2\pi i v)
       \sum_M a_M e^{-(M_*-M)(\rho+2\pi i v)}\,dv .
\]
Take \(S\) equal to the conjugate phase of the theta
factor times \(U/(2p(v))\) and the sign of \(a_{M_*}\).
The top term has magnitude at least
\(U|J_0|\sqrt P/2^{12}\). Indeed, expanding
\(|\Theta(\rho+2\pi i v)|\), the diagonal \(x^2=y^2\)
gives at least \(|J_0|\sqrt P/2^{10}\) from
\(|x|\le1/(2\sqrt\rho)\). The off-diagonal error is at
most \((\sum_{h\ne0} e^{-\rho h^2/2}/|h|)^2\) by using
\(x-y,x+y\) as variables.

For every other label \(\Delta=M_*-M\ge m\).
The diagonal costs at most \(3\sqrt P/m\).
The multiplicity of \(x^2-y^2=h\ne0\) is at most
\(2\tau(|h|)\), with exponential weight at most
\(e^{-\rho|h|}\). Summing against
\(\min(1,1/|h-\Delta|)\), interpreted as one at equality,
costs below \(2^{1100}P^{1/8}\) per label. Use
\(\tau(h)\le2^{1024}h^{1/8}\) from the
[shell calculation](prime_norm_window_shell.md), the
harmonic sum through \(2P\), then dyadic exponential tails.
These errors fit (7) after dividing by the test-function
bound. A piece with \(PU\ge1\) exists by normalization.
Its scaled complex absolute mass exceeds \(2^{-90}\sqrt P\).
The signed integral on a piece is at most
\(2^{1200}PU P^{1/8}\) by integration by parts in \(t\)
against each \(n-M\) and the same divisor bound. Thus
Cauchy's inequality forces large variance for unbiased
single-node complex importance sampling. This does not
bound the error probability of every integrator.

## Sharing all the positions in one row

Switch back to \(\beta P=192\log 2\). For a row of
width \(2^a-1\) and labels \(M_j=A+jS\), put
\(L=4\cdot2^a,\ P=LS\). Each of the three rows uses
its own period. The [spacing bound](prime_norm_window_wide.md)
\(0<(2^a-1)S-Y<mK<Y2^{-104471}\) gives \(4Y<P<5Y\).
Let \(U\) consist of either all \(0\le j<2^a-1\) or
those with a specified bit of \(j+1\) set. The goal is
to round to \(\sum_{j\in U}r_2(M_j)\) before dividing
by eight and taking parity. The three flags and 64
address bits use 67 such masks.

For any period \(p\), set \(\delta=2^{-80}\),
\(r=p/(p+\delta)\) and use the normalized Poisson kernel
\[
 C_p(h)=\frac{(1-r)^2}{|1-r e^{2\pi i h/p}|^2}
 =\frac{1-r}{1+r}
   \left(2\Re\frac1{1-r e^{2\pi i h/p}}-1\right).
\]
It equals one at zero and is bounded by
\(\delta^2/(16h^2)\) for \(0<|h|\le p/2\).
With \(p=P,\ z=r e^{2\pi i(A-n)/P},\ \omega=e^{2\pi i/L}\)
and \(c=e^{\beta S}\), all the masks share a denominator:
\[
 \sum_{j\in U}\frac{c^j}{1-z\omega^j}
 =\frac{\sum_{k=0}^{L-1} z^k\sum_{j\in U}(c\omega^k)^j}
        {1-z^L}.                                             \tag{8}
\]
Multiply by \(e^{\beta A}(1-r)/(1+r)\) after taking
twice the real part and subtracting \(\sum_{j\in U}c^j\).
The inner sums use the [binary products](prime_norm_window_moments.md).

There is also a short calculation at a **given** \(n\).
For a dyadic block of one-based addresses starting at
\(l\), width \(w\), center \(u_0=l+(w-1)/2\), put
\(v=z\omega^{u_0-1}\). Expand in the geometric ratio
\(v(\omega^{u-u_0}-1)/(1-v)\). With
\(\gamma=|z|\pi(w-1)/(L|1-v|)<1/4\), retaining
\(T\) terms costs absolute error at most
\[
       \frac{w c^{l+w}\gamma^T}{(1-\gamma)|1-v|}.
\]
Binomial differences of the binary products give each
moment. Split the other blocks, evaluating individual
leaves exactly and excluding address zero. At each
width only a bounded number of blocks have their centers
within a constant times that width of the singular angle,
so there are \(O(a)\) blocks. The high differences can
cost \(O(aT)\) guard bits. This accelerates evaluating
one weight. It still leaves the weighted sum over \(n\).

### A single periodic kernel and all address gates

Use \(C_S(n-A)\) instead. With \(t=(n-A)/S\), this is
\[
 \frac{\delta^2}{\delta^2+4S(S+\delta)\sin^2(\pi t)}.
\]
For \(0\le k\le a+1\), define
\[
 x_k=\sin\frac{\pi(t+3/2)}{2^k},\quad N_k=2^{k+8},\qquad
 g_k=\frac{(1-x_k)^{N_k}}{(1-x_k)^{N_k}+(1+x_k)^{N_k}} .
\]
Put \(V=(1-g_a)(1-g_{a+1})\). The flag and bit gates
are \(V(1-\prod_{k<a}(1-g_k))\) and \(Vg_i\).
Multiply each gate by
\[
 e^{\beta(A-S)}\prod_{k<a}(1-g_k+g_ke^{\beta S2^k})
                  C_S(n-A)                                  \tag{9}
\]
and sum against \(r_2(n)e^{-\beta n}\). Repeated
squaring uses \(O(a^2)\) scalar operations per input.
As rational functions of \(e^{2\pi i t/L}\), the products
have degree at most \(2\cdot24\cdot256L+2L<2^{38}\).
This counts a possible second occurrence of each gate
and clears negative frequencies.

Write \(n=A+jS+\ell P+h\) with \(-L/2\le j<L/2\)
and \(-S/2\le h<S/2\). Then \(\ell\ge0\) since \(A<P/2\).
Even the unused addresses have the wheel guard, and
(1) holds with \(M=A+jS\) since the residue and start
count are unchanged and \(n<4(\ell+1)X\).
For \(|h|\le S/4\), the sign of \(x_k\) is negative
exactly for a set bit of \(j+1\bmod L\), with
\(|x_k|\ge2^{-k-1}\). Thus each bit error is at most
\(e^{-256}<2^{-369}\). The two high zero bits and
nonzero lower word select precisely the valid positions.
At each of these the exact scale after damping is
\(2^{-192\ell}e^{-\beta h}\), before multiplying by
the kernel. On the entire centered period the scale
is bounded by \(2^{144-192\ell}\), allowing 96 bits
for the position and 48 for the lower word. Telescoping
the gate replacements costs at most \((2a+3)2^{-369}\)
times this envelope in the near region.

Use \(\tau(|h+1|)\le4\sqrt{|h|}\) outside the guard.
Then \(\sum_{G\le|h|\le S/2}C_S(h)\tau(|h+1|)
\le\delta^2/\sqrt{G-1}<2^{-171}\). There are fewer
than \(2^{23}\) valid positions and \(2^{25}\) addresses
including padding. The near off-center terms using
ideal bits cost below \(2^{23+30+2-171}=2^{-116}\)
in expectation, and later exact centers cost below
\(2^{-137}\). The near bit errors cost below
\(2^{25+30+2+144+6-369}=2^{-162}\). For \(|h|>S/4\)
use the full envelope and replace \(G\) in the tail
estimate by \(S/4\), giving less than \(2^{-200}\).
Even charging each of the 67 masks separately gives
expected absolute error below \(2^{-108}\), hence
probability below \(2^{-106}\) of error at least \(1/4\).
This calculation concerns the spatial approximation.
Numerical evaluation would need its own error budget.

### Removing all the address poles

The gate denominators vanish at
\(x_k=i\tan((2v+1)\pi/(2N_k))\) for integral \(v\).
Their distance from the real axis in \(n\) is at least
\[
 \frac{S2^k}{\pi}\operatorname{asinh}\tan\frac{\pi}{2N_k}
 \ge S/512.
\]
The kernel poles at \(A+jS\pm iS\log(1+\delta/S)/(2\pi)\)
remain close. Two alternatives eliminate the gate poles.

* Starting with \(u=x_k\), iterate \((19u-16u^3)/8\)
  \(k\) times, then \((3u-u^3)/2\) eleven times. Use
  \((1-u)/2\) for the bit. On \([0,1]\) the first
  map has maximum squared \(27436/27648\), maps
  \([3/8,1]\) into itself and multiplies smaller inputs
  by at least \(2.09375\). Thus a magnitude at least
  \(2^{-k-1}\) reaches \(3/8\). One further step of
  the second map reaches \(1/2\). Its error from one
  then contracts by \(e\mapsto e^2(3-e)/2\), leaving
  at most \((2/3)(3/4)^{1024}<2^{-425}\).
  Both maps are odd. Each gate has trigonometric degree
  \(3^{k+11}L/2^{k+1}\), giving a total product degree
  below \(6\cdot3^{34}<2^{57}\).
* Replace the gate and scale together by \(e^{\beta A}H_U(t)\),
  retaining \(C_S(n-A)\), where
  \[
   H_U(t)=\sum_{j\in U}c^j
      \left(\frac{\sin\pi(t-j)}{L\sin(\pi(t-j)/L)}\right)^2.
  \]
  The translates over a whole period sum to one and
  interpolate exactly at integers. For \(|k|<L\) the
  Fourier coefficient is
  \((L-|k|)L^{-2}\sum_{j\in U}(c e^{-2\pi i k/L})^j\),
  by squaring a length-\(L\) geometric sum. The frequency
  radius is below \(2^{24}\). At \(t=j+h/S\), modulo \(L\),
  the difference from the sampled weight is bounded by
  \(4\cdot2^{48}(h/S)^2\) since the central squared
  quotient is at least \(1-4(h/S)^2\).
  Multiplication by \(C_S\) cancels \(h^2\) in this
  error bound. Summing (1) with
  \(\sum_{q\le S}\tau(q)\le S(1+\log S)\) gives an
  additional error per mask below
  \(2^{210}\delta^2(1+\log S)/S\).

## What broad poles would cost

Consider a rational function \(F(n)=R(e^{2\pi i n/P})\)
of degree \(D\), counting poles at zero and infinity.
Suppose every finite pole in the \(n\)-plane is at
distance at least \(B_0=2^{-100}\sqrt P\) from the real
line. Permit separate functions on residues modulo
\(Q=4G\), fixing the one containing a represented center
\(M\). Suppose \(e^{-\beta M}|F(M)|\ge1\). An absolute
omission bound of \(1/4\) on
\(\sum r_2(n)e^{-\beta n}|F(n)|\) over this residue,
even after deleting all centers and another \(2^{67}\)
norms, requires
\[
                         D>2^{83047500}.                     \tag{10}
\]

Indeed put \(D_0=\max(1,D)\), \(U=\sup_{\mathbb R}|F|\ge1\).
Multiply \(R\) by \((z-p)/(1-\bar pz)\) for each pole
\(p\) inside the unit circle, with multiplicity. The
analytic product is bounded by \(U\) on the disk.
For \(b=2\pi B_0/P\), \(q=e^{-2\pi|y|/P}\) and
\(|y|\le B_0/(64D_0)\) one has \(|p|\le e^{-b}\)
and \(q-e^{-b}\ge b/2\). On \(|z|=q\) each inverse
factor is at most \(1+2(1-q)/(q-|p|)\le1+8|y|/B_0\).
Apply the same argument to \(R(1/z)\) outside. This
bounds the function by \(2U\) in the strip. Cauchy's
estimate gives \(|F'|\le128D_0 U/B_0\) on the real
line. Thus \(|F|\ge U/2\) on an interval of length
\(B_0/(512D_0)\) in \([0,P]\), choosing one side of
a maximum.

If (10) fails this length exceeds \(2^{83048797}\).
Take \(u,v\) in \([0,Q)\) from a representation of \(M\)
modulo \(Q\). Every \(t\in[0,P]\) has a represented norm
in this residue within \(R_0=8Q^2 P^{1/4}<2^{83048264}\).
Choose \(x\le\sqrt t\) maximal in the class \(u\),
then \(y\le\sqrt{t-x^2}\) maximal in the class \(v\),
using nonnegative coordinates. The first remainder is
at most \(2Q\sqrt t\), the second at most \(2Q\sqrt{2Q\sqrt t}\).
If the first choice is impossible take \(x=u,y=v\),
or if only the second is impossible take \(y=v\).
These exceptions cost at most \(2Q^2\). Trim \(R_0\)
from each end of the interval and space the test points
by \(3R_0\). More than \(2^{530}\) distinct norms result.
Each surviving term contributes at least \(2^{-193}\),
contradicting the proposed bound.

This obstruction applies to absolute omission on the
actual support. Signed cancellation across that support
remains open. The narrow poles of \(C_S\) evade (10).
Their ordinary Fourier series has coefficients proportional
to \((S/(S+\delta))^{|k|}\), requiring order \(S/\delta\)
terms for constant relative tail suppression at the peak.
Folding frequencies on integer inputs still leaves \(S\)
residues.

## Replays and cost

Use one low-priority thread from the project directory.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_intervals.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_comb.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_interval_check.py
~~~

The [piece replay](prime_norm_window_intervals.py) matched
299 independent weights and 91 endpoint evaluations. All
13 tests omitting the atoms failed the comparison as intended.
At fixed \(G\) in the limit \(1/P\to0\), eight responses
agreed with an independent entire continuation to within
\(1.73\cdot10^{-143}\) using 14,000-bit arithmetic.
Six finite rectangles matched within \(1.11\cdot10^{-13}\).
Omitting or reversing their edges failed all six.

The [row replay](prime_norm_window_comb.py) matched 100
fractions in (8). Removing the denominator broke all 100.
With \(T=40\) the 87 accepted blocks grouped 1,986 slots
and left 21 individual leaves. Peak error over 72 responses
was below \(4\cdot10^{-26}\). At the physical address
widths, 19,302 interval comparisons at 864 sampled points
covered all 67 masks including wraparound, padding and
quarter-slot offsets. No physical labels were evaluated.
The residue mesh check covered 726 cases.

The two input histograms used all \(r_2(n)\) through
\(P-1\), with \(P=32\) times the unit and \(\beta P=128\log2\).
Use widths 7, 3, 1 at strides 1, 2, 4 units.
The omitted tail in these controls is below \(2^{-20}\)
from \(9P e^{\beta M_{\max}}\sum_{\ell\ge1}(\ell+1)2^{-128\ell}\),
by bounding each disk in a square.

| Start, unit, size, proof depth | Rows | Mask totals | Pass | Reject | Empty | Distinct proof checks |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 541, 1512, 13, 3 | 29 | 81 | 681 | 0 | 138 | 8 |
| 3565, 4536, 21, 4 | 53 | 153 | 1622 | 3213 | 520 | 15 |

All 234 mask totals matched the independent positive
counts within \(1.57\cdot10^{-13}\). All 6,174 panels
used the first odd row of the first two, falling back
to the third. Address zero failed. The two proof
ladders and trial primality agreed on 23 distinct
selected integers. Repeated use of these small integers
measures correctness only.

The [independent checks](prime_norm_window_interval_check.py)
reconstructed the ten jumps. At \(P=64\) the combined
edge had magnitude .02580213 and the nine integrals
including edges agreed with the finite sum within
\(2.34\cdot10^{-16}\). Quadrature used double-precision
nodes, so these are numerical comparisons. The cardinal
formula passed 120 interval comparisons. Separate
analytical checks covered the contour obstruction,
address gates, interpolation and broad-pole bound.

Six timed M4 invocations, including a depth probe and
repetitions, used 4.18 CPU seconds and 4.46 summed wall
seconds with 128,745,472 bytes peak resident memory.
No GPU, Colab, production labels or predictive holdouts.

For the [wide draw](prime_norm_window_wide.md) the conditional
probability floor above .5137469 assumes Dirichlet GRH,
zero prior exclusions and timely acquisition. There are
over \(2^{166099973}\) prime starts per spacing and slot
under that hypothesis. The 124,574,976 input bytes, 120
input seconds, three setup hours, .001 seconds per slot,
75 reserve days and two proof charges of 652,514,127
and 664,385,680 equivalents at .0066899224 T4 seconds
each leave 16,226,733 seconds. At 320 decimal GB/s that
allows fewer than \(2^{67}\) single-bit visits. Neither
literal histogram evaluation nor a full period fits.
The [separate direct calculation](prime_norm_window_reciprocal.md)
still projects about 138,222 calendar years for 50% on
one T4 with one M4 thread, assuming local density,
independent results and projected rates.

The next test is to sum the periodic kernel and the
finite cardinal multiplier together against theta.
Try combining complete sets of rational angles of one
denominator before taking absolute values. Require a
scalar replay against a full small histogram, include
all frequency groups and preserve the unknown central
term. A formula requiring individual evaluations at
each of the \(S\) residues fails the time budget.
