# Integrating the two Mellin sums and balancing the lattice counts

## Protocol · 2026-12-20

Use the scale-one [wide draw](prime_norm_window_wide.md), the
[compact Mellin profiles](prime_norm_window_mellin.md), the
same candidate selection and both proof charges. The previous
grid had large replicas. Test whether integrating entire bands
before sampling removes the work of reading the central norm.

* Insert an exact smoothed approximate functional equation
  with a Gaussian in the auxiliary variable. Keep the pole,
  the two moving cutoffs, the gamma phase and the endpoint
  corrections. First fix the direct scale, then move it with
  the critical-line height. Derive the resulting spatial
  weights and compare them with independent integrations.
  Include direct, reflected and intermediate scales and
  deliberately wrong signs. Check a uniform expansion through
  the first two nonconstant terms of the gamma ratio at the
  moving saddle and bound the combined error.
* If both sums still need an unknown coefficient, try a
  different smooth split. Convolve a circle with a planar
  Gaussian and use its value at the center to normalize.
  Price the full list of nearby coefficients on the spatial
  side as well as the retained Fourier shells. Target order
  \(M^{1/3}\) times logarithms on each side, including a way
  to obtain the neighboring counts without requesting the
  central coefficient. Check every tail and all normalizations.
  Compare the result to exact enumeration and the existing
  [arc method](prime_norm_window_arcs.md). Require actual
  parity and position recovery.
* Test adaptive widths and arbitrary signed mixtures on the
  actual rows. Allow all cancellations at the same squared
  norm or squared frequency before counting terms. Seek a
  lower bound within 31,000 bits in the exponent of the
  cube-root list for **either** the spatial or spectral side
  if certification uses a sum of absolute omitted terms.
  Challenge this by combining very different widths, using
  signed weights that cancel at the peak and omitting the
  most expensive coefficients. Separate the cost of an
  absolute tail certificate from other possible ways to
  evaluate the same scalar.
* Use only small offline, low-priority, single-threaded
  arithmetic controls. Count probes, failures and independent
  work. No predictive data, large labels, GPU or cloud.

## Outcome

The fixed-scale functional equation returns a weighted copy
of the count we are trying to read. A moving cutoff leaves
over 91 percent of its coefficient in the direct sum for the
common stencil. The Gaussian ring below recovers **42 of 42**
small counts and the correct address or empty result on
**72 of 72** trials. Even the spatial part took more work
on these examples than a direct count in the same coordinates.

There is a cost barrier for one particular way of certifying
the sum. A single width uses \(O(M^{1/3}\log M)\) indices.
At the intended size, even a finite signed mixture satisfying
the norm and center conditions below leaves absolute error
budget above \(1/4\) on at least one side after keeping
\(2^{110700000}\) indices on **each** side. An evaluation of
the signed sum of the omissions could go beyond this bound.

## Integrating the two cutoffs

Use \(s=1/2+it\) and the functions \(F,A,Z\) of the
[Mellin calculation](prime_norm_window_mellin.md), so that
\(A(s)=\int F(x)x^{s-1}dx\) and
\(Z(s)=4\zeta(s)L(s,\chi_4)\). For \(N>0\) put
\[
 V(y)=\tfrac12\operatorname{erfc}(\tfrac12\log y)
     =\int_{(1)}y^{-z}e^{z^2}\frac{dz}{2\pi i z}.
\]
Differentiate in \(\log y\) and use \(V(1)=1/2\) to check
the second formula. In particular \(V(y)+V(1/y)=1\).
Moving the first integral below to \(\Re z=-1\) and
reversing \(z\) on the new line gives
\[
 Z(s)=\int_{(1)}[Z(s+z)N^z+Z(s-z)N^{-z}]e^{z^2}
           \frac{dz}{2\pi i z}
       -\pi N^{1-s}\frac{e^{(1-s)^2}}{1-s}.                 \tag{1}
\]
The pole is at \(z=1-s\). The first sum has weights
\(n^{-s}V(n/N)\). In the second insert
\(Z(w)=\pi^{2w-1}\Gamma(1-w)Z(1-w)/\Gamma(w)\), \(w=s-z\).

Take \(N=N_t\) either constant or
\(\sqrt{32^2+t^2}/\pi\). Define
\[
 E(x)=\int_{\mathbb R} A(s)x^{-s}V(N_t/x)\frac{dt}{2\pi}.
\]
The direct sum after integrating (1) against \(A\) has
profile \(F-E\). Integration by parts gives
\(\int_0^\infty x^{-s}V(x/N_t)dx=N_t^{1-s}e^{(1-s)^2}/(1-s)\).
The absolute exchange costs \(O(\sqrt{N_t})|A(s)|\).
Thus the pole in (1) subtracts \(\pi\int(F-E)\) and
the original contour shift adds \(\pi A(1)\). The result is
\[
 \sum_{n\ge1}r_2(n)F(n)=
 \sum_{n\ge1}r_2(n)(F-E)(n)+\pi\int E(x)dx+
 \pi\sum_{k\ge1}r_2(k)\int E(x)J_0(2\pi\sqrt{kx})dx.       \tag{2}
\]

Two checks on this exchange follow.

* At zero the first four Euler derivatives of \(E\) are
  \(O_p(x^{p-1/2})\) for every \(p>0\). At infinity use
  \(F-E\) and bound the cutoff and its log derivatives by
  \(C(N_t/x)^2\). Since \(A=O((1+|t|)^{-8})\), those
  derivatives of \(E\) are \(O(x^{-5/2})\) there.
  The planar function \(E(|v|^2)\) therefore has four
  integrable derivatives, vanishes at the origin and has
  an absolutely summable Fourier transform on the lattice.
  Poisson summation gives (2) directly.
* In the reflected part the Mellin transform of \(E\) on
  \(\Re w=-1/2\) is
  \[
    \int_{(1)} A(w+z)N_{\operatorname{Im}(w+z)}^{-z}
                        e^{z^2}\frac{dz}{2\pi i z}.
  \]
  This follows by inserting the integral for \(V\) and
  using Fourier inversion on the log axis. The height
  inside \(N\) must include \(\operatorname{Im}z\).
  Absolute exchange uses \(Z(3/2)<12\), the Gaussian and
  \(|\Gamma(1-w)/\Gamma(w)|=1/4+(\operatorname{Im}w)^2\)
  on that line. Shift **each** resulting integral to
  \(\Re w=7/8\) using the four derivatives. There
  \(\int x^{-w}J_0(2\pi\sqrt{kx})dx\) converges absolutely
  and equals \(\pi^{2w-2}k^{w-1}\Gamma(1-w)/\Gamma(w)\).
  This verifies the shell normalization separately.

### Fixed scale and moving saddle

For fixed \(N\), \(E(x)=F(x)V(N/x)\). On an isolated
stencil the direct answer is \(r_2(M)V(M/N)\), and the
rest of (2) is \(r_2(M)V(N/M)\). For \(N\le M\) the
latter weight is at least one half. Writing \(G=4210802\),
the cutoff varies by at most \(G/(2M)\) over the support.
For \(d>0\) the original pole vanishes and
\(|\int E_M|\le G\|F_M\|_1/(2M)\). Dividing by a tiny
center weight gives little leverage either. For
\(u=\max(0,\log y/2)\) differentiate
\(e^{-u^2}/(2u+2)\) to bound it above by
\(\int_u^\infty e^{-v^2}dv\). This gives
\(|\partial_{\log y}\log V(y)|\le3(1+\log^+ y)\).
For \(\log^+(N/M)\le M/(G2^{6120})\) the relative change
is below \(2^{-6117}\).

For the local saddle calculation take \(z=1+iv,\ t\ge2\)
and \(B(t)=\Gamma(1/2-it)/\Gamma(1/2+it)\). Then
\[
 \frac{\Gamma(1-s+z)}{\Gamma(s-z) B(t)t^{2z}}=
 1+\frac{iz^2}{t}+
 \frac{z^3/3-z/12-z^4/2}{t^2}+\mathcal R,\qquad
 |\mathcal R|\le 256(1+|v|)^8/t^3.                         \tag{3}
\]
Indeed the original gamma quotient is exactly
\((t-v+i/2)^2 B(t-v)\). After taking out the normalized
quadratic, the phase is
\(2\int_{t-v}^t(\Re\psi(1/2+ir)-\log t)dr\).
For \(r\ge1\),
\[
 \left|\Re\psi(1/2+ir)-\log r+1/(24r^2)\right|
                 \le 1/(8r^4).
\]
To see this, compare the integral and unit-interval midpoint
sum of \(f(x)=x/(x^2+r^2)\) on the positive axis. The
integral minus the sum gives the digamma difference. Its
leading term is \(\int f''/24=-1/(24r^2)\). The absolute
remainder is at most
\((1/1920+1/576)\sum\sup|f^{(4)}|\) over the unit intervals.
The sum is bounded by \(24(r^{-5}+2r^{-4}/3)\) by taking
the real part of \(1/(x+ir)\) before differentiating.

For \(|v|\le t/2\), expand the logarithm to second order.
The phase is \(-v^2/t-(v^3/3+v/12)/t^2\) with error at
most \(4(1+|v|)^4/t^3\). In its exponential use the cubic
remainder for the first term and the quadratic remainder
for the second. Multiplication by
\((1+(-v+i/2)/t)^2\) gives (3). For larger \(|v|\)
the modulus of the exact expression is
\(((t-v)^2+1/4)/t^2\), which suffices by the triangle
inequality. Negative heights follow by conjugation.

Hence the reflected cutoff is \(V(y)\) for
\(y=\pi^2 N_t k/t^2\), corrected by
\(i\mathcal D^2/t+(\mathcal D^3/3-\mathcal D/12-
\mathcal D^4/2)/t^2\) applied to \(V\), where
\(\mathcal D=-y\partial_y\). The leading phase has derivative
\(\log(\pi^2kx/t^2)\) after inserting \(A\).
At \(t=\pi\sqrt{kx}\) the argument becomes \(N_t/x\).
For fixed scale this is independent of \(k\), just as
in (2).

With the reflected term set to zero for \(|t|<2\), the
pointwise absolute error summed over \(k\) is at most
\(2^{24}/(N_t\max(1,|t|))\). Use (3),
\(\int e^{-v^2}(1+|v|)^8dv<2^{12}\) by Gaussian moments,
and the exact quadratic modulus at low heights.
For \(X=2^{332192840},\ Y=8\cdot3^{209590327}\), integration
against \(A\) gives an absolute error at most
\[
  \frac{2^{28}}{\inf N_t\sqrt Y}
    ((1+\log Y)\|F\|_1+\|F'\|_1).
\]
Above height \(Y\) integrate once by parts in \(A\).
Each stencil has total variation below \(2^{34}\) by
summing the translates of the unimodal spline. Together
the two norms are below \(2^{6100}\) even with the packed
weights. This prices the approximation error independently
of the cost of computing the retained terms.

### What the moving cutoff keeps

For \(N_t=\sqrt{32^2+t^2}/\pi\), put
\[
 \kappa_\eta(q)=\frac1{2\pi}\int_{\mathbb R}
       e^{ivq}V(\sqrt{\eta^2+v^2}/\pi)\,dv,\qquad
 K_x(b)=x\kappa_{32/x}(xb).
\]
Substitution gives
\(E(x)=\int F(y)(xy)^{-1/2}K_x(\log(y/x))dy\).
Averaging the sharp frequency cut instead gives
\[
 K_x(b)=\frac1{\pi\sqrt\pi}\int_{\frac12\log(32/(\pi x))}^\infty
 e^{-u^2}\frac{\sin(b\sqrt{(\pi x)^2e^{4u}-32^2})}{b}\,du
\]
with the continuous value at zero. The bound
\(|\kappa_\eta(q)|\le\min(e,1/q^2)\) holds uniformly.
For the first bound use \(\int_0^\infty V(v/\pi)dv=\pi e\).
For the second integrate twice by parts. With
\(m(r)=V(r/\pi)\) and \(r=\sqrt{\eta^2+v^2}\) the integral
of \(|(m(r))''|\) on the positive half-axis is at most
\(\int|m''(r)|dr+\sup|m'|\int_0^\infty\eta^2/r^3\,dv
\le3e/(2\pi\sqrt\pi)\), with the limit at \(\eta=0\).

Use the common \(h=G/(8(d+1)X)\) from the Mellin calculation.
Then \(2^{-40}<hM<.003436/(d+1)\).
The norm of \(F_M\) is at most \(hM(2d+1)/B_0\) with
\(B_0=151/315\). Therefore \(|E_M(M)|<.09\).
For a different center the separation exceeds
\(2^{158730940}\), and the \(1/q^2\) estimate makes even
the sum of all these leaks below \(2^{-317400000}\).

There is also a lower bound. In the variable \(b=ht\),
remove the real exponential tilt of the spline. The Fourier
weight then has density
\[
 \frac{\operatorname{sinc}^8(b/2)\,4^d\sin^{2d}(2b)}
      {2\pi B_0\binom{2d}d},\qquad \operatorname{sinc}(z)=\sin(z)/z.
\]
It is nonnegative and integrates to one by inversion at zero.
At least half lies in \(2^{-40}\le|b|\le2^{20}\), by
\(4^d/\binom{2d}d\le2d+1\) and the eighth-power decay.
There \(N_t/M<2^{61}\), so the Gaussian integral from 22
to 23 alone gives \(V(N_t/M)>2^{-800}\). Restoring the
tilt costs at most \(2e\|F_M\|_1G/M\) from the kernel
bound. Thus \(E_M(M)>2^{-1000}\). Solving (2) for this
residual still requires evaluating the remaining terms.

Finally, \(\int x^{-1/4}|E(x)|dx\le 2^{10}Y^{-1/4}\|F\|_1\).
For \(y/2<x<2y\) use \(x|\log(y/x)|\ge |x-y|/2\).
Outside use \(\min(e,(x\log 2)^{-2})\) in the integral of
\(x^{1/4}y^{-1/2}|\kappa|\). Hence any \(P=2^{110700000}\)
nonzero Fourier shells together contribute less than
\(2^{-16000}\) in absolute value. Here are details for
arbitrary sparse sets. Through \(P^8\) apply Hölder on
each dyadic block to \(r_2(k)k^{-1/4}\), using
\(\sum_{k\le T}r_2(k)^4\le4^4 T(1+\log T)^{15}\).
This follows from \(\tau^4\le d_{16}\) prime by prime and
the harmonic sum for the ordered divisor function. Each
block costs at most \(8P^{3/4}(1+\log(P^8))^{15/4}\),
with fewer than \(2^{30}\) blocks. Beyond \(P^8\) use
\(r_2(k)\le2^{1026}k^{1/8}\) from the
[shell bound](prime_norm_window_shell.md), giving at most
\(2^{1026}\) in all. Including the kernel, Bessel and
profile factors the first range has exponent at most
\(6100+24+3\log_2(P)/4+112+30-332192840/4=-16944\).
The zero shell and the direct terms are separate in (2).

## Recovering the center from a Gaussian ring

For \(M\ge64,\ a>0\) put
\[
 b(z)=e^{-z}I_0(z),\quad \delta=b(2\pi M/a),\quad c=a/\delta,
 \quad h_{M,a}(n)=e^{-\pi(\sqrt n-\sqrt M)^2/a}
                b(2\pi\sqrt{nM}/a)/\delta .
\]
This is the angular average of \(e^{-\pi|v-w|^2/a}\)
on \(|w|=\sqrt M\), at \(|v|=\sqrt n\), divided by its
value at \(n=M\). The planar Fourier transform of the
Gaussian has factor \(a\). With \(r_2(0)=1\), Poisson gives
\[
 r_2(M)=c\sum_{k\ge0} r_2(k)e^{-\pi ak}J_0(2\pi\sqrt{kM})
       -\sum_{n\ge0,\ n\ne M}r_2(n)h_{M,a}(n).              \tag{4}
\]
In this formula the spatial sum explicitly skips the center.

### Sufficient lists and precision

Choose \(a=M^{-1/3}\),
\(N=\lceil8\sqrt{aM\log M}\rceil,\ K=\lceil8\log M/a\rceil\).
Keep \(|n-M|\le N,\ n\ne M\) and \(0\le k\le K\).
The two omitted tails together are below \(M^{-7}\).

* The angle integral through \(1/\sqrt z\) for \(z\ge1\)
  gives \(b(z)\ge e^{-1/2}/(\pi\sqrt z)\). For smaller \(z\)
  use \(e^{-2}\). Thus \(\delta\ge\min(1,\sqrt{a/M})/16\)
  for every \(a\).
* Outside the spatial window, for \(n\le4M\) the squared
  distance is at least \(N^2/(9M)\), and for \(n>4M\)
  it is at least \(n/4\). Half the exponential gives
  \(M^{-11}\) in either case. The remaining sum is bounded
  by \(25M+(1+\sqrt{8a})^2\le26M\), by counting the inner
  square and integrating the tail Gaussian on each axis.
  The total is below \(416M^{-28/3}\).
* Beyond \(K\), half the exponential gives \(M^{-12}\),
  and the remaining sum is at most
  \((1+\sqrt{2/a})^2\le 6/a\). This gives \(96M^{-34/3}\).
  Both estimates include the normalization. At \(M=64\)
  the direct range includes the origin.

For the physical sizes one can use the elementary estimates
\[
 b(z)=\frac{1+\epsilon}{\sqrt{2\pi z}},\quad
 |\epsilon|\le 2/z\quad(z\ge10),\qquad
 J_0(z)=\sqrt{\frac2{\pi z}}\big(\cos(z-\pi/4)+\eta\big),
 \quad |\eta|\le1/(8z).
\]
For the first, substitute \(u=z(1-\cos\theta)\).
The relative integral is the gamma density
\(e^{-u}/\sqrt{\pi u}\) times \((1-u/(2z))^{-1/2}\)
through \(2z\). On \([0,z]\) the difference of the last
factor from one is at most \(u/z\). The rest is bounded by
\(\sqrt{2\pi z}e^{-z}\) plus the missing gamma tail.
For the second see the [integral remainder](prime_norm_window_shell.md).
Use \(r_2(n)\le 8\sqrt n\) in the direct range and
\(\sum_{k\le K}r_2(k)\le9K\). The errors for the two
lists together are \(O(M^{-1/12}\log M)\), with constant
below \(2^{20}\) at physical sizes. The \(k=0\) term
uses \(J_0(0)=1\). Evaluating with \(16\lceil\log_2 M\rceil\)
bits including the integer parts suffices, for example
using integer square-root enclosures, rational enclosures
for \(\pi\), angle reduction and Taylor bounds through
absolute error \(M^{-4}\) per final summand. For the direct
distance use \((n-M)/(\sqrt n+\sqrt M)\). All the retained
exponents of the Gaussians are \(O(\log M)\). The largest
phase is \(O(M^{2/3}\sqrt{\log M})\), and rescaling and
multiplicities cost fewer than \(M^2\) in amplification.
At that precision sum exactly on a common dyadic grid.
The small replay uses interval special functions instead.

### Getting the neighboring counts

The [ring replay](prime_norm_window_ring.py) counts each
point in \(0\le x\le y\) with its signed orbit size.
Let \(B=\lfloor M^{1/6}\rfloor\). For \(2N\le M\) split
\(0\le x\le\sqrt{(M+N)/2}\) into blocks of length \(B\).
At a block start \(x_0\) put
\(A=\lfloor B^2\sqrt{M-x_0^2}\rfloor\).
For offset \(u\) use the line
\[
 L(u)=A/B^2-x_0 B^2 u/A,\qquad
 |y-L(u)|\le (2N+4B^2)/\lfloor\sqrt M\rfloor+8/B^2.
\]
Indeed the central height is at least \(\sqrt M/2\),
the absolute second derivative at most \(8/\sqrt M\),
and the rounded height and its effect on the slope fit
inside \(8/B^2\). The variation from changing the squared
radius by at most \(N\) costs at most \(2N/\sqrt M\).
Round the right side outward in units of \(1/(AB^2)\).
Subtract two [floor sums](pell.py) to count each prefix
of the strip, then bisect only occupied intervals. Axis,
diagonal and origin weights are 4, 4 and 1 respectively.
Wider small cases use a direct scan.

Every tested point in these strips has squared radius within
\(O(N+M^{1/3})\) of \(M\). The disk estimate below gives
\(O(M^{1/3}\sqrt{\log M})\) points and there are
\(O(M^{1/3})\) blocks. Each point or block takes at most
polylogarithmic overhead. The Fourier histogram takes
\(O(K)\) lattice visits. The same strips with **zero**
width parameter \(N\) already expose the central count.
This has the cube-root scale of the earlier
[arc procedure](prime_norm_window_arcs.md) when written in
the squared radius. The ring earns no discovery speedup.

## Lower bound for lists with absolute tail certificates

Use \(D=\sqrt X=2^{166096420}\), \(P=2^{110700000}\).
The \(M_i\) are distinct labels of the scale-one draw, so
\(D2^{-15}<R_i=\sqrt{M_i}<D\) and there are fewer than
\(2^{23}\) of them. Repeated labels are coalesced. Allow
any finite combination with weights and widths chosen
after seeing the draw, including complex weights. Put
\[
 H_0(x)=\sum_{i,a}\lambda_{i,a}h_{M_i,a}(x),\qquad
 \sum|\lambda_{i,a}|\le2^{120},\qquad |H_0(M_*)|\ge1
\]
for some selected center \(M_*\). One width per center
with the largest coefficient normalized to one fits the
weight budget. With \(c_{i,a}=a/b(2\pi M_i/a)\) put
\[
 S_i(\rho)=\sum_a\lambda_{i,a}c_{i,a}e^{-\pi a\rho^2},
 \qquad Z_0(\rho)=\sum_i S_i(\rho)J_0(2\pi\rho R_i).
\]
All cancellations at the same norm on each side are free.
Remove all requested centers, both origins, and any further
sets \(I,J\) of at most \(P\) positive integers each. Then
\[
 \max\left\{
 \sum_{n\notin I\cup\{M_i\},\,n>0}r_2(n)|H_0(n)|,\
 \sum_{k\notin J,\,k>0}r_2(k)|Z_0(\sqrt k)|
 \right\}>\tfrac14 .                                        \tag{5}
\]
This compares an absolute-tail **certificate** with its
required accuracy. It imposes no lower bound on an exact
symbolic evaluation across distinct indices.

### Splitting the inverse integral

Fourier inversion gives
\(H_0(x)=2\pi\int_0^\infty Z_0(\rho)J_0(2\pi\rho\sqrt x)\rho\,d\rho\).
Write \(W=2^{20}M_*^{1/3},\ r_0=55364000,\ R_0=2^{r_0}\).
On \([M_*-W,M_*]\) the part through \(R_0\) varies by at
most \(2^{200}WR_0/D<2^{-500}\). To check the derivative,
\(|J_0(t)|,|J_1(t)|\le2/\sqrt t\) follows from their angle
integrals by cutting at distance \(1/\sqrt t\) from each
endpoint and integrating by parts on the interior for
\(t\ge1\). For \(J_1\) the interior costs at most
\(4\cot(1/\sqrt t)/t\) before dividing by \(\pi\), and
\(J_0\) uses \(4\csc(1/\sqrt t)/t-2/t\).
The product of the first Bessel function and the derivative
in \(x\) of the second is at most \(3/(M_i^{1/4}x^{3/4})\).
The remaining radial integral is
\((1-e^{-\pi aR_0^2})/\delta\le16(1+\sqrt{\pi M_i}R_0)\).
Multiply by the weight budget to obtain the variation.

For \(r\ge r_0,\ R=2^r\) put
\[
 b_{i,r}=\max_{R\le\rho\le2R}(R/D)|S_i(\rho)|,\qquad
 E_r=\sum_{i,a}|\lambda_{i,a}|c_{i,a}(R/D)
                         (1+aR^2)e^{-aR^2}.
\]
Then \(\sum_r E_r\le2^{140}\). In fact
\(c_{i,a}\le16(a+D\sqrt a)\) and the resulting factors are
bounded by \(16(u^2+u)(1+u^2)e^{-u^2}\) with \(u=\sqrt a R\).
For \(u\le1\) sum a geometric series, and above one use
the Gaussian decay under doubling. In particular
\(\sum_i b_{i,r}\le E_r\) and
\((R^2/D)\sum_i\sup|S_i'|\le 16E_r\) on the block.
If \(\sum_{i,r} b_{i,r}<2^{-60}\), the high part is below
.01 throughout the interval, using both Bessel bounds
and integrating blockwise (cost at most \(2^{22}b_{i,r}\)
per block and label). The low variation then gives
\(|H_0(x)|>.9\) everywhere there.

### Enough different spatial indices remain

For the number \(A(T)\) of lattice points through radius
\(T\), use \(|A(T)-\pi T^2|\le80T^{2/3}\) for \(T\ge1\).
Sandwich the disk by convolutions of disks of radii
\(S=T\pm\epsilon\) with the normalized radius-\(\epsilon\)
disk, \(\epsilon=T^{-1/3}\). At frequency length \(\rho\)
the transforms multiply to
\[
 \frac{S J_1(2\pi S\rho)}{\rho}
 \frac{J_1(2\pi\epsilon\rho)}{\pi\epsilon\rho}.
\]
Use \(\sqrt S\rho^{-3/2}\min(1,1/(\epsilon\rho))\)
as an absolute bound. Grouping the \(8q\) vectors of
maximum coordinate \(q\) and splitting at \(1/\epsilon\)
gives at most \(40\sqrt S\,\epsilon^{-1/2}\). The area
difference fits the stated constant. The same sandwich
handles strict boundaries by a one-sided limit.

Consequently the half-open interval
\([M_*-W,M_*)\) contains over \(3W\) points counted
with multiplicity. Other requested centers are farther
than \(W\). For a second moment put \(B=M_*^{1/3}\).
For each integer in the interval split its prime occurrences
into consecutive products at most \(B\), discarding the
occurrence causing each overflow and starting a new block.
Three overflows would force the integer above \(B^3\).
With at most three blocks and two discarded occurrences,
\[
 \tau(n)^2\le 64\sum_{d\mid n,\,d\le B}d_{64}(d).
\]
Indeed submultiplicativity gives at most 16 times the
largest block divisor count to the sixth power. On prime
powers \((e+1)^6\le\binom{e+63}{63}\) follows by induction.
Sum by multiples using \(W/d+1\le(1+2^{-20})W/d\).
Since \(r_2\le4\tau\), the second moment is bounded by
\(2^{10}(1+2^{-20})W(1+\log B)^{64}<2^{1740}W\).
Cauchy bounds the removed multiplicity by
\(\sqrt{P\,2^{1740}W}<W\). This proves the spatial
alternative in the small high-part case.

### If the high part is large

If \(\sum b_{i,r}\ge2^{-60}\), there is an \(i,r\) with
\[
 b=b_{i,r}\ge2^{-240}(E_r+(r-r_0+1)^{-2}).
\]
Otherwise sum the right side over fewer than \(2^{23}\)
labels and use the bound on \(\sum E_r\). Freeze the
\(S_j\) at a maximizer \(\rho_*\in[R,2R]\). Use a square
of integer pairs starting in each coordinate at
\(\lceil\rho_*/\sqrt2\rceil\), with side \(L=R2^{-700}\).
The points have \(\rho=\sqrt{u^2+v^2}\in[\rho_*,\rho_*+2L]\).
The derivative bound on the \(S_j\) continues to hold up
to \(3R\) with constant 32. On this square
\[
 \sqrt{\rho D}(R/D)Z_0(\rho)=
 \sum_j \frac{\sqrt{D/R_j}}{\pi}(R/D)S_j(\rho_*)
         \cos(2\pi\rho R_j-\pi/4)+\epsilon,\qquad
 |\epsilon|<2^{-400} b .
\]
Indeed the freezing error costs at most
\(2^{14-700}E_r\). The Bessel correction costs at most
\(2^{25}E_r/(RD)\). The coefficient sum in absolute
value is below \(2^{260}b\), and the chosen coefficient
has magnitude at least \(b/\pi\).

For clarity the needed phase average is uniform even on
the first frequency block. For any nonzero absolute sum
or difference \(\delta\) of label radii, including
\(2R_i\), separation implies
\(2^{-8000000}\le\delta\le2D\).
The square average of \(e^{2\pi i\delta\rho}\) has
modulus below \(2^{-3747}\). Fix \(v\) and use the
smallest \(\ell\in\{2,3,4,5\}\) with
\(\delta/R^{\ell-1}\le2^{-200000}\).
Such an order exists since \(2D/R_0^4<2^{-200000}\).
The derivatives of \(\rho\) in \(u\) of orders 2 to 5 are
\[
 \frac{v^2}{\rho^3},\quad
 \frac{-3uv^2}{\rho^5},\quad
 \frac{3v^2(4u^2-v^2)}{\rho^7},\quad
 \frac{15uv^2(3v^2-4u^2)}{\rho^9}.
\]
Each has constant sign and magnitude within a factor
\(2^{10}\) of \(R^{1-\ell}\) at its order. The same
holds after up to three shifts of size at most
\(Q=2^{30000}\), since \(u/R\in[.70,1.42]\) and
\(|v/u-1|<1/1024\).

Difference \(\ell-2\) times by arbitrary positive shifts
\(h_j\le Q\). By the integral formula for differences the
second derivative is comparable within the same factor to
\(\lambda=\delta\prod h_j/R^{\ell-1}\). Minimality gives
\(2^{-8000000}/R\le\lambda\le2^{-110000}\).
The shortened length \(L'\ge R2^{-701}\) satisfies
\((L')^2\lambda\ge2^{47362598}\).
The [second derivative estimate](prime_norm_window_shell.md)
with the larger comparison constant costs at most
\(2^{40}(\sqrt\lambda+1/(L'\sqrt\lambda))<2^{-54000}\)
for the normalized sum. In detail, exclude intervals
where the derivative is within \(\sqrt\lambda\) of an
integer. There are at most \(2^{10}L'\lambda+3\) such
intervals, each of length at most \(2^{11}/\sqrt\lambda\).
On each remaining piece use the monotone first derivative
bound from summation by parts. Undo at most three steps
using \(B^2\le2/Q+4\max_h B_h\) for the normalized
van der Corput sums. This gives the claimed mean bound.

Pair the displayed cosine sum with the chosen cosine.
The constant term has magnitude at least \(b/(2\pi)\).
All cross frequencies, the doubled frequency and the
freezing error together leave a mean of magnitude above
\(b/10\), also for complex coefficients. Removing any
\(P\) squared frequencies deletes a fraction at most
\[
 12\cdot 2^{1400}\sqrt P(1+\log(9R^2))^{3/2}/R
                                                  <2^{-12555}
\]
of the square, by Cauchy and
\(\sum_{k\le T}r_2(k)^2\le16T(1+\log T)^3\).
The fraction bound decreases with \(R\). Thus the
absolute mean still exceeds \(b/12\) when deleted points
are set to zero. Undo the normalization and sum over
\(L^2\) points. The remaining absolute spectral mass is
at least \(2^{-1405}b\sqrt{RD}\), exceeding one even
with \(b\ge2^{-240}/(r-r_0+1)^2\) alone. Passing to
whole shells can only increase the sum. This proves (5).

## Replays and cost

Use one low-priority thread, Python 3.12, python-flint 0.9.0
and NumPy 2.5.5. Run the following scripts from this directory.
The numerical integrations are diagnostics. The rounding
test in (4) includes an interval for the omitted tails.

* [Mellin split](prime_norm_window_split.py). Twelve
  comparisons to the independently evaluated Dirichlet
  functions had peak residual below \(4.75\,10^{-26}\).
  Omitting the reflected sum failed all twelve at \(10^{-8}\).
  Reversing the pole sign failed nine at this threshold.
  Eighteen fixed and nine moving log-Gaussian profiles
  compared a Fourier grid with integration of a sharp
  cutoff via its error-function primitive. The peak
  difference was below \(3.56\,10^{-14}\). Swapping the
  profiles failed all 27. The 66 gamma tests through
  height \(2^{24}\) gave scaled residual below .003512.
  Both reversed correction signs lost on 15 high cases.
* [Ring](prime_norm_window_ring.py). Compared 276 small
  annuli with full lattice histograms and four larger
  cases through \(2^{30}+13\) with independent scans.
  Certified all 42 distinct counts at 112-bit precision.
  Removing frequency zero broke all 42, and dividing
  both cutoffs by 64 missed all ten designated counts
  by more than half a unit. The leading Bessel expressions
  alone were within a quarter on all 42. The full replay
  used 73,370 nominal neighboring indices and 121,759
  spectral indices, of which 17,207 and 36,095 respectively
  were occupied. It examined 113,760 spatial points
  versus 9,928 for the zero-span control on those labels.
* The same replay used 72 miniature three-row panels
  of widths 7, 3, 1 and six-bit fields. Each packed value
  matched direct counting. A separate unpacked XOR of
  one-based addresses chose the same candidate or empty
  result. Rows 1, 2 and 3 were selected 37, 16 and 19
  times. Of 59 nonempty selections, 32 passed the
  [two proof ladders](prime_norm_window_turns.py) and 27
  were rejected, agreeing with trial primality. The other
  13 selections were empty. Repeated labels, small numbers
  and the test distribution preclude a yield estimate.
* [Signed mixtures](prime_norm_window_ring_bounds.py).
  At centers 4,093 and 4,177 use three relative widths
  \(1/16,1,16\), with single rings, signed combinations
  and two weights chosen to cancel a specific term.
  Drop the eight largest absolute contributions per side
  after combining by index, measuring only \(3000\le n\le5200\)
  and \(1\le k\le900\). The smallest of the eight larger-side
  residuals was above 18.19. The two narrow and wide
  extremes gave respectively 41.25 on the spectral side
  and 268.26 on the spatial side. These are partial
  absolute sums. Also tested 288 derivative enclosures,
  the height scales and the deletion and timing bounds.
* Independent analytical checks covered the pole, moving
  exchange, Bessel normalization, truncation, low-frequency
  variation, second moment, phase differences and deletions.
* Seven timed M4 invocations including two probes, a
  failed complex-power conversion and repetitions used
  3.81 CPU seconds, 4.22 summed wall seconds and at most
  73,105,408 bytes peak RSS. The final script runs used
  .70, .91 and .43 CPU seconds respectively. All were
  offline, with zero accelerator or Colab expenditure.
  No production labels were tested.

### Physical budget

For all 8,388,605 positions, even duplicating every index
between labels, (4) needs fewer than \(2^{110731001}\)
indices, before precision and arithmetic costs. This is
an upper bound. The separate necessity bound (5) exceeds
\(2^{110700000}\) retained indices on at least one side
for the stated absolute certificate. At one bit per index
and 320 decimal GB/s that alone exceeds \(2^{110699933}\)
years. The one-year allowance below fits fewer than
\(2^{67}\) one-bit visits.

Keep the [wide draw](prime_norm_window_wide.md) with
124,574,976 input bytes, three independent rows, no prior
exclusions and, under Dirichlet GRH, more than
\(2^{166099973}\) prime starts per spacing and slot.
The conditional success floor above .5137469 requires
acquisition and verification on time. Select by the first
odd flag among the first two rows, defaulting to the third,
then its one-based XOR address. At physical sizes use
separate masks to avoid field overflow. Reuse the one
count per position across the masks. The primary and
independent replay allowances of 652,514,127 and
664,385,680 T4 square equivalents at .0066899224 seconds
each total 2,447.21 T4-hours. With 75 reserve days,
three setup hours, 120 input seconds and .001 seconds per
position there are 16,226,733 whole seconds for the wheel,
CRT, acquisition, mask arithmetic, rounding, recovery,
retries and handoffs. At a rate of \(p\) dollars per
T4-hour the two verification allowances alone cost
\(2447.21p\) dollars. On the hypothetical one-bit device
charged at that rate the list would cost over
\(8760p\,2^{110699933}\) dollars. No rental rate or
realized hardware throughput is assumed.

The [independent direct estimate](prime_near_stream_order.md)
remains 138,830–159,129 modeled T4-years for 50 percent,
or 150,971–173,427 in the
[clustered model](prime_near_affine_trials.md).
There is no qualifying discovery or measured time saving.

### Next calculation

Test a signed cancellation **across** indices. For the
unnormalized ring in (4) write \(q=\pi/a\) and expand the
angular average to get
\(e^{-q(M+n)}\sum_{j\ge0}(q^2Mn)^j/(j!)^2\).
Consecutive powers of \(n\) can be summed by differentiating
the planar theta function. Check whether grouping those
derivatives around the peak admits a closed remainder
for both the direct and reflected sums, including their
signs. Compare the number and precision of required
derivatives with the cost of reading one center directly.
A series evaluated separately to \(j\) of order \(qM\)
already exceeds the budget.
