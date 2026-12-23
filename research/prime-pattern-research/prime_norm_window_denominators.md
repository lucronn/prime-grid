# Summing complete angular denominators before evaluating the rows

## Protocol · 2026-12-20

Continue the [interval calculation](prime_norm_window_intervals.md)
for the three [wide rows](prime_norm_window_wide.md) with zero
prior exclusions. Preserve all the one-based masks and the
[proof and independent replay](prime_norm_window_turns.md).
Use the cardinal multiplier with the exact periodic equality
at integer inputs. First bound the change from the narrow
Poisson kernel. Group every reduced numerator of each
denominator dividing the spacing. Then combine the denominators,
all address frequencies, directions of the same norm and
conjugates before charging a scalar visit. Keep the unknown
central count inside the operation.

* Compare the direct lattice, finite histogram, periodic
  kernel, reduced numerators, transformed conic and grouped
  radii. Require a small end-to-end scalar evaluation for
  every unit mask of a miniature row, including selected
  primes, composite marks and zero counts. Test incorrect
  signs, missing central terms, missing zero modes and
  accidental use of zero-based addresses. Bound both
  infinite tails independently of the observed differences.
* Check whether any short adaptive list of complete radii
  can approximate the original sum, even if the zero mode
  is supplied exactly. Test a signed modification cancelling
  the zero mode while preserving every integer sample.
  Measure the size of the individual terms and the signed
  result separately from their absolute sum.
* For more general signed interpolation allow frequency
  indices through \(2^{100000}\) in absolute value and the
  same bound for the sum of absolute coefficients. Try
  to force a large transform somewhere by inversion. Check
  the resulting translated boxes by complete quadratic
  sums and a mean-square estimate at the remaining modulus
  after separating the large power of three. Verify the
  dyadic phase, twisted local products, density, mesh
  bounds and physical exponents independently.
* Use one low-priority offline M4 thread. Record probes,
  repetitions and failures. No production labels, cloud,
  GPU or predictive holdouts. Only a fully priced reader
  can change the time projection.

## Outcome

There is an exact way to combine all the reduced fractions
and eliminate the narrow kernel. In the transformed formula
even the terms at **every denominator dividing the wheel**
can be replaced by their common zero-frequency calculation
with negligible error. The spacing contains another large
factor. The remaining nonconstant terms cancel almost all
of that zero-frequency answer in the original interpolation.

For a prime-bearing row the following statements hold.

* In the full sum (3), each nonzero squared radius contributes
  less than \(2^{-38000000}\) in absolute value, even when
  all its directions, fractions and mask frequencies are
  already summed. In the original interpolation the constant
  contribution is above \(2^{68}\) for every requested bit
  and flag. Outside a set of draws of probability below
  \(2^{-13}\), every true total including later copies is
  below \(2^{66}\). Even an adaptively chosen list of
  \(2^{67}\) complete radii plus the constant misses the
  count. This tests direct numerical reconstruction before
  rounding and reduction modulo two.
* One can cancel the constant exactly by a signed profile
  with the **same** values on the progression. Now a
  short list misses every positive count. More generally,
  even arbitrary signed coefficients and frequencies up to
  the bounds in the protocol leave absolute mass above
  \(2^{39000000}\) over more than \(2^{166000000}\) distinct
  nonzero squared radii for any profile with magnitude
  at least one at a sample. This rules out a small absolute
  tail after individual terms are removed. An evaluator
  combining different radii with their signs could still
  exploit the cancellation.

## Equality first, then all reduced fractions

Use \(X=2^{332192840},\ Y=8\cdot3^{209590327}\) from
the [wide construction](prime_norm_window_wide.md).
For each row put \(N=2^a,\ a\in\{22,21,21\},\ L=4N,\ P=LS\),
\(M_j=A+jS,\ 0\le j<N-1,\ Y\le M_j<2Y\). The wheel
\(m\) divides \(S\), \(0<(N-1)S-Y<m2^{166100000}<Y2^{-104471}\).
Thus \(4Y<P<5Y\), \(2^{332192788}<S<X\). Write
\(b=\beta P=192\log 2,\ e(t)=\exp(2\pi i t)\).
For a set \(U\) of positions selected by a flag or a bit of
\(j+1\), retain the cardinal profile
\[
 F(t)=\sum_{j\in U}e^{\beta(M_j-t)}
       \left(\frac{\sin(\pi(t-M_j)/S)}
                   {L\sin(\pi(t-M_j)/P)}\right)^2.           \tag{1}
\]
Replace the kernel \(C_S(t-A)\) in the
[previous calculation](prime_norm_window_intervals.md)
by the exact integer indicator \([t=A\bmod S]\).
Every off-progression contribution disappears. This
removes a nonnegative subset of the earlier leakage.
On the progression only \(t=M_j+\ell P,\ j\in U,\ell\ge0\)
are retained, with weight \(2^{-192\ell}\). In particular,
for signed ordered counts \(r_2\),
\[
 \sum_{\substack{n\ge0\\n=A\bmod S}} r_2(n)F(n)
   =\sum_{j\in U}\sum_{\ell\ge0}2^{-192\ell}r_2(M_j+\ell P).
\]
The [conditional expectation bound](prime_norm_window_moments.md)
at displacement zero gives expected total of the unwanted
copies below \(2^{-137}\) over all positions together.
This error calculation assumes exact arithmetic.

More generally use \(F(t)=\sum_k f_k\exp(-B_k t/P)\),
\(B_k=b-2\pi i k\), with real values on the real axis.
For (1) the coefficients are
\[
  f_k=\frac{L-|k|}{L^2}\sum_{j\in U}e^{B_k M_j/P}
  \quad (|k|<L)
\]
and zero elsewhere. The inner sums use the binary products
of the [earlier masks](prime_norm_window_moments.md).
Since \(M_j<P/2\), \(\sum |f_k|<2^{118}\).
Write \(\Theta(z)=\sum_{x,y\in\mathbb Z}e^{-z(x^2+y^2)}\).
Orthogonality gives the exact scalar
\[
 \frac1S\sum_k f_k\sum_{q\mid S}\ 
   \sum_{\substack{0\le c<q\\ (c,q)=1}}
    e(-Ac/q)\,\Theta(B_k/P-2\pi i c/q).                     \tag{2}
\]
This identity includes the numerator zero at denominator
one and all the unknown central values.

### Which terms can be evaluated together

For \(h=(h_1,h_2)\) put
\[
 C_S(h)=\sum_{\substack{x,y\bmod S\\x^2+y^2=A\bmod S}}
                     e((h_1x+h_2y)/S),\qquad
 D_S(v)=\sum_{|h|^2=v} C_S(h).
\]
Opposite directions have conjugate phases. Define
\[
 H_F(r)=\sum_k \frac{f_k}{B_k}\exp(-\pi^2r^2/B_k).
\]
Poisson summation in each residue class in (2) gives
\[
 \boxed{\quad\frac{\pi P}{S^2}\sum_{v\ge0}
            D_S(v)H_F\left(\frac{\sqrt{vP}}S\right).\quad}    \tag{3}
\]
All series here converge absolutely. In detail, summing
at one reduced fraction first gives the product of
two quadratic sums
\(G(c,h_i;q)=\sum_{x\bmod q}e((cx^2+h_i x)/q)\),
with multiplier
\(\pi P\exp(-\pi^2 P|h|^2/(q^2B_k))/(q^2 B_k)\).
On the common grid its frequency is \((S/q)h\).
Equivalently, summing all the additive tests on the
common \(S\) grid first gives exactly \(C_S\), including
the lift factors \((S/q)^2\) and the normalization \(1/S\).

If \(|k|\le2^{100000}\), then
\(\pi^2\Re(1/B_k)>2^{-200000}\). For every
\(q\le\sqrt P\,2^{-100050}\) the nonzero modes cost
at most
\[
 \frac{\pi P}{b}\sum_k |f_k|
       \sum_{h\ne0}\exp(-2^{100}|h|^2)
 <2^{-1000000}
\]
in total, using \(|G|\le q\), at most \(S\) numerators
and \(\sum|f_k|\le2^{100000}\).
In particular \(m<2^{165988369}\) fits this range.
For (1) alone the same conclusion holds up to
\(\sqrt P\,2^{-64}\), using \(\pi^2\Re(1/B_k)>2^{-48}\).
The zero modes for **all** denominators combine to
\(C_S(0)\), with a local product below. Evaluating that
product for the whole spacing would require its prime
support. Give it for free in the cost test. The derivation
does not assume that such a list has been computed.

## How large a correction is needed

If one label is prime, then \((A,S)=1\) since it is
larger than \(S\). All labels are \(5\bmod8\) and
\(1\bmod3\). At an odd prime \(p\mid S\) there are
\(p-\chi_{-4}(p)\) solutions of the circle modulo \(p\)
and \(p\) lifts at each further digit. At \(2^e\mid S\),
\(e\ge3\), one coordinate is odd and the other is two
modulo four. Each such even coordinate leaves four odd
roots. Consequently
\[
 C_S(0)=2S\prod_{\substack{p\mid S\\p\ {\rm odd}}}
                          (1-\chi_{-4}(p)/p)>2^{-7}S.        \tag{4}
\]
Indeed the \(j\)-th distinct split prime is at least
\(4j+1\), so the loss in the logarithm is at most
\((1+\log(332192840))/4<8\log2\).

For (1) every unit mask includes at least \(N/16=L/64\)
positions in \(7N/8\le j\le N-2\). The high three
one-based bits are one throughout this range, and for
a lower bit the single missing word \(7N/8\) has it zero.
Here \(Y/P>.249\). For \(0\le t\le P/128\) one has
\(e^{\beta(M_j-t)}>2^{88}\). The squared numerator in
(1) integrates to \(P/256\) on this interval, while the
denominator is at most \(L^2\). Hence
\(\int_0^\infty F(t)dt>2^{74}S\). The zero term in (3)
is \(\pi C_S(0)\int F/S^2>2^{68}\).

Unconditionally, the expected sum for all \(2^{23}-3\)
positions including all wraps is at most
\[
 (2^{23}-3)2^{30}\sum_{\ell\ge0}(\ell+1)2^{-192\ell}<2^{53}.
\]
Markov gives the stated exceptional probability at \(2^{66}\)
for the entire draw. This uses no conditioning on finding a
prime. It follows that a successful full-count implementation
on a prime-bearing row usually needs cancellation exceeding
\(2^{67}\) from the nonzero part of (3).

### Cancelling the mean analytically

Put \(W(t)=\sin^2(\pi(t-A)/S)\) and
\(\lambda=\int F/\int FW\), integrating over \(t\ge0\).
Replace \(F\) by \(F(1-\lambda W)\). This preserves **every**
progression sample, keeps the zero term exactly zero
and needs only frequencies \(k,k\pm L\). In the preceding
integral estimate replace the mean \(1/2\) of the sine
square by \(3/8\) for its fourth power. Thus
\(\int FW>2^{73}S\) and \(\int F\le 2^{118}P/b\),
so \(\lambda<2^{70}\). The new profile lies well inside
the bounds in the protocol. Either integral is \(P\)
times a finite sum of coefficients divided by \(B_k\).

### Maximum size of any nonconstant term

For unit \(A\), the complete conic sums satisfy
\[
 |C_S(h)|\le16\tau(S)\sqrt{S\,\gcd(h_1,h_2,S)} .             \tag{5}
\]
At each prime power remove a common power from the
frequencies by uniform lifting, paying that power in
the sum. At an odd remaining prime power a primitive
frequency removes the nonunit additive tests. Completing
both squares leaves one signed complete sum
\[
 K_q(c,d)=\sum_{z\bmod q,\ (z,q)=1}e((cz+d/z)/q)
\]
with first argument a unit. Use the classical prime
Weil bound \(2\sqrt p\). At \(p^{2s}\), grouping the
last \(s\) digits forces \(cz^2=d\bmod p^s\), leaving
at most two roots. At \(p^{2s+1}\), \(s\ge1\), use
the last \(s\) digits and the remaining quadratic Gauss
digit at each root. This gives \(2\sqrt q\). For the
dyadic part a primitive frequency vanishes at exponent
at least two by translating a coordinate by half the
modulus. When the remaining exponent is one or zero
use the trivial bound, allowing the extra factor two
from (4) on the full dyadic lift. Multiplying proves (5).

For \(\log_2 n\le332402840\) we use
\(\log_2\tau(n)\le29\cdot32768+(\log_2 n)/16<22000000\).
There are at most 32,768 primes below \(2^{16}\) and
at each larger prime \(j+1\le2^j\le p^{j/16}\).
For \(0<v\le S\,2^{210000}\), use
\(r_2(v)\le4\tau(v)\), \(\gcd(h_1,h_2,S)\le\sqrt v\)
and \(|H_F|\le 2^{100000}/b\). The log base two of
the magnitude in (3) is below
\[
 100000+40+2\cdot22000000+52500-332192788/4<-38000000.
\]
Beyond this range use \(r_2(v)\le8v,\ |C_S(h)|\le S^2\)
and exponential decay \(\exp(-2^{-200000}vP/S^2)\).
At the cutoff its exponent is at most \(-2^{10000}\),
and the product of \(v\) with this exponential is decreasing.
This completes the signed short-list test for both profiles.

## Absolute mass after all equal radii have been combined

Here is a stronger test for a broader class of profiles.
Keep the bounds on \(|k|\) and \(\sum|f_k|\) from the
protocol and assume \(|F(M)|\ge1\) at any positive label.
The coefficients may depend on the draw. We give a
lower bound even if entire squared radii are discarded
by an adaptive absolute-error criterion.

### A translated box with large transform

With the Fourier convention \(e(-x\cdot\xi)\) in two
dimensions, \(F(P|x|^2)\) has transform
\(\pi H_F(|\xi|)\). By inversion at \(|x|^2=M/P\), its
transform has integral of the absolute value at least one.
Outside the disk of radius \(R=2^{100020}\) this integral
is less than \(1/2\) by
\[
  \pi|H_F(r)|\le\pi 2^{100000}\exp(-2^{-200000}r^2).
\]
Hence \(|H_F|\ge2^{-200050}\) somewhere inside the disk.
The gradient of \(H_F(|\xi|)\) has norm at most \(2^{100000}\)
by integrating \(2|x|\,|F(P|x|^2)|\) in the plane, since
\(b>100\). Put
\[
 J=\left\lfloor 2^{-300070}\sqrt{S/L}\right\rfloor
       > 2^{165796300}.
\]
Round the point of large transform to the grid
\(2\sqrt{L/S}\,(u_0,v_0)\). On the entire translated
box \(|u-u_0|,|v-v_0|<J\) the value at
\(2\sqrt{L/S}\,(u,v)\) has magnitude above \(2^{-200060}\).
This uses the mesh distance and the gradient bound, and
allows a displaced peak even for a profile of integral zero.

### An exact local formula on a subset of the radii

Write \(D=3^{69863450}\), \(Q=S/D\). The slope multiplier
is \(1\bmod3\) because \(3\mid(2^{22}-1)(2^{21}-1)\).
Thus \(3\nmid Q\), and \(2^e\Vert Q\) has \(e\ge25\).
We use only \(h=(2u,2v)\), \(n=u^2+v^2\) with
\[
                    (n,Q)=1,\qquad n=A\bmod3.               \tag{6}
\]
Every representation of \(4n\) has even coordinates.
At a prime-power component \(q\Vert S\), write
\(\lambda_q=(S/q)^{-1}\bmod q\).
For odd \(q\), completion of the two squares gives
\[
 C_q(2\lambda_q u,2\lambda_q v)
       =\chi_{-4}(q)K_q(-A,-\lambda_q^2 n).
\]
For \(B=2^e\) it gives
\[
 C_B(2\lambda_B u,2\lambda_B v)
       =2K_B(B/4-A,-\lambda_B^2 n).                          \tag{7}
\]
In (7) a test divisible by four cannot survive the
linear coefficient of valuation one. Dividing an even
test of valuation one by two leaves an odd linear
coefficient, killed by translation by half the reduced
modulus. For each odd test \(z\) the squared untwisted
Gauss sum is \(2B i^z\), giving precisely the shift \(B/4\).
Lifting in the last \(\lfloor e/2\rfloor\) digits forces
\(n=A\bmod8\) for any nonzero term. The at most four
roots give \(|K_B|\le4\sqrt{2B}\le\tau(B)\sqrt B\).

For \(D\), (6) gives a unit \(t\) with
\(At^2=\lambda_D^2 n\bmod D\). Lifting its two
stationary classes at the even exponent gives
\(2\sqrt D\cos(4\pi At/D)\) for the complete sum.
The argument differs from every cosine zero by at least
\(\pi/(2D)\) modulo \(\pi\), since \(D\) is odd. Its
absolute contribution is therefore at least \(2/\sqrt D\).
In particular all directions at squared radius \(4n\)
have **identical** local factors. There is no lost sign
when they are combined.

Define \(g(n)\) of period \(3Q\) to be zero outside (6).
Inside, take the product of the absolute values of the
\(K_q\)'s for \(q\Vert Q\), including the shifted argument
in (7) and excluding its prefactor two. Then on (6)
\[
  4g(n)/\sqrt D\ \le\ |C_S(2u,2v)|
                        \ \le\ 4\tau(Q)\sqrt S.             \tag{8}
\]
For normalized additive Fourier coefficients,
\(\|\widehat g\|_2\le\sqrt Q\). Indeed, for fixed unit
\(c,d\) the mean square of \(K_q(c,dn)\) is
\(\varphi(q)\) by orthogonality. Restricting the mean
to unit \(n\), still dividing by \(q\), leaves at
least \(\varphi(q)^2/q\). At exponent one only the value
\(-1\) at zero is removed. At higher exponents the
nonunits already vanish by the stationary condition.
Using the maximum \(\tau(Q)\sqrt Q\) bounds the unit
mean of the absolute product below by
\(\sqrt Q(\varphi(Q)/Q)^2/\tau(Q)\).

Let \(\mu\) be the mean of \(g(u^2+v^2)\) on a complete
square of side \(3Q\). The three-part contributes \(4/9\).
On the support, the density at each allowed \(n\bmod Q\)
relative to the uniform law is at least \(\varphi(Q)/Q\)
by (4) and the dyadic condition above. Consequently
\[
 \mu\ge \frac{4\sqrt Q}{9\tau(Q)(2+2\log Q)^3}.              \tag{9}
\]
Here \(Q/\varphi(Q)\le\zeta(2)\sum_{d\mid Q}1/d\),
by multiplying the local geometric sums.

### Transfer to every translated box

Use \(w(x)=(1-|x|/J)_+\) independently on the two
coordinates relative to their box centers. The weights
are at most one and sum to \(J^2\). For a reduced frequency
\(a/d\) on the \(3Q\) grid denote the weighted sum of
\(e(a(u^2+v^2)/d)\) by \(Z\), and put
\(E=Z-J^2G(a,0;d)^2/d^2\). This main term uses the
complete quadratic sum, including at even denominators.
Poisson summation with the transform
\(J(\sin(\pi Jt)/(\pi Jt))^2\) and \(|G|\le\sqrt{2d}\)
gives
\[
 |E|\le \frac{2J^2}d
 \left[\left(\sum_{j\in\mathbb Z}
        \left(\frac{\sin(\pi Jj/d)}{\pi Jj/d}\right)^2
                             \right)^2-1\right]\le2d.
\]
For \(d\le J\) the inner sum is at most
\(1+d^2/(3J^2)\). For \(d>J\) it is exactly \(d/J\)
by Fourier inversion of the triangle. Translations
only introduce phases in this bound.

For \(d>J\) use Cauchy on the two one-dimensional sums
over the numerators. For either coordinate, the squared
norm over all numerators is at most
\[
 d\sum_{l\mid d}(1+4J/l)(1+4Jl/d)\le25d\tau(d)J.
\]
Indeed \(x^2=y^2\bmod d\) requires \(l\mid x-y\) and
\(d/l\mid x+y\) for some \(l\mid d\). Both intervals
have length at most \(4J\) regardless of center.
Including the main term costs at most another \(2J^2\).
For \(d\le J\) sum the bound \(2d\) directly. Thus
over all reduced fractions of denominators dividing
\(3Q\),
\[
 \|E\|_\infty\le6Q,\qquad
 \|E\|_1\le162Q\tau(Q)J(1+\log(3Q)),\qquad
 \|E\|_2\le32Q\sqrt{\tau(Q)J(1+\log(3Q))}.
\]
We used \(\sum_{d\mid 3Q}d\le3Q(1+\log(3Q))\).
After weighting by \(\widehat g\), the main term is
\(J^2\mu\). The relative error is bounded by
\[
 72 Q\tau(Q)^{3/2}(2+2\log Q)^3
                 \sqrt{1+\log(3Q)}\,J^{-3/2}<2^{-4000000}. \tag{10}
\]
Indeed \(110730948<\log_2 D<110730949\),
\(221461800<\log_2 Q<221463000\),
\(\log_2\tau(Q)<15000000\) by the same cutoff at
\(2^{16}\), and the exponent from the constant and
logarithms is below 122. This estimate removes the
large zero-frequency bias that would arise from applying
a positive box directly to \(|C_S|^2\).

### Counting only after all the cancellations

Each vector retained in this box contributes to a
squared radius \(4n\) from (6). Its other representations,
including those outside the box, have the same coefficient
in (3) by (7) and the odd-prime formulas. Therefore (8)–(10)
give a lower bound on the absolute sum **after** grouping
by squared radius:
\[
 \frac{\pi P}{S^2}\,2^{-200060}\frac{4}{\sqrt D}
                  \frac{J^2\mu}{2}>2^{39000000}.             \tag{11}
\]
The box lies inside \(4n\le S2^{210000}\).
By (8) and \(r_2(4n)\le4\tau(4n)\), each such entire
term has absolute value below \(2^{-128000000}\).
These bounds yield more than \(2^{166000000}\) distinct
nonzero terms even if one deletes any \(2^{67}\) radii.
Cauchy's inequality gives a second moment above
\(2^{78000000}\) for unbiased importance sampling of
one radius with inverse-probability weights in the full
sum. Methods summing different radii together remain open.

## Reproduction and price

Use one offline low-priority M4 thread from this directory.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_denominators.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_denominator_check.py
~~~

### Scalar comparisons

The [grouped replay](prime_norm_window_denominators.py)
uses three positions, \(L=16,\ b=32\log2\), with starts
13 through 133 by 24 at \(S=24\), 109 through 253 by
72 at \(S=72\), and 2053, 3565, 8101 at \(S=1512\).
The first nine rows compare modular theta values grouped
by denominator to the independent histogram. All twelve
compare (3) to that histogram. The histogram includes
every norm through \(4P-1\), checking both the earlier
narrow kernel and the exact indicator. Direct positive
counts are checked separately. The largest omitted spatial
tail is below \(10^{-19}\) by bounding the number of
points on turn \(\ell\) by \(9P(\ell+1)\) and damping
by \(2^{-32\ell}e^{\beta M_{\max}}\).

For the transformed side truncate after
\(V=\lceil72/\gamma\rceil\) where
\(\gamma=\min_k \pi^2P\Re(1/B_k)/S^2\). With
\(|C_S|\le S^2\) and \(r_2(v)\le8v\) at \(v>0\),
the analytic tail is at most
\[
 \frac{8\pi P}{b}\sum_k|f_k|e^{-\gamma(V+1)}
                 (V+1+1/\gamma)(1+1/\gamma).
\]
The largest bound across the twelve rows and the nine
additional zero-integral controls was \(4.83\cdot10^{-14}\)
or less, with maximum \(V=291369\). Both the full circle
transform and a separate combination of the odd and dyadic
transforms gave the same results to the reported precision.
The latter computes the complete local tables once per
input and reuses them across all radii. In the small cases
it also compares every entry to the full table.

All 84 denominator groups yielded 27 matching mask totals
when summed. The radial calculation reproduced all 63
totals, including 27 with the mean cancelled. Worst
absolute numerical discrepancy under either implementation
was below \(3.32\cdot10^{-11}\). These are numerical
comparisons with floating-point transforms. The analytic
tail bounds exclude roundoff. Reversing the angular phase
failed all nine reduced-sum rows. Missing the constant
in the original formula, omitting the central counts
or using zero-based bits affected all twelve rows.
There were nine zero sites, six composite sites with
positive multiplicity above one and one empty address.
At the larger spacing, the two proof ladders and trial
primality gave two rejections and one acceptance on the
three recovered addresses.

### Scaling control

With \(A=4S+13\), retain all three positions. The final
column counts the smallest number of negative terms
needed to reach the upper side of the quarter-unit
tolerance, if the most helpful terms come first. Allow
the full analytic tail for free. This is a numerical
ordering diagnostic on the small cases.

| Spacing | Exact flag total | Constant | Absolute sum | Largest other magnitude | Terms needed |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 24 | 16 | 228.68389 | 514.37468 | 57.45775 | 11 |
| 72 | 24 | 130.65627 | 395.86838 | 41.78344 | 5 |
| 216 | 16 | 126.08230 | 466.00804 | 41.36634 | 6 |
| 648 | 24 | 125.92131 | 715.50459 | 35.73187 | 6 |
| 1944 | 24 | 125.91553 | 1094.18276 | 29.85402 | 5 |

The small required counts fluctuate. The physical
conclusion uses (4)–(11), independently of this trend.

The [local checks](prime_norm_window_denominator_check.py)
matched 1,288 circle transforms, 273 three-power phases
and 51 products with the full CRT twists. Omitting the
dyadic phase broke 132 comparisons. All 60 translated
boxes matched direct summation and the program checked
92,160 individual frequency error bounds. Independent
analytical checks covered the local phases, Fejér
estimate, position of the final eighth and mean bound.

Five timed invocations including an input probe, the
original replay, the local checks and two scaling runs
used 2.70 CPU seconds, 2.97 summed wall seconds and
310,476,800 bytes peak RSS. Reusing the two smaller
tables reduced peak RSS in the scaling run to
101,695,488 bytes, with .55 CPU seconds versus .67.
Single-run timings measure the miniature controls only.
No production labels, GPU, Colab or predictive holdouts.

### Decision and next test

Keep the [wide draw](prime_norm_window_wide.md), zero
prior exclusions and over \(2^{166099973}\) prime starts
per slot and spacing under Dirichlet GRH. The probability
floor above .5137469 assumes timely execution. Charge
124,574,976 input bytes, 120 seconds for input, three
setup hours, .001 seconds per position, 75 reserve days
and 652,514,127 plus 664,385,680 square equivalents at
.0066899224 T4 seconds for proof and independent replay.
Only 16,226,733 seconds remain. At 320 decimal GB/s
even \(2^{67}\) individual bit visits exceed this budget.
Retire individual-radius truncation in (3).

The [separate direct estimate](prime_norm_window_reciprocal.md)
is about 138,222 years for 50% on a T4 and a concurrent
M4 thread under its own local-density, independence and
throughput assumptions. The December 20 [EFF listing](https://www.eff.org/awards/coop)
still shows the $150,000 award for at least 100 million
digits. The [rules](https://www.eff.org/awards/coop/rules)
require a deterministic proof, earliest verifiable
discovery among valid claims and qualifying refereed
publication before filing. No discovery or prize claim.

The next test is a **signed sum over different radii**.
For the full power of three, split the additive phase
into its last half of digits and a shorter numerator.
Try evaluating a whole progression of squared radii by
orthogonality before applying the coprime component and
the smooth weight. Compare to (3) on small complete inputs,
including nonunit radii and the central terms. Price all
residual progressions and reject a transform that merely
reconstructs (2) at the original spacing.
