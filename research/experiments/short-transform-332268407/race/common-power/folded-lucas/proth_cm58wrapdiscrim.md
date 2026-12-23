# Two determinant derivatives for detecting a composite

The [log GCD window](proth_cm58wraplogwindow.md) uses cyclic
differences to isolate prime labels. For the cyclic determinant
below, differentiating twice gives a prime test with a fixed gap
but the first nonzero coefficient already locates a factor.
For a Fourier Vandermonde determinant, the same differentiation
can be evaluated quickly on quadratic phase inputs. Its normalized
response is exactly one for every invertible single chirp, even
on composites. [Replay](proth_cm58wrapdiscrim.py)

## Cyclic shifts

Write \(e_n(x)=\exp(2\pi i x/n)\) and let \(P\) be the cyclic
shift on \(n\) coordinates. For odd \(n>1\) define
\[
 D_n(z)=\prod_{a=0}^{n-1}\det(I-zP^a)
 =\prod_{a,b\bmod n}(1-ze_n(ab))
 =\prod_{d\mid n}(1-z^d)^{n\varphi(d)/d}.
\]
The last expression groups shifts by their order \(d\).
At \(z=-1\) each determinant is \(2^{\gcd(a,n)}\). The
double binary log of that determinant is the log-window entry.

Remove the factor from the identity shift and take
\[
 E_n(z)=-\frac1n\log\frac{D_n(z)}{(1-z)^n},\qquad
 R_n(\tau)=\tau^2\frac{d^2}{d\tau^2} E_n(e^{-\tau}).
\]
For \(\tau>0\), two equivalent expressions are
\[
 \begin{aligned}
 R_n(\tau)&=\sum_{d\mid n,\ d>1}\frac{\varphi(d)}d\Psi(\tau d),
 &\Psi(x)&=\left(\frac{x}{2\sinh(x/2)}\right)^2,\\
 R_n(\tau)&=\tau^2\sum_{j\ge1}j(\gcd(j,n)-1)e^{-j\tau}.
 \end{aligned}
\]
The second identity follows by expanding the logarithms and
using \(\sum_{d\mid m}\varphi(d)=m\).

At \(\tau=1/\sqrt n\), **\(R_n<3/5\) exactly for primes**.
On a composite the smallest prime \(p\) is at most \(\sqrt n\).
Since \(\Psi\) decreases, this one term contributes at least
\((2/3)\Psi(1)>0.61\). On a prime the only term is at \(d=n\).
Using \(\sinh u\ge u+u^3/6\) bounds it by
\((1-1/n)/(1+n/24)^2\), below 0.55 at 3 and 5 and decreasing
from 5 onwards.

For the live labels, use one common scale
\(X=2^{166096435}\) and \(\tau=1/X\). A composite has a prime
divisor between 948,967,414 and \(X\), giving \(R_n>0.91\).
For a prime, \(n/X>256\) and
\(\Psi(x)<4x^2 2^{-x}\le2^{-238}\) for \(x\ge256\).
The same weighted sum used for the location decoder can therefore
be approximated by
\[
         2^{36}\sum_i(\log_2 n_i)\exp(-100R_{n_i}(1/X)).
\]
Each exponential differs from the prime indicator by less than
\(2^{-130}\). With fewer than \(2^{24}\) labels of binary log
below \(2^{29}\), the total error is below \(2^{-41}\).

### Limits of two evaluation routes

The first nonzero coefficient of \(E_n(z)\), or of
\((z\,d/dz)^2 E_n(z)\), occurs precisely at the least prime
factor \(p\). Any analytic substitution vanishing at the origin
preserves or increases this order. A Padé approximation there
with numerator degree below \(p\) must have zero numerator if
it matches at least through that degree and has nonzero denominator
at the origin. It must either return zero or fail to match the
first nonzero term. In particular on a semiprime with factors
within a factor of two, this method needs numerator degree
above \(\sqrt{n/2}\) for a nonzero response. This is a different
obstruction from [saturation of the pooled log](proth_cm58wrappade.md).

The other natural evaluation point, \(-1\), already gives
\(\log_2 D_n(-1)=\sum_a\gcd(a,n)\). For \(n=pq\) with
distinct odd primes this is
\((2p-1)(2q-1)=4n+1-2(p+q)\) by CRT. An estimate within
ten bits leaves at most eleven candidate integer sums. Solving
the quadratic for each recovers the factors. These arguments
leave other ways of computing the second derivative open.

## Fourier Vandermonde curvature

For a real displacement \(v\), move the nodes to
\(z_j(t)=e_n(j)\exp(itv_j)\). Take the negative second
derivative of \(\log|\det(z_j(t)^k)_{j,k=0}^{n-1}|\) at zero.
For a complex input \(f\), add the results for its real and
imaginary parts. Differentiating each chord gives
\[
 C(f)=\frac14\sum_{i>j}\frac{|f_i-f_j|^2}{\sin^2(\pi(i-j)/n)}
      =\frac12\sum_{k=0}^{n-1}k(n-k)|\widehat f_k|^2 ,
\]
using the unitary Fourier transform with negative sign. For
the last equality apply Parseval to the differences at each
lag. The needed sum of
\(\sin^2(\pi k j/n)/\sin^2(\pi j/n)\) over nonzero \(j\)
equals \(k(n-k)\) by expanding a length-\(k\) geometric sum.

For \(f_j=e_n(cj^2+aj)\), put \(g=\gcd(c,n)\), \(r=a\bmod g\).
The squared Fourier magnitudes are \(g\) on \(k=r\bmod g\)
and zero elsewhere. This follows by grouping the Gauss sum
in blocks of length \(n/g\), then squaring the primitive sum
and using orthogonality. Summing the quadratic over the class gives
\[
           C(f)=\frac{n(n^2-g^2)}{12}+\frac{nr(g-r)}2.
\]
Any variation from the unit value is computable from the single
GCD and the offset.

### Many shifts of a common chirp

For \(f_j=\sum_a w_a e_n(cj^2+aj)\) with \(c\) a unit, set
\(u=(4c)^{-1}\bmod n\). Completing the square leaves the same
unit-modulus Gauss phase on every term. It cancels in the squared
magnitude. Normalizing by \(C_0=n(n^2-1)/12\) gives
\[
 \frac{C(f)}{C_0}=\sum_{a,b}w_a\overline{w_b}\,
       e_n(u(b^2-a^2)) K_n(2u(a-b)),
 \quad K_n(j)=
 \begin{cases}
 1& n\mid j,\\
 -3/((n^2-1)\sin^2(\pi j/n))& n\nmid j .
 \end{cases}
\]
The kernel comes from differentiating a geometric sum twice
to evaluate \(\sum_k k(n-k)e_n(jk)\). This takes quadratically
many terms in the number of shifts, independently of \(n\).

For \(c=1,\ n=1\bmod4,\ n\ge5\), take \(|a|\le B\le n/4\)
with \(B\ge1\) and \(\sum |w_a|\le1\). Replacing the phase
times kernel above by the following function of \(h=a-b\)
alone costs less than \(8B/n\), or \(24B^2/n^2\) for real weights.
\[
 K_\infty(h)=
 \begin{cases}
 1 & h=0,\\
 0 & h\text{ odd},\\
 -12/(\pi h)^2 & h\ne0\text{ even}.
 \end{cases}
\]
Indeed \(u=(3n+1)/4\). For odd \(h\) the squared sine is a
squared cosine at \(\pi h/(2n)\), at least \(1/2\), so the
entry costs at most \(7/n^2\). For nonzero even \(h\) put
\(x=\pi |h|/(2n)\). Then \(\sin x\ge2x/\pi\) and
\(0\le\csc^2 x-1/x^2\le\pi^2/12<1\) by
\(x-\sin x\le x^3/6\). The magnitude differs from the limiting
one by at most \(4/n^2\) and is at most \(4/h^2\).
The remaining phase angle is bounded by \(\pi B |h|/n\).
Multiplying by the magnitude costs at most \(2\pi B/n\).
With real weights the paired terms need only the cosine, costing
at most \(2\pi^2 B^2/n^2\). Summing preserves the entry bounds.

At \(B=2^{64}\) on the live family, these bounds are below
\(2^{-332192740}\) and \(2^{-664385481}\), respectively.
They concern the normalized second derivative and the specified
shift family.

## Checks

Direct differentiation of the Fourier product and the divisor
sum agreed on 37 odd moduli. The largest prime response was
0.5360 and the smallest composite response was 0.8275.
All 1,638 perturbed semiprime reconstructions succeeded.
The chord formula agreed with 189 single and 204 mixed chirp
calculations. All 39 limiting comparisons met the stated bounds.
One low-priority thread used 0.144 internal CPU seconds and
0.38 seconds elapsed.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint==0.9.0 --python 3.12 python -B proth_cm58wrapdiscrim.py
~~~
