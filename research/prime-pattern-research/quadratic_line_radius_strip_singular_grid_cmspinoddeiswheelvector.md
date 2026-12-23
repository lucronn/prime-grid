# One variance bound for all the coordinate classes

## Protocol and result · 2026-12-19

The [registered test](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheeltangent.md)
is to replace the separate scalar estimates of the
[exact-height argument](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelpoisson.md)
by one bound on the sum of the squared errors.
The distinction matters because both the row and
the requested low address depend on the draw.

Use \(K=166490646,\ T=2^K\) and the [whole-wheel
schedule](quadratic_line_radius_strip_singular_grid_cmspinoddeiswholewheel.md).
Let \(M\) be the odd wheel or one. Put \(B=M2^{m+2}\),
\(m\ge1,\ B\le\sqrt{16T}\). For an integer vector
\(w=(u,v,u',v')\), define \(A=\operatorname{diag}(1,1,3,3)\)
and \(Q(w)=w^tAw\). Keep the oriented residues
\(u,u'=1\bmod4,\ v,v'=0\bmod2\) that are primitive
at every prime dividing \(M\). Write \(c_y(z)\)
for the number of exact solutions of \(Q(w)=2y\)
in such a coordinate class \(z\bmod B\).

Partition those classes into fibers with the same
\(Q(z)\bmod 2B\). This value is well-defined since
\(B\) is even. Let \(E_y(z)\) be \(c_y(z)\) minus
its arithmetic mean in that fiber. Then
\[
                  \boxed{\sum_{y\le T}\sum_z |E_y(z)|^2
                         <2^{24}T^2.}                         \tag{1}
\]
In particular, the right side has **no cost in
the coordinate modulus**. This is an aggregate
integer-multiplicity statement. The proof does
not estimate a parity bit by rounding a main term.

## Fourier coefficients after scaling the frequency

Write \(\mathrm e(v)=\exp(2\pi i v)\) and \(N=16T\).
For each real \(\alpha\), approximate \(B^2\alpha\)
by a reduced \(a/q\) with
\[
  1\le q\le\sqrt N/B,\qquad
  |B^2\alpha-a/q|\le B/(q\sqrt N).
\]
Use Dirichlet approximation with the floor of the
upper bound, and the reciprocal of one plus this
floor in the error. Set
\[
 L=B^2q,\quad t=N^{-1}-i(\alpha-a/L),\qquad
 H^2=6N|t|^2L^2\le12B^2.
\]
At period \(L\) form the normalized sums
\[
 C_z(h)=L^{-4}\!\!\sum_{\substack{w\bmod L\\w=z\bmod B}}
       \mathrm e((aQ(w)-h\cdot w)/L).
\]
Writing \(w=z+Bv\) gives a quadratic phase
\(aQ(v)/q\) and a linear phase with coefficient
\((2aAz-h)/(Bq)\). Translation by \(q\) in each
coordinate therefore forces
\[
       h=2aAz\bmod B,\qquad |C_z(h)|\le12/(B^4q^2).           \tag{2}
\]
Indeed the remaining normalized sums modulo \(q\)
have absolute values at most
\(\sqrt{\gcd(2\eta,q)/q}\) for
\(\eta=1,1,3,3\), by squaring and differencing.

For \(h=0\), (2) and primitivity imply \(B\mid 2a\)
or all coefficients vanish. If \(B\mid 2a\) then
\(a=(B/2)a_1\) and \(q\) is coprime to \(2B\).
The rational phase has denominator dividing
\(2Bq\). On a fixed residue \(z\) its \(2B\)
component depends only on the fiber. Its \(q\)
component averages over the complete box modulo
\(q\), by CRT. Thus \(C_z(0)\) is constant within
every fiber. Subtracting the fiber means is an
orthogonal projection that kills this entire mode.

For fixed \(h\) the congruence in (2) has at most
\(g^4\) preimages, \(g=\gcd(2a,B)\), and none
unless \(g\mid h\) coordinatewise. This uses
\(3\nmid B\). Both the zero-mode statement and
the preimage count hold when the numerator is even.

## Summing before the union bound

Poisson summation on the four real coordinates
gives, for the Gaussian series in each class,
\[
 F_z=\sum_{w=z\bmod B}\mathrm e((\alpha+i/N)Q(w))
 =\frac{1}{12t^2}\sum_h C_z(h)
     \exp\!\left(-\frac{\pi h^t A^{-1}h}{2t L^2}\right).
\]
Let \(\Pi\) subtract the fiber means. First remove
\(h=0\), then use the contraction of \(\Pi\) on
the whole vector. Set
\[
 S_z=\!\!\sum_{\substack{h\ne0\\h=2aAz\bmod B}}
                 \exp(-\pi |h|^2/H^2).
\]
The punctured Gaussian bound in the
[scalar proof](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelpoisson.md)
gives \(\sum_z S_z<g^4\,2(H/g)^4=2H^4\).
Also each \(S_z<151\). Along each axis the
translated Gaussian sum is maximal at zero
by Poisson summation with positive coefficients.
Increase the width to \(H/B=\sqrt{12}\) in
lattice units. The complete one-dimensional sum
is at most \(\sqrt{12}(1+2/(\exp(12\pi)-1))<7/2\).
Thus \(\sum_z S_z^2<302H^4\), and (2) gives
\[
 \|\Pi F\|_2^2\le\frac{\sum_z S_z^2}{|t|^4 B^8 q^4}
            <302\cdot36 N^2 .
\]
Integrate in \(\alpha\) and use Parseval. For
\(Q=2y\le2T\) the squared damping costs at most
\(\exp(8\pi T/N)<5\). The constant
\(302\cdot36\cdot256\cdot5<2^{24}\) proves (1).

## Consequence for the actual row address

Use the full odd wheel henceforth. In a fiber at
\(Q=2y\bmod2B\), the number of classes is
\(2^{3m+1}C_{2y}\) with \(C_{2y}<2^{16}M^3\)
from the [primitive odd count](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelpoisson.md).
Indeed the oriented dyadic chart gives
\(n,n'\bmod2^{m+1},\ e,f\bmod2^m\).
Fixing \(n+3n'\bmod2^{m+1}\) leaves \(n\)
and both addresses free. Each triple of
\(n,e,g=e-3f\bmod2^m\) has exactly two dyadic
representatives. For \(y\) in the sampled interval
the primitive shell exceeds \(T/64\), so the
mean per class satisfies
\[
              \mu_y>T\,2^{-3m-23}/M^3.
\]
For any subset of at least \(S\) classes in this
fiber, a relative error greater than \(2^{-c}\)
in its count would force
\(\sum_z |E_y(z)|^2>S2^{-2c}\mu_y^2\) by Cauchy.
This applies to **every subset at once**, even
one chosen after seeing the address. By (1),
the maximum height mass \(64/T\) and \(386<2^9\)
draws, the failure probability is below
\[
                  2^{6m+85+2c-K}M^6/S .                     \tag{3}
\]
For \(S=1\) this already controls every primitive
coordinate selection on the exact sampled heights.

Now require the actual \(g\bmod2^m\), the full
wheel in the output, and any \(h\le m\) low bits
each of \(n,e\). The number \(U\) of compatible
odd vectors is at least \(M^2\delta>M^2/8\)
by the [local count](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelsections.md).
Each vector is primitive. Therefore
\(S=2^{2m-2h+1}U>2^{2m-2h-2}M^2\), giving
\[
       \Pr(\text{any failure})<2^{4m+2h+87+2c-K}M^4.          \tag{4}
\]
The main term is \(2^{-m-2h}A_y^{\rm pr}U/C_{2y}\).
This bound includes every permitted odd target and
every low dyadic target at once. No independence of
individual contributions has been used.

The following two choices both give (4) below
\(2^{-299787}\) using \(M<2^{47693}\). The counts
are strict lower bounds written as exponents of
two, on the stated events. For distinct heights
and addresses use the [same two moments](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelpoisson.md)
as in the scalar argument. The distinct-address
column costs an additional shared \(2^{-256}\)
exception over the schedule.

| Output bits \(m\) | Input bits each \(h\) | Accuracy \(c\) | Integer terms | Height splits | Distinct integer addresses |
|---:|---:|---:|---:|---:|---:|
| 41,000,000 | 0 | 1,000,000 | 125,442,927 | 84,394,802 | 84,394,738 |
| 27,000,000 | 27,000,000 | 2,000,000 | 85,442,927 | 4,394,802 | 4,394,738 |

At the second setting even (3) with \(S=1\)
is below \(2^{-204403}\). Both choices can be
used jointly by adding the risks. In the first
case 125,442,935 dyadic output bits still remain
at the root. These counts exclude explicit visits
to every occupied partial class as a cheap route.
The signed sum after further folds may be small.

## Finite checks

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvector.py
~~~

The [replay](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvector.py)
checked 2,146,816 one-coordinate frequencies at
\(B=4,8,16,20,40\) with odd, even and mixed
denominators. All 42,048 numerically nonzero modes
passed (2). Dropping the two in the support test
lost 28,480 of them. All 261,144 oriented primitive
zero-mode checks agreed within their fibers to
\(10^{-10}\). The five integer tests at
\((m,M)=(1,1),(2,1),(3,1),(1,5),(1,7)\)
had 32, 512, 8,192, 19,968 and 76,800 two-point
groups, respectively. The prime-researcher audit
improved the frequency multiplicity and Gaussian
constants. One M4 run used .26 CPU seconds, .29
wall and 49,594,368 bytes peak RSS. No production
powers, GPU work or search samples.
