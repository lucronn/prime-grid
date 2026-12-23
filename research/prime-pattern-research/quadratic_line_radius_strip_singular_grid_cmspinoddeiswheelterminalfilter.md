# Unconditional support of a prescribed set of paired slopes

## Question and sampling law · 2026-12-19

How often can the [ordinary reader](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelearlypool.md)
encounter even one representation in a short list of slope
classes? Count every positive pair before parity or decoding.
Use no prime distribution hypothesis. Put
\[
 K=166490646,\quad d=111490646,\quad T=2^K,\quad D=2^d .
\]
On the clipped strips the norm satisfies
\[
 2^{2K-133}<N=h^2-2t^2<T'^2/2<T^2/2,\qquad
 N=D-1\bmod 2D,\quad N=1\bmod3,\quad (N,M)=1 .
\]
Here \(M\) is the odd wheel. For a fixed width \(n\) the
number of uniformly sampled starts is
\[
 H_n=\frac{\delta C T'^2}{9Dn}>\frac{T^2}{2^{30}D},
 \qquad T'>T/4,\quad C>.623,\quad\delta>.127,\quad n\le2^{18}.
\]
Use the actual wheel density in the denominator even when
discarding the odd conditions for an upper count. Each
centered signed position determines one start at this width.
A prime has exactly one such position. The number for any
norm is at most \(\tau(N)/2\) by the
[centered ideal count](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelearlymass.md).

Take a dyadic \(4\le Q\le T\). For at most \(S\) paired odd
classes modulo \(Q\), count a hit when some positive odd
\(r,z\) satisfy
\[
                 r^2+6z^2=N,\qquad r=\pm\rho z\bmod Q
\]
in one of those classes. The set can depend on earlier draws
if fixed before each fresh draw. Choosing after a draw from a
prescribed union is covered by charging the size of the union.
The bounds below refer to ideal uniform draws. A rejected
terminal rank can be charged separately as in the sampling law.

## Counting all supported norms

For \(Q\ge D\) the slope reduced modulo \(D\) determines
\[
                 z^2=(D-1)/(\rho^2+6)\bmod 2D .
\]
Indeed changing an odd number by \(D\) preserves its square
modulo \(2D\). There are at most two classes for \(z\bmod D\)
because the four odd roots modulo \(2D\) pair under addition
of \(D\). For each \(z\) there are at most two classes for
\(r\bmod Q\). Counting in \([0,T)^2\), where \(D,Q\mid T\),
gives at most \(4T^2/(DQ)\) pairs. Equivalently these are at
most four translates of the lattice
\[
       z=0\bmod D,\qquad r=\rho z\bmod Q
\]
or its reflection, each of determinant \(DQ\). For \(Q\le D\)
lift to \(D/Q\) paired classes modulo \(D\) and use the same
count at \(D\). Thus at most \(4ST^2/(DQ)\) distinct norms
are supported, including composites and imprimitive pairs.

By the [short-divisor second moment](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelterminalfifteen.md),
\(\sum_{N\le T^2,\ N=D-1\bmod 2D}\tau(N)^2<2^{434}T^2/D\).
Cauchy applied once to the union bounds the signed positions
by \(2^{217}(T^2/D)\sqrt{S/Q}\). Divide by \(H_n\) and sum over
at most 256 draws to obtain
\[
 \Pr(\text{any represented slot in the sets})\le
                       2^{255}\sqrt{S/Q}.
\]
For prime slots alone the count without a sieve already gives
\(2^{40}S/Q\) by uniqueness of the centered position.

## A uniform sieve even at the largest period

In one of the translates above put \(U^2=DQ\) for \(Q\ge D\),
or \(U=D\) after lifting to \(D\). In either case
\(U/T\le2^{-27500000}\). The box contains exactly \(T^2/U^2\)
points of that translate. Choose a shortest nonzero lattice
vector \(v\). Pigeonholing the integer square
\([0,\lfloor U\rfloor]^2\) modulo the lattice gives
\(|v|\le\sqrt2 U\). It is primitive in the lattice and
nonzero modulo every odd prime, since division by such a
common prime would preserve the dyadic congruences.
Parallel lattice lines in direction \(v\) have spacing
\(U^2/|v|\). The box meets at most
\(1+\sqrt2 T|v|/U^2\le3T/U\) lines. On each one the points
have consecutive integer indices in steps of \(v\).

Use \(Z=2^{13749000}\). At each split prime \(p\le Z\) of
\(\mathbb Q(\sqrt{-6})\), the norm factors modulo \(p\) into
two independent linear forms. At least one has nonzero
derivative along \(v\). Select one forbidden index class
where this form vanishes. Every prime norm in the search band
exceeds \(Z\) and must avoid that class. This argument works
also on lines through the origin and where both roots coincide.

Let \(\mathcal D\) consist of squarefree integers through
\(Z\) supported on split primes, including one, and put
\[
                  G=\sum_{e\in\mathcal D}1/\varphi(e).
\]
For a line with \(m\) points the Selberg upper is \(m/G+Z^2\).
To verify constants, define the real weights by
\[
 \sum_{\substack{a\in\mathcal D\\e\mid a}}\lambda_a/a
                  =\mu(e)/(\varphi(e)G).
\]
Inversion gives \(\lambda_1=1\) and
\[
 |\lambda_a|=\frac{a}{\varphi(a)G}
 \sum_{\substack{b\in\mathcal D,\ b\le Z/a\\(a,b)=1}}
                       1/\varphi(b)\le1 .
\]
For the inequality include all products of such \(b\) with
divisors of \(a\) in \(G\). Square the sum of \(\lambda_a\)
over the simultaneous forbidden classes met at each index.
Survivors contribute one. CRT gives \(m/[a,b]\) with error
at most one for each pair of weights, costing at most \(Z^2\)
in total. The main coefficient is
\[
 \sum_{a,b}\frac{\lambda_a\lambda_b}{[a,b]}
 =\sum_{e\in\mathcal D}\varphi(e)
       \left(\sum_{e\mid a}\lambda_a/a\right)^2=1/G ,
\]
using the divisor sum for \(\gcd(a,b)\).

For a numerical lower without an asymptotic estimate, sum
\(1/\mathrm N\mathfrak a\) over nonzero integral ideals of
norm at most \(Z\) in \(\mathbb Z[\sqrt{-6}]\), calling the
result \(J\). The ramified primes two and three cost at most
three together, and the inert primes cost at most
\(\zeta(2)\). The two choices of prime ideal at each split
prime give two ordinary split-supported integers, each at
most \(Z\). For either integer, grouping by its radical \(e\)
and allowing all positive exponents gives at most
\(1/\varphi(e)\) per radical. Thus \(J\le3\zeta(2)G^2<5G^2\).
The principal ideals generated by \(r\pm z\sqrt{-6}\) with
\(1\le z\le r\le\sqrt{Z/7}\) are distinct since the only units
are the two signs. Their norms are at most \(7r^2\). Hence
\[
             J\ge\frac27\sum_{1\le r\le\sqrt{Z/7}}\frac1r
                    >\frac{\log(Z/7)}7,\qquad G>520 .
\]

Summing over the lines of one translate gives at most
\[
 \frac{T^2}{U^2}\left(\frac1G+\frac{3UZ^2}T\right)
              <\frac{T^2}{512U^2}
\]
prime hits, since the second term in parentheses is at most
\(3\cdot2^{-2000}\). Thus the prime support per paired slope
is below \(4T^2/(512DQ)\). For at most 256 draws this gives
\[
       \Pr(\text{a prime hit in the sets})\le 2^{31}S/Q .
\]
For the [172-start plan](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelearlypool.md)
use \(\sum n=8388518<2^{23}\) and the exact population instead.
The upper becomes
\[
          \frac{4\cdot16\cdot9\sum n}{512\delta C}
                     \frac SQ <2^{27}S/Q
\]
for positive \(S\). All probability bounds can be capped at
one. These are counting arguments. Constructing the sieve
weights at this level would itself be prohibitive. The proof
uses no fitted parameters or production computation and gives
no measured acquisition speedup.
