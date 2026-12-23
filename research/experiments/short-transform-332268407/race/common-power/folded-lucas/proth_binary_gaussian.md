# A linear numerator for the shared primality screen

The [signed test](proth_binary_signed.md) can use an affine numerator
\(aM-2zb\) in the signed slope \(z\). This removes the common degree
48 and 47 polynomials by changing the measurement. The two integers
\(a,b\) still depend on a power with a 332-million-bit exponent. The
scaled replay isolates exactly where the cost remains.

[Replay](proth_binary_gaussian.py) · [Input construction](proth_binary_radix.md)
· [Parity decoder](proth_binary_syndrome.md)

## Exact identities

Take the first \(K=2^{23}-1\) positive eligible slopes in increasing
order, with the fixed radix input or any of the extended signed inputs.
Use \(m=125000000,\ k=41096440,\ D=m+k-1=166096439,\ H=2D\).
With the same \(x\) for all labels, set
\[
 W=1+2^{m-2}x,\quad M=2W-1,\quad B=M+1,\quad E=W(W-1),
 \qquad J=E/2,\quad X=2^J,\quad G=X-i.
\]
For each \(s\), take \(z=\pm s\equiv3\bmod4\). Put
\(A=1+4s^2,\ d=M^2+4s^2,\ n=d/A,\ Z=M-2zi\). Here \(A\mid W\),
\(2^{H-58}<n<2^H\), and \(0<d/2^H-1<2^{-71}\).
The Gaussian integer
\[
 \pi=Z/(1+2zi)=(B/A-1)-2z(B/A)i
\]
has norm \(n\). Substitution \(i\mapsto M/(2z)\bmod n\) is a
surjective ring map since \(2z\) is invertible and \(M^2=-4z^2\bmod n\).
It sends \(\pi\) to zero. Its kernel has index \(n\), hence equals
\((\pi)\). The signed test proves that \(G\) is zero modulo \(\pi\)
at a prime, and a unit there at a composite.

For a common multiplier \(T=t_1+it_2\), write
\[
 a+ib=BTG=B(t_1X+t_2)+iB(t_2X-t_1).
\]
Since \(B/Z=1+1/\pi\), the desired phase is
\[
 \theta_s=\Re(TG/\pi)\bmod1=(aM-2zb)/d\bmod1.
\]
Use two XOR sums. In each, include the label's 46-bit tag when
\(\lfloor (aM-2zb\pm 2^{H-33})/d\rfloor\) is odd. XOR the results
and decode up to two hits. Three or more hits can alias. Individually
verify every reported prime with \(2^{(n-1)/4}\equiv-1\bmod n\)
as in the [order proof](proth_binary_phase.md).

A prime has \(\theta_s=0\). Even with an absolute error at most \(2^{-36}\)
in each argument before flooring, its two floors straddle the integer.
A composite hit requires \(\|\theta_s\|<2^{-32}\), where the norm
means distance to the nearest integer.

## Compact seeds

Choose a uniform \(p\)-bit prime \(q\). Conditional on it choose
\(U_1,U_2\) independently and uniformly in \([1,q-1]\), and set
\(t_j=\lfloor 2^S U_j/q\rfloor\). For any positive integer modulus \(R\)
compute the reduced multiplier as
\[
 t_j\bmod R=\lfloor ((2^S U_j)\bmod qR)/q\rfloor .
\]
The short version uses \(S=D+128,\ p=96\), with a 288-bit description.

At a composite and \(0<|\ell|<2^{46}\), the Gaussian rational
\(\ell G/\pi\) lies outside \(\mathbb Z[i]\). Otherwise \(n\mid\ell^2\)
by the unit property and norms. Its distance to the lattice is at least
\(1/\sqrt n\), so either its real or imaginary coordinate has distance
greater than \(2^{-D-1}\) to an integer. Apply the
[rounded multiplier estimate](proth_binary_compact.md) to that coordinate.
The proof bounds the average over \(q\) of the absolute conditional
Fourier mean by the triangle inequality. The other coordinate contributes
a factor of modulus at most one conditional on the same \(q\).

For harmonic bound \(L>3+p\log 2\), prime population lower bound \(P\),
and coordinate distance greater than \(2^{b-S-1}\), the resulting bias is
\[
 \eta=L\left(2^{-b}+\frac{L\lfloor (S+p)/(p-1)\rfloor}{P}\right)
          +\frac2{2^{p-1}-1}.
\]
The geometric sum at the zero multiple of \(q\) contributes at most
\(2^{-b}\). Using \(L=70,\ P=4\cdot10^{26},\ b=128\) gives
\(\eta<2.142\cdot10^{-17}\). The same Fejér smoothing at depth \(2^{46}\)
with padding \(2^{-39}\) bounds each composite hit by
\(4.72560\cdot10^{-10}\). The union bound over the entire batch is
**0.00396412**. This is a probability over seeds at a fixed input.
The number of primes present at that input is unknown.

## Can a few samples reconstruct the phase vector?

Use a second distribution with \(S=2^{50},\ p=224\). It needs 672 bits
of description. The shift is implicit, costing 50 modular squarings
for \(2^S\bmod qR\). The power \(X\) remains a separate calculation.

Assume at least \(C=5242880\) composite labels. Otherwise more than
three eighths of the batch are primes and two uniform independent draws
already succeed with probability above 60%. Fix any nonzero integer vector
\(e\) supported on at most \(C\) composites with \(|e_j|<2^{46}\).
Then \(V=\sum_j e_jG/\pi_j\) is outside the Gaussian lattice. Indeed,
integrality, after multiplying by the product of the supported
denominators and reducing at a supported \(\pi_i\), would imply
\[
 n_i\mid e_i^2\prod_{j\ne i}n_j.
\]
But \(\gcd(n_i,n_j)\) divides \(4|s_i^2-s_j^2|<2^{58}\) and
\(92+58(C-1)<H-58\). The product cannot supply the required divisibility.
The denominator of \(V\) has magnitude at most \(2^{DC}\) with
\(DC=870823698104320\). A coordinate therefore has distance greater
than \(2^{-DC-1}\) to an integer. Now \(L=160,\ P=5\cdot10^{64},\
b=160\) give
\[
 \left|\mathbb E\exp(2\pi i\textstyle\sum_j e_j\theta_j)\right|
 <2^{-150}.
\]
The replay verifies both prime population inequalities using the
Rosser–Schoenfeld bounds and \(\log 2<0.694\).

### Adaptive pieces

Order the labels by \(s\). The probability of a simultaneous fit within
\(2^{-36}\) modulo one everywhere is **below \(2^{-72}\)** for the union
of the following three classes. Choose one class, then allow arbitrary
contiguous pieces, dimensions \(r\ge1\) and coefficients after seeing the
seed. For each interval and dimension, prescribe one feature space per
class before drawing the seed.

* Polynomials in signed \(z\), degree below \(r\), with total dimension
  at most 256 over all pieces.
* Linear combinations of integer features of magnitude at most \(2^{96}\),
  with total dimension at most 8192.
* Linear combinations of real features, with total dimension at most 8192
  and unwrapped predicted values of magnitude at most \(2^{40}\).

In the polynomial case some piece contains at least \(10\cdot2048r\)
composites by the dimension budget. Split that many into ten disjoint
blocks of \(2048r\). In each block weight the first \(r\) moments by
entries in \(\{0,1,2,3\}\). For moment \(j\), the integer sum has at most
\(1+3\cdot2048r\cdot2^{28j}\) possible values. The product over moments
is at most \(2^{(22+14(r-1))r}<4^{2048r}\). Subtract two weight vectors
with identical moments to get a nonzero integer relation \(c\) with
\(|c_j|\le3\). In the integer feature case the same argument uses
ten blocks of \(64r\) and at most \(2^{118r}<4^{64r}\) possible sums.

For real features, restrict to independent columns in each such block.
Choose a maximal absolute determinant square row minor and break ties
in advance. By Cramer's rule each row is a linear combination of the
chosen rows with weights in \([-1,1]\). Round those weights to the
nearest multiple of \(2^{-96}\), and use their integer numerators as
features. For the bounded predictions the extra pointwise error is at
most \(8192\cdot2^{40}\cdot2^{-97}=2^{-44}\). Zero rank is immediate.

For any interval and dimension admitting enough composites, fix the ten
relations in advance. A fit forces every one to satisfy
\[
 \left\|\sum_j c_j\theta_j\right\|
 \le 3\cdot524288(2^{-36}+2^{-44})=\rho.
\]
Put \(L_0=2^{14}\). The kernel
\(\left|L_0^{-1}\sum_{j=0}^{L_0-1}\exp(2\pi ijx)\right|^2\)
is at least \((19/25)^2\) on this interval, by
\(\pi L_0\rho<6/5\) and \(\sin y\ge y-y^3/6\) there for \(y\ge0\).
Its Fourier coefficients are nonnegative, sum to one and have constant
term \(1/L_0\). Disjoint supports ensure every nonconstant term in the
tenfold product has a nonzero vector with entries at most \(3(L_0-1)\)
in magnitude. The product expectation is at most \(2^{-140}+2^{-150}\).
The union bound is therefore
\[
 K^2(256+2\cdot8192)(25/19)^{20}(2^{-140}+2^{-150})<2^{-72}.
\]
This addresses whole-vector fits under the long-shift distribution.
Finding only the hits, choosing special seeds and nonlinear algorithms
remain open.

## Replay and remaining cost

There were 38 candidate instances across eight small batches, with
seven prime instances. For each batch the replay took 12 seeds of
each type. All 912 phase comparisons agreed between a common residue
modulo twice the lcm of the \(d\)'s and independent Gaussian division
using individual powers modulo \(n\). All prime hits survived. A
deliberately coarse one-sixteenth window in the smallest example added
one composite hit. The remaining examples had zero extra hits.
FLINT and the individual congruence agreed on primality. On 16
composite labels ordered by signed slope, all 48 disjoint-block checks
across 12 long-shift seeds violated the necessary third-difference
condition for a quadratic fit.

Ordinary powering still costs 332,192,875 binary squarings per candidate,
or the [dense joint computation](proth_binary_syndrome.md) uses over
249 TB for one modulus. The formula shortens the readout. It gives
no demonstrated end-to-end speedup toward the prize.

~~~sh
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint==0.9.0 --python 3.12 python -B -u proth_binary_gaussian.py
~~~
