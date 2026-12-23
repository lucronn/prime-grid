# The shortest additive relations at the visible root

On the [signed level-five grid](grid_aurif_tower.md#screening-the-grid), put
\[
 c=\sigma 2^a5^b,\quad T=5^{312}c^{625},\quad
 N=f(T)=25T^4+25T^3+15T^2+5T+1,\quad B=5c^2 .
\]
At every prime divisor of \(N\), the residue \(B\) has order 3125.
Use any signed sum of powers of \(B\), allowing repetitions,
negative powers and a different list at each candidate.

**The shortest sum vanishing modulo \(N\) without vanishing at a
complex primitive 3125th root has exactly \(4|c|+1\) terms.**
All shortest relations come from the defining equation of the grid,
up to sign and rotation. The next possible length after reduction
is \(4|c|+2\), and both lengths occur. This gives a pointwise bound,
including additions with parameters chosen separately at every
candidate. The [multiplicative calculation](grid_aurif_units.md)
treats a different class of expressions.

## Application to character sums

Consider a comparison at a candidate between products of sums
\[
 S=\sum_{j=1}^n \epsilon_j B^{e_j},\qquad \epsilon_j\in\{-1,1\},
 \qquad n\le 6{,}902{,}298.
\]
One can include a term for each [surviving signed pixel](grid_aurif_pixels.md).
The exponents and signs can depend on the pixel, the candidate and the
chosen Fourier frequency. This includes the entire visible cyclic
group \(\langle -B\rangle\) of order 6250. Conjugating
a complex phase corresponds to inverting the power in the residue ring.

Each product may contain **up to 5,777 sums**. Expanding their difference
gives fewer than
\[
 2^{1+23\cdot5777}=2^{132872}<2^{132878}\le4|c|
\]
terms, since \(n<2^{23}\) and \(|c|\ge2^{132876}\). Thus the two
products agree modulo \(N\) exactly when they agree at a complex
primitive root with the same phase tables. The same conclusion holds
for any comparison within this term budget after clearing invertible
denominators. In particular an equality of squared Fourier amplitudes
can be checked by counting phase differences.

For example, a single sum \(\sum_{j=0}^{3124}d_jB^j\) in this range
vanishes exactly when
\[
 d_\ell=d_{\ell+625}=d_{\ell+1250}=d_{\ell+1875}=d_{\ell+2500}
 \quad(0\le\ell<625).
\]
This is an exact integer check. Any prime-selection rule based on a
difference between complex and modular equality of these sums has
**zero extra exclusions**. Information encoded in the choice of
phase tables themselves is a separate issue. Testing for a common
factor with \(N\), or allowing coefficients with large expanded
weight, lies outside this equality bound.

## The evaluation kernel

The proof works with \(m=5^j,\ j\ge1\), \(d=5m\) and
\(T=5^{(m-1)/2}c^m\), where \(|c|\ge4\). The grid uses \(m=625\).
Let \(\xi\) be a complex primitive \(d\)-th root, \(z=\xi^m\),
\[
 s=z+z^{-1}-z^2-z^{-2},\qquad \alpha=1+cs\xi.
\]
Here \(s^2=5\). Evaluate the ring \(\mathcal O=\mathbb Z[\xi]\)
at \(\xi\mapsto B^{(d-1)/2}\bmod N\). This exponent is coprime to
\(d\), so passing from \(B\) to this root only permutes the phases.

Indeed \(r=5T^2=B^m\) and \(f(T)f(-T)=\Phi_5(r)\), with \(5\nmid N\).
Consequently \(r\) has order 5 at every prime divisor of \(N\), and
\(B\) has order \(d\) there. The substitution sends \(z\) to \(r^2\),
so \(\Phi_d(\xi)=\Phi_5(z)\) vanishes modulo \(N\).
It sends \((cs\xi)^2\) to 1 and \((cs\xi)^m\) to \(Tsz=-1\),
the [quartic identity](grid_aurif_quintic.md#proof-of-the-fifth-power-prediction).
Since \(m\) is odd, \(\alpha\) maps to zero.

The relative norm of \(\alpha\) to \(\mathbb Q(z)\) is \(1+Tsz\)
by taking all roots of \(x^m-z\). Its absolute norm is \(N\) by
expansion. Thus the principal ideal \((\alpha)\) has index \(N\)
in \(\mathcal O\). Evaluation is onto because it contains the
integer constants. Its kernel also has index \(N\), hence is
**exactly** \((\alpha)\). This holds for composite labels as well.

## Counting signed terms

For \(\beta=\sum_{j=0}^{d-1}d_j\xi^j\), group the coefficients
into \(m\) blocks
\[
 A_\ell=(d_{\ell+mi})_{0\le i<5},\qquad 0\le\ell<m.
\]
All coefficient representations of the same element differ just by
adding an integer constant to each block independently. Indeed the
difference polynomial has degree below \(d\) and is divisible by
\(\Phi_d(x)=1+x^m+x^{2m}+x^{3m}+x^{4m}\), with quotient of degree
below \(m\). Consequently the fewest signed terms representing
\(\beta\) is
\[
 L(\beta)=\sum_\ell\sum_{i=0}^4
       |A_{\ell,i}-\operatorname{median}(A_\ell)|.
\]
This is a norm on the additive lattice, invariant under multiplication
by \(\pm\xi^j\). Blocks with constant entries represent zero.

Multiplication by \(s\) acts within each block by cyclic convolution
with \((0,1,-1,-1,1)\). On each resulting block \(V\) it forces
\[
 \sum_i V_i\equiv0,\qquad \sum_i iV_i\equiv0\pmod5,
\]
since both congruences hold for the convolution kernel, its rotations
and all constant vectors. Every nonzero such block has length at
least 4. Otherwise its median-normalized entries sum to zero by the
first congruence and the length would have to be 2, a \(+1,-1\)
pair at distinct indices. The second congruence precludes this.
Multiplication by \(s\) preserves the set of nonzero blocks because
\(s^2=5\). Also \(L(s\gamma)\le4L(\gamma)\), so
\(5L(\gamma)\le4L(s\gamma)\).

A relation that vanishes only after evaluation is
\(\beta=\alpha\gamma\) for some nonzero \(\gamma\in\mathcal O\).

* If \(\gamma\) has a single nonzero block, then \(\gamma\) and
  \(s\xi\gamma\) occupy distinct blocks. Hence
  \(L(\beta)=L(\gamma)+|c|L(s\gamma)\ge1+4|c|\).
  Equality requires \(L(\gamma)=1\), i.e. \(\gamma=\pm\xi^j\).
  The choice \(\gamma=1+z\) gives length \(2+4|c|\), since
  \(s(1+z)\) has coefficients \((1,1,0,-2,0)\).
* For at least two nonzero blocks, \(L(s\gamma)\ge8\). Thus
  \(L(\beta)\ge(|c|-4/5)L(s\gamma)\ge8(|c|-4/5)>4|c|+2\).

These bounds prove the two lengths and the classification of the
shortest relations.

## A squared-amplitude version

Let \(M(\beta)\) be the mean of \(|\rho(\beta)|^2\) over all \(4m\)
complex embeddings \(\rho\) of the field. Then
\[
 M(\beta)=\frac14\sum_{\ell=0}^{m-1}
              \sum_{0\le i<j<5}(A_{\ell,i}-A_{\ell,j})^2 .
\]
To see this, average the phases \(\rho(\xi)^k\) over the primitive
roots. The average is 1 for \(d\mid k\), \(-1/4\) for
\(m\mid k,\ d\nmid k\), and zero otherwise, by subtracting the
geometric sum over nonprimitive roots from the full sum.

Every nonzero block contributes at least 1. The first two block
values are 1 and \(3/2\), obtained by splitting the five entries
between consecutive integers in proportions \(1:4\) or \(2:3\).
If the extreme entries differ by at least 2, their squared difference
contributes at least 4 and each intermediate entry contributes at
least 2 more from its differences with the two extremes.

For a single nonzero block of \(\gamma\) we therefore have
\(M(\alpha\gamma)=(1+5c^2)M(\gamma)\), since the two resulting
blocks are distinct and \(|\rho(s)|^2=5\). For two or more blocks,
\[
 M(\alpha\gamma)\ge2(\sqrt5|c|-1)^2>\tfrac32(1+5c^2)
 \qquad(|c|\ge4).
\]
Thus the exact first two squared-amplitude levels of nonzero kernel
elements are \(1+5c^2\) and \(\tfrac32(1+5c^2)\). This version tests
the coefficient spread even for expressions having many cancellations.

## Checks

The [one-thread replay](grid_aurif_fourier.py) uses Python 3.12 with
python-flint 0.9.0. It checks 6,561 normalized coefficient blocks,
including all blocks of length at most four. Ten blocks achieve
the least nonzero squared amplitude and 20 achieve the next.
It verifies 24 signed tower evaluations, including eight at order
3125, independently checks the order-25 norm by polynomial resultants,
and checks the two extremal relations. The run used 0.10 CPU seconds.
