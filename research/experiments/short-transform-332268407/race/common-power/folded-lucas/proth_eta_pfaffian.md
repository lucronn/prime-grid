# Can a Pfaffian contract the inverse pairs directly?

A matrix Pfaffian computes the parity of perfect matchings. In
characteristic two, a sum of a few matchgate tensors for the inverse
graph would allow direct contraction against many simple binary
weights. Two results limit this approach.

* Before the product cutoff, even imposing \(3T<a<2^{166096418}\),
  the binary graph needs more than \(2^{21907157}\) terms.
* **After every product, orientation and residue cutoff**, on the
  slice \(3T<a<2^{5170}\) the minimum number of terms equals the
  exact number of surviving pairs. This holds for any subset, with
  any nonzero weights. For example the [smooth products](proth_eta_products.md)
  alone certify 137,744,861,411 terms in the unmasked tail.
  A [single structured label](proth_eta_bundle.md) gives a larger example.

The latter statement includes the case of an empty slice after extra
filtering. These are representation bounds. The [histogram](proth_eta_histogram.md)
needs 256 contracted bits and a scalar calculation can avoid representing
the graph entirely. The product calculation does precisely that on a
known part of the sum. [Replay](proth_eta_pfaffian.py)

## What counts as one term

Work over a field of characteristic two. An \(N\)-bit tensor has one
coordinate per binary word. At position \(i\), creation \(c_i\) sends
0 to 1 and kills 1. Annihilation \(a_i\) does the reverse. At distinct
positions all operations commute. Their squares vanish and
\(a_ic_i+c_ia_i=I\).

A pure fermionic Gaussian tensor here means a nonzero tensor killed
by \(N\) linearly independent combinations of those \(2N\) operators.
This includes basis words and the tensor of principal Pfaffians of
any alternating matrix \(A\). Expansion at \(i\) gives annihilators
\(a_i+\sum_j A_{ij}c_j\). Bit flips interchange creation and
annihilation. One term can also carry an arbitrary scalar.

The anticommutator of two linear combinations defines the standard
nondegenerate alternating pairing. An annihilator space is isotropic,
hence has dimension at most \(N\). Contracting \(h\) bits against a
pure covector gives zero or a pure tensor. To see this, let \(L\)
be the full annihilator and \(K\) the \(h\)-dimensional annihilator
of the covector, acting from the right on the contracted bits. Only
elements of \(L\) with contracted component in \(K=K^\perp\) are needed.
This is a subspace of dimension \(N-h+\dim(L\cap K)\), by the rank
of the pairing between \(L\) and \(K\). Projecting to the remaining
bits loses \(\dim(L\cap K)\), leaving \(N-h\) annihilators.

Fixing bits therefore costs no extra terms. Summing out arbitrarily
many bits costs at most a factor of two. The all-ones covector is
the sum of the even and odd parts. The even part is the Pfaffian
tensor with all off-diagonal entries 1 since every even complete
graph has an odd number of perfect matchings. A bit flip gives
the odd part.

## Measuring a filtered span

Let \(D_j(v)\) be the dimension spanned by applying all products of
at most \(j\) creation and annihilation operators to \(v\), including
the identity. For \(0<x<1\) define
\[
 C_x(v)=(1-x)\sum_{j\ge0} x^j D_j(v).
\]
The dimension at each degree is subadditive under addition of tensors.
For a pure tensor, complete the \(N\) annihilators to a basis with
\(N\) other operators. Move the annihilators to the right, using the
scalar anticommutators. Every repeated operator reduces to its scalar
square. Only subsets of the other \(N\) operators remain, giving
\[
 D_j\le\sum_{i\le j}\binom Ni,\qquad C_x\le(1+x)^N .
\]
Thus \(C_x(v)/(1+x)^N\) is a lower bound on the required term count.

## Exact rank after the cutoff

Take any \(R\) distinct binary words \(w\) of length \(N\) with
pairwise Hamming distances at least \(D\), with nonzero coefficients.
If a subset \(F\) of positions distinguishes \(w\) from every other
word, multiplying the operators that flip the prescribed bits of
\(w\) kills the other words. This puts the individual basis word
\(w\oplus F\) into the span in degree \(|F|\).

Give it weight \(x^{|F|}\). For a fixed output word keep the largest
available weight, since it enters the span at the earliest such
degree. The sum of these retained weights is at most \(C_x\).
Starting with \(R(1+x)^N\), bound the losses as follows.

* For each ordered pair at distance \(d\), the sets missing every
  differing position have weight \((1+x)^{N-d}\). Subtracting all
  of them covers every failure to distinguish.
* For two input words, the smaller weight at any shared output is at
  most the geometric mean. Summing this mean over all output words
  gives \((1+x)^{N-d}(2\sqrt{x})^d\), by multiplying the contributions
  from agreeing and differing bits. Summing pair losses overcounts
  safely even when several inputs give the same output.

At \(x=1/4\) both losses have the same bound. Consequently
\[
 \text{term count}\ \ge R-2R^2(4/5)^D .
\]
If the error is less than 1, integrality and the \(R\) individual
basis words give equality.

Apply this to \(W=2^{332192807}\), \(3T<a<2^s\) odd and
\(b=a^{-1}\bmod W\) in \([1,W)\). Include any further filters.
For every \(i\ge1\), writing \(r=a^{-1}\bmod2^i\) in its least
positive representative gives
\[
 c=(ar-1)/2^i,\quad 0<c<a,\quad\gcd(c,a)=1,\qquad
 \lfloor b/2^i\rfloor=-c/a\bmod 2^{2s}
\]
whenever the indicated block fits. Two equal blocks force
\(ca'-c'a=0\), since its magnitude is below \(aa'<2^{2s}\).
The two reduced fractions then have the same denominator. Hence
**each disjoint block of \(2s\) bits after the bottom bit separates
every pair of different divisors**. For \(s=5170\),
\(D=\lfloor(m-1)/(2s)\rfloor=32126\). Even \(R=2^s\) satisfies
\(2R^2(4/5)^D<1\), checked by integer powers. Fixing upper bits of
\(a\) to zero brings this bound back to the full tail tensor.
The full tensor may require still more terms.

Distance can be much smaller in the central interval. In the
[quartic factors](proth_eta_quartic.md) take \(s=65,68\), assigning
the plus side to the operand congruent to 1 modulo 3. These two
pairs differ in just 14 bit positions in total.

## Before restricting the product

Set \(D=2^t\), \(3t\le166096418,\ 4t\le m\). Pin the first operand to
\[
 a=1-D+D^2(1+X),\qquad X=1+2u,\qquad 0\le u<D/4.
\]
This fixes bits and leaves \(k=t-2\) free. At the large parameters
these operands lie strictly between \(3T\) and \(D^3\).
Sum out all but the lowest \(4t\) bits of the inverse operand. Then
\[
 b=1+D+D^2y\bmod D^4,\quad
 y=-D-(1+2D)X\bmod D^2
   =D-1-2u+D(D-4-4u).
\]
This follows by multiplying by \(a\). The low and high halves of
\(y\) contain separate copies of the complemented bits of \(u\).
After fixing the other bits and flipping the complements, the
result is \(k\) copies of the three-bit tensor \(|000\rangle+|111\rangle\).

For one triple, the original tensor, six one-operator words, and one
two-operator projection onto \(|000\rangle\) give eight independent
vectors at costs \(0,1,1,1,1,1,1,2\). Tensoring these bases gives
\(C_x\ge(1+6x+x^2)^k\). Including the factor of two for marginalizing,
the original term count is at least
\[
 \tfrac12\left(\frac{1+6x+x^2}{(1+x)^3}\right)^k .
\]
With \(x=2\sqrt7-5\) and \(t=\lfloor166096418/3\rfloor\), the
base-two logarithm of this expression exceeds 21,907,157.
With unrestricted first operand take \(t=\lfloor m/4\rfloor\)
and get more than 32,860,734 bits in the exponent.

The replay checks the filtered dimensions of 50 Pfaffian tensors,
three products of triples, 2,040 exact projections and 155 complete
reciprocal windows. The rank thresholds use interval arithmetic or
exact integer comparisons.

~~~sh
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_eta_pfaffian.py
~~~
