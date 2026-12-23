# Finding the occupied lattice classes

## Protocol · 2026-12-18

Keep the original accepted start law, wheel and signed slopes from
[the one-layer family](quadratic_single.md). Use \(D=Z/2\). The rows
of \(P\) are \((u,2V),(-w,2T)\), so \(\det P=Ds\) and the sum of
their squared lengths with weights 1 and 2 is \(A\).

* Reduce the unique index-\(D\) row lattice modulo \(D\), writing
  \(P=M B_0\). Bound the entries of \(M\) including skew bases.
  Test recovery of an oriented basis from its Gram matrix by one
  coprime shear and a Gaussian gcd. Require an exact bijection to
  the input solutions, including shared norms, imprimitive pairs,
  both determinant signs and common factors of \(s,D\).
* Collapse right unimodular basis changes before counting work.
  Check the conjectured count \(m\prod_{p\mid m}(1-\chi_{-8}(p)/p)\)
  for \(m=|s|\) against all index-\(m\) column Hermite forms and
  independent conic residues for odd \(m\le105\). Also test the
  determinant lift and the cost of omitting the unit condition.
  Sum the counts to \(2R-1\) by a short Möbius convolution. Compare
  against the independent summatory calculation by prime-researcher.
* Replay complete oriented Gaussian lists for \(A=7\bmod8\) below
  512 with spacings \(Z=8,16,24,32,40,48\), restricting each slot
  to \((A,Zs)=1\). Use direct positive square pairs as the oracle.
  Count rejected classes, multiple hits, basis reductions and gcd
  steps. Track the distinction between local survival and actual
  occupancy. Do not infer an all-algorithm lower bound from a
  particular choice of lattice index.
* Charge the 233.276-day selection budget to the full class count.
  Reject a per-class approach that needs even one target-sized
  operand transfer beyond the nominal 320 GB/s reference. Require
  an implementable generator or aggregate with its discarded work
  and proof costs before changing the direct discovery estimate.
  Only toy inputs, scalar bounds and one low-priority CPU thread.

## Independent reverse-count proposal before measurement

Instead of fixing the start and looking for a line, sum over
four-square points first. Test the prime-researcher proposal
to impose the dyadic shell and determinant on the bottom digits,
then impose only linear congruences on the remaining digits.
For each odd projective direction charge its local isotropic
exclusions and the full wheel. Try to bound the *mean* number
of normalized outputs per slot between 0.98 and 1.02 over
accepted starts. Demand uniform error control including skew
lattices, the narrow geometric windows and large common divisors.
Check dyadic lift multiplicity, dual equations, small odd densities
and orientation against independent finite controls. A count
averaged over starts earns no per-start selection credit. Compare
a sampler weighted by representations with a uniform slot.

### Conditional refinement before measurement

Test the stronger prediction that for each signed slope \(s\)
the mean representation count splits equally, up to relative
error 0.001, among all its admissible column lattices. Fix
both 64-bit leading interval bins and the residues of the two
start integers modulo \(2^{64}|s|\). Impose the orientation on
the dyadic seeds before testing a line, since arbitrary rotations
may permute lines. Sum over all right kernels. Deliberately freeze
one right kernel as a negative control. Require the lower bound
to include the gcd rejected by the sampler, including arbitrary
large primes. Test small prime powers, composites, next determinant
digits, linearized dyadic coordinates, alias bounds and both local
character signs. Reprice Markov overflow at 153 and 160 million
emissions and at \(2^{28}\).

### Larger cells after the 64-bit check

The initial certificate left over six million bits in the dual
estimate before charging the auxiliary conditions. Try 100,000
leading interval bits and 100,000 low bits on **each** start
coordinate, in addition to the slope modulus. Keep the same
mean tolerance. Raise the large-prime gcd threshold to
\(2^{500000}\), the dual short-vector cutoff to
\(2^{600000}/T\), and shrink the smoothing scale by the extra
precision. Include both the union over primes and the reciprocal
cell mass. This tests an exact representation filter only.

## The inverse Gram problem

Write \(m=|s|\). At a valid [oriented point](quadratic_single.md)
the matrix \(P\) in the protocol satisfies
\[
 J_0=PP^t=\begin{pmatrix}(A+x)/2&-y\\-y&(A-x)/4\end{pmatrix},
 \qquad x=3\bmod8,\quad y=1\bmod4 .
\]
Thus \(x^2+8y^2=A^2-8D^2s^2\). At every prime dividing
\(Ds\), one of the diagonal entries is a unit by the weighted
trace \(A\). The rows of \(P\) generate a rank-one direct
summand modulo \(D\), by the unit pivot and zero determinant
there. Its inverse image in \(\mathbb Z^2\) is the unique
index-\(D\) lattice containing both rows. Indeed any lattice of
this index contains \(D\mathbb Z^2\). Choose a positively
oriented Gauss reduced basis \(B_0\) of this lattice. Then
\(P=M B_0,\ \det M=s\).

For basis lengths \(l_1\le l_2\), the angle has sine at least
\(\sqrt3/2\). Since one of the independent rows of \(P\) has
nonzero second coordinate in this basis, \(l_2\le2\sqrt{A/3}\).
Also \(l_1^2\le2D/\sqrt3\). Cramer's rule gives
\[
 |M_{i1}|\le2A/(\sqrt3 D),\qquad
 |M_{i2}|^2\le2A/(\sqrt3 D).
\]
On the specified rectangle \(A/D<7.55\cdot10^7\), giving
27 and 14 magnitude bits respectively.

### Which small matrices describe different classes?

Modulo right multiplication by determinant-one integral matrices,
\(M\) specifies its column lattice. The index is \(m\) and
the sign of the determinant is fixed. Reduce modulo \(m\). At
every \(p^e\parallel m\) the image is a line since \(P\)
contains a unit entry there. Moreover
\(\operatorname{im}J_0\subseteq\operatorname{im}P\subseteq
\operatorname{im}M\) and all three images are the same line.
For any generator \(v\) of it,
\[
 q_2(v)=v_1^2+2v_2^2\text{ is a unit},\qquad
 J_0=A\,vv^t/q_2(v)\pmod m.
\]
This follows by symmetry and the weighted trace. Conversely,
for an integral \(J_0\) with these residues, determinant
\(D^2s^2\) and weighted trace \(A\), the inverse Gram
\(G=M^{-1}J_0 M^{-t}\) is integral. Locally write
\(M=U\operatorname{diag}(1,p^e)V\) with \(U,V\) invertible.
In \(U^{-1}J_0 U^{-t}\) the first diagonal is a unit and the
off-diagonal vanishes modulo \(p^e\). The determinant forces
the second diagonal to vanish modulo \(p^{2e}\). This proves
the assertion even at common prime factors of \(D\) and \(s\).

In particular each class fixes one conic residue
\[
 (x/A,y/A)=(v_1^2-2v_2^2,-v_1v_2)/q_2(v)\pmod m .
\]
The inverse takes the image of \(J_0/A\), valid because its
determinant vanishes and its weighted trace is one. Each such
residue lifts smoothly for the determinant equation at all
odd slope primes. Of the \(p+1\) projective directions at \(p\),
\(1+\chi_{-8}(p)\) are isotropic. Each surviving direction has
\(p^{e-1}\) lifts. The exact count, including \(C(1)=1\), is
\[
 C(m)=m\prod_{p\mid m}(1-\chi_{-8}(p)/p)
     =\sum_{d\mid m}\mu(d)\chi_{-8}(d)m/d.
\]
The [replay](quadratic_gram.py) sums this on odd \(m\le 2R-1\)
using quotient intervals, a short Möbius prefix and
\((\mu\chi)*\chi=\mathbf1_{n=1}\). The independent
prime-researcher calculation summed \(C*\chi=\mathrm{id}\)
on the odd integers directly, grouping by quotient and the
period-eight character prefix. Both give **166,937,251,745,571**
of 219,282,624,166,362 original Hermite classes.

### Constructing an oriented basis

A positive integral \(G\) obtained above is primitive since any
common prime of its entries divides \(J_0\), hence both \(A\)
and \(Ds\). Its determinant is \(D^2\). If necessary add \(k\)
times row two to row one and perform the corresponding column
operation, with
\[
 k=D/\gcd(D,G_{11}^{\operatorname{bitlength}(D)}\bmod D).
\]
At \(p\mid D\) where \(G_{11}\) is a unit this leaves the
pivot unchanged modulo \(p\). Otherwise \(G_{12}=0\bmod p\),
\(G_{22}\) and \(k\) are units. Denote the new first row
by \((g,f)\). Now \((g,D)=1\), \(g\) is odd, and \(g\)
divides \(f^2+D^2\). Every prime of \(g\) splits in the
Gaussian integers and divides only one of \(f\pm iD\) at
each prime above it. Hence \(\gamma=\gcd(g,f+iD)\) over
the Gaussian integers has norm \(g\). The complex rows
\(\bar\gamma,(f+iD)/\gamma\) have the required Gram and
determinant. Undo the shear. The allocation is unique up to
common rotation by a Gaussian unit. Normalize \(P\) by this
unit, using the prescribed signs of \(x,y\).

This is an exact inverse once the integral Gram is known.
Finding that Gram still requires the original norm equation
in a specified conic residue. Reduction selects one of the
basis descriptions. Choosing index \(Dm\) instead of \(D\)
even gives one unimodular class per slope, with the full norm
problem inside it.

### Checks and cost

At every odd modulus through 105, 3,501 Hermite forms left
2,633 admissible classes, with 50 nonprimitive and 818
isotropic rejections. These matched the direct conic sets
and determinant lifts, including 86 generators having no
globally unit component. On 1,389 eligible slots the 15,776
raw class visits left 12,650 locally viable, only 961 occupied,
and 67 with multiple solutions. All 1,030 inverse recoveries
agreed with direct Gaussian enumeration. They included 58
imprimitive pairs, 81 shared norms, 76 cases sharing a slope
and area factor and 443 negative slopes. Recovery used 349
shears, 3,168 Gaussian remainders, 1,399 reductions and
1,061 swaps. There were 404 rejected noncoprime slots.
The inverse replay starts from known norm pairs.

A character shortcut also failed. With \(Z=56,s=-7\), the
two representations at \(A=703\) give opposite values of
\((q_2(v)/7)\). The primes at \(A=1471,4607\) give opposite
values as well, despite identical \(A\bmod 64\cdot49\).
For a unit diagonal \(j\) of \(J_0\) the character is
\((Aj/7)\), used for the independent check.

The 233.276-day selection window allows 120.73 ns per
surviving class. One transfer of a 166,096,422-bit operand
per class would cost 171.96 TB/s, over 537 times the nominal
320 GB/s reference. This rejects fresh full-width work at
every class. Batched methods and other indices remain open.
The [reverse calculation](quadratic_reverse.md) tests which
classes can actually be eliminated from partial inputs.
