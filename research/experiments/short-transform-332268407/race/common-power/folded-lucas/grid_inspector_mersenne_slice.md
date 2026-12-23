# What all three coordinates of the Mersenne walk can distinguish

For \(m=2^s,\ s\ge1\), keep the joint residues of **all three**
normalized coordinates of the [sphere walk](grid_inspector_mersenne_sphere.md).
This permits arbitrary functions of the residues, including any
number of linear projections used together.

* At height \(k=m+s+1\), every one of the \(m^2\) admissible cells
  has odd count. At every higher level all counts are even.
* Just below that height, the entire parity table reduces exactly
  to a smaller one. At \(k=m+s+1-d\) any power of two
  \(m'\ge3d+3\) below m suffices.
* At \(p=332192831\), every cell with **12,430 bits per coordinate**
  contains at least \(2^{11529367}\) triples. There are fewer than
  \(2^{11454925}\) exact hits across the whole sphere. A pointwise
  mask at this precision cannot isolate any nonempty target slice.

The last result concerns selecting the points themselves. A different
aggregate with the right parity might still exist. The first result
rules out obtaining an odd answer from any masked count at sufficiently
low precision. [Replay](grid_inspector_mersenne_slice.py)

## Reducing a joint cell to a scalar

Put \(p=2k+1\) and write \(x=2+8a,\ y=1+4b,\ z=1+4c\).
The integer triples on \(x^2+y^2+3z^2=4^k\) start at
\((2,-3,1)\) for \(k=2\). Both signs of the step
\[
      (x,y,z)\mapsto (2y,3z+\epsilon x,\epsilon x-z)
\]
are used, without duplication. The desired coordinate is
\(\xi=x-y\) or \(-x-y\), and the target is \(\xi=1\).

Let \(f(t)=t+2t^2\). For each a,b modulo m the norm fixes c uniquely
by \(4f(a)+f(b)+3f(c)=2^{2k-3}-1\), since f preserves the two-adic
valuation of differences. The next two coordinates are
\[
          a'=b,\qquad b'=3c+2\epsilon a+(1+\epsilon)/2 .
\]
For two triples at the same height taking the same step, their
differences in a,b transform by a matrix
\[
                   \begin{pmatrix}0&1\\2u&v\end{pmatrix}
\]
with u,v odd two-adic units. Indeed the norm difference expresses
\(3\,\delta c\) as minus four times an odd unit times \(\delta a\)
minus an odd unit times \(\delta b\). The units may vary by pair.

From an output cell modulo m, \(a'\) gives b and the parity of
\(b'\) fixes the sign, because \(c=1+b\bmod2\) at every starting
height at least two. The difference matrix then fixes a modulo
\(m/2\). This is a bijection from
\((a\bmod m/2,b\bmod m,\epsilon)\) to the output cells, by
injectivity and size. Repeating at successively halved moduli
determines the last s signs of any given cell.

For a fixed string of s signs the product of the difference
matrices has determinant divisible by m and odd bottom right entry.
Its two rows are therefore proportional modulo m. The multiplier
is odd since the top right entry is also odd. Thus b at the end
alone determines the other residue for this string. For any fixed
starting a, varying the starting b gives every final b once,
by the odd bottom right entry. Each target cell is consequently
specified by the string and one scalar residue. This is a statement
about possible residue classes. Actual integer paths are counted below.

## The sharp parity boundary

For the prescribed string, the terminal b is an affine function
of the three coordinates s steps earlier. Its linear part reduces
to \((0,0,1)\bmod2\), immediately from the update. Sum w raised
to that affine function over the earlier triples. If there have
been n steps before the string, this Laurent polynomial has
expansion
\[
                        t^n(1+O(t)),\qquad w=1+t .
\]
Indeed the [linear update](grid_inspector_mersenne_sphere.md#the-linear-update)
on the three generating variables has lowest homogeneous term
\((B_0+C_0)(A_0+B_0+C_0)^{n-1}\) for \(n\ge1\), with subscripts
denoting deviations from one. The two substitutions agree through
degree three and the sum of their prefactors starts at \(B_0+C_0\).
Inserting the slope above gives leading coefficient one. At \(n=0\)
the starting monomial already gives one.

Reduction modulo \(w^m-1=t^m\) is exactly the residue histogram.
Here \(n=k-s-2\). At \(n=m-1\) its value is
\(1+w+\cdots+w^{m-1}\), and for \(n\ge m\) it vanishes.

For the reduction below the boundary let \(m'=2^{s'}\ge3d+3\),
\(n=m-1-d,\ n'=m'-1-d\). The
[binomial degree argument](grid_inspector_mersenne_sphere.md#reducing-a-block-to-a-small-height)
gives the same first \(d+1\) coefficients after removing the leading
powers of t in both scalar expansions. Indeed \(n,n'\ge2d+2\) and
\(m'\mid n-n'\). After the fixed substitution, \(J/t\) has constant
one, so raising it to the power n also preserves these coefficients
when n changes by a multiple of \(m'\). Thus the larger histogram
is the smaller one repeated, since
\[
       (1+w)^{m-m'}=1+w^{m'}+\cdots+w^{m-m'}.
\]
To find the smaller cell, undo the final \(s-s'\) signs, halving
the modulus at each step. After the first \(s'\) signs, differences
of a and b are proportional modulo \(m'\) with an odd multiplier.
Every further same-sign step preserves the valuation of the b
difference up to that precision, by the displayed matrix. The b
test modulo \(m'\) therefore selects that ancestor. The norm's
power of two vanishes modulo \(m'\) at both starting heights here,
so the same cell relations apply at \(k'=m'+s'+1-d\).

## Steering all cells with a quadratic number of signs

An integer bound at much greater precision follows from a different
construction. For any normalized starting triple and \(s\ge2\),
a block of
\[
                           L(s)=s^2+5s-4
\]
signs can reach every joint cell modulo \(2^s\) at the ending height.
Fix the last s signs. It suffices to control the s bits of the
terminal b. The following construction lets each additional choice
change a designated bit while preserving all lower bits.

Use A for the positive step matrix on raw \((x,y,z)\), B for the
negative one and E for projection to the x coordinate. Thus
\(B=A(I-2E)\). The characteristic polynomial of A is
\((X-2)(X^2+3X+4)\). The quadratic has one odd two-adic root
\(\lambda=1\bmod4\) by lifting, and another \(\mu=4/\lambda\).
Write P, U, V for the three spectral projections at
\(\lambda,2,\mu\), respectively. They have integral two-adic entries.
Indeed
\[
       U=(A^2+3A+4I)/14=(3,3,1)^\top(1,1,1)/7 ,
\]
P has only unit differences in its denominator, and \(V=I-P-U\).
Hence \(A^l=\lambda^lP+2^lU+\mu^l V\).
Right and left eigenvectors at \(\lambda\) are
\[
       R=(\lambda+1,\lambda(\lambda+1)/2,1)^\top,\qquad
       W=(1,2/\lambda,\lambda-2/\lambda).
\]
Both \(WR\) and W applied to any normalized starting triple are
odd. Thus \(P=RW/(WR)\) and \(P_{11}\) has valuation one.

For the lowest two bits, choose zero, one, two or three negative
signs in the first three positions, filling the rest with positives.
Follow these by five positives. Each negative at position \(i+1\)
subtracts \(2\lambda^{-i}x_i=4\bmod16\) from the running scalar
\(\lambda^{-i}W(x_i,y_i,z_i)^\top\) at the next step. Five positives
project the resulting vector to the unit line modulo 16. For two
different choices the raw difference therefore has valuation two
or three in y and z and higher valuation in x. Such a difference
retains exactly these properties after any common string of signs,
by the raw update. This gives four distinct terminal b residues
modulo four.

For \(j=0,\ldots,s-3\), choose either of the following strings
written in chronological order, then append \(j+6\) positives.
\[
                     A\,B\,A^j B,\qquad B\,A^{j+1}B .
\]
There are at least \(j+5\) fixed positives immediately before the
choice and at least as many after. Modulo \(2^{j+5}\) these two
buffers can be replaced by P times odd scalars. Between projections
the difference, now in matrix multiplication order, is
\[
 P(B A^j B A-B A^{j+1}B)P
       =2^j(\lambda-2)P B U B P
          +\mu^j(\lambda-\mu)P B V B P .
\]
For \(S=U,V\) with eigenvalue \(\rho=2,\mu\), respectively,
\(P B S B P=4\lambda\rho S_{11}P_{11}P\).
The U term in the difference has exact scalar valuation \(j+4\)
because \(U_{11}=3/7\). The V term has valuation at least
\(2j+5\). Thus the raw difference has valuation exactly \(j+4\)
in y,z and higher in x. All subsequent common signs preserve this.
This toggles bit \(j+2\) of the normalized b. Choosing the bits
in increasing order reaches all \(2^s\) residues for each suffix.
The length including the suffix is
\(8+\sum_{j=0}^{s-3}(2j+9)+s=L(s)\).

## Consequences and checks

Every initial string of \(k-2-L(s)\ge0\) signs can be extended
to reach any chosen cell. At \(p=332192831\), \(k=166096415\),
there are 11,529,367 such free signs for \(s=12430\), and 8,767
for \(s=12885\).

Each exact hit yields a distinct positive solution to
\(v^2+6z^2=M=2^p-1\). In the ring of integers of
\(\mathbf Q(\sqrt{-6})\) this gives two distinct conjugate ideals
of norm M, since the units are just the signs. There are at most
\(\tau(M)\) such ideals by prime ideal decomposition. Every prime
divisor of M is \(1\bmod 2p\) and exceeds \(2^{29}\). Thus
\(\tau(M)\le2^{\lfloor p/29\rfloor}=2^{11454925}\).
Even all hits together cannot fill one cell at 12,430 bits.
For a prime M there is exactly one hit, so the obstruction extends
through 12,885 bits. The bound holds for every larger prime
exponent as well at these fixed precisions.
It allows arbitrary joint tests of the signed normalized residues
and of which of the two expressions for \(\xi\) is used.

The replay verifies the parity threshold through \(m=256\),
3,143,232 smaller-table comparisons and 21,824 constructive paths
covering every cell with four initial prefixes for \(s=2\) through 6.
It also constructs two distinct paths at \(p=332192831\) in
\(a=b=0\bmod2^{64}\). They begin with opposite signs, continue
with positives to the final \(L(64)\) positions, and use the block
above. Their choices in low-bit-first order are encoded by the
integers 0x5acde44aeba456fc and 0x62b6a771f33a85c7.
Both give \(\xi=x-y=1\bmod2^{66}\), but the next 16 bits of
\((\xi-1)/2^{66}\) are respectively 0xb6a4 and 0xed2d.
The other expression for \(\xi\) fails modulo eight on both paths.
The replay took 0.49 CPU seconds on one low-priority thread.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_inspector_mersenne_slice.py
~~~
