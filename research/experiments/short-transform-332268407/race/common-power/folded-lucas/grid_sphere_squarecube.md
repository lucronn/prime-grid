# Locating up to four marks with a fixed 92-bit sum

A random Boolean cube gives **5,193,727 positions** of over 100 million
digits. Under Dirichlet GRH, given one exact 92-bit result, it selects a
prime with probability **greater than 50.02340%**. A deterministic proof
checks the proposed position. The [ten-line search](grid_sphere_square.md)
used up to 23 adaptive bits over 6,636,112 positions. This version saves
1,442,385 positions and makes the question independent of all answers.
It asks for four times as many bits.

The calculation on 5,193,727 consecutive small inputs took 7.257 ms
after the mark array and the label coefficients were available. At prize
size the addresses spread out, so this dense implementation is infeasible.
The actual 92 bits remain open. The [direct reference](grid_inspector.md)
is 165,480 T4 GPU-years for 50% before confirmation.

[Bounds, sum and decoder](grid_sphere_squarecube.py) ·
[Independent computations](grid_sphere_squarecubecheck.py)

## The draw

Use the [same wheel and common residue](grid_sphere_square.md#the-common-square-modulus),
including the distribution of B. In detail, set
\[
 s=69863460,\ Q=3^s,\ Y=2^{25},\
 W=\prod_{5\le p\le Y,\ p\ {\rm prime}}p,\ M=3^{39324390}W,\quad
 S=8M^2,\ A=M^2/Q,\ J=2^{110731611},\ X=2^{332192841}.
\]
Choose e uniformly in \([0,A)\) subject to
\(B=4Q-1+8Qe,\ (B,W)=1,\ B=2\bmod 7\). Independently choose
\(h_0,\ldots,h_{23}\) uniformly in \([0,J)\). For labels
\(1\le i\le T=5193727\), let \(b_r(i)\) be bit r, starting at zero. Set
\[
 j_i=J+h_0+\sum_{r=0}^{22} b_r(i)h_{r+1},\qquad N_i=B+Sj_i.
\]
Since \(J\le j_i<25J\), the same size bounds apply with room to spare.
Each position avoids the primes through Y and is 11 modulo 24,
2 modulo seven and minus one modulo Q. Labels retain their multiplicities
even when two addresses agree.

## The fixed sum

Let \(C(z)\) be the ordinary series of the ten-line search, with
\[
 C_j=[q^{(B-3)/8+M^2j}]E(q)^9,\qquad E(q)=\prod_{n>0}(1+q^n)
 \quad\text{over }\mathbb F_2.
\]
This bit is the parity of positive representations of \(B+Sj\) as
\(x^2+2y^2\). Work in the field \(F=\mathbb F_2[t]/(t^{23}+t^5+1)\)
from the [two-label decoder](proth_binary_syndrome.md#decode-and-verify).
Identify i with the nonzero element \(a_i=\sum b_r(i)t^r\).
Define \(\tau(i)=(a_i,a_i^3,a_i^5,a_i^7)\) and
\(H=J+\sum_{r=0}^{23}h_r\). The answer is the four-component coefficient
\[
      [z^H]C(z)\sum_{i=1}^T \tau(i) z^{H-j_i}
       =\sum_{i=1}^T C_{j_i}\tau(i).
\]
This uses one fixed mask. It still needs an evaluator for the indicated
coefficient. The representation packs successive components into 23-bit
fields, least significant first.

For a set of m marked labels, the answer gives the odd power sums
\(s_k=\sum a_i^k\) through seven. Squaring gives the even sums through
eight. When \(1\le m\le4\), the matrix
\((s_{u+v+1})_{0\le u,v<m}\) is a Vandermonde matrix times the diagonal
of the distinct nonzero labels times the transposed Vandermonde.
It is invertible, and all larger versions through size four are singular.
Starting with size four and decreasing, solve
\[
      \sum_{v=0}^{m-1} c_v s_{u+v+1}=s_{u+m+1},\qquad 0\le u<m.
\]
The monic polynomial \(x^m+\sum c_v x^v\) has the marked elements as
its roots. Require m distinct roots in range, and regenerate the entire
word. An empty set gives zero. More than four marks can give an
ambiguous answer. Take only the least returned label and run the
[deterministic norm-seven decision](grid_sphere_square.md#the-final-decision)
and independent confirmation. A spurious proposal cannot establish
primality.

## Why the probability holds

Use the [common-interval estimate](proth_diffusion_pascalsharedodds.md#a-common-interval-for-distinct-residue-classes)
under Dirichlet GRH. Write L for the number of eligible B values and put
\[
 p_-=\frac{30.86403435}{332192841\log 2},\qquad
 p_+=\frac{30.86403531}{332192813\log 2},\qquad
 \xi=2^{81}\sqrt{X/L}/J<2^{-224}.
\]
For any r distinct labels with \(r\le4\) and linearly independent
rows \((1,b_0(i),\ldots,b_{22}(i))\) over the rationals, their joint
probability of primality lies between \(p_-^r-2^{-200}\) and
\(p_+^r+2^{-200}\).

To prove this, pick an invertible r-column minor. Embed the last column
of its adjugate into the 24 coordinates and adjust its sign, obtaining
a vector v that freezes the first \(r-1\) addresses and increases the
last by the absolute determinant d. The determinant expansion gives
\(1\le d\le r!\le24\) and \(\|v\|_1\le r!\). Split the box of shifts
into chains of step v. A starting point has its predecessor outside
the box, hence there are at most \(24J^{23}\) chains by the boundary
slabs. This also works for a nonprimitive v.

On a chain of length m the last candidate takes m consecutive steps
of size Sd, starting at \(B+Sj_*\). All prime divisors of d divide S.
As B varies, these are L distinct reduced classes with common interval
\([Sj_*,S(j_*+md))\). The interval stays inside the proved bit bounds,
including the spare stride. The density multiplier is
\(Sd/\varphi(Sd)=S/\varphi(S)\). The mean absolute progression error
over B is at most \(2^{81}\sqrt{X/L}\) by Cauchy. Multiply the count by
the first \(r-1\) prime indicators, constant on the chain for each B.
Replacing the last indicator by the respective endpoint probability
costs at most \(24\xi\) after summing and normalizing. Iterating through
the independent rows costs at most \(96\xi<2^{-200}\).

Any three distinct cube vertices are affinely independent. A plane
containing four vertices has a projection onto two coordinates that is
injective on the plane, by choosing a nonsingular minor of its two
direction vectors. The projections occupy all four corners of the
square. Lifting their diagonal identity gives a parallelogram
\(a+b=c+d\) coordinate by coordinate over the integers. Its joint
prime probability is at most \(p_+^3+2^{-200}\) by retaining three
vertices.

To bound the number D of these exceptional quadruples, include the
extra label zero. Count ordered solutions column by column with four
tight upper bounds for \([0,T]\). At each bit exactly the column masks
0, 5, 6, 9, 10, 15 obey the pair equation. The replay finds
188,157,138,208,505,856 ordered solutions. Remove
\(2(T+1)^2-(T+1)\) trivial ordered pairs. Every remaining solution has
four distinct vertices, with eight orderings of the unique pair
partition. Thus \(D\le23,512,898,574,077,952\).

For K prime positions,
\[
 \mathbf1_{1\le K\le4}\ \ge\
 K-\binom K2+\binom K3-\binom K4 .
\]
For positive K the right side is \(1-\binom{K-1}4\). Taking expectations
gives the lower bound
\[
 T p_- -\binom T2 p_+^2 +\binom T3 p_-^3-\binom T4 p_+^4
      - D p_+^3 -2^{-108}.
\]
The first four terms give 0.5002906737351 and the dependence charge is
below 0.000056626174. The error uses fewer than \(2^{92}\) sets of
at most four distinct labels, charging each set's error once.

The [square-multiple bound](grid_sphere_square.md#a-conditional-selection-bound)
still applies. Fix all shifts other than \(h_0\). Before conditioning
on the wheel, \(e+Aj_i\) is uniform on an interval of AJ consecutive
integers, twice the earlier interval length. Every prime is marked.
An additional mark needs a prime times a nontrivial square with root
greater than Y. The total cost is bounded by
\[
 T\left(\frac{30.86403531}{(332192813-161)\log 2\cdot Y}
                      +62\cdot2^{-80}\right)+2^{-140}
 <2.075\cdot10^{-8}.
\]
The replay charges \(2^{-100}\) for all small progression errors combined.
The resulting lower bound is 0.5002340268145. It concerns fresh draws
with exact readout. It gives no probability of winning a race.

## A fast calculation on short spans

Each component of \(\tau\) is a Boolean polynomial of degree at most
three, since squaring is binary linear and the four powers have at most
three set bits. Subset inversion gives the coefficients for every
nonempty set of up to three bits. The replay verifies that all 2,047
coefficient vectors are nonzero on the full cube.

Include label zero with weight zero and partition \([0,T]\) at the set
bits of \(T+1\) into aligned blocks. In each block the high bits are
fixed. Use a packed vector R of marks indexed from the shifted origin.
For a free bit with stride h, the unrestricted contribution is
\(R\mathbin{\mathrm{XOR}}(R\mathbin{\mathrm{>>}}h)\). A monomial
requiring this bit contributes just \(R\mathbin{\mathrm{>>}}h\).
Follow the second branch at most three times. After each fold retain
only positions up to the sum of the remaining strides. At a leaf apply
the coefficients for the required bits and all eligible subsets of
the fixed one bits. This implements the weighted sum including address
collisions.

On consecutive small inputs \(8i+3\), I computed the entire binary array
in 51.429 ms using pentagonal exponents for \(E(q)E(q^8)\). The triangular
exponents for \(E(q)^3 E(q^2)^3\) reproduced it exactly. With
\(h_{r+1}=2^r\) and origin zero, 826,417 nonzero labels were marked.
The packed result was **420263211700145598031685785**. The label table
took 9.951 ms and the median over seven folds was 7.257 ms. Independent
NumPy polynomial products and binary long division took 165.978 ms
for one comparison. A supplied four-position array through the last
index also decoded exactly. These timings cover short addresses.

On 63 reduced wheel draws the direct pair counts and series agreed on
1,064 label occurrences, including 484 repeated values. FLINT and the
Lucas test agreed on 203 prime occurrences. There were 34 extra marks.
The counts of grids with 0, 1, 2, 3, 4 and at least 5 marks were
4, 10, 9, 15, 8 and 17. All 46 grids with at most four marks decoded
exactly. Across all draws there were 42 proposals and 37 confirmations.
The independent checks also covered 64 equal-sum counts, 320 field
decodings and 128 irregular stride arrays.

## Why the measured fold stops here

The span contains every single-bit offset. With probability at least
\(1-2^{-230}\) it exceeds or equals \(J/1024=2^{110731601}\), since the
23 corresponding shifts are independent. Building the dense bit vector
already costs at least that many bits on this event.

There is also a restriction on compressing the address mask alone.
Split the address \(j_i\) after \(b=55365805\) low bits. Form a matrix
over F with the low part indexing rows, the high part indexing columns,
and weight \(a_i\) at each occupied entry, summed at collisions. For any
two distinct labels, fix all shifts except one attached to a differing
bit. One address stays fixed, the other moves over J consecutive
integers. The probabilities of a low match and a high match are at most
\(2^{-b}\) and \(2^b/J\) respectively. The union bound over pairs is
less than \(2^{-55365760}\). Outside this event every occupied row and
column has a single nonzero, giving rank exactly **5,193,727**. A sum
of separate low-part times high-part functions for the first field
component of the mask needs at least this many terms. This argument
allows methods exploiting the specific Euler coefficients.

For a check with all labels and 128-bit random shifts, the two halves
had minimum circular gaps 156,452,397 and 96,407,868 before passing any
carry from the low half. The carry is bounded by 23, so both parts
stay distinct. The combined low-priority replay used 1.255 CPU seconds
with a peak of 165,265,408 bytes. GPU and Colab use was zero.
