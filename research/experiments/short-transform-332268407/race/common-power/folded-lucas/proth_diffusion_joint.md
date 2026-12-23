# A joint coefficient calculation for every overlap

The new transfer includes every choice of marks and edges in the
[leading two families](proth_diffusion_overlap.md). Its first 1,024
answers match literal multiplication. At the actual exponent a
single intermediate step retains more than \(2^{66,438,440}\)
distinct subsets, even after summing the available paths modulo
two and keeping only the requested low digits.

A determinant combines these subsets symbolically. The identity
also handles repeated choices. The cost of extracting one distant
coefficient from the determinant is still open.
[Calculation and controls](proth_diffusion_joint.py)

## What the complete leading product tells us

Over \(\mathbf F_2\) take
\[
 G(x)=x^3\prod_{i\ge1}(1+x^{1+2^i})
             \prod_{4\le i<j}(1+x^{8+2^i+2^j}).
\]
Use \(P=m-6\), \(t(q)=q+q^9+q^{25}+\cdots\) and read
\[
 [q^h]\sum_{u=1}^h t(q)^u\,[x^{u2^P}]G(x).
\]
At \(h=29\) the only contributing indices are \(u=5,21,29\).

| \(m\) | Candidate | Three leading bits | XOR | Actual |
|---:|---:|:---:|---:|:---|
| 11 | 59,393 | 1, 1, 0 | 0 | prime |
| 13 | 237,569 | 0, 1, 0 | 1 | \(353\cdot673\) |

For the prime, \(3^{29696}=-1\bmod59393\) proves primality by
Proth's theorem, and \(127^2+208^2=59393\). Restoring all 25
[Artin–Hasse factors](proth_diffusion_ghost.md) active through
degree 7,424 and their higher terms gives \(0,0,1\), as required.
Thus the first example needs contributions beyond these leading
choices even after every overlap is restored.

For odd \(11\le m\le21\) and \(h=5\bmod6,\ 0<h<128\),
the full leading product misses 15 of 29 primes and selects
52 composites among 126 inputs. The replay uses direct
multiplication across the interval, with the separate joint
transfer for both examples in the table. The base-three Proth
criterion and FLINT agree on every label. These cases test
exactness on small inputs. They give no projected prime odds.

## A single transfer carrying the remaining edge count

Write \(w(j)\) for popcount. Define
\[
 E(Y,t)=\prod_{i\ge0}(1+tY^{2^i})=\sum_{j\ge0}t^j e_j(Y),
 \qquad e_j(Y)=\sum_{w(n)=j} Y^n,
\]
\[
 P_r(Y)=[t^r]\prod_{0\le i<j}(1+tY^{2^i+2^j}).
\]
After separating positions 1 through 3 the full product becomes
\[
 \left(\sum_{a\in A}x^a\right)E(x^{16},x)
                  \sum_{r\ge0}x^{8r}P_r(x^{16}),
 \quad A=\{3,6,8,11,12,15,17,20\}.
\]
For requested exponent \(N\), each \(a,j,r\) with
\(a+j+8r=N\bmod16\) starts a term
\(Y^v e_j(Y)P_r(Y)\) at target \(\lfloor N/16\rfloor\),
where \(v=\lfloor(a+j+8r)/16\rfloor\). Omit \(e_0=1\).
The state is a carry \(v\), a subset \(J\) of distinct positive
indices representing \(\prod_{j\in J} e_j\), and a bitset of all
remaining edge counts \(r\) with odd multiplicity. Equal states
combine by XOR, including paths with different initial costs.

Eliminating one vertex of degree \(d\) uses
\[
 P_r(Y)=\sum_{d=0}^r Y^d e_d(Y^2) P_{r-d}(Y^2).
\]
Each choice shifts the bitset down by \(d\). With \(f_j=e_j(Y^2)\),
use
\[
 e_j(Y)=f_j+Y f_{j-1},\qquad f_j^2=f_j+Y^2 f_{j-1}^2.
\]
Reduce repeated indices in descending order, then retain the target
parity of the accumulated power of \(Y\) and halve both indices
with rounding down. These are the [pair transfer](proth_diffusion_cyclic.md)
rules with the cost and all mark choices absorbed at initialization.
At a target of bit length \(b\), use at most \(\binom b2\) edges,
and discard a term if \(v+\sum_{j\in J}(2^j-1)\) exceeds the
target. The summand \(2^j-1\) is the exact first exponent of \(e_j\).

Results at \(N=2^b\) follow. The subset, packed and unpacked columns
sum the surviving counts across steps, measured before the next
vertex elimination. Packed keys are \((v,J)\) and unpacked keys
also include \(r\). The envelope counts all subsets of size at most
\(i+1\) among the remaining bit positions after \(i\) eliminations.

| \(b\) | Subsets | Envelope | Packed | Unpacked | Peak work keys | CPU seconds |
|---:|---:|---:|---:|---:|---:|---:|
| 8 | 13 | 29 | 39 | 57 | 40 | 0.00012 |
| 10 | 36 | 84 | 213 | 584 | 309 | 0.00165 |
| 12 | 93 | 228 | 807 | 4,255 | 1,435 | 0.01050 |
| 14 | 239 | 607 | 2,876 | 25,982 | 6,459 | 0.07498 |
| 15 | 383 | 982 | 5,208 | 58,976 | 12,345 | 0.18083 |

The envelope has Fibonacci growth by summing diagonals of Pascal's
triangle. The packed representation saves space for the edge counts.
The next bound proves exponential growth inside this particular
transfer for the fixed requested residue without varying any inputs.

## An explicit set of surviving terms at the prize exponent

Cut after \(k\) pair vertices. Put
\[
 U=16\cdot2^k,\quad Y=x^U,\qquad
 c_* = 1,\quad c_i=8+16\cdot2^i\quad(0\le i<k).
\]
The product splits into the low marks and internal edges, the
high internal edges, and a crossing factor
\[
                 \prod_{\ell=*,0,\ldots,k-1} E(Y,x^{c_\ell}).
\]
The star accounts for high marks. The low product has unique
lowest term \(x^3\). Consider remaining high edge count zero.

A subset \(J=\{j_*,j_0,\ldots,j_{k-1}\}\) with \(k+1\)
distinct positive indices is of maximum possible cardinality.
At this size each initial or newly introduced factor survives.
Every collision that uses \(f_i^2=f_i+Y^2 f_{i-1}^2\) either
loses a factor or passes a pair down until an eventual loss.
Thus such a path can only decrement separate indices. Decrements
carry positive costs. For fixed final labels, the least possible
cost is attained uniquely by choosing no decrements, initial offset
three, and placing the labels in decreasing order against the
strictly increasing \(c_\ell\). Any inverted pair increases the
cost by the product of the two positive differences. Hence if
\[
      3+j_*+\sum_{i=0}^{k-1}(8+16\cdot2^i)j_i=8U,              \tag{1}
\]
that minimum path produces a surviving state with carry 8,
subset \(J\) and bit \(r=0\). This is a statement about the
explicit array of states before the remaining sections.

### Constructing many different solutions to (1)

For the chosen \(k\), let \(a\) be the bit length of \(k^2+1\),
\(W=\lfloor(k-a)/2\rfloor,\ T=2k(k+1)+W\). Define
\[
 B=\left\lceil\frac{4k+7+8T-64(k+2)}{16}\right\rceil,\qquad
 j_*=64(k+2)+16B-8(T-w(B)).
\]
Here \(w(B)\) is the popcount of \(B\). Choose any \(W\)
positions from \(a,\ldots,k-1\) and let \(t_i\) indicate
membership, with \(t_k=0\). For \(B_i\) the bits of \(B\), take
\[
                  j_i=4(k-i)-B_i+2t_{i+1}-t_i .
\]
The replay checks \(0\le B<2^a\) and \(j_*\ge4k+4\). Since
\(B_i+t_i\le1\), the \(j_i\) are strictly decreasing and
positive. The \(t_i\) are recovered backwards from \(t_k\).
We have
\[
 \sum j_i=T-w(B),\qquad
 \sum 2^i j_i=8\cdot2^k-4(k+2)-B .
\]
The second equality telescopes. Substitution proves (1).

For the actual \(P=332192801\), choose
\[
 k=66,438,518,\quad a=52,\quad W=33,219,233,\quad
 B=4,414,076,507,940,009,\quad j_*=265,754,277 .
\]
Then \(P-k-4=j_*+2\). The first exponent of each state is
\(8+\sum_{j\in J}(2^j-1)<8+2^{j_*+1}<2^{P-k-4}\).
At an earlier cut \(q\le k\) the remaining edge count is
\(\sum_{i\ge q}j_i\le T\), below the available edge bound.
The carry is
\(8\cdot2^{k-q}-\sum_{i\ge q}2^{i-q}j_i\), a nonnegative
integer by the positive terms in (1). Adding the orders of the
factors already present still stays below \(2^{P-4-q}\).
For each degree choice, the order check before taking the section
also passes because no label decreases and the chosen term's
order is twice the order at the next cut. Thus all the pruning
and low-digit checks pass for every \(u\ge1\) at \(N=u2^P\).

At least \(\binom{k-a}{W}\) different states survive. The
largest binomial in a row is at least the sum of the row divided
by its length, so this count exceeds \(2^{66,438,440}\).
The replay explicitly generates the families of sizes 6, 35, 462
and 3,432 at \(k=12,16,20,24\). The prize-size calculation uses
only the scalar bounds. Paths can cancel after this cut. A compact
formula can represent many states at once.

## One determinant for all multiplicity classes

At the cut let each row \(\ell\) choose \(j\ge0\) with weight
\(e_j(Y)x^{c_\ell j}\). Zero means an unused row. For every
positive label of multiplicity \(m_j\), assign it
\(\lfloor m_j/2\rfloor\) pairs and \(m_j\bmod2\) singletons.
Let \(R(a,b)\) be the weighted sum of assignments with an extra
factor \(a\) per singleton and \(b\) per pair. Define
\[
 V_{\ell j}=e_j(Y)x^{c_\ell j}\quad(j>0),\quad
 C=VV^{\mathsf T},\qquad C^\circ=C+\operatorname{diag}(C).
\]
Then
\[
 \boxed{R(a,b)^2=\det(I+a^2C+b C^\circ),\qquad
 C_{\ell h}=E(Y^2,x^{c_\ell+c_h})+1.}                            \tag{2}
\]
Infinite row sums are locally finite at every finite precision.
The highest power \(a^{2(k+1)}\) in (2) gives the square of the
entire distinct-positive-label part. At \(a=b=1\) the matrix is
diagonal and the answer is the square of the full crossing factor.

**Proof.** For a symmetric matrix in characteristic two, determinant
terms with a cycle of length at least three cancel with the reversed
cycle. Fixed points and transpositions remain. Thus the determinant
of a sum of symmetric matrices expands over partitions of the rows
as products of the respective principal minors, by coloring each
fixed point or transposition. Apply this to the three summands.

The identity part leaves rows unused. By Cauchy–Binet a principal
minor of \(C\) is the square of the sum of all assignments of
distinct positive labels on those rows. For a principal minor of
\(C^\circ\), only perfect matchings remain and each pair contributes
the square of the sum of choices of one common positive label.
For a fixed assignment, each label with multiplicity \(m\) must
therefore be paired except for at most one singleton. The number
of these choices is odd. For even \(m\) it is the product of the
odd integers below \(m\), and for odd \(m\) there are \(m\)
choices of the singleton followed by the even case. This proves
the coefficient and both weights in (2).

The determinant formula bypasses the explicit subset expansion
at a symbolic cut. It still needs an isolated coefficient after
multiplication by the low and high internal factors. Even its
entries contain series with degrees beyond the usable precision
of a dense calculation. The small check expands the determinant
by subsets of columns and independently enumerates all row
assignments. At \(k=1,2,3,4\) the results agree on 4, 6, 9 and
12 nonzero classes through respective unsquared precisions
4,096, 8,192, 16,384 and 32,768. The distinct-positive parts
have 995, 1,903, 3,306 and 3,431 nonzero terms respectively.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_joint.py
~~~

The run used 1.2897 CPU seconds inside Python, 1.47 seconds elapsed
and 45,301,760 bytes peak RSS on one low-priority M4 thread.
GPU and Colab use was zero.
