# Direct projected tags on the 23-shift circle

## A reader that can omit work · 2026-12-19

Compare the same full 23-bit grid, ordinary marks and
same shifts as in the [compact wheel](prime_cube_compact.md).
Count input positions, binary coefficient planes and
bits retained between mask factors separately. A saving
requires removing work before the terminal coefficient.
These are circuit counts. No physical read is timed.

Write \(N=2^{23}\), \(D=2^{46}\), \(E=\mathbb F_D\)
and let \(z\) be the [verified generator](quadratic_line_radius_strip_singular_cancel_projection.md)
of order \(N+1\) with minimum polynomial
\[
 f(t)=t^{46}+t^{43}+t^{23}+t^3+1 .
\]
In the [cyclic product](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcycle.md)
use \(P=\prod_j r_j\), \(a_j=u_j/8\),
\(a(e)=\sum e_j a_j\), \(i(e)=\sum 2^j e_j\) and
\[
 B=F(v^P)^4F(v^{3P}),\qquad
 M=\prod_{j=0}^{22}(1+z^{2^j}v^{a_j}),\qquad v^X=1.
\]
For any binary surjection \(L:E\to\mathbb F_2^{46-d}\)
with kernel \(K\), \(1\le d\le4\), produce the sparse mask
\[
 M_L=\sum_e L(z^{i(e)})v^{a(e)}.
\]
Both unary factors of \(B\) have **binary** coefficients, so
\[
 L([v^J]BM)=[v^J]B M_L .
\]
Thus a reader operating one binary plane at a time
can drop \(d\) complete passes through **both** unary
operations. This also works for a fixed binary incidence
matrix implementing the primitive condition. It requires
access to the projected mask, for example by streaming
the \(N\) distinct offset records directly. It gives no
reason to expand the mask if the control can already use
its 23 factors without expansion.

For an explicit count let \(q=2^{k-1}\) be the length
of the triangular sum. In a literal dense reader first
apply \(F(v^{3P})\) at all \(X\) positions, then take
the specified coefficient after \(F(v^P)^4\). This takes
\((X+1)(q-1)\) binary XORs per plane. Projection removes
exactly \(d(X+1)(q-1)\) XORs there. Both versions remain
infeasible at \(k=166096404,\ X=2^{2k}\). If the mask
payload alone is bit-packed, it falls from 46 MiB to
\(46-d\) MiB, excluding addresses. A 64-bit packed
reader can still pay one word per tag and one instruction
per whole-word XOR in both cases. Even if all costs scale
with planes the ratio is only \(46/(46-d)\), at most
\(1.09524\) for these four choices. The [proof and replay](prime_cube_compact.md),
extra attempts, decoding and setup are additional.

### Producing the mask without a dense transform per tag

For a uniformly drawn \(d\)-plane, row-reduce a basis of
\(K\) on \(d\) pivot coordinates. For each pivot pattern
tabulate the nonpivot coordinates of its unique lift in
\(K\). XOR the table entry into the nonpivot coordinates
of the tag. This is a quotient map with at most 16 short
table entries and one packed correction per tag. Generate
the next tag by multiplication by \(z\). Shift the 46-bit
register, wire its former high bit to position zero and
XOR it into positions 3, 23 and 43. With free wiring this
is \(3(N-1)\) binary XORs for the stream, shared by the
full and projected readers. Offset generation is common.

An alternative randomization simplifies the update. Let
\(U_b=\langle1,z,\ldots,z^{b-1}\rangle\), \(U_0=0\).
Choose \(c\) uniformly from \(E^\times\), independently
of all labels. Start the register at \(c\) and emit just
the coordinates \(d,\ldots,45\) at each step. The induced
kernel is \(K=c^{-1}U_d\). For every fixed distinct
pair of words \(s,t\),
\[
 \Pr[L(s)=L(t)]=\Pr[c(s+t)\in U_d]=(2^d-1)/(D-1).
\]
Any collision debit linear in the separate competitor
probabilities survives this substitution. Bounds using
joint inclusions of differences need a new check. To
decode, append each low \(d\)-bit pattern to the answer
and scale the at most \(2^d\) resulting words by
\(c^{-1}\). Budget the nonzero seed draw, one inversion
and these field operations. The full-word control can
use the same scaled basis.

## Which inputs can actually be skipped?

If the reader requests individual, otherwise arbitrary
binary marks \(b_e=[v^{J-a(e)}]B\), changing one mark
changes the answer exactly when \(z^{i(e)}\notin K\).
Thus the only skippable positions in this oracle model
are zero tags. For either randomization their expected
number is \(N(2^d-1)/(D-1)<1.79\cdot10^{-6}\).
For any fixed kernel containing \(h\) active tags the
distinct pair sums are nonzero elements of \(K\). The
[norm-one identity](quadratic_line_radius_code.md)
therefore gives \(\binom h2\le 2^d-1\), bounding \(h\)
by 1, 3, 4, 6 respectively. This argument leaves open
joint arithmetic methods for correlated marks.

As a boundary check, \(c=1\) omits precisely \(d\)
initial tags. A polynomial in \(z\) of degree below
\(d\) with two or more terms has extreme exponents
\(l<h\). Its product with its conjugate has a unique
term at exponent \(h-l\). Subtract one and multiply by
\(z^{h-l}\) to get a nonzero polynomial of degree
\(2(h-l)<46\), which cannot vanish. Thus only monomials
in \(U_d\) have norm one. Fixing this seed loses the
random collision guarantee.

## Exact width while the mask is still factored

A nontrivial proper quotient cannot carry even one
unrestricted monomial update \(x\mapsto z^{2^j}x\)
using the same map \(L\) on input and output. That
would make \(K\) invariant under the multiplier. Its
minimum polynomial has degree 46 by Frobenius, so every
nonzero vector generates the entire field under its powers.

Allow instead a new state representation at each cut.
Let \(U\) be the binary span of processed tag products,
\(V\) that of all remaining products, including one.
Each processed coefficient \(x\in U\) must answer all
future branches \(L(xv)\). The exact binary linear width
for this table of answers is
\[
    \dim U-\dim\{x\in U:xV\subseteq K\}.
\]
The kernel follows by testing the spanning products.
Passing its quotient suffices because every subsequent
branch descends to the next quotient. This bound concerns
the tag tensor with separately addressable branches.
It need not bound circuits exploiting the physical
unary coefficients or cancellations between addresses.

For a consecutive low/high split with at least six bits
on each side the scalar flattening already has rank 46.
Indeed the first 46 consecutive powers on the low side
and their Frobenius images on the high side are bases.
For any nonzero output functional \(\lambda\), the
pairing \(\lambda(xy)\) is nondegenerate since \(xE=E\)
when \(x\ne0\). This also gives the degree-46 scalar
Hankel bound for a geometric stream.

For the vector output there is no loss of width when
\(\dim V>d\), since multiplication by any nonzero \(x\)
preserves dimension. Even three remaining bits in
arbitrary order suffice. Two bits with multipliers
\(a,b\) give four independent products \(1,a,b,ab\).
No four sum to zero by pair uniqueness. In any triple
two vertices differ in only one bit, so their quotient
has order \(N+1\), excluding a cubic triple. A third
multiplier strictly enlarges the four-dimensional span
by the invariance argument.

For a **uniform** \(d\)-plane even the last single bit
almost never admits prior compression. For a fixed
nonzero \(x\) and \(r=\dim V\), a random kernel contains
\(xV\) with probability
\(\prod_{i=0}^{r-1}(2^d-2^i)/(D-2^i)\) for \(r\le d\),
and zero otherwise, by counting ordered bases.
Sum over at most \(D-1\) choices of \(x\). For a fixed
last bit this gives at most \(210/(D-2)<3\cdot10^{-12}\)
at \(d\le4\). For two bits it gives at most
\(20160/((D-2)(D-4)(D-8))<6\cdot10^{-38}\).

### A structured kernel attains the final cuts

Defer the lowest \(t\) bits and set \(m=2^t\).
Now \(V\) spans \(1,z,\ldots,z^{m-1}\). For nonzero
\(W=\bigcap_{j=0}^{m-1}z^{-j}K\), the nested sums
\(W+zW+\cdots+z^jW\subseteq K\) grow by at least one
dimension per step. Equality of two consecutive sums
would give a nonzero proper invariant space. Thus
\[
 \dim W\le b_t=\max(0,d-2^t+1).
\]
The scaled kernel \(c^{-1}U_d\) attains equality since
\(c^{-1}U_{b_t}\subseteq W\). The processed high bits
span \(E\) at these final cuts. For \(d=1,2,3,4\) the
saved bits with one factor left are \(0,1,2,3\).
With two left the savings are \(0,0,0,1\). Earlier
cuts lose none.

Concretely store a coefficient \(cx\) with its lowest
\(b_t\) coordinates deleted. To apply factor \(t-1\)
restore missing bits as zeros in both incoming words,
form the unshifted word plus \(z^{2^{t-1}}\) times its
shifted neighbor and delete the lowest \(b_{t-1}\)
coordinates. Each omitted input contributes only in
the discarded range since \(b_t+2^{t-1}=b_{t-1}\)
when \(b_t>0\). Unneeded final XORs can be omitted.
The scaling starts in the initial mask coefficient and
commutes with all shifts. This saves intermediate planes
in a linear array implementation, with no decrease in
offset count or cyclic length. A useful next test is a
binary reader whose per-plane cost dominates the common
address and unary work at the required height.
