# Sharing the unweighted arm queries

## A single ordered pass · 2026-12-19

Use the [prefix arms](prime_project_arms.md) \(0^{j-1}1\)
on the [rounded cube](prime_cube_compact.md). At any
odd vertex exactly one child is odd. Querying child one
makes the answer the next address bit. Before the first
odd arm, a zero likewise selects the next zero in the
prefix. Thus the sequence of replies itself specifies
the address on success.

If a reader emits completed mark bits in binary leaf
order within each arm, one scan gives this same answer
using just a counter, parity \(p\) and one optional
winning index \(w\). Start afresh on each arm with
\(p=0\) and no winner. On reading bit \(b_i\) at local
index \(i\) starting at zero, set
\[
 p\gets p+b_i\pmod2,\qquad
 s=i+1-2^{\nu_2(i+1)} .
\]

* Keep a winner \(w<s\) unchanged.
* Otherwise clear the winner if \(p=0\). If \(p=1\)
  keep the winner, using \(i\) if none was present.

Indeed, write the completed prefix as maximal aligned
dyadic blocks in decreasing size. Store the bisection
winner of the **first odd block**, if any. The new leaf
merges precisely the blocks from \(s\) onward. An earlier
winner is untouched. Otherwise the merged block has
parity \(p\), since the preceding blocks are even. If
odd, descending it selects the first odd old block or
the new leaf. The old blocks in the merge are successive
left children on its rightmost path. This proves the
invariant. At arm completion return the winner on an
odd root, otherwise advance. The same construction
works with a zero-padded final interval.

There is a sparse version for completed nonzero leaves
emitted in order. After \(k_0\) processed leaves, skip a
run of zeros up to prefix length \(r\). Only \(p=0\)
with a stored winner can require an update. Clear it
exactly when
\[
 r\ \ge\ 2^b(\lfloor k_0/2^b\rfloor+1),\qquad
 b=1+\lfloor\log_2(w\mathbin{\rm xor}k_0)\rfloor .
\]
This is the end of the smallest dyadic block containing
both \(w\) and the next position \(k_0\), hence the first
possible merge covering the winner. Use the rule only
for a nonempty gap. Equal-index contributions must be
combined before declaring that leaf complete.

For **arbitrarily ordered toggles**, the sharp deterministic
one-pass state bound is instead one bit per active label.
Suppose two partial mark vectors leading to the same
state differ at \(i\). Append the same toggles to make
the first vector the singleton \(i\). The second now
omits \(i\), so cannot correctly give the same result.
All partial vectors are possible in this stream model.
This also proves the bound for a binary linear sketch
of arbitrary final marks followed by any decoder.
A bitmap attains it and then supplies the ordered scan.
For four full arms this costs 7,864,320 bits or 960 KiB.
These bounds concern exact arbitrary streams. The
physical unary products have additional structure.

## The exact recurrence of the physical unary section

Take the original **unclipped** [cyclic product](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcycle.md).
Undo the odd multiplier \(P\) by the inverse permutation
of exponents. Write
\[
 \begin{gathered}
 k=166096404,\quad d=164585019,\quad X=2^{2k},
 \quad Q=2^{k-1},\quad L=2^{d-2},\quad T=X/L,\\
 F(v)=\sum_{i=0}^{Q-1} v^{i(i+1)/2},\qquad
 B(v)=F(v)^4 F(v^3)=\sum_{\rho<L}v^\rho B_\rho(v^L).
 \end{gathered}
\]
Work over \(\mathbb F_2\), with \(v^X=1\). Since
\(N_e=2^d c_e-1\) with odd \(c_e\), the target
\((N_e-7)/8=(L/2)c_e-1\) lies at residue
\(\rho_*=L/2-1\bmod L\).
As the anchor advances by one, its high coordinate
advances by the odd \(W\) modulo \(T\). Thus a full
cyclic anchor sweep is an affine reindexing of
\(B_{\rho_*}\). It preserves the order at \(x=1\) for
\(x=v^L\), since monomial shifts are units and odd
power substitutions preserve this order.

The exact section order is
\[
            \operatorname{ord}_{1+x} B_{\rho_*}=5Q/L-1.    \tag{1}
\]
To see the last bit of precision needed here, put
\(z=1+v,\ A(z)=1+z+z^2\). Write the triangular
exponents as \(T_i=r_i+Q s_i,\ 0\le r_i<Q\).
The \(r_i\) permute the residues, by the difference
of two triangular numbers. Hence
\[
 F(v)=z^{Q-1}+z^Q\sum_i s_i v^{r_i}\pmod{z^{Q+4}} .
\]
Only \(r_i\bmod4\) enters the sum modulo \(z^4\).
Put \(Q=8m\). For \(j=0,1,2,3\) and
\(a=T_j\bmod4\), the contributing indices for \(a\)
are \(8l+j,8l+7-j\), \(0\le l<m\). Their triangular
numbers sum in each pair to
\(64l(l+1)+j^2-7j+28\). Subtract the sum of
\(a,a+4,\ldots,a+4(2m-1)\) and divide by \(8m\).
This gives
\[
 \sum_{r_i\equiv a\bmod4}s_i
 =8(m^2-1)/3-m+(j^2-7j+32-2a)/8.
\]
Only \(j=1\), hence \(a=1\), gives odd parity.
Therefore \(F(v)/z^{Q-1}=1+zv=A(z)\bmod z^5\).
As \(1+v^3=zA(z)\) and \(A(z)^Q=1\bmod z^5\),
\[
  B(v)/z^{5Q-5}=A(z)^3 A(zA(z))
                      =1+z^2+z^4\bmod z^5 .
\]
Strip off \(z^{5Q-L}=(1+v^L)^{5Q/L-1}\).
The residue modulo \(1+v^L\) is now
\(z^{L-5}+z^{L-3}+z^{L-1}\). At \(v^{L/2-1}\)
the first two terms have coefficient zero by Lucas,
since their exponents lack binary bit 2 or 1.
The last contributes one, proving (1).

## What one cached suffix can supply

Let \(Y_I(x)\) encode the orbit of the parity with
free suffix indices \(I\), in anchor order. A fixed
prefix translates it. Each suffix factor is
\(1+x^{-\Delta_j}\) up to orientation, so its order
is \(2^{\nu_2(\Delta_j)}\). The rounding actually
bounds these orders tightly. Use the [same remainder](prime_project_postcost.md)
\(R'=T-CWY\), \(C=2048\), and \(s_j=CYb_j\bmod r_j\).
Then
\[
 Wr_j\Delta_j=b_j T-(b_jR'+W s_j),\qquad
 0<b_jR'+W s_j<2Wr_j<2^{1511031}.
\]
Zero is impossible since \(r_j\nmid b_j T\).
Thus \(\nu_2(\Delta_j)\le1511030\). In particular
\[
 \begin{split}
 a_I&=\operatorname{ord}_{1+x}Y_I
       =5Q/L-1+\sum_{j\in I}2^{\nu_2(\Delta_j)},\\
 R/2&<a_I<R,\qquad R=8Q/L=2^{1511389}.
 \end{split}
\]
Here \(Q/L=2^{1511386}\). Since
\(x^T+1=(1+x)^T\), the cyclic span dimension and
the least order of a homogeneous binary linear
recurrence over a complete orbit are both \(T-a_I\).
The annihilator consists exactly of the multiples
of \((1+x)^{T-a_I}\).

Two consequences apply even to the fixed \(B\).

1. Every parent orbit has strictly greater order at
   one than either child. Arbitrary XORs of translated
   parent orbits, including computations with Frobenius
   squaring or further dyadic differences, cannot
   produce the child orbit. Each operation preserves
   or increases the lower bound on order.
2. The minimum weight of a nonzero annihilator is
   **exactly \(Q\)**. Each such word is a multiple of
   \[
   (1+x)^{T-R}=\sum_{i=0}^{T/R-1}x^{iR}.
   \]
   Its length-\(T\) representative repeats one block
   of length \(R\), of even positive weight because
   \(R-a_I>0\). Its weight is at least \(2T/R=Q\).
   The word \((1+x)^{T-R/2}\) attains this bound.

In particular aggregating a finer suffix into a coarser
one with \(h\) additional free bits takes exactly
\(2^h\) translated copies in a uniform XOR identity.
The direct subset sums are distinct even modulo \(T\).
Reducing \(P W\sum e_j\Delta_j\) modulo \(T\) gives
the negatives of the small integers
\(\sum e_j(P/r_j)(b_jR'+W s_j)\), all below \(T\).
Reducing those integers modulo each \(r_j\) separates
the subsets. Any shorter or equally short alternative
would differ by an annihilator of weight at most
\(2^{h+1}<Q\). This proves uniqueness after cancellation.

The shift identities concern complete cyclic orbits.
The physical random anchor occupies a shorter interval.
The argument leaves open computations specialized to
that interval, one supplied anchor, a different clipping,
or a direct contraction of both unary factors. The
single-pass decoder prices localization only once
completed inputs can be emitted. Neither result gives
a hardware price for acquiring those inputs.
