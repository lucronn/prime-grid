# Four frequency pairs at the minimum number of quadratic products

For four independent input
pairs and exactly 16 scalar products of two linear forms, the argument
below requires at least 12 pre-gates and 8 post-gates. The total is at
least 36 scalar multiplications. It allows pre-gates that mix both
inputs and all frequencies. The [six-word implementation](prime_norm_window_wheel_quarticshears.md)
attains 36 with a different distribution of gates.

## Circuit and phase assumptions

Let \(k=\mathbb F_\ell\), with \(\ell\) prime and
\(\ell\equiv3\pmod4\), and \(K=k[i]\), \(i^2=-1\). Use the norm
\(N(z)=z\bar z\) and the pairing
\(\langle u,z\rangle=\operatorname{Re}(\bar u z)\).
There are \(m=4\) slots, numbered from zero. Let \(q\) take at least
512 distinct norm-one values. For independent \(B_j,A_j\in K\)
the outputs are
\[
 F_j=B_j^2-i^j q A_j^2,\qquad G_j=2A_jB_j .
\]
The fixed linear coordinate changes to this form are given in the
[single-pair analysis](prime_norm_window_wheel_quarticshearspre.md).

All wiring and all free \(k\)-linear combinations of like-degree
forms are fixed across the phases. Count \(p\) pre-gates and \(s\)
post-gates multiplying a scalar linear or quadratic form respectively
by any scalar function of \(q\). Such gates may be cascaded. Count
\(r\) products of two scalar linear forms. Phase-indexed choices of
the factors must be realized by the pre-gates and fixed linear maps.

At each phase the output coordinates are \(4m\) independent quadratic
forms. We consider **only \(r=4m\)**. This is the minimum possible.
The argument does not assume a fixed assignment of products to slots
or signs. In particular it does not address arbitrary \(r>4m\) mixed
circuits or a change of the target by adjacent phase-dependent
rotations.

## The structure at a fixed phase

Choose \(\rho(q)^2=-q\) and constants \(c_j^2=i^j\) in \(K\), possible
since every norm-one element is a square in \(K\). Put
\(\rho_j(q)=c_j \rho(q)\). The two squares
\((B_j\pm \rho_j(q) A_j)^2=F_j\pm \rho_j(q)G_j\) split the output span into
two planes of scalar forms per slot. A nonzero element of any plane
has rank two. Ranks add across these planes because the Gaussian
arguments are independent after the invertible change of input.

The \(4m\) product gates must form a basis of the output span. Each
has rank at most two and therefore belongs to exactly one plane,
with two products per plane. Its two factors are independent and
span the plane of linear forms on the corresponding argument
\(B_j\pm \rho_j(q) A_j\). Indeed the polarized matrix of a product
of independent forms has their span as its image. We label each
product by its fixed gate number.

A fixed nonzero output projection on a slot has rank four except
possibly at one phase. For the projection
\(\operatorname{Re}(a F_j+b G_j)\) its rank is twice the rank over
\(K\) of the symmetric matrix with diagonal \(a,-a i^j q\) and
off-diagonal \(b\), by polarization and nondegeneracy of the
real-part pairing. Its determinant \(-a^2 i^j q-b^2\) vanishes for
at most one phase.

## At least 2m post-gates

Suppose \(s<2m\). Project the outputs onto all fixed scalar functionals
annihilating the direct output directions of the post-gates. The
resulting subspace of fixed combinations of product labels has
dimension greater than \(2m\). This holds even for cascaded posts
because the raw product vector and the vector of all post-gate
outputs feed the final fixed output map. The map from such functionals
to raw product combinations is injective by output independence.

Fix \(q_0\) and select one sign plane per slot there. The coordinate
space on its \(2m\) product labels meets that fixed subspace
nontrivially. Take a nonzero combination in the intersection, and
let \(d\) count its nonzero physical slots at \(q_0\). Its fixed
output projection has rank \(2d\) there and rank \(4d\) at every
other phase by the determinant test. Its support uses at most
\(2d\) product labels. It therefore uses exactly \(2d\), since
each product contributes rank at most two. At \(q_0\) both labels
of each active sign plane occur.

No two of those labels can share a sign plane at any other phase,
even if they move to a different slot. Their sum there would have
rank at most two, reducing the total rank bound to \(4d-2\).
Consequently every \(q_0\) has an unordered pair of labels that
share a plane only at that phase. There are only
\(\binom{4m}{2}=120\) such pairs available for \(m=4\), contradicting
512 phases. This proves \(s\ge 2m\).

## At least 3m pre-gates

### The fixed input kernel and slots that cannot move

Write the vector of pre-gate outputs as
\[
 g=S(q)(V X+L g),
\]
where \(X\) is the \(4m\)-coordinate input, \(S\) is diagonal and
\(L\) is strictly lower triangular. Put \(H=\ker V\) and
\(h=\dim H\). Every factor form restricts to a fixed form on \(H\),
since all pre-gates vanish there. If \(h\le m\), then
\(p\ge\operatorname{rank}V=4m-h\ge3m\). Suppose \(h>m\).

Let \(H_j\) be the projection of \(H\) onto slot \(j\), and let
\(R_j\subset H^*\) be the restrictions of all linear forms on
that slot. Thus \(\dim R_j=\dim H_j\). If the same product label
visits slot \(j\) at two phases, its two factor restrictions span
\(R_j\). Indeed the corresponding two linear-form planes together
span the full slot dual. The slopes are distinct even after sign
choices, since their squares are distinct. The two restricted forms
of the label are fixed. Each slot has a repeated label by counting,
so \(\dim H_j\le2\).

Delete every phase with a label-slot incidence occurring just once
in the original phase set. This deletes at most \(4m^2=64\)
phases. Throughout the remaining phases, a label can move between
slots only if their \(R_j\)'s coincide.

Call a slot a singleton if \(\dim R_j=2\) and no other slot has
the same \(R_j\). There are at least \(h-m\) singletons. In fact
the sum of all the \(R_j\)'s is \(H^*\), and a repeated class of
dimension two contributes at most two dimensions for at least two
slots. Classes of dimension at most one contribute at most their
number of slots. Singletons alone can contribute a surplus of one
dimension per slot. In each singleton slot the same four product
labels occur at all remaining phases.

### Choosing three phases

Choose \(d=h-m\) singleton slots. In particular \(1\le d\le4\).
Keep at least 224 phases on which \(N(\rho(q))\) is constant, since
\(N(\rho(q))^2=1\). In each selected slot independently choose an
ordered pair of distinct labels from its four labels. For any fixed
phase, four of the twelve choices give a plus product followed by
a minus product in that slot. The average number of phases with
this assignment simultaneously in every chosen slot is at least
\(224/3^d>2\). Fix a choice and three successful phases
\(q_0,q_1,q_2\).

For these three phases write
\[
 \lambda=
 \frac{\overline{\rho(q_2)}-\overline{\rho(q_0)}}
      {\overline{\rho(q_1)}-\overline{\rho(q_0)}} .
\]
This is outside \(k\), as three distinct points on a nonzero norm
circle are noncollinear. The ratio is the same for each conjugated
slot slope \(z=\overline{\rho_j(q)}\), because its constant factor
cancels. For \(z^{-1}\) the ratio is \(\bar\lambda\), since \(N(z)\)
is fixed on these phases.

### The local rank gap

In one chosen slot, denote by \(E(q)\) the \(4\times4\) matrix
of factor forms of the chosen plus product and minus product, in
that order. Only this slot occurs in their inputs at the three
phases. Write \(E_+,E_-\) for the two row blocks, and
\(\Delta_\nu E=E(q_\nu)-E(q_0)\) for \(\nu=1,2\).
Each \(E(q)\) is invertible. Both differences vanish on the common
two-dimensional \(H_j\). Each difference of the plus blocks and
each difference of the minus blocks has rank two, since a nonzero
row combination fixed at the two phases would belong to two
disjoint slope planes. Thus both full differences have rank two.

We claim the following gap, taking ranks over \(K\) after scalar
extension where necessary.
\[
 \operatorname{rank}[\,\Delta_1 E\ \Delta_2 E\,]
 -\operatorname{rank}(\Delta_2 E-\lambda\Delta_1 E)\ \ge 1 .
 \tag{1}
\]
If the horizontal concatenation has rank at least three, the claim
follows since the pencil annihilates \(H_j\). Suppose its rank
is two. Choose a full row rank \(2\times4\) matrix
\(C=[C_+\ C_-]\) whose rows span the common left kernel.
Both \(C_+\) and \(C_-\) are invertible, since no nonzero row
supported on one sign can annihilate \(\Delta_1 E\).
The rows of \(C E(q)\) are fixed and span a two-dimensional
subspace \(H^\dagger\) of the slot dual.

Under the real-part pairing, the plus and minus planes of linear
forms are \((u,\pm z u)\). Projection onto the plus plane along
the minus plane is
\[
 P_z(u,v)=\left((u+z^{-1}v)/2,\ (v+zu)/2\right).
\]
On the fixed basis \(CE(q)\) of \(H^\dagger\) its values are
the rows of \(C_+ E_+(q)\). Put \(D_\nu=P_{z_\nu}-P_{z_0}\).
Each \(D_\nu\) is invertible on the whole slot dual by its two
nonzero off-diagonal multipliers. Its restriction to \(H^\dagger\)
maps isomorphically onto \(\operatorname{Ann}(H_j)\), since the
rows of \(C_+\Delta_\nu E_+\) annihilate \(H_j\).

It follows that \(D_2D_1^{-1}\) preserves the two-dimensional
\(k\)-space \(\operatorname{Ann}(H_j)\). On the full dual it is
the block map \((u,v)\mapsto(\bar\lambda u,\lambda v)\).
Its restriction is annihilated by the irreducible polynomial
\((t-\lambda)(t-\bar\lambda)\) over \(k\), which must therefore
be its characteristic polynomial on this two-dimensional space.
After scalar extension to \(K\), subtracting \(\lambda I\) gives
rank one. Hence \((D_2-\lambda D_1)|_{H^\dagger}\) has rank one.
This gives rank one for the plus-block pencil. The minus-block
differences are obtained by the same fixed left multiplier
\(-C_-^{-1}C_+\) from the plus-block differences at both phases.
Thus the whole pencil has rank one, proving (1).

### Charging inactive gates and the other slots

Form the combined factor matrix \(E_{\rm all}\) for the selected
slots with all \(4m\) input columns. Its two differences are block
diagonal on the selected slots with zero columns elsewhere, so the
gaps (1) add to at least \(d\).

Here is the [three-phase matrix argument](prime_norm_window_wheel_quarticpencil.md)
including gates that may be constant just on this triple. Center
the pre-gate recurrence at \(S_0=S(q_0)\) by introducing
\(g'=(S-S_0)(V X+L g)\). Then
\[
 g=(I-S_0 L)^{-1}(S_0 V X+g'),\qquad
 g'=(S-S_0)(V'X+L'g'),
\]
where \(V'=(I-LS_0)^{-1}V\) has rank \(4m-h\) and
\(L'=L(I-S_0L)^{-1}\) remains strictly lower triangular.
Delete the \(b\) coordinates of \(g'\) identically zero by a
zero scalar difference at both other phases. The surviving input
matrix \(V_a\) has rank at least \(4m-h-b\). With \(n=p-b\)
active gates, the combined differences factor as
\[
 \Delta_\nu E_{\rm all}=U R_\nu V_a
\]
for a common output matrix \(U\). Here \(R_\nu\) is lower triangular
with diagonal the active scalar differences, by solving the centered
recurrence. At each diagonal index at least one difference is nonzero.
Thus \(R_2-\lambda R_1\) is invertible over \(K\).

The column span of \(U\) contains both difference images. Sylvester's
rank inequality gives
\[
 \begin{aligned}
 n &\ge \operatorname{rank}V_a+\operatorname{rank}U
       -\operatorname{rank}(\Delta_2 E_{\rm all}-\lambda\Delta_1 E_{\rm all})\\
   &\ge 4m-h-b+d .
 \end{aligned}
\]
Restoring \(b\) gates proves \(p\ge4m-h+d=3m\). This uses the rank
of the full pre-input matrix, including directions outside the chosen
singleton slots.

## Conclusion and scope

For \(m=4\) and \(r=4m\) the two independent lower bounds yield
\(p+r+s\ge 3m+4m+2m=36\). The proof allows arbitrary phase functions
in the tables and any fixed real linear bypasses within each degree.
The phase count enters both the unique-pair argument and the
simultaneous choice of three phases. Extending to larger \(m\)
requires checking those two counts anew. No runtime or prime-yield
estimate follows from this product count.

## Extension to eight slots

The post-gate count works whenever \(|Q|>\binom{4m}{2}\), where
\(Q\) is the set of phases. For the pre-gate proof we can retain
all phases and use all four labels of each selected singleton.
Here the slopes are still \(c_j\rho(q)\) with fixed nonzero \(c_j\).

For \(|Q|>4m-3\), each singleton has at least four labels visiting
it at least twice. Otherwise the number of visits would be at most
\(3|Q|+4m-3<4|Q|\). Each such label has a fixed two-dimensional
restriction space \(R_j\). At any destination \(l\) this space
is contained in \(R_l\), which has dimension at most two. Thus
\(R_l=R_j\), forcing \(l=j\). The same four labels occupy this
slot at every phase.

In each of the \(d=h-m\) selected singletons, designate one label.
Choose the sign of the common root at each phase to put the first
slot's designated label on the plus side. There are at most
\(2^{d-1}\) patterns of the other designated signs. If the root
norm takes \(u\) distinct values, \(u\le2\), then
\(|Q|>u\,2^d\) supplies three phases with all designated signs
and the norm fixed. Absorb each designated sign into its \(c_j\).

Within a slot the two factor restrictions of every label are a
basis on \(H_j\). A fixed invertible left change for each label
puts them all in the same basis. At phase q there is a unique
lift of that basis in each slope plane, denoted \(E_+(q),E_-(q)\).
The four stacked blocks therefore have the form
\[
  {\bf 1}\otimes M_q+\varepsilon_q\otimes T_q,\qquad
  M_q=(E_++E_-)/2,\quad T_q=(E_+-E_-)/2,
\]
where the balanced vector \(\varepsilon_q\) has two entries of
each sign and starts with plus. The three possible vectors are
pairwise orthogonal and orthogonal to \({\bf 1}\).
The disjoint slope planes imply \(\operatorname{rank}T_q=2\).
If all signs agree across phases the stacked differences duplicate
the two blocks of the original local proof, giving gap at least one.

Otherwise one of the three phases has a sign vector appearing just
once. Take a different phase as base. Project the four blocks onto
that unique vector. The two differences project to zero and
\(4T_q\), in some order. Each difference has rank two because
each label's slope changes and the common kernel contains \(H_j\).
The two images are thus disjoint, so the horizontal rank is four.
Rebasing preserves their combined image. The pencil still vanishes
on \(H_j\), giving gap at least two for the original ratio.
The inactive-gate calculation now applies without change.

Consequently for \(m=8,r=32\) the count is at least 72 with
513 arbitrary norm-one phases or 497 phases with constant root
norm. For the progression \(q=(g^4)^t\) with \(N(g)=1\),
\(\rho=i g^{2t}\) has norm one. The [replay](prime_norm_window_wheel_quarticpencil.py)
checks the generator identity for the four production fields and
512 distinct phases per field. This extension concerns eight
independent slots with the specified common progression.
