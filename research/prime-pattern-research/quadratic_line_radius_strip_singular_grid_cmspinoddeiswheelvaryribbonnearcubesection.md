# Unary Cartier sections before the cube contraction

## Scope · 2026-12-19

Use the [cube and its original labels](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcube.md)
and the [carry-free mask](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcubeshift.md).
Write \(k=166096404,\ X=2^{2k},\ d=k-2047,\ P=2^{d+1}\),
\(m=PW,\ K=2^{k+300}\). Here \(W\) is the odd primorial
through 1129. Freeze **any** grid draws, put \(Q=\prod p_j^2\),
\(R=\prod p_j\), and use
\[
      N_e(a)=A_0+m(a+h_e),\qquad
      h_e=\sum_j e_j\Delta_j,\qquad 0\le a<K .
\]
All labels lie between \(X/2\) and \(X\). We test the
strategy of retaining the two unary factors as separate
series while sectioning their product. We also test
retaining the individual split contributions after
convolution and after applying every cube tag. Finally we
test a recurrence for the **single fully summed word**.
The rank statements below refer to different matrices.

## Before convolution, on each draw

Over characteristic two Euler's pentagonal identity and
Jacobi's identity for the cube give
\[
 \mathcal X(q)^7=
   \left(\sum_{x>0,\ (x,6)=1}q^{4x^2}\right)
   \left(\sum_{y>0,\ y\ {\rm odd}}q^{3y^2}\right),\qquad
 \mathcal X(q)=q\prod_{v\ge1}(1+q^{24v}).
\]
For \(M=P\) or \(m\), take \(s=QA_0\bmod M\).
For each \(0\le\alpha<M\) write
\(\beta=(s-\alpha)\bmod M,\ c_\alpha=(\alpha+\beta-s)/M\).
Use the unary sections
\[
 U_\alpha(z)=\sum_{4x^2=\alpha\bmod M}z^{\lfloor4x^2/M\rfloor},
 \qquad
 V_\beta(z)=\sum_{3y^2=\beta\bmod M}z^{\lfloor3y^2/M\rfloor}
\]
with the same positive-coordinate restrictions. The separated
series for the product section is
\[
             \sum_\alpha U_\alpha(z)\,w^{c_\alpha}V_\beta(w).       \tag{1}
\]
Setting \(w=z\) performs the convolution. At \(P\) these
are ordinary iterated binary Cartier sections. At \(m\)
the odd wheel condition has also been imposed.

The coefficient matrix in the two variables of (1) has
rank at least \(P/32=2^{166094353}\), even truncated
below the first requested total degree. Indeed take every
\(\alpha=4\bmod32\) modulo \(P\). Then
\(\alpha/4=1\bmod8\) and \(\beta/3=1\bmod8\) in the
dyadic units, since \(s=7\bmod8\). Both square roots
exist by bit lifting. At the wheel choose
\(x=R/2,\ y=0\bmod W\), since \(QA_0=Q\bmod W\).
These conditions pick one extension of each split to
modulus \(m\). CRT gives representatives \(m\le x,y<2m\)
for the wheel version, and \(x\) is prime to six.
At \(P\) alone take \(P\le x<4P\) by avoiding the single
forbidden class modulo three, and \(P\le y<2P\).

At these representatives the successive square exponents
on either side differ by more than \(5M\). Thus the first
index \(\lfloor4x^2/M\rfloor\) belongs to one split only,
and the second index \(\lfloor3y^2/M\rfloor+c_\alpha\)
does too, even allowing both carry values. These rows and
columns give an identity minor. Their entire rectangle
has total degrees below \(80M\), whereas
\(\lfloor QN_e(a)/M\rfloor>80M\) since \(m^2<2^{-912}X\).
The translation by \(\eta\) in the mask shifts all degrees
and the target together. The same proof works for \(Q=1\).
This is a lower bound on the number of products of separate
unary functions in a representation of (1), even allowing
linear recombination of those functions.

## After convolution, across legal anchors

For the unscaled labels group the ordinary representations
by \(\alpha=4x^2\bmod P\). Let \(C_\alpha(N)\) be the parity
of one such group. Multiplication of the coordinates by
\(R\) is a bijection from the representations at \(N\) to
those at \(QN\), because every \(p_j\) is inert for \(-3\).
This holds even for repeated primes and shared factors.
The corresponding column permutation is
\(\alpha\mapsto Q\alpha\bmod P\), and likewise at \(m\).
Thus the bounds below are exact also at the scaled addresses.

Assume Dirichlet GRH. At any fixed slot more than
\(2^{k+274}\) of the legal anchors have prime label.
Indeed the [one-coordinate progression bound](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearbox.md)
gives at least \(K(m/\varphi(m))/\log X-2^{29}\sqrt X\).
The Euler product \(m/\varphi(m)\) includes the harmonic
sum through 1129, greater than seven, and
\(\log X<7\cdot2^{25}\).
Each such prime has exactly one positive representation by
the [ordinary norm count](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearflow.md).
At one fixed \(\alpha\), the equation for \(x^2\) modulo
\(2^{d-1}\) and that for \(y^2\) modulo \(2^{d+1}\)
each have at most four odd roots. Since \(x,y<2^k\),
at most \(2^{2050}2^{2048}=2^{4098}\) pairs can occur
in that column. Each pair fixes the anchor at a given slot.
Consequently the scalar coefficient matrix
\((C_\alpha(N_e(a)))_{a,\alpha}\) has an identity minor
of size above \(2^{k-3824}\). These entries are coefficients
of the **multiplied** single-variable summands of (1).

## After all 24 binomials, before summing over splits

Keep the fixed mask, with \(\zeta\) of order \(2^{24}+1\).
Then the matrix
\[
         Z_{a,\alpha}=\sum_e\zeta^{I(e)}C_\alpha(N_e(a))
              \quad\text{has rank above }2^{k-5645}             \tag{2}
\]
over the tag field under the same GRH assumption. To prove
this, retain anchors with prime label at the zero slot.
All slots with \(h_e=0\) contribute in its unique column
with total weight \(\prod_{\Delta_j=0}(1+\zeta^{2^j})\ne0\).

For a positive shift \(h_e\), a representation in that
same column must have
\[
       x'=\sigma x+r,\qquad y'=\tau y+s,\qquad
       2^{d-2}\mid r,\quad 2^d\mid s,\qquad \sigma,\tau=\pm1 .
\]
This follows by factoring the differences of the two
odd squares at their respective precisions. The signs
and offsets give fewer than \(2^{4102}\) possibilities
since \(|r|,|s|<2^{k+1}\). Each gives a nontrivial line
\[
       8\sigma r x+6\tau s y=mh_e-4r^2-3s^2 .
\]
The zero-offset case has no solution. On every other
line with integer points use a primitive step \((u,v)\).
The integer parameter ranges over at most \(2^k\)
consecutive values. Substitution in the original norm
modulo \(P\) gives a quadratic \(At^2+Bt+C\) with
\(\nu_2(A)=\nu_2(4u^2+3v^2)\le4\). Indeed odd \(v\)
gives an odd value. For even \(v\), \(u\) is odd and
\(u^2+3(v/2)^2\) is odd or four modulo eight.

The necessary square congruence
\((2At+B)^2=B^2-4AC\bmod P\) has at most \(4\sqrt P\)
possible square roots, by removing the square power
of two and lifting the unit roots, including the zero
case by direct counting. Each root gives at most 32
parameters modulo \(P\). There are \(2^{k}/P=2^{2046}\)
periods, giving at most \(2^{k/2+1030}\) parameters
per line. Over all shifts the number of collision
anchors is below \(2^{k/2+5156}\).

Finally the total number of representation visits over
all anchors and slots is at most \(2^{k+2072}\).
For each slot there are fewer than \(2^k\) choices of
\(x\), at most \(2^{2048}\) choices of \(y\) by the
dyadic norm and at most one anchor per pair. Discarding
rows with more than \(2^{1820}\) visits costs at most
\(2^{k+252}\) anchors. More than \(2^{k+273}\) prime
rows remain after both deletions. Their zero-slot
columns include more than \(2^{k-3825}\) distinct
nonzero columns. The union of the supports of a row
basis must cover every nonzero column. Each retained
row has support at most \(2^{1820}\), proving (2).
Refining the columns from \(P\) to \(m\) preserves the
lower bound since the coarse columns are sums of the fine ones.

The rank in (2) charges a common linear representation
that retains the split outputs across anchors, or supports
arbitrary final linear weights on the splits. The requested
word uses just the one sum \(\sum_\alpha Z_{a,\alpha}\).
A method contracting splits during the calculation could
avoid all three matrices.

## An additive recurrence for the final scalar

Here take that one sum with its prescribed tags. Set
\[
 \begin{split}
     B(a)&=O(A_0+ma),\qquad E B(a)=B(a+1),\\
     G(z)&=\prod_{j=0}^{23}(1+\zeta^{2^j}z^{\Delta_j}),\\
     Z(a)&=\sum_\alpha Z_{a,\alpha}=G(E)B(a).
 \end{split}
\]
The polynomial is nonzero even at zero shifts, and has
degree \(H=\sum_j\Delta_j<24Y<2^{k+185}\). The unscaled
identity holds exactly for the scaled implementation,
including its changes of origin. Under Dirichlet GRH,
for **every fixed grid draw**,
\[
 \boxed{\displaystyle
   \operatorname{rank}(Z(i+j))_{0\le i,j<K/2}>2^{k+218}.}     \tag{3}
\]
All entries use legal anchors. This rules out a fixed
additive linear recurrence of that order and an equal
dimensional fixed linear transition with linear output.

Suppose the first \(2^{k+218}+1\) columns are dependent.
Then for a nonzero polynomial \(F\) of degree at most
\(2^{k+218}\), \(F(E)Z(a)=0\) for \(0\le a<K/2\).
The product \(F G\) gives a recurrence for \(B\) of
order \(e\le 2^{k+218}+H<2^{k+219}=K/2^{81}\)
on the first \(K/2+e\) terms. There are more than
\(2^{k+273}\) primes on the first half of that
progression by the same count as above at length \(K/2\).
Thus \(e=0\) is impossible, and there is a nonzero
term at some \(e\le a<K/2\).

For each prime \(2^{39}<p<2^{40}\) with \(p=5\bmod6\),
choose the unique class
\[
                    A_0+ma=p\bmod p^2 .
\]
It forces \(B(a)=0\) since an inert prime cannot have
valuation one in \(4x^2+3y^2\). There are more than
\(k+300\) such primes. The [explicit progression
bound](quadratic_line_radius_strip_grh.md) at modulus six
gives main term at least \(2^{39}/(2\cdot40\log2)\)
and combined error below \(2^{26}\) by its displayed
endpoint formula at these sizes.

Extend \(B\) by the putative recurrence. Because
\(p^2 e<K/2\), each chosen class begins with at least
\(e\) known zero samples. Its subsequence is generated
by a power of the same transition, so Cayley–Hamilton
makes the class zero indefinitely. Apply the
[coprime-period argument](quadratic_line_radius_recurrence.md)
to these prime-square periods. Explicitly, after the
first \(e\) terms, on each fixed phase modulo a power
of two at least \(e\), the Jordan expansion uses at
most \(e\) nonzero exponential bases. Choose a phase
with nonempty support. Its intersection with each
zero class forces cancellation in every fiber of
\(\lambda\mapsto\lambda^{p^2}\) by Vandermonde
independence, since binary powering is injective.
In one occupied coset of the roots of unity of order
dividing \(\prod p^2\), use the unique prime-power
coordinates. Each occupied coordinate line has at
least two support points. Splitting successively
forces more than \(2^{k+300}\) points, contradicting
the order bound and proving (3).

The additive Hankel rank in (3) does not bound the
width of an arbitrary binary digit automaton. In
particular it leaves open a direct contraction at
one anchor without preserving individual split
outputs or generating the word by unit shifts.
This paper calculation used no arithmetic jobs.
