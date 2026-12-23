# Symmetric slope kernel and one addressed join

## Protocol · 2026-12-19

Use [the slope matrices](quadratic_line_radius_strip_singular_grid_cmcycle.md)
and the [marked-trace split](quadratic_line_radius_strip_singular_grid_cmoperator.md).
Look for a common symmetric kernel \(G\) on the two finite
slope transfers. Require the intertwining to hold separately
for both signs at the actual cyclic precision. For words
at least as long as the state history, predict a single
unit times one column of \(G\) describes the whole vector
of source weights. Compare that unit to the one for the
reversed word. Predict a weighted permutation at the
history length, and a trace join of just the two diagonals
for a split into two sufficiently long pieces. Test whether
a diagonal is furnished by the palindromes alone.

Complete the bilinear form into a product kernel with a
unit coordinate change on each side. Try to extract a
single group coefficient by a congruence in the new
coordinates. Predict that the nonseparable part of the
join needs two fewer group bits. Check the exact residual
precision in each normalized coordinate and whether
dropping another bit preserves the answer. Use depths
two through five, then six and seven. Test all starts
and all words at the first admissible length and its
successor. Use all addresses for joins of lengths
\(h,h+1\) and \(h+1,h+2\), comparing to the independent
cone graph. Drop the reversal, use a constant kernel
and drop one further coordinate bit as controls.
Reject each prediction on a single discrepancy. Price
the explicit join and the remaining input construction
for the actual lag-22 query. No search powers, GPU,
training or cloud.

### Refinement before the first replay

An independent paper calculation suggests cyclicizing
the product. Put \(d=A-B^2\), where the unscaled form
is \(1+B(x+y)+Axy\). Check that \(d\) is 20 times
a unit square. After rescaling, use the group
\(X\oplus Y=(X+Y)/(1-20XY)\), generator one, and the
kernel \([(1+20X_{i-j}^2)^{-2}]\). Check the weight
at the two endpoints directly against the corresponding
short **closed** words. Predict all odd-length equalities
also when one piece exceeds twice the history. Compare
all slots on the extra split \(h,2h+1\) if their sum
is odd and \(h+1,2h+1\) otherwise. Verify the precise
coordinate period and the power-of-two input distribution
of the kernel. Derive the two-bit filter on the first
pair of free word halves before paying for a join.

Also use \(2h+3\) for the longer piece at the same
parity. With three middle letters the diagonal includes
nonpalindromes before reversal. Enumerate the two
matching boundary words and all eight middle choices
as an independent check on their cancellation.

For the cyclic kernel, test the proposed sharp valuation
\(1+v_2(i-j)+v_2(i+j)\) of the exponent difference on
every pair, truncated at the group precision. Test the
resulting preimage formula on every exponent, including
zero, empty fibers, and both residues of the sign.
For an input of valuation \(s\) test the normalized first
three bits \(3\) if \(s=0\), \(5\) otherwise, wherever
the precision permits.

### Refinement after the first replay

Check the least order over origins of a forward
difference of the cyclic kernel. An independent derivation
predicts orders \(0,2,8,8\) then
\(16\lceil(r-1)/4\rceil\) in difference degree \(r\),
capped by \(D\). Derive the binary rank of each
individual output-exponent kernel from its congruence
classes, and check by row elimination. For \(h\ge4\)
predict maximum rank \(2^{h-1}-2\) or the competing
whole-shell and zero-fiber ranks, whichever is greater.
Use all depths above and hold out eight and nine
for these two kernel-only tests. Compare the fixed
origin zero to the minimum over all origins.

For the zero origin also test the proposed exact order
\(2V(r)\), with \(V(0)=0,\ V(2s)=4V(s)\), the three
special values \(V(1),V(3),V(7)=1,4,16\) respectively,
and \(V(r)=2(r+2^{v_2(r+1)}-3)\) at other odd \(r\).
Check the auxiliary triangular-number sum through
\(s=255\) against the exact order
\((s+2^{v_2(s+1)}-1)/2\).

## A common form on the finite slope states

Use \(N=2^h,\ D=2N,\ h\ge2\). Write \([a]\) for the
group monomial of a unit \(a=1\bmod4\) modulo \(4D\);
\([5]=Y=1+z,\ z^D=0\). With \(a,b\) as in the
[spin representation](quadratic_line_radius_strip_singular_grid_cmcycle.md)
put \(c=a/b,\ m=(c-2)/4\), so \(m\) is even.
On the vector \((x,1)^{\rm t}\) the fractional and
affine maps have matrices
\[
 U=\begin{pmatrix}-2&-1\\4&1\end{pmatrix},\qquad
 V=\begin{pmatrix}c&m\\0&1\end{pmatrix}.
\]
The weight is the square of the bottom scaling
factor of the chosen matrix, times one or \(b^2/5\)
respectively. Define
\[
 B=-4m/(m+1),\quad A=3B-4,\qquad
 H(x,y)=1+B(x+y)+Axy,\qquad G_{xy}=[H(x,y)^2].
\]
The symmetric form with matrix
\(\left(\begin{smallmatrix}A&B\\B&1\end{smallmatrix}\right)\)
makes each generator self-adjoint. The two equations
are \(A=3B-4\) and \(Am+B=cB\), with the second
reducing to \((m+1)B=-4m\).
Changing either argument by \(N\) changes \(H\)
by a multiple of \(4N\), so its square is well defined
modulo \(8N\). Multiplying the form identity by the
respective weight gives, for each weighted branch
matrix \(\mathcal A_e\) with sources in rows,
\[
              \mathcal A_e G=G\mathcal A_e^{\rm t}.             \tag{1}
\]
This requires no inverse for \(G\).

Every word \(w\) of length \(l\ge h\) sends all
starts to the same destination \(j_w\), since each
edge gains one bit. Let \(W_w(x)\) be its weight
from source \(x\), and \(w^*\) its reversal.
Applying (1) successively gives
\[
 W_w(x)G_{j_w,y}=W_{w^*}(y)G_{x,j_{w^*}} .
\]
Thus \(W_w(x)=u_w G_{x,j_{w^*}}\) for a single
monomial \(u_w=u_{w^*}\). Put
\[
 S_l=\sum_{|w|=l}u_w e_{j_{w^*}}e_{j_w}^{\rm t},
 \qquad \mathcal A=\mathcal A_-+\mathcal A_+ .
\]
Then \(\mathcal A^l=G S_l,\ S_l=S_l^{\rm t}\).
At \(l=h\) this is a weighted permutation since the
length-\(h\) histories and final states are bijective.
Extending by one letter on the right preserves
\(j_{w^*}\), so \(S_{l+1}=S_l\mathcal A\).
In particular \(S_h\) is an invertible symmetric
intertwiner for the **sum** of the branches.

## Two diagonal vectors give the trace

For \(p,q\ge h\) use \(\mathcal A^p\mathcal A^q\).
For symmetric matrices \(R,T\) in characteristic two,
\(\operatorname{tr}(RT)=\sum_i R_{ii}T_{ii}\).
Also \((GS_pG)_{yy}=\sum_xG_{xy}^2(S_p)_{xx}\).
Together these give
\[
 \operatorname{tr}(\mathcal A^{p+q})
    =\sum_{x,y}(S_p)_{xx}(S_q)_{yy}G_{xy}^2 .                   \tag{2}
\]
The diagonal condition is \(j_w=j_{w^*}\).
For \(h\le l\le2h\) the first and last \(h\) signs
cover the word, so the diagonal words are exactly
palindromes. For \(l>2h\) each additional nonpalindrome
cancels with its reversal at the same position.
For a palindrome ending at \(x\), \(u_w G_{xx}\)
is its **closed** weight, since it also ends at \(x\)
when started there.

For a one-coordinate reduction set
\[
 \lambda=(b(m+1))^{-1},\qquad X(x)=\lambda x/(1+Bx).
\]
The spin roots have \(a+b=-5,\ ab=10\), hence
\(2c^2-c+2=0\). Substitution gives
\[
 A-B^2=-4(8m^2+5m+1)/(m+1)^2=20\lambda^2,\qquad
 H(x,y)=(1+Bx)(1+By)(1+20X(x)X(y)).
\]
The coordinate map is an isometry of the two-adic
integers. The law
\[
 X\oplus Y=\frac{X+Y}{1-20XY}
\]
is an abelian group law by multiplication of the
projective units \(1+X\theta,\ \theta^2=-20\).
Doubling raises the valuation by one, so the image
of one generates the cyclic group modulo \(N\).
Write \(X_i=i\odot 1\) and \(i(x)\) for the unique
index with \(X_{i(x)}=X(x)\bmod N\). Taking a difference
in this group gives
\[
 G_{xy}^2=G_{xx}G_{yy}\,K_{i(x)-i(y)},\qquad
 K_i=[(1+20X_i^2)^{-2}]=Y^{F(i)}.                              \tag{3}
\]
Indeed \(1+20(X\ominus Y)^2=(1+20X^2)(1+20Y^2)/
(1+20XY)^2\). If \(L_l(i(x))=G_{xx}(S_l)_{xx}\),
the result is the cyclic convolution
\[
        \boxed{\operatorname{tr}(\mathcal A^{p+q})
                =\sum_{i,j} L_p(i)K_{i-j}L_q(j).}              \tag{4}
\]
The only input words in \(L_l\) are the closed
palindromes of length \(l\). Their weights include
the full unit eigenvalue adjustment at short lengths.

### A filter before the join

Take \(p\) even and \(q\) odd. At an even target
choose a minus center in the odd word, since only
plus weights have odd exponent. For a palindrome
\(w\) the exponent of \(u_w\) modulo four is
\[
 2[\,|w|\text{ even and the middle pair is minus}\,]
                         -\#\{\text{plus signs in }w\}\pmod4.
\]
Indeed start at zero, so each minus exponent contributes
two precisely when preceded by a minus, since the minus
map lands at an odd state and the plus map at an even
one. A plus contributes minus one modulo four since
\(b=1\bmod8\). Adjacent minus pairs cancel under
reflection apart from the possible middle pair, and
\(G_{0,j_{w^*}}\) has exponent divisible by four.
Every \(G_{xy}^2\) has exponent divisible by four.
Varying one free sign pair of the odd word toggles
the second bit. Thus for \(q\ge3\) half the remaining
pairs have the required residue modulo four. This
counts pairs before any cancellation of diagonal
multiplicities.

## Address classes and ranks

Use \(F(i)=-2\log_5(1+20X_i^2)\) as a two-adic
exponent before reduction. Since
\(X_i\pm X_j=X_{i\pm j}(1\mp20 X_i X_j)\), and
the logarithm to base five loses two valuation bits,
\[
 v_2(F(i)-F(j))=1+v_2(i-j)+v_2(i+j).                          \tag{5}
\]
The least index period is \(N/2\). Indeed a
shift by \(N/2\) preserves the exponent modulo \(D\),
whereas \(N/4\) fails at an odd index for \(h\ge4\)
and at zero for \(h=2,3\).

For two given closed labels with exponents \(u,v\)
set \(e=r-u-v\bmod D\) at target \(r\). The compatible
differences \(i-j\) have the following description.

* For \(e=0\), take multiples of \(2^{\lceil h/2\rceil}\).
* Otherwise require \(v_2(e)=1+2s\) for an integer
  \(s\ge0\). The odd quotient \(e/2^{1+2s}\) must
  be 3 for \(s=0\) and 5 otherwise, reduced modulo
  \(2^{\min(3,h-2s)}\). If this fails the set is empty.
* When \(h+1\le4+2s\) the whole set of inputs with
  valuation \(s\) works. Otherwise the solutions are
  two opposite classes modulo \(Q=2^{h-1-s}\).

To prove sufficiency, parametrize the inputs by
\(\pm2^s(1+4t)\). In the positive parameterization,
(5) shows that \(F(i)=F(2^s)+2^{4+2s}H_s(t)\)
for an isometry \(H_s\), onto by bijectivity at
every finite level. The first digits use
\(\log_5(21)=5\bmod8\) and, when \(s>0\),
\(\log(5)/4=-1\bmod8\) with
\((X_{2^s}/2^s)^2=1\bmod8\). Equation (5) also
gives uniqueness of the indicated lifted classes.
One can therefore use residue counts for each pair
of exponent bins without scanning all differences.

For fixed \(e\), the binary circulant matrix
\([F(i-j)=e]\) has rank
\[
 \begin{cases}
 0 & \text{empty},\\
 2^{\lceil h/2\rceil}&e=0,\\
 2^{s+1}&\text{whole valuation class},\\
 Q-2^{s+1}&\text{two opposite classes}.
 \end{cases}                                                   \tag{6}
\]
In \(\mathbb F_2[T]/(1+T)^N\) convolution by a word
of order \(b\) at one has rank \(N-b\). A residue
class modulo \(Q\) has order \(N-Q\) by the geometric
sum. Adding the opposite class adds the order of
\(1+T^{2i}\), namely \(2^{s+1}\), for a genuine
pair of classes. This proves (6). For \(h\ge4\)
the maximum is \(N/2-2\), attained at \(s=0\):
the whole-class and zero ranks are at most
\(2^{\lceil h/2\rceil}\). This is a statement about
arbitrary vectors at a fixed label pair. The two
actual input vectors in (4) are highly constrained.

## Exact finite-difference cost of the kernel

Let \(\Delta\) be forward difference in \(i\). Before
the precision cap the orders are
\[
 \begin{aligned}
 \min_i v_z\Delta^r K_i
 &=\begin{cases}
   0,2,8,8 & r=0,1,2,3\ \text{respectively},\\
   16\lceil(r-1)/4\rceil &r\ge4,
   \end{cases}\\
 v_z(\Delta^r K)_0&=2V(r),\\
 V(0)&=0,\qquad V(2s)=4V(s),\\
 V(1)&=1,\quad V(3)=4,\quad V(7)=16,\\
 V(r)&=2(r+2^{v_2(r+1)}-3)\quad
                (r>0\ \text{odd},\ r\notin\{1,3,7\}).
 \end{aligned}                                                 \tag{7}
\]
At finite width take the minimum of each valuation
and \(D\).

By (5) the map \(i^2\mapsto F(i)/2\) is an isometry
on the squares. It extends to an isometry of the
binary tree by matching the unoccupied children of
each prefix. A binary isometry maps bit \(j\) to
that bit plus a function of the lower bits. By Lucas,
the Mahler function \(f_k(x)=\binom{x}{k}\bmod2\) is the
product of bits specified by the mask \(k\). Substitution
therefore replaces \(f_k\) by itself plus lower-index
terms. In any fixed finite linear combination of
evaluations, the first surviving Mahler index is
preserved. Thus it suffices to compute orders for
\(Y^{i^2}\) and double them by Frobenius.

For the minimum over origins find the highest Mahler
index of \(g_j(i)=f_j(i^2)\), since
\(\Delta^r f_k=f_{k-r}\) for \(k\ge r\) and zero
otherwise. At even inputs \(i=2t\) this is zero unless
\(4\mid j\), then \(g_{j/4}(t)\). At odd inputs
\(i=2t+1\) it is zero unless \(j=0,1\bmod8\), then
\(f_{\lfloor j/8\rfloor}(t(t+1)/2)\).
The bit of index \(b\) of the triangular number
depends on bits through \(b+1\) of \(t\), with that
top bit entering additively. This follows by shifting
\(t\) by \(2^{b+1}\). Hence \(f_m(t(t+1)/2)\) has
Mahler degree \(2m\). Combining two parity pieces
of degrees at most \(d\) gives degree at most \(2d+1\),
with equality if only one has degree \(d\).

Now \(g_0,g_1,g_4\) have degrees \(0,1,3\).
Inductively every \(g_j,\ j\ge2\) has degree less
than \(j\), counting zero as degree \(-\infty\).
For \(m\ge1\), at indices \(8m,8m+1\) the degree
is exactly \(4m+1\), since the even piece has lower
degree. At \(8m+4\) it is at most \(4m+1\), and the
remaining residues vanish. The first index of degree
at least \(r\) proves the first line of (7).

For the specific origin zero put \(T(i)=i(i+1)/2\).
The triangular-number difference of order \(s\) at
zero has valuation
\[
 J(s)=v_z(\Delta^s Y^{T(i)})_{i=0}
     =(s+2^k-1)/2,\qquad k=v_2(s+1).
\]
Write \(s=2^k-1+2^{k+1}m\). Its binary submasks are
\(i=u+2^{k+1}t,\ 0\le u<2^k,\ t\subseteq m\).
Then
\[
 T(i)=T(u)+2^k t(2u+1+2^{k+1}t).
\]
The map of \(t\) multiplying \(2^k\) is an isometry.
The sum over its submasks, before multiplying by
\(Y^{T(u)}\), therefore starts at \(z^{2^k m}\)
with the next possible term at least \(2^k\) digits
later. The values \(T(u)\) permute the residues
modulo \(2^k\), since only one of \(u-v,u+v+1\)
is even, and for distinct \(u,v\) neither can supply
\(k+1\) factors of two. Thus summing over \(u\)
adds precisely \(2^k-1\) to the order. This proves
the formula for \(J(s)\).

Finally take \(V(r)=v_z(\Delta^r Y^{i^2})_{i=0}\).
Even submasks give the recursion at \(2s\). At
\(2s+1\) the even and odd submasks contribute with
orders \(4V(s)\) and \(8J(s)\). At \(s=0\) the
two constants cancel once, and at \(s=1,3\) the
even part wins. At \(s=2\) the odd part wins, as
it does for \(s\ge4\), since
\[
 V(s)\ge8\lceil(s-1)/4\rceil>s+2^{v_2(s+1)}-1 .
\]
For \(s=3\bmod4\) use \(2^{v_2(s+1)}\le s+1\);
in the other classes it is at most two. This proves
the remaining lines of (7).

For \(r=2^a u>0\) with \(u\) odd put \(t=h-2a\).
The surviving indices are given by \(V(u)<2^t\).
For \(t\ge4\) the odd values are exactly
\(1\le u\le2^{t-1}-3\). Indeed for odd \(u\) other
than the special cases the test rounds \(u+1\)
up by its least set bit and requires the result
to be at most \(2^{t-1}\), because that sum is
divisible by four. Every positive even number below
this power of two rounds to at most that power.
At \(t=3\) take \(1,3\), at \(t=1,2\) only one,
and at \(t\le0\) none. Including the constant,
the number of nonzero coefficients is \(N/3+O(h)\).

## Replay and production price

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmgram.py
~~~

The [replay](quadratic_line_radius_strip_singular_grid_cmgram.py)
passed 43,680 single-letter intertwinings, 65,520
word-source tests, 21,840 kernel identities and as
many pair valuations. Using the forward endpoint in
place of the reverse one failed 57,902 comparisons.
All 2,016 trace slots at depths two through seven
agreed with independent cone walks, 1,536 in the two
larger depths. Freezing the kernel changed 856 slots,
and dropping one more coordinate bit changed 936.
The long diagonal check included 1,008 paired
nonpalindromes among 2,520 words.

At depths two through nine, 1,020 difference orders
at zero and their minima over origins matched, as
did 256 triangular differences and 2,040 binary
circulant ranks including empty fibers. The nonzero
Mahler counts were \(2,4,5,11,20,42,83,169\);
the maximum ranks were \(2,4,6,14,30,62,126,254\).
Origin zero missed the minimum on 281 nonvanishing
difference levels. A second researcher independently
checked the form and reversal and supplied the cyclic
parameterization and difference formulas. The first
replay used .25 M4 CPU seconds and .27 wall, the
extended run .33 CPU and .34 wall. Total **.58 M4 CPU
seconds**, .61 summed wall, peak RSS 19,922,944 bytes.

At [lag 22](quadratic_line_radius_strip_singular_grid_cmlength.md)
take \(h=166490621,\ p=166490646,\ q=166490647\).
Each side of (4) has \(2^{83245323}\) distinct
positions after fixing the odd center to minus.
The suffix of length \(h\) identifies the palindrome.
The two-bit filter still leaves \(2^{166490645}\)
pairs for an explicit join. The maximum binary
rank at one fixed exponent difference is
\(2^{166490620}-2\). Even the nonzero Mahler table
alone exceeds the \(2^{61}\)-bit budget. These price
specific representations. The computation of a single
address on the two structured palindrome sets could
avoid them. One next test is whether the two endpoint
labels constrain the cyclic difference within each
fiber enough to sum (4) without listing the positions.
No new candidate labels or production search work
were used.

