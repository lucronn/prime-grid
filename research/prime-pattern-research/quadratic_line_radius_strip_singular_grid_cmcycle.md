# A cyclic transfer for one signed coefficient

## Protocol · 2026-12-19

Use the [binary tree at five](quadratic_line_radius_strip_singular_grid_cmfivebranch.md).
Instead of forcing its initial and final vectors to agree,
try the trace of every matrix word at **twice the height
plus one**. A pilot through length nine found the trace plus
two to the length was a square when the number of plus signs
was even and five times a square otherwise. A second researcher
suggested inserting the minus letter as a central marker. Check
whether the ordinary trace alone, modulo the required depth,
can encode every desired parity at once. Prove the result by
reversal, including the signed square-root convention. Compare
to integer representations and divisor counts on the actual
addresses. Test putting the wrong central letter back, changing
a sign and one bit too little precision. Check examples against
the full matrix product on all words through length eleven.

Next realize the cyclic formula on the two-adic norm cone.
The projective slope should evolve by exactly one contracting
bit per sign. Normalize its scalar by a ratio evaluated at
the two ends of an edge. Aim for \(2^h\) states at address
resolution \(2^{h+2}\) and prove the limitation of further
such normalizations using small cycles or pairs of words.
Compare every output to the original noncyclic recurrence
through \(h=4\), then \(5,6,7\). Check earlier small odd
lengths only when the trace eigenvalue argument applies.

Finally price a characteristic-polynomial shortcut. Use a
basis of indicators at successive binary depths. Predict that
any cycle of basis entries incurs at least half the sum of
the weight costs of its levels. This would bound the degree
of the required determinant by order \(2^{h/2}\), improving
on the number of states for high powers. Check determinants
at small depths and sufficient precision to detect cancellation.
Test whether a much stronger truncation is visible. Only the
target scalar matters. A large state count by itself gives
no general complexity bound. No target powers, accelerator,
cloud, model fitting or prime search.

## From an open path to a cyclic trace

Use the normalized [tree](quadratic_line_radius_strip_singular_grid_cmfivebranch.md)
with seed \(p=(-1,-1,1)^t\), letter matrices \(M_e\) and norm \(Q\).
Put
\[
 M_e=\begin{pmatrix}0&e&0\\-2e&2e&-1\\-6e&2e&1\end{pmatrix},
 \quad Q=\begin{pmatrix}12&-4&0\\-4&3&0\\0&0&1\end{pmatrix},
 \quad B=\begin{pmatrix}8&4&4\\4&-3&-3\\4&-3&1\end{pmatrix}.
\]
Write \(P\) for an ordered matrix word, \(n=2k+1\) and
\(w=1\bmod4\). The desired parity of visits to \(x=w\bmod2^{h+2}\)
at height \(k\) equals
\[
 \boxed{\quad\sum_{|P|=n}[\operatorname{tr}P+2^n=w^2\bmod2^{h+3}]
                     \pmod2 .\quad}                             \tag{1}
\]
By the [norm identity](quadratic_line_radius_strip_singular_grid_cmappell.md)
this is exactly the five-selected sum of ordinary marks.
For \(x=1\bmod8\) it is the single-numerator answer in
the scheduled search. Word multiplicities are retained
even when different words produce the same matrix.

Here is a direct proof, including an independent researcher's
extension to the other letter. Write \(A^*=B^{-1}A^t B\),
\(T=Q^{-1}B\), and \(\ell=(4,-3,-1)\). Direct multiplication
gives \(2Q-B=\ell^t\ell,\ T^2=4I,\ \operatorname{tr}T=2\),
\(M_e^*=M_e,\ M_e^t Q M_e=4Q\) and \(\det M_e=8\). Put
\[
 \begin{array}{c|c|c|c}
 e & p_e^t & b_e & d_e\\ \hline
 - & (-1,-1,1)&(2,1,0)&1\\
 + & (1,3,5)&(-2,1,0)&5 .
 \end{array}
\]
Then \(M_e=T+p_e b_e,\ Bp_e=-4d_e b_e^t\)
and \(p_e^t Qp_e=8d_e\). Reversal takes \(P\) to \(P^*\),
preserving the trace. Nonpalindromes cancel in pairs.
For a surviving word \(A M_e A^*\) with \(|A|=k\),
use \(A T A^*=4^k T\), which follows from the norm.
The rank-one term contributes
\(- (A p_e)^t B(A p_e)/(4d_e)\). Consequently
\[
       \operatorname{tr}(A M_e A^*)+2^{2k+1}
                     =(\ell A p_e)^2/(4d_e).
\]
Both \(\ell p_e/2\) are odd and \(\ell M_f/2\) is
exactly the last row of \(M_{-f}\). For a nonempty \(A\)
this changes just its leftmost sign. All output \(x\)'s
are odd in both trees. Thus the central plus contributes
five times an odd square by integrality, excluded modulo
eight. The minus contributes exactly the multiset of
\(x^2\)'s, including \(k=0\). For normalized \(x,w\)
the factor \(x+w\) has valuation one. This proves (1)
with the extra bit of resolution.

### Why simple reversal of the original word is different

The input \(p\) has norm eight while \(c=(0,-1,1)^t\)
has norm four and \(Bc=4e_3\). Reversal of an open word
therefore interchanges distinct boundary vectors. No
rational word sends one to the ray of the other because
its norm multiplier is a square. Even the proposed bound
of one extra bit of projective agreement per letter fails.
For two words of equal length \(m\), all final \(x\)'s
are odd, so proportionality modulo \(2^j\) gives an odd
scale. The norm difference has valuation \(2m+2\), but
proportionality forces divisibility by \(2^{j+1}\)
for \(j\ge1\). Thus \(j\le2m+1\).

The sharp examples come from a second researcher. With
\(v=(-2,1,-1)^t\), \((M_-p)\times(M_+c)=4v\).
The cofactor map on a cross product is
\[
 \Phi_e(a,b,c')=(4ea+8eb+8c',-ea-6c',-ea+2c').
\]
Since \(\Phi_-v=4v,\ \Phi_+v=(-8,8,0)^t\),
applying \(m-2\) common minus letters then a plus
attains \(2m+1\) for \(m\ge2\). At \(m=1\) use
\(M_+p,M_-c\). The valuation of the cross product
is the projective precision because the last coordinates
are units. This concerns endpoint padding only.

## The closed transfer on \(2^h\) states

On the two-adic isotropic cone take the vector \((r,s,1)^t\)
with \(r\) odd, \(s=-1\bmod4\). For every \(r\) there
is a unique \(s=s(r)\) solving
\[
                 12r^2-8rs+3s^2+1=0.
\]
The equation holds modulo eight initially. Adding \(2^j\)
to \(s\) toggles precisely the next bit at \(j+1\)
for \(j\ge2\). Each sign sends this vector to a scalar
times another vector on the cone, with
\[
    \lambda_e(r)=1+2e(s-3r),\qquad
    \phi_e(r)=e s/\lambda_e(r).
\]
Indeed the second normalized coordinate remains minus
one modulo four. For \(v_2(r-r')=l\ge1\), subtraction
of the equations for \(s,s'\) gives
\(v_2(s-s')\ge l+2\), since \(8s'-12(r+r')\)
is divisible by eight and \(3(s+s')-8r\) has valuation
one. Both \(\lambda_e\) and \(\phi_e\) therefore change
at valuation exactly \(l+1\).

Every word has a unique fixed slope by contraction.
The product \(\Lambda\) of the scalars on the cycle
is a unit eigenvalue of \(P\). The norm and determinant
give the other two eigenvalues \(2^n,4^n/\Lambda\),
since the spectrum is invariant under \(\lambda\mapsto
4^n/\lambda\). Hence
\[
       \operatorname{tr}P+2^n=f_n(\Lambda),\qquad
       f_n(y)=y+2^{n+1}+4^n/y.                               \tag{2}
\]
On units \(f_n(y)-f_n(y')=(y-y')(1-4^n/(yy'))\).
It is bijective on the finite units and preserves the
class modulo four. For \(n\ge h+2\), including the target,
\(f_n\) is the identity modulo \(2^{h+3}\).

Set \(\eta(r)=\lambda_+(r)\) and use edge weights
\[
           w_e(r)=\lambda_e(r)\eta(\phi_e(r))/\eta(r).
\]
The ratio telescopes on closed walks. The plus weight
is \(\eta(\phi_+(r))\), which is five modulo eight
and changes at valuation exactly \(l+2\). The minus
weight is \((2/\eta(r)-1)\eta(\phi_-(r))\), one modulo
eight. Both factors change at valuation \(l+2\), giving
cancellation there and valuation at least \(l+3\).
Thus both weights modulo \(2^{h+3}\) depend only on
\(r\bmod 2^{h+1}\).

Use the state \(x=(r-1)/2\bmod 2^h\) in the remainder
of the transfer calculation. This coordinate is separate
from the original signed output. Put
\(\psi_e(x)=(\phi_e(1+2x)-1)/2\).
Write \(D=2^{h+1}\) and take coefficients in the binary
group ring of units one modulo four at precision \(h+3\).
It is \(\mathbb F_2[z]/z^D\) with \([5]=1+z\),
since \(v_2(5^{2^i}-1)=i+2\). Define
\[
               (\mathcal A f)(x)=\sum_e [w_e(1+2x)]f(\psi_e(x)).
\]
Each word has exactly one closed walk with its given
starting time, by the fixed-slope argument also modulo
\(2^h\). The coefficient of \([f_n^{-1}(w^2)]\) in
\(\operatorname{tr}\mathcal A^n\) gives (1).
At \(h\ge1\) states separated by \(2^{h-1}\) lead
to the same destination for each fixed sign. Their
plus weights differ by a factor \(1+2^{h+2}\), while
their minus weights agree. A further change by ratios
of vertex units multiplies both comparisons by the
same factor. It cannot delete that last input bit
from both edge labels.

## Independent two-dimensional representation

An independent researcher found a two-letter spin
representation. The following intertwiner gives a direct
check. Choose \(a^2+5a+10=0,\ a=2\bmod8\) in the two-adic
integers and \(b=-5-a\). The root lifts uniquely by its
odd derivative. Put
\[
 A_-=\begin{pmatrix}0&-2\\1&-1\end{pmatrix},\qquad
 A_+=\begin{pmatrix}a&-a\\0&b\end{pmatrix},\qquad
 J=\begin{pmatrix}
 -1&2a+6&-a-2\\
 a+2&2a+8&-3a-6\\
 a&-2a&-a-10
 \end{pmatrix}.
\]
Let \(S(V)\) act on the column \((X^2,XY,Y^2)^t\)
by substituting \(V(X,Y)^t\). Direct reduction using
\(a^2=-5a-10\) gives \(\det J=-80\) and
\(d_e M_e J=J S(A_e)\). For a word \(P\) containing
\(m\) plus signs let \(V\) be the corresponding product
of the \(A_e\)'s. Since \(\det V=2^n5^m\) and
\(\operatorname{tr}S(V)=(\operatorname{tr}V)^2-\det V\),
\[
                 \operatorname{tr}P+2^n=(\operatorname{tr}V)^2/5^m.
\]
This proves the pilot for all words. In fact
\(A_-^2=-A_--2I,\ A_+^2=-5A_+-10I\) and
\(A_-A_++A_+A_-=-A_+-5A_-\). These reductions
give integer traces on all words from the traces
of \(I,A_-,A_+,A_-A_+\), namely \(2,-1,-5,5\).
Integrality of the quotient then forces the stated
square or five times square, odd by reduction of the
original triangular matrices modulo two.

With slope vector \((2+4x,1)^t\), \(c=a/b=2\bmod8\),
the new destinations and weights are
\[
 \begin{array}{c|cc}
 &\text{destination}&\text{weight}\\ \hline
 -&-(1+2x)/(1+4x)&(1+4x)^2\\
 +&(c-2)/4+cx& b^2/5 .
 \end{array}
\]
Each destination contracts by exactly one bit. The
weights are squared scaling factors divided by \(d_e\).
The product on the unique closed path is again \(\Lambda\),
by the symmetric square identity and uniqueness of the
unit eigenvalue. This gives (2) with only one nonconstant
edge weight. The two finite transfers have the same
power traces. The determinant proof below uses the
first transfer directly.

## Exact characteristic polynomial degree

Write \(C_j=[t^j]\det(I+t\mathcal A)\) in the group ring.
The pilot through \(h=7\) suggested a sharper assertion
than the level bound in the protocol. With the order
of zero taken as \(D\), the exact formula is
\[
 \boxed{\quad v_z(C_j)=\min(D,\lceil j^2/2\rceil),
                     \qquad 0\le j\le 2^h .\quad}             \tag{3}
\]

Use the binary Mahler basis \(f_i(x)=\binom xi\bmod2\),
\(0\le i<2^h\). By Lucas's theorem these are precisely the
squarefree monomials in the input bits, with bit \(l\)
of weight \(2^l\). Each basis element has weight \(i\).
An isometry of two-adic integers writes bit \(l\) as
the input bit plus a function of strictly lower bits.
This follows by comparing the two lifts of any residue
modulo \(2^l\). A strict contraction omits that input
bit. Therefore \(f_i\) composed with an isometry
has top monomial \(f_i\). For a strict contraction
and \(i>0\) all its weights are smaller.

Put \(\epsilon_+=1,\ \epsilon_-=0\). The estimates
above show
\[
          \psi_e(x)=2g_e(x)+\epsilon_e,\qquad
          \log_5 w_e(1+2x)=2l_e(x)+\epsilon_e .
\]
Here \(\log_5\) is the compatible discrete exponent
in the cyclic unit groups. Both \(g_e\)'s and \(l_+\)
are isometries and \(l_-\) is a strict contraction.
On \(f_{2j}\) both branches give \(f_j(g_e)\).
On \(f_{2j+1}\) only the plus branch contributes.
Each weight equals
\[
               (1+z)^{\epsilon_e}\sum_{a\ge0}z^{2a}f_a(l_e).
\]
The product \(f_a(l_e)f_j(g_e)\) has weight at most
\(a+j\). For the plus branch the coefficient at that
weight is one precisely when \(a\) and \(j\) have
disjoint bits, equivalently \(\binom{a+j}j=1\bmod2\).
For the minus branch equality requires \(a=0\).
This argument takes place on the finite set of states,
with representatives \(0,\ldots,2^h-1\).

Let \(A_{ij}\) be the matrix in this basis. Formally
scale it to \(B'_{ij}=z^{2\lfloor j/2\rfloor-2i}A_{ij}\).
Use the unique polynomial representatives of degree
below \(D\) before dividing. The weight bound ensures
no negative powers remain. All required leading terms
are within the precision because \(2i+1<D\).
With \(P_j=(\binom ij\bmod2)_i\) and coordinate columns
\(e_j\), the columns of \(B'\) modulo \(z^2\) are
\[
        B'_{2j}=e_j+(1+z)P_j,\qquad B'_{2j+1}=(1+z)P_j .
\]
A principal minor on index set \(I\) of the original
matrix now costs \(z^{\sum_{j\in I}2\lceil j/2\rceil}\)
times the corresponding scaled determinant. The costs
of successive indices are \(0,2,2,4,4,\ldots\).

* For size \(2r+1\) the unique cheapest set is
  \(0,\ldots,2r\), with cost exponent \(2r(r+1)\).
  Pair the first \(2r\) columns by addition to expose
  \(e_0,\ldots,e_{r-1}\). On the last \(r+1\) rows
  the remaining columns are \((1+z)P_0,\ldots,(1+z)P_{r-1}\)
  and \(e_r+(1+z)P_r\). Both choices in the last column
  have Pascal determinant one after removing scalar
  factors. Indeed the first \(l\) Pascal columns on
  any \(l\) consecutive rows have determinant one by
  row differencing. Thus the scaled result is
  \(z(1+z)^r\bmod z^2\).
* For size \(2r\) the first \(2r\) indices give cost
  exponent \(2r^2\) and scaled determinant \((1+z)^r\)
  modulo \(z^2\) by the same pairing. If available,
  the only tied set replaces \(2r-1\) by \(2r\).
  Its constant determinant vanishes. The left null
  vector has entries \(\binom{r-1}{i-r+1}\) on
  \(r-1\le i\le2r-2\), zero elsewhere. Its inner
  products with \(P_j\) are the coefficients of
  \(t^{r-1}(1+t)^{r-1}\), by summing \((1+t)^i\).
  They vanish below \(r-1\), and at \(r-1,r\)
  they equal the entries of the vector itself,
  annihilating the last two even columns at \(z=0\).
  This null-vector argument was supplied in independent
  review. A single row need not vanish.

All other minor costs are higher by at least two.
Summing the principal minors proves (3), including
truncation. The exact degree is
\(\min(2^h,\lfloor\sqrt{2D-2}\rfloor)\).

## What the shortcut saves

With \(C(t)=\sum_j C_j t^j\), the identity
\[
           \sum_{n\ge1}t^n\operatorname{tr}(\mathcal A^n)
                            =t C'(t)/C(t)
\]
holds by differentiating the determinant in characteristic
two. Once the coefficients are available this gives
a recurrence of order at most \(2\sqrt{2^h}\) over
the group ring, in place of the \(2^h\)-state degree
bound. The denominator may admit further cancellation.
At the production root \(h=K-a-3\), however, even
\(n=332192845\) is far below the truncation point.
The last determinant coefficient used at that order
has exact valuation **55,176,043,134,597,013**.
Its leading monomial alone does not give a specified
group coordinate. Dense group-ring materialization
would still exceed \(2^{61}\) bits. These results
give an exact formula and an obstruction to a particular
truncation, with no measured production speedup.

A next test is direct scalar extraction from the
two-coordinate transfer. The affine plus branch
has constant weight, so an entire run can be summed or
iterated before treating the fractional linear branch.
The test must recover the requested signed coefficient
including the contribution of long runs and price the
number of paths or determinant rows it visits.

## Checks and cost

The [replay](quadratic_line_radius_strip_singular_grid_cmcycle.py)
checked all 2,730 words at odd lengths through eleven,
including 126 palindromes. Leaving out the small-length
correction in (2) changed 42 traces. The first graph
gave all 263 predicted determinant orders, including
the zeros, by formal Schur complements over the binary
group ring. Its degrees at depths zero through seven
were \(1,2,3,5,7,11,15,22\). Direct closed walks in
the second representation reproduced all 200 traces
through length 25 without using the determinant.
The noncyclic tree and the divisor sieve on 11,584
labels agreed. There were 6,951 selected labels,
1,599 primes and 164 composite marks. All 3,315
address comparisons passed, with 904 odd answers.
The wrong square class changed 960, changing the
root by two changed 1,010, and removing the highest
trace bit changed 903.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmcycle.py
~~~

A first trial intertwiner used the wrong sign on its
first row. Testing both matrix equations caught it.
The corrected \(J\) above passed both identities.
The word pilots cost .11 M4 CPU seconds, the determinant
pilot 2.69, the initial full comparison 2.86, the
intertwiner probes .11 and the independent two-coordinate
replay 2.99. Total **8.76 M4 CPU seconds**, 9.06 summed
wall, peak RSS 20,496,384 bytes. No production powers,
prime ranking, accelerator or cloud.
