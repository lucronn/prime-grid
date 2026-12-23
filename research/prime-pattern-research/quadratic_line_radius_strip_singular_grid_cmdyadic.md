# The theta mask on the ordinary elliptic tower

## Protocol · 2026-12-19

For the [ordinary mark](quadratic_line_radius_strip_singular_grid_cmordinary.md)
with \(M=2^h\), define
\[
       R_{h,w}(t)=P_{h,w}(t)/L(t),\quad
       P_{h,w}=\sum_{y=w\bmod4M}t^{(y^2-1)/8},\qquad
       L=\sum_{a\ge0}t^{a(a+1)/2}.
\]
Use all \(w=1\bmod4\) modulo \(4M\), including residues
with a nonzero shift. Predict that the ratio of a child to
its parent is \(s_{h+2}^{2^{h-1}}\) on the
[ordinary elliptic tower](quadratic_line_radius_strip_singular_grid_tracewitt.md)
with \(A=X=\Delta(t)\). Prove the corresponding sibling
product identity by pairing the two square coordinates.
Test the Artin–Schreier formula with both roots at every
node, and require errors when the opposite parent is
replaced by the same parent inside the product. Test the
normal basis and the derivative selecting the odd part.
Check the result on the actual unmodified mark via the
Lambert series, including all square contents.

For \(U\) extracting even coefficients ask whether
\(U^n R_{h,w}\) stabilizes after \(O(h)\) steps. Probe
small depths with exact binary words, comparing first
differences and keeping all shifts. Try to prove a
stabilization or anti-stabilization bound on the tower,
including the projection onto one target coefficient.
Use depths 1–3 then 4–6, with separate limits if the
power-of-two sections become costly. Reject each
identity at the first failed comparison. No production
powers, fitting, accelerator or cloud.

### Follow-up on the transient

The unrestricted probe at 65,536 coefficients gave
apparent first stable layers 0, 3, 5 and 13 at depths
1–4. A second pilot used multiplicative addressing and
the quotient \(C=F(X,z)/F(X^2,z)\) below. The corrected
even section differences at \(z\)-weight four or later
suggested a unique leading term. Seek the sharp equality
\(U^{M-3}R_{h,w}+U^{M-4}R_{h,w}=X\) for \(h\ge3\),
with stability thereafter. Check all residues in the
explicit transfer at depths through four and independently
check the early sections with the triangular series.

For \(Y=\Delta(t^5),\ D=X+Y\), use the fifth-degree
modular equation to predict final nonzero sections of
\(D R_{h,w}\) at \(2M-2\) for even \(h\), \(2M-3\) for
odd \(h\). Test this on the same transfer and compare
with \(Y R_{h,w}\). Keep the smallest cases separate.
Use every \(w\) and an independent direct check from the
unweighted mark on odd heights 7, 9 then 11. Compare
the wrong sibling rule and a prematurely fixed section.
Count actual errors. No fitted ranking is involved.

### Refinement after the first transfer check

For \(n=2k\) let \(W_k\) collect
\([t^{2^n}]D R_{h,w}\) at every multiplicative address.
The transfer below predicts the Fibonacci leading bit
also obtained by the [five-witness calculation](quadratic_line_radius_strip_singular_grid_cmappell.md).
A six-weight pilot suggested the first nonzero term
is exactly \(k+\delta_k\), where \(\delta_k\) is 1 at
\(k=1,7\bmod12\), 3 at \(4\bmod12\), 2 at \(10\bmod12\)
and zero otherwise. Prove the finite truncation, test
its claimed cycle and verify the orders independently
by counting ordinary marks for \(k=1,\ldots,10\).
Reject any missed term, including a cancellation to
higher order. Use precision 16 for the last control.

## An exact mask in a tower of quadratic extensions

Use \(X=\Delta(t)=\sum_{a>0\ {\rm odd}} t^{a^2}\).
The powers of \(t\) below are formal. For \(h\ge1\)
let \(R\) denote one mask, \(R'\) its sibling at
\(w+2^{h+1}\), and \(B=R+R'\) their parent. Let \(B'\)
be the other child of their grandparent, the mask at
depth \(h-1\) with residue \(w+2^h\). At \(h=1\)
use \(B=B'=1\). Then
\[
                         RR'=X^{4^{h-1}}(B')^2 .             \tag{1}
\]
In fact, put \(\Theta_w(q)=\sum_{a=w\bmod2^{h+2}}q^{a^2}\).
Then \(R(q^8)=\Theta_w(q)/\Delta(q)\). To multiply
two sibling theta series write \(a=c+e,\ b=c-e\).
The necessary classes are \(c=w+2^h\bmod2^{h+1}\)
and \(e=2^h\bmod2^{h+1}\). For each such \(c\) and
each absolute value of \(e\), exactly one sign of \(e\)
puts \(a\) in the specified child. The exponent is
\(2c^2+2e^2\). This gives the square of the other
parent theta times \(\Delta(q)^{2^{2h+1}}\), proving
(1) after division. At \(h=1\) summing the opposite
odd class modulo four gives the same \(\Delta(q)\).

Use the [ordinary tower](quadratic_line_radius_strip_singular_grid_tracewitt.md)
over \(\mathbb F_2(X)\) with
\[
 u_1=0,\quad u_2=X,\quad f_j=u_j+u_{j-1}=X^{2^{j-1}}/u_j,
 \qquad s_{j+1}^2+s_{j+1}=f_j,\qquad
 u_{j+1}=u_j s_{j+1}^2 .
\]
At depth \(i\) take \(s_{i+2}(0)=1\) precisely if the
representative of least absolute value in the parent
belongs to the selected child. Then
\[
         \boxed{\displaystyle R_{h,w}=\prod_{i=1}^h
                                  s_{i+2}^{\,2^{i-1}}.}      \tag{2}
\]
Indeed \(R/B\) solves \(v^2+v=X^{4^{h-1}}(B'/B)^2\).
At depth one this gives \(s_3\). At all later depths
induction gives \(B'/B=((1+s_{h+1})/s_{h+1})^{2^{h-2}}\).
The unsquared ratio \((1+s_{h+1})/s_{h+1}\) equals
\(X^{2^{h-1}}/u_{h+1}\). The right side of the equation
for \(v\) is therefore \(f_{h+1}^{2^{h-1}}\).
The constant term, determined by the least shift of
each theta series, fixes the root.

The labels in (2) are multiplicative Galois labels.
To see this on the Tate curve of parameter \(t\), use
the compatible generators represented by \(t^{w/2^j}\).
The abscissa to the power \(2^j\) is
\[
      u_j(w)=\sum_{\ell>0,\ \ell=\pm w\bmod2^j}
                       \frac{t^\ell}{(1+t^\ell)^2},\quad j\ge2.
\]
This follows from the Tate abscissa series by pairing
the negative exponents after raising to \(2^j\).
The term with multiplier two vanishes. The ordinary
Tate equation reduces to \(y^2+xy=x^3+a_4x+a_6\), and
a translation of \(y\) by \(a_4\) keeps the abscissa
and puts the right side in the form \(x^3+X\), since
\(j^{-1}=X\). The least exponent of \(u_j(w)\) is
the least absolute representative modulo \(2^j\).
Therefore \(s_{j+1}^2=u_{j+1}/u_j\) has exactly the
constant term just used. Multiplication by a unit \(g\)
one modulo four now sends each branch \(w\) to \(gw\).
The tower proof gives the entire cyclic group of size
\(M=2^h\).

## A finite transition over the binary field

Write \([5]=1+z\) in the group ring modulo \(z^M\)
and put
\[
 F=\sum_{\substack{w\bmod4M\\w=1\bmod4}}[w]R_{h,w},\qquad
 C(X,z)=\frac{F(X,z)}{F(X^2,z)}=\sum_{b\ge0}z^b C_b(X).
\]
Here the notation for the sum means all \(M\) residues
one modulo four. The denominator squares the coefficient
series only, holding \(z\) fixed. Both words have
augmentation one. The conjugates of any one \(R_{h,w}\)
form a normal basis, since the matrix of their conjugates
is group convolution by a unit up to a permutation.
The words are compatible as \(h\) increases, since
siblings add. The quotient is invariant under the Galois
group, which multiplies both numerator and denominator
by the same \([g]^{-1}\).

In particular the \(C_b\) are polynomials over the binary
field. The generators are integral at finite \(X\), and
inversion of a series with constant term one in \(z\)
uses only additions and multiplications. To bound the
degrees use pole orders normalized by the pole of \(X\).
At stage \(i\), the pole of \(s_{i+2}\) has order \(2^{i-2}\)
by the tower calculation. Hence (2) gives a pole of order
\((4^h-1)/6\). For the coefficient \(F_b=[z^b]F\),
\(b>0\), use the smallest level \(2^h>b\), giving
pole order at most \(2b^2/3\). Recursion on
\(F=C F(X^2,z)\) gives
\[
                 C_0=1,\quad C_b(0)=0,\quad
                 \deg_X C_b\le 4b^2/3 \quad (b>0).        \tag{3}
\]
The induction uses \(a^2+(b-a)^2\le b^2\).
In particular the full first sixteen entries are
determined by the first 300 positive coefficients of
the theta series, since \(X=t+O(t^9)\). The initial
polynomials through \(b=5\) are
\[
  1,\quad X,\quad X+X^4,\quad X+X^3+X^4+X^5,\quad
                 X^3+X^{16},\quad X^7+X^{17}.             \tag{4}
\]

For \(U\) retaining even powers of \(t\) and halving
exponents, \(U\) has the same action in coordinate \(X\)
because \(X\) has only odd powers. Therefore with
\(\mathcal T(H)=U(CH)\) one has
\[
                 U^n(HF)=F\,\mathcal T^n(H) .              \tag{5}
\]
The identity uses \(U(F(X^2,z)J)=F(X,z)U(J)\).
The arguments below work modulo every \(z^M\).

### Exact stabilization of the unweighted mask

Let \(\lambda(i)=\lfloor\log_2 i\rfloor\) for \(i>0\).
Give \(z^a X^i\) weight \(a-\lambda(i)\).
Every transition on positive powers increases the weight
by at least one. Indeed a term \(X^j\) in \(C_b\) gives
index \((i+j)/2\) if integral. At \(b=0\) this halves \(i\).
For \(b>0\) use \(i+j<2^{\lambda(i)+b+1}\) from (3),
since \(2+4b^2/3\le2^{b+1}\). From \(i=1\) the only
transition giving equality in the weight gain is
\(b=1,j=1\), preserving the index. For \(2\le b\le5\)
use (4) and odd \(j\). For \(b\ge6\) use \(1+4b^2/3<2^b\).

Now \(E_n=\mathcal T^n(1+\mathcal T(1))\) contains only
positive powers. The first sixteen polynomials give a
short finite certificate. Compute \(E_0\) by dropping
the odd powers of \(C_b\), halving the even exponents
and removing the constant one. Apply the transition four
times, discarding only \(z^{16}\) and higher. The first
three triples (weight, \(a,i\)) for \(E_4\) are
\((7,7,1),(8,9,3),(8,11,9)\). For \(a\ge16\) the
degree bound \(4a^2/3\) persists under the transition
by (3), so all those terms have weight at least eight.
Thus for \(n\ge4\) the unique lowest weight term in
\(E_n\) is \(z^{n+3}X\). For \(h\ge3\), taking the
last surviving difference in (5) yields, for **each** \(w\),
\[
     U^{M-4}R_{h,w}+U^{M-3}R_{h,w}=X,\qquad
                    U^{M-3}R_{h,w}=U^{M-2}R_{h,w}.
\]
Indeed \(z^{M-1}=\sum_w[w]\), and multiplication by
\(F\) leaves that element unchanged. Even the sequence
of bits \([t^{2^n}]R_{h,w}\) has exact transient \(M-3\),
because the coefficient of \(t\) in \(X\) is one.
The same weight argument starting from \(H=X\) gives
\(U^{M-1}(X R_{h,w})=X\) and \(U^M(X R_{h,w})=0\).

## The five-witness answer at a single address

Put \(Y=\Delta(t^5)\) and \(D=X+Y\). The binary modular
equation \(D^6=XY\) permits the parameter \(u\) with
\[
              X=u^5(1+u),\quad D=u(1+u),\quad
              Y=u(1+u)^5,\quad u(0)=1.
\]
Indeed the first equation has a unique formal solution
at one. The expression for \(Y\) then solves the modular
equation and is the branch of order five, uniquely fixed
by \(Y=(X+Y)^6/X\) in that range.
[Nicolas–Serre, equation (14)](https://arxiv.org/abs/1204.1036)

Let \(e_j=u^j(1+u)\), \(j>0\). These polynomials are
linearly independent, \(D=e_1,\ X=e_5\). Since
\(dX/X=dt/t=du/(u(1+u))\), the identity
\((Uf)^2=f+t f'\) gives
\[
   U e_j=[2\mid j] e_{j/2},\qquad
       X^\ell e_j=\sum_{a\subseteq\ell} e_{j+5\ell+a},
\]
where the subset condition selects binary submasks.
The coefficient of \(t\) in every \(e_j\) is one.

For \(z^a e_j\) give weight \(2a-\lambda(j)\).
Again \(\mathcal T\) raises weight by at least one.
For a term \(X^\ell\) of \(C_b\), the new index is
at most \((j+6\ell)/2\). For \(b=1,2\) use (4),
and for \(b\ge3\) use \(2+8b^2\le 2^{2b+1}\).
The **excess** is the current weight minus the number
of steps since starting at \(e_1\). The terms of
excess zero follow exactly the transitions
\[
             1\to3,\quad 3\to4,\quad 4\to2,\quad
                             2\to1+4 .
\]
Here the subscript \(a\) is determined by the weight.
For \(b=0\) every even index halves, and for \(b=1\)
equality occurs only on \(j=1,2,3\). At \(b=2\)
the \(X^4\) term needs even \(j\) and has excess
increase at least one. For \(b\ge3\) the increase
is at least two, using (4) at 3 and 4 and
\(2+8b^2\le2^{2b-1}\) thereafter. The sequence
of leading sets from step zero therefore repeats
\[
                    1,\ 3,\ 4,\ 2,\ 1+4,\ 2+3 .
\]
No term of excess one reaches index one. Indeed the
only such insertions from leading states are from 4
to 5 by \(b=1\) and from 2 to 11 and 13 by \(b=2\).
All three outputs are odd and greater than three, so
none can continue at zero incremental excess.

Consequently for each \(w\), \(h\ge1\), with
\(N=2M-2-[h\text{ odd}]\),
\[
 \boxed{U^N(D R_{h,w})=
       \begin{cases}e_1&h\text{ even},\\ e_3&h\text{ odd},\end{cases}
         \qquad U^{N+1}(D R_{h,w})=0 .}                       \tag{6}
\]
For even \(h\), step \(2M-2\) is zero modulo six, so
only \(z^{M-1} e_1\) can survive. For odd \(h\), that
step is two modulo six and its leading index four
needs \(z^M\). One step earlier the leading state is
\(z^{M-1}e_3\), and the only possible extra term would
have index one and excess one. Multiplication by \(F\)
preserves the last surviving terms as before. For \(h\ge2\)
the result is identical with \(Y\) in place of \(D\),
using the earlier bound on \(X R\).

This gives an exact obstruction for **one prescribed
residue**, including the lag-21 root. At even
\(h=166096398\), the scalar sequence
\([t^{2^{2k}}] Y R_{h,w}\) ends in one at \(k=M-1\)
and is identically zero later. A constant-coefficient
binary linear recurrence valid from the start therefore
has minimum length \(M\). Even when started at the
production \(k_0=166096422\), its minimum length is
\(M-k_0\). For example the Hankel square of that size
has ones on the reverse diagonal and zeros beyond it.
The same obstruction applies to the \(D\)-weighted
answer, identified with the five-witness group by the
[coefficient identity](quadratic_line_radius_strip_singular_grid_cmappell.md).
A dense recurrence state exceeds the \(2^{61}\)-bit
idealized traffic allowance of one query. This leaves
open random access to one term and other representations.

### Exact order through the leading cancellations

Let \(W_k=[t^{2^{2k}}] D F\) in the full \(z\)-series.
Then
\[
                v_z(W_k)= k+
   \begin{cases}
   1& k=1,7\bmod12,\\
   3& k=4\bmod12,\\
   2& k=10\bmod12,\\
   0& \text{otherwise}.
   \end{cases}
\]
For this claim only terms of excess at most six matter.
Indeed at step \(2k\), all powers through \(z^{k+3}\)
have weight at most \(2k+6\). Multiplication by \(F\)
in (5) has no effect on the coefficient of \(t\) since
\(F(0,z)=1\) and each \(e_j(0)=0\). Every \(e_j\)
contributes one to that coefficient. Transitions with
\(b\ge8\) have excess increase at least seven by
\(2+8b^2\le2^{2b-6}\) there. Thus \(C_0,\ldots,C_7\)
and the stated submask rule suffice. The [finite
certificate](quadratic_line_radius_strip_singular_grid_cmdyadic.py)
stores each surviving pair \((a,j)\) modulo two and
removes terms of excess greater than six after each
step. The sets \((a-\lfloor n/2\rfloor,j)\) coincide
at \(n=3,27\), with 23 terms each. The transition
uses only the parity of \(n\) after normalization.
Projecting the even steps through 26 gives the stated
offsets, and the repeated state proves all later cases.
At \(k_0=166096422\) the offset is zero. This is an
order of the whole word, without a prediction of one
chosen address.

## Finite checks and cost

The [replay](quadratic_line_radius_strip_singular_grid_cmdyadic.py)
compared 126 ratios and their odd parts through degree
1,024, 63 sibling products and 378 complete bins on
474 position visits. All matched, including 118 odd
bins. Using the same parent instead of its sibling
gave 32 errors. The finite certificate of (3)–(5)
computed all entries through \(z^{15}\) by triangular
change of coordinate through degree 300. At depths 1–4
the stable layers of the unweighted ratio were
0, 3, 5, 13 and the last nonzero \(D\)-weighted
layers were 1, 6, 13, 30. All 796 independent scalar
comparisons using direct triangular series passed.
The direct five-witness census at \(1\le k\le10\)
had 538 marks on 2,894 labels. The predicted offsets
all passed and four orders differed from \(k\).

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmdyadic.py
~~~

The initial probes of ordinary sections, \(C\), weighted
orders and the two excess cutoffs used .03, .04, .07,
.02 and .03 M4 CPU seconds. The two replays used .11
and .15. Total .45 CPU, .59 summed wall, peak RSS
17,678,336 bytes. No accelerator, production powers,
training or cloud. These identities give no measured
prime enrichment or price for obtaining the requested
single bit. The next question is whether the short
period of each fixed excess can be used without
computation up through the full \(z\)-width.

## Follow-up on more leading coefficients

The absence of feedback from excess one suggests that the
normalized word \(z^{-k}W_k\) through degree \(E\) has an
eventual period dividing \(3\cdot2^{\lceil\log_2(E+1)\rceil}\).
Require a proof for every \(E\). Test the full normalized
states through excess \(2E\) for \(E=0,1,2,3\), then
\(4,\ldots,8\), including the larger operator indices
needed for the fresh range. Check whether halving each
period at \(E>0\) fails on some individual projected bit.
Reject the divisibility statement at any counterexample.

### Exact period by the transition on the lowest two excesses

Put \(Z_k=z^{-k}W_k\). The **least eventual period** of
\(Z_k\bmod z^{E+1}\) is
\[
                  3\cdot 2^{\lceil\log_2(E+1)\rceil} .      \tag{7}
\]
In particular the period grows linearly in the number
of leading bits sought, up to the rounding in (7).

Here are the details justifying a finite computation at any
fixed excess. Write \(S\) for the normalized transition on
states \((d,j)\) of excess \(d\). For each retained term
\(z^b X^\ell\) in \(C\) and each binary submask
\(a\subseteq\ell\), the new index and excess are
\[
 i=(j+5\ell+a)/2,\qquad d'=d+2b+\lambda(j)-\lambda(i)-1 ,
\]
omitting nonintegral indices. Equal terms are added modulo
two. At an even step \(2k\) each such state contributes
\(z^{(d+\lambda(j))/2}\) to \(Z_k\). All reached states
have the needed parity. Truncation through \(d\le H\)
is exact because excess never decreases. For \(b\ge9\)
the increment is at least
\(2b-\lfloor\log_2(2+8b^2)\rfloor\ge b\) by (3).
Thus \(b\le b_*=\max(8,H)\) suffices, and
\(j\le J=8b_*^2\) throughout since \(i\le(j+J)/2\).
For \(H=16\) one may use \(b<16\) by the same increment
bound at \(b=16\). This gives a polynomial number of
states in \(H\), uniform in \(k\).

Write \(L_0\) for the zero-increment transition and \(Q\)
for its restriction to indices 1–4. The four arrows
above give \(Q^6=1\). Outside those four indices the
zero-increment map just halves even indices and kills odd
ones. Hence after \(r=\lceil\log_2 J\rceil\) steps its
image is in the four-dimensional subspace. On that
subspace each increment-one output is killed by the next
zero-increment step, by the list 5, 11, 13 above.
Consequently \(S^n\) on any vector through the first two
excesses is periodic of period dividing six once
\(n\ge2r+1\). Indeed after the first \(r\) steps the
leading part is in that subspace. After \(r+1\) more
steps the second part consists of its propagated
four-dimensional component and the increment-one
output of the immediately preceding leading part.
Every older such output has vanished.

Take \(B\) a multiple of six at least \(\max(24,2r+1)\).
It follows that \(S^B(1+S^6)\) raises the minimum excess
by at least two. On an input with lowest component \(v\)
in the four-dimensional subspace, its component exactly
two levels higher is \(Q^4v\). Indeed higher input terms
cannot contribute by the preceding two-level statement.
For each pure leading index the following finite calculation
uses just increments through two, hence \(b\le4\) by
the bound for \(b\ge5\).
\[
\begin{array}{c|cccc}
 \text{input index}&1&2&3&4\\ \hline
 [d=2]\, S^{24}(1+S^6)&1+4&3&2+3&1
\end{array}
\]
The [replay](quadratic_line_radius_strip_singular_grid_cmdyadic.py)
checks the four columns from (4). Further steps in groups
of six keep these outputs on the same level. Thus the
lowest component after \(m\) applications starting at
\((0,1)\) has excess \(2m\) and equals \(Q^{4m}e_1\).

In particular for \(m\) a power of two, use
\((1+S^6)^m=1+S^{6m}\) at cutoff \(H=2m\). For
\(2k\ge Bm\) this gives
\[
 Z_{k+3m}+Z_k =
       [\,k+2m\ne 1\bmod3\,]\,z^m \pmod {z^{m+1}} .
\]
Only leading index one contributes to this coefficient
because it alone has \(\lambda=0\). Its presence is read
off the six-state sequence at step \(2k+4m\).
Take the smallest power of two \(m>E\) to obtain the
period bound. The sequence of bits at offset
zero has least period three. For \(E>0\), replacing
\(m\) by \(m/2\) gives a nonzero difference infinitely
often at degree \(m/2\le E\). These two facts prove
minimality, including the case \(E=0\).

The full even-step states restricted through \(2E\)
recurred after the specified period at starting indices
\(0,1,2,2,2,3,3,4,4\) for \(E=0,\ldots,8\).
The projected words had respective least periods
3, 6, 12, 12, 24, 24, 24, 24, 48. Every proper divisor
failed. The earlier offset check is now run in these
same normalized coordinates. The two exploratory probes
and extended replay added .09, .02 and .19 M4 CPU
seconds, .36 summed wall and peak 22,249,472 bytes RSS.
Cumulative cost for this note **.75 M4 CPU seconds,
.95 summed wall**, peak 22,249,472 bytes.

The period yields a short calculation for a specified
small leading window at arbitrarily large height.
A single selected multiplicative address is obtained by
a different functional. Its coefficient on \(z^{M-1}\)
is one for every address. Thus the leading-window method
alone may have to reach offset \(M-1-k_0\). A useful
next test is to determine whether that specific functional
allows the high offsets to be summed before generating
their individual states.
