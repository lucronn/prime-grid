# Relabeling the mixed annulus before a start is chosen

## Protocol · 2026-12-20

Keep the [ordinary one-period sampler](prime_norm_half_lottery_period.md),
its TF25 unit condition, both parity branches, all widths, the exact
norm labels, candidate supply, prime assumptions and proof prices.
The query is the tag word at one random start. Change its address
from the slot \(i\) to \(j=z\bmod n\) with
\(z=(S-E_C)/T=a+hi\). Test whether this allows a shared mask
before selecting a start and how many words really remain after
merging the complete table. Use no prime-rate fit.

* Compute \(j\) from separated dyadic quotient residues, before
  testing the odd wheel or slope. Check both the real cut and the
  carry. For one requested start try recovering the exact signed slot
  using just the leading parameter bits, with two universal choices
  of the real mask according to which half contains the start. Test
  whether \(64n\) units per \(N\) and eight fractional bits on the
  scale constants suffice. Try a second construction using just
  one high address bit after permutation and a fixed coarse grid.
  Require exactness on selected pairs, including all raw lifts.
  Do not credit computing even a single middle bit of a large
  quadratic for free.
* Before checking the final residue, compare the exact separated
  ranks of the literal real cut on complete mixed quotient bins,
  the cut specialized to one start and a hybrid allowing arbitrary
  output weights on \(i\bmod n\). Test a rank-four obstruction
  proposed independently by a prime-researcher and a matching
  scalar representation over the field of 16 elements using
  \(x^4+x^3+1\). Check the same claim using a single circle of
  length \(nF\) over this field with a nontrivial wrap. Distinguish
  the size of a coefficient from the cost of multiplication.
  Compare a binary circle of length \(113nF/32\) after clipping
  both inputs at the last requested degree. Count raw events
  also for a clip shared by all starts.
* Bound the number of cells before and after binary cancellation.
  Try to show that under Dirichlet GRH, outside at most a
  \(2^{-380}\) fraction of classes, **each** address at width
  25 retains at least \(h/2^{23}\) prime cells for every slope,
  and over 93.5% of slopes retain more than \(h/10\) nonzero
  whole words after all addresses are combined. Check the
  simultaneous-class argument, especially the varying weights
  and large square cofactors. Distinguish occupancy from finding
  a selected cell. Attempt a sharper result with the same inputs.

### Controls fixed before measurement

Use \(N=128,256,512,1024\), \(n=4,8\), the least odd \(U>N/(8n)\)
and every factorization \(U=Oh\) with \(O=1\) or \(5\) and \(h>1\).
Add \(N=2048,n=4,8\) to the modular tests. Use the first four
origins above \(49N^2/64\) giving two at five in label units.
Take every start. Clip both unary degrees at \(E_C+nF-1\)
for the joint test, using complete positive and signed counts.
Check the exact input-dependent covers rather than assuming the
physical bounds apply at these miniature sizes. Use the full
literal binary polynomial product through size 512. Compare
unclipped corner lifts separately if needed. Compare exact masked
sums, one-start accumulation without the index, the quartic wrap
and positive representations. Require errors from a missing carry,
wrong inverse, unprotected wrap, using only the low residue as a
real cut and using a coarse location without the half correction.
Use rank checks at \(n=4,8,16,32,64\) with integer offsets
\(\lfloor49n/32\rfloor\), and at physical size by inequalities.
Check the shifted rank obstruction also without overlapping
output residues. A single mismatch rejects an exact identity.
Check decoder round trips on the physical fields at both ends,
capacity, wrap and zero.

Recompute all physical bounds with small rational or exponent
arithmetic. Verify the moment inequalities, the half-mask errors
and the *joint* clipping charges, counting setup, both proofs,
sampling, all slots and visits. No large parameter arrays,
training sets, accelerators or target primality tests.

### Finite endpoint convention

Use completed-square coordinates in both rounding checks.
Round \(v+(6\epsilon-1)/12,\ t+3/16\) in units of the grid,
and subtract \(E_C+31/96\) in degree units. This removes the
linear terms even on grids finer than one integer. For the
fixed coarse check use 128 units per axis and compare the
approximate \((S-E_C)/(nF)\) with
\([-1/4,3/4)\) or \([1/4,5/4)\) according to the upper bit of
\(i\bmod n\). Use the direct quarter cuts for both checks.
The literal product will be compared by reading every needed
lift in the unreduced integer-exponent XOR polynomial. For the
hybrid use independent Frobenius-conjugate factors as well as
direct reduction. Check the latter also on the two adjacent
forbidden lifts. At small sizes use the shortened binary cycle
rounded up to a whole degree and verify its exact endpoint
inequality.

### First assertion correction

The first run stopped at the envelope check. The common clip
is \(E_C+nF-1\), which can exceed \(2nF\). The hypothesis
needed for the lifts is \(E_C<2nF\) and \(2I_0-E_C<4nF\)
for this clip \(I_0\). Check both directly and count panels
violating the stronger condition. Repeat the full run and
include the stopped timing.

### Sharpening the shared leading-bit rule after the first replay

The two rounded masks passed. Replace the point rounding with
midpoints of the **unshifted** parameter cells of side
\(N/(64n)\). Keep only three leading bits of the slope word,
one start-half bit and one width-specific wheel constant.
Check that the largest intermediate fits unsigned 64 bits using
split shifts and a small correction. Prove a worst-case error
strictly below one half on the common clip. For the converse
attempt to force different true slots in a single \(32n\) cell
at the same class, slope, branch and first start half. Use
\(v/N=t/N=19/64\), move the first cell by zero through 255,
and bound the small boxes in its opposite corners by the
mixed rectangle theorem. This is a test of the shared rule,
allowing different starts within the half.

At all physical widths check the slope approximation by
endpoint bounds on each eighth and both directions of rounding.
Test the reduced integer implementation against exact rational
values on the Cartesian grid of normalized midpoints closest
to multiples of \(1/16\) between \(-1/2\) and \(1/2\),
at both ends of every slope eighth and the two extreme
normalized wheel sizes. Use the physical clip, both start
halves and report cases with a wrong half. Test all 256
phase cells for the converse and verify the corner
inequalities uniformly. Check the theorem constants for
occupancy and calendar independently of these grids. Run
only these new checks.

## Result

For any matched pair at width 25, **31 leading bits of each
parameter** suffice to recover its signed slot, even outside
the row. Three leading bits of the slope word and the start
half choose between 16 rules. The per-pair calculation fits
unsigned 64-bit operations. With only the start half known,
30 bits per axis fail for every class and slope. The tests
are for the actual quadratics. A match finder still has to
locate the pairs at an affordable price.

### Which information the address needs

Use exactly the [ordinary row and one-period law](prime_norm_half_lottery_period.md).
Write \(N=2^{166096400}\), \(W=3O\) for the odd TF25 primorial,
\(T=4NO,\ q=96T,\ H=332192840,\ X=2^H,\ D=2^{117521287}\).
Sample the legal unit \(C\bmod q\) and \(0\le b<J\) as before.
For \(n=2^w,\ w=23,24,25\), take the least positive odd \(h_0\)
with \(8nOh_0>N\). Put
\[
 h=h_0+2b,\quad F=Th,\quad
 E_C=(B+C-31)/96,\qquad
 B=q\lceil(96\cdot49N^2/64+31)/q\rceil .
\]
For \(0\le a<h\) set \(E=E_C+Ta\).
The degrees of interest are \(E+iF\), \(0\le i<n\), and the
integers tested for primality are \(96(E+iF)+31\). Use
\[
 f=6v^2+(6\epsilon-1)v+\epsilon,\quad g=8t^2+3t,\quad
 S=f+g,\quad I_0=E_C+nF-1 .
\]
Clip each unary independently at \(I_0\). This retains every
representation on every requested row. It is a subinterval of
each earlier ordinary box by the outside minima. A smaller
alternative for one specific start uses \(I=E+(n-1)F\).

On \(S=E_C\bmod T\), \(z=(S-E_C)/T\) is integral. The cells
\((a,j)=(z\bmod h,z\bmod n)\) are in bijection with
\(0\le z<nh\) by CRT. At a selected start undo the permutation
by \(i=(j-a)h^{-1}\bmod n\) after the [word decoder](prime_norm_half_lottery_pull.md).
This includes zero. The bit for address \(j\) is the parity
of its count. The output word XORs the tags of the odd cells.

The common address can actually be formed on the weaker
congruence \(S=E_C\bmod 4N\). There use
\[
 j=O^{-1}\left(\left\lfloor f/(4N)\right\rfloor-
              \left\lfloor(E_C-g)/(4N)\right\rfloor\right)\bmod n .
\]
The remainders cancel. This equals \(z\bmod n\) whenever the
odd wheel congruence also holds. Using two positive floors can
drop a carry. Only \(w\) bits of each quotient enter, but
forming these middle bits from the large arguments has a cost.
Also \(z\bmod4n<n\) alone does not implement the real cut.

For an exact one-start expression, on \(S=E\bmod F\) put
\[
 k=\lfloor f/F\rfloor,\qquad l=-\lfloor(E-g)/F\rfloor .
\]
Then \(k+l=(S-E)/F=i\) as a **signed** identity. If the common
quotients \(\alpha=\lfloor f/T\rfloor,\ \beta=-\lfloor(E_C-g)/T\rfloor\)
were already formed, \(z=\alpha+\beta\) and
\(i=\lceil(\alpha-a)/h\rceil+\lfloor\beta/h\rfloor\) on that
same residue. The needed carry is \([\alpha\bmod h>a]\).
Thus a one-start sum can project the original congruence and
apply the weighted interval to the two small quotients without
constructing a list of all \(z\).

### A shared rule using the leading bits only

A prime-researcher suggested rounding the parameter coordinates
on a fine grid. We can use **unshifted floor cells** and avoid
even the leading bits of \(C\) and the real offset inside a start
half. Let
\[
 G=64n,\quad x=\lfloor Gv/N\rfloor,\quad y=\lfloor Gt/N\rfloor,
 \qquad \sigma=\lfloor2a/h\rfloor,\quad m=\lfloor8b/J\rfloor .
\]
On the common clip both coordinates lie in
\([-N/2,N/2)\), so \(x,y\) are signed \(w+6\) bit integers.
The start comparison costs one operation on long inputs per
draw. Write \(\operatorname{rn}(z)=\lfloor z+1/2\rfloor\).
Prepare the constants
\[
 \tau=\operatorname{rn}(8192 n^2 OJ/N),\qquad
 e=\operatorname{rn}(\tau(2m+1)/16).
\]
The wheel supplies \(\tau\) once per width. Define
\[
 \begin{aligned}
 P&=\lfloor6(x+1/2)^2+8(y+1/2)^2\rfloor,\\
 A&=\operatorname{rn}(P/(8n)),\qquad
 K_0=\operatorname{rn}(1024P/G^2),\\
 \widehat i&=\operatorname{rn}
 \left(\frac{A-392n-\operatorname{rn}(e(K_0-784)/1024)-64(1+2\sigma)}
 {256}\right).
 \end{aligned}                                                     \tag{1}
\]
Use \([0\le\widehat i<n]\) and, on that interval, the tag
at \((a+h\widehat i)\bmod n\). The last operation only needs
the two low \(w\)-bit residues. The ordinary slot tag at
\(\widehat i\) also works if relabeling is unnecessary.

**Error proof.** Write \(nF=N^2(1+\delta)/2\).
Then \(0<\delta<2^{-27}\), and
\(\delta=16nOb/N+\delta_0\) with \(0<\delta_0\le16nO/N\).
Since \(OJ/N<2^{-55}/3\), the unrounded \(\tau_*<256/3\).
The error of the eighth midpoint is at most \(\tau_*/16\),
and the two roundings cost at most one in total. The small
starting discrepancy and \(512n\delta^2\) together cost
less than \(2^{-10}\). Hence
\[
             |e-512n\delta/(1+\delta)|<6.36 .
\]
The exact completed-square displacements in \(v,t\) are
\((6\epsilon-1)/12,3/16\). The square sum in units of \(N^2\)
is below \(2.534\) on the common clip. By Cauchy,
\(6|v|/N+8|t|/N<5.96\), with room for these displacements.
Replacing the normalized arguments by their cell midpoints
therefore costs below \(6/G\) in the normalized degree,
including the floor in \(P\) and the linear terms. Multiplying
by \(N^2/F\le2n\) costs below \(12/64\) in slot units.

Now \(|P/G^2-49/64|<1.8\). The rounded leading term in (1)
is \(256\cdot2n(P/G^2-49/64)\) within half a unit, and the
correction approximates \(e(P/G^2-49/64)\) within
\(1/2+86/2048\). The actual origin differs from \(49N^2/64\)
by less than \(2T\). Subtracting the center of the start half
costs at most \(1/4\). Before rounding to an integer the total
error against \((S-E)/F\) is bounded by
\[
 \tfrac14+\tfrac{12}{64}+
 \frac{6.36\cdot1.8+1+86/2048}{256}+2^{-20}<.487 .
\]
On **every** residue match this recovers the exact integer \(i\).
On other pairs the congruence still has to be enforced.

For unsigned arithmetic use \(u=|2x+1|\mathbin{\gg}1\),
\(v'=|2y+1|\mathbin{\gg}1\). Then
\(P=6u(u+1)+8v'(v'+1)+3<2.535G^2<2^{64}\).
Use rounded shifts for \(A,K_0\). Take
\[
 B_0=\left\lfloor(eK_0+131072-784e+512)/1024\right\rfloor,
 \quad
 \widehat i+2n=\left\lfloor
 (A+120n+256-B_0-64(1+2\sigma))/256\right\rfloor .
\]
All these numerators fit and are nonnegative. The shifted
accepted range is \([2n,3n)\). No enumeration of a grid is
required to apply (1) at a supplied pair.

If \(r=(j-a)h^{-1}\bmod n\) is already known, the single bit
\([r\ge n/2]\) suffices for a coarser real test. Approximate
\((S-E_C)/(nF)\) on a grid of only 128 units per \(N\).
On a match the true value is \(i/n+a/(nh)\), with \(i=r\bmod n\).
When the bit is zero accept the interval \([-1/4,3/4)\), and
otherwise \([1/4,5/4)\). All adjacent wrong lifts are at
least \(1/4\) from this decision, as are the wanted half bands.
Rounding the completed coordinates to the nearest grid points
and the two scale constants to eight fractional bits costs
less than \(2\cdot6/128+(2.54+1)/512<.102\). This implements
the joint cut using one address bit and the coarse coordinates.

### A one-bit obstruction on the actual mixed pairs

Fix any legal \(C,b\) and the first branch. Suppose only
\(\sigma=0\) is supplied about the start. Give the reader
both full \(C,b\) for free. Set \(G'=32n\), take the cell
with lower corner
\[
        v/N=19/64+p/G',\qquad t/N=19/64
\]
and vary \(0\le p<256\). Throughout this group the normalized
degree is near \(14(19/64)^2\), strictly inside the annulus
and both unary clips. In cell coordinates \(0\le u,v'<1\)
the real phase \((S-E_C)/F\) equals
\[
        c+\frac{57p+57u+76v'}{256}+\eta,\qquad |\eta|<.0001 ,
\]
where \(c\) is the true phase at the initial corner \(p=0\).
Indeed the quadratic remainder is bounded by
\((12\cdot256^2+16)/(32^2n)\), scaling the linear part by
\(1/(1+\delta)\) costs below \(58\cdot2^{-27}\), and the
normalized linear terms are negligible. The residues \(57p\)
permute the classes modulo 256. Choose one making the ideal
lower phase within \(1/512\) of .49 modulo one.
In the bottom corner square of side \(1/256\) in both cell
coordinates the fraction is between .48 and .50. In the
opposite corner square the lift is one greater with fraction
strictly between zero and .02, since the diagonal gain is
\(133/256\). Both are in the first start half.

These are genuine integer rectangles of side \(N/(256G')\).
The [mixed rectangle estimate](prime_norm_half_lottery_whole.md)
at \(T\) gives main term \(\lambda N^2/(T(256G')^2)\)
per square with error below \(2^{107335393}\). The main term
exceeds \(2^{117522230-2(w+13)-4}\), so each contains an actual
mixed point. Their starts in the same half are different.
Their true slots differ by one. This proves sharpness for
shared rules restricted to those two equal-width leading cells
and the start half. A particular exact start, additional low
bits or a joint congruence algorithm can carry more information.

### Complete masks and one shortened product

For a given match modulus \(M\) and origin \(D_0\), use
\(k=\lfloor f/M\rfloor,\ l=-\lfloor(D_0-g)/M\rfloor\).
A real interval of \(m_0\) slots gives the parity kernel
\([0\le k+l<m_0]\). Its separated rank on the complete
quotient bins is \(m_0+\lfloor D_0/M\rfloor\). Indeed write
\(d_0=\lfloor D_0/M\rfloor\). Rows \(k=0,\ldots,m_0+d_0-1\)
have distinct final ones in columns \(m_0-1-k\), all in the
available column set \([-d_0,m_0-1]\). All later rows are
zero. The gaps on the positive branches are \(O(N)\ll T\)
and both minima are zero. On the common clip the last required first
bin begins at \((m_0+d_0-1)M\), at distance at least \(T-1\)
from \(I_0\) in both the mixed and single-start cases.
The final second bin has a full interval below
\(D_0+(m_0-1)M\). Thus the literal common filter has rank
\(nh+\lfloor E_C/T\rfloor\), and the extension specialized
to a selected congruence has rank \(n+\lfloor E/F\rfloor\).
The vector version with a scalar left factor attains the
same count by taking one term per row. This comparison
concerns the complete kernel before matching. On the actual
dyadic equality the two unaries are injective separately,
so a method that already found each partner could place
the entire weight on one side.

Consider instead \(nF\) as the circle length and allow
output-dependent scalar weights. The parity test on the
single-start bins admits
\[
 [0\le k+l<n]=\sum_{s=1}^r U_s(k)V_s(l)W_s((k+l)\bmod n).
                                                               \tag{2}
\]
The exact minimum over the field of 16 elements is **four**.
For the lower bound write \(\lfloor E/F\rfloor=n+d\), with
\(2\le d<n\). Write \(k=qn+x,\ l=pn+y-(n+d)\). Use
\(0\le q,p\le2\) and the four combinations of \(x=0,d-1\)
and \(y=0,1\). Every required bin occurs. With the columns
reversed the first three matrices are the identity, and the
last is a nonzero nilpotent shift since \(x+y=d\) there.

If \(r=3\), write each matrix as \(A_x D_{xy} B_y\), with
\(D_{xy}\) diagonal. The first three identities force
\(A_0,A_{d-1},B_0,B_1\) and their first three diagonal
factors to be invertible. They give
\(A_{d-1}=A_0D_{00}D_{d-1,0}^{-1}\) and
\(B_1=D_{01}^{-1}A_0^{-1}\). Thus the last matrix is similar
to a diagonal matrix, impossible. This also excludes lower
ranks, and holds over any field. A prime-researcher independently
obtained the obstruction with coincident output residues at the
ordinary slope. The argument above avoids that restriction.

For attainment let \(\alpha^4+\alpha^3+1=0\) in the binary
field of size 16. The polynomial has neither a binary root
nor the irreducible quadratic as a factor. Projection onto
the constant coordinate in this basis is
\(\pi(X)=\operatorname{Tr}((1+\alpha)X)\), verified on the
four basis elements. Since
\(\alpha^{-1}=\alpha^3+\alpha^2,\ \alpha^{-2}=\alpha^2+\alpha\),
\[
            \pi(\alpha^\ell)=[\ell=0],\quad -2\le\ell\le3 .
\]
Both adjacent excluded powers have constant term one.
For \(r_0=(k+l)\bmod n\), put
\(\beta=\alpha^{n^{-1}\bmod15}\). The desired scalar is
\(\pi(\beta^k\beta^l\beta^{-r_0})\), since the quotient
\((k+l-r_0)/n\) lies from \(-2\) through 3 on the clip.
The four Frobenius powers in the trace give (2).
The equivalent polynomial calculation uses \(R^{nF}=\alpha\).
Multiply the two raw lists, shift by \(R^{-E}\), and take
the constant component at each \(R^{iF}\). The angular wrap
is then the true signed lift. Multiplying by the relabeled
tag and XORing gives the word. A four-bit coefficient still
uses the same binary storage as the earlier \(4nF\) cycle.
The rank says nothing about the scalar cost of every field
multiplication in a full convolution.

A smaller **binary** alternative takes
\(I=E+(n-1)F\) on both inputs and
\(M'=113nF/32\). Since \(E/F<49n/32+2\),
\[
                    2I-E=E+2(n-1)F<M'.
\]
Every target lies below \(M'\) and its upper lift exceeds
the maximal sum. This saves \(15/128\) of the old cycle.
If a truncated product is available the exact word is also
the coefficient at \(I\) of the two unary sums times
\(\sum_{i<n}\gamma_{(a+hi)\bmod n}R^{(n-1-i)F}\)
modulo \(R^{I+1}\). Neither representation supplies an
affordable coefficient algorithm.

### How much survives after all starts are combined?

At every fixed \(C,b\), the number of in-range pairs before
XOR exceeds \(nh/2\) by the [annulus estimate](prime_norm_half_lottery_period.md).
There are \(nh>2^{117522230}\) cells. A label has at most
\(\tau_{\rm div}(A)<2^{17200000}\) positive representations.
In the [Eisenstein count](prime_cube_certificate.md) each
split prime of exponent \(e\) has \(e+1\) allocations between
conjugates, an inert prime has at most one, and selecting
integral coordinates and positive signs cannot increase this
product. The divisor bound is the one for the ordinary row.
Consequently more than \(2^{100322229}\) distinct cells
are occupied before cancellation, without a prime-density
assumption.

For the rest of this section assume Dirichlet GRH and
\(n=2^{25}\). The following bounds, developed with a second
prime-researcher, are over **classes** \(C\). Outside a set
of probability below \(2^{-380}\), both conclusions hold.

* For every slope and every address \(j\), over \(h/2^{23}\)
  starts have a prime at that address. Their cells remain odd.
* For over 93.59% of slopes, over \(h/10\) starts have a
  nonzero 251-bit word, even after merging all addresses.

Here are details of the concentration. Let \(P_c\) count legal
classes, \(V=\varphi(q)/q\), \(h_1=h_0+2(J-1)\), and
\(R_*=1+2^{-27}>h_1/h_0\). Use
\[
 p_-=\frac1{.03240017180909(H-33)\log2},\qquad
 p_+=\frac1{.03240017066179(H-34)\log2}.
\]
The [simultaneous log-weight error](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarycharacter.md)
over a common interval divided by \(h_0\) has root mean square
over \(C\) at most
\[
 2^{105}\sqrt X/(h_0\sqrt{P_c})
 <2^{170}\sqrt{qD/X}<2^{-321}.
\]
This uses \(P_c>q/(256D),\ h_0>K/16,\ qK\ge X/2^{57}\).
Converting weighted counts to upper or lower bounds on ordinary
counts only reduces the error. For each \(j\), take
\(z=j+n\ell,\ 0\le\ell<h_0\), using modulus \(nq\) on
\((B+qj,B+qj+nqh_0]\). The legal classes are distinct units
with the same \(V\). Starts \(j+n\ell\bmod h\) are distinct.
Allow error \(\varepsilon=2^{-40}\) in the normalized count.
The resulting lower proportion is
\((p_--\varepsilon)/R_*>2^{-23}\), simultaneously in \(b\).

Write \(Z\) for the number of primes on a start and
\(\mu_b=\mathbb E_a Z,\ \nu_b=\mathbb E_a Z(Z-1)\).
The two common intervals in \(z\) from zero to \(nh_0,nh_1\)
give, for every \(b\),
\[
 4.49765 < \mu_-=(np_--\varepsilon)/R_* \le \mu_b
 \le np_+R_*+\varepsilon <4.51 .
\]
For the averaged pair count apply the
[weighted prefix calculation](prime_norm_half_lottery_period.md)
in the same normalized Euclidean norm over \(C\).
Multiplication by the first prime flag is a contraction.
For each \(i<i'\), freeze \(z=a+ih\). The allowed slopes
form an interval, the weights \(1/h\) decrease, and every
prefix gives distinct classes modulo \(2(i'-i)q\) on a
common interval. The triangle inequality after summation
by parts costs at most \(1/h_0\) times the prefix bound.
Then sum over fewer than \(2K\) frozen indices and divide by
\(J\). The second-label error per pair is below
\(2^{203}\sqrt{qD/X}<2^{-288}\) in root mean square.
The main term is at most \(p_+\) times the first-slot
marginal. Each such marginal has positive-part excess
above \(p_+\) of root mean square below \(2^{-321}\),
by the common length-\(h\) interval at fixed slope followed
by averaging. Summing with their multiplicities over ordered
pairs gives root mean square below \(2^{-237}\) for the
positive part of
\(\mathbb E_b\nu_b-n(n-1)p_+^2\). Allowing \(\varepsilon\)
gives \(\mathbb E_b\nu_b\le\nu_+=n(n-1)p_+^2+\varepsilon<20.2291\).

The [ordinary composite mark](prime_norm_prefix.md) requires
\(pf^2,\ f>2^{25}\). For \(f\le2^{128}\) use the whole
\(nh_1\) interval divided by \(f^2\), class \(Cf^{-2}\bmod q\)
and size \(X_f=2^{H-2\lceil\log_2 f\rceil}\). Only units
\(f\) are possible. The endpoints are in
\((X_f/2^{35},X_f)\), the modulus is smaller than \(X_f\),
and the lower logarithm is at least \((H-290)\log2\).
The class error divided by \(h_0\) is at most \(2^{-321}/f\)
in root mean square. Summing costs below \(2^{-314}\).
For \(2^{128}<f\le2^{110000000}\) count at most
\(nh_1/f^2+1\) possible indices per \(f\). Above that cutoff
there are fewer than \(2^{H-220000000}\) choices of \(p\).
For each, \(f^2=C/p\bmod q\) permits at most
\(4\cdot2^{\omega(W)}\) residues, and \(f<\sqrt X<q\).
Here \(\omega(W)<3000000\) by counting odd integers below
\(2^{20}\) and charging 20 bits per larger prime. This last
tail is below \(2^{115192842}\) labels. Together the two
large-\(f\) ranges cost below \(n2^{-126}\) after division by
\(h_0\). Thus the probability of any ordinary extra at each
slope is bounded by
\[
 e_* = np_+R_*\frac{H-34}{2^{25}(H-290)}
              +\varepsilon+n2^{-126}<2^{-22}.
\]
The simultaneous failure probability for all the stated
bounds, by squared norms and a union bound, is below
\((n+2)2^{-562}+2^{-394}+2^{-548}<2^{-380}\).

For the final compression, a support of one through 21
distinct addresses gives a nonzero tag word. Otherwise parity
makes its size even and at most 20. The odd sums and their
squares give zero sums of all powers through 20, contradicting
the Vandermonde matrix on the distinct addresses, including
zero via power zero. Let \(s_b\) be the fraction of nonzero
words over starts. Then
\[
 s_b\ge(21\mu_b-\nu_b)/121-e_*,
 \qquad R_b=\nu_b-8\mu_b+20=\mathbb E_a[(Z-4)(Z-5)]\ge0 .
\]
The first inequality uses \(Z(22-Z)\le121[1\le Z\le21]\).
If \(s_b\le1/10\), then
\(R_b+121e_*\ge13\mu_-+20-121/10\).
Markov bounds the fraction of these slopes by
\[
 \frac{\nu_+-8\mu_-+20+121e_*}{13\mu_-+20-121/10}<.0641 .
\]
This estimate concerns the full untruncated words, including
over-capacity supports. It does not imply that every nonzero
word decodes. Even one bit per retained start on the dense
slopes would take over \(2^{117522134}\) years at 320 GB/s.
It rules out an explicit complete index, leaving implicit
evaluation at a single start open.

### Follow-up protocol for partial information about the start

The sharp grid result used only the half of the start. Try
fixing up to 6,790,000 low bits of \(a\) too, even chosen
after \(C,b\). Replace \(T\) by \(2^rT\) and the mixed target
by \(E_C+T(a_0+ih)\) modulo that larger modulus on the
part of each real slot with prescribed half. Check both
directions of this equivalence, especially for negative
integer lifts. Require a surviving point in each of the
two obstructing corner rectangles, and in every interior
tile of side \(N/2^{120}\). Bound how many leading parameter
cells must remain occupied after such a filter, before any
XOR. Compare one dense word per occupied cell with the
remaining calendar. Do not infer a bound for a different
kind of data structure.

Test on all signed points in the clipped panels at
\(N=128,256,512\), \(n=4,8\), the same odd factors,
and the first two earlier origins. For \(r=1,\ldots,5\)
compare counts on each slot, half and low start class to
the new single congruence. Separately count mistakes from
omitting \(ih\), using a residue of \(z\) as the start,
or treating the low condition as exact equality when
\(h>2^r\). Include raw negative slots and both branches.
Check physical exponents, clocks and areas with directed
rational bounds. Run only the new arithmetic.

### Even 6,790,000 additional low start bits leave the grid full

Fix \(C,b\), branch \(\epsilon\), half \(\sigma\) and any
\(a_0\bmod2^r,\ 0\le r\le6790000\). For each integer \(i\)
restrict the real phase to
\[
       i+\sigma/2\le (S-E_C)/F<i+(\sigma+1)/2 .
\]
On that region the single test
\[
           S=E_C+T(a_0+ih)\pmod {2^rT}                       \tag{3}
\]
is equivalent to a mixed match with slot \(i\), start half
\(\sigma\) and \(a=a_0\bmod2^r\). Indeed the congruence makes
\(z=(S-E_C)/T\) integral, while the real interval gives
\(i=\lfloor z/h\rfloor\), \(a=z-ih\in[0,h)\) and its half.
This includes negative lifts. Omitting \(ih\) instead fixes
the low bits of \(z\).

In the [mixed rectangle proof](prime_norm_half_lottery_whole.md)
replace \(A=4N\) by \(A'=2^r4N\), \(T\) by \(T'=A'O\).
The new target agrees modulo \(O\), so the same odd graph
energy and \(\lambda\) apply. The [primitive phase bound](prime_norm_half_uniform.md)
holds at every dyadic conductor for the translated integer
right side. At \(l\mid A'\), \(h'=lO\), the sum of the
interval block norms for nonzero frequencies is bounded by
\[
   2\sqrt{h'N}+(1+\log h')h'/\sqrt O
                  <2^{30}\sqrt{lT'} .
\]
Here \(N\le A'\), \(l\le A'\) and \(\log T'<2^{28}\).
The axis bound uses \(N\sqrt l/A'\le\sqrt{T'}\), and the
number of conductors is below \(2^{28}\). Thus the same
absolute error \(2^{110}\sqrt{T'}\) holds. On each tile
of side \(N/2^{120}\), even at maximum \(r\),
\[
   \lambda N^2/(2^{240}T')>2^{110731991},
   \qquad 2^{110}\sqrt{T'}<2^{110730393}.
\]
We used \(\lambda>1/16\) and \(\operatorname{bits}(T')\le
221460565\). Each tile within a given real half-slot contains
matches for **every** low start pattern, without GRH. For the
two corner rectangles in the 30-bit counterexample, simply
take smaller aligned tiles inside them. Thus the leading-bit
obstruction survives even if the reader also knows that many
low start bits. The two enclosed starts can still differ.

There is also an occupancy count for a shared grid. On one
branch the \(n\) half-slot annuli for bounded \(i\) from zero
through \(n-1\) have total area
\(\pi nF/(8\sqrt3)>\pi N^2/(16\sqrt3)\). Omit all fine
tiles touching a boundary. The previous count of fewer than
\(2^{130}\) boundary tiles per annulus, times \(n\), loses
less than \(2^{-80}N^2\). The remaining tiles lie within
the common clip, and are contained in individual \(G\)-cells
because the grids are aligned powers of two. Each therefore
gives an actual hit of (3). At least \(.113G^2\) distinct
leading cells are occupied on **one** branch for each choice
of half and low residue. At width 25 this exceeds
521,120,520,082,294,833 cells. Streaming a 251-bit word for
each would take over 51,094,238 seconds at 320 decimal GB/s.
The count precedes parity cancellation and does not require a
particular implementation to emit a whole word for each cell.
A procedure returning just the matches for an exact start
would face a different task.

### Raw counts and price

For all \(C,b\) use the common clip \(I_0\) before checking
\(a\). The two branch rectangles have total area
\(2I_0/\sqrt3+O(N)\) in parameter units, by completing the
squares separately. For example each side length differs
from \(2\sqrt{I_0/c}\) by less than four, \(c=6,8\), so
the error is below \(64N\). Every mixed point selects one
start. The same rectangle bound divided by \(h\) gives,
for the ideal uniform start,
\[
 \mathbb E_a\,\#\text{raw matches}
 \le \frac{4\mu}{\pi}\,\frac{I_0}{F} + 2^{-80}n
 <3.22287n,\qquad
 \mu<.999992314219386400 .
\]
Indeed \(I_0/F<81n/32+2/h\), and the directed
[wheel mean](prime_norm_half_occupied.md) and
\(\pi>3.14159\) suffice. This compares with \(3.36n\) on
the previous ordinary box. Every annulus hit remains present,
so the earlier in-range cap still applies separately.

Under Dirichlet GRH there are over \(2^{166096420+884}\)
proof-eligible prime anchors per slot at fixed slope and
accepted residue modulo \(2DW\), as in the
[period sampler](prime_norm_half_lottery_period.md).
The relabeling and clip preserve all labels. Assume zero
prior exclusions and keep the ordinary extra, distance,
proposal and finite-start charges and .002002 execution
loss. At width 25 the capacity-ten success bound uses
\(Z(11-Z)\le30[1\le Z\le10]\) and the original unconditional
over-draw moments under GRH. It exceeds .82291974 before
a report cap. No class-concentration debit is needed in this
calendar, since those estimates only bound the size of an index.

The 365-day budget includes a 75-day reserve, 10,800 seconds
of setup, 2,411–12,049 seconds for at most 6,253,088,477 input
bytes, .001 seconds per slot, bit and packed visit. For each
of the [trace-three proof and signed replay](prime_cube_compact.md)
charge 546,864,323 squares at .0066899224 T4 seconds and
761,535,842 linear operations at 0–.001 seconds. This leaves
16,126,010–17,658,720 seconds. Charge .005 seconds per
reported pair through each separate cap and subtract
\(3.22287n/\mathrm{cap}\) once by Markov, using coupling
for the finite sampler.

| Common clip cap | Conditional floor | Seconds left |
|---:|---:|---:|
| \(10n\) | .50063274 | 14,448,288–15,980,998 |
| \(11n\) | .52993156 | 14,280,516–15,813,226 |
| \(16n\) | .62149037 | 13,441,655–14,974,365 |

These are requirements for a provider of all pairs or a
certified overflow. The report price is hypothetical.
Finding the matches, including all unsuccessful work,
constructing and checking the wheel and proposals, memory
traffic, decoding and retries have to fit the remaining
allowance. No affordable provider was found. The
[direct schedule](prime_near_precision.md) still models
139,017–159,354 years for 50% on one M4 thread and one T4
at the pilot prices with independent final survivors.

### Replay

Run [the script](prime_norm_half_lottery_relabel.py)
with the [offline single-thread environment](prime_norm_half_mix.md).
Two prime-researchers independently worked on the order,
capacity, clipping, moment and rounding arguments. All
measurements below concern arithmetic identities or controls.

* After the stopped clip assertion, 44 panels, 12,766 mixed
  points, 4,095 in-range occurrences and 4,416 positive-count
  checks passed. Of 836 miniature words, 565 were nonzero.
  Missing the carry changed 12,753 addresses. Dropping the
  inverse changed 389, the low-only cut changed 4,825
  decisions, and using the first half for all starts changed
  2,700 slots.
* The 1,040 quartic and 1,040 shortened products agreed with
  integer counts. The plain shorter wrap changed 411 answers.
  All 15 full ranks, 12 nilpotent panels, 34,905 scalar trace
  entries and 162 physical field decoder round trips passed.
  The trace dual was \(1+\alpha\). All 40 distinct origin
  panels violated the original overly strong clip assumption.
* All 96 slope endpoints, 37,440 midpoint checks and 768
  phase cells passed. The largest sampled midpoint arithmetic
  error before the half adjustment was .037110 or less.
  Switching the half changed 36,996 rounded answers. These
  samples supplement the error bound on the entire clip.
* All 60 partial-start panels agreed over 4,981 nonempty
  groups, with 636 negative occurrences before the five
  bit-depth replays. Omitting the slot shift changed 11,562
  membership tests. Equating the low class to the whole
  start missed 1,991 occurrences across the replays.
* Four low-priority M4 runs including the stopped one used
  **6.68 CPU seconds**, 7.56 summed wall and 58,572,800 bytes
  peak RSS. No accelerator, cloud or target-size prime tests.
