# A single projection per primitive central discriminant

## Protocol · 2026-12-19

In the [repeated-block bound](quadratic_line_radius_strip_singular_grid_cmspinlong.md)
replace the generating block by the primitive pure direction of
an arbitrary odd central palindrome. For its normalized spin
\((T,a_1,b_1)\) of length \(s\), put \(g=\gcd(a_1,b_1)>0\)
and \(A=(2^{s+2}-T^2)/g^2\). Predict that the same projection
at **one** threshold per \(A\) covers all longer odd centers
with that \(A\), including those with no shorter period. Recover
the least cyclic period from the order of the ideal at two of
discriminant \(-A\). Check whether using the entire trace
discriminant gives a wrong period. Seek an example missed by
testing for a repeated short block alone.

For \(K=166490646,\ W=1180672,2753536,\ D=K-W-1\), predict
simultaneous omission probability below \(2^{-200}\) over
every integer \(3\le l\le W-1024\), all five starts, all
\(A<2^l\) and all odd
\[
  K-W/2+2l+\max(0,l-W/2)+501\le s\le 2K-1 .
\]
Use a rectangular tent in a reduced lattice basis. Retain
both the single-long-side term and the area term. Check the
two parity cases at the ends of both affine pieces. Count
how many words a direct implementation still visits and
charge the error separately from answer acquisition.

Use all odd centers through length 11, then 13, 15, 17 and 19.
Compare the actual least period with reduction of the forms
at the two-adic root, including square contents. Check all
outer halves of lengths 1 through 3. Compare the direct fold
with the conic and all signed root congruences at a lower
odd threshold and the actual length. Verify zero cross by
literal word commutation. Check direct integer grid membership
and coverage by both lengths of the tent. Drop the content
rescaling and use a square tent of the shorter side as controls.
Reject an exact claim at its first discrepancy. No large powers,
training, accelerator or physical sieve.

## Which centers share the projection?

Let \(p+s=2K+1,\ p\ge2\) even. Write the inner spin
\((T,g a_0,g b_0)\), \(g>0\) with \((a_0,b_0)=1\).
Then \(a_0^2+5b_0^2=2A,\ A=7\bmod8\).
For outer spin \((t,a,b)\) take
\[
 c_0=(ab_0-ba_0)/8,\quad m_0=(aa_0+5bb_0)/2,\quad
 h=\pm(Ag t+Tm_0)/2 .
\]
The cross is integral because \(g\) is odd and the original
cross is integral. Also \(m_0=3g\bmod4\) by the signed join.
Thus the sign can always give \(h=1\bmod4\).
[The same two squares](quadratic_line_radius_strip_singular_grid_cmspinlong.md)
give, for \(H=2K+3\) and the full signed trace \(z\),
\[
               h^2+Az^2+80\cdot2^s c_0^2=A2^H .             \tag{1}
\]
At a zero cross the two palindromes commute. Unique recovery
then makes the full word periodic with period dividing \(s\),
excluded on the [primitive production shell](quadratic_line_radius_strip_singular_grid_cmspinaxis.md).
In particular
\[
    F=160(A2^H-h^2-Az^2)>0
\]
is a square for **every** eligible odd \(s\). If \(s\ge S\)
then \(h=\rho z\bmod 2^{S+3}\) with \(\rho^2=-A,\ \rho=1\bmod4\).
The equation for the projected pairs uses just \(A\) and the
lower threshold. Neither the length nor the number of possible
inner directions needs to multiply their count.

### Least period and content

In \(\mathcal O=\mathbb Z[(1+\sqrt{-A})/2]\) the element
\(\alpha=(T+g\sqrt{-A})/2\) has norm \(2^s\) and odd trace.
Its ideal is a power of one of the two invertible primes above
two, say \((\alpha)=\mathfrak p^s\). This follows by splitting
at two and excluding divisibility by both primes by the trace.
For fixed \(A,s\), this determines \(T,g\) uniquely because
conjugation exchanges the choices and the only units are signs.
The conventions are \(T=1\bmod4\) and \(g>0\).

The least cyclic period of the center is exactly the order
\(d\) of \([\mathfrak p]\). To see this take a generator
\((t_0+V\sqrt{-A})/2\) of \(\mathfrak p^d\) with \(t_0=1\bmod4\).
Both coordinates are odd by the same splitting argument.
Choose the sign of \(V\) by conjugation if needed so that
\(Va_0=1\bmod4,\ Vb_0=-1\bmod4\). Then
\((t_0,Va_0,Vb_0)\) is a valid [signed palindrome](quadratic_line_radius_strip_singular_grid_cmspinjoin.md)
of length \(d\). Its power \(s/d\) has the prescribed trace
and absolute pure multiplier by uniqueness. Normalization of
the first pure coordinate fixes the sign. Thus it gives the
original word, including \(d=1\). Conversely any generating
block of a shorter cyclic period dividing \(s\) is itself a
minus-centered palindrome by reversal and odd repetition count.
Its pure part is parallel to the same primitive direction,
so its trace and integral pure multiplier generate a power
of a prime above two. Its length must be a multiple of \(d\).

This argument includes nonfundamental discriminants. For example
at \(s=11,\ T=-3,\ g=7,\ A=167\) the period is still eleven.
A nontrivial content alone does not identify a repetition.
The order here can be checked by reduction at small sizes.
The probability bound uses no order computation at scale.

## The rectangular bound

Fix \(l\) in the protocol and let \(S\) be its displayed
threshold, \(u=\max(0,l-W/2),\ t_*=W-l\ge1024\). Use the
dyadic lattice for each \(A<2^l\) in the metric \(h^2+Az^2\)
with \(z=1\bmod2^D\). Its determinant in integer coordinates is
\(2^{D+S+3}\). Its minimum squared length is at least
\(2^{D+S+4}\) by the two factors of the norm as in the
[block proof](quadratic_line_radius_strip_singular_grid_cmspinlong.md).
Write \(\lambda_1\le\lambda_2\) for the lengths of a reduced
basis in the metric. Their product is at least
\(\sqrt A\,2^{D+S+3}\). Center at any eligible point in the
disk of radius \(R=\sqrt{A2^H}\), if there is one. Use integer
tent sides \(L_i=\lceil5R/\lambda_i\rceil\). Each coordinate is
bounded by \(4R/(\sqrt3\lambda_i)\le L_i/2\).

Put \(E=(H+l-D-S-4)/2=3W/4-l/2-u/2-250.5\).
The product and minimum estimates give
\[
 \begin{split}
 L_1 &\le 1+5\cdot2^E,\\
 L_1 L_2 &\le1+10\cdot2^E+25\cdot2^{3t_*/2-u-500}.
 \end{split}                                                \tag{2}
\]
Take \(P=2^b,\ b=\lfloor t_*/2\rfloor-160\ge352\).
The short side \(L_2<P^2\) follows from (2) and
\(E\le t_*-250.5\). On the long side \(2L_1<P^2\) does
**not** follow. For \(l\ge W/2\), \(E=t_*-250.5\) while
\(2b\le t_*-320\). This was the failure of the initial
unfolded estimate.

The elementary prime bound of the block proof applies already
at \(b\ge352\), since the error divided by \(P\) there is
at most \((b+2)2^{-b}+(b+1)2^{(1-b)/2}\).
Removing all prime divisors of \(A\) costs fewer than
\(2^{14}\) primes. This leaves \(J>2^{b-22}\) primes in
\((P,2P]\), using \(\log(2P)<2^{20}\).
A positive input \(F<2^{H+l+10}\) has fewer than \(2^{20}\)
of these divisors. Its character sum on a square exceeds
\(.9J\).

### Allowing the long side to wrap

Let the two lattice coordinates be \(x,y\), with \(x\)
along the shorter basis vector. For distinct retained primes
\(p_1,p_2\), put \(M=p_1 p_2\). The horizontal tent
\(w(x)=(1-|x|/L_1)_+\), periodized modulo \(M\), has
nonnegative Fourier coefficients by autocorrelation. Its
zero coefficient is \(L_1/M\). The sum of the **nonzero**
coefficients is exactly
\[
        \sum_j w(jM)-L_1/M=\frac{r(M-r)}{ML_1}\le1,
                      \qquad r=L_1\bmod M .
\]
The vertical tent has total Fourier mass one. Set its weight
to zero on any integer row tangent to the real ellipse \(F=0\).
There are at most two such rows, each with \(F\le0\) throughout.
This changes the vertical Fourier absolute sum to at most three,
since each deleted point costs at most one. Every wanted pair
retains weight at least \(1/4\). By the complete two-variable
twist bound, all nonzero horizontal frequencies together cost
at most \(12M\le48P^2\) per distinct prime pair.

If \(L_1=1\) the box has just one point and the claimed count
bound is immediate. Otherwise let \(v_1,v_2\) be the two basis
vectors and \(w_y\) the center plus \(y v_2\). In the metric,
\(\|v_1\|<5R,\ \|w_y\|\le6R\) for rows on the tent.
The discriminant of \(F(x,y)\) in \(x\) is
\[
       4\cdot160^2 A
       \left(2^H\|v_1\|^2-\det(v_1,w_y)^2\right).
\]
On retained rows it is nonzero and its absolute value is
below \(2^{2(H+l)+30}\) by these length bounds. Fewer than
\(2^{21}\) primes divide it. At every other prime the complete
horizontal sum of the character has magnitude at most one.
For a linear polynomial this is zero, and for a quadratic it
follows on completing the square by counting
\((x-y)(x+y)=c\) for \(c\ne0\).

After dividing by \(M\), the complete horizontal sum factors
into the two normalized prime sums. The distinct-pair average
with divisor \(J^2\) is thus at most
\[
                 (1/P+2^{21}/J)^2\le1/J
\]
in absolute value on each row, using \(J\le P,\ b\ge352\).
Summing the zero mode costs at most \(L_1L_2/J\), and the
diagonal costs at most another \(L_1L_2/J\).
The square-sieve multiplier \(4/.9^2<5\) now gives
\[
       \#\{\text{eligible projected pairs per }A\}
              \le 10L_1L_2/J+240P^2
              \le16L_1L_2/J+256P^2.                         \tag{3}
\]
All the primes enter a counting proof only.

### Simultaneous debit and the remaining work

Write \(C=6+\max(\lceil E\rceil,\lceil3t_*/2-u-500\rceil)\),
so \(L_1L_2\le 2^C\) by (2). A projected pair determines
at most one start per lag. Even after taking all \(A<2^l\)
and dividing by \(2^{W-75}\), the two exponents in (3) are
\[
    4+C-(b-22)-(t_*-75)\le-232,\qquad
    8+2b-(t_*-75)\le-237 .
\]
These inequalities and \(C<4b\) follow by checking the two
endpoints of each parity in each affine piece, for both terms
in the maximum. Over all lengths of the discriminant bound
and five groups the probability of losing any primitive term
is **below \(2^{-207}\)**. This does not assume independence
of the projected terms.

At fixed \(s\) the number of possible centers with \(A<2^l\)
is at most \(2^l\). Indeed the positive absolute coordinates
\(|a_0|,|b_0|\) lie below \(2^{(l+1)/2}\) and
\(2^{(l+1)/2}/\sqrt5\) respectively. They determine \(A\),
then \(T,g\) by uniqueness, and both signs by normalization.
Summing their free outer halves over all odd \(s\ge S\)
therefore covers a fraction at most \(2^{l-(S-3)/2}\).
Even the sum over \(l\) is below \(2^{-K/2+W/4-227}\).
More than half of the original \(2^K\) half words remain.
The extension broadens the proven error bound for truncating
a randomized evaluation, with no measurable reduction to
the end-to-end discovery price.

## Checks

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmspincore.py
~~~

The [replay](quadratic_line_radius_strip_singular_grid_cmspincore.py)
covered 1,023 centers and 613 distinct signed length and
discriminant pairs. The 14 shorter periods all agreed. Using
the full discriminant in place of \(A\) changed ten periods,
and 40 full-period centers had \(g>1\). All 14,322 direct
folds agreed, including 33 commuting cases. Failing to unscale
the cross changed 681 checks. There were 28,602 coordinate
checks in 3,660 grids, eight combining different lengths.
Imposing the shorter tent on both axes failed 14,112 coverage
checks. Ten folded horizontal weights, 1,082 complete rows
with 171 exceptional prime occurrences and four tangent rows
passed. The production comparisons used seven distinct endpoints
at each width. Independent paper review identified the failed
long-side inequality, checked the period statement and confirmed
the wrapped-frequency repair. Timed cost **.23 M4 CPU seconds**,
.24 wall, peak RSS 23,150,592 bytes. No production powers or GPU.
