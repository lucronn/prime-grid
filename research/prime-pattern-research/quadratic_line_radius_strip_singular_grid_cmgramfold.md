# Palindrome folding in the symmetric join

## Protocol · 2026-12-19

Use the [two-letter Gram form](quadratic_line_radius_strip_singular_grid_cmgram.md).
Propagate the position and closed weight of a palindrome after adding
the same letter to both ends. Predict a two-variable recurrence in
the angle about that letter's fixed point and the closed unit.
For an inner length \(l\) and \(s\) terminal copies of the new letter,
predict that the position obtained by applying just one ordinary
branch is off at exactly bit \(l+s+1\), and the analogous closed
weight exponent at bit \(l+2s+1\). Check the same weight prediction
after normalizing at that fixed point. Compare with direct closed
Möbius walks for all palindromes through length nine, then ten
through thirteen. Test both centers, both constant cycles, and
the first wrong bit up to a finite precision.

At depth \(h\), fold both sides of a join using inner lengths at
least \(h\). Predict that the four choices fall into two pairs by
their exponent modulo four, equal outer letters or unequal ones.
Within the unequal pair predict an exponent difference of order
\(2+v_2(x-y)\) for the two inner terminal slopes. For the equal
pair replace \(y\) by a fractional involution given by the symmetric
matrix of the form composed with \(bV-U\). Check both formulas,
the choice of the pair for target zero and the cancellation at
each shorter width. Compare the unrestricted join with cone power
traces at \(h=2,3,4,5\), then \(6,7,8\). Freeze the angular shift,
delete the diagonal involution and suppress the first separating
bit as negative controls. Reject each identity on one mismatch.
Price the explicit surviving inputs even when the short test
succeeds. No production powers, training, labels or accelerator.

## One fold at every precision

Write \(M_-=U,\ M_+=V\) as in the Gram proof, with multipliers
\(\sigma_-=1,\ \sigma_+=b^2/5\). Thus
\(\sigma_e\det M_e=2\). Let \(w\) be a nonempty palindrome of length
\(l\). Its matrix is self-adjoint for \(H\) and its odd eigenvalue
\(\lambda_w\) has eigenline \((x,1)^{\rm t}\), where \(x\) is the
closed slope. The closed unit is
\[
 W=\lambda_w^2\prod_{j\in w}\sigma_j,\qquad
 \delta=2^l/W .
\]
By the determinant identity, \(\delta\) is the ratio of its second
eigenvalue to the first. These variables need no history-length
cutoff. A one-letter palindrome starts at that letter's fixed
slope and weight. The even seed \(ee\) has the same slope and
the square of the one-letter weight.

Use the cyclic angle \(X(x)\) of the Gram proof. For the new letter
\(e\), let \(x_e\) be its fixed slope and \(\alpha\) its closed unit
there. Put
\[
 T=X(x)\ominus X(x_e),\qquad
 \eta=2/\alpha,\qquad D(t)=1+20t^2 .
\]
Here \(u\ominus v=(u-v)/(1+20uv)\). Relative to the fixed slope,
the form is a unit multiple of \(\operatorname{diag}(1,20)\)
and the input line is \((1,T)^{\rm t}\). Indeed first change
\((x,1)\) to \((1+Bx,\lambda x)\) with the scale \(\lambda\)
of the Gram proof, then take the basis
\((1,X(x_e)),(-20X(x_e),1)\). Self-adjointness of \(M_e\)
makes it diagonal in this basis, with eigenvalue ratio \(\eta\).
An ordinary branch maps \(T\) to \(\eta T\).

In the same coordinates the normalized matrix of \(w\) is its
orthogonal projector plus \(\delta\) times the complementary one.
For \(ewe\), remove \(\lambda_w\) and both leading eigenvalues
of the added letters. The result is
\[
 \frac{1}{D(T)}
 \begin{pmatrix}
  1+20\delta T^2 &20\eta(1-\delta)T\\
  \eta(1-\delta)T&\eta^2(\delta+20T^2)
 \end{pmatrix}.
 \tag{1}
\]
Define
\[
 k=\alpha D(\eta T)/D(T),\quad
 T_e=\alpha+4/\alpha=\begin{cases}-3&e=-,\\1&e=+.\end{cases}
\]
The latter values follow from \(\sigma_e\operatorname{tr}(M_e^2)\).
Multiplying (1) by \(\alpha\) gives trace \(k+\delta(T_e-k)\)
and determinant \(4\delta\). Thus its odd eigenvalue \(\mu\) and
the new angle \(R\) and closed unit \(W'\) are given by
\[
 \begin{aligned}
 \mu+4\delta/\mu&=k+\delta(T_e-k),\\
 R&=\frac{\eta(1-\delta)T}
 {D(T)\mu/\alpha-\eta^2(\delta+20T^2)},\\
 W'&=W\mu^2.
 \end{aligned}                                                    \tag{2}
\]
The denominator of \(R\) is odd. The scalar equation has a unique
odd root by contraction, or Newton lifting with odd derivative.
Translate \(R\) back by \(X(x_e)\) using the cyclic law. Its index
is added to \(i(x_e)\). The index can be decoded one bit at a time
by successively doubling the generator and subtracting the current
multiple if the corresponding angle bit is set. No orbit table is
needed for one position. In the original slope coordinates the
normalized diagonal unit is \(W'/H(x',x')^2\) with \(X(x')\)
the translated angle. In the current fixed-point basis the
corresponding normalization uses \(D(R)^2\).

## Exact carry positions

Let \(s=v_2(T)\). This counts terminal copies of \(e\) before
the opposite letter on the periodic word, since each sign gives
one distinct history bit. Use \(s=\infty\) on a constant word
of that letter. The fixed point polynomial for (1) is
\[
 20\eta(1-\delta)T R^2+
 (1+20\delta T^2-\eta^2(\delta+20T^2))R-\eta(1-\delta)T .
\]
Its value at \(\eta T\) is
\(\eta\delta T(1-\eta^2)D(T)\). The divided difference between
any two integral arguments is odd. Hence
\[
             v_2(R-\eta T)=l+s+1 .
\]
The same valuation holds in the original slope and cyclic index
since each coordinate change preserves distances. In (2), subtract
the scalar equation evaluated at \(k\). The divided difference is
a unit, and
\[
 T_e-k-4/k=(\alpha-k)(1-4/(\alpha k)),\qquad
 \alpha-k=20\alpha T^2(1-\eta^2)/D(T).
\]
Consequently \(v_2(\mu-k)=l+2s+2\). Squaring gains one bit, and
taking the exponent of a unit in \(1+4\mathbb Z_2\) loses two.
This proves the exact orders
\[
 \begin{aligned}
 v_2\log_5\frac{W'}{W k^2}
 &=l+2s+1,\\
 v_2\log_5\frac{W'/D(R)^2}{\alpha^2 W/D(T)^2}
 &=l+2s+1 .
 \end{aligned}                                                    \tag{3}
\]
Indeed \(D(R)-D(\eta T)\) has order at least \(l+2s+5\) by the first
identity, so normalization leaves the leading error intact.
The constant word of the added letter has zero error. These are absolute
digit locations, with the low digit numbered zero.

## Cancel or select a sibling at a prescribed address

At \(h\) state bits and \(h+1\) group exponent bits, take two
inner palindromes \(P,Q\) of lengths at least \(h\), with slopes
\(x,y\) and closed units \(W_P,W_Q\). Add \(e\) to each end of
\(P\) and \(f\) to each end of \(Q\). Equation (3) then permits
the single ordinary branch and the weight \(W k^2\) at full
available precision. Write \(v_x=(x,1)^{\rm t}\). The four
joined exponents \(E_{ef}\) satisfy
\[
 5^{E_{ef}} =
 \frac{W_P W_Q}{H(x,x)^2 H(y,y)^2}
 \sigma_e^2\sigma_f^2\, H(M_e v_x,M_f v_y)^4
          \pmod {2^{h+3}}.                                         \tag{4}
\]
Here \(H\) denotes the bilinear form as well as its evaluation on
the slope lines. For example \(k=\sigma_e H(M_e v_x,M_e v_x)/
H(x,x)\). The denominators of the new closed units in the join
cancel their two output norms.

All four mixed forms in (4) are one modulo four. Modulo four
in the exponent, equal outer letters therefore give the common
residue
\[
      \log_5(W_P W_Q)-\log_5 H(x,x)^2-\log_5 H(y,y)^2 .
\]
Unequal letters add two, since \(\sigma_+=5\bmod8\).
An even target fixes the odd center to minus and picks one
of these two pairs. There is an exact test for the first bit
at which its siblings separate.

For the unequal pair the difference of the two mixed forms is
an alternating bilinear form, hence a constant times \(x-y\).
The coefficient is \(2A(1+m)-4B+4\), of valuation two since
\(A=3B-4\) and \(8\mid B\). Fourth powers gain two bits and the
unit logarithm loses two. For the equal pair, subtract the forms
after including one multiplier in each. By self-adjointness
and Cayley–Hamilton,
\[
 H(Uv_x,Uv_y)-\sigma_+H(Vv_x,Vv_y)
      =H(v_x,(bV-U)v_y)=4(q_2xy+q_1(x+y)+q_0).
\]
Indeed \(U^2=-U-2I\) and \(\sigma_+ V^2=-bV-2I\).
The entries of this last symmetric matrix divided by four have
\[
 \begin{aligned}
 4q_0&=B(bm+1)+b-1,\\
 4q_1&=B(a+2)-4,\\
 4q_2&=A(a+2)-4B .
 \end{aligned}
\]
Here \(q_1\) is odd, \(q_0\) even and \(4\mid q_2\).
Thus \(J(y)=-(q_1 y+q_0)/(q_2y+q_1)\) is a parity-preserving
involution. The two scalar-weighted forms are one modulo four.
Taking the fourth power after including the common denominator
in (4) again gives two extra digits before the logarithm.
The exact orders below are capped at \(h+1\) for finite data.
\[
 \boxed{\begin{aligned}
 v_2(E_{-+}-E_{+-})&=2+v_2(x-y),\\
 v_2(E_{--}-E_{++})&=2+v_2(x-J(y)).
 \end{aligned}}                                                   \tag{5}
\]

Suppose the wanted address has \(b_0\) trailing zeros and
\(d\) is the order in (5). At any width of at most \(d\)
exponent bits the two outputs cancel in a parity sum. At width
\(d+1\) they supply one hit exactly when the first \(d\) bits
of one output agree with the target. At greater widths a mismatch
in those \(d\) bits rejects both. Otherwise bit \(d\) of one
output selects the only possible sibling. For \(d<b_0\) this
tests only for zeros up to and including that bit. The remaining
high bits of the selected sibling must still be checked.
Cancellation at a shorter width alone cannot remove the siblings
at a wider requested address.

## Replay and remaining work

The [replay](quadratic_line_radius_strip_singular_grid_cmgramfold.py)
compared 760 folds including 576 in the larger lengths with direct
closed walks at fourteen slope bits and fifteen group bits. All
angles, closed weights, relative normalizations and error orders
matched. Ignoring the correction changed 380 positions and 494
weights. The two added-letter choices included 26 constant folds.

For \(h=2,\ldots,8\) take \(p=h+(h\bmod2)\), \(q=p+1\)
before folding and compare with the cone trace at \(p+q+4\).
All 1,016 trace slots matched, as did 2,704 difference orders
and 4,664 prefix comparisons. Replacing \(J\) by the identity
changed 442 orders. Suppressing the first separating bit missed
448 zero-prefix hits, counting the different widths separately.
Freezing the angular kernel at one changed 458 trace slots.
At \(h=8\), after selecting the center and the residue modulo
four there were 256 sibling pairs. Three cancelled at full
width, 85 failed earlier, and 168 needed a further check.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmgramfold.py
~~~

The run used .70 M4 CPU seconds, .71 wall and 27,918,336 bytes
peak RSS. The checks are deterministic. The independent cone
uses a different state representation. There is no model fitting
or prime-yield comparison in this algebraic test.

At the lag-22 split, remove one outer sign from each end of each
word. The inner lengths are 166490644 and 166490645 with the odd
center minus. Each has \(m_*=83245322\) free signs. Their last
\(m_*\) signs are unrestricted, so the low \(m_*\) bits of the
two positions are independent and uniform over the enumeration.
Exactly half of the \(2^{2m_*}\) pairs have opposite terminal
parities. Since \(J\) preserves parity these split at bit two
regardless of which outer pair was selected. Their first two
bits already agree with the target. Thus this procedure alone
leaves at least \(2^{166490643}\) further sibling checks, even
with zero cost for every earlier bit and for the two folded
input tables. Constructing them explicitly would already require
\(2^{83245322}\) entries per side. There is no affordable
complete evaluator or change to the testing and proof budget.
One further test is to iterate the sibling selection as an
aggregate over both inputs. The next fold would need to retain
the new residue condition along with the two normalized units.
