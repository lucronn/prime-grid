# Rank of the actual parity sequences

The [dyadic formulas](proof.md) have a limit on their possible
extension to exact scalar recurrences. Write
\[
 F_h(u)=\sum_X c_X(1+u)^{(X-5)/8},\qquad
 \Gamma_h(z)=\sum_X c_X(1+z)^{\log_{25}(X/5)} .
\]
For \(L\ge1\), take rows and columns \(0\le i,j<L\). We have
\[
 \boxed{\displaystyle
 \operatorname{rank}_{\mathbf F_2((u))}
    (F_{2+i+j}(u))_{i,j} \ \ge\ L-20.} \tag{1}
\]
In the multiplicative coordinate the ranks of
\((\Gamma_{h_0+i+j})_{i,j}\) over \(\mathbf F_2((z))\) are unbounded
in \(L\) for every fixed \(h_0\ge2\).

These results concern a single fixed linear evolution that would
recover the complete series over successive heights. They use the
actual XOR after all palindrome cancellations. The finite-precision
single-mode approximation in the dyadic formulas is consistent with
both statements.

## A large signed index every twelve heights

Put \(\alpha=(5+\sqrt{-7})/2=\sqrt8\,e^{i\theta}\) and write
\[
 \alpha^r=(X_r+V_r\sqrt{-7})/2.
\]
For every odd \(r\ge3\) with \(7\nmid r\), these give an odd
raw count at \(h=(3r-1)/2\). Indeed
\(X_r^2+7V_r^2=2^{3r+2}\). The traces start at 2, 5 and satisfy
\(X_{r+2}=5X_{r+1}-8X_r\), so \(X_r\equiv5^r\equiv5\bmod8\).
The coefficient \(V_r\) is odd by the same recurrence from 0, 1.
Also \(V_r\equiv r(5/2)^{r-1}\bmod7\) by binomial expansion.
Thus \(7\) occurs exactly once in \(7V_r^2\) and all other
prime exponents are even. Apply the [raw count](../palindrome/proof.md).

Among twelve consecutive heights starting at 4 or later, four
correspond to consecutive odd \(r\). At most one of those four is
divisible by 7, so two admissible values differ by 2. As
\(\cos(2\theta)=9/16\),
\[
 \cos^2(r\theta)+\cos^2((r+2)\theta)\ge1-9/16=7/16 .
\]
Consequently at one of these heights
\[
 |X_r|=2^{h+3/2}|\cos(r\theta)|\ge (\sqrt7/2)2^h,\qquad
 |(X_r-5)/8|\ge 2^{h-3}.
\]
The second inequality follows from \(\sqrt7/2>1+5/16\).
This construction deliberately uses a known small underlying prime
to certify noncancellation in the raw sequence.

## A nearly full finite rank in the additive coordinate

Set \(Y=1+u\). Each \(F_h\) is a nonzero Laurent polynomial in \(Y\)
by the exact cutoff proof. Let \(D_h\) be the largest absolute exponent
of \(Y\) in it. We have \(D_h\le 2^h\) for \(h\ge2\).
A common bound \(M\) on absolute exponents for the entries of a
linear relation gives
\[
 a_r F_{n+r}=\sum_{j<r}a_j F_{n+j},\quad a_r\ne0
 \quad\Longrightarrow\quad
 D_{n+r}\le 2M+\max_{j<r}D_{n+j}. \tag{2}
\]
Indeed the largest and smallest exponents add under multiplication
of nonzero Laurent polynomials, and addition can only shrink the
outer range.

Suppose the \(L\)-column Hankel matrix is singular and column \(r\)
is the first dependent one. Then \(r\ge1\) and a recurrence of
order \(r\) holds for \(n=2,\ldots,L+1\). Its upper left \(r\)-square
is nonsingular. Otherwise a nonzero combination of the first \(r\)
columns would vanish on the first \(r\) rows. That combination
itself follows the same recurrence through the remaining rows by
shifting indices, so would vanish identically.

By Cramer's rule the recurrence coefficients can be taken to be
determinants of \(r\)-square matrices using the first \(r\) rows
and columns selected from \(0,\ldots,r\). Thus we may take
\[
 M=\sum_{i=0}^{r-1}2^{2+i+r}<2^{2r+2}.
\]
Write \(K=L-r\). The last height in the recurrence is
\(H=L+r+1=2r+1+K\). Applying (2) from height \(2r+2\) onward
bounds \(D_n\) through \(H\) by \(2^{2r+1}(1+4K)\).
If \(K\ge21\), one of the final twelve heights has
\(D_n\ge2^{H-14}\), giving \(2^{K-14}\le1+4K\), impossible
already at \(K=21\) and thereafter. Hence \(r\ge L-20\), proving
(1). For example \(L=83048201\) uses heights through 166096402
and forces rank at least 83048181.

## Infinite rank in the multiplicative coordinate

Consider finite sums of characters
\[
 \mathcal E(a)=(1+z)^{\log_{25}(\pm a)}
\]
where \(a\) is a positive rational with odd numerator and denominator
and is congruent to \(1\) or \(-1\) modulo 8. Choose the sign making
it 1 modulo 8. These characters multiply by multiplying labels.
The correspondence is injective since a positive rational cannot
be the negative of another positive rational. Distinct characters
are linearly independent over \(\mathbf F_2\). Separate their
exponents modulo a sufficiently large power of two, then use the
triangular polynomial basis \((1+z)^i\) at that precision.

For a nonzero finite sum let \(H(f)\) be its largest surviving
label in the usual real ordering, and put \(H(0)=0\). Then
\(H(fg)=H(f)H(g)\) and \(H(f+g)\le\max(H(f),H(g))\), with equality
for unequal heights. In particular \(H(\Gamma_h)=\max |X|/5\)
on the odd counts. It follows that \(M_h=2^{-h}H(\Gamma_h)\)
has a finite positive limsup \(C\), by the twelve-height bound
and \(|X|<2^{h+3/2}\).

If the Hankel ranks on any tail were bounded, a nonzero recurrence
\(\sum_{j=0}^r a_j\Gamma_{n+j}=0\) would hold for every \(n\) on
that tail, with each coefficient a finite character sum.
Indeed the columns of the infinite matrix have bounded rank and
all its entries are finite sums. Select a basis of columns and
a nonsingular minor on finitely many rows, then clear denominators
by Cramer's rule.

The positive numbers \(2^j H(a_j)\) for nonzero coefficients
are pairwise distinct because the labels have odd numerator and
denominator. Take \(j_*\) giving their maximum and a subsequence
with \(M_{n+j_*}\to C\). On that subsequence all other shifted
values have limsup at most \(C\). Eventually the term at \(j_*\)
has strictly larger height than every other term in the recurrence.
It cannot cancel, a contradiction.
