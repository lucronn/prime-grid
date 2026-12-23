# A finite calculation for two parts of the prize-size parity

Let \(m=332192808\), \(N_u=1+2^m u\), with \(u\) odd and \(0<u<2^{28}\).
The [tower identity](../tower.md) expresses a prime screen in terms of
\(t=\Delta(q)=\sum_{x>0\ {\rm odd}}q^{x^2}\) over \(\mathbf F_2\).
Write \(F(q)=t\sum_{a\ge1}t^{4^a}\) and \(F(n)=[q^n]F(q)\).
The sought bit is \(F(N_u)\). The two partial sums below each admit a
calculation on small integers simultaneously for every \(u\).
They overlap and should be used separately. Each leaves terms unresolved.

## A complete prefix of the Catalan expansion

Let \(k\ge1\), \(D=2^k\), and \(M=4D\). The computations use
\(k=20,22,24\). Put \(A=m/4+7\) and require \(2A+D+1\le m\) and
\(k+1\le2A\). Write \(U\) for selecting even coefficients and halving
their indices. It commutes with substitution of \(\Delta\).

For a representation \(N_u=x^2+y^2\) with positive odd \(x\) and positive
even \(y\), let \(a=v_2(y)\). When \(A<a<m/2\), \(x^2\equiv1\bmod 2^{2a}\)
forces \(x=1\) or \(x\ge2^{2a-1}-1\). The second exceeds
\(2^{m/2+14}>\sqrt{N_u}\) and the first requires \(a\ge m/2\).
For \(a\ge m/2\) the same argument modulo \(2^m\) gives \(x=1\).
This contributes exactly when \(u\) is a square. Hence all the remaining
work comes from
\[
 U^m\left[V_\infty(t)\sum_{a=1}^A t^{4^a}\right],\qquad
 V_\infty(\Delta(q))=\Delta(q)(q^{-1}+q).
\]
Substitute \(t=\Delta(q)\) after extraction and read the coefficient
of \(q^u\). The extra term with \(q\) contributes zero at the specified
indices.

Let \(Y_i^2=V_i=t/X_{i,1}\) in the [Lambert tower](conjugates.md).
In the [merged path formula](../tower-rank/merged.md), write \(r\)
for the sum of all Catalan choices and \(H_r\) for their series by
weighted sum. Cutting the tower at layer zero gives
\[
 Y_\infty=\sum_{r\ge0}t^{-r}H_r(t^2),\qquad
 \boxed{\displaystyle\sum_{r<D}t^{-r}H_r(t^2)=Y_k}.
\]
To verify the finite identity, use the two-state product for \(H_r\)
with \(z=t^2\) and its weighting variable set to \(t^{-1}\).
Let \(v_j=t^{2^j}/X_{j,1}\). Then \(v_0=1\) and
\(v_{j+1}=h_j/(1+h_j)\) with \(h_j=h_j(t)\). The lower row of matrix
\(j\) is \((v_jv_{j+1},v_j/v_{j+1})\).
Multiplying on the left by \({\rm diag}(1,1/v_j)\) and on the right
by \({\rm diag}(1,v_{j+1})\) makes the diagonal entries 1 and the
off-diagonal entries \(v_{j+1}\). These basis changes telescope.
The initial row \((1,1)\) is a left eigenvector. The resulting product
is \(\prod_{j<k}(1+h_j)^{-1}=Y_k\), as asserted.
Thus replacing \(V_\infty\) by \(V_k\) includes **every** path with
\(r<D\) for all the remaining shifts, by Frobenius.

For scale, the \(k=24\) prefix includes at least \(2^{2796198}\)
legal paths even at \(u=1,a=2\). Choose \(r=16777212\), so the
required binary weight is \(2^{m-2}+8388602\). At the highest
weight \(2^{m-2}\) take zero, leaving two copies of the next weight.
With \(c\) available copies, a choice \(j\) leaves \(2(c-j)\)
at the next step. Starting at \(c=2\) with even cumulative choices,
either block \((0,3,1,1,1)\) or \((1,1,0,3,1)\) returns to that
state and adds 6 to the total. The choice 3 occurs at \(c=4\) with
incoming power 1 modulo 4, so the Lucas test passes. After 2,796,198
blocks, finish this part with \((1,2)\), which takes the total to
16,777,191. The last choice 2 sees incoming power 3 modulo 4.
Fill the remaining 21 set bits of 8,388,602 with ones. All unspecified
choices are zero and the two ranges of indices are disjoint.
These paths demonstrate the scale of the sum. Their parity can cancel.

## Why the long chain of even sections stops changing

Equation (1) in the merged formula gives, for arbitrary integral \(e\),
\[
 U(t^e H_r)=
 \sum_{\substack{0\le a\le r,\ a\subseteq 2r+1\\ e+a\ {\rm even}}}
 t^{(e+a)/2} H_{r-a}.
\]
The subset test refers to binary digits. If \(e>0\), the next exponent
stays positive and \(e+r\) strictly decreases, so every such branch dies
within \(e+r\) steps. When \(e=0\), the term with \(a=0\) repeats and
all other terms have positive exponent and smaller sum. Thus \(U^r H_r\)
is fixed by \(U\).

For each shift the input is
\[
 t^{4^a}V_k=t^{1-2D+4^a}(h_k+h_k^2),
 \qquad h_k=H_D .
\]
Only \(h_k\) survives the first even section since \(1-2D+4^a\)
is odd. Starting with \(e=1-2D+4^a,r=D\), after
\(L=\max(k+1,2a)\) transitions each exponent is at least
\(e/2^L>-1\), hence nonnegative. Its sum with the remaining \(r\)
is at most \(e/2^L+D\le D+1\) by summing the geometric weights of
the choices. The result is fixed by \(U\) after \(L+D+1\le m\)
steps. This removes the dependence on the enormous value of \(m\)
for this part of the calculation.

This limit also explains the missing information. The prefix gives
the same output for every sufficiently large \(m\) divisible by four
at fixed \(k\), since the branch constants derived below no longer
depend on \(m\). Any variation with that exponent must come from the
remaining terms. For example, at the actual \(m\) and \(k=24\) the
prefix including the square term gives 1 at \(u=1\). But
\(1+2^m\equiv24929\bmod257^2\), divisible exactly once by 257,
and \((1+2^m)/257\equiv6\bmod7\) cannot be a square. Thus the raw
bit is 0 here and the missing contribution is provably 1.

## Recovering a fixed series by its branch constants

Work in the field \(K_{k+1}\) and use the [elementary conjugate and
residue formulas](conjugates.md). For \(P_c\), apply the automorphism
indexed by the odd integer \(c\) and take the constant term. Sections
commute with these automorphisms. Indeed the decomposition
\(f=f_0^2+t f_1^2\) is unique in Laurent series. It exists in the field
because the extension of \(\mathbf F_2(t)\) is finite separable,
\([K_{k+1}:K_{k+1}^2]=2\), and \(t\) is not a square. Taking even
sections preserves the constant term on every branch, even for Laurent
series.

All fixed series used here are regular at finite places. For the prefix
this follows after the preceding \(L\) steps from the nonnegative
exponents and the integrality of each \(h_j\). Two such \(U\)-fixed
elements with equal constants on all branches must coincide.
Otherwise the binary span of the conjugates of their difference is
a nonzero finite vector space of fixed series with zero constants.
The Galois group has power-of-two order, so its action on the odd
number of nonzero vectors has a fixed nonzero vector. That vector
lies in \(\mathbf F_2(t)\) and is regular at every finite place. A
polynomial fixed by \(U\) is constant, and its zero constant term
gives a contradiction.

For \(c\) odd let \(b\) be the representative of \(\pm c\bmod M\)
between 1 and \(2D-1\). On that branch
\[
 1/X_{k,b}=X_{k,2D-b}/t^{2D}.
\]
Use \(t^{-2D}=q^{-2D}(1+O(q^{16D}))\). Below degree \(2D\) the
series \(X_{k,2D-b}\) contains precisely the odd multiples of \(2D-b\).
Also \(t\sum_{a=1}^A t^{4^a}\) agrees with \(F(q)\) through that range.
Hence the required branch constant is
\[
 \boxed{\displaystyle R(b)=
 \bigoplus_{\substack{j>0\ {\rm odd}\\j(2D-b)<2D}}
 F(2D-j(2D-b)).}
\]
Changing from \(t\) to \(q\) preserves this Laurent constant because
\(t=q\) times a square unit, so \(dt/t=dq/q\). More generally the
formal residue substitution rule gives this statement for any
coordinate of this form. One can lift the unit to an integral series,
apply the ordinary formal residue rule in characteristic zero, then
reduce modulo two.

## Cyclic division and the final divisor sum

For odd \(b<2D\) define
\[
 \alpha_b=\sum_{d>0,\ d\equiv\pm b\bmod M}\frac{q^d}{1+q^d}.
\]
Each \(\alpha_b\) is fixed by \(U\), since every \(d\) is odd. Its
constant on \(P_c\) is \((c-1)/2+\lfloor cb/M\rfloor\bmod2\).
Find bits \(g_b\) with \(\bigoplus_b g_b=0\) so the constants of
\(\sum g_b\alpha_b\) are \(R\). The even sum ensures the constants
are unchanged by \(c\mapsto c+M\) or \(c\mapsto-c\).

Let \(b_i\) represent \(\pm5^i\bmod M\), and put
\(v_i=\lfloor5^i/M\rfloor\bmod2\). Since
\(v_2(5^{2^j}-1)=j+2\), proved by repeated squaring, \(b_i\) visits
each class once for \(0\le i<D\), and \(v_{i+D}=v_i+1\).
On \(P_{5^i}\) the constant of \(\alpha_{b_j}\) is \(v_{i+j}+v_j\)
by reducing the product and accounting for a possible sign.
Taking successive binary differences gives
\[
 R(b_i)+R(b_{i+1})
  = \bigoplus_j g_{b_j}\,w_{i+j},\qquad w_i=v_i+v_{i+1}.
\]
This is cyclic convolution with the reversed unknown vector. The
\(w_i\) have odd sum, so their polynomial is a unit modulo
\(x^D+1=(x+1)^D\). The unique solution has even sum by summing the
equations. The difference equations suffice since the original row at
\(i=0\) vanishes on both sides. This proves the identity on every branch
and hence equality of the series. In the program an inverse \(g\)
computed at half length is lifted using \(wg^2\) at double length.

For each odd \(u\), the partial contribution in the original coordinate
is therefore the XOR of \(g_b\) over positive divisors \(d\mid u\)
with \(b\) representing \(\pm d\bmod M\). For the complete prefix add
the known indicator of an odd square \(u\). This computation involves
only integers of manageable size. The remaining path totals \(r\ge D\)
can still change the answer.

## A different cut for an independent comparison

The first experiment stopped at layer \(k\) rather than layer zero.
It retained \(r<D\) and exactly the weighted sum \(n=2^{m-k-2}u\)
of the upper choices in the merged formula. After square rooting
\(V_\infty=Y_\infty^2\), the resulting child exponent is \(r-2^{2a-1}\).
Thus the even-section output for this part is
\[
 \sum_{r<D} w'_r\, U^{m-k-2}H_r,\qquad
 w'_r=\bigoplus_{a\ge1}[t^{r-2^{2a-1}}]Y_k^{1+2r}.
\]
Here \(m-k-2\ge D\), so each term stabilizes. Only degrees below
\(D\) enter \(w'_r\), allowing \(Y_\infty\) in place of \(Y_k\).
Changing variables to \(s=t/Y_\infty^2=q/(1+q)^2\) in the constant
term, again with \(dt/t=ds/s\), gives
\(w'_r=[s^{2r+1}]F(q(s))\) after squaring.

For \(b=2v+1<2D\), the adjacent-bit values of \(h_j(P_b)\) give
\[
 H_r(P_b)=\binom{v+r}{2r}\bmod2=[q^{2v+1}]s^{2r+1}.
\]
Indeed the product formula demands
\(v_j\oplus v_{j+1}\oplus r_{j+1}=1\) at each set bit \(j\) of \(r\).
In adding \(v+r\), assuming the earlier Lucas tests have passed,
the outgoing carry at bit \(j\) is \(v_j r_j\). If the incoming
carry is 1, the previous set bit requires an odd sum here and
therefore \(v_j=r_j\), proving the carry rule inductively.
The next Lucas test is exactly the displayed digit condition.
The coefficient expression follows by expanding
\(q^{2r+1}(1+q)^{-4r-2}\) modulo two.
Consequently these branch constants are simply \(R(b)=F(b)\).
The same cyclic division applies. This is the computation saved
in the original [aligned record](result.json).

## Replay

The [small checks](test.py) use integer ballot coefficients and dense
binary elimination for both cuts. The [production calculation](contract.cpp)
uses carryless multiplication. The [driver](run.py) checks a sample of
floor sums and divisors independently, checks the full convolution
residual, and compares to both previously verified sieve masks.
The [prefix record](prefix.json) includes timings, output hashes and
the number of mismatches on proven zeros. The [saved kernel](prefix.bits)
has one bit per odd \(b\), in order with the low bit first in each byte.
The original aligned run used an earlier version of the same program
before adding the prefix option. Each replay checks the original
arithmetic results with the updated source.

~~~sh
nice -n 19 python3 -B run.py --prefix
nice -n 19 python3 -B run.py
nice -n 19 python3 -B conjugates.py
~~~
