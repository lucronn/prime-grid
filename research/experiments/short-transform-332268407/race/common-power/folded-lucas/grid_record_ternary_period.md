# Reading a large residue table from a small Prime Grid

The 3,862 eligible numbers of the form \(2^{27}-t^2\) in [Prime Grid](<../../../../../../Explore Prime Grid.html>) determine **all 43,046,721 entries** in a table at exponent **344,373,795**. Exactly 1,951 entries are nonzero. Each entry counts representations modulo three across an entire residue class. Individual primality requires more information. The [extension experiment](grid_record_ternary_insertion.md) includes a visible prime whose extension has a factor of seven even though its entry is one.

[Calculation and tests](grid_record_ternary_period.py) · [Representation theorem](grid_sphere_tree.md) · [Original search progression](grid_record_ternary_center.md)

A separate [proposed three-depth identity](grid_record_ternary_trace.md) passed exhaustive checks through height three and sampled checks through height five. Its general proof awaits review. The period argument below is independent of that proposal.

## Period and its limit

Let \(m\ge0,\ e=2m+3,\ h\ge1,\ b=3^{h-1},\ q=3b\). For each positive odd \(t\) coprime to three with \(N=2^e-t^2>0\), put
\[
 r(N)=\#\{(u,y)\in\mathbb Z_{>0}^2:4u^2+3y^2=N\}.
\]
For \(a=1\bmod3\), define \(F_e(a)\) to be the sum of \(r(N)\) over \(N=a\bmod q\), reduced modulo three. These are counts of leaves of the sphere tree. Even at a singleton a value one can mean four representations. The [binary count](grid_record_ternary.md) uses a different condition.

For every cell,
\[
                    F_{e+4b}(a)=F_e(a).
\]
More precisely on either progression \(m=m_0+2k,\ m_0\in\{0,1\}\), the scalar sequence in \(k\) has minimum recurrence polynomial \((X-1)^b\) over \(\mathbb F_3\) and exact period \(b\). The statement also holds for a fixed normalized cell \(z^2\bmod q\) defined below.

At the [first narrow query](grid_record_ternary.md) \(h=104795163\), the order would be \(3^{104795162}\). The target depth 166,096,428 is far shorter than one period. Period reduction alone saves zero steps at this precision. This lower bound applies to a fixed linear recurrence across depths. A method for just one specified depth could have different costs.

## Why the period divides b

Normalize the signed coordinates \((2u,y,z_{\rm physical})\) by \(2^{-m}\), calling the result \((x,Y,z)\), so \(x^2+3Y^2+z^2=8\). Choose the signs of the two units \(x,z\) to make both one modulo three. Changing coordinate signs only permutes the two choices for subsequent squared coordinates. Thus a branch with sign \(s\) may use
\[
           (x',Y',z')=(z,(sx-Y)/2,-(x+3sY)/2).
\]
Use \(X=(x-1)/3,\ Z=(z-1)/3\). Write \(\Delta\) for the sum over the four two-move pullbacks, minus the identity. With \(s,t\) the two signs the increments are
\[
 dX=-(x+sY)/2,\qquad dZ=-z/2-t(sx-Y)/4,\qquad dY=(2tz-sx-3Y)/4 .
\]
Work with functions modulo three in the binomial basis. Give
\(\binom Xi\binom Yj\binom Zl\) weight \(2i+j+2l\). Binomial functions here are integer-valued on 3-adic integers, including rational inputs with denominator prime to three. Products have weight at most the sum, by the integral product formula for binomial coefficients.

The operator \(\Delta\) lowers weight by at least two. To see this, expand shifted binomials by Vandermonde. For a 3-adic integer \(a\), \((1+v)^{3aX}=(1+v^3)^{aX}\) modulo three. The coefficient of degree \(i\) in \((1+v)^{aX}\) has binomial degree at most \(i\) in \(X\), by expanding in \((1+v)^a-1\). Consequently \(\binom{dX}i,\binom{dZ}i\) have weight at most \(i\) and \(\binom{dY}j\) has weight at most \(2\lfloor j/3\rfloor\). The constant shift term cancels because four equals one in the field. The only possible weight losses of one cancel as well.

* At index one for \(X,Z\), the terms linear in \(Y\) sum to zero over the signs.
* At index one for \(Y\), the constant is \(-s-t\).
* At index three for \(Y\), the weight-two terms come from \(X,Z\) with coefficients proportional to \(s,t\), respectively.

A function of \(Z\bmod b\) has weight at most \(2(b-1)\) by Lucas's binomial digit formula. Hence \(\Delta^b\) kills it and \((I+\Delta)^b=I+\Delta^b\) fixes it.

## Proving the exact order

Set \(A_j=\binom Zj,\ B_j=Y^2\binom Z{j-1}\), with \(B_0=0\). At weight \(2j-2\), the two columns of \(\Delta(A_j,B_j)\) in the basis \((A_{j-1},B_{j-1})\) are
\[
             H=\begin{pmatrix}1&2\\2&2\end{pmatrix},\qquad H^2=2I .
\]
Indeed \(dZ=1-st+tY,\ dY=-s-t\bmod3\). In the first column the sum of \(dZ\) is one and the \(Y^2\) coefficient in the sum of \(\binom{dZ}2\) is two. In the second column the constant of \(\sum(Y+dY)^2-Y^2\) is two and the \(Y^2\) coefficient of \(\sum(Y+dY)^2dZ\) is two. Higher differences cannot contribute at this weight, using \(Y^3=Y\) in the field. For \(j=1\) only the first row matters.

It follows that \(\Delta^j A_j=2^{\lfloor j/2\rfloor}\). Any singleton of \(Z\bmod b\) has coefficient one at \(j=b-1\), as seen by taking its \((b-1)\)-st forward difference. Squaring \(z=1+3Z\) gives a bijection onto the normalized squares. The variable \((z^2-1)/3=2Z+3Z^2\) has leading multiplier two on each successive digit, so its binomial moment of index \(j\) adds a factor \(2^j\) at top weight.

For the **physical** cells advance a clock \(k\) by one with each two-move step. Give \(\binom ki\) weight \(2i\), put \(W=Z-k\), and use the same filtration in \(W,Y,X,k\). The preceding weight argument still holds. Since \(dW=dZ-1\), the top matrix on \(\binom Wj,Y^2\binom W{j-1}\) is now \(H-I\).

To see the terminal function's leading term, put
\[
       w=\frac{4^{m_0}16^k(8-(1+3(W+k))^2)-1}{3}.
\]
Increasing \(W\) by \(3^i n\) changes \(w\) by \(3^i n\bmod 3^{i+1}\). Increasing \(k\) by that amount with \(W\) fixed changes \(w\) by zero modulo \(3^{i+1}\). The latter uses \(16^{3^i n}=1+5\cdot3^{i+1}n\bmod3^{i+2}\) and \(5\cdot7-2=0\bmod3\). Thus digit \(i\) of \(w\) is digit \(i\) of \(W\) plus a function of the lower digits of \(W,k\).

For the weight claim one needs a joint degree bound on that correction. A direct binomial argument supplies it. Expand the generating series \((1+v)^w\) by writing \(w=W+\text{constant}+3g(W,k)\). In the binomial basis of \(W,k\), the nonconstant coefficients of \(w-W\) of total index \(r\) have 3-adic valuation at least \(\lceil\log_3(r+1)\rceil\). Indeed the linear coefficients vanish modulo three. For \(r\ge2\) each difference in \(k\) on \(16^k\) supplies a factor 15. Differences landing on the quadratic use at most two orders, and its degree-two coefficients before division by three are multiples of nine. This gives valuation at least \(r-1\), which suffices. For a term \(c\binom Wi\binom kl\) with \(r=i+l\ge1\), the corresponding factor in the generating series has degree in \(v\) at least \(3^{v_3(c)}>r\) beyond its constant. Its \(n\)-th binomial power has total binomial degree at most \(nr\) by integer-valued polynomial expansion. Thus the only term of degree \(j\) in \(W,k\) at index \(j\) of the series is \(\binom Wj\). This proves the bound also for a singleton of \(w\bmod b\), whose leading coefficient at \(b-1\) is one.

Now \((H-I)^2=H\), and the top left entries of \((H-I)^j\) cycle through \(1,0,1,1,2,0,2,2\). At \(j=b-1\) this entry is nonzero. The odd-depth initial step multiplies the final constant by two. Hence for either parity the \((b-1)\)-st difference of every singleton is nonzero while the \(b\)-th is zero. The asserted minimum polynomial follows. In characteristic three the multiplicity of one in \(X^n-1\) is \(3^{v_3(n)}\), giving the exact period.

## Checks and two different full exponents

* For heights 1 through 6, 5,096 bins agreed with direct divisor counts. The script also checks both moment matrices, all the period sums and both depth parities. Literal expansion of 791,296 leaves verified 27 predictions after an exponent shift.
* At \(e=332192859,\ h=6\), 159 physical entries are nonzero, and the one for \(N=1\bmod729\) is one. The 243 bytes in increasing residue order have SHA-256 `ae216393ceb696156ec65a17db64adbc3a48db24b187c7e6c9a0cdba231137b9`.
* At \(h=17\), the shift \(8\cdot3^{16}=344373768\) is twice the exponent period. At \(e=27\) the 3,862 source values have distinct residues modulo \(129140163\). The visualizer and FLINT agreed on all 803 primes. Direct divisor counts supply the weights. Transferring these entries gives the full table at \(e=344373795\), with zero on every unoccupied residue.
* At \(e=81\) exactly 12,041 traces lie in the cell \(N=1\bmod129140163\). There are 833 primes and 12,470 representations. The three finer representation counts are \(4066,4202,4202\) at this small exponent. Only their **sum modulo three**, equal to two, transfers by this shift to \(e=344373849\) at height 17.
* At the latter exponent, taking \(|t|<2^{(e-1)/2}\) and \(N=1\bmod 3^{108637835}\) gives approximately 691,650,349 distinct labels (within one), all with 103,666,858 or 103,666,859 digits. The 3-power exceeds \((4N)^{1/3}\), allowing an order test and a two-factor discriminant check. This much narrower set lies inside the cell just computed. Its separate count remains unknown.

Run the full replay with assertions enabled, Python 3.12, python-flint 0.9.0, NumPy 2.5.5 and Node for the visualizer.

~~~sh
python -B grid_record_ternary_period.py --full
~~~
