# Testing cyclic shortcuts at the prize exponent

The [fixed weights](grid_parallel_pelldiskmidpowers.md) can be evaluated
quickly at a field point. Replacing exact coefficients by sums of
coefficients whose indices agree modulo a period gives three results
on the full grid.

* Period \(2^{29}-1\) yields 54 hits. Of those, 46 already have trial divisors.
* Period \(2^{83048199}-1\) yields just one hit. Its true mark is provably zero.
* For every \(124572322\le b\le166096400\) the period \(2^b-1\)
  gives zero at every address. The same proof includes some multiples
  by powers of two.

These are exact cyclic projections. None supplies the requested prime
indicator. [Replay](grid_parallel_pelldiskmidwrap.py) ·
[Dyadic folding](grid_parallel_pelldiskmidsection.md#what-folding-an-arithmetic-progression-removes)

## Why the rectangles become small

Use \(q=166096406,\ t=2^{q/2},\ Q=t^2,\ U=Q/64\) and
\[
 g(u)=16u^2+11u,\quad h(v)=2v^2+v,\quad I_j=(N_j-129)/64 .
\]
The [ordinary bit](grid_parallel_pelldiskmidpowers.md#a-single-rectangle-and-its-weights)
is the parity of solutions of
\[
 g(u)+h(v)=I_j,\qquad -U\le u<U,\quad -4U\le v<4U .
\]
For a period M replace equality by congruence modulo M.
If \(U=U'+kM\) with \(0<U'\le U\), the outer blocks of u
contribute two copies of each complete period for every fixed v.
Their parity vanishes. Apply the same argument to v. Thus we may
replace both half-widths by \(U'\) and \(4U'\). This uses the
actual rectangular limits, including the asymmetric integer endpoints.
The replay checks 35 smaller cyclic products against the original
coordinate lists.

At an odd period M, the coefficient of residue B in a polynomial P is
\[
 [X^{B\bmod M}]\big(P\bmod(X^M-1)\big)
   =\sum_{\rho^M=1}\rho^{-B}P(\rho)
\]
in a splitting field of characteristic two. This follows by summing
each monomial, since M equals one in the field. Apply it to the
product \(F M_i\) from the fixed weights. Each j contributes its tag
power times its cyclic mark. When \(M=2^{29}-1\), this computes the
entire sum over all nonzero elements of the chosen field.

## The complete field sum

Here \(M=233\cdot1103\cdot2089\). Since 29 divides \(q/2-4\)
we have \(t=16,\ U=4\bmod M\). The reduced rectangle has only
\(8\cdot32=256\) coordinate pairs. Exactly 164 residues occur an
odd number of times. The target reduces to
\[
 I_j\equiv154-16j(27-25j)\pmod M .
\]
This follows by substituting \(t=16\) in the polynomial for \(N_j\),
since 320 is a unit modulo M. For each of the 164 residues the replay
enumerated the roots separately at the three small primes and joined
them by the Chinese remainder theorem.

The resulting 54 indices sum to 4,080,091,321 and their bitwise XOR
is 89,314,199. Two calculations agreed on these totals and the eight
indices that passed the trial screen through 71,582,789.

~~~text
16522913 25900597 35512310 78462027 82823168 120672140 121624777 129823450
~~~

These positions have no demonstrated selection advantage. The eleven
cyclic readings, in increasing odd-power order, are

~~~text
89314199   284208222  4228505    57057622   395568706  351380980
289318752  303452033  332003954  252788756  394749898
~~~

The decoder rejected them as inconsistent with eleven or fewer tags.

## A single false hit at a much larger period

Take \(b=q/2-4=83048199\) and \(M=2^b-1\). The same reductions
\(t=16,\ U=4\bmod M\) apply. Now all target representatives
\(I_j(16)\) fit inside one period. Even \(N_{2^{27}-1}(16)\)
has just 69 bits. The quadratic increases for \(j\ge1\), and
\(I_2(16)\) exceeds the largest exponent of the reduced rectangle.
Of the two positions left, only \(j=1\) occurs with odd parity,
from \(u=2,v=4\), corresponding to \(75^2+8\cdot17^2=7937\).

For the actual \(N_1\) the replay checked
\[
 p=467893\text{ prime},\quad p\equiv5\bmod8,\quad
 N_1\equiv367728p\bmod p^2 .
\]
Such a p is inert for \(x^2+8y^2\), so it cannot occur exactly
once in a represented number. This proves that the single cyclic
hit is false. The same argument for that position works at any
divisor of this M above 45,441, the largest reduced norm.

## A whole interval of zero readings

Let \(s=q-b,\ 6\le s\le41524084,\ A=2^s\), and take
\[
 M=2^d(2^b-1),\qquad 0\le d\le s-6 .
\]
The half-width \(U'=A/64\) works since \(U-U'=2^{s-6}(2^b-1)\).
Any surviving pair has positive norm
\(n=(32u+11)^2+8(4v+1)^2<3A^2/4\).
Modulo \(2^b-1\) we have \(Q=A\), so a hit would require
\[
 5n-A^2+4\ell t A-(5\ell^2-2)A-5=0\bmod(2^b-1).
\]
Write \(m=q/2,\ E=31\), so \(1\le\ell<2^E\).
We have \(s+E+4<m,\ 2s+E+4\le m\).
In particular \(A<t/16\) and \(\ell<t/16\). These bounds make the
left side strictly positive, since \(4\ell t A\) dominates the
three negative terms. It is below
\(4\cdot 2^E t A+4A^2<2^{b}-1\) by \(b=2m-s\), an impossibility.
Thus all 862,124,589,161,160 periods in this range give zero for
every address and every choice of weights.

The same inequalities apply at \(q=70,\ 0\le j<64\) with E set
to the bit length of the largest \(\ell\). All 15 corresponding
cyclic products were empty at the requested positions, while FLINT
proved the labels at 8 and 23 prime. The obstruction concerns these
particular periodic readings. A nonperiodic extraction or a method
using additional information about carries remains open.
