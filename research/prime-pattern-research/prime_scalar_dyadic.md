# Dyadic blocks for the projected quarter coefficient

## One target from an entire block

Use the [scalar projection](prime_shared_scalar.md) with fine
quarter stride \(D_*=R/4\). Write \(D_*=kD\), where \(k\) is a
power of two, \(16\mid D\), and \(2k\ell\mid D\). Here \(\ell>1\)
is the odd field order of the phase, and \(k\) is a block size.
Let \(Y\) have order \(\ell\) in characteristic two and set
\(U=Y^k\). Either physical phase \(U\) has a unique such root.
Take \(r=5\bmod16\) with \((r,\ell)=1\). For any of the strides
\(E\) define
\[
 B_E(r;Z)=
 \sum_{\substack{0\le n,v<E,\ n=1\bmod16\\nv=r\bmod E}}
       \frac{Z^{(nv-r)/E}}{(1+Z^n)(1+Z^v)},\qquad
 W_E(r;Y)=[t]B_E(r;Y(1+t)).
\]
Use the actual \(r\) in the signed quotient even if \(r\ge E\).
Both coordinates are odd and coprime to \(\ell\), so the
denominators are units at either phase. Expanding to first order
gives exactly the weight in equation (1) of the scalar projection.
The requested read of the regularized quarter is
\[
 \boxed{W_{kD}(r;Y^k)
       =\sum_{s=k}^{2k-1}[t^s]B_D(r;Y(1+t)).}                 \tag{1}
\]

Work at \(Z=Y(1+t)\) modulo \(t^{2k}\). Then \(Z^D=1\) and
\[
 B_D(r;Z)=\sum_{h=0}^{k-1} Z^h B_{kD}(r+hD;Z^k).            \tag{2}
\]
Indeed a coarse pair with \(c=(nv-r)/D\) lifts to
\((n+jD,v+iD)\) for \(0\le i,j<k\), retaining the orientation.
Its product quotient relative to \(r\) at stride \(D\) is
\(c+in+jv+ijD\). This assigns exactly one \(h\) modulo \(k\),
and every fine pair belongs to exactly one coarse pair.
In (2) the numerator of the lift becomes \(Z^{c+in+jv}\).
The denominator is \((1+Z^{kn})(1+Z^{kv})\), independent
of the lifts. Summing both geometric series cancels these
factors and gives the coarse summand.

Since \(Z^k=Y^k(1+t^k)\), the upper block of \(k\) coefficients
in (2), shifted down by \(k\), is the polynomial
\[
 \sum_{h<k}Y^h(1+t)^h W_{kD}(r+hD;Y^k).
\]
Evaluation at \(t=1\) retains just \(h=0\), proving (1).
Translating by one instead recovers every weighted read as a
coefficient. The low block does the same for the values of \(B\).
For doubling, \(W_D(r;Y)=Y B_{2D}(r+D;Y^2)\), while
\(B_D(r;Y)+W_D(r;Y)=B_{2D}(r;Y^2)\). The fine derivative uses
orders 2 and 3. Quadrupling uses orders 4 through 7.

The extra factor two in the stride condition matters. For
\(\ell=31,\ D=496,\ k=16,\ n=1,\ v=r=5\), the target lifts
obey \(i+5j=0\bmod16\). The omitted term \(ijD/k=31ij\)
changes the fine derivative when \(j\) is odd. In increasing
odd \(j\) order, the eight values of \((i+5j)/16\) are
\(1,1,2,3,3,4,5,5\). Thus the missing contribution from this
coarse pair is \((Y+Y^2)/((1+Y^{16})(1+Y^{80}))\ne0\).

## Weighted line without storing the coefficients

Put \(T=2k\). For any integer \(q\), including negative \(q\),
the sum of coefficients of \((1+t)^q\) at orders \(k\) through
\(T-1\) equals \([q\bmod T=k]\). Reduce \(q\) modulo \(T\)
using \((1+t)^T=1\bmod t^T\). For residue \(k+a\), \(0\le a<k\),
the upper block is \((1+t)^a\), whose value at one gives the claim.
Expanding each inverse denominator into a geometric numerator of
length \(T\) over a constant denominator gives the contribution
\[
 \frac{Y^c}{(1+Y^{Tn})(1+Y^{Tv})}
 \sum_{\substack{0\le i,j<T\\c+in+jv=k\bmod T}} Y^{in+jv}.    \tag{3}
\]
Reduce \(A=-n/v,\ B=(k-c)/v\) to least residues modulo \(T\).
The odd \(v\) is invertible. With \(j=(Ai+B)\bmod T\), the
inner sum is
\[
 Y^{vB}\sum_{i<T} x^i z^{\lfloor(Ai+B)/T\rfloor},
 \qquad x=Y^{n+vA},\qquad z=Y^{-vT}.
\]
For \(\ell=31,\ D=496,\ k=4,\ n=1,\ v=r=5\), the \(j\)'s
are \(4,7,2,5,0,3,6,1\) and the inner sum is \(Y^{28}+Y^4\).
Changing \(v=r\) to 165 gives \(x=1\). The word below works
also in that case.

### Euclidean evaluation and cost

Use the [Euclidean word](inverse_block.md) with the monoid
\((m,s)(n,u)=(mn,s+mu)\). Start with \(H=(x,1), V=(z,0)\).
For integer \(N,A,B\ge0,\ T>0\) write
\[
 P(N,A,B,T;H,V)=\prod_{i=0}^{N-1} H V^{f(i+1)-f(i)},
 \qquad f(i)=\left\lfloor\frac{Ai+B}{T}\right\rfloor .
\]
At \(N=T,\ 0\le B<T\), the second coordinate is the desired
floor sum, since the prefix before step \(i\) has multiplier
\(x^i z^{f(i)}\).

Reduce \(B\) modulo \(T\), replace \(H\) by \(H V^{\lfloor A/T\rfloor}\)
and reduce \(A\) modulo \(T\). The resulting word is unchanged.
Put \(K=\lfloor(AN+B)/T\rfloor\). If \(K=0\), return \(H^N\).
Otherwise \(A>0\) and the \(j\)-th vertical step occurs after
\(h_j=\lceil(jT-B)/A\rceil\) horizontal steps. Therefore
\[
 P=H^{h_1}\,
    P(K-1,T,T-B+A-1,A;V,H)\,V\,H^{N-h_K}.                   \tag{4}
\]
The inner increments in (4) equal \(h_{j+1}-h_j\), by writing
each ceiling as a floor. This also handles a last vertical
step at \(N\).

There are \(O(\log T)\) Euclidean calls. For a reduced nonzero
slope the exponents obey \(h_1\le\lceil T/A\rceil\) and
\(0\le N-h_K<T/A\). The next call's initial quotient is
\(\lfloor T/A\rfloor\). Across successive calls the product
of the ratios of the current to the next modulus telescopes
to at most the initial \(T\). Binary powering thus takes
\(O(\log T)\) monoid products **in total**, including the
terminal \(H^N\) since \(K\le N\). Each product costs two field
multiplications and one addition. Two running products for
the prefix and suffix in (4) avoid a stack of full integers.
This uses \(O(\log T)\) field operations and \(O(\log T)\)
integer arithmetic steps including divisions on \(O(\log T)\)-bit
operands, with constant many such integers and field elements.
The word uses no field division. Formula (3) still needs its
unit denominator, the inverse of \(v\bmod T\), and phase powers.
The latter use exponents reduced modulo \(\ell\) only after
selecting the line modulo \(T\). The two phases share the
integer work.

## Nonunit groups and physical scale

For \(g=(n,D)\), discard \(g\nmid r\). Otherwise write
\(n=gn',\ D=gD',\ r=gr'\) and
\(v_0=(n')^{-1}r'\bmod D'\) in the least nonnegative range.
The \(g\) partners are \(v_0+jD'\) with quotients
\(c_0+jn'\), where \(c_0=(n'v_0-r')/D'\). As \(g\) is odd
and coprime to \(\ell\), \(2k\ell\mid D'\). Hence \(Z^{D'}=1\)
at full precision \(2k\), and the geometric series over \(j\)
cancels \(1+Z^{gn'}\), leaving
\[
                \frac{Z^{c_0}}{(1+Z^{n'})(1+Z^{v_0})}.
\]
Apply (3) once to this reduced triple. The original \(n\)
sets the orientation even when \(n'\ne1\bmod16\).

One pass over \(n=1\bmod16\) uses \(D/16\) gcd checks. For
each admissible \(n\), charge a modular inverse modulo \(D'\),
the product and reduction for \(v_0\), the signed quotient for
\(c_0\), and reductions for the line and phases. These include
operations at the full coarse bit length. Extended gcd can
provide the inverse in the same pass. As in the scalar count,
the number of line evaluations is exactly
\[
             \frac18\sum_{g\mid(r,D)}\varphi(D/g).
\]
In the physical range this is greater than \(D/2^{32}\) and
at most \(D/16\). Indeed the unit part alone has size
\(\varphi(D)/8\), and ordering distinct prime factors gives
\(\varphi(D)/D\ge1/(1+\omega(D))>2^{-29}\).

On the [physical wheel](prime_row_shared.md) with the
[step-seven restriction](prime_shared_scalar.md) take
\(\ell=2^{21}-1,\ H_{\rm phys}=332192840,\ D_*=s/384\).
Then \(2^{H_{\rm phys}-31}<D_*<2^{H_{\rm phys}-29}\).
Writing \(t_{\rm slope}=2^{d+1}W_0\tau\) gives
\[
 v_2(D_*)=d-6+v_2(P\Delta-\tau)
         \ge111070091.
\]
Thus \(k=2^{55535045}\) works uniformly, as
\(2k^2\ell\mid D_*\). The explicit evaluation still requires
more than \(2^{276657732}\) and fewer than \(2^{276657762}\)
coarse visits. Even one bit per visit at 320 decimal GB/s
would take over \(2^{276657665}\) years, before the arithmetic.
The [acquisition allowance](prime_shared_inverse.md) is
16,096,586–17,645,511 seconds. This prices the stated
enumeration. Collective cancellation among coarse groups
remains possible.

## Ordinary cutoff

For the ordinary products of these oriented pairs the exponent
is \(c+in+jv+ijD\) for \(i,j\ge0\). If \(r+QD<D^2\), a product
within the upper cutoff must have \(i=0\) or \(j=0\). For
\(c\le Q\), writing \(G_a(X)=\sum_{0\le j<a}X^j\), the
ordinary prefix for one coarse pair is therefore
\[
 Z^c\left(
 G_{1+\lfloor(Q-c)/n\rfloor}(Z^n)
 +G_{1+\lfloor(Q-c)/v\rfloor}(Z^v)+1\right).
\]
The final one restores the common origin in characteristic two.
Use zero for \(c>Q\) and subtract the prefix below any lower
cutoff. For \(r+iR,\ 0\le i<\ell\), the coarse upper bound
is \(Q=4k(\ell-1)\), well inside this range. Retain only
quotients divisible by \(4k\) in that window. The two rays
can each be restricted to one residue class of the step
index since \(n,v\) are odd.

The formal expansion of \(B_D\) at zero omits \(ijD\) and can
put double-positive lifts inside this prefix. For \(n=1,\ v=r=5\),
the lift \(i=j=1\) has linearized exponent 6 and true exponent
\(6+D\). Moreover \(1+Z^{2k\ell}\) vanishes in the jet at both
phases. A coefficient at zero and one shifted by \(2k\ell\)
have the same jet even though only the former lies in the
target class \(0\bmod4k\). The two rays count divisors of
\(r+iR\). Connecting the regularized quarter to the clipped
norm at \(96(r+iR)+31\) still requires the boundary data and
high carries. No prime probability or discovery speedup follows
from (1) alone.
