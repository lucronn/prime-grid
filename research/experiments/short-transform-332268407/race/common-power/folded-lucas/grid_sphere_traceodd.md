# Odd roots of the signed trace polynomial

Write \(e=2m+3,\ D=2m+1\), with \(m\ge1\). Use every signed \(t=1\bmod4\) with \(t^2<2^e\), put \(C=(t-1)/4\) and let \(b(n)=\tau(n)/2\bmod2\) for \(n=2^e-t^2\). Consider the finite Laurent sum
\[
       F_e(X)=\sum_t b(2^e-t^2)(1+X)^C.
\]
At a primitive cube root \(\zeta\) in characteristic two, the full prize-height sum satisfies
\[
 \boxed{F_{332192841}(\zeta+u)=
       \zeta+u^{166096419}+O(u^{166096420}).}
\]
In particular, among **402,653,184** classes of C modulo \(3\cdot2^{27}\), only \(C=2^{27}\) has odd parity. This class has \(3\mid t\). The collapse to one class fails at the next binary digit.

For the eligible part \(3\nmid t\), a direct finite transfer evaluated all roots with \(1+X\) of orders \(3,5,7,9,15,31,43,61\) in 40.8 CPU ms. A sharp interpolation bound shows how much general odd-root data is needed to recover an initial strip parity if the signed mark bits are treated as independent unknowns. [Executable replay](grid_sphere_traceodd.py)

## The cubic expansion

Define
\[
 A(x)=F_e(x),\quad
 S_m(x)=\sum_{3\nmid t} b(2^e-t^2)(1+x)^C,\quad
 H_m(x)=\sum_{t=-1\bmod3} b(2^e-t^2)(1+x)^C.
\]
The [complete trace calculation](grid_sphere_tracegroup.md#why-the-complete-trace-has-one-exceptional-entry) gives \(A(x)=1\bmod x^P\) for \(P=2^{\lfloor\log_2 D\rfloor}\), so \(P>m\). The [sphere moments](grid_sphere_sections.md) give \(S_m(x)=x^m+O(x^{m+1})\).

The extra signed moment is
\[
              H_m(x)=
       (\lceil m/2\rceil\bmod2)x^{m-1}+x^m+O(x^{m+1}).       \tag{1}
\]
To see this, use the [sphere tree](grid_sphere_tree.md#the-two-branches). Its step with sign \(s_j\) is
\[
 (u,y,t)\longmapsto(t,-y+2s_j u,3y+2s_j u)
\]
starting at \((1,1,1)\). In particular \(t_j=-s_j t_{j-2}\bmod3\), with \(t_{-1}=t_0=1\). Thus the indicator of \(t_m=-1\bmod3\) is the XOR of \([s_j=+1]\) for \(j=m,m-2,\ldots\) down to one or two. It suffices to freeze one of those steps to the plus branch and evaluate its first two terms.

Use the [weighted transfer](grid_sphere_sections.md#weighted-transfer), with auxiliary parameters U and V replacing its A and C. Suppose q steps so far have been free, and divide the weighted sum by \(x^q\). Write
\[
 R=\frac{1+xU+x^3 V^4+x^5 U V^4}{1+x},\qquad
 \Phi_\pm f=f(xR,U_\pm,xU/R),\qquad
 U_+=R^{-2},\quad U_-=(1+x)^{-2}R^{-2}.
\]
Here \(1+xR=(1+x^2U)(1+x^4 V^4)/(1+x)\). A free step increases q by one and sends f to
\[
 (1+xV)R^q\left(\frac{\Phi_-f}{1+x}
                    +\frac{\Phi_+f+\Phi_-f}{x}\right).
\]
A frozen plus step leaves q fixed and sends f to \((1+xV)R^q\Phi_+f\), the single branch before dividing by the extra x.

Starting with 1, every normalized input has form \(f=1+x f_1(U,V)+O(x^2)\) with polynomial coefficients. Since \(U_++U_-=O(x^2)\) the difference of the two substitutions has order at least three. Thus the new coefficient of x in either step is
\[
            V+q(U+1)+\epsilon+f_1(1,0),
\]
with \(\epsilon=1\) for a free step and 0 for a frozen step. Evaluation at \((1,0)\) shows inductively that \(f_1(1,0)=q\bmod2\) before each step. At the final evaluation \((U,V)=(0,1)\), the new coefficient is therefore \(1+\epsilon\). Every choice of frozen step contributes \(x^{m-1}\). Only freezing the final step contributes \(x^m\), proving (1).

Since \(1+\zeta=\zeta^2\), the residue of C modulo three separates the terms as
\[
 F_e(\zeta+\zeta^2 x)=\zeta A(x)+\zeta^2 S_m(x)+\zeta H_m(x)
   =\zeta+(\lceil m/2\rceil\bmod2)\zeta x^{m-1}
          +x^m+O(x^{m+1}).
\]
This gives exact order \(m-[m=1,2\bmod4]\) for \(F_e(X)+\zeta\) at \(\zeta\). At prize height \(m=166096419=3\bmod4\) and \(3\mid m\), giving the displayed leading coefficient in u.

## The complete folded table

For \(B=2^{27}\) we have \(B=2\bmod3\). The polynomial \((1+X)^B\) is 1 through order \(B-1\) at zero and \(\zeta\) through order \(B-1\) at either primitive cube root \(\zeta\). The formulas above imply
\[
       F_e(X)\equiv(1+X)^B \pmod{(1+X)^{3B}-1},
       \qquad (1+X)^{3B}-1=X^B(1+X+X^2)^B.
\]
Negative powers of \(1+X\) are units in this quotient. Reducing in the coordinate \(Y=1+X\) folds the C exponents modulo \(3B\). At the next precision \(B'=2^{28}\), any singleton would have to satisfy \(C=0\bmod B'\) by the complete trace at zero and \(C=2\bmod3\) at the cube roots. Its contribution would be constant through order \(B'-1\) at \(\zeta\), contradicting the nonzero term at \(m<B'\).

## Direct signed transfer at small odd orders

For arbitrary odd l, the eligible polynomial at every \(1+X=\beta\) with \(\beta^l=1\) is given by the l bit parities on \(C\bmod l\). The variable whose order controls this calculation is \(\beta\). A primitive X of order five, for example, has \(\beta\) of order fifteen.

Normalize the sphere after j steps by \((x,y,z)=2^{-j}(2u,y_{\rm old},t)\bmod l\). The seed is \((2,1,1)\), the norm is \(x^2+3y^2+z^2=8\), and the two moves are
\[
    (x,y,z)\longmapsto
       \big(z,(\pm x-y)/2,(\pm x+3y)/2\big).
\]
Identification of x with its negative merely permutes the two outgoing moves. The sign of z is retained. Enumerate the reachable states and let V be the binary linear map adding the two children, with equal children canceling. Gaussian elimination on \(v,Vv,V^2v,\ldots\) from the seed vector v yields a monic relation \(P(V)v=0\), checked on the entire state vector. Reduce \(Z^m\) modulo P and apply the remainder to v. The final bin is \((2^m z-1)/4\bmod l\). All divisions here are by units.

| l | States | Recurrence degree | Full-depth bin bits, bit zero first in significance |
|---:|---:|---:|---:|
| 3 | 6 | 3 | 0x0 |
| 5 | 18 | 5 | 0x1b |
| 7 | 31 | 7 | 0x36 |
| 9 | 54 | 9 | 0x82 |
| 15 | 180 | 12 | 0x2412 |
| 31 | 511 | 54 | 0x25710020 |
| 43 | 924 | 120 | 0x494ebc5283a |
| 61 | 1,860 | 211 | 0x1a8221d589c122cc |

At primitive X of orders 3, 5 and 7 this gives eligible values \(0,\ 1+X+X^2,\ X^2+X^5\) modulo their respective cyclotomic polynomials. The full cubic value includes the contribution of \(3\mid t\). The [ternary recurrence](grid_record_ternary.md) instead folds coordinate signs to classify the square of t.

## Sharp interpolation cost

Allow an unknown binary weight at every signed position. These positions form one interval in C of length
\[
        N=\left\lfloor(\lfloor\sqrt{2^e}\rfloor+1)/2\right\rfloor.
\]
Shift the first exponent to zero, obtaining a binary polynomial \(f(Y)\) of degree less than N. A probe supplies a value at \(Y=\beta=1+X\) for a nontrivial odd-order root X in characteristic two. Conversely any \(\beta\ne0,1\) in the algebraic closure is admissible. Charge the total degree d of the union of the minimal polynomials of the distinct \(\beta\)'s over \(\mathbf F_2\). A conjugate observation is free since the coefficients are binary. This counts independent field coordinates and permits arbitrarily large orders.

In the [translated strip](grid_translate_family.md) the two requested masks are \(C=c2^{r-2}\bmod L\) for \(c=1,3,\ L=2^r\). After shifting they are still separated by \(L/2\). Put \(s=L\) for one mask and \(s=L/2\) for both. If \(N\ge2L+1\), the exact minimum worst-case charge is
\[
                        \boxed{d=N-s+1.}
\]
This is unchanged if the moments at \(Y=1\) through order \(s-2\) are free. The threshold concerns arbitrary inputs and allows adaptive probes. At \(e=332192841,\ r=166096393\) it exceeds \(2^{166096419}\) for either objective.

**Lower bound.** Follow the transcript on a fixed input and multiply the distinct queried minimal polynomials into G. If \(d\le N-s\), the perturbation
\[
             H=(1+Y)^{s-1}G=(1+Y+\cdots+Y^{s-1})G
\]
has degree below N. It preserves the probes, including the free moments. Since \(G(1)=1\), the fold of H modulo \(Y^s-1\) has all bits one. The sum of the requested masks is a single class modulo s. Adding H therefore changes at least one requested answer while preserving every probe on the original transcript.

**Upper bound.** Write a for a target residue after shifting, \(h=(a+1)\bmod L\), \(d=N-s+1\), and choose
\[
  G(Y)=Y^h+(1+Y^L)
  \left(Y^{d-L}+[h>0]+[h,d\text{ both even}]Y\right).
\]
Here \(d-L\ge2\). We have \(G(0)=G(1)=1\). If h and d are odd, \(G+YG'=1+Y^L\). In the other cases \(G'\) is a monomial, \(1+Y^L\), or a monomial times \(1+Y^L\). Thus G is squarefree. Probing one representative from each root orbit of G costs exactly d and determines \(f\bmod G\) by interpolation. Any invisible multiple of G has multiplier degree at most \(s-2\). Folded modulo \(Y^L-1\), its support lies in the arc \(a+1,\ldots,a+s-1\), missing every requested class. This construction requires no moments.

The [previous small-period obstruction](grid_record_level7_mask.md) bounds the individual odd periods available to a selector. Here even unrestricted periods have an exponential total cost. If only \(3\nmid t\) is allowed, restricting the input to one progression \(C=C_0+3j\) gives at least \(\lfloor N/3\rfloor\) consecutive j. The odd probes now use \(\beta^3\), whose union degree is at most the original charge. A root with \(\beta^3=1\) is covered by the free zeroth moment. The same lower bound on this progression exceeds \(2^{166096417}\). These are bounds for interpolation from evaluations. Identities specific to the arithmetic marks, including the cubic expansion above, have additional information.

## Replay

The script compared all 15 cubic expansions through \(e=33\) with independent divisor counts and verified 120 signed folds at the same depths. It checked 496 interpolation thresholds on finite intervals, including both parities of d, every target residue at five period sizes and both objectives.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_sphere_traceodd.py
~~~
