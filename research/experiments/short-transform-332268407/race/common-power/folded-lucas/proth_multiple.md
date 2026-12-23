# One multiple of every composite in the Proth list

The [shared collision product](proth_shared.md) hits at least one prime
factor of every composite input. Two additions make it hit **every**
prime factor. This supplies the numerator for the [binary windows](proth_windows.md).
The size bound still exceeds \(2^{66\,438\,613}\) evaluation points.
[Product code](proth_shared.py) · [Divisor and recovery checks](proth_windows.py)

## Lists of exponents

Use the hypotheses and notation of the [original proof](proth_shared.md).
Write \(n_u=1+Bu,\ B=v2^m,\ X=1+BU\), with \(u\le U\) in the selected
list. Here \(u\) denotes the variable called \(v\) in the window decoder.
Assume
\[
 M^5\ge XU^3,\qquad M\ge\max(8,U),\qquad B\ge4M^2,\qquad
 M^2<2^m,\qquad 2\sqrt{2MB}+M^{3/2}/4+2M<2^m.
\]
Let \(H(Z)=\prod_{s=0}^{M-1}(Z-3^s)\) and \(W=\prod_E H(3^E)\).
Use these three lists, retaining repetitions.

* Take \(E=jM\) for \(1\le j\le M\).
* For each pair of positive integers \(c,b\) with \(r=cb\le2M\), put
  \[
   L_0=\lfloor2\sqrt{rB}\rfloor-\lceil\sqrt M\rceil,\quad
   J=\lceil\sqrt{M/r}/4\rceil,\quad E=cB+b-L_0-jM .
  \]
  Use \(-1\le j\le J\). The extra block \(j=-1\) allows the two
  factors to switch roles.
* For every selected \(u\), take \(E=uB-1-jM\) with \(0\le j<M\).

A prime input \(n\equiv17\bmod24\) has \(2^m\mid\operatorname{ord}_n(3)\)
by Euler's criterion. The first list gives \(1\le E-s\le M^2\).
In the second,
\[
   L_0-M\ge3M-\lceil\sqrt M\rceil>2M\ge b,\qquad
   L_0+jM+s<2\sqrt{2MB}+M^{3/2}/4+2M<2^m .
\]
Thus \(E-s\) is a multiple of \(B\) minus an integer strictly between
zero and \(2^m\). The third list subtracts \(1+jM+s\in[1,M^2]\)
from a multiple of \(B\). All differences are positive and avoid
multiples of \(2^m\), so **every** prime input is coprime to \(W\).

## Covering either side of a factorization

Fix a prime divisor \(p\) of a composite \(n_u\), and put \(q=n_u/p\).
Both exceed one and neither is divisible by 3.

* For \(p\le M^2\) write \(p-1=jM-s\) in the first list.
* For \(q\le M^2\) write \(q-2=jM+s\) in the third. Then
  \(E-s=n_u-q=q(p-1)\).

Otherwise order the two factors as \(p_0<q_0\). Equality is impossible
since \(n_u\equiv2\bmod3\). The approximation in the original proof
uses only \(p_0q_0=n_u\) and \(p_0,q_0>M^2\), so it applies also to
a composite cofactor. For \(R=q_0/p_0\) and
\(A=\lfloor\sqrt{M/(uR)}\rfloor\ge1\), choose \(1\le a\le A\)
and an integer \(b\) with \(|aR-b|\le1/(A+1)\).
Then \(a\le b\) and \(ab<M/u+1\), so \(b\le M\). For
\(r=abu\le2M\), the bounds on \(T=aq_0+bp_0\) give
\[
                 0\le T-a-L_0<(J+1)M.
\]
If \(p=p_0\), divide \(T-a-L_0\) by \(M\) to obtain \(j,s\).
Use the second list with \(c=au\) and offset \(b\). This gives
\[
             E-s=an_u+b-T=(p_0-1)(aq_0-b).
\]
If \(p=q_0\), divide \(T-b-L_0\) by \(M\) instead, taking a nonnegative
remainder. The dividend decreased by \(b-a\le M-1\), so \(-1\le j\le J\).
Use \(c=bu\) and offset \(a\), which preserves \(r\). Now
\[
             E-s=bn_u+a-T=(q_0-1)(bp_0-a).
\]
In every case \(p-1\mid E-s\), hence \(p\mid3^E-3^s\) by Fermat's
theorem.

## Multiplicities and division

For \(P=\prod_u n_u\), choose \(F=W^{\operatorname{bitlength}(P)+1}\).
Every prime factor of the composite part of \(P\) occurs in \(W\).
Its exponent in \(P\) is at most \(\operatorname{bitlength}(P)\).
For any prime \(\ell\ne3\) in the decoder ranges, \(\ell-1\le M^2\),
so the first list also gives \(\ell\mid W\). Thus \(F/\ell\) is an
integer divisible by the entire composite part of \(P\), while staying
coprime to each prime input. The residue
\[
                  (F/\ell)\bmod P=(F\bmod(\ell P))/\ell
\]
uses exact integer division and works even when \(\ell\mid P\).

## Cost and checks

At \(M=2^{66\,438\,586}\) the original count \(G\) lies between
\(2^{66\,438\,613}\) and \(2^{66\,438\,614}\). The extra block adds
\(\sum_{c\le2M}\lfloor2M/c\rfloor\le2M H_{2M}\) points, where
\(H_t=\sum_{i=1}^t1/i\). The third list adds at most \(7\,826\,559M\).
Using \(H_{2M}\le1+\ln(2M)\), the total is below \(2^{66\,438\,615}\).
A dense residue modulo the full product costs about 325 decimal TB.

The [replay](proth_windows.py) checked 34,154 distinct prime-divisor
witnesses counted across 12,000 inputs. The first list supplied 25,875,
the third supplied 7,294, and the second supplied 980 ordinary blocks
and five uses of \(j=-1\). For example,
\(B=5149\cdot2^{38},\ U=7,\ M=5085,\ u=1\) gives
\(1+B=26250017\cdot53917921\). For \(a=37,\ b=76\) the two divisions
give \((j,s)=(0,36)\) and \((-1,5082)\). Separate small batches formed
the whole product from the candidate inputs before checking any factors.

    rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_windows.py
