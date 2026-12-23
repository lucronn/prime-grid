# A shorter order certificate for the signed sphere strip

For every signed label at the prize size, a supplied trace needs
**83,082,900 modular squarings** to prove primality. A supplied trace
of full two-power order takes 166,096,392. Generating the shorter
witness from seed four consumes the saved doublings, leaving the
search cost unchanged. [Replay](grid_sphere_shortorder.py)

## Uniform exclusion of proper divisors

Use the [signed sphere family](grid_sphere_lucas.md)
\[
 Q=2^{2b+1},\quad A=Q-j^2,\quad T=2^r,\quad
 n=Q T^2-(1+Tj)^2=A T^2-2jT-1.
\]
Take integers \(b\ge1,\ r\ge2b+5\), odd \(j\) with \(A>0\), and
\(3\nmid1+Tj\). For integers \(r/2<s\le r,\ k\ge1\), put
\[
 D=2^s,\qquad H=2^{r-s},\qquad L=2^{2s-r}.
\]
Thus \(T=DH,\ D=LH\). The sufficient inequalities are
\[
 \boxed{L\ge2(8Q)^k,\qquad (L/(8Q))^{k+1}>H.} \tag{1}
\]
They imply that no divisor strictly between 1 and \(n\) is congruent
to either \(1\) or \(-1\) modulo \(D\).

Indeed, the cofactor would have the opposite residue since
\(n\equiv-1\bmod D\). Write \(n=(aD+1)(cD-1)\) with \(a,c\ge1\).
Expanding gives
\[
 m=AH^2-ac,\qquad c-a=H(mL-2j).
\]
If \(m=0\), then \((a+c)^2=4QH^2\), impossible for nonsquare \(Q\).
Otherwise write \(m=\sigma M\) with \(\sigma=\pm1,\ M>0\) and put
\(d=ML-2\sigma j\). Take \(x=a\) for positive \(m\) and \(x=c\)
for negative \(m\). The other coefficient is \(x+Hd\), so
\[
 x^2+Hdx=AH^2-m.
\]
By (1), \(d\ge ML/2,\ d\equiv2\bmod4\), and \(d^2>A\).
Consequently \(Hdx\le QH^2+2d/L\). As \(x\ge1,\ HL>4\), this gives
\[
 0<x<2QH/d\le4QH/L. \tag{2}
\]

Form two integer sequences
\[
 \begin{split}
 u_0&=x,\quad u_1=AH-dx,\qquad u_{i+1}=A u_{i-1}-d u_i,\\
 P_{-1}&=0,\quad P_0=1,\qquad P_{i+1}=d P_i+A P_{i-1}.
 \end{split}
\]
Substituting the recurrences, starting with \(H u_1=x^2+m\), gives
\[
 u_i=(-1)^i(P_i x-AH P_{i-1}),\qquad
 H u_i=xu_{i-1}+(-1)^{i+1}mP_{i-1}\quad(i\ge1). \tag{3}
\]

First, \(u_i\ne0\) for \(0\le i\le k\). The exact valuation is
\(v_2(P_i)=v_2(i+1)\). Indeed, \(P_i\) is odd at even indices and
even at odd indices. The addition identity
\(P_{a+b}=P_aP_b+A P_{a-1}P_{b-1}\), obtained by induction in \(b\),
gives \(P_{2t+1}=P_t(dP_t+2A P_{t-1})\). The parenthesis is always
2 modulo 4 because exactly one of the consecutive \(P\)'s is odd.
This proves the valuation recursively. If \(u_i=0\) then \(H\mid P_i x\),
so \(x\ge H/(i+1)\). This contradicts (2) since \(L\ge4Q(k+1)\).

Next, for \(0\le i\le k\),
\[
 1\le |u_i|\le H(4Q/d)^{i+1}. \tag{4}
\]
The initial case follows from (2). The previous case implies
\(d^i\le H(4Q)^i\). Since \(P_{i-1}\le(2d)^{i-1}\) by induction
using \(A<d^2\), the second term in (3) obeys
\[
 M P_{i-1}/H\le (2d)^i/(LH)\le(8Q)^i/L\le1/2.
\]
As \(u_i\) is a nonzero integer, (3) now implies
\(|u_i|\le 2x|u_{i-1}|/H\le(4Q/d)|u_{i-1}|\), proving (4).
At \(i=k\), (4) and \(d\ge L/2\) imply
\((L/(8Q))^{k+1}\le H\), contradicting (1).

## Certificate and work

At \(r=166096393,\ b=27\), choose \(s=83082902,\ k=1196\).
Here \(\log_2L=69411,\ \log_2H=83013491,\ \log_2(8Q)=58\).
The margins in (1) are 42 and 2,050 bits. The recurrence above is a
proof for all labels, requiring only these small exponent checks.

Given a trace \(t\), start at \(t_0=t\) and compute
\(t_{i+1}=t_i^2-2\bmod n\). Accept when \(t_{s-2}=0\).
For any prime \(p\mid n\), a root \(z\) of \(Z^2-tZ+1\) over
\(\mathbb F_{p^2}\) has \(t_i=z^{2^i}+z^{-2^i}\). Acceptance implies
\(z^{2^{s-1}}=-1\), hence \(z\) has exact order \(2^s\) since \(p\)
is odd. Frobenius fixes or inverts \(z\), forcing \(p=\pm1\bmod D\).
The exclusion proves \(p=n\).

At a prime, the norm-one group has order \(n+1\), divisible by
\(2^{r+1}\). An element of order \(2^s\) supplies an accepting trace.
The [seed-four construction](grid_sphere_lucas.md) gives one explicitly.
With \(h=(n+1)/2^{r+1}\), start at the Dickson trace \(D_h(4)\) and
perform \(r+1-s\) doublings before handing the result to the verifier.
Those doublings plus the verification total \(r-1\), in addition to
the odd-index calculation. The existing two-term test still costs at
most 332,192,945 modular products end to end. A cheap source of the
shorter trace remains open.

## Checks

All 1,097 reduced labels agreed with FLINT primality, including 107
primes. Complete factorization of 920 labels checked 7,338 proper
divisors against the exclusion. At smaller unsafe exponents, 25 real
factorizations exercised both identities in (3) and the valuation
through all 1,196 steps, including six positive and 19 negative carries.

Dropping the margin altogether can fail. At \(r=18,\ b=4,\ j=1\),
\[
 n=35115652087807=262657\cdot133693951.
\]
The trace \(6771331549964\) reaches zero after seven squarings,
passing at \(s=r/2=9\). The bound gives \(s=16\) here and rejects it.
The replay uses one low-priority CPU thread, with prize-size calculations
limited to exponent arithmetic.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_sphere_shortorder.py
~~~
