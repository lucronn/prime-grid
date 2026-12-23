# An order certificate for the two quartics of Φ₅(5X²)

Let \(X\) be a positive integer, \(\sigma\in\{-1,1\}\), and
\[
 N=N_\sigma(X)=25X^4+25\sigma X^3+15X^2+5\sigma X+1 .
\]
In any range below, **a single prime divisor of \(N\) congruent
to 1 modulo \(5X\) proves \(N\) prime**. The converse is immediate.

* **Even range.** \(X=2^a h\), \(a\ge2\), \(h\) odd, \(X^2\ge9h^7\).
* **General range.** \(X=p^a h\), \(p\) prime, \(a\ge1\), \(X\ge20h^7\).
  Exclude \(X=f_\sigma(u)=5u^3-5\sigma u^2+3u-\sigma\) for \(u\ge1\).
  This exclusion is automatic if \(4\mid X\).
* **Mixed powers.** \(X=2^a5^b,\ a,b\ge0\). Exclude the same cubic
  values and \((X,\sigma)=(40,-1)\). For \(a\ge2\) the only
  exception is \(N_-(40)\).

For a signed argument \(T\), take \(X=|T|\) and \(\sigma=\operatorname{sgn}(T)\).
For example, \(T=\pm2^a5^b\) with \(a\ge2,\ 2^{2a}\ge9\cdot5^{5b}\)
meets the even bound independently of the mixed powers argument.

## Checking a supplied witness

Both quartics are odd and coprime to \(5X\). The identity
\[
 N_+(X)N_-(X)=\Phi_5(5X^2)
\]
forces \(\zeta=5X^2\) to have order 5 at every prime divisor of \(N\),
since \(\Phi_5(1)=5\). Use \(L=5X\), or simply \(L=X\) when
\(5\nmid X\), and require
\[
 w^L\equiv1\pmod N,\qquad
 P=\prod_{\substack{p\mid L\\p\ \mathrm{prime}}}
            (w^{L/p}-1)\not\equiv0\pmod N .
\]
Use the complete list of distinct prime divisors of \(L\). A gcd
check \(\gcd(P,N)=1\) also suffices.

Indeed, choose \(q^e\parallel N\) with \(q^e\nmid P\). If
\(w^{L/p}=1\bmod q\), then its \(p\)-th power being 1 modulo \(q^e\)
forces \(w^{L/p}=1\bmod q^e\). In the difference of \(p\)-th powers,
the geometric sum is \(p\bmod q\), a unit. This contradicts
\(q^e\nmid P\). Thus \(w\) has order \(L\) modulo \(q\), giving
\(5X\mid q-1\) in either case by the order of \(\zeta\). The theorem
applies. At primes a witness exists by cyclicity. A failed witness by
itself is inconclusive.

For \(X=5^a\), the single comparison \(w^X=\zeta^j\bmod N\),
\(1\le j\le4\), suffices in the stated ranges. At primes one can even
prescribe \(j=1\) by choosing the witness. Ordinary construction
\(w=b^{(N-1)/L}\bmod N\) has roughly three quarters of the full
exponent length. Checking costs roughly the remaining quarter when
the distinct factors of \(L\) are small and few. The certificate alone
provides no end-to-end reduction of this order of magnitude.

## Proper splits and descent

Suppose a proper divisor is 1 modulo \(5X\). Its complement is also
1, giving \(N=(5Xu+1)(5Xv+1)\), \(1\le u\le v\). Expansion gives
\[
 u+v=kX+\sigma,\qquad uv=X^2+\sigma X-c,\qquad k=5c+3.
\]
Here \(k\) is a positive integer congruent to 3 modulo 5, so \(c\ge0\).
In particular \(u\le X\) because \(uv<(X+1)^2\), and
\[
 F_\sigma(X,u)=X^2+u^2-kXu+\sigma(X-u)-c=0.
\]
The diagonal value \((2-k)X^2-c\) is strictly negative, hence \(u<X\).
Also \(k\le X/u+1\), using \(u^2+X-u\le Xu\).

In a positive solution \(F_\tau(A,B)=0,\ A>B\), replace \(A\) by the
other root \(A'=kB-\tau-A\). The diagonal sign puts \(A'<B\).
If \(A'\le-1\), then \(A\ge k\), which gives \(AA'\le-k\), but the
root product \(B^2-\tau B-c\ge-c>-k\). Thus \(A'\ge0\).
Iterate with \((A,B,\tau)\leftarrow(B,A',-\tau)\). Strict descent
ends on the axis, where \(c=A^2+\tau A=t(t+1)\) for some integer
\(t\ge0\) and the remaining coordinate is \(t\) or \(t+1\). Consequently
\[
 u\ge t,\quad X\ge(k-1)u\ge(5t(t+1)+2)t,\quad
 (u-z_1)(u-z_2)\equiv0\pmod X ,
\]
where the roots of \(z^2-\sigma z-c\) are \(t+1,-t\) for \(\sigma=1\)
and \(t,-(t+1)\) for \(\sigma=-1\). Their separation is \(2t+1\).

## Reduction to one root

Write \(g=p^{v_p(2t+1)},\ H=hg,\ Y=X/H\). We first establish
\(Y>2(t+1)\) so that \(g\mid p^a\) and \(Y\) is an integral prime power.

* In the even range take \(p=2\), so \(g=1\). Since \(k\le X+1\)
  and \(X\ge4\),
  \[
  t+1=\tfrac12+\sqrt{k/5-7/20}<\sqrt X .
  \]
  We have \(X\ge4h^2\) from the hypothesis for \(h\ge3\) and
  directly for \(h=1\). Hence \(Y\ge2\sqrt X\).
* In the general range it suffices to show \(X>2h(t+1)(2t+1)\).
  For \(t<h\) the right side is below \(4h^3\). For \(t\ge h\)
  use \(X\ge(5t(t+1)+2)t\) and
  \(5t(t+1)+2-2(t+1)(2t+1)=t^2-t\). The equality case \(t=h=1\)
  is covered by \(X\ge20\).

The smaller \(p\)-valuation of the two factors \(u-z_i\) is at most
\(v_p(2t+1)\), so one root \(z\) gives \(u=z+jY\).
Since \(0<u<X,\ |z|\le t+1<Y/2\), we have \(0\le j\le H\).
Substitution and cancellation of the constant term yield
\[
 (H^2-kHj+j^2)Y=(kH-2j)z-\sigma(H-j). \tag{1}
\]
The coefficient on the left is a nonzero integer since \(k^2-4\)
lies strictly between \((k-1)^2\) and \(k^2\).
At \(j=H\), substitution gives \(F_\sigma(X,u)=(2-k)Xu\ne0\).
For \(0<j<H\), we have \(u>Y/2\) and thus \(k<2H+1\), or \(k\le2H\).

* In the even case \(H=h\), so an interior \(j\) requires \(h\ge3\).
  Now \(t+1\le1/2+\sqrt{2h/5-7/20}<\sqrt h\).
  Equation (1) gives \(Y<2h^{5/2}+h<3h^{5/2}\), contradicting
  \(X^2\ge9h^7\).
* In the general case \(5t(t+1)+3=k\le2h(2t+1)\) forces \(t<h\).
  Hence \(H<2h^2,\ |z|\le h\). Equation (1) gives
  \(Y\le2H^2h+H\), implying \(X<16h^7+4h^4\le20h^7\).

Finally \(j=0\) means \(u=z\), giving \(X=ku-\sigma=f_\sigma(u)\).
Conversely this formula yields the proper split with
\(k=5(u^2-\sigma u)+3\) and \(v=kX+\sigma-u\).
To check membership, use the sole possible
\(u=\lfloor\sqrt[3]{X/5}\rfloor+[\sigma=1]\), obtained by bounding
\(f_+(u)\) strictly between \(5(u-1)^3\) and \(5u^3\) and \(f_-(u)\)
between \(5u^3\) and \(5(u+1)^3\). For even \(u\) the result is odd,
and for odd \(u\) it is 2 modulo 4. This proves both ranges.

## All mixtures of powers of 2 and 5

This range uses the same descent, with no relative size restriction.
Reverse the descent from \(A_0=0,\ A_1>0\) to \(A_n=X,\ A_{n-1}=u\).
Write \(\tau_i\) for the sign of the conic at \((A_i,A_{i-1})\).
Then \(\tau_n=\sigma,\ \tau_{i+1}=-\tau_i\) and
\(A_{i+1}=kA_i-A_{i-1}-\tau_{i+1}\). The signed coordinates
\(Y_i=-\tau_i A_i\) therefore satisfy
\[
 Y_0=0,\qquad Y_1\in\{t+1,-t\}\setminus\{0\},\qquad
 Y_{i+1}=1-kY_i-Y_{i-1},\qquad Y_n=-\sigma X,\quad n\ge2.
\]
For \(S_0=0,\ S_1=1,\ S_{m+1}=kS_m-S_{m-1}\), put
\(D_{2m+1}=S_{m+1}-S_m\). Substitution in the recurrence gives
\[
\begin{aligned}
Y_{2m}&=S_m\big[S_m-S_{m-1}-(S_{m+1}-S_{m-1})Y_1\big],\\
Y_{2m+1}&=D_{2m+1}\big[(S_{m+1}+S_m)Y_1-S_m\big].
\end{aligned}
\]
For instance, these follow by induction using
\(S_m^2-S_{m-1}S_{m+1}=1\), an invariant of the recurrence.

For \(d\mid r\) we have \(S_d\mid S_r\), and also \(D_d\mid D_r\)
for odd \(r\). Indeed, taking \(\lambda+\lambda^{-1}=k,\ \lambda>1\),
\[
 S_m=\frac{\lambda^m-\lambda^{-m}}{\lambda-\lambda^{-1}},
 \qquad D_r=\lambda^{-(r-1)/2}\frac{\lambda^r+1}{\lambda+1}.
\]
The indicated quotients are symmetric Laurent polynomials in
\(\lambda\) with integral coefficients, hence integers by the
recurrence for \(\lambda^j+\lambda^{-j}\). Both sequences exceed
1 at all their indices above 1. Since \(k\equiv3\bmod10\),
\(S_m\bmod2\) cycles through \(0,1,1\), and
\(S_m\equiv(-1)^{m-1}m\bmod5\) for positive \(m\).
It follows for both \(S\) and \(D\) that the value is even exactly
at indices divisible by 3 and divisible by 5 exactly at indices
divisible by 5.

**Even \(n=2m\).** The divisor \(S_m\) can contain only 2 and 5.
Any prime index dividing \(m\) other than 3 or 5 gives a divisor
greater than 1 coprime to 10. Also \(S_5=k^4-3k^2+1\equiv5\bmod25\)
is odd and at least 55, excluding \(5\mid m\).
For \(3\mid m\), \(S_3=(k-1)(k+1)\) is coprime to 5. One of its two
even factors is 2 modulo 4, forcing \(k=3\) for both to be powers
of 2. Then \(S_9=2584\) excludes \(9\mid m\). The remaining \(m=3\)
has \(Y_1=1,\ Y_6=-104\), impossible. Thus \(m=1\), so
\(u=A_1\) is a root of \(u^2-\sigma u-c=0\) and \(X=f_\sigma(u)\).

**Odd \(n\).** Apply the same prime index argument to \(D_n\).
Only 3 and 5 can divide \(n\). The divisor
\(D_9=(k-1)(k^3-3k-1)\) contains an odd factor above 1 and is
coprime to 5, so \(9\nmid n\).
If \(5\mid n\), \(D_5=k^2-k-1\equiv5\bmod25\) is odd and
must equal 5, forcing \(k=3\). In this case \(D_{15}=610\) and
\(D_{25}=75025\) exclude both indices and their multiples. This
leaves \(n=5,\ Y_1=1,\ Y_5=40\), or \((X,\sigma)=(40,-1)\).

It remains to rule out \(n=3\). Here
\[
 Y_3=(k-1)((k+1)Y_1-1).
\]
The first factor is coprime to 5, so \(k-1=2^r\). The second is odd
of absolute value above 1, hence divisible by 5. Since \(k\equiv3\bmod5\)
this forces \(Y_1\equiv-1\bmod5\), or \(t\equiv1,3\bmod5\).
In either case \(2^r=5t(t+1)+2\equiv12\bmod25\), giving
\(r\equiv9\bmod20\) by the powers of 2 modulo 25. Then
\(2^r\equiv6\bmod11\), so \(t(t+1)\equiv3\bmod11\). Its discriminant
13 is a nonsquare modulo 11. This proves the claim.

The extra exception is genuine.
\(N_-(40)=62423801=3001\cdot20801\), with 3001 prime and
\(3001\equiv1\bmod200\). The witness 47800699 even passes the
nonzero-product check with \(L=200\). Since \(11\mid20801\),
no witness can force order 200 at every prime divisor. Thus the
strong gcd version covers all \(X=2^a5^b,\ a\ge2\), including 40.

## Pure powers and controls

For \(X=5^{(5^k-1)/2},\ k\ge2\), the exponent of 5 is 12 or 62
modulo 300 since \(5^k\bmod600\) alternates between 25 and 125.
Checking the two cubic images by complete residue enumeration gives

| Sign | Modulus | \(5^{300}\) modulo it | Possible \(X\) residues | In the cubic image |
|---|---:|---:|---|---|
| + | 14,401 | 1 | 472, 8787 | neither |
| − | 61 | 1 | 20, 25 | neither |

Thus both signs meet the general criterion. In this family
\(\operatorname{ord}_q(5)=5^{k+1}\) for every prime \(q\mid N\)
because \(5^{5^k}=\zeta\) has order 5.

Outside the ranges, the two composite examples \(N_+(2)=11\cdot61\)
and \(N_-(14)=71\cdot12601\) have witnesses 41 and 2121 respectively
of order \(5X\) at both prime factors. Also \(X=25=f_+(2)\) meets
the size bound but has a proper split.

The [reduced controls](grid_aurif_order.py) use Python 3.12 and
python-flint 0.9.0. They found 19 congruent splits through \(X=1024\),
including 11 cubic exceptions, and checked both signs through \(X=4096\).
The Lucas identities were checked for \(0\le t<128\) through index 64.
Of 1,459 eligible signed inputs, all 183 FLINT primes accepted a witness
among bases 2 through 64. Every eligible composite rejected all tested
bases. The finite checks use both certificate comparisons and both
allowed orders, independently of the descent proof.
