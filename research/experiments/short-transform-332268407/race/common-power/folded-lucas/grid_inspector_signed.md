# A single exact coefficient for the quartic grid

For the [27-bit grid](grid_inspector_union.md), take
\(P=2^{82589933}-1,\ D=4096((B/P)V_A)^4,\ N=1+DP^4\).
Write \(\chi(d)=0,1,-1\) for \(d=0,1,2\bmod3\) respectively and
\(S(N)=\sum_{d\mid N}\chi(d)d\). Then

\[
 N\text{ prime}\ \iff\ S(N)=0\bmod P^4
 \ \iff\ S(N)=1-N
 \ \iff\ [z^N]\theta(z)^3\theta(z^3)=12(N-1).
\]

Thus a test can work entirely with the number of signed solutions
of \(x^2+y^2+z^2+3w^2=N\), or with one coefficient of the level-12
eta quotient. Each prime divisor is 1 modulo eight by the order of
\(8BV_A\), so \(\chi\) agrees with \(\chi_{12}\) on every divisor.
Here \(N=5\bmod12\), and the [two modular identities](grid_record_eta.md#two-identities-at-weight-two)
give coefficients \(-12S\) and \(-S\) respectively. The multiplier
D has at most 2,077,188 bits. These identities leave the cost of
extracting a coefficient at a 100-million-digit index open.

[Replay](grid_inspector_signed.py) · [Smaller auxiliary count](grid_inspector_signedprecision.md) ·
[Small moduli](grid_inspector_signedsmall.md) · [Linear scans](grid_inspector_signedrank.md)

## A criterion with no auxiliary statistic

Assume more generally that D is positive, \(P>(128D)^{15}\) is
prime, and \(N=1+DP^4\) is odd and 2 modulo three. In particular
\(3\nmid D\). The grid satisfies the size condition because
\(15(7+2077188)=31157925<82589932\).
At a prime \(S=1-N\). Suppose for a contradiction that N is
composite and \(P^4\mid S\).

For \(q^e\parallel N\), put
\[
 L_q=\sum_{i=0}^e\chi(q)^i q^{e-i}=\chi(q)^eS(q^e),\qquad
 v_q=\nu_P(L_q).
\]
All \(q\ge5\), giving \(4/5\le L_q/q^e\le5/4\).
Call q active if \(v_q>0\). Five active prime powers would have
product at least \((4P/5)^5>N\). With at most four, the product
of their \(L_q\) is at most \((5/4)^4 N<P^5\). Thus
\(\sum v_q=4\). Each active \(q^e<4DP^{v_q}\), by applying
\(q'^f\ge(4/5)P^{v_{q'}}\) to the other active powers.
Put
\[
 y=N/\prod_{\rm active} q^e,\qquad C=P^{-4}\prod_{\rm active} L_q .
\]

## A rounding step

Start with \(R=1\) and process the active primes in increasing order.
While \(q\le128DR\), call q small and replace R by \(Rq\).
The rest are large. At each inclusion the new product is at most
\(128D R^2\), so \(R\le(128D)^{15}<P\). The four possible
individual bounds in order are \(128D\) raised to \(1,2,4,8\).
In particular \(R/q\le(128D)^{14}\) for every small q.
For \(T=\prod_{\rm small}(q-\chi(q))\), expanding the geometric
series gives

\[
 CyT=(D+P^{-4})R
  \prod_{\rm small}\left(1-(\chi(q)/q)^{e+1}\right)
  \prod_{\rm large} L_q/q^e.
\]

Each small correction differs from one by at most \(5/(4Pq)\)
because \(q^e\ge4P/5\). This is below \(2/(128DR)\) by the
bound on \(R/q\). Each large one differs by at most
\(1/(q-1)\le2/(128DR)\). For \(u=1/(64DR)\), the total product
differs from one by at most \((1+u)^4-1<5u\). Hence
\(\lvert CyT-DR\rvert<5/64+2R/P^4<1\), so the integers agree.

Every small q would make \(3\mid T\) whereas \(3\nmid DR\).
There are none. Therefore \(Cy=D\) and \(y=1\) since \(\gcd(N,D)=1\).
Every prime divisor is active. Also \(L_q=(e+1)q^e\bmod3\)
and \(3\nmid C P^4\), ruling out \(e=2\bmod3\).

## The signs contradict compositeness

Let \(X_q=\chi(q)q\). The local geometric sum implies
\(X_q^{e+1}=1\bmod P^{v_q}\). For odd e this implies
\(q^{(e+1)/2}=\pm1\bmod P^{v_q}\), using the two square roots of
one at an odd prime power. For \(e\ge3\) this gives
\(q^e\ge(P^{v_q}-1)^{3/2}>4DP^{v_q}\), impossible.
Thus every odd exponent is one and \(X_q=-1\bmod P^{v_q}\).

No proper divisor greater than one is \(\epsilon=\pm1\bmod P^2\).
Otherwise \(N=(aP^2+\epsilon)(bP^2+\epsilon)\) for positive a,b,
so \(P^2\mid a+b\) and
\(D=ab+\epsilon(a+b)/P^2\ge(1-P^{-2})(a+b)-1\ge P^2-2\).
Consequently every odd exponent has \(v_q=1\).

There is at least one odd exponent since \(\chi(N)=-1\).
Every even exponent is at least four. Thus the product of the
distinct q with even exponents is at most
\((N/(P-1))^{1/4}<P-1\). But \(\prod X_q^e=-1\bmod P\) and
\(X_q^e=X_q^{-1}\bmod P\), so \(\prod X_q=-1\bmod P\).
Removing the odd exponents leaves a product of primes equal to
\(\pm1\bmod P\), which forces the even part to be empty. We are
left with four odd exponents, each contributing minus one, contradicting
the required negative sign.

## Controls and limits

Two 809-bit prime controls with \(P=2^{201}+651,2^{201}+38211\)
and \(D=16\) have independent base-two Pocklington certificates.
Four composite controls use the same D and different offsets.
Their supplied small parts are 17, 17, 41 and \(17^2\). FLINT
proved the four remaining cofactors prime. Direct summation over
their certified divisors and the two prime lists gave exactly two
passes. Separately, direct integer theta convolution agreed with
paired signed divisors at all eight \(N=1+F^4\) with even
\(2\le F\le22,\ 3\nmid F\), including four primes.

An adverse panel outside the size condition contained 1,250 numbers
\(1+DP^4<3500000\) at primes 5 through 29 with \(D=4\bmod6\).
Of 940 composites, 434, 64, 17 and 5 respectively passed divisibility
by \(P,P^2,P^3,P^4\). In particular \(S(842501)=-760000\)
is divisible by \(5^4\). The quartics \(1+70^4\) and \(1+182^4\)
pass at the third power of 5 and 7 respectively. These controls show
the danger of extrapolating the criterion outside its hypotheses.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_inspector_signed.py
~~~
