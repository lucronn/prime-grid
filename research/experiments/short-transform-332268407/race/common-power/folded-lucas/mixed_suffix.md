# A quarter-length certificate using a small odd order

A single untrusted checkpoint can prove primality of \(N=h2^m+\delta\)
in both search families. The new verifier uses \(\lfloor m/4\rfloor\)
squarings for the plus sign or one fewer Lucas doublings for the minus
sign, followed by powers of size at most \(h\) and one gcd. It needs
an odd part in the witness order. The [binary certificate](suffix.md)
covers primes where the chosen generator lacks that part.

On the [current Proth list](proth_eta_band31.md) the projected difference
between verification budgets is about **113 seconds** before pricing
the gcd. Both verification methods take about 6.53 days at the planning
rate. Producing the checkpoint by ordinary powering still uses a full
chain to decide primality. The [search for a selector](proth_eta_products.md)
therefore has the same unresolved cost.

[Verifier and producer](mixed_suffix.py) · [Independent checks](check_mixed_suffix.py)

## Divisor theorem

Let \(m\ge4\), \(h>1\) odd, \(\delta\in\{1,-1\}\). Set
\[
 s=\lfloor m/4\rfloor+1,\quad B=2^s,\quad H=2^{4s-m},\qquad
 u=\prod_{p^e\parallel h}p^{\lceil e/3\rceil}.
\]
Then \(H\) is even, \(H\mid B^2\), \(u\mid h\) and \(h\mid u^3\).
Exclude the following inputs.

* For \(\delta=-1\), \(h2^m\) is a square.
* For either sign, \(h2^m\) is a cube.
* \(h=u^3,\ H=2,\ B=4(u-\delta)\).

All excluded inputs are composite. The first two have the elementary
power splits. In the last case, with \(D=Bu\), the factors are
\[
  D(2u-\delta)+\delta,\qquad D(D-\delta(2u-\delta))+1 .
\]
For the remaining inputs, **no proper divisor greater than one is
\(1\bmod Bu\)**. With the minus sign the same holds at \(-1\bmod Bu\).

### Plus sign

A forbidden factorization has factors \(Bua+1,Bub+1\), since the other
factor must also be 1 modulo \(Bu\). Both \(a,b\) are positive.
Reduction modulo \(B^2\) gives \(u(a+b)=tB\) for a positive integer \(t\).
Thus
\[
 hB^2/H=u^2ab+t,\qquad u\mid t,\qquad h\mid ut .
\]
The last divisibility follows on multiplying the identity by \(u\).
Put \(A=t/u,\ C=Hut/h\). Both are positive integers and \(H\mid C\).
With \(X=a,\ Y=B\) one has
\[
 u^2X^2-utXY+(h/H)Y^2=t,\qquad 0<X<AY .
\]
The reflections \(X\gets AY-X\) and \(Y\gets CX-Y\) preserve the equation.
They never make a positive solution negative. If \(X>AY\),
\(u^2X(X-AY)>t\). If \(Y>CX\), \((h/H)Y(Y-CX)>t\).
At least one reflection strictly reduces its coordinate. Otherwise
\(2X\le AY,\ 2Y\le CX\), which imply
\(u^2X^2+(h/H)Y^2\le utXY\) by adding the scaled inequalities.

Descend to an axis. In reverse, the reflections alternate, each strictly
increasing the changed coordinate. From \(X=0,\ Y=Y_0>0\), both
coordinates remain multiples of \(Y_0\) and \(Y/Y_0\) stays odd since
\(C\) is even. To reach \(B\), we must have \(Y_0=B\). This leaves
\(X=0\) or \(X=AY\), both impossible. The other axis is treated below.

### Minus sign

The two factors are \(Bua+1,Bub-1\), in either order. Equal coefficients
make the core a square. Otherwise put \(X=\min(a,b)\) and
\(u|a-b|=tB\). The product gives \(hB^2/H=u^2ab\pm t\), so the same
\(A,C\) are integral. At \(Y=B\) the form
\[
 F_+(X,Y)=u^2X^2+utXY-(h/H)Y^2
\]
equals \(t\) or \(-t\). Write \(F_-\) for the form with the opposite
cross term. Change \(Y\gets Y-CX\) to obtain \(F_-\) with the same
value. Then change \(X\gets X-AY\) to restore \(F_+\).

Neither subtraction can overshoot. For \(0<Y<CX\),
\[
 F_+ = u^2X^2+(h/H)Y(CX-Y)
     \ge u^2X^2+utX/2>t ,
\]
using \(j(n-j)\ge n/2\) for integers \(0<j<n\). For \(0<X<AY\),
\(-F_-=(h/H)Y^2+u^2X(AY-X)>t\) by the same bound. Each subtraction
lowers the sum until an axis is reached. From \(X=0,\ Y=Y_0\) the
reverse additions preserve divisibility by \(Y_0\) and oddness of
\(Y/Y_0\). At least one addition increased \(Y\), since the first
forward subtraction lowered \(B\). This excludes that axis.

### The remaining axis for either sign

From \(Y=0,\ X=X_0>0\) we have \(t=u^2X_0^2\) and
\(C=H(u^3/h)X_0^2\). Every subsequent \(Y\) is divisible by \(C\).
Since \(B\) is a power of two, \(u^3=h\) and \(X_0=2^a\) for \(a\ge0\).

List the changed values of \(Y\), starting at zero. The reverse steps
give
\[
 Y_j=H2^{3a} U_j,\quad
 U_0=0,\quad U_1=1,\quad U_{j+1}=P U_j-U_{j-1},\quad
 P=AC-2\delta=Hu2^{4a}-2\delta .
\]
Indeed the alternating update pair has determinant one and trace \(P\).
Here \(P\ge4\) is even. The terms grow strictly and \(U_j\equiv j\bmod2\).
Also \(U_d\mid U_j\) for \(d\mid j\), since the companion matrix
raised to \(d\) is \(U_d\) times itself minus \(U_{d-1}\) times the
identity. A power of two \(U_j\) therefore requires \(j\) to have no
odd divisor above one. The term \(U_4=P(P^2-2)\) contains an odd
factor above one, ruling out every multiple of four.

At \(j=1\), \(B=H2^{3a}\) implies \(m=3(s+a)\), a cube core. At
\(j=2\), \(P\) must be a power of two. If \(H2^{4a}\) is a multiple
of four then \(P\equiv2\bmod4\) and \(P>2\), impossible. This leaves
\(H=2,\ a=0\), giving \(B=4(u-\delta)\), the last explicit exception.
This proves the exclusion.

For \(u\mid h,\ h\mid u^3,\ u^3>h,\ u\ge2\) the proof also works with
\(B=b^s,\ H=b^{4s-m}\) for any \(b\ge2\) coprime to \(h\), excluding a
square core for the minus sign. On the first axis \(Y/Y_0\) stays
coprime to \(b\) by reduction modulo each prime of \(b\). On the second
axis \(C\) contains a divisor \(u^3/h>1\) coprime to \(b\), so the
recurrence is unnecessary. This generalization concerns the divisor
theorem. The verifier uses the dyadic case.

## Checking one residue

The seed is a scalar \(z\) for \(\delta=1\) and a trace \(z+z^{-1}\)
for \(\delta=-1\). In the trace case write \(V_j(z+z^{-1})=z^j+z^{-j}\).
Modulo every prime divisor \(q\) of \(N\), a supplied trace determines
roots of a quadratic with constant term 1. Frobenius fixes or inverts
each root. Its order therefore divides \(q-1\) or \(q+1\).

For a positive odd \(d\) let
\[
 L_d=z^{Bd/2}+1\quad(\delta=1),\qquad
 L_d=V_{Bd/4}(z+z^{-1})\quad(\delta=-1).
\]
Compute \(L_h=0\bmod N\) and require
\[
 \gcd\left(N,\ \prod_{p^e\parallel h}L_{h/p^{e-r+1}}\right)=1,\qquad
 r=\lceil e/3\rceil\ \text{for that prime}.
\]
The code first forms the scalar at \(B/2\) or trace at \(B/4\), then
performs only short powers. A zero \(L_d\bmod q\) is equivalent to
\(z^{Bd/2}=-1\) for both signs. Thus the order has 2-part exactly \(B\)
and odd part dividing \(h\). Each probe rules out an odd part with
\(p\)-valuation below \(r\). Consequently \(Bu\) divides every local
order. Every \(q\) must lie in a forbidden residue class, so \(N\) itself
must be prime. Failure of an arbitrary seed is inconclusive.

## One pass for generation

The [Proth inputs](proth_eta_band31.md) have \(N\equiv17\bmod24\).
For prime \(N\), Euler's criterion gives \(3^{(N-1)/2}=-1\).
The [Riesel inputs](../folded-square/batch.md) have \(N\equiv7\bmod24\).
Here \(\alpha=2+\sqrt3\) has trace 4, norm 1 and
\(\alpha^{(N+1)/2}=-1\) on primes. Thus the respective generators
have full 2-part \(2^m\) on primes.

Save the scalar or trace after \(m-s\) updates, without applying \(h\).
Also save the state at \(m-s_{\rm old}\) from the [binary schedule](suffix.py).
Complete the chain, then apply \(h\) and the probes to the terminal state.
If the full test succeeds and the probes pass, send the new checkpoint.
If the full test succeeds and the probes fail, apply \(h\) to the
earlier checkpoint and send that as a binary certificate. The verifier
can check either single checkpoint without trusting any preceding state.
When the older schedule is unavailable on small inputs, the reference
producer allows \(h<2^m-2\) and uses the entire binary order for the
fallback. In that case \(2^m-1>\sqrt N\). Its Python arithmetic is
for validation.

## Measurements and limits

The Proth batch has \(2+3t=2^a h<2^{28}\) and \(m=332192807+a\).
The [pure powers](proth_eta_collision.md) already have factors. Since
\(3\nmid h\), at most seven distinct primes divide \(h\). Ordinary
binary powering needs at most 54 modular products per short power,
so eight powers and the product for the gcd cost at most 439 modular
products. The table uses the [planning rate](shift_budget.json)
of \(2256001/332268407\) seconds per modular update and charges each
short product as one update. Gcd, checkpoint I/O and hardware variation
are outside these projections.

| Independent verification | Main chain upper bound | Modeled seconds |
|---|---:|---:|
| Prior binary, Proth | 83,065,262 | 563,987.76 |
| Mixed, Proth including short powers in time | 83,048,208 | 563,874.95 |
| Prior binary, Riesel | 83,066,149 | |
| Mixed, Riesel before Lucas ladders | 83,048,201 | |

A 365-day budget with 1,000 seconds for setup, one full test and a
binary verification reserve gives 28,715,011 seconds before unpriced
overhead. This is about 5.46 seconds per eligible Proth label in the
[conditional search plan](proth_eta_histogram.md). Almost all the gain
over reserving two full tests comes from the older binary certificate.
No affordable method has supplied the required aggregate parity.

## Independent checks

~~~sh
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B check_mixed_suffix.py
~~~

* 5,334 dyadic factorizations and 33,867 proper divisors recovered the
  106 exceptional inputs exactly. A further 2,764 inputs with bases
  3 through 12 covered 26,146 proper divisors under the strict inequality.
* All 122,400 possible seed values on 120 small inputs gave exactly the
  predicted number of successes from cyclic group orders. All 790
  accepted seeds were on primes.
* On 6,174 inputs of each sign, FLINT found 155 plus primes and 160
  minus primes. Each sign used 141 mixed certificates. The other 14
  and 19 primes used the binary fallback. All seeds matched independent
  Python modular exponentiation or quadratic-ring multiplication.
  On 494 smaller inputs without a binary schedule the producer used
  126 mixed and 12 full-order certificates. All outcomes agreed with FLINT.
* The replay includes five composite inputs with seeds satisfying every
  order check before the exclusions. For example, with \(h=65^3,m=31\)
  the scalar 79921574672867 meets the order checks modulo
  \(589752696832001=2146561\cdot274743041\). With \(h=15^3,m=23\)
  trace 18210733124 meets them modulo
  \(28311551999=29759\cdot951361\). The exceptional second step
  rejects both. The code also tests composites passing only the
  power-of-two condition and rejects malformed inputs.
