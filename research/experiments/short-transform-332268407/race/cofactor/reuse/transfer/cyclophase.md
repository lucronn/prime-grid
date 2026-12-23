# Predicting Mersenne power residues from small cyclotomic bases

Let \(p\ge5\) be prime, \(M=2^p-1\), \(d>1\), \(p\nmid d\), and
\(a=\Phi_d(2)\). The prediction works even if \(p\mid a\). Write
\(\xi=\zeta_d,\ F=\mathbf Q(\xi),\ r=p^{-1}\bmod d\). Define
\[
 T=\frac{(2-\xi^r)^p-(2-\xi)}{p(1-\xi)},\qquad
 E=\operatorname{Tr}_{F/\mathbf Q}(T)\pmod p .
 \tag{1}
\]
Reduction of the numerator modulo \(p\) gives zero by Frobenius. The
denominator \(1-\xi\) is a unit at every place over \(p\), so the trace
is \(p\)-integral. If \(M\) is prime then
\[
 a^{(M-1)/p}\equiv 2^E,\qquad
 a^{(M-1)/(2p)}\equiv (a/M)\,2^{E/2\bmod p}\pmod M .
 \tag{2}
\]
Here \((a/M)\) is the Jacobi symbol. For \(d=2\), \(\xi=-1\) and
\(E=3q_p(3)/2\), where \(q_p(3)=(3^{p-1}-1)/p\bmod p\). The second
answer is \(-2^{3q_p(3)/4\bmod p}\), since \(M\equiv7\bmod12\).

At \(p=337{,}223{,}773\), the second answer for base 3 would be
\(-2^{65{,}796{,}375}\). For bases 5 and 7 the predictions are respectively
\(2^{35{,}918{,}652}\) and \(-2^{111{,}560{,}964}\). The exponent on the
left still has 337,223,744 bits. Ordinary powering needs at least that
many levels of binary products to reach this exponent from 1 in an
addition chain. The calculation below predicts the right side quickly.
An independent comparison at the target remains expensive.

## What the prediction computes on composites

For every prime \(q\mid M\), 2 has order \(p\) modulo \(q\), and
\(q\equiv1\bmod 2p\). Also \((a,M)=1\), since \(a\mid 2^d-1\) and
\((d,p)=1\). Define \(e_q\in\mathbf Z/p\) by
\[
 2^{e_q}\equiv a^{(q-1)/p}\pmod q .
\]
Then for every such \(M\),
\[
 \boxed{E=\sum_{q^b\parallel M} b e_q\bmod p.} \tag{3}
\]
In a prime field this gives the first part of (2). Raising the second
power on the left of (2) to \(p\) gives its Legendre sign, since the
square of that power is \(2^E\). This proves the second part as well.
On composites, (3) describes a character product. Agreement between two
ways of computing this product supplies no primality evidence. Any direct
match in the second part of (2) implies \(a^{M-1}=1\bmod M\) by raising
to \(2p\).

## Global calculation

Put \(\zeta=\zeta_p,\ K=\mathbf Q(\zeta),\ L=F(\zeta)\). Use the arithmetic
Hilbert symbol
\[
 [u,v]_w=\operatorname{rec}_w(v)(u^{1/p})/u^{1/p}
\]
in \(L_w\), with a uniformizer acting by arithmetic Frobenius on an
unramified extension. We use bilinearity, alternation, the Steinberg
relation \([u,1-u]=1\), and the global product formula. Set
\[
 A=\xi-\zeta,\qquad B=2-\zeta,\qquad \gamma=2-\xi .
\]
The element \(A\) is a global unit since \(\zeta/\xi\) has order \(pd\)
with at least two distinct prime divisors, so \(\Phi_{pd}(1)=1\).
The ideal of \(B\) in \(K\) has quotient
\(\mathbf Z[\zeta]/(2-\zeta)=\mathbf Z/M\) by evaluation at 2.
Each \(q^b\parallel M\) contributes a single degree-one prime with
multiplicity \(b\) and \(\zeta\mapsto2\).

Away from \(p\) the product of \([A,B]_w\) is therefore
\(\zeta^{\sum b e_q}\). Indeed, over a place of \(K\) dividing \(B\)
one may take the norm of \(A\) down to \(K\) in this product, by the
projection formula. Equivalently at a prime of residue degree \(f\) over
\(q\) the unit symbol uses the exponent
\((q^f-1)/p=((q^f-1)/(q-1))((q-1)/p)\). The valuation of \(B\)
upstairs includes the ramification index, giving the residue norm
with exactly its required multiplicity. Since \(p\nmid d\),
\(\operatorname{Norm}_{L/K}A=(-1)^{\varphi(d)}\Phi_d(\zeta)\),
reducing to \(\pm a\). The sign is a \(p\)-th power. Other finite
places away from \(p\) pair two units. All infinite places are complex.

## The local calculation at \(p\)

For \(v\mid p\) in \(F\), the field \(F_v\) is unramified over
\(\mathbf Q_p\), with residue field \(k\). Adjoining \(\zeta\) is totally
ramified of degree \(p-1\). Write \(\pi=\zeta-1\) and
\(U_j=1+\pi^j\mathcal O_{F_v(\zeta)}\). For \(c,b\in\mathcal O_{F_v}\),
\[
 [1+c\pi,1-pb]=\zeta^{-\operatorname{Tr}_{k/\mathbf F_p}(\bar c\bar b)}.
 \tag{4}
\]
The following derivation fixes the sign and the behavior over unramified
extensions. Logarithm and exponential give \(U_{p+1}\subset L_w^{\times p}\).
For \(x,y\) of positive valuation and \(x\ne0\), Steinberg applied to
\(-x(1+y)\) gives
\[
 [1+x,1+y]=[-x(1+y),1+xy/(1+x)].
\]
Thus pairs of depths summing to at least \(p+1\) vanish. All units kill
\(U_p\), since their Teichmüller parts are \(p\)-th powers. At depths
1 and \(p-1\), only \(xy\bmod\pi^{p+1}\) and the valuation 1 of the first
increment matter. Consequently the left side of (4) equals
\([\zeta,1-pcb]\), including when either side is trivial by depth.
On \(\zeta_{p^2}\) the action of a unit is by its inverse local norm
to \(\mathbf Q_p\). The norm of \(1-pcb\) is
\((1-p\operatorname{Tr}_{k/\mathbf F_p}(\bar c\bar b))^{p-1}\bmod p^2\).
This gives (4).

Write \(R=B/A=1+\gamma/A\). Alternation and Steinberg give
\[
 [A,B]=[A,R]=[\gamma,R],
\]
since \([-\gamma/A,R]=1\) and \(-1\) is a \(p\)-th power.

* **If \(\gamma\) is a unit**, let \(\sigma\) act by \(\xi\mapsto\xi^p\)
  and put \(\delta=((\sigma^{-1}\gamma)^p/\gamma-1)/p\). The numerator
  \((\sigma^{-1}\gamma)^p\) agrees with the Teichmüller lift of
  \(\bar\gamma\) modulo \(p^2\). Hence \(\gamma\) modulo its Teichmüller
  part equals \(1-p\delta\bmod p^2\). Put \(c=(2-\xi)/(1-\xi)\).
  We have \(R=(\xi-1)^{-1}(1-c\pi)\bmod\pi^2\). The constant
  \((\xi-1)^{-1}\) belongs to the unramified field, so after removing
  its Teichmüller part it has depth at least \(p-1\). Applying (4) with
  the arguments reversed gives
  \([A,B]=\zeta^{-\operatorname{Tr}_{k/\mathbf F_p}(\overline{c\delta})}\).
  Here \(c\delta=T\).
* **If \(\gamma=p h\) is a nonunit**, use \([A,R]\) directly.
  Now \(A=(\xi-1)(1-\pi/(\xi-1))\) and
  \(R=1+ph/(\xi-1)\bmod\pi^p\). Formula (4) gives the same expression
  with \(h/(\xi-1)^2\) in place of \(c\delta\). This reduces to \(\bar h\)
  because \(\bar\xi=2\). Expression (1) also reduces to \(\bar h\),
  since \(\sigma^{-1}\gamma\) is divisible by \(p\) at this place.
  This covers arbitrary positive valuations of \(\gamma\).

Summing the local residue traces gives the reduction of the rational
trace in (1). The product formula cancels their negative sign against
the symbols away from \(p\), proving (3).

## Integer evaluation and domain

Compute the numerator of (1) modulo \(p^2\) in
\((\mathbf Z/p^2)[X]/(X^d-1)\). Each coefficient is divisible by \(p\),
since \(rp\equiv1\bmod d\). After dividing, work modulo \(p\). At a
primitive \(d\)-th root use
\[
 (1-\xi)^{-1}=\frac1d\sum_{j=0}^{d-1}(d-1-j)\xi^j,\qquad
 \operatorname{Tr}(\xi^j)=\sum_{t\mid(d,j)}t\mu(d/t).
\]
The first identity follows by multiplication and the second by Möbius
inversion. The inverse is evaluated only at primitive roots. Cyclic
convolution costs \(O(d^2\log p)\) small modular operations for the
power. The Jacobi sign follows by quadratic reciprocity with
\(M\bmod a=(2^p-1)\bmod a\).

The case \(d=1\) has base 1. When \(p\mid d\) the inverse \(r\) in (1)
does not exist. For \(d=p^j b,\ j\ge1,\ p\nmid b\), the exact reductions
come from \(\Phi_{p^j b}(X)=\Phi_{pb}(X^{p^{j-1}})\).

* For \(j\ge2\) the base reduces to \(\Phi_{pb}(1)\), equal to \(p\)
  for \(b=1\) and 1 otherwise.
* For \(j=1,\ b=1\) the base equals \(M\). For \(j=1,\ b>1\) it
  reduces to \(\Phi_b(1)/\Phi_b(2)\bmod M\). The denominator is a unit.
  The numerator is 1 unless \(b\) is a prime power \(\ell^k\), in
  which case it is \(\ell\), possibly a divisor of \(M\).

The replay rejects these indices at the formula entry point. It separately
checks the reductions at 109 multiples of \(p\) through 253 for
\(p=5,7,11\). For example \(\gcd(\Phi_{253}(2),M_{11})=23\).
A separate phase for \(p\) or \(\ell\) may be needed after a unit reduction.

## Replay

Run `rtk proxy nice -n 19 python3 -B cyclophase.py` here.
The [standard-library replay](cyclophase.py) compares its results with
[cyclophase.json](cyclophase.json). It checks \(2\le d\le32,\ p\nmid d\)
against direct powering at 11 Lucas–Lehmer verified primes and local
exponents from trial division at six composite Mersennes. All 326 prime
cases and all 182 composite cases agreed with (3), including 13 cases
with \(p\mid\Phi_d(2)\). The direct half-power comparison passed on
every prime case. The only composite match was \(p=11,d=23\), where
\(\Phi_{23}(2)\equiv1\bmod2047\). The two large target tables are
predictions computed using small integers.
