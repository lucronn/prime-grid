# An elliptic certificate with a smaller order requirement

For part of the [Riesel block](proof.md) a complex multiplication
certificate needs order \(2^{68729556}\), down from \(2^{83066151}\)
in the [Lucas certificate](suffix.md). The proof uses extra information
about the factors when \(-7\) is a square. A mixed factorization would
force a square or cube, and three factors where \(-7\) is a nonsquare
would force a fourth power.

**The smaller exponent costs more in the arithmetic schedules tested.**
One schedule has 34,364,777 elliptic doublings and 25,774,198 additions
over a quadratic algebra. A cheaper schedule on abscissas alone still
uses **274,918,220** base-ring products, compared with **83,066,149**
modular squares in the Lucas check. These are operation counts for the
specified formulas. Full-size verification times remain unmeasured.

The condition \(n\bmod7\in\{3,5,6\}\) covers 6,042,733 of the 12,082,520
[original survivors](sieve.json) and 5,438,222 of the 10,874,643
[extended survivors](paired_band.json). These counts measure eligible
positions. Every prime in those positions admits a certificate.
[Code](cm_order.py) · [Replay](cm_order.json)

## Certificate and endomorphism

Take \(n=k2^m-1\), positive odd \(k\), \(\gcd(n,42)=1\), with
\(n\bmod7\) as above. Require that \(n+1\) be neither a square nor a
cube. In the block \(m=332192808\) is divisible by six, \(k\equiv5\bmod6\)
excludes squares and the sieve eliminated all cube multipliers.
For \(B=2^s\), require
\[
 s\ge4,\qquad 4s\le m,\qquad n+1\le B^{29/6}/4096.
 \tag{1}
\]
With \(k<2^b\), taking \(s=\lceil6(m+b+12)/29\rceil\) suffices for
the last condition. The block uses \(b=31\).

Work over \(A=(\mathbf Z/n)[u]/(u^2+7)\) on the curve
\[
 E:\ y^2=x^3-35x-98,\qquad
 \lambda=(1+u)/2,\quad r=\lambda-4,\quad R=(r,0),\quad c=3r^2-35.
\]
The witness is an affine point \(P\) on \(E(A)\), including its
ordinate. Check the curve equation and
\[
                       \boxed{\ \phi^{s-1}P=R\ }.
\]
For \(\phi\) use the following degree-two isogeny followed by a scaling,
sending the identity and \(R\) to the identity.
\[
 \phi(x,y)=\left(
 \frac{x+c/(x-r)}{\lambda^2},\
 \frac{y(1-c/(x-r)^2)}{\lambda^3}\right).
\]
In affine arithmetic require every denominator actually used to be a
unit. A failed inversion invalidates that computation. The abscissa
method below gives a check with one final unit condition.

The discriminant is \(-2^{12}7^3\). Direct substitution, or the
two-isogeny with kernel \(\{O,R\}\), gives the unscaled target
coefficients \(-35-5c=-35\lambda^4\) and
\(-98-7rc=-98\lambda^6\). The pullback of the invariant differential
is multiplication by \(\lambda\). In characteristic zero the
differential map on endomorphisms is injective. Hence
\[
  \phi^2-\phi+[2]=0,\qquad
  \bar\phi=1-\phi,\qquad \phi\bar\phi=[2],
\]
where the bar replaces \(u\) by \(-u\). These identities specialize
at every prime divisor by good reduction, and the kernel points of
\(\phi,\bar\phi\) stay distinct. The resulting order
\(\mathbf Z[\phi]\) is the maximal order of \(\mathbf Q(\sqrt{-7})\).

## Restrictions at each prime divisor

Fix a prime \(q\mid n\). In every field component of \(A\bmod q\),
\([B]P=O\) and \([B/2]P=\bar\phi^{s-1}R=R\).
Thus \(P\) has exact order \(B\).

**Inert case.** If \(-7\) is a nonsquare, the component is
\(\mathbf F_{q^2}\). The \(q\)-power Frobenius \(\pi\) interchanges
\(\phi,\bar\phi\) by conjugation. Hence \(2\phi-1\) anticommutes
with \(\pi\) and is invertible in the rational endomorphism algebra.
Conjugating the Frobenius equation
\(\pi^2-[a_q]\pi+[q]=0\) gives \(a_q=0\).
Therefore \(\pi^2=[-q]\). Since \(\pi^2P=P\), we get
\[
                            q=Bx-1,\qquad x\ge1 .
\]

**Split case.** If \(-7\) is a square, the two components are
copies of \(\mathbf F_q\). They furnish two rational points whose
\([B/2]\) images are \(R,\bar R\), distinct nonzero points of order two.
The points generate \(E[B]\). In a relation with coefficients not both
zero modulo \(B\), let \(e<s\) be the smaller 2-adic valuation of the
coefficients. Multiplication by \(2^{s-1-e}\) would give a nonzero
relation between \(R,\bar R\).
Thus \(\pi-1\) kills \(E[B]\) and factors through the separable map
\([B]\), giving \(\pi=1+B\gamma\) with \(\gamma\) an endomorphism.

Frobenius commutes with \(\phi\), so \(\gamma\) does too. The centralizer
of this quadratic field in the rational elliptic endomorphism algebra
is the field itself, in either the quadratic or quaternion case.
Integrality gives \(\gamma\in\mathbf Z[\phi]\).
Taking norms yields the additional constraint
\[
  q=1+BL+B^2 M,\qquad
  L=\operatorname{Tr}\gamma,\quad M=\operatorname{Norm}\gamma\ge1,
  \qquad 4M=L^2+7d^2\quad(d\in\mathbf Z).
 \tag{2}
\]
In particular \(q\ge(B\sqrt M-1)^2\ge(B-1)^2\). The ordinate check
ensures rational points on the specified curve in both components.
Allowing arbitrary twists from abscissas alone can change the
Frobenius signs.

## Excluding all composite possibilities

Count factors with multiplicity. The number of inert primes is odd
because \(n\equiv-1\bmod B\). Give each inert factor weight one and
each split factor weight two. Total weight at least five is impossible
by \((B-1)^5>B^{29/6}/4096\). A composite must therefore consist of
three inert factors or one factor of each type.

### Three inert factors

Write them as \(Bx-1,By-1,Bz-1\) with \(1\le x\le y\le z\).
Since \(B^4\mid n+1\), the sum \(x+y+z=Bt\) for a positive integer
\(t\). Hence \(z\ge Bt/3\), so
\[
              n\ge B^4xyt/24,\qquad xyt<B^{5/6}/128 .
\]
On substituting \(z=Bt-x-y\), expansion gives
\[
 \begin{aligned}
 Bv &= t+x^2+xy+y^2,\\
 (n+1)/B^3 &= v-(x+y)(t+xy)+Bxyt\\
            &= v+x^3-yt+Bx(yt-v).
 \end{aligned}
\]
Here \(v\) is integral by divisibility by \(B^3\).
Since \(t<B/4\), the first line forces \(y>\sqrt B/2\) and hence
\(x<B^{1/3}/64\). Also \(v\le(t+3y^2)/B<B/2\).
Thus \(|v+x^3-yt|<B\). The last line forces this expression to be
zero modulo \(B\), so \(yt-v=x^3\). Then \(n+1=B^4x^4\), excluded.

### One split and one inert factor

Multiply (2) by \(Bx-1\). Each factor is at least half its leading
term for \(B\ge16\), using \(|L|\le2\sqrt M\). Consequently
\[
                Mx<B^{11/6}/1024,\qquad |L|<B/16.
\]
Divisibility by \(B^2\) gives \(x=L+Bt\) with \(t\ge0\), and
\[
             n+1=B^2(t+L^2-M)+B^3(tL+xM).                  \tag{3}
\]

If \(t=0\), then \(x=L>0\). Write \(M=L^2+Bv\) by (3).
It follows that \(v\equiv L^3\bmod B\) and
\[
                        7d^2-3L^2=4Bv .
\]
After removing the common power of two from \(d,L\), the left side
on the reduced inputs is odd when their parities differ and is
\(4\bmod8\) when both are odd. Thus \(2\min(v_2(d),v_2(L))\ge s\),
taking \(v_2(0)=\infty\). Hence \(B\mid L^2\) and \(B\mid v\).
But \(|v|\le5M/B<B\), so \(v=0\) and \(n+1=B^3L^3\), excluded.

If \(t\ge1\), then \(x>Bt/2\), giving \(Mt<B^{5/6}/512\).
In (3) the first parenthesis is divisible by \(B\) and has magnitude
at most \(6Mt<B\). Therefore \(M=L^2+t\) and
\(B\mid L(L^2+2t)\). If \(L=0\), the factors are \(B^2t\pm1\) and
\(n+1\) is square. Otherwise put \(a=v_2(L)\) and
\(e=\min(a,v_2(d))\). We have
\[
         4t=7d^2-3L^2,\qquad 2(L^2+2t)=7d^2-L^2.
\]
On removing \(2^{2e}\) from the second right side, the result is
odd or \(6\bmod8\). Thus \(v_2(L^2+2t)\le2e\), giving \(s\le a+2e\).
The first equality implies \(t\ge2^{2e-2}\). This forces
\(Mt\ge L^2t\ge2^{2a+2e-2}\ge B/4\), a contradiction.
This proves sufficiency of the certificate.

## Finding a witness on a prime

For every eligible prime \(p\), quadratic reciprocity gives
\((-7/p)=(p/7)=-1\). The inert calculation yields
\(\#E(\mathbf F_p)=p+1\). There is exactly one rational nonidentity
point of order two, \((7,0)\), so the rational 2-primary subgroup is
cyclic. Choose \(Q\) with \([(p+1)/2]Q=(7,0)\), which holds for half
the group. Put \(Q'=[k2^{m-s}]Q\), then \(P=\bar\phi^s Q'\).
Indeed \(\phi^{s-1}P=\bar\phi[B/2]Q'=\bar\phi(7,0)=R\)
because \(R+\bar R=(7,0)\).

This construction still requires a rational prefix of 263,463,252
doublings after the odd multiplier, followed by projection. The
extra test on \(Q\) during generation can be replaced by checking the
final certificate and trying another point if needed. The method
addresses verification of a supplied point.

## Two verification schedules

Write \(\lambda^{s-1}=a+b\lambda\). The norm
\(a^2+ab+2b^2=2^{s-1}\) limits the integer widths to roughly \(s/2\).
The replay computed the actual coefficients by binary powering,
obtaining 34,364,778 and 34,364,777 bits in absolute value.
Use simultaneous binary multiplication on the signed points
\(P,\phi(P)\), precomputing their sum. Initialize from the highest
nonzero joint digit. The remaining digits require **34,364,777**
doublings and **25,774,198** nonzero digit additions.

For a concrete operation count take usual Jacobian doubling with
\(S=4XY^2,\ M'=3X^2-35Z^4,\ X'=M'^2-2S,\ Y'=M'(S-X')-8Y^4,\ Z'=2YZ\).
This takes six squares and three products over \(A\). Ordinary mixed
Jacobian addition with an affine table point takes three squares and
eight products. An extension product costs three base products by
Karatsuba, and a square costs two by computing \(ab\) and
\((a+b)(a-7b)\) for \(a+bu\). The nominal binary schedule therefore
costs \(21\cdot34364777+30\cdot25774198=1494886257\) base products,
before setup, exceptional-point handling and unit checks. The small
replay uses affine arithmetic for this joint computation.

A cheaper check first verifies \(P\) including its ordinate, then
retains only \(x=X/Z\). Let \(d_0=5-3\lambda\), so \(d_0^2=c\).
At each step compute
\[
 U=(X-rZ+d_0 Z)^2,\qquad V=(X-rZ-d_0 Z)^2,
\quad
 (X':Z')=\big(2d_0(U+V)+r(U-V):\lambda^2(U-V)\big).
\]
Division of the two coordinates gives exactly the abscissa of \(\phi\).
These homogeneous forms have no common zero on a projective line in
any component since \(2d_0\) and \(\lambda\) are units.
After \(s-1\) steps require \(Z\) a unit and \(X=rZ\). The only
point above \(r\) is \(R\). The constants use small integers and
halves. The two extension squares per step give
\(4(s-1)=274918220\) base products plus linear work and endpoint
checks. This is about 3.31 times the Lucas square count.

## Checks

The [replay](cm_order.py) verified the endomorphism equation and the
projective map on 13,581 point and orientation combinations over 35
inert and 28 split primes below 320. It counted rational points to
check the inert Frobenius trace and, in the split cases, searched
both orientations independently and checked (2) at their common
depth. Nine inert Riesel primes from 171 through 279 bits passed the
joint computation, iterated isogeny and projective checks. Negating
the witness also passed. Doubling it or using an off-curve input failed.

The coverage replay rebuilds the original bit mask and removes the
[archived factors](transfer.json) and [extended band](paired_band.json),
checking both hashes. Since \(n_j\equiv1-j\bmod7\), the eligible
index classes are 2, 3 and 5 modulo seven.

    rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B cm_order.py
    rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B cm_order.py --coverage
