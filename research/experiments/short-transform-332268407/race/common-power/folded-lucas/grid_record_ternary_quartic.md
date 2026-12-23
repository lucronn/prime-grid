# Power substitutions on the aligned grid

The quartic for the repeated positive branch stays irreducible after
**every positive integer power substitution**, even with a nonzero
scalar in \(\mathbf Q(\sqrt{-7})\). This covers attempts to split a
long extension into equal shorter blocks and factor the resulting
polynomial. On the [1,305 exported candidates](grid_record_ternary_alignment.md)
the corresponding integer forms also have no common divisor of all
their values. Checking the possible factors from the source and the
leading coefficient eliminated zero more candidates.

[Replay](grid_record_ternary_quartic.py) ·
[Shared factors and primitive points](grid_record_ternary_sharing.md) ·
[Repeated-branch geometry](grid_record_ternary_insertion.md)

## The form evaluated by each pixel

Take any positive odd \(e\) and integral \(x,y,z\) with
\(x^2+3y^2+z^2=C=2^e\). Apply
\(G(x,y,z)=(2z,x-y,x+3y)\) repeatedly to get \(x_j,y_j,z_j\).
Put \(N_j=4^j C-z_j^2\). Write
\[
 \delta=\sqrt{-7},\quad K=\mathbf Q(\delta),\quad
 \pi=(1+\delta)/2,\quad T=\pi/\bar\pi,\qquad S=x+y+z,
\]
\[
 P=\frac{7z-3S+(x-3y)\delta}{2},\qquad
 M=P\bar P=7C-3S^2>0 .
\]
The strict inequality follows from the norm identity, since \(P=0\)
would require \(7C=3S^2\), impossible at three. The move doubles \(S\)
and multiplies \(P\) by \(\pi^2\), as seen by substitution. Thus
\[
 \frac{z_j}{2^j}=\frac{3S+PT^j+\bar P T^{-j}}7.
\]
Define the homogeneous quartic and its ordinary polynomial
\[
 H(X,Y)=49 C X^2Y^2-(P X^2+3SXY+\bar P Y^2)^2,\qquad F(t)=H(t,1).
\]
In particular \(H(\pi^j,\bar\pi^j)=49N_j\).
Using \(X=a+b\delta,\ Y=a-b\delta\) gives the rational form
\[
 \frac{H(X,Y)}{49}
 =C(a^2+7b^2)^2-
       [z a^2-2(x-3y)ab+(6S-7z)b^2]^2.                   \tag{1}
\]
For any \(m\ge1\), replacing \(X,Y\) by \(X^m,Y^m\) in the left
side gives an integer form of degree \(4m\) in \(a,b\). Indeed
write \(X^m=a_m+b_m\delta\) and use (1) at \(a_m,b_m\).

## The four roots

Let \(J=\mathbf Q(\sqrt{21})\), \(R=J(\sqrt2)\) and \(L=R(\delta)\).
These fields have degrees 2, 4 and 8 over the rationals. The real
field \(R\) has independent square roots of 2 and 21, and adjoining
the imaginary \(\delta\) doubles its degree. Put \(D=\sqrt{21}/7\),
so \(D^2=3/7\). For \(\epsilon=\pm1\), the quadratic
\[
 P t^2+(3S-7\epsilon\sqrt C)t+\bar P=0
\]
has discriminant \(21(S-\epsilon\sqrt C)^2\). Its roots are
\[
 r_{\epsilon,\eta}=
  \frac{(1-\eta D)(\epsilon\sqrt C+\eta DS)}{2B},
       \qquad B=P/7,\quad\eta=\pm1.                      \tag{2}
\]
Since \(e\) is odd, \(S\ne\pm\sqrt C\). These four nonzero roots
are distinct. Changing the two signs independently is the action
of the automorphisms of \(L/K\). In particular \(K(r)=L\)
for each root \(r\).

## Every power and scalar twist

**Claim.** For every \(c\in K^\times\) and every integer \(m\ge1\),
\(F(cX^m)\) is irreducible over \(K\). The degree-\(4m\) form
obtained from (1) is consequently irreducible over \(K\) and over
\(\mathbf Q\). Homogenization adds no factor since both end
coefficients are nonzero, and the change from \(X,Y\) to \(a,b\)
is invertible over \(K\).

Take a root \(r=r_{\epsilon,\eta}\). Put \(h=r/c\), choose
\(\gamma^m=h\), and let \(n=[L(\gamma):L]\). Then \(n\le m\)
and \(Y=\operatorname{Norm}_{L(\gamma)/L}(\gamma)\) satisfies
\[
                            Y^m=h^n.                    \tag{3}
\]
We prove \(m\mid n\). Since \(K(\gamma)\) contains \(r\), this
gives \([K(\gamma):K]=4m\), as required.

**Odd part.** Write \(u_\eta=(5-\eta\sqrt{21})/2\). Flipping
\(\sqrt2\) in (2) and multiplying gives
\(-u_\eta\bar B/B\). Multiplication by the complex conjugate then
yields
\[
       \operatorname{Norm}_{L/J}(h)
            =\left(\frac{u_\eta}{c\bar c}\right)^2.
\]
Set \(Z=\operatorname{Norm}_{L/J}(Y)\), and let a prime on \(Z\)
denote the nontrivial conjugation of \(J\). Equation (3) gives
\[
                      (Z/Z')^m=u_\eta^{4n}.
\]
Here \(u_\eta\) is a unit of norm one. In the real embedding where
it exceeds one it is the smallest unit greater than one. To see
this, a unit \(v>1\) in \(J\) has \(v-v'=b\sqrt{21}\) for an
integer \(b\) and \(|v'|=1/v\). A unit below
\((5+\sqrt{21})/2\) has \(|b|<2\), and \(b=0\) would give a
rational unit. With \(|b|=1\) its integral trace has square
\(21\pm4\), forcing trace 5 and equality with the claimed minimum.

Since a number whose positive power is a unit is itself a unit,
divide \(|Z/Z'|\) by \(u_\eta^{\lfloor4n/m\rfloor}\). The result
lies in \([1,u_\eta)\) and must be 1. Hence \(m\mid4n\).

**Power of two.** We exhibit a prime of \(L\) at which \(h\)
has odd valuation. All valuations below give a uniformizer value
one. This suffices by (3).

* Suppose \(2v_2(S)<e\). The odd part of \(M\) is
  \(7\cdot2^{e-2v_2(S)}-3s^2\) with \(s\) odd. It is 3 modulo
  eight when the exponent is one and 5 otherwise. Also \(3\nmid M\).
  There must be a prime \(p\nmid42\) with \(v_p(M)\) odd, since
  odd squares times powers of seven are 1 or 7 modulo eight.
  At a prime of \(L\) over \(p\) there is no ramification, by the
  three quadratic discriminants. Both \(1\pm D\) are units, as
  their product is \(4/7\). The two factors
  \(\epsilon\sqrt C+\eta DS\) for opposite choices of \(\epsilon\)
  have product \(-M/7\) and unit difference \(2\sqrt C\).
  Their valuations are zero and \(v_p(M)\). Dividing both by the
  same \(2Bc\) leaves one valuation odd. Conjugation over \(K\)
  transports this assertion to every root, allowing the prime
  above \(p\) to change.
* Suppose \(2v_2(S)>e\), including \(S=0\). At two, \(K\) splits
  because \(-7=1\bmod8\). The quadratic field \(J\) is unramified
  there, with discriminant 21 and irreducible polynomial
  \(X^2-5X+1\bmod2\). Adjoining \(\sqrt2\) is totally ramified
  of degree two by Eisenstein. Thus \(v(2)=2\), \(v(\sqrt2)=1\),
  and elements of \(K^\times\) have even valuation.
  The factors \(1\pm D\) are interchanged by unramified conjugation
  and their product is \(4/7\), giving each valuation two.
  In (2) the summands of \(\epsilon\sqrt C+\eta DS\) have
  valuations \(e\) and \(2v_2(S)>e\). This gives odd valuation
  for \(h\).

Equality of the two cases is impossible for odd \(e\).
Together with \(m\mid4n\), equation (3) now forces \(m\mid n\).

## The all-plus source

In 1,304 exported rows the first valuation argument applies. The
other source is **68,591,527** at \(e=27\), with
\((x,y,z)=(8282,1,8101)\) and \(M=2^{27}\).
This is the seed \((2,1,1)\) followed by twelve positive moves.
More generally \(d\) such moves give
\(e=2d+3,\ S=2^{d+2},\ P=\pi^e\), by the two update identities.
With \(V=\pi/\sqrt2,\ E=e+2j\) this simplifies to
\[
            \frac{7z_j}{2^{E/2}}=3\sqrt2+V^E+V^{-E}.
\]
Even using this smaller angle, each polynomial
\[
              X^{2m}+(3\sqrt2-7\epsilon)X^m+1
\]
is irreducible over \(K(\sqrt2)\). For \(m=1\) its roots
\[
 \beta=\frac{7\epsilon-3\sqrt2+\eta\sqrt{21}(\sqrt2-\epsilon)}2
\]
generate \(L\) over \(K(\sqrt2)\).
Their norm from \(R\) to \(J\) equals \(u_\eta\).
Thus the odd-part argument above holds for \(h=\beta\) as well.

Neither \(\beta\) nor \(-\beta\) is a square in \(L\).
A square root of a real element lies in \(R\) or \(\delta R\)
by conjugation. Taking norms from \(R\) to \(J\) would make
\(u_\eta\) or \(u_\eta/49\) a square, contradicting the minimum
unit calculation. If \(v_2(m)>v_2(n)\) in (3), cancel
\(2^{v_2(n)}\) from the exponents up to a root of unity of
two-power order. The only such roots in \(L\) are \(\pm1\),
since its seven quadratic subfields have square classes
\(2,21,42,-7,-14,-3,-6\), excluding \(-1\).
This would make \(\pm\beta\) a square. Hence \(m\mid n\) again.

## Exact checks and scope

The replay verifies the [CSV](<../../../../../figures/Seven-step candidates.csv>)
digest, factors three small integers per row and computes \(G^k\)
modulo each odd prime found. Each occurrence counts once per row
and column of input. None divided the corresponding \(N_k\).

| Input | Odd prime checks | Above 1,048,575 | Largest prime checked |
|---|---:|---:|---:|
| \(N_0\) | 1,305 | 1,293 | 536,836,687 |
| \(M\) | 2,874 | 290 | 212,767,349 |
| \(\lvert C-S^2\rvert\) | 2,522 | 167 | 26,726,663 |

The last check also verifies the [primitive point condition](grid_record_ternary_sharing.md).
The first gives a separate obstruction to a fixed prime divisor.
For each \(m\mid k\) the integer form in (1) after powering takes
the value \(N_0\) at \((1,0)\) and \(2^{4k}N_k\) at the integral
coefficients of \((1+\delta)^{k/m}\). These values are coprime
because \(N_0\) is an odd prime and the check excluded it.

FLINT independently factored 32 rational polynomials from (1)
at powers 1, 2, 3, 4, 5, 7, 11 and 13, including the all-plus
and zero-axis cases. Each primitive part had a single irreducible
factor of degree \(4m\). On a separate grid with \(e=17\) the
replay used every prime source at lengths 3, 5, 7, 12 and 24.
Direct iteration agreed with (1) on all 175 values. Of these, 42
were prime and 133 composite. Polynomial irreducibility leaves
the primality of individual full-size values open.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_record_ternary_quartic.py
~~~
