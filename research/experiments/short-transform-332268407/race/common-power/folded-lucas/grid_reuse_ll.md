# A signed Lucas–Lehmer prediction for all 16 archived cofactors

The missing sign relative to the base-three checkpoint can be computed
from the exponent and known divisor alone. Eight of the 16 archive cases
require a plus sign and eight a minus sign if the cofactor is prime.
A single predicted lift reproduced **83 of 83** entire Lucas–Lehmer
residues on small prime cofactors, including examples of all six
class and sign combinations. [Replay](grid_reuse_ll.py)

A numerical prediction still needs a modular square root or the
corresponding full checkpoint. The archive has only the low 64 bits of
the Lucas–Lehmer endpoint for these cases. All 16 remain unresolved.
The previous [two-sign readout](../../cofactor/reuse/refresh-20261217/cm_radical.md)
already shared the expensive multiplication between signs. The result
here determines which comparison to make.

## Computing the sign

Write \(M=2^p-1=fC\) for odd \(p\ge5\), with the known odd divisor \(f\).
Use \(t=\sqrt2\) in \(K=\mathbf Q(t)\), reduced to
\(2^{(p+1)/2}\) modulo each divisor of \(M\). Find a totally positive
generator \(a+bt\) of the ideal \((f,t-2^{(p+1)/2})\).
Norm-Euclidean division in \(\mathbf Z[t]\) uses nearest integers
in the two coefficients. The absolute norm of the rounding error is
at most \(1/2\). Adjust the generator by \(1+t\) if its norm is
negative, then by a sign to make \(a>0\). The replay checks
\(a^2-2b^2=f\) and \(a+b2^{(p+1)/2}=0\bmod f\).

In \(\mathbf F_9=\mathbf F_3[t]\), let \(\ell\) be the index from
0 to 7 with \(a+bt=(1+t)^\ell\). Compute
\[
 e_C=[p-ba^{-1}+\ell]_4,\qquad
 \delta=(-1)^{\lfloor e_C/2\rfloor},
\]
where the brackets take the least nonnegative residue. All arithmetic
for this sign uses the small divisor, which ranges from 78 to 159 bits
on these records.

Suppose \(C\) is prime. Let \(n=\lfloor f/4\rfloor\),
\(U_{j+2}=4U_{j+1}-U_j\) and
\(L=V_{2^{p-2}}\), with \(V_0=2,V_1=4,V_{j+2}=4V_{j+1}-V_j\).
Then \(L=\delta T R\bmod C\) using the following values.

| \(C\bmod24\) | \(U_0,U_1\) | \(T\) | \(R\) | \(R^2\) |
|---:|---:|---:|---:|---:|
| 7 | 0, 1 | \(2U_n\) | \(3^{(C+1)/4}\) | −3 |
| 17 | 1, 5 | \(tU_n\) | \(-3^{(C-1)/4}\) | −1 |
| 23 | 1, 3 | \(tU_n\) | \(3^{(C+1)/4}\) | 3 |

Equivalently \(R=3^{2^{p-2}}/3^{\lfloor(f+1)/4\rfloor}\bmod C\)
by Euler's criterion. The [existing calculation](../../cofactor/ll_radicals.py)
gives the unsigned identity. The sign follows from the next two steps.

## A four-element Galois group

Let \(u^2=3,\ \theta^2=3+u\). Over \(K\) the field \(E=K(u,\theta)\)
is cyclic quartic, with generator
\[
 \rho(u)=-u,\qquad \rho(\theta)=tu/\theta.
\]
Indeed \(3\) is nonsquare in \(K\), the norm of \(3+u\) to \(K\)
is 6, also nonsquare, and \(\rho^2(\theta)=-\theta\).
The two quadratic steps show that only primes above 2 and 3 can
ramify at finite places.

Write \(e(I)\) for the arithmetic Artin exponent of an ideal prime
to 6 in this extension, with \(\rho\) assigned exponent 1. For any
totally positive generator \(a+bt\),
\[
 e((a+bt))=b/a-\ell\pmod4. \tag{1}
\]
This uses the [local reciprocity argument](../../cofactor/reuse/transfer/characters.md)
on generators with matching residues modulo 48. Their ratio is
positive at infinity and is a local fourth power at the ramified
finite places. Above 3 this follows from Hensel's lemma on a unit
congruent to 1 modulo 3. Above 2 the ratio is in \(1+16\mathcal O\).
Its logarithm divided by four has valuation at least two with
\(v(2)=1\), inside the exponential's domain. Local reciprocity
therefore kills the ratio at these places. Outside them the extension
is unramified. Global reciprocity yields equal Artin exponents.

The proposed right side of (1) is additive under multiplication.
The ratios \(r=b/a\) and \(s=d/c\) combine to
\((r+s)/(1+2rs)=r+s\bmod4\) because \(rs(r+s)\) is even.
The index term is additive since \(1+t\) has order eight modulo 3.
The following four totally positive elements generate all 1,024
units modulo 48. There are \(8\cdot16\) units modulo 16 and eight
modulo 3. The replay enumerates each subgroup and checks every entry.

| Generator | Norm \(q\) | Frobenius exponent | Cumulative subgroup size |
|---|---:|---:|---:|
| \(3+t\) | 7 | 1 | 16 |
| \(5+t\) | 23 | 2 | 128 |
| \(5+2t\) | 17 | 1 | 256 |
| \(7+t\) | 47 | 2 | 1024 |

For each row reduce \(t=-a/b\bmod q\) and compute \(\theta^{q+1}\)
in the ring defined by \(\theta^4-6\theta^2+6=0\). The values for
exponents \(0,1,2,3\) are respectively
\(\theta^2,tu,-\theta^2,-tu\) with \(u=\theta^2-3\).
They agree with (1), proving the formula.

For \(h=(p-1)/2\), a totally positive generator of the whole
Mersenne ideal is
\[
 (t^p-1)(1+t)=(2^{h+1}-1)+(2^h-1)t.
\]
Its ratio is 1 modulo 4. Modulo 3 this element is 1 for even
\(h\) and \(t=(1+t)^6\) for odd \(h\). Hence its Artin exponent
is \(p\bmod4\). Its reduction sends \(t\) to \(2^{(p+1)/2}\)
because \(t^p=1\). Removing the known ideal by multiplicativity
proves the formula for \(e_C\).

## Why the high bit gives the sign

Let \(s=(3/C)\), \(\beta=(1+u)/t\), \(\alpha=\beta^2=2+u\)
and \(\tau=\beta^{(C-s)/2}\). Then
\(\beta^C=s\beta^s,\ \tau^2=s\). Since
\(\alpha^{2^{p-2}}=\tau^f\beta^{(fs+1)/2}\), adding its inverse
gives \(L/T=-u\tau,\tau,u\tau\) in classes \(7,17,23\)
respectively. These three identities follow by checking \(n=0,1\)
and the recurrence for \(U_n\). Vanishing would force \(\alpha\)
to have order \(2^p>C-s\) for \(f>1\), whereas its order divides
\(C-s\). The factor \(t\) is a square,
since 2 has odd order modulo \(C\).

In class 23 choose \(u=R\), a square since \((C+1)/4\) is even.
Frobenius fixes \(u\), so
\(\delta=\theta^{C-1}=(tu\beta)^{(C-1)/2}=\tau\).
In both other classes Frobenius sends \(u\) to \(-u\), whence
\[
 \delta=\theta^{C+1}/(tu)=(tu)^{(C-1)/2}\tau .
\]
In class 17 this equals \(3^{(C-1)/4}\tau=\tau/R\).
In class 7 it equals \(3^{(C-3)/4}u\tau=-u\tau/R\), since
\(3^{(C-1)/2}=-1\). This establishes every signed identity.

Given an arbitrary root \(r\) instead of the checkpoint, in classes
7 and 23 use \(R=(r/C)r\). In class 17 take \(C=A^2+B^2\) with
\(A\) odd and \(A+Br=0\bmod C\). Then \(R\) equals \(r\) or
\(-r\) according as \(AB=1\) or \(-1\bmod3\).
To verify this, adjust the common sign so \(\pi=A+Bi\) is primary.
Quartic reciprocity gives
\((3/\pi)_4=(-3/\pi)_4=(\pi/-3)_4=\pi^2\bmod3\)
since \(C=1\bmod8\). Both coefficients are nonzero modulo 3
because \(C=2\bmod3\), so the last value is \(-ABi\).
Reducing \(i\) to \(r\) and negating gives \(R\) as claimed.
The replay checks both orientations on each small example.

## Archive and controls

| \(p\) | \(C\bmod24\) | \(e_C\) | Sign |
|---:|---:|---:|---:|
| 332196427 | 23 | 0 | + |
| 332221009 | 17 | 3 | − |
| 332247361 | 7 | 1 | + |
| 332250749 | 17 | 1 | + |
| 332268133 | 17 | 3 | − |
| 332305537 | 7 | 3 | − |
| 332313089 | 17 | 3 | − |
| 332333819 | 17 | 1 | + |
| 332379847 | 23 | 2 | − |
| 332401787 | 23 | 0 | + |
| 332501137 | 7 | 1 | + |
| 333009373 | 17 | 3 | − |
| 333068807 | 17 | 3 | − |
| 333260407 | 7 | 1 | + |
| 336168817 | 23 | 2 | − |
| 337641659 | 17 | 1 | + |

For each archive input, direct fourth-degree polynomial arithmetic
at the **known** primes dividing \(f\) agreed with (1) on the whole
ideal of norm \(f\). For the 83 small cases in the earlier controls,
the replay also checks the Frobenius directly at \(C\), both
orientations of the radical and the full CRT reconstruction against
ordinary Lucas–Lehmer iteration. Prediction used \(p,f\) alone.
On a single low-priority thread the replay took 0.269 CPU seconds.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_reuse_ll.py
~~~
