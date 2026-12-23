# Odd prime indices force two distinct varying characters

Use the [trace notation](prime_trace_symbols.md). For odd
integers \(d\) write
\[
 F_d=A_{(d-1)/2},\qquad G_d=B_{(d-1)/2}.
\]
Here \(F_{-d}=-F_d,\ G_{-d}=G_d\). The following argument
uses only integer congruences and quadratic reciprocity.

**Result.** For every prime \(q>3\), neither \(F_q\) nor
\(G_q\) is a square. If \(q\) is the largest prime divisor
of a positive odd \(t\), with \(q>3\), each of \(F_t,G_t\)
has a prime of odd valuation at least \(2q-1\). These two
primes are distinct. For \(q>565\) both lie beyond the
wheel through 1129, so the two Jacobi signs and their
product all have nontrivial quadratic characters on units
after removing the wheel. This gives no uniformity estimate
on a short interval of actual labels.

## Congruences for lowering the index

In \(\mathbb Z[\sqrt3]\) write
\(\alpha^i=U_i+\sqrt3 V_i\), \(\alpha=2+\sqrt3\).
For odd \(d=2j+1\),
\[
 F_d=U_j+3V_j,\quad G_d=U_j+V_j,\quad
 U_d-1=F_d^2,\quad U_d+1=3G_d^2,\quad V_d=F_dG_d .
\]
Thus \(\alpha^d\) is \(1\) modulo \(F_d\) and \(-1\)
modulo \(G_d\). For \(H=F\) or \(G\), shifting the
index of \(H\) by \(2d\) leaves its value unchanged
modulo \(F_d\) and negates it modulo \(G_d\).
Similarly \(\alpha^{2l}=-1\bmod U_l\), so a shift by
\(4l\) negates either sequence modulo \(U_l\).
All these statements follow by multiplying in the
integer ring before taking the two coefficients.

The recurrence \(x_{j+2}=4x_{j+1}-x_j\) gives

| \(d\bmod8\) | 1 | 3 | 5 | 7 |
|---|---:|---:|---:|---:|
| \(F_d\bmod8\) | 1 | 5 | 3 | 7 |
| \(G_d\bmod8\) | 1 | 3 | 3 | 1 |

Also \(F_d\equiv(-1)^j\) and
\(G_d\equiv(-1)^j d\bmod3\), by expanding
\((-1+\sqrt3)^j\) modulo 3. In particular
\[
 (3/F_d)=(2/d)
\]
for positive odd \(d\), by reciprocity and the table.
The notation \((a/b)\) means the Jacobi symbol for
positive odd \(b\), including \((a/1)=1\).

For comparison, the original unsplit identity is
\[
                 (V_m/V_n)=(m/n)
\]
for coprime positive odd \(m,n\). Indeed \(V_n\equiv
n\bmod4\) by the recurrence, and \(\alpha^{2n}\equiv
1\bmod V_n\) since \(U_n^2-3V_n^2=1\).
Reduce \(m\) modulo \(2n\) to an odd signed remainder
of absolute value at most \(n\). Reflection and
reciprocity give identical signs on the two sides.
Repeat with the smaller denominator down to 1.
This alone only shows the product \(F_qG_q\) is
nonsquare, by choosing an odd nonresidue modulo \(q\).

## Reduction to a power of three

If \(F_q\) is square then \(q\equiv1\bmod8\).
The class \(17\bmod24\) gives \(F_q\equiv F_{17}
\equiv7\bmod13\), a nonresidue, since \(U_3=26\)
and \(\alpha^{12}\equiv1\bmod13\). Thus \(n=q\)
must be \(1\bmod24\).

If \(G_q\) is square then \(q\equiv\pm1\bmod8\).
The condition modulo 3 above, with \(q>3\), forces
\(q\equiv\pm1\bmod24\). Choose \(n=q\) or \(-q\)
so \(n\equiv1\bmod24\) and \(G_n=G_q\).

In either case \(n\ne1\). Put \(r=3^{v_3(n-1)}\).
It is at least 3 and is either 1 or 3 modulo 8.
Write
\[
 n=1+2r\delta+6rL,\qquad
 \delta\in\{1,-1\},\quad L\ {\rm odd},\qquad
 b=2r+\delta,\quad a=r+2\delta .
\]
The sign \(\delta\) is determined modulo 3 by
\((n-1)/(2r)\), which is even and prime to 3.
We use \(3r=2b-a,\ b=2a-3\delta\).
Whenever needed, \(F_a,G_a\) are quadratic residues
modulo 5. Indeed \(\alpha^3\equiv1\bmod5\) since
\(F_3=5\), and \(a\equiv\pm1\bmod6\).

## Three cases by reciprocity

**1. \(r\equiv3\bmod8\), either sign for \(F\).**
Here \(F_{3r}\equiv1\bmod4\) and \(F_b\equiv3\bmod4\).
Using the two index reductions gives
\[
 \begin{aligned}
 (F_n/F_{3r})&=(F_b/F_{3r})=(F_{3r}/F_b)
       =(-F_a/F_b)\\
       &=-(-1/F_a)(F_b/F_a)
        =-(-1/F_a)(-5\delta/F_a)=-1.
 \end{aligned}
\]
For \(\delta=-1\) use \(a\equiv1\bmod8\) in the
last equality. For \(\delta=1\) the two minus
signs inside the symbols cancel.

**2. \(\delta=1\), all \(r\) for \(G\) and the remaining
\(r\equiv1\bmod8\) for \(F\).** First
\[
 (G_n/F_{3r})=(G_b/F_{3r})=(F_{3r}/G_b)
       =(F_a/G_b)=(G_b/F_a)=(3/F_a)=-1 .
\]
In the second reciprocity step either \(F_a\) or
\(G_b\) is \(1\bmod4\), and \(a\equiv3,5\bmod8\).
For \(r\equiv1\bmod8\), \(G_{3r}\equiv3\bmod4\),
\(F_b\equiv1\bmod4\), and \(L\) is odd. Thus
\[
 (F_n/G_{3r})=-(F_b/G_{3r})=-(G_{3r}/F_b)
       =-(G_a/F_b)=-(F_b/G_a)=-(5/G_a)=-1 .
\]

**3. \(\delta=-1\) for \(G\) at \(r\equiv3\bmod8\).**
Here \(G_{3r},G_a\equiv1\bmod4,\ G_b\equiv3\bmod4\).
Hence
\[
 (G_n/G_{3r})=(G_b/G_{3r})=(G_{3r}/G_b)
       =(-G_a/G_b)=-(G_b/G_a)=-(-3/G_a)=-1 ,
\]
since \(a=r-2\equiv1\bmod3\) and \(a\equiv1\bmod8\)
give \(G_a\equiv1\bmod3\).

## The remaining branch for both sequences

Suppose \(r\equiv1\bmod8,\ \delta=-1\). Now
\(n\equiv4r+1\bmod12r\). Put \(d=4r+1\),
\(M=U_{3r}/2,\ T=U_{r+1}\). The recurrence modulo
8 gives \(M\equiv1\bmod4,\ T\equiv7\bmod8\).
The sign from shifting by \(12r\) therefore costs
nothing in the symbol modulo \(M\). Both \(F_d,G_d\)
are \(3\bmod8\). Modulo \(F_d\), \(U_{3r}\equiv T\),
and modulo \(G_d\), \(U_{3r}\equiv-T\), by
\(3r=d-(r+1)\). Consequently
\[
 \begin{aligned}
 (F_n/M)&=(M/F_d)=-(T/F_d)=(F_d/T)=(5/T)=-1,\\
 (G_n/M)&=(M/G_d)=-(-T/G_d)=-(G_d/T)=-(-3/T)=-1 .
 \end{aligned}
\]
Indeed \(d=4(r+1)-3\) gives \(F_d\equiv5\) and
\(G_d\equiv-3\bmod T\). Also \(r+1\equiv4\bmod6\)
gives \(T\equiv U_4\equiv2\bmod5\), while \(T\equiv
1\bmod3\). Every branch gives a Jacobi symbol of
\(-1\), which is impossible for an integer square.

## Persistence at multiples of the largest prime

For \(q>3\) prime neither factor is divisible by 2
or 3. Choose an odd-valuation prime \(p\) in either
one. The order of \(\alpha\) modulo \(p\) divides
\(p-(3/p)\) by Frobenius. Since \(\alpha^q=\pm1\)
and \(\alpha\ne\pm1\bmod p\), that order is \(q\)
or \(2q\). Hence \(2q\mid p-(3/p)\) and \(p\ge2q-1\).

For odd \(h=2k+1\), the quotients for \(t=qh\) are
the integer sums
\[
 \frac{F_{qh}}{F_q}=\sum_{l=-k}^k\alpha^{ql},
 \qquad
 \frac{G_{qh}}{G_q}=\sum_{l=-k}^k(-1)^{k-l}\alpha^{ql}.
\]
This follows by geometric summation with
\(\lambda=\sqrt\alpha\) in the [half-index
formulas](prime_trace_pair_rules.md). Each sum is
fixed by conjugation. Modulo the chosen \(p\) the
corresponding quotient is \(h\) or \((-1)^k h\).
When \(q\) is the largest prime factor of \(t\),
\(p>q\) cannot divide \(h\). Its odd valuation
therefore persists. Finally \(F_t^2-3G_t^2=-2\)
and oddness imply \(\gcd(F_t,G_t)=1\). The two
odd-valuation primes cannot coincide.
