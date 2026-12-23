# A fourth-root certificate using only squarings and two comparisons

Take the [known Mersenne prime](https://www.mersenne.org/primes/?press=M82589933)
\(P=2^s-1,\ s=82589933\). Set \(F=2^h P,\ n=1+F^4\). At
\(h=458270\), n has **100,000,001 digits**. A single supplied residue
z certifies this candidate if a chain of **83,048,202 modular squarings**
passes two comparisons. The verifier uses no gcd, inverse or extra
multiplication. The primality of this candidate remains open.

A shared sequence from a seed computes the Euler screen and the
additional order check in **332,192,811 squarings and eight products**.
Producing a witness still costs about three quarters of the total
arithmetic. Reusing P gives a short check of an existing witness
but leaves a full-length search. [Replay](grid_heritage_chain.py)

The [variable multiplier proof](grid_heritage_supply.md) extends this
family to 44,739,243 candidates at the same shift. One stream also
gives a second proof when the multiplier causes an order check to miss.

## Exact certificate

Assume \(s\ge3\), \(P=2^s-1\) prime and \(1\le h<s\).
Exclude the single case \(s=4f-1,\ h=3f+1\) for integral f.
For any supplied z take
\[
 y=z^{2^{h-1}}\bmod n,\qquad D=2^s .
\]
Accept precisely when
\[
                 y^D=-y\bmod n,\qquad y^2\ne-y\bmod n.
\]
The second residue is already present one square after y.

Choose a prime power \(r^a\parallel n\) where the inequality holds.
The equation \(y(y^P+1)=0\) forces y to be a unit there. Otherwise
the second factor is a unit and y vanishes, contradicting the
inequality. Hence \(y^P=-1\) and \(y\ne-1\) there, giving order
\(2P\). It follows that the order of z is \(2^hP=F\). As r divides
neither 2 nor P, this implies \(F\mid r-1\). The exclusion below
forces \(r=n\). This proof permits arbitrary supplied residues,
including ones that vanish in some components.

At a prime n, take a uniform quadratic nonresidue g and use
\(z=g^{F^3}\bmod n\). In a cyclic group of order \(F^4\) this z
has order F unless the odd exponent of g relative to a generator is
divisible by P, an event of probability \(1/P\). Three is a deterministic
nonresidue at every prime in the family since \(n=5\bmod12\). The
inequality can still fail for a fixed base. A new base can be tried
when the Euler comparison passes and the extra order check fails.

## Why the exact fourth root works

The [previous descent](grid_reuse_proven.md) uses \(n=1+kF^3\)
with \(F/k\ge8\) and an additional odd multiplier. Here \(k=F\).
Suppose a proper divisor greater than one is 1 modulo F. The complement
is too. Write \(n=(aF+1)(bF+1),\ 1\le a\le b\). Then for a positive
integer m
\[
             a+b=mF,\qquad ab+m=F^2 .
\]
In particular \(a<F\). Since \(m=(F^2+a^2)/(aF+1)\), we have
\(m<F\) by \(a^2<aF\le(a-1)F^2+F\).
The discriminant \(F^2(m^2-4)+4m\) is negative at one and eight
at two, so \(m\ge3\).

Set \(r=am-F=(a^2-m)/F\). It is a nonnegative integer since
\(m<F\), and \(r<F\) since \(a<F\). With \(L=m^2-2\) we obtain
\[
                    F^2+r^2-LFr=m^3 .
\]
For any positive solution \(w>v>0\), dividing by wv gives
\(w/v+v/w>L\). Thus \(Lv-w<v\). Replacing \((w,v)\) by
\((v,Lv-w)\) preserves the equation and terminates at
\((x,-y)\) with \(x>0,y\ge0\). This y is a descent variable.
Writing \(U_0=0,\ U_1=1,\ U_{j+1}=LU_j-U_{j-1}\), reversal gives
\[
 (x-y)^2+m^2xy=m^3,\qquad F=xU_j+yU_{j-1},\quad j\ge1.
\]

**Positive y.** Then \(m\mid x-y\), and \(x,y\le xy\le m\), so
\(x=y\) and \(m=x^2\). Hence \(x\mid F\). An odd x is 1 or P,
excluded by \(3\le m<F<P^2\). For even x, \(L=2\bmod4\) and
\(U_j=j\bmod4\). Thus \(W_j=U_j+U_{j-1}\) is odd and divides F,
so it is 1 or P. The first gives \(x=F\), impossible. The second
forces even \(j=2u\) since \(P=3\bmod4\). The recurrence gives
\[
             2^s=W_{2u}+1=m^2U_u(U_u-U_{u-1}).
\]
For \(u\ge2\) the difference is odd and exceeds one. For \(u=1\)
this makes \(2^s\) a square, impossible since s is odd.

**Zero y.** Now \(x=d^3,\ m=d^2\), and \(d^3\mid F\) gives
\(d=2^f,\ f\ge1\). We have \(U_j=2^{h-3f}P\) and
\(L=d^4-2=2\bmod4\). Define \(V_0=2,V_1=L\) with the same recurrence,
so \(V_u=2\bmod4\) and \(V_u>2\) for \(u\ge1\). For odd \(j=2u+1\)
we need \(U_j=P\), which excludes \(u=0\). Then
\(2^s=U_{2u+1}+1=U_{u+1}V_u\), impossible by the odd part of \(V_u\).
For \(j=2u\), \(U_j=U_u V_u\). If \(u>1\), \(U_u\) also has
nontrivial odd part. This follows by oddness when u is odd, and by
\(L\mid U_u\) when u is even. Thus \(u=1\), yielding
\(2P=L=d^4-2\) and \(h=3f+1,\ s=4f-1\), exactly the excluded case.
The recurrence identities follow by substitution of
\(U_i=(\alpha^i-\alpha^{-i})/(\alpha-\alpha^{-1})\) and
\(V_i=\alpha^i+\alpha^{-i}\) for \(\alpha+\alpha^{-1}=L\).

The exception is real. With \(d=2^f,\ F=d^3(d^4-2)\), take
\(a=d(d^4-1), b=d^2F-a\). Direct expansion gives
\(1+F^4=(1+aF)(1+bF)\). For \(s=19,h=16\) the Mersenne input
is prime and the two size conditions hold.

## Using a single chain twice

A standalone producer saves \(B_i=g^{2^{3h+is}}\) for
\(0\le i\le3\) and also \(B_1^2,B_2^2\). Expansion of \(P^3\) gives
\[
               z=\frac{B_3 B_1 B_1^2}{B_0 B_2 B_2^2}\pmod n .
\]
For a unit base this costs \(3(h+s)\) squares, five multiplications
and one inverse. The verifier starts from z. At the displayed h this
uses 249,144,609 squares before the separate 83,048,202-square check.

For direct recognition continue one stream without division. Save
\(A_i=g^{2^{4h-1+is}}\) for \(0\le i\le4\) together with the squares
and fourth powers required below. First check
\[
           A_4 A_0 A_2^2 A_2^4 = -A_3^4 A_1^4 \pmod n .
\]
The exponent difference is \(2^{4h-1}(D-1)^4=(n-1)/2\), so this
is the Euler screen for a unit base. It costs four products beyond
the squares. Only after a pass check
\[
              A_3 A_1 A_1^2\ne-A_0 A_2 A_2^2\pmod n .
\]
This costs another four products. The ratio is exactly y and the
first comparison gives \(y^P=-1\), so the inequality enforces the
second certificate condition. For base three, being a unit is automatic.
The fused path proves the decision directly. Emitting a standalone z
instead uses the producer above. With the optimistic
[reference timing](../../broad-screen/cuda/summary.json) of 6.689922 ms
per product, verification alone projects to 6.43 days and the fused
test to 25.72 days. The measurement used a different modulus.

## Checks

The replay verified six small Mersenne inputs by Lucas–Lehmer. On
132 labels it compared the producer, supplied witness test, fused
test and ordinary powers for 396 seeds. Six primes passed at base
three. FLINT agreed, and ordinary Pocklington using \(P^4>\sqrt n\)
independently certified all six. Over a 96-label panel the fused
base-three check took 25.0 ms versus 22.6 ms for direct Euler powers
in median single-thread CPU time. The two procedures have different
outputs since the fused positive cases include the order proof.

At \(s=82589933,\ h=458270\), the bounds
\(2^{4(h+s)-1}<n<2^{4(h+s)}\) follow from \((1-2^{-s})^4>1/2\)
and integrality. The replay checks the decimal thresholds by interval
arithmetic. Across the first 256 shifts beginning there, 111 survived
trial screening through 65,536, including that first label. Each
possible odd prime divisor is 1 modulo eight by the order of F.
Two evaluations agreed, one using successive doublings and the other
expanding the five terms of the fourth power. The full modular
powering was only performed on the reduced inputs.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_heritage_chain.py
~~~
