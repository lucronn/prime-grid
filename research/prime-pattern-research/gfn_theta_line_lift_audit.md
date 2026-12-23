# Independent audit of the two lift branches

## Protocol before checking · December 21, 2026

Audit the [linear lift proposal](gfn_theta_line_lift.md).
For \(C\mid J,T,\ H=JT,\ T\le J\) let D be a positive
unit below J, E its least inverse modulo J and
\(c=(DE-1)/J\). Check the assertion that each D gives
at most one short pair of nonnegative digits through K
solving \(c+Ex+Dy=0\bmod C\), and at most one additional
actual oriented pair with x zero. Require the proof at
equal digits, even differences and either zero endpoint.
Check the corrected bit loss in taking a square root
modulo a power of two. Compare the exact short-lift
condition with a direct modular product independently of
the main checker on modest boards, including one holding
the required odd primes. Include the reported counterexample
at \(C=J=1024,\ K=12,\ D=129\) to the earlier weaker
precision and seek a counterexample to dropping the
odd powers under the corrected precision. Accept only
if every stated bound and oriented count agrees.

For a separate challenge, test the derived family
\(D=4\cdot2^n-1,\ C=2^{2n},\ J=C(68D-8),\
T=C(17D+32)\) at odd n = 19, 21 and 23. Predict two
**actual pairs** at K = 4 at the same D under the
arithmetic precision assumptions, and check both gcds.
The family deliberately fails the full \(H=1\bmod3\)
construction condition. It tests which hypotheses are
needed for any stronger claim. Do not infer collisions
on the physical board. Keep below one M4 CPU second
with no cloud, GPU or physical primality tests.

## Short digits are unique

Use \(s=\nu_2(C)\), \(\ell=\lfloor\log_2 K\rfloor\).
Assume \(2^s>8K\), that C contains the part coprime
to three of every positive integer through K, and
\[
              2^{2s-2-\ell}>2JK(K+1)+2K.                   \tag{1}
\]
These conditions hold with the physical parameters
\(s=85000000,\ K=16259998,\ J<2^{166096405}\).
The left side has exponent 169,999,975 and the
right side is below \(2^{166096455}\). The argument
uses no assignment or randomization of T.

Let \((x,y)\) and \((x+u,y+v)\) both solve
\(c+Ex+Dy=0\bmod C\) in \([0,K]^2\). With
\(A=D+Jx,\ B=E+Jy\), one has
\[
 AB=1\bmod JC,\qquad uB+vA=0\bmod C.
\]
In fact \(C^2\mid JC\). As A and B are units at C,
a zero difference in one coordinate forces equality
in the other, and otherwise
\(\gcd(|u|,C)=\gcd(|v|,C)\).
By the assumed prime powers,
\(|u|=g3^a,\ |v|=g3^b\) with \(3\nmid g\).
In particular \(m=\nu_2(g)\le\ell\).

Write \(Z=uB-vA\). Subtracting \(4uvAB\) from
\((uB+vA)^2\) gives
\[
                 Z^2=-4uv\bmod C^2.                        \tag{2}
\]
The two summands defining Z have valuation m, so
\(2^{m+1}\mid Z\). After dividing (2) by \(2^{2m+2}\)
at the binary modulus, the remaining precision is
\(2s-2m-2\ge3\). The right side is odd. Its residue
modulo eight must be one. Among the possibilities
\(\pm1,\pm3\), this forces opposite signs of u and
v and even \(a+b\). Therefore \(-uv=R^2\) over the
ordinary integers, with \(\nu_2(R)=m\).

Now \((Z-2R)(Z+2R)=0\bmod2^{2s}\). The smaller
of the two valuations is at most \(m+2\), by the
difference \(4R\). Hence one factor vanishes modulo
\(2^{2s-m-2}\). Each factor has absolute value
at most \(2JK(K+1)+2K\), so by (1) one vanishes
as an integer. But
\[
         |Z|=|u|B+|v|A\ \ge\ 2R\sqrt{AB}.
\]
Equality \(|Z|=2R\) would require \(A=B=1\).
That forces \(x=y=0\), which leaves no second
nonnegative pair with opposite digit changes.
This proves uniqueness including both zero edges.

### Why the binary loss matters

At \(C=J=1024,\ D=129,\ E=897,\ K=12\), the
[direct inverse check](gfn_theta_line_lift_audit.py)
finds **three** pairs \((4,11),(8,7),(12,3)\).
With the first two, \(Z=65544,\ R=4\).
The valuations of \(Z-2R,Z+2R\) are 16 and four,
so the exponent \(2s-m-2=16\) is attained exactly.
An earlier test using \(2^{2s-1}\) would pass its
size inequality incorrectly. C in this example
also lacks odd prime powers, but the differences
already have equal absolute values. Thus the binary
root extraction itself could not be sharpened in
that way. A separate search at \(C=J=2^s\) for
\(14\le s\le18,\ K=12,\ D\le6000\) with the correct
binary precision found no violation from missing
odd powers alone. Their necessity is open in that
bounded search.

## Actual pairs at one residue

For the [proper oriented pairs](gfn_theta_line_linear.md#exact-answer-from-one-low-threshold)
let \(A<B,\ AB=1+JTk,\ T\le J,\ 1\le k\le K\).
All factors of the target exceed K, and A and B
are units modulo H. A residue D determines E.
If \(x\ge1\) then \(y\ge x\) and
\(J^2xy<AB-1=JTk\), so \(xy<k\).
This branch contributes at most one by the short
theorem. If \(x=0\) then \(A=D>K\) for a proper
pair. Consequently \(B<H\) and \(B=D^{-1}\bmod H\)
is exact. Equivalently the coefficient
\(k=-H^{-1}\bmod D\) in the prescribed range is
unique. If both branches contribute, the zero
branch must have \(y>K\) by the short theorem.
There are thus at most two actual proper pairs per
residue even before a coprimality or endpoint filter.
The trivial pair with A equal to one needs its own
term for every allowed k.

### A simultaneous example with relaxed residue at three

For odd \(n\ge19\), put
\[
 D=4\cdot2^n-1,\quad C=2^{2n},\quad
 J=C(68D-8),\quad T=C(17D+32),\quad H=JT.
\]
Here \(K=4\). The required parts through K are
1, 2 and 4, all dividing C. Condition (1) follows
from \(C>640(68D-8)+128/C\) already at n equal
to 19, with the left side growing faster. There
is a proper unbalanced pair \((D,(H+1)/D)\)
since \(16C=(D+1)^2\), giving
\(H=-1\bmod D\). The larger member exceeds \(5J\)
by \(T>5D\). Simultaneously,
\[
        (J+D)(4T-D-2)=1+4H .
\]
For example, expanding this product uses
\(4DT-(D+2)J=16C=(D+1)^2\).
The second member exceeds the first by
\(136C-2D-2>0\) and is below \(2J\), giving short
digits \((1,1)\). At n = 21, 23 the two pairs
are each coprime. At n = 19 the unbalanced pair
has gcd 127 and the short pair is coprime.

Since \(D=1\bmod3\), H is divisible by three, so
both targets are one modulo three. Both still have
all prime factors greater than four. The construction
also has unequal dyadic valuations of J and T and a
different ratio from the physical choice. It shows
that the short theorem and its arithmetic bounds
alone permit simultaneous actual contributions.
It does not exhibit overlap with the full physical
start restrictions.

## Independent checks and cost

The checker directly inverted \(D+Jx\) modulo JC
for each x through K and tested the implied upper
digit. It independently grouped all actual divisor
pairs by D from trial division. At \(C=J=T=1024\),
2,048 and 4,096 with K = 4 all 3,584 unit residues
gave 35 short hits and 20 actual proper pairs in
total. At \(C=J=T=35\cdot2^{17}, K=7\), a transfer
board with both required odd primes, 2,003 unit
residues inclusive of all actual factors gave two
short hits and two actual proper pairs. Every tested
short bound held.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_theta_line_lift_audit.py
~~~

The local M4 replay used 1.31 CPU / 1.35 elapsed
seconds, peak RSS 17,612,800 bytes. This exceeded
the one-second plan by .31 CPU seconds. No GPU,
cloud or target primality calculation. There is
no time credit from a short lift without a way
to evaluate the full residue sum. The remaining
cost includes setup, all interval calls, primality
proof, retries and independent replay as in the
[main analysis](gfn_theta_line_lift.md).
