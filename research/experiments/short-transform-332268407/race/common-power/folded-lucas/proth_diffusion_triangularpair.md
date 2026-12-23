# Reflection in the \(8T\) triangle for \(P\mid y^2\)

Set \(P=256T=2^{83048202}\) in the
[remaining triangle](proth_diffusion_borrowtheta.md).
The representations with \(2^{41524101}\mid y\) contribute
**one**, with individual parities \(1,0,0,0\) at \(c=1,3,5,7\).
Thus the bit \(1+\mathcal T(8T)\) for the unshifted state below
\(28N\) equals precisely the XOR over
\(2\le\nu_2(y)<41524101\). That complementary sum remains open.
[Replay](proth_diffusion_triangularpair.py)

## Two reflections

Take \(P=2^p\), \(p\ge8\). The triangle counts
\[
 x^2+y^2+(Pb)^2-z^2=4P^2c,\qquad |z|<Pb,\qquad
 x\equiv1\bmod8,\quad z\equiv-1\bmod32,\quad y>0,\quad4\mid y .
\]
Here \(n=8Tb,\ z=32j-1,\ x=8\ell+1,\ y=4i\). The signed \(x\)
chooses exactly one of the two signs of the odd square root.
Fix \(Q=2^s,\ 0\le 2s\le p\), and restrict to \(y=Pd/Q\) with
\(d>0\). Write \(D=P/Q^2\). The equation implies
\(PD\mid z^2-x^2\). Since \(\nu_2(z-x)=1\), we have
\(PD/2\mid z+x\). For \(z+x=0\), each permitted \(b,d\)
gives \(Pb/16\) values of \(z\), an even count.

Otherwise set \(z+x=\epsilon PDt/2\) with \(t>0\) and
\(\epsilon=\pm1\). Define
\[
 K=Pb-\epsilon z,\qquad h=\epsilon(Dt/2-b).
\]
Then \(x=Ph+\epsilon K,\ z=\epsilon(Pb-K)\). The conditions become
\[
 h\in\mathbb Z+Dt/2,\quad b=Dt/2-\epsilon h,\quad
 Kt=(4c-h^2)Q^2-d^2,\quad K\equiv\epsilon\bmod32,\quad 0<K<2Pb .
\]
These formulas are reversible. In particular \(Ph\) is divisible by 8,
and \(0<K<2Pb\) enforces \(b>0\).

Drop the upper bound on \(K\), allowing every integer \(b\).
The enlarged set stays finite as \(|h|<2\sqrt c,\ d<2Q\sqrt c\)
and \(0<t<4cQ^2\). The map \(h\mapsto-h\) preserves all its
conditions, pairing everything except \(h=0\).
For the extra terms with \(K\ge2Pb\), the inequality is strict by
oddness of \(K\). The second reflection
\[
  (h,b,K)\longmapsto (\epsilon Dt-h,-b,K-2Pb)
\]
preserves the defining equation and the residue of \(K\), and maps
these extra terms onto themselves. Its only fixed points have \(b=0\).
The desired parity is the XOR of the two fixed-point counts.

## The \(h=0\) part

Write
\[
 C_c(Q)=\sum_{0<d<2Q\sqrt c}
   \#\{K>0:K\mid4cQ^2-d^2,\ K\equiv\pm1\bmod32\}\pmod2 .
\]
For \(D\ge2\) this gives the \(h=0\) count since the residue of \(K\)
determines \(\epsilon\). For \(D=1\) one needs \(2\mid t\).
As \(K\) is odd this forces \(2\mid d\) and \(4\mid t\). Dividing
\(d\) by two and \(t\) by four gives \(C_c(Q/2)\).

Use the [even-section recursion](proth_diffusion_trunc.md) at
offset one. In characteristic two let \(u=\Delta(q)\),
\(S=\sum_{d>0}q^{d^2}\), and
\(H=\sum_{K>0,\ K\equiv\pm1\bmod32}q^K/(1+q^K)\).
Then \(C_c(Q)=[q^{4^{s+1}c}]SH\).
The relations \(S=S^4+u,\ H=H^2+uA_5^2\) and
\(A_i^2+A_{i-1}A_i=u^{2^{i-2}-1}\) permit repeated even sections.
These commute with substituting \(u=\Delta(q)\), since every
exponent in the odd-square sum is odd. Also \(u=q\bmod q^8\)
and all three roots at offset one are units.

Starting from \(SH\), the literal monomial sets at steps seven and
nine agree. The masks at steps zero through eight, with bit \(c\)
holding the coefficient at \(q^c\), are

~~~text
08 a2 8a 20 22 00 a0 2a a2
~~~

Taking step \(2s+2\) gives masks 8a, 22, a0, a2 for
\(s=0,1,2,\ge3\), respectively. The target uses a2.

## The \(b=0\) correction

Put \(A=16c-D^2t^2\) and \(B=AQ^2/4\).
For \(b=0\), \(h=\epsilon Dt/2\), so \(A>0\) and
\[
 1\le d\le\lfloor\sqrt B\rfloor,\qquad
            B-d^2\equiv\pm t\bmod32t .
\]
Equality \(d^2=B\) fails the congruence. There are at most ten possible
\(t\), and none for \(D\ge16\). Two complete residue periods contribute
even parity. At \(D=1,\ s=41524101\), the replay enumerates all
residues modulo \(32t\) and computes the following nonempty cases.
It checks the square root \(r\) by \(0\le B-r^2\le2r\).

| \(c\) | \(t\) | \(A\) | \(r\bmod64t\) | parity |
|---:|---:|---:|---:|---:|
| 1 | 1 | 15 | 15 | 0 |
| 3 | 1 | 47 | 51 | 1 |
| 3 | 4 | 32 | 217 | 1 |
| 5 | 1 | 79 | 50 | 1 |
| 5 | 4 | 64 | 0 | 0 |
| 7 | 1 | 111 | 36 | 1 |
| 7 | 4 | 96 | 121 | 1 |
| 7 | 7 | 63 | 113 | 0 |
| 7 | 9 | 31 | 409 | 1 |

The correction mask a0 XOR a2 gives 02.

## Controls

Direct divisor enumeration agrees at all four offsets for \(0\le s\le7\).
A separate calculation steps inward from both ends of \(|z|<Pb\),
testing the remaining square for each admissible \(y\).
It uses \(b\le2Pc\) since \((Pb)^2-z^2\ge2Pb-1\).
All 16 masks agree with the two reflections.

| \(p\) | Direct masks in order \(s=0,\ldots,\lfloor p/2\rfloor\) |
|---:|---|
| 8 | 8a 22 a0 2a 80 |
| 9 | 8a 22 a0 22 88 |
| 10 | 8a 22 a0 a2 2a 00 |

The low-priority replay used 3.5131 internal CPU seconds, 3.76 elapsed
seconds and 162,889,728 bytes peak resident memory. Exploratory trials
were additional. GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_triangularpair.py
~~~
