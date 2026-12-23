# Cancelling three strict counts on more than a tenth of the slopes

In the [strict divisor problem](proth_diffusion_unfold.md), let \(h=83,048,201\)
and \(P=2^{h+1}\). Assign every positive solution
\[
 i^2+mv=p4^h,\qquad v>4m,\qquad v-4m\equiv\pm1\bmod32
\]
to the unique \(0\le a\le P/2\) with \(2i/v\equiv\pm a\bmod P\).
All slopes are even. Write \(F_p(a)\) for the parity at this slope.

* At the target the combined \(F_3+F_5+F_7\) has total parity
  **zero** on a specified set of more than 10% of all \(P/4+1\)
  slope classes. The pairing below cancels entire strict counts.
* Across **all four** \(p\)'s and all \(a=2^j,\ 1\le j\le h\),
  exactly **69** slopes have odd parity, so this sum is **one**.
  Four small factorizations suffice for its long middle range.

The first result concerns slope classes, whose sizes can differ.
It gives no estimate of prime enrichment or total testing time.
The two sets overlap. The full coordinate and screening bit are
open. [Replay](proth_diffusion_fareyshort.py)

## One more step in the orientation calculation

Use the [orientation proof](proth_diffusion_fareydual.md), now
at \(k=0,\ \ell=h+1\). Write \(G=M^\mathsf T M\) and assume
\(G\equiv\operatorname{diag}(D,0)\bmod32\), \(D\) odd.
Record a negative odd trace \(\rho\) by the bit corresponding
to the absolute odd residue of \(\rho/D\bmod32\), with bits
zero through seven for residues 1 through 15 in steps of two.

Let \(\Phi_p(b,2c)\) be the XOR difference between the masks at
the two sign orientations \((1,0)\) and \((b,2c)\), where \(b\)
is odd and the column primitive. The endpoint of the next step
is \((d,2f)\) with \(bf-cd=\pm1,\ d\) odd. Equation (4) of the
orientation proof gives the edge value
\[
 R(2c,f-c)+R(2f,f-c)+R(2c,f+c)+R(2f,f+c) .                    \tag{1}
\]
Here \(R\) is equation (3) there with \(Ab+s^2=p\) in its
summation. It uses only \(c,f\bmod16\). The replay checks the
following table by testing the XOR of endpoint values against
(1) on all \(b,d,c\bmod16\) with \(b,d\) odd and
\(f=(cd\pm1)/b\bmod16\). The origin value is zero.

| Condition on the endpoint \((b,e)\) | \(p=3\) | \(p=5\) | \(p=7\) |
|---|---:|---:|---:|
| \(e=4\bmod8\) | db | bd | a5 |
| \(e=\pm6\bmod16\), or \(8\mid e,\ b=\pm3\bmod8\) | 66 | 66 | ff |
| Otherwise | 00 | 00 | 00 |

These are hexadecimal masks. The connectivity argument in the
orientation proof gives the table globally. At \(p=1\) the
values at \((5,32),(5,64)\) are 3c and c3, so the same
modulo-16 description fails.

### Computing the square case by Euclid

For \(p=1\) the replay evaluates (1) on the Farey path to \(c/b\).
Start with columns \((1,0),(0,1)\) in the coordinates *before*
doubling the second entry. Keep masks only at columns with odd
first coordinate. A Euclidean quotient advances one column by
a multiple of the other.

When the fixed column has odd first entry, any odd result is
adjacent to that fixed column and (1) suffices. When the fixed
one has even first entry, the successive sums have odd first
entry and are adjacent to their predecessors. Their costs repeat
every 16 steps, so pairs of periods cancel and at most 31 steps
are needed. This computes each quotient from residues and the
two endpoint masks. The shear \(c\mapsto c+8b\) preserves all
edges since it shifts \(c,f\) by eight modulo 16, and the path
from \((1,0)\) to \((1,8)\) has XOR zero. Both identities are
checked directly. Thus \(\Phi_p(b,e)\) needs only \(e\bmod16b\)
for \(b>0\). In particular \(\Phi_p(1,16m)=0\).

## Direct formula when the lattice has a short primitive vector

Choose coprime positive integers \(u,r\), with \(u\) odd,
\(r=2^j w\) even and \(w\) odd. Require
\[
          D=u^2+r^2<P/\sqrt7,\qquad a\equiv\pm r/u\bmod P .
\]
These choices give distinct nonexceptional slope classes.
If two slopes coincide then a determinant \(ur'\pm u'r\)
is divisible by \(P\) and has absolute value below \(P\) by
Cauchy–Schwarz. The positive vectors must coincide by primitivity.
Neither exceptional slope is possible since \(0<r<P/2\).

Take integers \(c,d\) with \(ud-rc=1\) and put
\[
  M=\begin{pmatrix}u&Pc\\r&Pd\end{pmatrix},\qquad
  Y=uc+rd,\qquad
  G=\begin{pmatrix}D&PY\\PY&P^2(c^2+d^2)\end{pmatrix}.
\]
The columns generate exactly the lattice of slope \(r/u\bmod P\)
by the determinant. The [ambient matrix argument](proth_diffusion_fareydual.md)
identifies the strict \(v>4m\) count with the orientation given by
the second row of \(M\), made primitive. It applies at \(k=0\)
since the ambient determinant is still \(-pP^2\).
The primitive row is \((w,Pd/2^j)\) as \(d\) is coprime to \(r\).
Its second entry is divisible by 16 for \(h\ge7\) under the norm
bound. For the replay one may take \(d=u^{-1}\bmod w\) to
obtain this entry modulo \(16w\), and \(Y=r/u\bmod D\)
for the interval below.

For the initial orientation count \(A>0\) in the integral matrices
\(\left(\begin{smallmatrix}A&s\\s&C\end{smallmatrix}\right)\)
with \(AC=s^2-p\). The trace obeys
\[
 CD\rho=(CPY+sD)^2+C^2P^2-pD^2.
\]
When \(C\ne0\) the right side is positive. Thus negative trace
requires precisely \(C<0\). Nonzero \(s\) and \(-s\) cancel in
the normalized mask, leaving the odd divisors of \(p\) at \(s=0\).
This gives bits 1 and \(p\) in absolute residue notation for
\(p=3,5,7\), and only the bit for 1 at \(p=1\).

For \(p=1\) the additional \(C=0\) case has \(s=\pm1\) and
contributes one per odd \(0<AD<2P|Y|\). Its normalized mark
is \(A\bmod32\) up to sign. We may choose \(0\le Y<D\) by
changing the second column. Removing full periods of \(32D\)
preserves every parity. Add \(\Phi_p(w,Pd/2^j)\) to these
initial masks, then multiply the absolute labels by \(D\)
to return to the true trace.

## The three nonsquare heights

Write \(\chi(w)=[w\equiv\pm3\bmod8]\). The table above gives
the same potential for \(p=3,5\), so they cancel in the sum,
while \(p=7\) contributes the constant mask ff when \(\chi(w)=1\).
The absolute labels \(1,3,5,7\) occur in the initial XOR.
Selecting actual residue one, and using \(D\equiv1\bmod4\), gives
\[
 \boxed{ F_3(a)+F_5(a)+F_7(a)
        =[D\bmod32\in\{1,9,13,21\}]+\chi(w)\pmod2.}              \tag{2}
\]
This computes the three-height parity at every short slope.

For an odd \(j\ge1\), use both \(r=2^jw\) and \(r'=2^{j+1}w\)
when \(u^2+(r')^2<P/\sqrt7\). For \(j=1\) also require
\(u\equiv\pm1\bmod8\). These are disjoint pairs of slopes.
For \(j\ge3\) the two norms agree modulo 32. At \(j=1\) the
two norms are \(u^2+4,u^2+16\bmod32\). The additional condition
means \(u^2\) is 1 or 17, so the indicator in (2) agrees
again. The last bit is identical throughout each pair. This
proves the cancellation directly on the original strict side.

### Coverage

Put \(X=\sqrt{P/\sqrt7}\). For fixed \(j\) the number of
positive coprime odd pairs with \(u^2+4^j w^2<X^2\) is
\[
                \frac{X^2}{2\pi\,2^j}+O(X(1+\log X)).
\]
The first-coordinate condition \(u\equiv\pm1\bmod8\) halves
the main term. To bound the error, remove common odd divisors
by Möbius inversion. For a divisor \(d\le X\), the unscaled
ellipse has axes \(X/d,X/(2^j d)\). In each odd row the count
of permitted first coordinates differs by at most two from
the row length times its density, either \(1/2\) or \(1/4\).
Summing the decreasing row lengths on odd indices differs from
half their integral by at most \(2X/d\). Thus \(5X/d\) bounds
the error at this divisor. Extending the main term to infinity
costs less than \(2X\) by summing \(1/d^2\) past \(X\).
The odd divisor series gives \(8/\pi^2\), and a uniform error
bound of \(10X(1+\log X)\) suffices.

All short vectors together therefore cover a limiting fraction
\(2/(\pi\sqrt7)\), about 24.06% of the folded slope classes.
There are only \(O(\log X)\) relevant valuations.
The **paired** fraction tends to
\[
   \frac{2}{\pi\sqrt7}
    \left(\frac14+2\sum_{m\ge2}4^{-m}\right)
       =\frac5{6\pi\sqrt7}\simeq 10.0258\%.
\]
Even stopping at valuation 12 gives a main term above 10.02%
using \(\pi<3.14160,\sqrt7<2.64576\). At the actual \(P\),
\(120X(1+\log X)<P/10^6\), so the count exceeds
\(0.10(P/4+1)\). This is a coverage statement for classes
of the three strict sums. Their sizes and costs need not be equal.

## All four heights at every power-of-two slope

Take \(h=2n+1\ge7\) and \(a=2^j,\ 1\le j\le n\).
Here \(u=w=1,\ r=2^j,\ D=1+4^j,\ Y=2^j\) satisfy the
short bound. The orientation change is zero and the initial
nonzero-\(C\) terms cancel at actual offset one, since
\(D\bmod32\in\{5,17,1\}\). Only the \(C=0\) interval remains
\[
       0<AD<2^{h+2+j},\qquad AD\equiv\pm1\bmod32.
\]
At the target, reducing the upper endpoint modulo \(32D\)
gives 96 and 32 at \(j=1,2\), with two and zero hits.

For \(j\ge3\) use \(D\equiv1\bmod32\), \(2^{2j}\equiv-1\bmod D\)
and let \(r_0=(h-3+j)\bmod 2j\). The reduced endpoint is
\(\pm32\cdot2^{r_0}\bmod32D\). Reflection preserves parity
because the classes are opposite and neither boundary is hit.
As \(32\cdot2^{r_0}<31D\), the parity is one exactly when
\(r_0\ge2j-4\). Equivalently, one of \(h-2,h-1,h,h+1\) is
an odd multiple of \(j\). At most one is, since \(2j>3\).
This gives four lists by factoring small integers.

| Number | Factorization | Valid \(j\) at the target |
|---:|---|---:|
| 83,048,199 | \(3\cdot13\cdot29\cdot97\cdot757\) | 30 |
| 83,048,200 | \(2^3\cdot5^2\cdot617\cdot673\) | 11 |
| 83,048,201 | \(47\cdot277\cdot6379\) | 6 |
| 83,048,202 | \(2\cdot3^2\cdot19\cdot37\cdot6563\) | 22 |

Finally \(j>n+1\) would require \(\nu_2(i)>n\), impossible
by the [strict bound](proth_diffusion_fareywall.md).
At \(j=n+1\) put \(i=2^n b\). Necessarily \(m=4^n\)
since its odd part is below \(\sqrt p<3\).
With \(B=2^{n+1}\), \(v=pB^2-b^2\). The slope condition
is \(b\equiv\pm1\bmod B\), since \(b\) is odd, and
\(0<b<B\sqrt{p-1}\). These classes automatically meet the
trace test for \(n\ge3\). The counts are 0, 3, 4 and 5,
of even total parity. Thus exactly \(30+11+6+22=69\)
power-of-two slopes contribute odd parity at the target.

## Checks and replay

The replay verified 6,144 nonsquare edge identities. Independent
enumeration of positive \(i\) and odd divisors \(v\) at
\(7\le h\le11\) checked 7,916 unrestricted masks, 1,908 strict
masks on short vectors and every power slope at odd \(h\) in
that range. Each mask has eight residue bits. At \(h=11\),
52 of the 98 selected slopes were individually odd on the
three nonsquare heights and cancelled in pairs.

At the target a second algorithm recovered exactly the same
69 indices. It scanned the 12,885 intervals of constant
\(q=\lfloor(h+2+j)/(2j)\rfloor\), retaining indices with
\(1\le h+2-(2q-1)j\le4\). This checks the middle range
without factoring.

The low-priority one-thread M4 replay used 0.7652 internal CPU
seconds, 1.05 seconds elapsed and 41,959,424 bytes peak resident
memory. GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_fareyshort.py
~~~
