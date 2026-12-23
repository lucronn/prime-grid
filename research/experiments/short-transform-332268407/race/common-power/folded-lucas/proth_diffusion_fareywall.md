# One discriminant for all four strict counts

This is an exact formula for a piece of the first candidate's screening
calculation. Let \(h=83,048,201\) at the target. Write \(F_p(h)\) for
the count of positive integer solutions
\[
       i^2+mv=p4^h,\qquad v>4m,\qquad v-4m\equiv\pm1\bmod32,
       \qquad p=1,3,5,7 .
\]
The [coordinate below \(28N\)](proth_diffusion_unfold.md) is
\(1+\sum_p F_p(h)\) modulo two. A single inequality now handles
all four heights and **every branch** after any fixed starting node.
Most starting nodes are still expensive.
[Replay](proth_diffusion_fareywall.py) · [Interval calculation and cost bound](proth_diffusion_fareycap.md)

## Statement

Use the [positive triple tree](proth_diffusion_farey.md). The level
\(S_\ell\) consists of \(xy+xz+yz=4^\ell\), with \(x>0\) odd
and \(0<y\le z\) even. Its one inserted root is
\(R_\ell=(4^{\ell-1}-1,2,2)\). For each distinct choice
\((a,b)=(y,z),(z,y)\), its rule sends the parent to
\[
             (|x-a|,2\min(x,a),2\min(x,a)+4b).
\]
Write \(U\) for XOR over the children. Use \(H_k(x,y,z)\) for
the following count modulo two, with \(A,B,C\) integers
\[
 \begin{split}
 A>0\text{ odd},\quad &(A-B-C)^2-4BC=4^{k+1}p,\quad p=1,3,5,7,\\
 &\rho=Ax+By+Cz<0,\qquad \rho\equiv\pm1\bmod32 .
 \end{split}                                                     \tag{1}
\]
Only rows with at least one negative coefficient can contribute.
If \(B<0\), then \(A(-B)+((C-A-B)/2)^2=p4^k\). This
parametrizes finitely many rows. Interchanging \(B,C\) covers the rest.

For \(h\ge10\), take any \(\lfloor h/2\rfloor+3\le\ell\le h-2\).
Then
\[
 \boxed{\displaystyle
 1+\sum_pF_p(h)=1+\sum_{\substack{S_\ell\\y<z}}H_{h+1-\ell}(x,y,z)
 \pmod2 .}                                                       \tag{2}
\]
For every distinct node at level at least three and every \(d\ge0\),
\(H_{d+3}=U^d H_3\). At \(k=3\) there are just 502 mixed
rows before the residue and sign filters. At large \(k\) we can
sometimes compute (1) using only a few interval endpoints.

## Starting each root directly from the strict inequality

Since \(v\) is odd, \(t=\nu_2(i)<h\) and \(m=4^t A\) with \(A\)
odd. Indeed, \(t\ge h\) would force \(4^h\mid m\) and violate
\(4m^2<p4^h\). The same bound gives \(t\le\lfloor h/2\rfloor\).
Put \(r=t+2,\ k=h-r\). The only child of \(R_r\) is
\[
             (4^{r-1}-3,4,12)\in S_{r+1}.
\]
In (1), write \(B=A+C+2s\), so \(AC=s^2-p4^k\). At this child
\[
       A\rho=(A+4s)^2+4^{t+1}A^2-p4^{h-t}.
\]
Thus \(i=2^t|A+4s|\) and \(v=4^{t+1}A-\rho\) recover the strict
solution. Conversely, exactly one sign of \(i/2^t\) is \(A\bmod4\),
determining \(s\). Divisibility modulo the odd \(A\) gives
\(A\mid s^2-p4^k\), so the row exists and is unique. This bijection
holds even for integer counts before taking parity.

By the tree's unique parent property, all distinct nodes at a cut
come from these first children or from later ones with \(t>\lfloor
h/2\rfloor\). The latter have no strict solutions. To prove (2) it
remains to justify replacing each first-child value by the XOR of
its descendants down to that cut.

## How signs change on lifting

Work up to overall sign of each row, using \(A>0\) for the final
orientation. The mark \(\chi(\rho)=[\rho\equiv\pm1\bmod32]\)
ignores the choice of sign. At \(k\ge1\), reduction of (1) modulo
four gives one odd and one even entry among \(B,C\).
Modulo 16 the even entry must be divisible by four, since a square
cannot be eight modulo 16.

For \(4\mid C\), pull a child row \((a,b,c)\) back through the
linear substitution \(t_1=(x-y,2y,2y+4z)\). The coefficients become
\[
             (A,B,C)=(a,2b+2c-a,4c).
\]
The discriminant quadruples. Conversely \(a=A,\ c=C/4,\ b=(A+B)/2-c\)
recover the child row. The other substitution
\(t_2=(y-x,2x,2x+4z)\) exchanges \(A,B\).
This accounts for all rows with \(4\mid C\), using \(t_1\) for
\(x>y\) and \(t_2\) for \(x<y\). Exchanging \(y,z\) accounts for the
other half, since then \(4\mid B\). In either substitution the value
of the form is preserved before reorientation.

Define \(R_k^*(x,y,z)\) by (1) with **\(B<0\) odd in place of
\(\rho<0\)**. Keep \(A>0\) odd and the residue test. For \(x<y\)
only rows with \(A,B\) of opposite signs reverse orientation. On
a marked row \(\rho\ne0\), so a reversal toggles the result. Thus
for \(y<z\)
\[
 U H_{k-1}=H_k+[x<y]R_k^*(x,y,z)+[x<z]R_k^*(x,z,y).             \tag{3}
\]

## Finite cancellation of the reversals

On every actual level \(\ell\ge3\), \(x+y\equiv1\bmod4\).
In fact \(y^2\equiv-4^\ell\bmod(x+y)\) and every odd prime
factor of \(x+y\) is one modulo four. The determinant vanishes
modulo 64. Thus \(x+y\bmod32\) and even \(y\bmod32\) specify
all three residues modulo 32 via \(z=-xy/(x+y)\bmod32\).
The even sum \(y+z\) modulo 64 is also determined since
\(y+z=-yz/x\bmod64\). There are 128 cases. Both signed
substitutions, and the swap \(s(x,y,z)=(x,z,y)\), preserve this
class of triples, including for signed coordinates.

For \(k\ge1\) the reversal table satisfies
\[
 R_{k+1}^*(x,y,z)=R_k^*(t_1)+R_k^*(s(t_1))+
                    R_k^*(t_2)+R_k^*(s(t_2))\pmod2 .            \tag{4}
\]
To see this, consider every marked parent row with \(A,B\) odd
and \(C=4c\), allowing either sign of \(B\). In the two inverse
lifts the first coefficient is \(A\) or \(B\), with the same
\(b=(A+B)/2-c\) and \(c\). Exactly one of \(b,c\) is odd by
the lower discriminant. Compare the sign of that odd entry to
each of \(A,B\). Each comparison occurs in one term on the right.
Their XOR tests whether \(A,B\) have opposite signs. The comparison
uses only nonzero entries, including when the even coefficient is
zero. The mixed rows contributing to each comparison are finite.

The numbers of ones in the first four reversal tables are
48, 64, 64 and **zero**. The replay enumerates the finite rows and
checks (4) from \(k=1\) through 4. Equation (4) propagates the
zero to every \(k\ge4\). This proves the required lifting by (3),
hence (2). This argument derives the result directly from the
original strict inequalities.

## Agreement with the projected Farey formulas

Here is a second way to obtain the terminal \(H_3\).
Combine the [square projections](proth_diffusion_farey.md)
with the [three nonsquare projections](proth_diffusion_fareyreal.md).
Let \(G_0\) be the sum of the three local nonsquare counts plus
\([x>a,\ x-a\equiv1\bmod32]\) for each \(a=y,z\), with multiplicity.
Put \(E=y+z,\ J=x+b\) for the other entry \(b\). For \(i=1,2,3\)
define \(G_i=U G_{i-1}+\sum_{(a,b)}[x>a]p_i(J,E)\) using both
placements in the sum.

| \(i\) | \(p_i(J,E)\) |
|---:|---|
| 1 | 0 |
| 2 | \(E=16\bmod64,\ J=1\bmod8\), or \(E=4\bmod16,\ J=5,9,13\bmod16\) |
| 3 | \(E=4\bmod16,\ J=5\bmod8\) |

The replay verifies 96 combined keys. In these projected formulas
the square and nonsquare boundary constants are both one and cancel.
The outer one remains. At a newly inserted root of level at least
14 the four values \(G_0,\ldots,G_3\) vanish. The replay uses the
single child of a tie. Increasing the root level preserves all
residues and signs through these three steps, since even sums start
at four and at most quadruple per step while \(x\) stays dominant.

On distinct nodes write \(G_i=H_i+C_i\). At \(i=0\), \(C_0\) is
\(G_0\) with \(x\) sent to infinity at fixed residues. Indeed the
mixed rows for \(p=3,5,7\) are precisely the local forms up to sign,
after discarding even first coefficients. For \(p=1\) the mixed
rows are \(x-y,x-z\), both one modulo four, so only the residue
one can occur among the two permitted residues. Comparing with
the sign at infinity gives (1) in all cases.

For each of the 128 residue choices and both orders \((a,b)\),
substitution gives the same value on either side of the comparison
\[
 C_{i-1}(x-a,2a,2a+4b)+p_i(x+b,a+b)
 =C_{i-1}(a-x,2x,2x+4b)+R_i^*(x,a,b).
\]
By (3), XOR over the two placements gives \(C_i\), independently
of order. The four table weights are 40, 32, 16 and zero.
Consequently \(G_3=H_3\), with all the earlier corrections included.

## Measurements

For an independent direct computation, fix \(m=4^t n\) and solve
for all permitted \(i/2^t\bmod16n\) by CRT, then count positive
terms under the strict square bound. The direct totals and the
number of odd \(G_3\) nodes at level \(h-2\) agreed in parity.

| \(h\) | \(F_1\) | \(F_3\) | \(F_5\) | \(F_7\) | Odd nodes | Coordinate including outer one |
|---:|---:|---:|---:|---:|---:|---:|
| 13 | 9,981 | 5,251 | 5,980 | 11,183 | 233 | 0 |
| 16 | 117,455 | 50,996 | 57,757 | 108,475 | 1,871 | 0 |
| 17 | 263,005 | 108,085 | 122,266 | 229,506 | 3,664 | 1 |

The direct row sum and expanded child tests also agreed in 762
comparisons at \(k=0,\ldots,5\), including the offsets for \(k<3\).
The one-thread low-priority M4 replay used 1.2539 internal CPU
seconds, 1.56 elapsed seconds and 50,921,472 bytes peak resident
memory. GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_fareywall.py
~~~
