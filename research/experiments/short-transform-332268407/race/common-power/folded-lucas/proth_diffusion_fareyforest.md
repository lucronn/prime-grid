# Four trees and one square discriminant

Use \(L=h+2=83\,048\,203\) and \(Y=2^L\). Write \(C\) for
the [unshifted coordinate](proth_diffusion_borrowtheta.md) below
\(28N\) in one candidate's calculation. The
[symmetric corrections](proth_diffusion_fareyend.md) can all
be evaluated using the same table of 78 integer linear forms.
This exchanges the roles of the square and nonsquare factors
in the [earlier determinant formula](proth_diffusion_fareywall.md).
One can also [sum from the roots](proth_diffusion_fareywedges.md)
using just differences of two squares.
[Replay](proth_diffusion_fareyforest.py)

Let \(T_p(\ell)\) consist of all positive integer triples with
\[
              xy+xz+yz=p4^\ell,\qquad x\text{ odd},\
                0<y\le z\text{ even},\qquad p=1,3,5,7 .
\]
For \(k\ge0\), let \(H_k(x,y,z)\) be the parity of the rows
\[
 \begin{gathered}
      A>0\text{ odd},\quad B,C'\in\mathbb Z,\qquad
      (A-B-C')^2-4BC'=4^{k+1},\\
      \rho=Ax+By+C'z<0,\qquad \rho\equiv\pm1\bmod32 .
 \end{gathered}                                                   \tag{1}
\]
Here \(C'\) denotes a row entry. At the target, for every
\(41\,524\,103\le\ell\le L-4\), put \(k=L-1-\ell\). Then
\[
 \boxed{ C=\bigoplus_{p=1,3,5,7}
          \ \bigoplus_{\substack{T_p(\ell)\\y<z}} H_k(x,y,z).}    \tag{2}
\]
The last cut has \(k=3\). Although each triple then needs only
a few signs after indexing by residues, there are
\(9\cdot2^{83\,048\,197}-7\) distinct-entry triples at that cut.

## Putting all the layers back together

In \(S_p(g,W;m)\) let \(a=(b^2+pW^2)/D-gb\) and \(c=gD-b\).
Set
\[
                 x=a,\qquad y=gb,\qquad z=gc .
\]
This gives \(xy+xz+yz=p(gW)^2,\ 0<y<z\), and the mark
selects \(x\). Conversely let \(gW=2^j,\ j\ge7\).
If \(2^{j-1}\mid y\) then \(2^{j-1}\mid z\) and \(2^{2j-2}\mid y+z\).
This would imply \(yz\ge2^{3j-4}>7\cdot4^j\). Otherwise the
equation gives \(\nu_2(y)=\nu_2(z)=r\) and \(\nu_2(y+z)=2r\),
since \(x+y\) is odd. Take \(g=2^r,\ D=(y+z)/g^2\).
This gives the inverse with \(D\) odd. Thus the full range
of primary layers, before removing the top seven, and the three
endpoint corrections give these tests. They vanish on equal entries
at the stated large levels.

| Depth \(i\) below \(L\) | Test \(f_i\) at level \(L-i\) |
|---:|---|
| 0 | \(4\mid y,\ x\equiv\pm1\bmod32\) |
| 2 | \(\nu_2(y)=2,\ x\equiv\pm1\bmod16\) or \(\nu_2(y)=3,\ x\equiv\pm3\bmod8\) |
| 3 | \(\nu_2(y)=2,\ x\equiv\pm3\bmod8\) |

All other \(f_i\) are zero. In particular \(8(Y/32)=Y/4\),
placing the second endpoint correction at depth two.
The full coordinate is one XOR the total of these tests.

## Tree structure

Use the [same child rule](proth_diffusion_farey.md) for every \(p\).
For distinct choices \((a,b)=(y,z),(z,y)\), produce
\[
                (|x-a|,\ 2\min(x,a),\ 2\min(x,a)+4b).
\]
There is only one child at \(y=z\). At level \(j\ge2\), reduction
modulo eight gives \(8\mid z-y\). For \(y<z\) the unique parent
uses \(b=(z-y)/4\) and the two values \(y/2,x+y/2\) for its
odd coordinate and chosen even entry, distinguished by parity.
Substitution verifies the determinant in both directions.

The only level-one triple is \((1,2,6)\) for \(p=5\), by inspection
through determinant 28. At level \(j\ge2\) insert the equal roots
\[
         ((p/d)4^{j-1}-d,\ 2d,\ 2d),\quad d\mid p,
                   \quad (p/d)4^{j-1}>d.
\]
At level two also insert \((p-4,8,8)\) for \(p=5,7\).
Indeed \(y(2x+y)=p4^j\). If \(y/2\) is odd this gives the usual
root. If \(4\mid y\), then \(2x+y\) has valuation one so that
\(2^{2j-1}\mid y\). Positivity leaves only those two extra
solutions. Omitting them in the initial tree missed one node
at level two in each of the last two trees. Since each equal
root has one child and inserts one replacement at the next
level, the sizes for \(\ell\ge2\) are
\((1,2,4,2)\cdot2^{\ell-2}\) in height order.

## The same row table on all four trees

For distinct even entries let \(U\) sum both children modulo two.
Define \(G_0=f_0\), \(G_i=f_i+U G_{i-1}\). No descendant of a
distinct node is a tie. The claim is \(G_i=H_{i-1}\) for all
\(i\ge4\) on these nodes when the starting level is at least three.

Use the [row transfer and sign proof](proth_diffusion_fareywall.md)
with just square discriminant. Let \(R_k\) use (1) with
\(B<0\) odd in place of \(\rho<0\), keeping the residue test.
Both signs occur among the coefficients in every contributing
row of either sum. When \(B<0\) the identity
\(A(-B)+((C'-A-B)/2)^2=4^k\) makes enumeration finite.
Exchange \(B,C'\) to get the rest.

For each placement \((a,b)\) the signed substitutions are
\(t_1=(x-a,2a,2a+4b)\) and \(t_2=(a-x,2x,2x+4b)\).
At \(k\ge1\) the discriminant requires exactly one of \(B,C'\)
odd and the other divisible by four. In the \(4\mid C'\) half
the lift from \(H_{k-1}\) through \(t_1\) takes coefficients
\((u,v,w)\) to \((u,2v+2w-u,4w)\). The lift through \(t_2\)
exchanges the first two. The inverses are integral. Reorienting
the first coefficient to be positive toggles exactly the marked
rows with \(B<0\). The other placement covers \(4\mid B\).
At \(k=0\) the two rows of \(H_0\) give the tests \(x<a\)
and \(x-a\equiv\pm1\bmod32\) for the two choices.

All 256 residue states have \(x\) odd, \(y\) even,
\(z=-xy/(x+y)\bmod32\). Put \(D_0=f_0\). For \(i=1,\ldots,5\),
the certificate checks for each placement
\[
       D_{i-1}(t_1)+D_{i-1}(t_2)=R_{i-1}(x,a,b).
\]
It then sets \(D_i=f_i+\sum_{(a,b)}D_{i-1}(t_1)\).
At \(i=1\), when \(x>a\), \(f_0(t_1)\) is exactly the mark of
\(x-a\) and \(f_0(t_2)=0\). This initializes the transfer.
The sign rule now gives \(G_i=H_{i-1}+D_i\).

| \(i\) | Rows of \(H_{i-1}\) | Ones of \(R_{i-1}\) | Ones of \(D_i\) |
|---:|---:|---:|---:|
| 1 | 2 | 32 | 48 |
| 2 | 8 | 96 | 96 |
| 3 | 26 | 128 | 64 |
| 4 | 78 | 128 | 0 |
| 5 | 214 | 0 | 0 |

For \(k\ge1\), \(R_{k+1}\) is the XOR of \(R_k\) on \(t_1,t_2\)
and their even-coordinate swaps. In the two lifts compare the
sign of the odd child coefficient among \(v,w\) with each of
the two odd parent coefficients. The XOR is exactly their sign
difference. The zero of \(R_4\) thus persists for all larger
indices, proving the claim.

## Roots at the cut and later

For a root inserted at \(j\ge\ell\), through the needed depth
the odd coordinate exceeds both even choices before each step.
At age \(s<L-j\), the even sum is \(E=d4^{s+1}\) and
\(p4^{j+s}\ge E^2\) since \(2j\ge L+3\) and \(d^2/p\le7\).
This implies \(x>z\) by \((x-z)E=p4^{j+s}-E^2+y^2\).
Writing \(J=2^{s+1}\), the exact list at age \(s\) is
\[
 ((p/d)4^{j-1}-d u(J-u),\ dJu,\ dJ(J-u)),\quad
                   1\le u\le J/2,\quad u\text{ odd}.
\]
It follows by sending \(u\) to \(u\) and \(J-u\) and doubling
\(J\), coalescing the initial tie. At \(s\ge4\) the first test
depends on \(d u^2\bmod32\), and each complete period of length
16 contributes evenly. The two later tests require valuations
two or three. Direct substitution gives these combined responses
for a root at distance \(L-j\) from the last level.

| \(d\) | Distance 3 | Distance 4 | All others |
|---:|---:|---:|---:|
| 1 | 1 | 1 | 0 |
| 3 | 0 | 0 | 0 |
| 5 | 1 | 0 | 0 |
| 7 | 1 | 1 | 0 |

This includes the roots at the cut itself. The total is
\([p=5]\), cancelling the outer one after adding all four
trees. This proves (2).

## Replays

Direct solution for the last entry checked 1,144 triples.
Divisor counts independently checked 120 complete layer masks.
Literal descendants matched 1,138 individual subtree evaluations.
At \(L=13,14\) both cuts reproduced all eight triangle bits from
the [two-square check](proth_diffusion_fareyend.md).

The following are single-run CPU seconds including construction
of the residue index. The older indexed method applies all 502
rows at the square tree only. The new one needs fewer rows per
tree and visits nine times as many nodes at a matching cut.

| \(h\) | Strict divisors | Earlier indexed | New \(k=3\) | New \(k=4\) |
|---:|---:|---:|---:|---:|
| 13 | 0.02258 | 0.01471 | 0.00803 | 0.01152 |
| 15 | 0.09354 | 0.02656 | 0.02456 | 0.02860 |
| 17 | 0.41037 | 0.08549 | 0.15698 | 0.19403 |

The earlier indexed method was faster at the largest size.
The new identity permits changing the order of summation.
Direct expansion still grows exponentially. The final low-priority
M4 replay used 1.3508 internal CPU seconds, 1.98 elapsed seconds
and 50,167,808 peak resident bytes. Pilots and other checks were
additional. GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_fareyforest.py
~~~
