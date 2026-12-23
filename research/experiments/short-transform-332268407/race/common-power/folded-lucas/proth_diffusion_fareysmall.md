# A closed map through all order reversals on the smaller-even branch

Use the [Farey tree](proth_diffusion_farey.md) at
\(h=2n+1=83048201\). For every root \(2\le r<n\), allow
**all** choices for the first \(r-1\) steps. Then choose the
smaller even coordinate up to level \(2n\), allowing either order
of this coordinate and the odd coordinate. Each node there contributes
\(f_4\), the sum of \(f_3\) over its children, and the sum of \(f_1\)
over its eight descendants three steps later. These last generations
are unrestricted.

One modular power gives the combined response of any path.
The first 17 root levels have 131,071 such nodes at the target.
Exactly 37,007 have odd response. After using the two available
endpoint counts, the parity of this entire family is
\[
 \boxed{\bigoplus_{r=19}^{n-1}
        \ \bigoplus_{\substack{9\le m<2^{2n-2r+4}\\
                       m\equiv\pm1\bmod8}}
        [\,e_m\le\lfloor E_m(r)\rfloor\bmod16<16-e_m\,].}       \tag{1}
\]
Here \(a=2^{r-1},\ L=2^{h-r+2}\) and
\[
 E_m(r)=\frac{L-\sqrt{L^2-a^2m^2}}m,\qquad
 m e_m^2\equiv\pm1\bmod32,\quad e_m\in\{1,3,5,7\}.
\]
The remaining sum is open. [Replay](proth_diffusion_fareysmall.py)

## Following the smaller even entry

At age \(r-1\), the [initial block](proth_diffusion_fareytail.md)
has one node per positive odd \(u<a\), with
\[
 x=(a-u)^2,\quad y=2au,\quad z=2a(2a-u).
\]
These formulas also follow directly at \(r=2,3,4\).
Choosing \(y\) sends \(x,y\) to \(|x-y|,2\min(x,y)\).
Hence \(s=x+y=a^2+u^2\) is invariant. On \(Y=y/s\) the step
is the tent map \(Y\mapsto 2\min(Y,1-Y)\). Equivalently,
\(\operatorname{dist}(v,2\mathbb Z)\) maps to
\(\operatorname{dist}(2v,2\mathbb Z)\).
After \(2n-2r+1\) steps put
\[
 J=2^{2n-r+1},\qquad p=Ju/s,\qquad
 y=s\operatorname{dist}(p,2\mathbb Z),\qquad
 x=s-y,\qquad z=(4^{2n}-xy)/s .
\]
The last equality follows from the determinant. In particular
\(s<2^{2r-1}\le2^{2n-3}\) gives \(z>16s\).
The response at \(r\ge3\) is the following table.

| \(s\bmod32\) | Condition for an odd response |
|---:|---|
| 1 | \(\operatorname{dist}(p,4\mathbb Z)<1/8\) |
| 9 | \(\operatorname{dist}(p,2+4\mathbb Z)<9/8\) |
| 17 | \(\operatorname{dist}(p,2+4\mathbb Z)<1/8\) |
| 25 | \(\operatorname{dist}(p,2+4\mathbb Z)<7/8\) |

Only \(Ju\bmod4s\) is needed. At \(r=2\) the initial \(s=5\)
has \(y=4\), alternating with \(y=2\). An odd number of steps
leaves \(x=3,y=2,z\equiv50\bmod64\). The three generations
have parities \(0,1,1\) in chronological order, giving zero.

## Checking the three generations

For \(r\ge3\) one has \(s\equiv1\bmod8\).
Write \(y\equiv 2ks\bmod32\), so that modulo 32
\[
                 x=(1-2k)s,\qquad z=(4k^2-2k)s .
\]
Since \(32\mid J\) in the range used here, \(k\bmod2\) is the
parity of the index of the nearest even multiple \(2q\) to \(p\),
namely \(q\bmod2\). The endpoint \(s\) is odd, so ties cannot occur.
The \(f_4\) test is \([k\equiv2\bmod4]\), since
\(x+(y+z)/4\equiv s(1-k)^2\bmod8\). Both \(f_3\) tests vanish.
When the selected even entry exceeds \(x\), the new smaller even
entry is twice an odd integer. Otherwise only \(y\) can be selected,
and the new \(w=x+z\equiv s(1-2k)^2\equiv1\bmod8\).

When the first selection is \(z\), the next two comparisons see
the odd entry larger than either even entry because \(z>16s\).
The four final odd coordinates are
\[
 z-7x,\quad z-15x-16y,\quad z-7x-12y,\quad z-15x-12y .
\]
The XOR of their tests for one modulo 32, together with \(f_4\),
is \([s\equiv9,25\bmod32]\,[k\text{ odd}]\).
For first choice \(y\) and second choice the larger even entry,
the two final odds are \(4z-3s\) and \(4z-3s+8\min(x,y)\),
both five modulo eight. After two smaller choices the larger
entry at the last step also fails since it exceeds the odd entry.

For three smaller choices the final odd entry is
\(s-|8y-2cs|\), with \(c\) the nearest integer to \(4Y\).
A hit requires \(c\equiv0\bmod4\) by reduction modulo eight.
For \(c=0\), or \(Y<1/8\), test \(s-8y\equiv1\bmod32\).
For \(c=4\), or \(Y>7/8\), test \(s-8x\equiv1\bmod32\).
In both cases the last smaller entry is divisible by four.
The replay verifies the residue identities on all 64 pairs of
\(s\bmod32,k\bmod16\). Combining the cases gives the table.

## Interchanging path indices and crossings

For \(r\ge4\), \(s\equiv u^2\bmod32\). Starting at \(p=0\),
the table has initial value \([s\equiv1\bmod32]\) and flips
at the positive crossings \(8p=m\) with \(ms\equiv\pm1\bmod32\).
For \(m\equiv\pm1,\pm7,\pm9,\pm15\bmod32\) the corresponding
values of \(e_m\) are \(1,3,5,7\), respectively. The function
\(8Ju/(a^2+u^2)\) increases from zero to \(L/a=2^{2n-2r+4}\)
for \(0<u<a\). Its inverse at \(m\) is \(E_m(r)\). There
are no equalities since \(4^{2n-2r+4}-m^2\equiv3\bmod4\).

For \(r\ge5\), \(a\) is divisible by 16, so the initial value
sums to zero and each pair of residue classes has even size.
Counting \(u>E_m(r)\) can therefore be replaced by counting
\(0<u<E_m(r)\), giving exactly the prefix parity in (1).
At \(r=4\), \(a=8\). The initial value contributes one,
and complementing the prefix for each \(m\) adds an even total
since there are \(2^{2n-2r+2}\) eligible \(m\). The replay
checks this small-root correction separately.

Equivalently, with \(t=r-2\), identify the odd part of the
original divisor as \(m\), so that divisor is \(4^t m\).
Each prefix index gives \(j=L-mu\) with
\[
 \sqrt{L^2-a^2m^2}<j<L,\qquad j\equiv L\bmod m .
\]
This is a single orientation of the [paired residues](proth_diffusion_strictsquare.md)
on the removed side of the strict cutoff. Indeed
\(v=(L^2-j^2)/m=u(2L-mu)\) is positive, satisfies \(v<a^2m\)
and has \(v-a^2m\equiv-mu^2\bmod32\). The substitution is
reversible within this orientation.

## Target counts and overlap

For \(r=2,\ldots,18\) the numbers of odd responses at the actual
exponent, in root order, are

~~~text
0 1 2 1 3 5 18 38 63 148 340 565 1131 2257 4711 9291 18433
~~~

The total 37,007 is odd. For the roots \(r\ge19\) the \(m=1,7\)
prefix counts are exactly the [certified counts](proth_diffusion_fareybranch.md)
3,989 and 5,618. Indeed \(E_m(r)<ma^2/L\le7/8\) for these
two values throughout \(r\le27{,}682{,}734\), so the omitted
early prefixes were empty. Their combined parity cancels the
first 17 direct roots and proves (1).

The earlier branch retaining \(x>y\) at every smaller choice
is included here and already had parity zero. The only overlap
with the late-root calculation is \(f_4\) at \(r=n-1\).
Here \(0<p<8\) and \(f_4=1\) exactly for \(3<p<5\).
This gives the first of the two late-root intervals involving
\(\sqrt{55}\) and \(\sqrt{39}\), whose endpoint floors were
both zero modulo four. Its parity is zero.

## Explicit cost and checks

Let \(R=27{,}682{,}734\). In (1) one can use the direct \(u\)
list for \(19\le r\le R\), with \(2^{r-2}\) entries per root,
and the inverse \(m\) list for \(R<r<n\), with
\(2^{2n-2r+2}-2\) entries per root. Even the two shortest-list
choices at \(r=R,R+1\) have \(2^{27{,}682{,}732}\) and
\(2^{27{,}682{,}732}-2\) entries respectively. This measures
explicit enumeration only.

Direct tree expansion at \(5\le n\le14\) matched 8,174 nodes
and all their three-generation responses. Independent radical
prefix sums matched the 45 smaller root totals tested.
The low-priority single-thread M4 replay used 0.3324 internal
CPU seconds, 0.52 elapsed seconds and 40,796,160 bytes peak
resident memory. Exploration was additional. It reused published
endpoint counts and required no target-scale square roots.
GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_fareysmall.py
~~~
