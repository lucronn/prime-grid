# A single cut per residue layer and a sum over 2^27,682,741 classes

For the [positive-product triangle](proth_diffusion_fareycross.md)
let \(Y=2^L,\ L=83\,048\,203\) at the target. The full set
of odd \(k=c/a\bmod Y\) with
\[
                       k\equiv\pm1\bmod 2^{55365463}
\]
has combined parity **one** in the triangle. This counts
\(2^{27682741}\) residue classes, a fraction \(2^{-55365461}\)
of all odd classes. The calculation uses 28 short product scans
with a second enumeration in reverse order. The remaining
terms of this coordinate and the full screening bit are open.
[Replay](proth_diffusion_fareylayers.py)

## One intermediate vertex

Use the [representatives and crossing formula](proth_diffusion_fareycross.md)
with \(k=1+gu,\ g=2^r,\ W=Y/g,\ 2\le r\le L-2\),
\(0<u<W,\ u\equiv1\bmod4\). Take columns
\[
            V=(1,0),\quad Z=(u,W),\quad X=V+gZ=(k,Y).
\]
For a height \(p=1,3,5,7\), the contribution of the entire
layer \(r\) is the XOR of three counts \(E_p,B_p,S_p\) below.
All product variables are positive odd integers.

### Two endpoint terms

For \(ab+cd=pW^2,\ W\mid c+d,\ a\equiv c\bmod4\),
use the weight
\[
 E_p:\qquad [a+gc\equiv\pm1\bmod32]\oplus
               [a-gc\equiv\pm1\bmod32].
\]
The first is \(H(V,Z)\) with the original selected mark
\((1+gu)Q_{11}\equiv\pm1\bmod32\). Here \(c\equiv u a\bmod W\).

For \(H(X,Z)\), complete \(X\) to a unimodular basis of
determinant one. In this basis \(Z=(u',W)\) with
\(u'\equiv u/(1+gu)\bmod W\). Adjust the complementary column
to choose \(0<u'<W\). This substitution permutes the chosen
residues \(u\equiv1\bmod4\) and
\((1-gu')(1+gu)\equiv1\bmod32\), since \(32\mid gW\).
The first entry of the new form is \(Q(X,X)\equiv k^2Q_{11}\bmod32\).
Hence the second marking rule follows. The two tests agree
for \(r\ge4\). Only \(r=2,3\) require endpoint sums.

### The mixed term

For \(aD+bc=pW^2,\ b<c,\ a\equiv\pm1\bmod32\), count
\[
 B_p:\qquad [\,W\nmid2g,\quad b+c\equiv\pm gD\bmod W\,].
\]
To see this, put \(A=Q(V,V)\), \(U=Q(V,Z)\), \(J=Q(Z,V)\),
\(D=Q(Z,Z)\). A mixed crossing up to sign has
\[
 \begin{pmatrix} Q(V,X)&Q(V,Z)\\ Q(Z,X)&Q(Z,Z)\end{pmatrix}
 =\begin{pmatrix}a&\epsilon b\\-\epsilon c&D\end{pmatrix},
 \quad a=A+gU,\quad U=\epsilon b,\quad J=-\epsilon c-gD
\]
before ordering \(b,c\). The mark is \(a\equiv\pm1\bmod32\).
The necessary congruences are \(U\equiv J\bmod W\)
and \(u\equiv D/U\bmod W\). They suffice because \(AD-UJ=pW^2\)
gives \(U\equiv J\equiv uA\bmod W\), so both off-diagonals
pull back integrally in the basis \([V,Z]\). The last entry
is then integral by oddness of \(A\).

Thus \(\epsilon b\equiv D\bmod4\) selects one sign, and
\(\epsilon(b+c)\equiv-gD\bmod W\). In particular \(4\mid b+c\),
so the two odd entries are unequal and swapping them changes
the selected sign. The two orders cancel if \(W\mid2g\).
Otherwise precisely one order works for the displayed mark.
The [translation certificate](proth_diffusion_fareycorrelate.md)
evaluates all these terms at the target. Only \(p=1,r=3\)
gives one.

### The symmetric correction

Use the same positive odd products and mark as in \(B_p\),
but count
\[
                   S_p:\qquad [\,b+c=gD\,].
\]
Indeed symmetry requires \(U=J\), so \(\epsilon=-1\)
and \(b+c=gD\). Exactly one order has \(-b\equiv D\bmod4\).
The symmetric correction applies even when the full mixed
term vanishes. Writing \(c=gD-b\) gives
\[
 0<2b<gD,\quad b(gD-b)<pW^2,\quad D\mid b^2+pW^2,\quad
             (b^2+pW^2)/D-gb\equiv\pm1\bmod32 .                   \tag{1}
\]

## Removing the large powers

At the target, if \(r\ge55\,365\,470\), then
\(bD<2pW^2/g\le14/16\) in (1), an impossibility.
For all \(r\ge55\,365\,463\), both \(E_p\) and \(B_p\)
vanish by the direct conditions above. The four fixed residues
contribute [zero together](proth_diffusion_fareyfixed.md).

For the next seven layers set \(v=2L-3r\), \(H=p\,2^v=pW^2/g\).
Here \(r\ge2\max(v,0)+8\), \(32\mid g\) and \(8\mid W\).
Equation (1) is equivalent to
\[
          bD\le\lfloor H\rfloor,\qquad D\equiv\pm b^2\bmod32,
          \qquad b^2+p\,2^{2(L-r)}\equiv0\bmod D .                \tag{2}
\]
Indeed \(bD<2H\) first gives \(b^2/g<1\), and even
\(b^2/g<1/2\) for \(v=-1\). The strict bound
\(bD<H+b^2/g\) therefore gives the indicated integer cutoff.
Conversely \(bD\le H\) ensures \(2b<gD\) and the strict
inequality. Multiplying the mark by \(D\) gives the residue
condition. The replay's small checks also use \(v=-2\), for
which the same error is below \(1/4\).

| \(r\) | \(v\) | \(p=1\) | \(p=3\) | \(p=5\) | \(p=7\) | XOR |
|---:|---:|---:|---:|---:|---:|---:|
| 55,365,469 | −1 | 0 | 1 | 1 | 1 | 1 |
| 55,365,468 | 2 | 1 | 1 | 3 | 3 | 0 |
| 55,365,467 | 5 | 4 | 12 | 21 | 29 | 0 |
| 55,365,466 | 8 | 34 | 100 | 175 | 231 | 0 |
| 55,365,465 | 11 | 257 | 806 | 1,391 | 1,843 | 1 |
| 55,365,464 | 14 | 2,075 | 6,440 | 11,121 | 14,715 | 1 |
| 55,365,463 | 17 | 16,632 | 51,531 | 88,981 | 117,694 | 0 |

The counts in the table are surviving symmetric corrections.
The largest bound \(7\cdot2^{17}=917\,504\) permits a short
scan of (2). Decreasing \(r\) by one multiplies the real cutoff
by eight, so this scan cannot cover the entire range affordably.

## Checks

The direct positive-product enumeration agreed at 48 layer-height
combinations for \(Y=64,128,256\), including 16 with \(W>2g\),
four with equality and 28 with \(W<2g\). At six further choices
of \(L,r\) the direct inequality (1) matched (2) at all four
heights. At the target one calculation scans \(D\) by residue
and solves for two classes of \(b\bmod16\). The second scans
\(b\), finds two classes of \(D\bmod32\), and squares a modular
power of half the exponent. All 28 counts agreed.

The final low-priority single-thread M4 replay used 1.4953
internal CPU seconds, 1.55 seconds elapsed and 16,957,440
peak resident bytes. Pilots were additional. GPU and Colab
use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B proth_diffusion_fareylayers.py
~~~
