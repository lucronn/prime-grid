# Conjugation in the rotated branch of the midpoint shear

Take \(P=2^{h+1},\ N=P/8,\ h\ge7\). Consider the \(N\) folded
slopes with \(\gcd(a,P)=2\) of the [midpoint shear](proth_diffusion_fareyshear.md).
At each \(p=1,3,5,7\) the strict count records
\[
 i^2+mv=p4^h,\quad i,m,v>0,\quad v>4m,\quad v\text{ odd},\quad
 a\equiv\pm2i/v\bmod P.
\]
Write \(b(\rho)\) for the bit of the absolute odd residue of
\(\rho\bmod32\) in an eight-bit mask. Record the XOR of \(b(v-4m)\).
The selected bit at \(\pm1\) gives the square count for \(p=1\)
and the combined count after XOR across the four heights.

Conjugation groups the slopes in quartets with two exceptional
pairs. One reduced basis gives all four masks with a single explicit
orientation flag. In the branch where the shortest vector is
divisible by four, all powers of two and all complementary indices
can be summed with boundedly many interval operations per primitive
direction. At \(h=83,048,201\) two inner regions cancel both selected
bits on **more than 13.25% of these \(N\) slopes**. The number
of directions still grows exponentially. Two target quartets
agree in 41,524,098 low bits of their indexing slopes and bases
and differ in both selected bits. [Replay](proth_diffusion_fareyrotate.py)

## Four transport forms

By the midpoint rotation the pairs are indexed once each by the
even \(r\bmod N\). Indeed
\[
 m_0=(1+r)/(1-r)\bmod 2N,\qquad z=2m_0-1\bmod4N
\]
gives the two slopes with inverse odd parts \(z,-z-2\) up to sign.
Reflection \(r\mapsto-r\) takes \(m_0\) to its inverse. It fixes
exactly \(0,N/2\), leaving \(N/4-1\) quartets.

Use a basis \(\beta=(u,v),\gamma=(s,t)\) of
\(V\equiv rU\bmod N\), with \(u\) odd, \(v,s,t\) even and one
column shortest. For each \(\delta=\pm1\), transport a vector by
\[
 (U,V)\mapsto((2+\delta)U+(2-\delta)V,\,2(U-V)).
\]
For the reflected lattice replace \(V\) by \(-V\) first.
The four forms on the original columns are
\[
 H=\begin{pmatrix}a&\epsilon\\\epsilon&b\end{pmatrix},
 \qquad(a,b)=(5,13),(13,5),\qquad \epsilon=\pm1
\]
with \(\epsilon=-1\) for the original lattice. Use only that sign
at the two fixed classes. Put \(D=H[\beta],\ T=H(\beta,\gamma),\
E=H[\gamma]\). Then \(DE-T^2=P^2\), and the image of the short
column has squared length at most
\((9+\sqrt{17})2N/\sqrt3<2P\).
All four forms have
\[
 D\equiv5\bmod8,\qquad
 q=T/D=(s+\epsilon t)/(u+\epsilon v)=s/u\bmod32 .
\]
This follows from \(ut-sv=\pm N\), with \(32\mid N\).
The primitive vertical indices are \(w=u+\epsilon v,\ f=s+\epsilon t\),
since their gcd is odd and divides \(N\).

## One orientation flag per quartet

For each \(H\) take the [initial orientation](proth_diffusion_fareydual.md),
the XOR of \(b(\rho)\) over the integral rows
\[
 A>0\text{ odd},\quad AC=l^2-p,\qquad \rho=AD+2lT+CE<0.
\]
Over the four forms the strict mask equals their XOR plus
\[
 \boxed{[p=1,\ v\equiv2\bmod4,\ q\not\equiv4\bmod8]\ \mathtt{ff}.}       \tag{1}
\]
Here and below addition of masks is XOR.

For a proof let \(R_D\) multiply labels by \(D\) modulo sign.
At each sign the [square correction](proth_diffusion_fareyshear.md)
before rescaling is \(O(q)+\chi(w)\mathtt{3c}\) up to a common
all-ones term which cancels between the two forms. Here
\(\chi(w)=[w\equiv\pm3\bmod8]\). The nonsquare correction is
the sum of the [two potentials](proth_diffusion_fareyshort.md)
at \((1,-q)\) and \((w,0)\). For fixed sign the ratio of the
\(D\)'s for \(a=13\) and \(a=5\) is \(9\bmod32\), since their
difference is \(8(u^2-v^2)\). Changing sign at \(a=5\) multiplies
\(D\) by \(9^k\bmod32\), with \(k\) odd precisely for
\(v\equiv2\bmod4\), by the difference \(4uv\).

Thus on every origin mask the four rescalings act up to a common
permutation as \((1+R_9)(1+R_9^k)\). All nonsquare origins are
invariant under \(R_{17}=R_9^2\), and their targets under \(R_9\).
For the square only \(O(q)=\mathtt{8e}\), at \(q\equiv4\bmod8\),
fails \(R_{17}\)-invariance. Its difference is \(\mathtt{ff}\).
For \(k=1,3\) the product is \(1+R_{17}\) up to permutation.
For \(k=2\) the extra \(1+R_9\) kills that all-ones difference.
Finally \((1+R_9)\mathtt{3c}=\mathtt{ff}\) and
\(\chi(u+v)+\chi(u-v)=[v\equiv2\bmod4]\) in parity. This proves
(1). An even shear of the complement can set \(q=4\bmod8\)
whenever the lengths allow it.

## Short first column

Here \(\gcd(u,v)=1\), so take \(\gamma=N(c,d)\) with \(ud-vc=1\).
This sets \(q=0\). Use the
[positive second coefficient correction](proth_diffusion_fareyouter.md).
Before enforcing \(\rho<0\) on \(C<0\), opposite nonzero \(l\)
cancel. The remaining labels are \(b(D)\) for the square and
\(b(D)+b(pD)\) for each nonsquare. Thus the combined mask starts
at \(R_D(\mathtt{0e})\). The XOR of its selected bits over the
quartet is \([v\equiv2\bmod4]\), checked by reducing odd \(u\)
and even \(v\bmod32\). This cancels (1) for the combined count.

Correct the baseline by all \(C>0\) with \(A=(l^2-p)/C\) odd
of either sign and
\[
             (CT+lD)^2+C^2P^2<pD^2 .
\]
A negative \(A\) removes the opposite row. Since \(D<2P\)
one needs only \(1\le C\le5\). For the square \(C=0\) gives
\(l=\pm1,\ 0<AD<2|T|\). Each full period in \(A\bmod32\)
contributes twice per label. The selected bit is
\[
 \operatorname{dist}(2T,32D\mathbb Z)>D\min(\pm D^{-1}\bmod32).          \tag{2}
\]
Analogously each \(1,3,\ldots,15\) on the right selects its
own rescaled bit. In particular, with all \(D<P/\sqrt7\), the
combined bit uses just four tests (2). The square uses the same
four tests plus (1), since \(D\equiv5\bmod8\).

## Summing an entire direction with short second column

Write \(\gamma=X(c,d),\ X=2^j,\ j\ge1\) with \(c>0\) odd,
\(d>0\) even and \(\gcd(c,d)=1\), using conjugation to choose
the signs. The horizontal case follows below. Use the
[shortest-vector parametrization](proth_diffusion_fareyouter.md)
with \(N\) in place of \(P\). Complete \(z=(c,d)\) by \(z'\)
of determinant one and put
\[
 \beta=\tau z-(N/X)z',\quad 0<\tau<X\text{ odd},\quad
 n=z\cdot z,\quad Y=z\cdot z',\quad W=X^2n .
\]
The exact conditions for the shortest direction are
\[
 W\le 2N/\sqrt3,\qquad
 \operatorname{dist}(X\tau n-NY,W\mathbb Z)^2+N^2\ge W^2 .             \tag{3}
\]
These lattices are distinct after folding. The norm bound and
\(n\ge5\) imply \(4\mid N/X\). Thus \(q\) is divisible by four
for \(j\ge2\), with \(q\equiv4\bmod8\) only at \(j=2\), and
the flag for all \(j\ge2\) is \([j\ge3,\ d\equiv2\bmod4]\).

For every \(j\) count the initial rows using
\[
                   (AT+lE)^2+A^2P^2<pE^2 .                           \tag{4}
\]
The bound \(E<2P\) allows \(A=1,3,5\). For **all \(j\ge2\)**
one has \(\rho\equiv5A\bmod8\) by \(4\mid q\). Thus \(A=1\)
cannot mark the selected bit. At \(A=5\) only \(p=7\) can
satisfy (4), but \(l^2\equiv7\bmod5\) is impossible. At \(A=3\)
the square fails (4) and \(p=5\) fails modulo three. This leaves
only \(A=3,\ p=3,7\). The square has just the flag.

If \(W\le2N/3\), every odd \(\tau\) passes (3), and
\(E\le(9+\sqrt{17})W<3P/\sqrt7\) excludes every remaining row.
The \(X/2\) flags cancel. In the residual shell
\[
                     2N/3 < 4^j n \le 2N/\sqrt3                    \tag{5}
\]
there is at most one \(j\) for any given \(z\) because the ratio
of the bounds is below four. It suffices to test the largest
\(j\) allowed by the upper bound. This follows directly from
the bit length of \(\lfloor 2N/(\sqrt3\,n)\rfloor\).

In (3) the argument of the distance moves through less than one
period. If \(W>N\), keep intervals from \(kW+G\) to
\((k+1)W-G\) where \(G=\lceil\sqrt{W^2-N^2}\rceil\).
At most two integer intervals in \(\tau\) result. For each
\(H\) put \(L=H[z],\ M=H(z,z')\), so \(E=X^2L\) and
\(T=X\tau L-NM\). For each \(p=3,7\), when the radicand is
nonnegative set \(B=\lfloor\sqrt{pE^2-9P^2-1}\rfloor\).
Intersect those intervals with
\[
             |3X\tau L-3NM+lE|\le B,\qquad l^2\equiv p\bmod3 .
\]
Since \(0<\tau<X\), the possible \(l\)'s lie in an interval
of length \(3+2B/E<9\). The mark
\(3D+2lT+((l^2-p)/3)E\equiv\pm1\bmod32\) depends on \(\tau\)
only modulo 16 by the formula for \(\beta\). Floor differences
therefore give the parity of every interval. This sums all
complements and all \(j\ge2\) for the direction.

### An additional swap at \(j=1\)

Now \(\tau=1,\ q\equiv2\bmod4\), so
\(\rho\equiv5(A+4l+4C)\equiv5(A+4)\bmod8\) because
\(C\equiv l^2-p\bmod2\). Among \(A=1,3,5\) only \(A=1\)
can mark. In the disk \(W\le2N/9\), equivalently
\(c^2+d^2\le N/18\), one has \(E<P/\sqrt7\), excluding even
this row. The entire quartet therefore gives the square mask
\([d\equiv2\bmod4]\mathtt{ff}\) and zero nonsquare masks.

Take every \(4\mid d\) here. Among \(d=2w\) with \(w\) odd,
take those with \(c^2+w^2\le N/72\) and \(c\ne w\).
Both \((c,2w)\) and \((w,2c)\) lie in the disk, remain primitive,
and contribute the same mask. Swapping gives a disjoint matching.
The only primitive diagonal exclusion is \(c=w=1\).

### Counts at the target

The number of primitive \((c,d)\) with the indicated signs and
parities in a disk of radius \(R\) differs from \(R^2/(2\pi)\)
by at most \(4R(1+\log^+ R)\). Before removing common odd
divisors, each even row counts its odd columns to within one and
the decreasing row lengths give a Riemann sum with endpoint error
at most \(R\). Thus the count is \(\pi R^2/16\) to within \(2R\).
Möbius inversion uses \(\sum_{k\ {\rm odd}}\mu(k)/k^2=8/\pi^2\)
and the absolute tail for \(k>R\) is at most \(2/R\) when
\(R\ge1\). For \(R<1\) the primitive count is zero.

For \(2\le j\le12\) take \(R^2=2N/(3\cdot4^j)\). Each direction
gives \(2^{j-1}\) quartets in the cancelling disk. Multiplying
by four and dividing by \(N\) gives the main fraction
\[
                     \frac{1-2^{-11}}{3\pi}>0.106 .
\]
Counting just the directions in (5) over all \(j\ge2\), divided
by \(N/4\), gives main ratio
\((2/\sqrt3-2/3)/(6\pi)<0.026\). Both absolute errors are below
\(500(1+\log N)/\sqrt N<2^{-100}\) at \(N=2^{83,048,199}\),
by summing the disk bounds.

For \(j=1\) the \(4\mid d\) disk has half the main density,
while odd \(c,w\) give the original density. Odd common divisors
preserve both restrictions, with the same error bound by the
row argument. The two additional main fractions of slopes are
\(1/(18\pi)\) and \(1/(36\pi)\) respectively, with combined
error below \(2^{-100}\) including the diagonal exclusion.
Together with the cancelling \(j\ge2\) disk this gives
\((1-2^{-11})/(3\pi)+1/(12\pi)>0.1325\) to that precision.
These estimates concern the \(g=2\) branch. The short-first,
remaining \(j=1\), and outer shell sums remain open.

## Horizontal exceptions for odd \(h\)

Write \(N=2^{2m+1}\). At \(r=N/2\), take \(\beta=(1,N/2)\),
\(\gamma=(2,0)\). Then \(E\le52<P/\sqrt7\), \(q=2\bmod16\),
and \(w=1-N/2\equiv1\bmod8\). The origin masks and nonsquare
target masks vanish. The square target is a common all-ones
multiple that cancels between the two forms. For all other horizontal short second columns
\(\gamma=(2^j,0),\ 2\le j\le m\), one has \(E\le13N/2\).
Only \(A=1\) could pass (4), excluded by the mark. The flag
vanishes since \(v=-N/2^j\) is divisible by four.

At \(r=0\), use \(\beta=(1,0),\gamma=(0,N)\), giving
\(D=5,13,\ T=-N\). The nonsquares contribute one selected bit
in total. The square is (2) summed over \(D=5,13\), each with
threshold \(65\). At \(D=5\) the distance is at most \(64\).
At \(D=13\), divide the argument and modulus by 32 and use
\(2^{h-6}\bmod13\) up to sign. The square bit is
\([h\not\equiv1\bmod6]\). Thus the horizontal total at the target
is one for the square and zero for the combined count. This covers
\(2^{m-1}+1=2^{41,524,098}+1\) orbits, since the two fixed
classes are joined by \(2^{j-2}\) quartets per \(2\le j\le m\).

## Two target witnesses

Set \(B=41,524,096,\ N=128\cdot2^{2B}\). Take
\(r=v=c\,2^B\) with \(c=1,5\), and
\(\beta=(1,v),\gamma=(0,N)\). Both have \(\|\beta\|^2<N\)
and every \(D<P/3\). The flag vanishes. In (2) divide by \(D\)
and reduce
\[
 \frac{2T}{D}
   =\frac{2N}{v}-\frac{2\epsilon N}{bv^2}
       +\frac{2N(-63v+\epsilon a)}{bv^2D}.
\]
The last term has magnitude below \(820/v<1/4\). For \(a=5,13\)
in order and signs \(-,+\) respectively, the distances of the
first two terms to \(32\mathbb Z\) are as follows.

| \(c\) | Threshold 13 | Threshold 13 | Threshold 5 | Threshold 5 | XOR |
|---:|---:|---:|---:|---:|---:|
| 1 | 160/13 | 160/13 | 64/5 | 64/5 | 0 |
| 5 | 3904/325 | 4416/325 | 1344/125 | 1856/125 | 1 |

Each distance differs from its threshold by more than \(1/4\).
The two quartets have different parities for both selected counts
despite congruent \(r,\beta,\gamma\) and transported Gram entries
modulo \(2^{B+2}\). This excludes a rule depending only on those
low bits.

## Replay

Direct enumeration of all positive divisors checked 992 original
\(g=2\) slopes through their orbit masks at \(7\le h\le11\),
including the square comparison against the earlier shear.
All 16,384 orientation residue checks passed. An explicit scan
of 6,981 nonhorizontal orbits checked the compressed sums.

| \(h\) | Primitive directions | Orbits | Odd square sums | Odd combined sums |
|---:|---:|---:|---:|---:|
| 9 | 1 | 2 | 0 | 0 |
| 12 | 12 | 30 | 0 | 2 |
| 15 | 94 | 310 | 0 | 21 |
| 17 | 376 | 1303 | 3 | 69 |
| 19 | 1504 | 5336 | 17 | 288 |

At \(j=1\) the inner-disk replay included 759 zero quartets and
378 quartets paired at odd parity. There were 261 horizontal checks.
The saved low-priority, single-thread replay took 1.475 internal
CPU seconds, 2.77 elapsed seconds and 42,287,104 bytes peak resident memory.
Pilots were additional. GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_fareyrotate.py
~~~
