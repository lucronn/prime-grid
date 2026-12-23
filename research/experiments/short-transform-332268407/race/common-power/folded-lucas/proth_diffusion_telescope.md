# A divisor transform of the truncated theta kernel

The [theta kernel](proth_diffusion_sumhigh.md) for the restricted
range \(x_2<R\) can be evaluated by a new series through degree
\(29R/4\). Its full divisor diagonal and all square corrections
collapse to a sum over the odd divisors of the small height \(h\).
After the mask corrections, the [55, 59 and 53 band sums](proth_diffusion_minproject.md)
in this range use only the off-diagonal part. [Replay](proth_diffusion_telescope.py)

The new summation avoids listing the large shifted raw parities.
It still has at least \(R^2/32\) off-diagonal terms starting below
the target degree before any further combination. Here
\(R=2^{166096401}\) at prize size. The complementary range of
binary weights also remains open.

## The transformed sum

Take a power of two \(R\ge8\), \(M=2R^2=2^{m-4}\),
\(a\in\{1,3,5,7\}\) and \(0\le h\le29\). Denote the restricted
row by \(J_a^{<R}(h)\) as in the [kernel calculation](proth_diffusion_sumhigh.md).
Work over the binary field and put
\[
 {\cal A}_a=\{X>0:X\equiv\pm a\bmod32\},\qquad
 H_a(z)=\sum_{X\in{\cal A}_a}\frac{z^{(X-a)/2}}{1+z^X}.
\]
This has constant one. Use \(x\) as a positive odd divisor
in what follows, independently of the earlier tail weight \(x_2\).
Define \(c(x,X)\) as the **smallest integer**, possibly negative,
with
\[
             128Rc\equiv-X^2\bmod x,\qquad
             128Rc>x^2-X^2 .                                  \tag{1}
\]
One modular inverse and a floor give the answer. Set
\[
 O_a(z)=\frac1{H_a(z)}
 \sum_{\substack{X\in{\cal A}_a\\X<32R}}
 \sum_{\substack{0<x<32R\\x\ {\rm odd},\ x\ne X}}
 \frac{z^{(X-a)/2+c(x,X)}}{(1+z^X)(1+z^x)} .
\]
The exponents are nonnegative. For \(X=a\) we have
\(c\ge0\) since \(a^2<128R\). Otherwise
\(c>-X^2/(128R)>-X/4\) and \(X>2a\).

The result for positive heights is
\[
 \boxed{\displaystyle
 J_a^{<R}(h)=[z^{hR/4}]O_a(z)+
      \sum_{\substack{d\mid h\\d\equiv\pm a\bmod16}}1.}       \tag{2}
\]
At \(h=0\) replace the divisor sum by \([a\equiv3\bmod4]\).

## From opposite ends of the triangle to positive products

The kernel uses \(n>0,\ n\equiv R\bmod 2R,\ -n<j\le n\).
Let
\[
     u=n+j>0,\quad v=n-j\ge0,\quad
     B=32u-a,\quad C=32v+a.
\]
Then \(B,C>0,\ B+C=64R(2s+1)\) for some \(s\ge0\), and
\[
       BC=1024(n^2-j^2)+64aj-a^2.
\]
With \(X(Q,w)\) denoting the Lambert series of the theta kernel,
\(X(q^{64},q^{4a})=q^{4a}H_a(q^8)\) by expanding the odd multiples.
Consequently the reciprocal factor in the unnormalized kernel is
\(q^{-4Ra}/H_a(q^{8R})\). For an index \(l\ge0\) of \(1/H_a\)
the remaining raw representation count is at
\[
       N-BC,\qquad N=32hR^2+64Ra-128Rl .
\]
In fact \(q^{64(n^2-j^2)+4aj}\) is the original triangle
monomial, and the raw series \(S(q)\Theta(q^4,q^a)\) at degree
\(p\) counts positive odd/even representations of \(a^2+16p\).
This proves the sign of every shift, including the reciprocal.
The same calculation holds for \(a=7\) using its ordinary theta
series with leading degree \(-3\).

Positive output requires
\(BC<N\le928R^2+448R<1024R^2\).
Thus \(X=\min(B,C)<32R\), and \(Y=\max(B,C)=64R(2s+1)-X\).
Conversely every \(X\in{\cal A}_a\) below \(32R\) and \(s\ge0\)
gives the unique orientation \(B\equiv-a,\ C\equiv a\bmod32\)
and recovers one triangle term.

The positive integer \(m'=N-XY\) satisfies
\[
 m'=X^2+128Rc,\qquad
 c+\frac{X-a}{2}+sX+l=\frac{hR}{4}.                            \tag{3}
\]
In particular \(m'\equiv1\bmod4\). The positive odd/even representation
parity of \(m'\) is the number of divisor pairs \(xy=m'\), \(x<y\),
plus one if \(m'\) is a square with root \(3\bmod4\).
Indeed the integer two-square formula gives
\((\sum_{d\mid m'}\chi_4(d)-[m'\text{ square}])/2\).
Within a divisor pair both characters agree and hence each pair
contributes one modulo two. The middle divisor gives the stated
square correction.

Each smaller divisor \(x\) is odd and below \(32R\).
The possible \(c\) from (3) at fixed \(x,X\) are exactly
\(c(x,X)+tx\) for \(t\ge0\), by (1). Summing \(s,t\) gives the
two denominators in \(O_a\). The index \(l\) supplies \(1/H_a\).

If \(m'=w^2\), then \(w^2\equiv X^2\bmod128R\). Since \(w,X\)
are odd, one of \(w-X,w+X\) has valuation one. The other is
divisible by \(64R\). Both \(w\) and \(X\) lie strictly between
zero and \(32R\), forcing \(w=X\) and \(c=0\).

## The entire diagonal

At \(x=X\), condition (1) gives \(c=X\). Thus the diagonal and
the square corrections together contribute, before division by
\(H_a\),
\[
 \sum_{X\in{\cal A}_a}z^{(X-a)/2}
   \left(\frac{z^X}{(1+z^X)^2}
       +\frac{[X\equiv3\bmod4]}{1+z^X}\right)
   = zH_a'(z)+[a\equiv3\bmod4]H_a(z).                         \tag{4}
\]
Extending to all \(X\) has no effect through degree \(29R/4\)
since \(X\ge32R\) starts later. The equality uses odd \(X\) and
\([X\equiv3\bmod4]=(X-a)/2+[a\equiv3\bmod4]\) modulo two.

In fact for every odd \(1\le a<16\),
\[
             \frac{zH'_a(z)}{H_a(z)}
        =\sum_{\substack{d>0\\ d\equiv\pm a\bmod16}}
                            \frac{z^d}{1+z^d}.                \tag{5}
\]
To prove this, take \(t=\Delta(z)\) and the
[theta roots](proth_diffusion_highdigits.md) \(A_j=A_{j,a}\)
with \(A_2=1\) and \(A_j(A_j+A_{j-1})=t^{p_j}\),
\(p_j=2^{j-2}-1\). The Lambert identity gives
\(z^a H_a(z)^2=X(z^{16},z^a)=t A_5^2\).
Therefore
\[
        H_a=z^{-(a-1)/2}(t/z)^{1/2}A_5.
\]
The middle factor has only even exponents, since odd squares
are one modulo eight. Write \(D=z\,d/dz\), so \(Dt=t\).
Differentiating the root relation gives
\[
 \frac{DA_j}{A_j}+\frac{DA_{j-1}}{A_{j-1}}
        = b_j,\qquad b_j=1+A_j/A_{j-1}.
\]
Indeed \(p_j\) is odd. Put \(V=DH_a/H_a\).
The constant from the leading power of \(z\) drops out of \(V^2+V\).
Thus
\[
 V^2+V=\sum_{j=3}^5(b_j^2+b_j)
      =\sum_{j=3}^5\frac{t^{p_j}}{A_{j-1}^2}
      =t+t(A_3+1)^2+t(A_4+A_3)^2=tA_4^2.
\]
The right side of (5) also satisfies this equation since
\(g(w)=w/(1+w)\) obeys \(g^2+g=w/(1+w)^2\), and
\(X(z^8,z^a)=tA_4^2\) from the two residue classes modulo sixteen.
Both solutions have constant zero, so they agree.
At positive degree \(hR/4\) its odd divisors are precisely the
odd divisors of \(h\). Equations (4) and (5) prove (2).

## The three restricted masks

Use the raw height sets in the [compressed-mask calculation](proth_diffusion_minproject.md).
For **each** set the sum of the divisor corrections in (2)
is one. The 59-band relation adds
\(1+J_3^{<R}(1)+J_5^{<R}(1)\), whose constant one cancels it.
The 55- and 53-band relations instead add
\(J_1^{<R}(1)+J_5^{<R}(1)\), whose divisor correction also
cancels it. Hence form the following symmetric differences of
the original raw height sets and evaluate only the coefficients
of \(O_a\).

| Bands | Toggle \((a,h)\) |
|---|---|
| 59 | \((3,1),(5,1)\) |
| 55 or 53 | \((1,1),(5,1)\) |

The restrictions are compatible with those identities. Stripping
the first digit fixes \(x_2\). The
[profile bijection](proth_diffusion_fourmask.md) changes only
the second digit and likewise fixes \(x_2\). Its exceptional
paths and the prefix singletons have \(x_2=0\) or \(1\).
The low-profile identities use the same restricted raw rows.
The completely empty terms cancel in these odd-exponent masks.
For \(a\le7\) the second digit uses the branch preserving the
root order, so the two-digit theta truncation sums exactly the
paths with \(x_2<R\).

## Explicit cost and checks

For \(R\ge32\), take \(R\le X<2R\) in the two classes and any
positive odd \(x<R\). There are \(R/16\) choices of \(X\) and
\(R/2\) choices of \(x\). Since \(x<X\), (1) allows the least
nonnegative residue and gives \(c(x,X)<x\). Every such term
starts below \(2R\), within the \(h=29\) precision.
Their unordered pairs of denominator exponents are distinct.
Even allowing cancellation of identical summands across a whole
mask leaves at least \(R^2/64\) of them. Write the mask as one
coefficient at \(29R/4\), multiplying each lower height by
\(z^{(29-h)R/4}\). Use \(a=1,h=29\) above and take only
\(x\equiv\pm9,\pm11,\pm13,\pm15\bmod32\). This retains
\(R/4\) choices of \(x\) and prevents swapping the two
denominators in any of the four rows. \(X\) itself forces
\(a=1\), and the same pair at a lower height has a different
shift. This counts terms in the displayed expression and leaves
open any further summation identities.

The replay compares 4,096 coefficients of (5), 412 restricted
raw parities including height zero against the original theta
kernel, and all nine restricted mask parities against the
two-digit machines with direct \(D_x\) coefficients.

| \(R\) | 55-band direct hits | 59-band direct hits | 53-band direct hits |
|---:|---:|---:|---:|
| 8 | 6 | 5 | 5 |
| 16 | 26 | 22 | 14 |
| 32 | 77 | 88 | 25 |

Through \(h=29\) at \(a=1\) the explicit scan had 305, 1,213
and 4,787 off-diagonal terms respectively. The final replay
used 1.2608 internal CPU seconds, 1.42 seconds elapsed and
45,826,048 bytes peak resident memory on a low-priority thread.
GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_telescope.py
~~~
