# Excluding every signed power of two as a divisor residue

Let \(p\ge5\) be odd, \(D=2^p,\ P=D-1\). For either odd input
\[
 \begin{array}{ll}
  N=A P^2+3P+1,&0<A<P/16,\quad A\ \text{odd},\\
  N=B P^2+1,&0<B<P/16,\quad B\ \text{even},
 \end{array}
\]
**every proper divisor greater than one** avoids the residues
\[
                    \pm2^i\bmod P,\qquad 0\le i<p .              \tag{1}
\]
For the first family the positive residues are excluded all the way
to \(A<P/2\). These divisor results hold even when \(P\) is composite.

The two constructions below use the known prime at \(p=136279841\).
The first gives \(2^{27}\) seven-grid labels and the second uses a
large power of two in \(N-1\). Primality of the individual candidates
is open. A separate [sparse cubic argument](#the-sparse-cubic-labels)
extends (1) to the two earlier trial survivors.

[Replay](grid_record_divisors.py) · [Linear family](grid_record_linear.md) ·
[GIMPS announcement](https://www.mersenne.org/primes/?press=M136279841)

## The divisor argument

Write \(N=H P^2+cP+1\), with \((H,c)=(A,3)\) or \((B,0)\).
Suppose a divisor has the residue \(\sigma2^i\) for
\(\sigma=\pm1\). Its cofactor has the reciprocal residue since
\(N=1\bmod P\).

At \(i=0\) both factors have residue \(\sigma\). Write them as
\(tP+\sigma,uP+\sigma\) with \(t,u\) positive even integers. For
some integer \(k\),
\[
             t+u=kP+\sigma c,\qquad tu=H-\sigma k.
\]
As \(t+u\ge4\), we have \(k\ge1\). But \(t+u\le tu\) would give
\(k(P-1)\le H+3<P-1\), impossible even for \(H<P/2\).

Otherwise interchange the factors if necessary to put
\(r=2^i<s=2^{p-i}\). Then \(rs=D,\ r\ge2,\ s\ge8\), and
\(s/r\) is even. Both factors are odd, so in
\[
                   N=(tP+\sigma r)(uP+\sigma s)
\]
the coefficients \(t,u\) are positive odd integers. Expanding with
\(rs=P+1\) gives
\[
    ts+ur=kP+\sigma(c-1),\qquad tu=H-\sigma k.                  \tag{2}
\]
Here \(k\ge1\) since \(ts+ur\ge10\). Put
\[
    h=(k-\sigma(c-1))/r,\qquad
    u=(kr-t)s/r-h.                                             \tag{3}
\]
The first equation of (2) gives integrality of \(h\), and the second
expression in (3) makes it odd. Since \(rh\ge-1\), we have
\(h\ge1\). In particular \(k\ge r-2\), so \(k\ge r/2\) by
\(k\ge1\) and \(r=2,4,8,\ldots\).

For \(H<P/16\), use \(t+u\le tu+1\le H+k+1\) in (2) to obtain
\[
 \frac{k}{s}\le\frac{H+1+2/s}{P-s}
   <\frac{P/16+5/4}{(P-1)/2}<\frac14 .
\]
Thus \(rh\le k+2<s/2\). Positivity of \(u\) forces \(kr-t\ge1\),
so (3) yields \(u>s/(2r)\). Put \(X=t/r,\ Y=u/s\). Both exceed
\(1/(2r)\), giving
\[
 \begin{aligned}
 k-\frac1{2r}&<X+Y=k-\frac{h}{s}\\
             &\le 2rXY+\frac1{2r}
              <\frac r8+\frac{2k}{s}+\frac1{2r}.
 \end{aligned}
\]
The middle inequality expands \((X-1/(2r))(Y-1/(2r))\ge0\), and
the last uses \(XY=(H-\sigma k)/D<1/16+k/D\). Consequently
\(3r/8\le k(1-2/s)<r/8+1/r\), impossible for \(r\ge2\).

For the extension \(c=3,\ \sigma=1,\ H<P/2\), (3) gives
\(k=2+rh\ge r+2\). Now \(t+u\le H-k+1\le H\), so (2) implies
\(k<s/2\). Again \(u>s/(2r)\), but this time \(XY<1/2\).
Thus \(r+1<X+Y\le2rXY+1/(2r)<r+1\).

## The sparse cubic labels

The signed exclusion (1) also holds for
\[
   N=64D^3-63(1+2jP)^2,\qquad |j|<2^b,\quad p\ge6b+320,         \tag{4}
\]
where \(b\ge0\) is an integer and \(p\) is odd. At \(p=136279841\)
this permits \(b=22713253\), including the
[two screened labels](grid_seven_record.md) \(j=-6,7\).
The small size of \(j\) relative to \(D\) replaces the previous
upper bound on \(H\).

Write
\[
 \begin{aligned}
 N&=(64D+L)P^2+(C+1)P+1,\\
 L&=128-252j^2,\qquad C=191-252j,\qquad
 E=C-L=63(2j-1)^2 .
 \end{aligned}
\]
Here \(|C|+1<2^{b+9}\) and \(E<2^{2b+8}\).
Again let the residue sign be \(\sigma\).
At \(0<i<p\), choose \(r<s\) as before and suppose
\(N=(tP+\sigma r)(uP+\sigma s)\) with \(t,u\) positive odd.
The first factor exceeds \(3tD/4\), and the second exceeds
\(3uD/8\), since \(r<\sqrt D,\ s\le D/2\). Thus \(tu<256D\).
The equations now give
\[
 \begin{aligned}
 ts+ur&=kP+\sigma C,& tu&=64D+L-\sigma k,\\
 h&=(k-\sigma C)/r,& z&=kr-t,&
 \Delta&=s/r,\qquad u=z\Delta-h .
 \end{aligned}                                                 \tag{5}
\]
Here \(k\ge1\) because \(s>|C|\). Both \(z\) and \(h\) are odd
integers, using that \(\Delta\) is even. Also
\[
       t=h r^2+\sigma Cr-z,\qquad
       (hu-64\Delta)r^2+\sigma(Cu+h)r-zu+E=0 .                 \tag{6}
\]

### Smaller residue \(r<2^{b+45}\)

Here \(\Delta>2^{4b+230}\) and \(s>2^{5b+275}\). If
\(u\ge\Delta/2\) then \(t<512r^2<2^{2b+99}\). Modulo the first
factor, \(tD=t-\sigma r\), so that factor divides
\[
             64(t-\sigma r)^3-63t(t-2\sigma jr)^2 .
\]
This integer is odd and its absolute value is below \(2^{6b+310}\),
strictly smaller than the first factor.

If \(u<\Delta/2\), the odd integer \(z\) is positive, since
\(h>-|C|/r>-\Delta\) and \(u=z\Delta-h>0\). Hence
\(h>\Delta/2\). Now
\[
       \frac{t}{r}+\frac{u}{s}=(r-1/s)h+\sigma C
                       >s/2-1/(2r)-|C|
\]
forces \(t>D/3\) since \(u/s<1/(2r)\). Thus \(u<768\).
Modulo the second factor, \((ru+\sigma)D=ru\), so that factor
divides
\[
          64(ru)^3-63(ru+\sigma)(ru+\sigma-2\sigma j)^2.
\]
This too is odd and has absolute value below \(2^{3b+180}\),
strictly smaller than the second factor.

### Larger residue \(r\ge2^{b+45}\)

Now \(h\ge1\) because it is odd and \(r>|C|\). Put
\(X=t/r,\ Y=u/s\) as before. From (5),
\[
         X+Y=(r-1/s)h+\sigma C>rh/2,\qquad XY<256.
\]
The smaller of \(X,Y\) is below \(1024/(rh)\). Thus either
\(th<1024\) or \(uh<1024\Delta\).

If \(th<1024\), eliminate \(u\) from (5) to obtain
\[
   \big((th-64)r^2+\sigma Ctr-t^2\big)\Delta
                         =th-E-\sigma rh .
\]
Since \(th\) is odd, the leading term has absolute value at least
\(r^2\Delta\). The other terms together have magnitude at most
\[
   (2^{b+19}r+2^{20})\Delta+2^{10}+2^{2b+8}+2^{10}r
                   <r^2\Delta .
\]

If \(uh<1024\Delta\), set \(m=\min(u,h)\) and \(J=hu-64\Delta\).
From \(u+h=z\Delta\) we have
\(1\le z\le(uh+1)/\Delta<1025\). The larger of \(u,h\) is
at least \(\Delta/2\), so \(m<2048\). The two odd integers
\(J\) and \(mz-64\) satisfy
\[
           J=(mz-64)\Delta-m^2,\qquad
           \Delta\le(1+m^2)|J|<2^{23}|J|.
\]
Since \(z\) is odd, \(z<1024\). Equation (6) would now give
\[
 |J|r^2\le (|C|+1)z\Delta r+z^2\Delta+E
       <2^{b+20}r\Delta+2^{2b+8}<|J|r^2 .
\]
This excludes the remaining positive indices.

### Residues \(1,-1\)

For \(i=0\) write the factors as \(tP+\sigma,uP+\sigma\) with
\(2\le t\le u\) both even. As above \(tu<256D\). We have
\(t+u=kP+\sigma(C+1)\), \(tu=64D+L-\sigma k\) for \(k\ge0\).
If \(k=0\), the sum is less than \(2^{b+9}\), but the product
exceeds \(63D\). Otherwise \(u>D/4\), so \(t<1024\). Substituting
\(tD=t-\sigma\) modulo the first factor shows it divides
\[
                  64(t-\sigma)^3-63t(t-2\sigma j)^2 .
\]
This has absolute value below \(2^{2b+40}\), so it would have to
vanish. Reduction modulo \(t\) forces \(t\mid64\) and reduction
modulo seven forces \(t=\sigma\bmod7\). The only possibilities
are \(\sigma=1,\ t=8,64\). The first term has 2-adic valuation six.
At \(t=8\) the second term either vanishes or has odd valuation,
and at \(t=64\) it is divisible by 256. Thus equality is impossible.

## Seven-grid labels near the edge

For \(p=136279841\), take \(T\) to be the largest positive odd
multiple of three below \(L=\sqrt{D/7}\). Use
\[
 \begin{aligned}
  1\le j\le2^{27},\qquad t&=T-6j,\qquad |x|=tP,\\
  A&=D+2-7t^2,\qquad
  N=2^{3p}-7x^2=A P^2+3P+1 .
 \end{aligned}
\]
Choose the sign of \(x\) giving \(x=1\bmod4\) as in the
[seven-grid rotation](grid_seven_rotation.md). In particular \(N=17\bmod24\).
The real square root defining \(T\) is used for the size bound.
An exact integer construction takes \(U=\lfloor\sqrt{\lfloor D/7\rfloor}\rfloor\)
and \(T=U-((U-3)\bmod6)\).

Set \(g=L-t\). Throughout this interval
\(6<g<6(2^{27}+1)<L/2\). Hence
\[
       16\sqrt D<A=2+7g(2L-g)<2^{32}\sqrt D<P/16 .
\]
For the lower bound use \(2L-g>3L/2\), and for the upper bound
\(2+12\sqrt7(2^{27}+1)<2^{32}\). Therefore
\[
             2^{5p/2+3}<N<2^{5p/2+33}.
\]
Every one of the 134,217,728 inputs has **102,560,801 to
102,560,810 digits**. The replay uses interval arithmetic for the
logarithms and checks the offset endpoints explicitly at \(p=89\),
where the same bounds already apply.

These inputs cannot be squares or cubes. If \(N=q^2\), then
\(q=\pm1\bmod P\) since \(P\) is prime, contrary to (1).
If \(N=q^3\), then \(1<q<P\) since \(A<P/16\). Now
\[
        (D-q)(D^2+Dq+q^2)=7P^2t^2.
\]
Since \(0<D-q<P\), the second factor is divisible by \(P^2\).
It is odd and lies strictly between \(P^2\) and \(3P^2\), using
\(q\le P-2\). This is impossible.

For the [linear construction](grid_record_linear.md) take
\(B=2^s(3j+2),\ s=59633129,\ 0\le j<2^{26}\).
Then \(B\) is even and \(16B<2^{s+32}<P\), so the same signed
divisor exclusion applies. In this case
\(N\ge2^{2p+s+1}(1-2^{-p})^2>10^{100000000}\).

## A polynomial certificate

Assume \(P\) prime and use any input covered by the signed exclusion
(1), including (4). A monic factor of
\(1+X+\cdots+X^{P-1}\) of any positive degree dividing \(2p\)
over \(\mathbf Z/N\) certifies primality. To verify a proposed monic
\(f\), check that
\(f(0),f(1)\) are units modulo \(N\) and
\[
                    X^{2^p}=X\bmod (N,f(X)).
\]
This uses \(p\) polynomial squarings. The unit checks make \(X\)
and \(X-1\) invertible in the quotient, so the test implies the
factor condition.

Indeed for a prime divisor \(q\mid N\), \(q\ne P\). Every root
modulo \(q\) in the algebraic closure has order \(P\). Its Frobenius
orbit has length \(\operatorname{ord}_P(q)\), so this length divides
\(\deg f\) and hence \(2p\). The \(2p\) elements \(\pm2^i\) in
(1) are distinct and exhaust the roots of \(x^{2p}=1\bmod P\),
since two has odd order \(p\). Thus \(q\) is in an excluded class,
forcing \(q=N\). Conversely for prime \(N\), the group of units
contains all \(P\)-th roots and a linear factor suffices.
Producing a factor efficiently at full size remains open.

## Checks

For odd \(p\) from 5 through 13 the replay enumerates every odd
input in the stated ranges, including the extended positive range.
It verifies 33,596 proper nonunit divisors on 3,064 inputs.
For (4), 2,742 proper nonunit divisors on the offsets \(-19\)
through 19 also avoided (1) for odd \(p=13,\ldots,23\), below the
proved range. At \(p=11,\ j=17\), the divisor \(2015=P-32\) shows
why some restriction matters. The two substitution remainders were
checked directly at \(p=389\).

At \(p=13,\ P=8191\) the two sample degree-26 factors are products of
\(X-w^i,\ 1\le i\le26\), with \(w=3^{(N-1)/P}\bmod N\).
They pass the polynomial check, and FLINT confirms primality.

| \(H\) | \(c\) | \(N\) | \(w\) |
|---:|---:|---:|---:|
| 22 | 0 | 1,476,034,583 | 759,174,180 |
| 7 | 3 | 469,671,941 | 450,935,333 |

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_record_divisors.py
~~~
