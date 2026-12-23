# How far can signed combinations of heat times shorten the sum?

Write \(D=3n,\ T=\sqrt D\), with \(n=1+58(2^u s)^2\)
squarefree, \(u\ge1\) and \(s=1\bmod6\). For \(a>0\) define
\[
 F_a(x)=\frac{e^{-\pi a^2x^2}}{\pi x}
        +\operatorname{erfc}(\sqrt\pi x/a).
\]
For the odd character \(\chi(j)=(-D/j)\), the class number
\(h(-D)\) equals \(\sum_{j>0}\chi(j) F_a(j/T)\) at every
split time \(a^2\). Choose arbitrary positive times, possibly
depending on the input, and absolutely summable complex weights
with \(\sum c_a=1\).
Put \(F=\sum c_a F_a\).

* For \(T\ge200\) the actual discrete tail satisfies
  \(\sum_{j>T/8}|F(j/T)|>T/20\), with no bound on the weights.
* Use \(\chi(2)=-1\) to sum each entire doubling chain into its
  odd representative. Write \(G(x)=\sum_{v\ge0}(-1)^v F(2^v x)\).
  For a prime label, \(T\ge 65536,\ m=\lfloor T/768\rfloor\),
  and \(\sum |c_a|\le3^m\), one still has
  \[
     \boxed{\displaystyle
       \sum_{\substack{j>T/9\\(j,6n)=1}}|G(j/T)|
                 >\frac{T}{600(1+\log m)}.}
  \]
  This excludes every zero of the character. For general labels
  the same lower bound holds with \((j,6)=1\).

At the prize size \(T>2^{166096403}\), even a certificate that
the omitted absolute mass is below one would require enormous
cancellation. These bounds address shortening the kernel by
linear combinations of times. They allow other ways of summing
many terms at once or proving cancellation with the specific
character. [Replay](proth_cm58thermal.py)

## A discrete witness shared by all times

On odd \(D\)-periodic vectors let
\[
 (Sv)_j=\frac2T\sum_{k=1}^{(D-1)/2}v_k\sin(2\pi jk/D).
\]
One has \(S^2=I\) by orthogonality. For \(S\psi=\psi\),
Poisson summation on residue classes gives
\[
 \Theta(t)=\sum_{j>0}j\psi_j e^{-\pi t j^2/D}
          =t^{-3/2}\Theta(1/t).
\]
Indeed the Fourier transform of \(x e^{-\pi tx^2/D}\) is
\(-i\xi(D/t)^{3/2}e^{-\pi D\xi^2/t}\) at frequency \(\xi\),
and the positive finite transform of \(\psi\) is \(iT\psi\).
Integrating \(\Theta(t)/T\) on either side of \(a^2\) gives
\(\sum_j\psi_j F_a(j/T)\), independent of \(a\). The quadratic
Gauss sum gives \(S\chi=\chi\) and the class number formula
identifies the integral for \(\chi\).
For infinite mixtures the interchange follows by summation
by parts. An odd periodic vector has bounded partial sums, and
each \(F_a(j/T)\) decreases from at most \(1+T/\pi\).

Take \(L=\lfloor T/8\rfloor,\ R=\lfloor T/4\rfloor\) and
\(w=(R-L)/T\), so \(0.12\le w\le0.13\).
On the positive half of a period let \(g\) be the indicator
of \(L<j\le R\) and \(P\) projection onto \(1\le j\le L\).
Extend by oddness. Set
\[
      h=(I+PSP)^{-1}PSg,\qquad \psi=(I+S)(g-h).
\]
The inverse exists since the maximum row sum norm of \(PSP\)
is at most \(2L/T\le1/4\). Thus \(\|h\|_\infty\le8w/3\),
\(\|Sh\|_\infty\le2w/3\), and \(\|Sg\|_\infty\le2w\).
In particular
\[
    S\psi=\psi,\quad P\psi=0,\quad
    \|\psi\|_\infty\le1+8w/3<1.4 .
\]
For \(L<j\le T\) all the sines contributing to \(Sg\)
are nonnegative, so \(\psi_j\ge g_j-2w/3\).

The decreasing function \(F_1\) has
\[
 F_1(1/4)>1.5,\quad
 \sum_{j>L}F_1(j/T)<1.05T,\quad
 \sum_{j>T}F_1(j/T)<0.005T .
\]
For the first inequality use \(e^{-x}\ge1-x\) and
\(\operatorname{erfc}(x)\ge1-2x/\sqrt\pi\). For the next
bound integrate from \(1/9\le L/T\). The integral of the
first term is at most \(\log(9)/\pi+e^{-\pi}/(2\pi^2)\)
and the full complementary-error-function integral is \(1/\pi\).
For the last bound integrate \(2e^{-\pi x^2}/(\pi x)\) from
0.99 using \(\operatorname{erfc}(z)\le e^{-z^2}/(\sqrt\pi z)\).
Consequently
\[
 \sum_j\psi_j F(j/T)=\sum_j\psi_j F_1(j/T)
 > (1.5w-0.7w-0.01)T\ge0.086T.
\]
Since \(\psi\) vanishes on the initial segment and has norm
below 1.4 this proves the first bound.

## Folding the entire dyadic orbit

At fixed odd \(j\), the full chain contributes \(\chi(j)G(j/T)\).
Equivalently \(F(x)=G(x)+G(2x)\). This also covers using different
times on individual valuation layers. For example the odd part
of the character theta sum is \(\Theta(t)+2\Theta(4t)\).
Its integral is \(3/2\) of the original. Splitting at \(a^2\)
and normalizing therefore produces
\((2F_a+F_{2a})/3\) on the original grid. For a fixed valuation
\(v\) the odd layer is dilated by \(4^v\) and multiplied by
\((-2)^v\). The corresponding split uses \(2^v a,2^{v+1}a\)
with the same relative weights and overall integral multiplier
\((3/2)(-1/2)^v\). Absolutely summable mixtures of these
coefficients obey the same estimates.

The odd grid omits half the values, so the elementary identity
for \(F\) alone is insufficient. Put \(C=\sum |c_a|\).
For \(x\ge1/8\), on \(|z-x|\le x/4\) one has
\(\Re(z^2)\ge x^2/2\) and
\[
                         |G(z)|<9C .
\]
In fact the exponential terms for one time are bounded by
\(2/(\pi|z|)\le64/(3\pi)\). Pair the complementary error functions
at \(4^v z\) and \(2\cdot4^v z\). Each difference integrates
\((2z/a)e^{-\pi z^2 t^2/a^2}\) over \(4^v\le t\le2\cdot4^v\).
The intervals are disjoint, giving an absolute bound of
\(|z|/\sqrt{\Re(z^2)}\le5\sqrt2/4\) for the paired series.
These bounds also give analyticity and uniform control of
finite or absolutely summable time mixtures on the disk.

For each \(j>L\) interpolate \(G(j/T)\) from \(2m\) consecutive
indices in one class \(1\) or \(5\bmod6\) centered around \(j\).
These indices are within \(6m\) of \(j\), so exceed \(T/9\).
Use the value directly if the evaluation point is a node.
For prime \(n\), at most one multiple of \(n\) lies in the full
window since \(12m<n\). Thus one of the two classes always
avoids it.

In units of the node spacing, take nodes \(k=1-m,\ldots,m\)
and evaluation point \(0<\theta<1\). The Lagrange weights satisfy
\[
 |w_k|=\frac{\prod_{i=1-m}^m|\theta-i|}
               {|\theta-k|(m-1+k)!(m-k)!}
       \le\frac{\min(\theta,1-\theta)}{|\theta-k|}.
\]
Indeed the numerator is
\(\theta(m-\theta)\prod_{i=1}^{m-1}(i^2-\theta^2)
\le\theta m!(m-1)!\), and reflection gives the other bound.
Summing gives at most \(2H_m\) where \(H_m=\sum_{j=1}^m 1/j\).
For each fixed node class and each of the six possible residues
of \(j\), the interpolation shifts and weights are fixed. Summing
absolute interpolants over these progressions therefore costs
at most \(12H_m E\), with \(E\) the stated folded tail over both
node classes.

For the error, the contour interpolation formula on the disk
of radius \(x/4,\ x=j/T\), bounds the product of node-distance
ratios by
\[
 \left(\frac{6m}{j/4-6m}\right)^{2m}
        \le 3^{-2m}\left(\frac{L+1}{j}\right)^{2m}.
\]
Here \(24m\le T/32\le (L+1)/4\). The remaining contour factor
is at most \(9C\), so the summed error is at most
\(9C\,3^{-2m}(1+(L+1)/(2m-1))<600C\,3^{-2m}\).
Finally
\[
        T/20<\sum_{j>L}|F(j/T)|
            \le2\sum_{j>L}|G(j/T)|
            \le24H_m E+1200C\,3^{-2m}.
\]
For \(C\le3^m\) this gives \(E>T/(600H_m)\), as required.

## Signed cancellation experiment

For times \(a=1/2,1,2\), solve simultaneously for total weight
one and exact zeros at \(x=1/4,1/2\). The numerical coefficients
are approximately \(423.2312,-158.6657,-263.5655\). The
one-thread calculation built the discrete sine witness by
24 fixed-point steps and paired it with each time separately
and with the signed mixture through \(j\le16T\).

| \(D\) | Common witness sum divided by \(T\) | Absolute tail at \(a=1\) divided by \(T\) | Signed mixture absolute tail divided by \(T\) |
|---:|---:|---:|---:|
| 44,547 | 0.3270632176 | 0.6025921592 | 2.0601662438 |
| 178,179 | 0.3338599399 | 0.6063641404 | 2.0633384044 |

The four pairings agreed within \(10^{-10}\) on each grid.
Arb checked the constant inequalities and exact rational arithmetic
checked 25 interpolation stencils. The nice-19 M4 replay took
0.865824 internal CPU seconds, 2.53 elapsed and 34,144,256 peak
resident bytes. Pilots were additional. GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_cm58thermal.py
~~~
