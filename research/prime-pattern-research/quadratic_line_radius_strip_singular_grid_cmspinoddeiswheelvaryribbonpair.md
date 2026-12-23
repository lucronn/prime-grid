# Reading a reduced pair from one centered residue

## Test plan · 2026-12-19

In the [variable-height reduction](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonturn.md)
let \(w=c+d\xi\) and \(v=e+u\xi\) be a positively
oriented reduced basis, \(\xi^2=-6\). Use \(h=ce+6du\)
as the only scanned index. Can one recover the height
from the integer nearest to \(Th\), one square test
and a gcd? Seek exact bijectivity for the full word,
including both possible imaginary signs of the mixed
product, ramified primes, ties and composite labels.
Reject a single-valued rule if any real example has
multiple accepted heights. Quantify the loss if the
inverse has to skip labels with shared content. Price
searching all small indices using the actual row law.

Use every \(N=7\bmod24\) through 1,543 and the same
48 scaled and unscaled miniature affine positions
as the [first comparison](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonturn.py).
Enumerate the entire allowed interval for signed
\(h\). Generate admissible heights independently from
divisors of the gcd bounds. Check them against all
direct primitive height minima and the exact same
odd field moments. Include failed shared-content
cases, omitted signs, the ramified choices and an
attempt to count a mixed pair as one without checking
the reduced basis. Test the two large repeated-height
examples by direct construction as well. Treat only
the original label as free, charging index selection
and every inverse branch. No model fitting.

Before running, add an explicit same-sign collision
proposed by an independent researcher on paper.
Use \(N=21174223,\ h=13754,\ U=63289660,\ V=4151\).
Look for all inverse images and verify the two
proposed ones directly. Count disagreement from
keeping a single branch when the gcd intervals
differ beyond the primes two and three.

Also check the subsequent hand example \(N=178591\)
at \(h=2778,\ U=1173984,\ V=133\), with squarefree
\(N\). Test the proposed exact width
\(\gcd(h^2+6,6)\gcd(h^2+6,N,U,V)\) and the bound
on the number of positive-real allocations.

After the first replay add the independently proposed
case \(N=10151407,\ h=5452,\ U=17370766,\ V=-3087\)
to check whether every such shared choice cancels.

## A single signed index, with no unknown scale in the square test

Keep \(N=7\bmod24,\ R=\sqrt N,\ T=\sqrt{N+1/8}\).
The [previous bijection](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonturn.md)
chooses one of \(z=a\pm b\xi,\ a,b>0\) and a
shortest \(w=c+d\xi\) up to sign, taking
\(A+B\xi=z\bar w^2\) with \(B>0\).
Write \(F(w)=T|w|^2-\Re(z\bar w^2)\).
Extend \(w\) by \(v=e+u\xi\) with \(cu-de=1\).
Choose the translate of \(v\) by an integer multiple
of \(w\) which reduces their cross term. Set
\[
\begin{split}
   m&=|w|^2,\quad m'=|v|^2,\quad
   \bar w v=h+\xi,\quad H=h^2+6=mm',\\
   U+V\xi&=z\overline{wv},\qquad
   f=F(w),\quad g=Th-U,\quad f'=F(v).
\end{split}
\]
Then \(0<f<1,\ f<f',\ ff'=3/4+g^2,\ |2g|<f\).
The last reduction can never tie. Equality would
give \(2h=\pm m\) by irrationality of \(T\).
If \(m\) is even, primitivity forces \(c\) even,
\(d\) odd, hence \(m=2\bmod4\), while
\(h=ce+6du\) is even. For odd \(m\) equality
is already impossible. Thus the centered complement
is unique, and simultaneous negation of the basis
does not alter the data.

From \(m(T-R)\le f,\ m'(T-R)\le f'\) we obtain
\(\sqrt H\le\sqrt{ff'}/(T-R)<8(T+R)<16R+1\).
Consequently enumerate
\[
 \boxed{\quad |h|<16R+1,\qquad
      U=\operatorname{nearest}(Th),\qquad
      6V^2=N(h^2+6)-U^2 .\quad}                              \tag{1}
\]
Both signs of \(h,V\) are relevant. There is at
most one absolute \(V\) per index. No choice of
\(m\) enters (1). The main problem is evaluating
this signed square test and its weights jointly
over the interval.

## Exact inverse width

For each root in (1) compute
\[
   G_+=\gcd(H,U+hV),\qquad G_-=\gcd(H,U-hV),\qquad
   J=\gcd(H,N,U,V).
\]
Multiplying the mixed product by \(h+\xi\) and
\(h-\xi\) shows that
\[
      z\bar w^2=(U+V\xi)(h+\xi)/m',\quad
      z\bar v^2=(U+V\xi)(h-\xi)/m.
\]
Their imaginary parts require
\[
    L=H/G_+\mid m,\qquad m\mid G_-,\qquad
       \boxed{\displaystyle G_-/L=\gcd(H,6)J.}                \tag{2}
\]
For the last equality, \((U+hV)(U-hV)=H(N-V^2)\).
If \(p^k\parallel H\), let \(a_+,a_-\) be the two
valuations on the left, allowing infinity at zero.
Then \(a_++a_-\ge k\), proving \(L\mid G_-\).
For \(p>3\) one has
\[
\begin{split}
   &\min(k,a_+)+\min(k,a_-)-k\\
   &\qquad=\min(k,a_+,a_-,a_++a_--k)\\
   &\qquad=\min(k,\nu_p(U),\nu_p(V),\nu_p(N)).
\end{split}
\]
Indeed \(2h\) is a unit and one may replace \(N-V^2\)
by \(N\) in a minimum already involving \(\nu_p(V)\).
If \(p=2,3\) divides \(H\), then \(p\mid h\),
\(k=1,\ p\mid U\) and \(p\nmid N\), for a contribution
of one. This proves (2) without splitting any ideal.

For each divisor \(d_0\) of the width try \(m=Ld_0\).
Use planar reduction in \(x+hy=0\bmod m\) to get a
primitive shortest vector \(w\) of norm exactly \(m\),
discarding the allocation if this fails. As in the
first inverse, this basis vector is unique up to
unit sign, and \(v=w(h+\xi)/m\) is integral with
determinant one. Form
\[
                       z=(U+V\xi)wv/H.
\]
Require integral coordinates, positive real part
and \(B=\Im_\xi(z\bar w^2)>0\), where
\(\Im_\xi(x+y\xi)=y\). Require \(|2g|<f<f'\).
The [reduction criterion](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonturn.md)
then gives the unique shortest vector, with the
unique centered complement. Conversely the forward
basis passes every check. This gives an exact
bijection without presupposing \(m\), a root
orientation or a source point.

### At most one ramified choice at each divisor of J

The lattice for \(m\) is the ideal
\((m,\xi-h)\), containing exactly the norm-\(m\)
vector sought up to sign when it is principal.
Fix the part of \(d_0\) supported away from six.
The remaining allocations differ only by inserting
or removing the norm-two and norm-three ideals,
each nonprincipal since neither norm is represented.
Changing just one toggles the ideal class. Changing
both, including exchanging them, multiplies the
ideal by \((r\xi)\) for a nonzero rational \(r\),
since their product is \((\xi)\) and their squares
are \((2),(3)\). Hence the new \(w\) is \(r\xi w\)
up to sign and \(v\) becomes \(v/\overline{r\xi}\)
with the same sign. The reconstructed \(z\) changes
to \(-z\). Exactly one real sign is permitted.
There are therefore at most \(\tau(J)\) surviving
sources, even though up to \(4\tau(J)\) allocations
may need testing. The first count is an upper bound,
not an instruction to accept a divisor without checking.

## No extra width at a qualifying prime

Suppose \(N\) is prime and \(R\ge10000\). For a
surviving basis, \(J>1\) implies \(J=N\), so
\(N\mid U,V,H\). But
\[
        6V^2=6N-h^2/8+2hTg-g^2
                 \le 6N+|h|T<24N .
\]
It follows that \(V=0\). Since \(B=(U+hV)/m'>0\),
write \(U=Ns\) with \(1\le s\le17\), and
\(H=Ns^2,\ h>0\). We have \(m<N\) and \(m\mid H\),
so \(m\mid s^2\). The formulas now give
\[
 \begin{split}
      f&=m(T-h/s)\le(s^2/8+6)/T <43/R,\\
      |g|&=\frac{|N(s^2-48)-6|}{8(Th+Ns)}
                       \ge\frac{N-6}{280N}>\frac1{300}.
 \end{split}
\]
The first line uses \(T^2-h^2/s^2=1/8+6/s^2\).
The second uses \(s^2\ne48\) and \(|Th-Ns|<1/2\).
These contradict \(2|g|<f\). Thus on **every**
qualifying prime the owner from (1) has \(J=1\).
For that index the gcd and up to four planar
reductions suffice. This is an inverse from a
supplied index. It does not locate the index.

## Why the extra composite choices matter

A prime-researcher derived the width and prime
argument independently and supplied three
hand-constructed controls. The [integer replay](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonpair.py)
recovers the following for \(J=7\) in each case.

| \(N\) | \(h\) | \(U\) | \(V\) | Accepted heights \(m\) | Positive source points |
| ---: | ---: | ---: | ---: | ---: | --- |
| 21174223 | 13754 | 63289660 | 4151 | 22, 154 | (2093,1673), (1373,1793) |
| 178591 | 2778 | 1173984 | 133 | 15, 105 | (85,169), (229,145) |
| 10151407 | 5452 | 17370766 | −3087 | 55 | (2491,811) |

In the middle case \(178591=7\cdot31\cdot823\)
is squarefree. The two bases have first vectors
\(3-\xi,9+2\xi\), related by the factor \(1+\xi\).
The second vectors are \(556-185\xi,238+53\xi\).
The first mixed product is unchanged on replacing
the first vector by \((1+\xi)w\), the second by
\(v/(1-\xi)\), and the source by
\(z(1+\xi)/(1-\xi)\). In the last row the companion
has the wrong real sign. Even knowing that \(J>1\)
gives no universal parity rule for that mixed root.

The two full scans of the small and affine panels
agreed with every original shortest direction and
ordinary bit. Together they visited 391,743 signed
indices. The 5,796 mixed roots gave 13,244 allocation
checks and 194 accepted points. Six mixed roots on
the affine panel had multiple accepted heights.
There were 96 accepted negative \(V\)'s and six
negative \(h\)'s. Counting raw roots alone changed
62 of the 113 bits. Dropping \(J>1\) changed 19.
The complete inverse matched all 24 field sums.
Both earlier repeated-height examples also passed.

The [complement incidence estimate](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonpartner.md)
bounds the probability of any hit through
\(|h|\le2^{165745000}\) by \(2^{-39}\). It counts
the actual unscaled row, with all heights, source
signs and label data available. Even one complete
signed sweep exceeds the \(2^{74}\) idealized
operation allowance before checking (2). A useful
application of (1) needs a way to sum or locate
roots across the late portion of the interval.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonpair.py
~~~

Original and extended runs used .69 and .78 CPU
seconds, 1.55 wall seconds total and 51,363,840
bytes peak resident memory, one low-priority M4
core and Python 3.14.6. There was no production
test, cloud use or training.
