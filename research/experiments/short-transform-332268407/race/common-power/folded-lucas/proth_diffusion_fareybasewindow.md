# One rational reconstruction for a common center

Take \(A=29\cdot2^M,\ n_s=1+As^2\) on the
[quadratic labels](proth_diffusion_fareypool.md). The same center
\(C\) and half-width \(X\) apply to all labels, with
\(X<C<n_{\min}-X\). Seek every \(|e|\le X\) giving
\[
         \sqrt{n_s}\le g=\gcd(C+e,n_s)<n_s .
\]
For \(M=332\,192\,807,\ X=2^{55\,365\,470}\), **one continued
fraction across the pool** covers all hits with \(n_s/g\le
2^{138\,413\,670}\). A short-denominator center specified below
admits a complete check, including balanced factors, using only
arithmetic on its parameters. Every such interval has at most
one hit across the entire pool. [Replay](proth_diffusion_fareybasewindow.py)

In a reduced comparison 64 centers each served 128 labels.
The shared check took 0.471 ms, versus 49.942 ms for individual
rational reconstruction and 272.228 ms for the
[three-row lattice](proth_diffusion_fareyjump.md). These centers
had a certificate of complete coverage. At prize size three
planted tests recovered known factors and 4,096 randomly chosen
short-denominator centers gave zero hits. Productive center
selection remains open.

## Recover both the label and the offset

Write \(q=n_s/g,\ k=(C+e)/g,\ r=ks^2\). Then
\[
      0<k<q,\qquad \gcd(r,q)=1,\qquad
      q(C+e)=Ar+k .
\]
The numerator is coprime because \(k/q\) is reduced and
\(q\mid n_s\) implies \(\gcd(s,q)=1\).
All labels therefore use the same open interval
\[
                 \frac{C-X-1}A<\frac rq<\frac{C+X}A .
\]
Put \(W=2X+1,\ Q=\lfloor\sqrt{(A-1)/W}\rfloor\).
The gap between two distinct reduced fractions of denominators
at most \(Q\) is at least \(1/Q^2>W/A\). The closest fraction
to \((2C-1)/(2A)\) with denominator at most \(Q\) is the only
possibility in this range. Discard it if outside the interval.

For the resulting fraction take \(k=-Ar\bmod q\) with
\(0\le k<q\). Require \(q>1,\ k>0,\ \gcd(k,q)=1\), and require
\(r/k=s^2\) for a label in the pool. Then \(q\mid As^2+1\)
by cancelling \(k\). Recover
\[
                  g=n_s/q,\qquad e=kg-C .
\]
The strip and \(0<k/q<1\) imply \(-X-1<e<X+1\), and the
denominator bound gives \(q\le\sqrt{n_s}\). This proves both
directions. The calculation never factors a numerator or denominator.

## A complete certificate including long denominators

Every possible hit has \(q'\le Y=\lfloor\sqrt{n_{\max}}\rfloor\).
If **any** reduced fraction in the strip has \(qWY\le A\), no
different hit fraction is possible, by the gap \(1/(q q')\).
This works even when the exhibited fraction fails the label test.

At the target \(Y<2^{166\,096\,435}\), \(W<3X\), and
\[
 W(2^{138\,413\,670})^2<A,\qquad
 W\,2^{110\,730\,905}Y<A .
\]
Both follow from \(3\cdot2^3<29\) after cancelling powers
of two. Specify a center by
\[
 C=\lfloor Ar/q\rfloor+\delta,\qquad
 \gcd(r,q)=1,\quad q\le2^{110\,730\,905},\quad |\delta|<X .
\]
Retain the original restrictions on \(C\).
The supplied fraction lies strictly in the strip. Apply the
decoder using only \(A\bmod q=29\cdot2^M\bmod q\).
At a hit \(Ar\bmod q=q-k\), hence \(e=1-\delta\).
Neither \(A\) nor \(C\) needs expansion. The successful endpoint
is a multiple of the complementary divisor \(n_s/q\). Choosing
such a center still requires a denominator that divides a label.

## Limit of the fraction search

For \(M=7,\ s=31,37,\ldots,169,\ C=23\,594,\ X=4\), two
different labels hit the same window. At \(s=91\) the endpoint
23,591 has gcd 23,591 and denominator 1,303. At \(s=55\) the
endpoint 23,597 has gcd 3,371 and denominator 3,331. Both
exceed the short-denominator cutoff of 20.

Enumerating all fractions before testing the square label is
expensive even with the smaller bound \(L=\lfloor\sqrt{n_{\min}}\rfloor\).
At prize size \(A/L>2X+2\). Every reduced \(0<r/q<1\) through
\(q\le L\) lies in at least \(2X\) strips with integer
\(X<C<A-X\). Of \(L^2\) ordered pairs at most \(3L^2/4\)
are noncoprime, by
\(\sum_{d\ge2}d^{-2}<1/4+\int_2^\infty t^{-2}\,dt=3/4\).
Removing the coprime diagonal and halving leaves more than
\(L^2/8-1/2\) fractions. Thus the average number to examine
per center exceeds
\[
               (2X/A)(L^2/8-1/2)>2^{55\,365\,490},
\]
using \(s_{\min}=3073\). This is a limit on explicit fraction
enumeration. A joint divisibility or square-label test could
discard many fractions before that step.

## Checks and cost

At \(M=7,11,15,19\), compare with all 400,512 offsets across
random and planted windows on 48 labels starting at \(s=31\).
The reconstruction found all 47 short-denominator hits.
Another 170 were outside its partial guarantee.

The common-center timing used \(s=3073+6i,\ 0\le i<128\),
\(X=2^{\lfloor(M-9)/6\rfloor}\). For each exponent, plant
eight hits at small divisors and choose 24 further reduced
fractions with 24-bit denominators, all with a random shift
strictly inside the radius. The common certificate applied to
every center. Individual rational reconstruction approximated
\(C/n_s\) with the same denominator cutoff. Every method
recovered exactly the 16 planted hits across 8,192 windows.

| \(M\) | Generate centers, ms | Shared, ms | Individual fractions, ms | Individual LLL, ms |
|---:|---:|---:|---:|---:|
| 127 | 0.206 | 0.231 | 22.176 | 68.771 |
| 311 | 0.260 | 0.240 | 27.766 | 203.457 |

At the target take \(r=s^2,\delta=0\). The known denominators
47, 99,791,389 and 4,656,834,139 recovered labels 4, 22,909
and 6,681,758. The last two are from the
[previous denominator factors](proth_diffusion_fareyjumprows.md).
Increasing each planted \(s\) by six in the numerator gave no
hit. Randomly sampled square numerators and odd 192-bit denominators
were conditioned on coprimality. A separate computation used
\(s^2=-A^{-1}\bmod q\) when the inverse existed, since these
denominators exceed every label square. All 4,096 cases agreed
and took 0.08409 CPU seconds including generation and verification.

The final nice-19 one-thread M4 replay used 0.45619 internal CPU
seconds, 0.74 elapsed seconds and 42,844,160 peak resident bytes.
Earlier checks used additional CPU. GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_fareybasewindow.py
~~~
