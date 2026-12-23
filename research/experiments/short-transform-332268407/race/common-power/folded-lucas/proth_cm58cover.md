# Shared root covers by interval and homogeneous products

A single calculation with the product of 255 reduced labels gave
the exact CM and mod-16 answers on every label. It used blocked
factorials and two grids of rational arguments. Its measured cost
was 0.134869 CPU seconds, versus 0.000277 for direct base-three
Euler powers. [Replay](proth_cm58cover.py)

Write \(n_i=1+58(2^u s_i)^2\) with odd \(s_i\), \(u\ge3\).
For the [prize pool](proth_diffusion_fareypool.md) take
\(u=166\,096\,403,\ s_i=3073+6i,\ 0\le i<2^{26}\).
Let \(B=166\,096\,435,\ X=2^B>\sqrt{\max_i n_i}\).
The [CM test](proth_cm58octic.md) asks for roots of the first
two forms at \(b=1\), and the [mod-16 test](proth_cm58genus.md)
asks for a root of the third.
\[
 Z(a,b)=a^2-2b^2,\quad
 F(a,b)=a^8-396a^4b^4-4b^8,\quad
 C(a,b)=a^8+b^8 .
\]
Every \(p\mid n_i\) is odd and split in \(\mathbb Q(\sqrt{-58})\).
For the first pair the permitted primes are \(p=x^2+3712y^2\).
For the last they are \(p\equiv1\bmod16\). The roots at these
primes lift to every prime power.

## An exact pooled calculation

It suffices to test the prime factors up to \(X\). At most one
larger factor remains on any label, to exponent one. The mod-16
congruence then follows by taking the quotient modulo 16.
The [oriented ideal product](proth_cm58depth.md) gives the same
conclusion for the CM test by dividing \(1+2^us_i\sqrt{-58}\)
by the passing generators. A smaller test cutoff
\(\lfloor\sqrt{\max_i n_i}\rfloor\) also suffices.

Start with the product \(N\) of the supplied labels. For a positive
modulus \(m\), define
\[
 D(m,v)=\gcd(m,v^{\operatorname{bitlength}(m)}).
\]
This takes every prime dividing both \(m\) and \(v\) to its full
exponent in \(m\). Use modular powering. With initial integer cutoff
\(L\), start at \(m=D(N,L!)\), evaluating the factorial by the
[blocked algorithm](proth_eta_strassen.md). Repeat until \(m=1\).

* Put \(H=\lceil\sqrt L\rceil\), \(m'=D(m,H!)\), \(d=m/m'\).
  The primes in \(d\) lie in \((H,L]\).
* If \(d>1\), for each form \(P\) take
  \(g_P=D(d,\prod_{1\le a,b\le H}P(a,b))\).
  The rejected primary parts are \(d/\gcd(g_Z,g_F)\)
  and \(d/g_C\), respectively.
* Accumulate each rejection product across the disjoint bands.
  Continue at \(m',H\). A label passes an individual test
  exactly when it is coprime to that test's rejection product.

For any nonzero root \(t\bmod p\) with \(H<p\le H^2\),
the \(H+1\) distinct residues \(0,t,\ldots,Ht\) have a circular
gap at most \(p/(H+1)<H\). Hence \(bt=\pm a\bmod p\) for
\(1\le a,b\le H\). All three forms are even, so either sign
works. Conversely every denominator is a unit in this band.
The division into bands prevents false positives from pairs
where \(p\) divides both coordinates.

The \(F\) product is computed by building one polynomial
\[
                \prod_{b=1}^H(T^2-396b^4T-4b^8)
\]
and evaluating it at all \(a^4\). For \(Z\) and \(C\) use linear
factors at \(2b^2\) and \(-b^8\), respectively, with evaluation
points \(a^2\) and \(a^8\). These product trees and monic remainder
trees take quasilinear ring operations in \(H\). The largest
factorial uses the same scale of work as the largest grid. The
initial pooled modulus itself can be very large.

## How short can these covers be?

For a universal interval one may take \(b=1\) and \(1\le a\le X/2\)
by choosing the sign of the root. A rational grid uses side
\(\lceil\sqrt X\rceil<2^{83\,048\,218}\). The following lower
bounds apply to **universal covers of the permitted split primes**
through \(X\), even when each point can target many primes.

| Root product | Number of sampled pairs exceeds | Square-grid side exceeds |
|---|---:|---:|
| CM octic \(F\) | \(2^{165\,726\,408}\) | \(2^{82\,863\,204}\) |
| Mod-16 \(C\) | \(2^{166\,096\,400}\) | \(2^{83\,048\,200}\) |

Allow any nonzero integer pairs \(|a|,|b|\le X\). Neither octic
has a rational root, so each value is a nonzero integer with
\[
        \log |P(a,b)|\le\log(401 X^8)<(8B+9)\log2<2^{30}.
\]
If the product covers every required prime then the sum of the
natural logarithms of those primes cannot exceed the logarithm of
the absolute product. The same argument applies to ordinary
intervals, taking one sampled pair per integer.

For \(C\), the [explicit progression estimate](proth_cm58genus.md)
with 14 permitted classes among 112 split classes modulo 464 gives
\[
 \sum_{\substack{p\le X,\ p\ {\rm split}\\p\equiv1\bmod16}}\log p
      \ge (1-224/(840\log X))X/16>X/17.
\]
For \(F\), use the [finite ring-class estimate](proth_cm58depth.md)
at \(f=8\). The weighted sum
\(\sum_{d\le x}\Lambda_0(d)/d\) differs from \((\log x)/16\)
by at most 8,000. Put \(Y=2^{B-370\,000}\). Terms at higher
prime powers across the entire range total at most
\[
 2\sum_{m\ge2}\frac{\log m}{m(m-1)}
 \le4\left(\frac{\log2}{4}+\int_2^\infty\frac{\log t}{t^2}\,dt\right)<5.
\]
The linear prime terms in \((Y,X]\) therefore give
\[
 \sum_{\substack{Y<p\le X\\p=x^2+3712y^2}}\frac{2\log p}{p}
 \ge 370\,000(\log2)/16-16\,000-5>24 .
\]
Thus the log sum for these primes exceeds \(12Y\). Dividing both
log sums by \(2^{30}\) gives the table. A rectangular schedule of
\(r\) factors and \(s\) points covers at most \(rs\) pairs.
Consequently even if shapes may vary, explicitly listing factors
and points in such schedules still requires at least the indicated
square-root scale in total. A computation of the product that
bypasses these lists has a different cost.

These universal estimates allow a given prime to occur anywhere
in the tested range. The fixed pool might have a much smaller
set of actual divisors. There is also a separate, unconditional
size check for **positive certificates covering a prime label itself**.
Each actual \(n_i>2^{332\,192\,835}\). If it is prime and divides
a product of nonzero values of a given form, it divides one
individual value. Thus \(\max(|a|,|b|)\) must exceed
\(2^{41\,524\,103}\) for \(F\), \(2^{41\,524\,104}\) for \(C\)
and \(2^{166\,096\,417}\) for \(Z\), by the same size inequalities.
The pooled small-factor test avoids this requirement by treating a
large remaining prime via the known global congruence.

## Adaptive choices in the shared-unit model

This comparison uses the [independent per-prime units](proth_cm58genus.md).
For each split \(p\le X\) beyond the visible sieve, the model uses
an independent common multiplier modulo \(p\). A hit excludes that
label from winning. Grant the selector any information from all
prime masks through \(2^b\) for free, with \(b\ge 100\). At each
additional query, allow it to choose any nonzero integer of absolute
value below \(2^D\), \(D=8B+9\). Reveal all pooled masks for the
integer's prime divisors, in any grouping or by any gcd-support
calculation. This includes interval or grid points charged by their
individual integer values, regardless of any batching. The bound
also covers integers with deliberately chosen common factors and
arbitrary choices adapted to earlier mask answers.

With at most \(2^J\) such integers, the exposed primes above
\(2^b\) number at most \(D2^J/b\). Each takes at most \(2/2^b\)
out of the sum of \(2/p\) over hidden primes. With \(a=b\log2\)
and \(\delta=112/840\), the same progression estimate for all split
classes modulo 232 gives a lower bound for this remaining sum.
It is at least
\[
 \log(B/b)-\delta(1/a+3/(2a^2))-2D\,2^{J-b}/b .
\]
Fix the selector's coins and follow the transcript on which every
terminal proof fails. Condition on all queried masks along that
path. The unqueried masks are still independent by prime. Every
one of the at most twelve labels attempted on that path has
probability at most
\[
 z=(b/B)\exp\{\delta(1/a+3/(2a^2))+2D\,2^{J-b}/b\}
\]
of avoiding all hidden hits. Success requires such avoidance.
Using the same [twelve-label coupling](proth_cm58genus.md), the
conditional success probability is at most
\(1-(1-z)^{12}+528/(2^b-1)\) when \(z\le1\).
This bound holds for every transcript. It uses no terminal
acceptance coin beyond the required avoidance.

| \(J\) | Free exponent \(b\) | Upper probability in twelve attempts |
|---:|---:|---:|
| 100 | 131 | 0.000009569 |
| 200 | 231 | 0.000016793 |
| 9,322,244 | 9,322,275 | 0.499999995 |

This is a model for mask-only access. Information from actual
modular residues, choices using unseen masks, or a way to derive
the effect of very many integer values implicitly requires
separate analysis.

## Checks and cost

For \(3\le u\le5\), odd \(1\le s<256\) with \(3\nmid s\),
the aggregate modulus used 6,876 bits. The two nonempty bands
were \((16,249]\) and \((249,61\,657]\). Later independent
factorizations gave 352 distinct primes and four labels with
repeated factors. For every such prime compute polynomial gcds
with \(T^p-T\) and check the square root of 2 separately.
Both pooled decisions agreed on all 255 labels. Of these, 91
were prime, 93 passed the CM condition and 103 passed mod 16.
The base-three Euler power agreed with FLINT primality on this
sample. Its timing is a comparison on these small inputs.

On all split primes below \(2^{14}\), 53 passed CM and 107 the
mod-16 condition. Among the CM-passing primes, the largest
minimum positive integer root of \(F\) was 4,421 at \(p=14\,929\).
The largest minimum grid side for \(F\) was 81 at \(p=16\,369\).
For \(C\) the analogous maxima were 5,504 at \(p=13\,217\)
and 101 at \(p=15\,473\).

The one-thread nice-19 M4 replay used 0.236191 internal CPU
seconds, 0.33 elapsed seconds and 42,614,784 peak resident bytes.
Development and independent checks were additional. GPU and Colab
use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_cm58cover.py
~~~
