# Can the first cube-root lift be read from the grid?

On the [75-million wheel](grid_eisenstein_wheel.md), a prime candidate
has a known primitive cube root of unity \(\omega\). The preceding
powering checkpoint would be a cube root of \(\omega\), hence a
primitive ninth root. For **every** prime candidate and every integer
\(0\le t\le70\,490\,349\), the following two formulas fail to give
a primitive ninth root.

* \(3^t\alpha/\beta\) with \(|\alpha|,|\beta|\le2^{18\,123\,800}\).
* \((A3^t+B)/(C3^t+D)\) with each coefficient of magnitude at most
  \(2^{190\,000}\).

The coefficients can depend on the candidate and belong to the
Eisenstein integers. Bounds apply after clearing any common denominators.
The second bound permits the wheel's entire 189,091-bit lcm as a
coefficient. These tests cover explicit formulas for the first lift
in a proposed tower. Implicit computations and more general expressions
remain open.

Two additional composite positions from the 150-million survivor
list admit no primitive ninth-root lift at all. Their divisors are
150,000,001 and 150,000,943.

[Replay](grid_eisenstein_ninth.py) · [Earlier checkpoints](grid_eisenstein_early.md) · [Trial records](grid_eisenstein_150m.md)

## The coordinate substitution

Here A through D in a fractional expression denote local coefficients.
Use the fixed wheel parameters
\[
 U=3^m,\quad m=70490349,\quad Z=UK,\quad
 N=1+Z(Z+1)a^2/d,\quad d=rs=(a^2+3b^2)/4.
\]
Take \(\omega^2+\omega+1=0\), \(\gamma=(a+b(1+2\omega))/2\),
and use the embedding modulo a prime N determined by
\(1+2\omega=-a(1+2Z)/b\). In particular \(\gamma=-aZ\bmod N\).
A ninth root in this field must cube to \(\eta=\omega\) or
\(\eta=\omega^2\). The [base-two selector](grid_eisenstein_monomial.md#why-one-power-works)
uses the first orientation with the appropriate sign of b.

An Eisenstein integer vanishing in this embedding has norm divisible
by N. If its magnitude is below \(\sqrt N\), it must therefore vanish
as an algebraic integer. Write
\[
 u=\log_2 U,\quad h=\log_2 K,\quad
 111724559<u<111724560,\quad 54371860<h<54371861.
\]
The replay checks these intervals by directed logarithms. We have
\(|\gamma|=\sqrt d<2^{16}\), \(a<2^{17}\), and
\(\log_2\sqrt N>u+h-16>166096403\).

Neither value of \(\eta\) is a cube in \(\mathbb Q(\omega)\).
A primitive ninth root has degree six over the rationals.
Consequently a fraction \(\alpha/\beta\) giving the lift would require
\[
 \sqrt N\le|\alpha^3-\eta\beta^3|
 \le 2\max(|\alpha|,|\beta|)^3 .
\]
This forces log-height above 55,365,467.93 using the unrounded
intervals. In particular a ratio of linear forms in K fails if the
sum of absolute coefficients in each form is at most \(2^{993606}\).
For linear forms in U the corresponding bound is \(2^{993589}\),
by substituting \(U=-\gamma/(aK)\) and clearing \(aK\).

## Monomials with a free power of three

Let \(t<m\) and write \(3t=km+j\) with \(0\le k\le2,\ 0\le j<m\).
A lift \(3^t\alpha/\beta\) makes the following integer vanish modulo N.
\[
 3^j(-\gamma)^k\alpha^3-\eta(aK)^k\beta^3 .
\]
For \(t=m\), use \(t=m-1\) and absorb a factor 3 into \(\alpha\).
With the stated coefficient bound the log-magnitude of a nonzero
difference is below
\[
 1+3(18123800+2)+\max(u+32,2(h+17))<166095999.
\]
An exact equality is impossible. For \(k=1,2\) compare valuations at
the two conjugate primes over r. The valuations of \(\gamma\) differ
by one because its norm is the squarefree integer rs. Rational integers
have equal valuations at these two primes. The two sides would have
valuation differences congruent to \(\pm k\) and 0 modulo 3.
For \(k=0\) the valuation above 3 would require \(3\mid j\), because
3 has valuation two. This would make \(\eta\) a cube.

Taking reciprocals handles \(3^{-t}\). The congruence
\(3^tK=-\gamma/(a3^{m-t})\bmod N\) also handles an additional factor K,
allowing 17 bits for the coordinate multipliers.

## Fractional expressions across the entire exponent interval

Write \(x=3^t,\ v=\log_2 x\). Expand
\[
 P(x)=(Ax+B)^3-\eta(Cx+D)^3=\sum_{i=0}^3 c_i x^i.
\]
Every \(|c_i|<2^L\) with \(L=570003\). A constant ratio fails by
the height bound. Thus assume \(AD\ne BC\), so \(c_0,c_3\ne0\).
If \(c_1=c_2=0\), then \(AB^2=\eta CD^2,\ A^2B=\eta C^2D\).
When all four entries are nonzero these imply \(AD=BC\).
With a zero entry the only remaining choices are a monomial or its
reciprocal, already excluded.

If \(v\le55000000\), apply the height bound directly. If
\(u-v\le600000\), substitute \(x=-\gamma/(aK3^{m-t})\).
After clearing denominators either case gives log-height below
\(190001+\max(55000000,h+17+600000)\). It remains to handle the
interior range.

### Interior with \(v\le3u/4\)

Put \(j=\max(0,m-2t)\) and \(w=j\log_2 3\).
The candidate equation \(P(x)=0\bmod N\), multiplied by \(aK3^j\),
gives the following equality in the Eisenstein integers.
\[
 aK3^j(c_0+c_1x)-\gamma 3^{j+2t-m}(c_2+c_3x)=0.
\]
Indeed the log-magnitude of a nonzero left side is below
\(L+2+\max(h+17+3u/4,16+5u/4)<140225721\), since
\(v+w\le3u/4\) and \(w+3v-u\le5u/4\).
Both \(aK\) and \(\gamma\) are units modulo every power of 3.

If \(v\ge3u/5\), reduction modulo \(3^{2t-m}\) forces \(c_0=0\)
because \(2v-u\ge u/5>L\). For \(v<3u/5\), any nonzero \(c_1\)
would give a term larger than four times each other term. The ratios
of the other magnitudes to it are bounded by \(2^{L-v}\) for
\(c_0\) and \(2^{L+16-h+u/5}\) for \(c_2,c_3\).
Thus \(c_1=0\).

If \(w\ge L\), reduce modulo \(3^j\) to obtain \(c_2=0\).
Otherwise \(3v-u>u/2-3L/2\), so the \(c_3\) term dominates both
remaining terms. Indeed \(u/2>5L/2+h+19\) and \(v>L+18\).
This leaves no exact equality.

### Interior with \(v>3u/4\)

Use \(\gamma/x=-aK3^{m-t}\bmod N\). Multiplication by
\(\gamma^2/x^2\) gives
\[
 (aK)^2 3^{2(m-t)}c_0-aK\gamma 3^{m-t}c_1+
 \gamma^2(c_2+c_3x)=0.
\]
This too must hold exactly, by the bound
\(L+2+\max(2(h+17+u/4),32+u)<165176041\).
First reduce modulo \(3^{m-t}\) to force \(c_2=0\). Divide by that
power, then reduce again to force \(c_1=0\). Here
\(t\ge2(m-t)\) and \(u-v>600000>L\). The monomial argument
finishes the proof.

## Composite witnesses and controls

A prime divisor \(q\equiv4,7\bmod9\) has \(3\mid q-1\) but
\(9\nmid q-1\). A primitive cube root modulo q therefore has no
cube root there. The pinned 150-million trial file contains
265,214, 264,847 and 265,408 records at residues 1, 4 and 7 modulo
9, respectively. The latter two classes cover **523,709 distinct
positions** among the 780,641 excluded positions.

| a | b | r | s | q | q mod 9 | Z mod q |
|---:|---:|---:|---:|---:|---:|---:|
| 4,145 | 48,103 | 29,641 | 58,693 | 150,000,001 | 7 | 10,504,953 |
| 10,721 | 5,527 | 2,659 | 19,423 | 150,000,943 | 4 | 126,117,295 |

These two positions are absent from the original trial file.
The replay rebuilds K and checks its digest, verifies the primes
by trial division, checks the coordinate identities and confirms
\(d+a^2Z(Z+1)=0\bmod q\) for each row. These are individual
witnesses beyond the 150-million cutoff.

On the smaller grid with \(m=176,\ K=185910725^2\cdot4819\), the
two prime labels at \(a=1,11\) for \(d=91\) have genuine ninth roots
\(2^{(N-1)/9}\). The replay verifies these by cubing and checks both
shifted equations against direct reduction in 2,832 cases, covering
both orientations and every t in that grid.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_eisenstein_ninth.py
~~~
