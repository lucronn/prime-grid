# Encoding one independent start by rescaling another

## Protocol · 2026-12-19

Give the algorithm **both starts and the entire stride**
in the [two-arm plan](quadratic_line_radius_strip_singular_homogeneous_margin.md).
At every level, find a homogeneous probe of the first arm
which reproduces the complete second arm. Determine when
it exists and measure the smallest multiplier. Allow any
shift after inspecting both inputs. Compare the two
orientations. Check the stronger obstruction when any
small square copy is allowed at any position.

* On coprime source inputs predict an exact representation
  at every level, with least \(g=\delta+mh\) given by
  one modular inverse. Predict probability below
  \(2^{-72}\) of any level in either direction with
  \(g<2^{-100}S\). For a square multiplier \(A<2^{140}\)
  use \(g<2^{-180}S\) and predict a union probability
  below \(2^{-82}\) on coprime sources. Use the
  independent full production draws. No prime density
  assumption. Check also multipliers with at most a
  tenth of the available bits set.
* Test the distribution of the multiplier using finite
  Fourier sums. Let the selected interval depend on
  the full first start and stride. An independent
  prime-researcher suggested summing the inner geometric
  series first, bounding a translated frequency grid
  and averaging the dyadic valuations exactly.
* At heights \(a=7,9\), then fresh \(11,13\), use
  \(D=2^a,\ m=15D,\ X=8m,\ J=4\), the two disjoint
  starts as above, strides \(ms\) with
  \(s=17,18,20,21,25,32,35,36\), and widths three
  and six. Test both orientations and all levels,
  including the exact label addresses, the shortest
  multiplier by exhaustive search and the missing
  inverse case. For \(A=1,25,49\) compare the reduced
  congruence with the raw equation. Check the grid
  estimates directly for moduli 2 to 64 with the
  length larger than the period in some cases. Include
  all shifts by an eighth of a grid cell. Require a
  counterexample to uniformity conditional on a fixed
  first start and stride. Use miniature integers only.

## What full knowledge of both inputs buys

Use the two disjoint starts \(N=C+mu,\ N'=C+mv\),
with \(u,v\) independent on adjacent intervals of
length \(J=2^{166098000}\), either orientation.
Let \(S=ms,\ s=T/m+b,\ 0\le b<2^{166097000}\),
\(D=2^{117510945},\ m=3DP_{25},\ H=58755471\),
and \(\delta=4^{H-j}\). Let \(N_*,N'_*\) be the
respective final labels at the designated widths.

If \((N,S)=1\), **at every level one homogeneous
probe of the source reproduces the other arm**.
Indeed the least positive rescaling is
\[
 \begin{split}
 h&=\delta(v-u)N^{-1}\bmod s,\quad 0\le h<s,\\
 g&=\delta+mh,\quad k=g/\delta,\quad
 t=(N'_* - k N_*)/(S/\delta).
 \end{split}
\]
It has \(g<S<2^{332192831}\), and \(\lambda=3P_{25}h\)
gives the valid offset \(c_0=(g-1-\lambda)/3\).
The equation for \(h\) makes \(t\) integral. The
[homogeneous labels](quadratic_line_radius_strip_singular_homogeneous.md)
are exactly \(N'_* -rS\) with the original weights
and precisely the second width. Conversely, reaching
any second-arm label requires \(gN=\delta N'\bmod S\),
hence \(g=\delta\bmod m\) and the stated congruence.
Arbitrary multiples of \(S\) can be added to \(g\)
if the size bound permits. Full access defeats a
restriction to predetermined shifts.

The actual input distribution restricts simplification.
Over the complete draws, allowing both directions and
every level, the following are unconditional bounds.

* The probability of **any** representation with
  \(g<2^{-100}S\) is below \(2^{-73}\), including
  possible nonunit sources.
* Even allowing any square copy \(A N'_i\) with
  \(1\le A<2^{140}\), the probability of such a
  representation on a coprime source with
  \(g<2^{-180}S\) is below \(2^{-83}\).
* A \(g<2^{332192831}\) with at most a tenth of its
  available bits set works for any of those square
  copies with probability below \(2^{-9900000}\).
  This last bound includes nonunit sources.

The square range covers even a further square
multiple after the common-square reduction. Indeed
if the reduced row has fewer than \(2^{67}\)
positions and contains \(B N'_i\) for square \(B\),
then its step \(S/d_0\) on a coprime source implies
\(B d_0<3\cdot2^{67}\) since \(N'_i>X,\ S<3X\).
With \(c\le d_0\) the kernel of \(d_0=(k,S)\),
the raw square multiplier is \(A=Bd_0 c<2^{140}\).

### Distribution of the multiplier

A necessary congruence for hitting \(A N'_i\) is
\[
 gN=\delta A N'\bmod S,\quad g=\delta A+mh,\quad
 hN=\delta A(v-u)\bmod s .
\]
Here \(0<\delta A<m\), so \(h\ge0\). Put
\(d=(s,\delta A),\ w=s/d,\ b'=\delta A/d\).
For a coprime source, or just an odd source when
\(A=1\), one has \(d\mid h\). With \(h=dz\) the
condition becomes
\[
             z(C+mu)=b'(v-u)\bmod w,\qquad (b',w)=1 .
\]
For \(g<\eta S\) only \(0\le z<\lceil\eta w\rceil\)
need be tested. The following argument even allows
an interval \(I_u\) of residues chosen using the
entire source and stride. The intervals are fixed
before the independent target start is drawn.

For fixed stride let \(R\) be the expected number
of solutions in \(I_u\), weighting each source by
a real \(a_u\) of modulus at most one, for instance
the coprimality indicator. Put \(L=1+\log w\).
Then
\[
 \left|R-\frac{1}{J}\sum_u a_u\frac{|I_u|}{w}\right|
 \le 3L^2\left(\frac{w}{J^2}
                   +\frac{(m,w)\tau(w)}J\right).
\]
To prove this expand congruence by additive characters.
Zero frequency gives the displayed main term. At
frequency \(0<r<w\) the sum over \(v\) is a length
\(J\) geometric kernel \(K_J(rb'/w)\) up to phase.
In the \(u,z\) sum, take the absolute value after
summing over \(z\). The bound for each interval is
\(\min(w,1/(2\|r(C+mu)/w\|))\), with the value
\(w\) at zero. Write \(g_r=(rm,w)\). The arguments
are on a shifted grid of size \(w/g_r\) with
multiplicity at most \(1+Jg_r/w\). For any grid
of size \(l\), remove the closest point to zero.
The \(i\)-th remaining distance is at least
\(i/(2l)\). Thus the full bound is at most
\[
       (1+Jg_r/w)(w+2(w/g_r)L)\le3L(w+Jg_r).
\]

For every divisor \(e\mid w\), since \(b'\) is a unit,
\[
 \frac1w\sum_{0<r<w,\ e\mid r}|K_J(rb'/w)|\le L/e
\]
by the same harmonic sum on the unshifted grid
with zero excluded. Using
\(g_r\le(m,w)\sum_{e\mid(r,w)}e\) proves the claim.
The estimate permits \(J>w\) and is trivial at \(w=1\).
A prime-researcher independently reviewed the modular
equation and supplied the translated-grid improvement.

### Numerical margins and a separate counting proof

The [wheel bounds](quadratic_line_radius_strip_ternary_line.md)
give \(2^{166107700}<s<2^{166397250}\).
For primes at least 256 one has
\(e+1\le 2^e\le p^{e/8}\). For smaller primes
write \(e=8h+t,\ 0\le t<8\), and use
\(e+1\le8(h+1)\le8p^{e/8}\). Hence
\(\tau(w)\le2^{765} w^{1/8}\).
For a uniform stride on this exact interval
\[
       \mathbb E(2^{\min(v_2(s),a)})=1+a/2<2^{27}
        \qquad(a=117510945).
\]
The draw spans a whole number of periods modulo
\(2^a\). Thus \(\mathbb E(m,w)\le3P_{25}2^{27}\)
where the parentheses inside the expectation denote
gcd, and \(\mathbb E(1/w)\le2^{140+27-166107700}\).
The averaged grid error is at most \(2^{-96723329}\).
Counting solutions therefore bounds the probability
per case by \(\eta+2^{-96000000}\), including the
rounding of the interval. There are \(2(H+1)\)
oriented levels and fewer than \(2^{70}\) positive
squares under the stated cap. Since
\(2(H+1)\cdot1025<2^{27}\cdot1024\), the first two
probability bounds follow. These are probabilities
of the indicated joint events on the full draw.

For sparse \(g\), fix the source and stride. The
necessary congruence forces any two possible
destination indices to differ by a multiple of
\(w\), including when \(N\) is a nonunit. Each
choice costs at most \(1/J+1/w\) in probability.
The number of \(U\)-bit strings of weight at most
\(U/10\) is at most \(2^{.47U}\), by evaluating
\((1+x)^U\) at \(x=1/9\) and using
\(10^{100}<2^{47}9^{90}\). The full union bound is
below \(2^{-9967271}\) up to outward rounding.
This proof only needs the cardinality of the list
given the source and stride. A sparse list encoded
by some other rule has the same restriction.

## Verification and limits

The [replay](quadratic_line_radius_strip_singular_homogeneous_alias.py)
checks integer identities and the large-exponent bounds.
It also uses small floating-point trigonometric sums
to stress the kernel estimate.

| Heights | Reduced congruences | Exact aliases | Labels | Fixed sources with incomplete support | No solution |
| --- | ---: | ---: | ---: | ---: | ---: |
| 7, 9 | 5,232 | 1,720 | 7,848 | 406 | 72 |
| 11, 13 | 8,272 | 2,728 | 12,264 | 626 | 88 |

The initial run demanded both missing and multiple
solutions in each unmodified nonunit sample. Only
missing solutions occurred. For a separate multiple
solution control shift both starts by the same
least nonnegative number of steps \(m\) putting
the first at zero modulo seven. At \(s=35\)
and index difference seven, all four heights have
multiple solutions. All 2,520 translated-grid tests
passed, with maximum ratio .580864 to the bound.
The exact dyadic means were checked through depth 11.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_homogeneous_alias.py
~~~

The initial check, corrected control and final
rounding check used .22 M4 CPU seconds and .25
summed wall seconds with 18,186,240 bytes peak RSS.
No production powers were constructed.

The alias costs a modular inverse and address
arithmetic on large inputs and leaves the same
destination coefficient to compute. A large \(g\)
can cancel against its shift, so its size gives
no operation-count lower bound. Nor does the result
restrict directly choosing both endpoints, sharing
their underlying series, or changing the sampling
law and recalculating its prime yield.
