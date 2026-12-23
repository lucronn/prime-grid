# Short gaps between carry thresholds and centered Fejér moments

## Scope · 2026-12-19

Keep the [rounded-grid law and prime-pool assumption](prime_reflection_runs.md).
Consider a nonempty product of the original unscaled
[reflected parity signs](prime_reflection.md), each slot used at
most once at any one length. Write \(s\) for the multiplicity
of the greatest participating index \(d\). An odd \(s\) has
the uncancelled leading bit. The question here is how much
cancellation remains for **every even** \(2\le s\le D\).
The motivating application is transferring moments of extreme
Walsh coordinates to the actual label distribution.

Use positions \(I=[8192,8192+N)\) of the low word, in integer
indices. The shorter interval covers every \(d\) from
\(l-2^{24}\) through \(l-1\), \(l=83048426\). For full length
\(d=l-1\) the longer interval fits as well. The risk is for
one chosen interval, with the grid drawn before the uniform
anchor. Every exponent in the table applies to absolute
correlation against arbitrary bounded separated functions
on an extended carry rectangle after reindexing by one
participating label. The costs to transfer this to the true
anchor and to prime incidence are below.

| Maximum \(D\) | Cutoff for the mean kernel | Risk below | Exponent at \(N=66000000\) | Exponent at \(N=83000000\) |
| ---: | ---: | ---: | ---: | ---: |
| 64 | \(1.125/R\) | .0016 | 143,000 | 180,000 |
| 256 | \(1.25/R\) | .0043 | 101,900 | 128,000 |
| 512 | \(1.5/R\) | .0038 | 66,000 | 83,000 |

The three rows hold simultaneously outside probability
**.0097** for the same interval. These are paper bounds
conditional only on the stated size of the denominator
prime pool. There are no new prime labels, timings or
production measurements.

## Center the kernel before taking the moment

Let \(R\) be a positive integer from the scale menus below.
Use the normalized Fejér polynomial
\[
 f_R(v)=R^{-2}\left|\sum_{j=0}^{R-1}\mathrm e(jv)\right|^2,
 \qquad \mathrm e(v)=\exp(2\pi\mathrm i v),\qquad \mu=1/R .
\]
It lies in \([0,1]\). Its Fourier coefficients are nonnegative,
sum to one and have constant \(\mu\). Thus \(f_R-\mu\)
still has nonnegative Fourier coefficients with sum at most
one. Its constant vanishes.

Fix one signed difference of tags with \(h\) nonzero directions
and put \(\theta=\sum_j\pm b_j/r_j\) over those directions.
Use the ideal phases \(z_i=2^{k+2049-i}\theta\),
\(k=166096404\). The [rounded sampler estimate](prime_reflection_runs.md)
gives, for the nonzero harmonics used here,
\[
 |\mathbb E\,\mathrm e(F\theta)|\le\epsilon^h/D_0,\qquad
 \epsilon=\frac{1629000\cdot91700+1025\cdot2^{21}}{2^{94}},
 \qquad D_0=1-276\cdot2^{-94}.                              \tag{1}
\]
Indeed a nonzero sum of at most 96 signed frequency digits of
magnitude below 1024 times the indicated powers of two has
\(|F|+2^{103}<2^k\) and is divisible by
\(2^{k+2049-\max I}>2^{103}\). It cannot equal its centered
residue at any denominator prime. The divisor count per
residue, geometric-sum estimate through \(2^{73}\), and
conditioning on distinct primes in (1) therefore apply
without change. In particular
\(2^{44}\epsilon=151528880800/2^{50}<.000135\).

For the first two rows use stride \(b=16\) and \(R\le512\).
For the third use \(b=17\) and \(R\le1024\).
Split positions by their residue modulo \(b\). To bound
the \(p=4h=2r\) moment of the centered average, apply
Jensen with the actual sizes of the classes. A class has
at least \(m=\lfloor N/b\rfloor\) positions. In each
expansion of the centered moment every nonzero harmonic
costs (1), with total coefficient mass at most one.
The zero harmonics give **exactly the independent uniform
moment**. For a position used repeatedly, combine its
frequency digits first. The magnitude of the combined
digit is at most \(p(R-1)<2^b\). After removing a common
power of two the highest nonzero digit then outweighs
all lower digits in base \(2^b\). Zero total frequency
requires zero combined digit at every position, exactly
as for independent uniform phases. This argument includes
all repetitions.

For completeness, let \(Z=f_R(U)-\mu\) with \(U\) uniform
on the unit circle. Then \(\mathbb EZ=0,\ |Z|\le1\) and
\(\mathbb E|Z|^j\le\mu\) for \(j\ge2\), using \(f_R^2\le f_R\).
In the independent \(2r\)-th moment of the average, a
surviving tuple uses \(j\le r\) positions, each at least
twice. Choose two distinguished occurrences per position
and assign each leftover occurrence to any of the \(j\).
The resulting upper bound for this part is
\[
 T_j=\frac{(2r)!}{j!\,2^j(2r-2j)!}
                 j^{2r-2j}\mu^j m^{j-2r}.
\]
Here replacing a larger class size by \(m\) only enlarges
each term. Since
\[
 \frac{T_j}{T_r}\le
   \frac{(2r^3/(m\mu))^{r-j}}{(2r-2j)!},\qquad
 T_r=(2r-1)!!\,(\mu/m)^r\le(r\mu/m)^r,
\]
the sum is at most
\((r\mu/m)^r\exp(r\sqrt{2r/(m\mu)})\).
The last double-factorial bound is the arithmetic mean
bound on the product of the first \(r\) positive odd numbers.
For \(r\le48\) the exponential costs at most \(c^r\)
with \(c=1.13\) at \(b=16,\ m\ge4125000\), or
\(c=1.18\) at \(b=17,\ m\ge3882352\).

Markov's inequality at excess \(\eta/R\) gives
\[
 \Pr\left(\frac1N\sum_{i\in I}f_R(z_i)>(1+\eta)/R\right)
 \le (A_R h)^{2h}+B_R^h/D_0,\quad
 A_R=\frac{2cR}{m\eta^2},\qquad B_R=(R/\eta)^4\epsilon .     \tag{2}
\]

## Simultaneous scale menus and risk

For each \(s\) use the smallest menu value \(R\ge2s\).
Let \(v=R/R_{\max}\) separately in each row.

| \(D\) | Menu | \(\eta\) | \(A_R\) at most | \(B_R\) at most |
| ---: | --- | ---: | ---: | ---: |
| 64 | \(4,6,8,12,16,24,32,48,64,96,128\) | \(1/8\) | \(.0045v\) | \((.000135/16)v^4\) |
| 256 | powers of two from 4 through 512 | \(1/4\) | \(.0045v\) | \(.000135v^4\) |
| 512 | powers of two from 4 through 1024 | \(1/2\) | \(.0025v\) | \(.000135v^4\) |

There are at most \(48^h/(2h!)\) signed differences up to
an overall sign at size \(h\). The successive term ratio
after this multiplicity in the first part of (2) is
\[
 48A_R^2(h+1)(1+1/h)^{2h}
       \le48(.0045)^2\cdot24\,\mathrm e^2<.18
\]
where \(\mathrm e^2\) here means \(\exp(2)\). For the second
part the ratio is at most \(24B_R<.0036\). Thus the total
risk per scale is at most
\[
         \frac{24A_R^2}{.82}
          +\frac{24B_R}{.9964D_0}.                           \tag{3}
\]
Sum using \(\sum v^2\le4/3,\ \sum v^4\le16/15\) for a
dyadic menu. At \(D=64\) multiply those two bounds by
\(1+(3/4)^2\) and \(1+(3/4)^4\), respectively.
This gives the risks in the first table. The union is
over every signed difference and every menu scale, before
any tags or observations are selected.

## Charge the missing length in each gap

At the largest index \(d\) let \(E\) be the set of \(s\)
slots. Use the [reindexed rectangle](prime_reflection_pair.md)
and freeze all low-to-high carries. At the first differing
low pivot \(i\), with \(j=d-1-i\), the next high pivot
has mixed coefficient
\[
    \bigoplus_{e\in E} b_i(X,C'_e)
     \ \oplus\ \bigoplus_{e\in E} b_j(Y,D'_e)
     \ \oplus\ \text{parity of the multiplicity at }d-1 ,
\]
where each \(b\) is the shift bit XOR its incoming carry.
This coefficient is independent of the pivot bits themselves.

The \(s\) low thresholds at position \(i\) on the circle
are \(-C'_e/2^i\bmod1\). They are distinct. Indeed each
pairwise difference is within \(2^{1596-i}<2^{-6500}\)
of its ideal phase by exact rounding, and a nonzero ideal
phase is at distance at least \(2^{-2472}\) from zero.
For even \(s\) the low parity toggles at every threshold,
including zero. Each parity therefore has exactly \(s/2\)
gaps, even when some gaps are very short.

Set \(\delta=3/(4R)\). For circular distance \(\|v\|\)
the triangular deficit has the upper bound
\[
                  (\delta-\|v\|)_+\le\delta f_R(v).          \tag{4}
\]
To prove it take \(x=R\|v\|\le3/4\) and use
\(f_R(v)\ge(\sin(\pi x)/(\pi x))^2\), by continuity at zero.
On \([0,1/2]\) the sine quotient is at least
\(1-5x^2/3\). Squaring and subtracting \(1-4x/3\) gives
\(x(4/3-10x/3+25x^3/9)\), nonnegative by monotonicity of
the bracket and its value \(1/72\) at \(1/2\). For
\(x=1/2+y,\ 0\le y\le1/4\), use
\(\sin(\pi x)\ge1-5y^2\) and
\[
  (1-5y^2)^2\ge 5/6-10y^2-40y^3/3
                  =10x^2(1-4x/3).
\]
This proves (4) using \(\pi^2<10\).

For **each** low parity start by allowing length \(\delta\)
in each of its \(s/2\) gaps. A gap shorter than \(\delta\)
costs precisely its deficit, charged to the unordered pair
of its endpoints. A pair is charged at most once for a given
sign, also for \(s=2\). A short gap has length equal to the
circular distance. By the Lipschitz bound for the deficit,
using the ideal phase instead costs at most \(2^{-6500}\)
per pair. Passing to complete half-open guard bins of width
\(2^{-u}\) loses at most two bins per gap.
Thus either low parity can be forced by guard bins of total
probability at least
\[
 L_i=\frac{s\delta}2-
       \delta\sum_{\{e,f\}\subset E} f_R(z_{i,ef})
                 -\binom s2 2^{-6500}-s2^{-u},              \tag{5}
\]
where \(z_{i,ef}\) is the corresponding ideal phase.
In particular a near collision only costs the missing
length in its own gap. The same bound holds regardless of
which low parity is required by the high guard.

## Keeping the pivots disjoint

Write \(a=s/R\) in this section. Take
\(u=\lceil\log_2R\rceil+q\), with \(q=6\) for \(D=64\)
and \(q=7\) for the other two rows. On a good grid (5)
gives, since \(s-1<s\),
\[
 \frac1N\sum_i\max(0,L_i)
       \ \ge\ \frac{3a}{8}\big(1-(1+\eta)a\big)-a2^{-q}.
                                                               \tag{6}
\]
The slack from replacing \(s-1\) by \(s\) exceeds the
rounding error \(\binom s2 2^{-6500}\) in every row.
The right side is concave, so checking both endpoints
suffices.

| \(D\) | Range of \(a\) | Lower bound (6) | High guard success at least | \(u+1\) at most |
| ---: | --- | ---: | ---: | ---: |
| 64 | \([1/3,1/2]\) | \(7/96\) | \(127/128\) | 14 |
| 256 | \([1/4,1/2]\) | \(1/16\) | \(255/256\) | 17 |
| 512 | \([1/4,1/2]\) | \(11/256\) | \(255/256\) | 18 |

Select the residue class of \(i\bmod(u+1)\) with greatest
total \(\max(0,L_i)\). The \(u\) guard bits immediately
below each selected pivot and the pivot itself are disjoint
on both words. On the high side each nonzero shift can
spoil at most one bin containing a threshold in its interior.
So the high success probability is at least
\(1-(s-1)2^{-u}\). Fixing that guard determines which
low parity to force. The low and high guards use independent
bits and decisions at different selected positions are
independent on the extended rectangle.

Condition on the guards and all unretained bits. The rows
on the retained pivots are orthogonal by the first-differing
bit calculation. Each retained pivot contributes a factor
\(1/\sqrt2\) to the correlation bound. Averaging over the
guards gives a base-two exponent at least
\[
 .422\,N\,
 \frac{(\text{lower bound (6)})(\text{high success})}
      {\text{maximum }(u+1)}
\]
by \((1-1/\sqrt2)/\log2>.422\). These are the exponents
reported above. No stopping-time or independence assumption
across overlapping candidate guards is needed.

## Transfer to deterministic score polynomials

At one common length let \(v\) be the vector of the
\(t=2^{24}\) actual parity signs. For a real function \(B\)
of the signs let \(\overline B\) and \(\overline{|B|}\)
denote its means on a uniform independent sign cube.
Suppose its nonempty even Walsh terms have degree at most
\(D\). There is no restriction on the odd terms. The
coefficients can be chosen after the good grid is known.
For each real \(\alpha\), with \(a\) again the anchor,
\[
 \left|\mathbb E_a B(v(a))\mathrm e(\alpha a)
        -\overline B\,\mathbb E_a\mathrm e(\alpha a)\right|
 \le \overline{|B|}
       \left(2^{b_D+27+\lceil\log_2(D+1)\rceil-H}
                          +2^{-16000000}\right),             \tag{7}
\]
where \(H\) is the first table's correlation exponent and
\(b_D=1260,4510,8505\), respectively.

In fact every Walsh coefficient is bounded by
\(\overline{|B|}\). The number of nonempty even terms is at
most \(D(3t/D)^D<2^{b_D}\). The reindexing cost is \(2^{27}\)
for a general additive phase and at most \(D+1\) carry
intervals for each such term. For odd products use the
leading-bit exponent \((d+1)/2\) and count even the whole
\(2^t\) support, paying \(2^{27}(t+1)\) per term.
This gives (7), including \(\alpha=0\).

At \(d=l-1\) and \(B\ge0\) on the independent cube,
one gets for every slot \(e\)
\[
    \mathbb E_a B(v(a))\,{\bf1}_{N_e\ {\rm prime}}
       \le (1+2^{-2000})
                  \frac{12.59690}{z\log2}\ \overline B ,
 \qquad (D,z)=(64,88000),(256,60000),(512,36000).
\]
Apply (7) to every frequency of the
[Ramanujan square](prime_reflection.md), including zero.
Its constant is \(1/G\) and its nonconstant absolute
coefficient mass is below \(2^{2z+48}/G\).
The uniform-anchor average of each nonconstant phase
has magnitude at most \(2^{2z-n}\), with \(n=166096853\).
In all three rows
\(b_D+27+\lceil\log_2(D+1)\rceil-H+2z+48<-2001\).
The harmonic bound \(1/G\le12.59690/(z\log2)\) concludes
the estimate. Thus the transfer is relative to the fair
polynomial mean even for small tail probabilities. The
construction of polynomials covering the six largest
scores, the probability of too few exceedances and the
handling of ties require separate arguments.
