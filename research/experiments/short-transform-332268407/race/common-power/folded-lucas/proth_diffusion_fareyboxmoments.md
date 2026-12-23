# Moment and character tests for collisions in the six-coordinate box

Use the [sextic window](proth_diffusion_fareywindowbox.md)
\[
 Y=2^{55\,365\,467},\quad D=928s^2,\quad n=1+DY^6,\quad
 E=2^{49\,365\,167},\quad L=2^{1\,000\,000},
\]
\[
 \mathcal B=\{e+\textstyle\sum_{i=1}^5 c_i Y^i:
                   0\le e\le E,\ 0\le c_i<L\}.
\]
All \(H=(E+1)L^5\) elements are distinct and below \(n\).
A collision means two distinct elements sharing a residue at some
prime divisor of \(n\). Their difference has a proper gcd with \(n\).

Two ways of reusing a small set of measurements face different
limits. For the full box, the exact translated gcd profile has
almost all Fourier frequencies at every unresolved composite.
For arbitrary subsets, even deciding whether a collision exists
can require exponentially many bits of additive measurements.
The latter applies to exact consecutive moments of the difference
distribution. Computing a single scalar on the fixed full box
by some other arithmetic identity remains open.
[Small replay](proth_diffusion_fareyboxmoments.py)

## Exact Fourier spectrum of the full box

On \(\mathbb Z/n\) define
\[
 K(t)=\gcd(n,t)-1-(n-1)[t=0\bmod n],\qquad
 F(t)=\sum_{x,y\in\mathcal B}K(t+x-y).
\]
Then \(F(0)>0\) exactly when a collision exists. Use the
unnormalized Fourier transform. Expanding the gcd as a sum
of Euler totients gives
\[
 \widehat K(k)=
   \sum_{\substack{d\mid n,\ d>1\\ n/d\mid k}}
                \frac nd\varphi(d)-(n-1).
\]
At a prime \(n\) this vanishes everywhere. For a composite
[survivor](proth_diffusion_fareyjumprows.md) the least prime
factor exceeds \(B=2^{24}\), and the number \(\omega\) of
distinct prime factors is at most
\(\lfloor332\,192\,870/24\rfloor=13\,841\,369<B\).
In increasing order these primes are at least \(B+j\) for
\(1\le j\le\omega\). Consequently
\[
 \frac{\varphi(n)}n\ge\prod_{j=1}^{\omega}
          \frac{B+j-1}{B+j}=\frac{B}{B+\omega}>\frac12 .
\]
At any unit frequency \(\widehat K(k)=\varphi(n)-n+1<0\).
Thus computing even one such multiplier gives the exact totient.
If \(p\mid\gcd(n,k)\) is prime, terms \(d=n,n/p\) together
contribute at least \(2\varphi(n)\), so the multiplier is positive.

Now \(\widehat F(k)=\widehat K(k)|\widehat{\mathbf1_{\mathcal B}}(k)|^2\).
The box transform is the product of six geometric sums of lengths
\(E+1,L,\ldots,L\). All strides are units modulo \(n\).
At nonzero frequency the character has odd order, so the product
vanishes exactly when that order divides \(E+1\). There are
\(\gcd(n,E+1)-1\) such frequencies. Therefore at every unresolved
composite the number of characters in the full expansion, equivalently
the rank of the cyclic translates, is
\[
                     n-\gcd(n,E+1)+1.
\]
Any shortfall from \(n\) gives a proper divisor via \(\gcd(n,E+1)\).
This calculation concerns representing the profile at all shifts.

There is also an obstacle to taking values of an additive character
in \((\mathbb Z/n)^\times\). Its generator \(u\) satisfies \(u^n=1\).
At the least prime \(p\mid n\), \(\gcd(n,p-1)=1\), so \(u=1\bmod p\).
Every nontrivial such character therefore gives a proper divisor
immediately by \(\gcd(u-1,n)\).

## Binary decisions for arbitrary subsets

Fix an unresolved composite with least prime factor \(p\).
Consider any fixed vector of additive measurements
\(\sum_{x\in S}v(x)\) in an abelian group, sufficient to decide
exactly whether **any supplied subset** \(S\subseteq\mathcal B\)
has a collision. The decoding may be nonlinear. The following
two configurations each give disjoint sets of \(m\) points
\(x_i,y_i\), indexed from zero.

* If \(p\le E/2\), take \(m=p,\ x_i=i,\ y_i=p+i\).
* If \(E/2<p\le H/2\), there is such a configuration with
  \(m\ge(E/2+1)/\omega>2^{49\,365\,142}\), constructed below.

In both cases there is no collision within either set. The
cross-collision matrix has ones on the diagonal and zeros
below it, because \(y_j-x_i\) is a unit whenever \(i>j\).
The first construction follows by minimality of \(p\).

For the second, shrink the low coordinate to \(0\le e\le E/2\).
The remaining box has more than \(p\) entries. Some pair collides
modulo \(p\) at different high parts \(a<b\), since the low
range is shorter than \(p\). Thus \(b-a+j_0\) is a multiple of
\(p\) for some \(-E/2\le j_0\le E/2\). In
\([j_0-E/2,j_0]\) mark every integer \(j\) with
\(\gcd(n,b-a+j)>1\). Each prime divisor can mark only once.
The last position is marked. Start just before the interval,
and let \(m\) be the largest gap to the next marked position,
including that first gap. Then \(m\ge(E/2+1)/\omega\).
If the gap ends at \(j\), take
\[
              x_i=a+\max(-j,0)+i,\qquad
              y_i=b+\max(j,0)+i,\quad 0\le i<m .
\]
These are in the full box because
\(-E+m-1\le j\le E/2\) and \(m\le E/2+1\).
The preceding \(m-1\) unmarked positions give the desired zeros.
The symmetric collision matrix on the \(2m\) points has rank \(2m\)
by its invertible triangular cross block.

All \(2^m\) subsets of the \(x_i\) must have different measurements.
Otherwise cancel common members of two equal summaries. Adjoin
the same \(y_j\) to both remaining sets, with \(j\) the first
index where they differ. Only one resulting set contains a collision,
contrary to equality of the summaries. This proves the **\(m\)-bit
lower bound** on any fixed-width encoding of these measurements.
It includes complex character measurements of the difference
convolution obtained by squaring the absolute values of additive
character sums on \(S\). For exact algebraic character values the
bound concerns their information content, allowing a single value
to encode many bits.

### Consequence for consecutive power moments

Write \(T_j=\sum_{x\in S}x^j\), with \(T_0=|S|\).
By the binomial theorem these determine all
\(\sum_{x,y\in S}(x-y)^i\) through \(i=j\) when all lower
moments are retained. If difference moments through degree \(d\)
suffice for the decision, then the additive \(T_0,\ldots,T_d\)
also suffice. Each \(T_i\) fits in
\(54\,365\,168+332\,192\,870i\) bits. The total is below
\(2^{28}(d+1)^2\). In the second regime this requires
\[
                           d\ge2^{24\,682\,557}.
\]
This bound applies before charging evaluation of the moments.
It allows arbitrary postprocessing of the exact consecutive list.

## Checks

The replay constructed the triangular blocks for five reduced
six-coordinate boxes with \(L=2,\ Y=4E\). Direct integer matrix
ranks were 10, 18, 66, 62 and 258. In the final case
\(E=256,\ s=1,\ p=571\), split \(0,\ldots,31\) by parity of
binary digit sum and add \(1\,125\,899\,906\,842\,682\) to both
subsets as an extra element. The resulting 17-point subsets had
identical integer difference moments through degree five, with
one unordered collision versus zero.

On five separate small cyclic moduli the replay computed the
translated sums directly, allowing repeated grid residues.
The ranks from polynomial gcd with \(Z^n-1\) were 77 and 71
at \(n=77\) for low lengths nine and seven, 111 at \(n=121\)
for length eleven, and 169 and zero at \(n=169,83\) for
length nine. These include prime powers and a prime.

The nice-19 one-thread M4 replay used 0.02258 internal CPU
seconds, 0.12 elapsed seconds and 29,245,440 peak resident
bytes. Exploratory checks were additional. GPU and Colab use
was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_fareyboxmoments.py
~~~
