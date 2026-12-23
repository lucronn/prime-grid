# Mean number of signed representations at one selected address

## Protocol · 2026-12-19

On the [unrestricted 55M draws](quadratic_line_radius_strip_singular_grid_cmspinoddmaskprice.md)
bound the **actual integer count** of signed pairs separately at each
five-selected slot. Seek an unconditional mean below \(2^{20}\).
Try a weighted short divisor majorant and an upper sieve for forbidden
valuations on disjoint sets of primes. Keep prime powers and common
coordinates. Test the count by direct signed enumeration through 4096
and then 16384, dropping the inert condition and restricting to
primitive representations as controls. Check exact local densities on
small complete boxes with and without a frozen coordinate. Reject a
count identity on the first discrepancy. Use arithmetic bounds for the
production parameters. No production powers or prime labels.

For any fixed selected \(i\), write \(n=N_i=2y^2-x_i^2\) and
\[
 r(n)=\#\{(z,w)\in\mathbb Z^2:2z^2+5w^2=n,\ z=w=1\bmod4\}.
\]
With the uniform independent starts \(0\le u<2^U,\ 0\le v<2^M\),
the result is
\[
           \boxed{\mathbb E\,r(N_i)<55,000.}                    \tag{1}
\]
This holds before striking seven or applying the distance check. It
also bounds the contribution with any extra deletion indicator. At
lag 21 the mean number of actual hits among the 14,235,939 selected
labels is below 782,976,645,000, less than \(2^{40}\). This sum uses
linearity alone. Across eight such roots a total cap of
3,131,906,580,000,000 hits loses at most .002 by Markov if each
actual hit is charged once. That would consume the whole acquisition
error allowance. These are output bounds. They supply neither a way
to locate the hits nor an upper bound on the work of generating them.

## Two disjoint sets of primes

Use \(K=166490646,\ H=2K+3,\ W=55000000,\ d=K-W,\ R=K-d/2\),
\(B=2^{20},\ C=\prod_{3\le p\le B}p\) over primes,
\(M=W-75,\ U=R-75-2B\). The coordinates are
\[
 y=2^{d/2}(2^{R+1}-Cu),\qquad
 x_i=1+2^{d-1}(27+90v+i2^{W-a}).
\]
The selected labels have \(0<n<2^H\), \(n=7\bmod8\), and
\(n\bmod5\in\{2,3\}\). At three, \(y\) is a unit and two
is a nonsquare. Hence \(n\) is prime to 30.

Write \(\chi=\chi_{-40}=\chi_8\chi_{-20}\) using Kronecker
characters. The [primitive root count](quadratic_line_radius_strip_singular_grid_cmspintrialjoin.md)
uses only the displayed residues of \(n\). They also hold for
\(n/b^2\) whenever \(b^2\mid n\). Both coordinates of every
representation are odd so one choice of signs gives the requested
residues. Summing the primitive count over positive contents \(b\)
gives
\[
 2r(n)=\sum_{b^2\mid n}\sum_{j\mid n/b^2}\mu^2(j)\chi(j)
      =\sum_{j\mid n}\chi(j)
      =\prod_{\chi(p)=1}(v_p(n)+1)
              \prod_{\chi(p)=-1}[v_p(n)\text{ even}].
\]
The middle equality follows locally by summing over the possible
contents at each prime. Let \(n_+\) contain exactly the prime
powers with \(\chi(p)=1\). For the second product keep just the
obstructions \(v_p(n)=1\) where \(\chi_8(p)=1,\ \chi(p)=-1\).
These primes form the set \(\mathcal Q\) of classes
\(17,31,33,39\bmod40\). The primes with both characters positive
lie in \(1,7,9,23\bmod40\).

## A short divisor covering inequality

Set \(\alpha=21/50,\ D=2^{140000000}\), so \(2^{\alpha H}<D\).
Use the multiplicative weight
\[
 w(p)=9/8,\quad w(p^2)=57,\quad w(p^j)=3(j+1)\quad(j\ge3).
\]
For every positive integer \(m\),
\[
 \tau(m)\le 42\sum_{\substack{q\mid m\\q\le m^\alpha}}w(q).    \tag{2}
\]
It suffices to use separate length budgets on coprime parts.

* For the \(k>0\) primes of exponent one choose a uniform subset of
  size \(j\). Its mean log product is \(j/k\) times the total.
  Markov gives a short weight of at least \(A_k/(\alpha k)\), where
  \(A_k=\sum_j\binom{k}{j}(9/8)^j(\alpha k-j)_+\).
  The replay checks \(14 A_k\ge2^k\alpha k\) for \(1\le k<80\)
  with integers. For the induction add 40 primes, retaining
  \(j\le18\) of these. Their binomial weights have mass greater
  than \(2\cdot 2^{40}\) and mean index at most \(40\alpha\)
  after normalization. Convexity of the positive part gives
  \(A_{k+40}\ge2\cdot2^{40}A_k\). For \(k\ge40\) this pays
  the change from \(k\) to \(k+40\) in the denominator.
* At each exponent \(e\ge5\) take \(j=\lfloor2e/5\rfloor\).
  Then \(j\ge2\) and \(w(p^j)\ge e+1\).
* Group exponents \(2,3,4\) in arbitrary blocks of five primes,
  leaving up to four. Write \(s=1+9/8,\ t=s+57\), the total
  weights of exponents through one or two. In each full block
  allow exponents through two at the two smallest primes and
  zero elsewhere. This uses at most \(2/5\) of the log size and
  \(t^2>5^5\). The **one** residual block costs a factor of at
  most three. For one prime use zero at exponent two and allow
  one at exponents three and four. For two primes, if any
  square fits, its weight alone covers \(5^2\). Otherwise both
  log primes exceed .21 times the block log size, forcing both
  exponents to equal two. Each prime singly fits, giving weight
  \(1+2(9/8)\) against nine. For three primes the smallest
  square fits and \(3t>5^3\). For four primes allow two at the
  smallest and one at the next smallest. This uses at most
  \(3/8\) of the log size. If any exponent equals two,
  \(3ts>3\cdot5^3\). Otherwise the two smallest squares fit
  together and \(t^2>5^4\).

The two losses are 14 and 3, each applied once. This proves (2).

## Complete densities and a finite-box bound

Let \(\gamma(p^j)\) be the following upper density of \(p^j\mid n\)
at primes of \(n_+\), extended multiplicatively. At \(p\le B\),
\(y\) is a unit and the slope in \(v\) is invertible away from
2, 3 and 5. For \(\chi_8(p)=1\) the two lines
\(x_i=\pm\rho y\bmod p^j,\ \rho^2=2\bmod p^j\) give
\(\gamma(p^j)=2/p^j\). At \(p>B\) both slopes are units.
Cover divisibility by allocating \(j\) between the two independent
linear forms \(x_i\pm\rho y\) in all \(j+1\) ways. This gives
\((j+1)/p^j\), counting any overlaps positively. When
\(\chi_8(p)=-1\) divisibility requires both coordinates to be
multiples of \(p^{\lceil j/2\rceil}\). The density is zero for
\(p\le B\) and \(p^{-2\lceil j/2\rceil}\) above \(B\).

For \(p\in\mathcal Q\) the complete probability \(g_p\) of
\(v_p(n)=1\) is \(2(1-1/p)/p\) at \(p\le B\) and
\(2(1-1/p)^2/p\) above \(B\). In the latter case one split
coordinate has valuation one and the other is a unit.
Use the [Selberg square](quadratic_line_radius_strip_singular_grid_cmbulk.md)
on these events with \(Y=2^{5000000}\) and
\[
 h_p=g_p/(1-g_p),\qquad
 G=\sum_{\substack{l\le Y,\ l\ {\rm squarefree}\\p\mid l\Rightarrow p\in\mathcal Q}}
         \prod_{p\mid l}h_p .
\]
The square has coefficients \(|\lambda_l|\le1\) before squaring,
majorizes survival and has complete mean \(1/G\). Its primes are
disjoint from the divisor \(q\) in (2). Multiply the positive
divisibility cover by the square before expanding it. CRT gives
\[
 \mathbb E r(N_i)\le21\left(\frac1G
      \sum_{\substack{q\le D\\p\mid q\Rightarrow\chi(p)=1}}
                  w(q)\gamma(q)+2^{-800000}\right).             \tag{3}
\]

To verify the error in (3) group expanded terms by
\(m=q[l_1,l_2]\le X=DY^2=2^{150000000}\).
Every local term is a translated lattice. At \(p\in\mathcal Q\)
with split coordinates \(A,B'\), use
\[
 ([p\mid A]-[p^2\mid A])(1-[p\mid B'])
       +([p\mid B']-[p^2\mid B'])(1-[p\mid A]).
\]
At most eight terms times three allocations into \(l_1,l_2\)
occur at \(p\). Even a term requiring only one power forces
the **difference** to have norm divisible by \(p\), which
explains using \([l_1,l_2]\) only once in \(m\).
At \(p^j\parallel q\) the absolute weight including the number
of lattices is at most \((j+1)w(p^j)\). Both bounds are
majorized locally by \(\tau_{128}(m)\), the ordered 128-fold
divisor function. The power bound follows at \(j=1,2,3\)
directly and then by the ratios of successive coefficients.

Write \(N_u=2^U,\ N_v=2^M,\ S=N_uN_v\). All nonzero differences
\((a,b)\) in a lattice satisfy
\[
         m\mid T(a,b)=2C^2a^2-45^2 2^d b^2\ne0.
\]
This follows after removing the unit power of two in the
coordinate differences. Let \(\lambda_m^*\) be the least normalized
sup length \(\max(|a|/N_u,|b|/N_v)\) under this divisibility.
The [translated lattice estimate](quadratic_line_radius_strip_singular_grid_cmspinoddmaskprice.md)
charges \(6(1+1/\lambda_m^*)\) per lattice before dividing by \(S\).
The following error bounds also apply to any collection of such
lattices of total absolute weight at most \(\tau_{128}(m)\) per \(m\).

* Constant terms and minima at least one cost at most
  \(12X(1+\log X)^{127}/S\).
* At an axis minimum write \(b_m=\prod_{p^j\parallel m}p^{\lceil j/2\rceil}\).
  Then \(1/\lambda_m^*\le N_u C/b_m\), since \(b_m\) divides
  \(Ca\) or \(45b\) in the respective nonzero coordinate.
  In \(\sum_{m\le X}\tau_{128}(m)/b_m\) every Euler factor
  at \(p\le2^{15}\) is at most \((1-p^{-1/2})^{-128}\le2^{256}\).
  For larger primes use \(\tau_{128}(p^j)\le128^j\) and pair
  odd and even powers. The factor is at most
  \(1+2(128+128^2)/p\). The bound
  \(\sum_{p\le X}1/p\le e\log\zeta(1+1/\log X)<60\)
  and \(C<2^{2B}\) suffice.
* For a mixed minimum of length at most one,
  \(|T|<2^{2R+14}\). Its **full** divisor count is below
  \(2^{11604000}\). Indeed divide each \(e+1\) by \(p^{e/20}\).
  The ratio is at most 1 above \(2^{20}\), 2 above \(2^{10}\)
  through \(2^{20}\), and 32 below. For the last inequality
  use \(e+1\le20\cdot2^{\lfloor e/20\rfloor}\).
  There are at most \(2^{19}+1\) primes through \(2^{20}\)
  and at most 1024 through \(2^{10}\). Counting at most
  \(4S\,2^{-2j}\) mixed displacements at radius \(2^{-j}\)
  gives \(\sum_m(\lambda_m^*)^{-2}\le16(M+2)S\,2^{11604000}\)
  on these minima. Apply Cauchy with
  \(\sum_{m\le X}\tau_{128}(m)^2\le X(1+\log X)^{16383}\).
  The pointwise majorant \(\tau_{16384}\) follows by filling
  a nonnegative integer matrix with prescribed row and column
  sums at each prime. Distinct pairs of margins give disjoint
  tables.

The three error exponents after normalization are at most
\(-13644588,-41642509,-800821\). Their sum in ordinary units
is below the error allowance in (3).

## Two explicit Euler estimates

For \(0<s\le1/700000\), writing \(L_j=L(1+s,\chi_j)\), use
\[
 .60<L_8<.65,\quad 1.35<L_{-20}<1.50,\quad .90<L_{-40}<1.10.
\]
The replay sums the first 400 terms at one with rationals.
Every period divides 40, with partial sums bounded by four.
The tail from this period boundary costs at most \(4/400\).
Changing the finite sum from one to \(1+s\) costs at most
\(42s\), since \(\log400<6\) and the harmonic sum is below seven.

For the numerator of (3) take \(s=1/200000000\) and put
\(x=p^{-1-s}\). At primes in \(1,7,9,23\bmod40\) through
1000 the local series is bounded by
\[
  1+\tfrac94 x+114x^2+\sum_{j\ge3}6(j+1)x^j
        \le (1-x)^{-9/4}(1+119/p^2).
\]
Above 1000 use \(171x^2+\sum_{j\ge3}3(j+1)^2x^j\)
for the terms of order two and higher, bounded by \(180/p^2\).
Both tail bounds follow from a geometric series starting at
\(j=3,\ x\le1/7\). At primes with \(\chi_8(p)=-1\) and
\(\chi(p)=1\) the entire nonconstant part is zero through
\(B\) and at most \(180/p^2\) above it, by the common-coordinate
density. The product \(\zeta(1+s)L_8L_{-20}L_{-40}\) has
factor \((1-x)^{-4}\) at the four joint positive classes,
and all other factors are at least one. Remove its factor at
two, costing a multiplier \(1-2^{-1-s}<.51\) inside the power.
Consequently the sum in (3) is bounded above by
\[
 \frac53\big(200000001\cdot.65\cdot1.50\cdot1.10\cdot.51\big)^{9/16}
 \frac{\prod_{p\le1000,\ \chi_8(p)=\chi(p)=1}(1+119/p^2)}
      {1-180/1000}
 <345931 .
\]
Here \(D^s<5/3\), the fractional power is below 34000,
and the tail uses \(\sum_{n>1000}1/n^2\le1/1000\).

For the denominator use \(s=1/700000\), again \(x=p^{-1-s}\).
Put \(F_s=\prod_{p\in\mathcal Q}(1+h_p p^{-s})\).
The product
\[
       \left(\frac{\zeta(1+s)L_8}{L_{-20}L_{-40}}\right)^{1/2}
\]
has factors \((1+x)/(1-x)\) on \(\mathcal Q\), one at every
other prime away from ten, and \((1-x)^{-1/2},(1-x^2)^{-1/2}\)
at two and five respectively. Removing these last two leaves
at least \(2/3\) of the product. Since \(h_p\ge(2/p)(1-2/p)\),
the ratio of the local factor in \(F_s\) to \((1+x)/(1-x)\)
is at least \(1-6/p^2\). The product of these losses exceeds
\(4/5\) by summing over odd integers from 17 onward.

Give squarefree \(l\) probability proportional to \(h(l)l^{-s}\)
on this full product. Since \(h_p\le34/(15p)\),
\[
  \mathbb E\log l\le\frac{34}{15}
       \frac{-\zeta'(1+s)}{\zeta(1+s)}
    \le\frac{34}{15}(1/s+2)<\tfrac12\log Y .
\]
For the second inequality compare the unimodal summand
\((\log t)t^{-1-s}\) with its integral \(1/s^2\) plus twice
its maximum, and use \(\zeta(1+s)\ge1/s\).
Markov and \(l^{-s}\le1\) now give
\[
       G\ge F_s/2\ge\frac4{15}\sqrt{\frac{700000\cdot.60}{1.5\cdot1.1}}>134.
\]
Substitution in (3) proves (1).

## Replay and limits

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddmean.py
~~~

The [replay](quadratic_line_radius_strip_singular_grid_cmspinoddmean.py)
checked 205 then 615 signed counts and 12 complete local boxes.
Dropping the inert condition changed 306 counts, and retaining
only primitive representations changed 97. The largest base-case
squarefree loss was 13.602201 at 31 primes. The arithmetic upper
in (3) before the lattice error was 54,213.0081 rounded upward.
Timed **.10 M4 CPU seconds**, .11 wall and 17,268,736 bytes peak
RSS. Inline estimates were untimed. The bound is deterministic,
with no fitted model, hardware extrapolation or independent
production validation. The next test is whether a search can
locate the hits without expanding the much larger ambient shells.
