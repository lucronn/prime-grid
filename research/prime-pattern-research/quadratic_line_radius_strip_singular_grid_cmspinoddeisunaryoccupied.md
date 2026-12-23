# How many exact positions contain at least one pair?

## Protocol · 2026-12-19

On the [centered wheel](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelcount.md), replace the
[full integer count](quadratic_line_radius_strip_singular_grid_cmspinoddeisunarymean.md) by the number
of addressed positions having at least one positive
pair at the exact quotient. Count repeated positions,
both signed runs, the real cuts and the selector at three
before the rank cap. Test whether both quadratic forms
have identical support, even when their counts differ.
Test a prime marker accepting exactly one positive pair.
A search returning at most two distinct pairs per slot
would then have a smaller output charge.

Predict a mean of roughly five occupied positions per
draw using a square root of the four-character product.
Require a finite interval inside four to seven, conditional
on Dirichlet GRH. Give a bound applying also if the wheel
adds primes congruent to one or seven modulo 24 up to
\(2^{23}\). Compute the two output caps for additional
losses .001 and .003. Charge the same 681 draws, setup,
joint read risk, proof and independent replay for the
original wheel. Separate listing costs from the unknown
work of deciding emptiness and finding the pairs.

Test against direct positive odd square tables and an
independent sum over signed real positions at
\((M,k,d,s)=(5,6,3,2),(7,6,3,2),(5,7,4,3)\), where
\(T'=M2^k,\ q=2^s,\ B=2\). At every addressed norm compare
occupancy, uniqueness, integer parity and primality by
a small sieve. Count holes at three and verify the
prime and false-positive implications. Check that
occupancy alone and counting every occurrence both
change the answer somewhere. Test the local Euler
series through degree 16 and drop the extra factor
at \(p=17,23\bmod24\) as a control. Reject an exact
identity on one disagreement. Run one low-priority
local process. The independent numerical check of
the integer-count means preceded this occupancy
protocol and is reproduced in the same program.

### Pricing refinement protocol

The initial Markov caps at losses .001 and .003
were 3,571,230 and 1,190,410 occupied positions.
Try two bounds using independence of the grid draws
and the maximum number of eligible slots per grid.
Compare an exponential estimate with bases
\(1+j/10^6\), \(1\le j\le3000\), against the
convex excess above \(t\) grid maxima for integer
\(0\le t\le10\). Test the original 681 grids,
603 grids at the original width plus the new
\(p=1,7\bmod24\) primes through \(2^{23}\), and
7,997 grids at \(q=1024,B=2\) with this enlarged
wheel. Recount the active maxima on all 256 slices
and compare both loss levels. Require both methods
to beat the original Markov bound on the original
plan. Verify the convex comparison by explicit
finite convolution on a three-point law for up
to seven independent draws. Use one additional
brief low-priority run.

## Exact support and a two-pair stopping rule

Use the notation of the [integer mean](quadratic_line_radius_strip_singular_grid_cmspinoddeisunarymean.md).
Set \(K=166490646,\ d=111490646,\ D=2^d,\ Q=6D\),
\(T'=M2^{K-\ell},\ \ell=\lceil\log_2 M\rceil,\ X={T'}^2\).
The original parameters are \(q=2^{14},\ B=2\). Assume
Dirichlet GRH. If \(Z_+\) counts the selected positions
with at least one exact positive odd pair, then
\[
 \boxed{5.2440591208 < \mathbb E Z_+ < 5.2440957442 .}
\]

This holds for both forms and also for any enlargement of the
wheel by primes \(p=1,7\bmod24\) through \(2^{23}\), with
the same \(q,B\) and uniform sampling from the enlarged
population. The count includes distinct occurrences of equal
norms. Over 681 independent draws the expectation lies in
\((3571.2042612648,3571.2292018002)\).

Write \(\alpha=\chi_8,\ \beta=\chi_{-3}\), and use the
Dirichlet convolutions \(a=1*\alpha,\ b_\eta=1*\eta\). Let
\(n=2y^2-x^2\) be a selected norm. Then \(n=7\bmod24\),
and there are \(a(n)/2\) centered signed positions per norm.
The number of positive odd solutions at the exact quotient is
\[
      C_{4,3}(n)=b_\beta(n)/2,\qquad
      C_{1,6}(n)=b_{\alpha\beta}(n)/2.
\]
These counts may differ. Every prime \(p\mid n\) with
\(\alpha(p)=-1\) has even exponent since \(a(n)>0\). It
contributes a positive odd local factor in both imaginary
ideal counts. At the remaining primes the two local factors
agree. Thus both counts vanish together and their parities
agree. If \(\gcd(x,y)=1\), inert rational primes cannot divide
\(n\) at all, so the two integer counts agree as well.

Every prime has exactly one positive pair for each form.
Use the marker \([C_{c,e}(n)=1]\) for either fixed form.
This is a subset of the [ordinary marks](quadratic_line_radius_strip_singular_grid_cmspinoddeisternary.md)
and contains every prime, so the earlier false-positive
debit remains sufficient. Indeed a singleton has just one
split prime in the corresponding imaginary field, with
exponent one. Its remaining factors are inert primes with
even exponents. An enumerator may discard the position on
finding its second distinct positive pair. It must certify
exhaustion for zero and singleton answers. The decoder
can use the same field tags, retaining the gap ranks at three.
The argument applies only at the exact high quotient, after
excluding any aliases.

## Dirichlet series for occupied positions

The wheel restricts \((n,M)=1\), and the allowed norms
lie in \([X/8,X)\) in the reduced class \(c\bmod Q\) given
by \(c=D-1\bmod 2D,\ c=1\bmod3\). For a character \(\xi\)
modulo \(Q\) consider
\[
 F_\xi(s)=\sum_{(n,M)=1}\frac{\xi(n)a(n)[b_\beta(n)>0]}{n^s}.
\]
At \(p\nmid6M\) let \(z=\xi(p)p^{-s}\). The local factors
are respectively
\[
 \begin{array}{c|c}
 (\alpha(p),\beta(p)) & F_{\xi,p}\\ \hline
 (+,+)&(1-z)^{-2}\\
 (+,-)&(1+z^2)(1-z^2)^{-2}\\
 (-,\pm)&(1-z^2)^{-1}.
 \end{array}
\]
In the second case only even exponents contribute, with
coefficient \(2j+1\) at exponent \(2j\). In the last case
\(a\) itself removes every odd exponent. Hence with
\(\mathcal E=\{1,\alpha,\beta,\alpha\beta\}\) viewed as
characters on the units modulo \(Q\),
\[
 \begin{aligned}
 F_\xi(s)&=\left(\prod_{\eta\in\mathcal E} L_Q(s,\xi\eta)
                   \right)^{1/2}G_\xi(s),\\
 G_\xi(s)&=
   \prod_{\substack{p\nmid6M\\p=17,23\bmod24}}
        \frac{1+z^2}{1-z^2}
   \prod_{\substack{p\mid M\\p=1,7\bmod24}}(1-z)^2
   \prod_{\substack{p\mid M\\p\ne1,7\bmod24}}(1-z^2).
 \end{aligned}                                                     \tag{1}
\]
The branch agrees with the Euler product for \(\Re s>1\).
The extra product converges absolutely for \(\Re s>1/2\).
Dirichlet GRH allows continuation into that half-plane,
with a slit leftward from 1 for \(\xi\in\mathcal E\). The
four characters in \(\mathcal E\) all take value one at
\(c\). Their series equal \(F_1\) because its support
requires both characters to be one on \(n\). All other
twists have no singularity in that half-plane.

## A finite bound from the branch cut

Use the two enclosing weights \(w_\pm\), smoothing width
\(\epsilon=2^{-400}\), and \(\sigma=33/64\) in the
[fourth-moment argument](quadratic_line_radius_strip_singular_grid_cmspinoddeisunarymean.md).
On this line the infinite product in (1) is bounded by
\(\zeta(2\sigma)^2<33^2\), and the finite products by
\(2^{2\omega(M)}\). By Cauchy and Hölder the mean absolute
square root of the four-\(L\) product is at most the square
root of the fourth-moment upper for a single \(L\).
The looser vertical error
\[
                   2^{3600+6\omega(M)} Q^{1/3}X^\sigma
\]
therefore still holds for the smoothed progression count.
For the enlarged wheels \(\omega(M)<710000\) by counting
two allowed classes per block of 24 after the initial
3,352 primes. Thus \(\ell<23\cdot710000<K-d-50\), and
the error divided by \(X/D\) is below \(2^{-8000000}\).
The [population proof](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelcount.md) gives
\(\delta X/(4DqB)\) grids, with \(\delta\ge2^{-46}\)
by the telescoping product of \((1-1/m)^2\) over all
integers \(2\le m\le2^{23}\). These bounds leave ample
margin after dividing by the grid count.

Put \(\mathcal L=\log X\) and
\(A(s)=(s-1)^{1/2}F_1(s)\), continuing from the right.
Along \(\sigma\le s\le1\) this is real and positive.
In particular
\[
              A(1)=\sqrt{\pi^2\log(1+\sqrt2)/27}\ G_1(1)
\]
by the four-\(L\) residue in the integer calculation.
Moving the inversion line to \(\sigma\), the horizontal
integrals vanish by the smoothed bounds and the small circle
at 1 vanishes by its inverse square-root singularity.
The two boundary values of \((s-1)^{-1/2}\) on the slit
are \(\mp i/\sqrt{1-s}\). Combining them, summing the
four equal contributions with weight \(1/\varphi(Q)=1/(2D)\),
dividing by two for the signed real orientation and then
by the grid population, the two enclosing means are
\[
  \frac{4qB}{\delta\pi}
   \int_0^{1-\sigma} e^{-r\mathcal L}
      A(1-r)\widehat w_\pm(1-r)\,\frac{dr}{\sqrt r}
     + O_{\le}(2^{-1000}).                                      \tag{2}
\]
Here \(O_{\le}(b)\) denotes an error of absolute value at most
\(b\). The constants in the remainder bounds also suffice
for \(qB\le2^{48}\).

For explicit control of (2), use \(s\in[.99,1]\).

* For any of the three nonprincipal characters in
  \(\mathcal E\), partial sums have magnitude at most
  eight by periodicity modulo 24. The integral formula
  with partial sums bounds \(|L_Q'(s,\eta)|\le16/s<17\).
  Each value at one is above .8 by the same class-number
  formulas as for the integer mean. Thus
  \(|L'_Q/L_Q|<27\) throughout the short interval.
* The function \((s-1)\zeta(s)=s+s(1-s)
  \int_1^\infty\{x\}x^{-s-1}dx\) lies between \(s\)
  and one. Its derivative has absolute value at most two
  by differentiating the integral. Including the Euler
  factors at two and three gives a logarithmic derivative
  below six in absolute value.
* For \(5\le p\le2^{23}\), \(p^s-1>.65p\).
  The finite wheel products have absolute logarithmic
  derivative at most
  \(2\sum_{p\mid M}(\log p)/(p^s-1)
    \le (2/.65)\,16\cdot17<837\).
  The remaining infinite product costs less than ten,
  by bounding the sum by \(5\sum_{n\ge2}(\log n)n^{-1.98}\)
  and using the decreasing integral from two onwards.

Consequently \(|A'/A|<900\). The transform at one
differs from \(7/8\) by at most \(8\epsilon\) and the
support of either weight lies in \([1/9,2]\). For
\(0\le r\le.01\) the product in (2) is between
\((7/8) A(1)(1\mp10\epsilon)e^{\mp1024r}\) using
the lower and upper signs respectively for the bounds.

On the remaining segment \(A(s)<2^{15}\), since the
three nonprincipal factors have absolute value at most
eight, the regularized principal factor at most one,
the wheel deletions at most one and the infinite correction
below \(33^2\). There \(\widehat w_\pm(s)<4\).
The contribution for \(r\ge.01\) and the tails from
extending the two bounding integrals to infinity are each
below \(2^{-1000}\) after normalization, by
\(\mathcal L>230000000\) and \(\delta\ge2^{-46}\).
Use \(\int_0^\infty e^{-yr}r^{-1/2}dr=\sqrt{\pi/y}\).
Since \(A(1)<2^{15}\), the smoothing factors and all
remaining errors together cost less than \(2^{-256}\).
The result is
\[
 \frac{7qB\,A(1)}{2\delta\sqrt{\pi(\mathcal L+1024)}}-2^{-256}
 \ <\ \mathbb E Z_+\ <\
 \frac{7qB\,A(1)}{2\delta\sqrt{\pi(\mathcal L-1024)}}+2^{-256}.
                                                                    \tag{3}
\]

## Constants and the wheel extension

The amplitude simplifies to
\[
 \frac{A(1)}{\delta}
  =\sqrt{\frac{\pi^2\log(1+\sqrt2)}{27}}
    \prod_{\substack{p\le65536\\p=17,23\bmod24}}\frac{p+1}{p-1}
    \prod_{\substack{p>65536\\p=17,23\bmod24}}\frac{p^2+1}{p^2-1}.
                                                                    \tag{4}
\]
For the split primes congruent to one or seven, the wheel
deletion \((1-1/p)^2\) equals the grid density factor.
For inert primes in the wheel the corresponding factor
is \(1-1/p^2\) on both sides. Only the other two split
classes contribute. Enlarging the wheel by any of the
specified primes leaves (4) invariant. The size adjustment
of \(T'\) is covered by
\((2K-2)\log2<\mathcal L<2K\log2\).
The interval for the mean in (3) therefore scales linearly
with \(qB\) up to the additive error. At \(q=1024,B=2\)
we use the upper \(5.244096/16=.327756\), including the
additive error.

In (4) the first product has 1,645 factors. At \(U=65536\),
use two integers per block of length 24 and a decreasing
integral to bound the logarithm of the second product by
\[
        \sum_{p>U,\ p=17,23\bmod24}\frac{2}{p^2-1}
                \le 4\left(U^{-2}+\frac1{24U}\right)=u.
\]
Thus the product lies between one and \(1/(1-u)\).
The [replay](quadratic_line_radius_strip_singular_grid_cmspinoddeisunaryoccupied.py) takes the rational
bounds on \(\pi,\log(1+\sqrt2)\) from the integer calculation,
bounds \(\log2\) using \(2\operatorname{atanh}(1/3)\),
and rounds the square roots in (3) outward by integer
arithmetic. An extra \(10^{-10}\) of rounding covers the
additive error in (3).

## Pricing exact output lists

Let \(S\) count occupied positions on \(n\) independent
grids. If the marker stops at the second positive pair,
the total number of *returned* pairs is at most \(2S\).
The bound counts every repeated position separately.
The initial first-moment caps for 681 grids at losses .001
and .003 were 7,142,460 and 2,380,820 pairs. The following
calculation uses the independence of the **starts** before
rank overflow. It needs no independence between positions
of one grid.

Write \(b\) for the maximum selected positions in the
[256 enlarged slices](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelpair.md), \(\mu\)
for the upper mean from (3) rounded to \(5.244096\)
or \(.327756\), and \(p=\mu/b\). For any increasing
convex \(f\), conditioning on all but one draw gives
\[
       \mathbb E f(s+Z_+)\le (1-p) f(s)+p f(s+b).
\]
Indeed the secant between zero and \(b\) majorizes the
function and the actual mean is at most \(bp\). Iteration
gives \(\mathbb E f(S)\le\mathbb E f(bY)\) with
\(Y\sim\operatorname{Binomial}(n,p)\). For \(v>1\) and
an integer cap \(C\), this includes
\[
             \Pr(S>C)\le (1+p(v^b-1))^n v^{-C-1}.
\]
The replay searches \(v=1+j/10^6,\ 1\le j\le3000\)
by floating point, then verifies the chosen bound
using rational powers rounded outward at 144 binary
places. For a tighter price take \(f(s)=(s-tb)_+\).
For any integer \(t\ge0\) and a loss allowance \(\rho\),
\[
 \Pr(S>C)\le \frac{b\,\mathbb E(Y-t)_+}{C+1-tb}<\rho
 \quad\text{at}\quad C=tb+
       \left\lfloor b\,\mathbb E(Y-t)_+/\rho\right\rfloor .
\]
This formula has a positive denominator even for zero
excess. Evaluate the numerator exactly with
\(T_0=np,\ T_{t+1}=T_t-1+\Pr(Y\le t)\) and the binomial
probabilities over a common integer denominator.
At the widths below the best \(t\) is two or seven.
Every \(t>10\) already gives \(tb\) above the listed caps.

| Wheel, \(q\), draws | Loss | \(b\) | Exponential \(C\), \(j\) | Convex \(C\), \(t\) | Max returned pairs | T4 seconds per returned pair |
|---|---:|---:|---:|---:|---:|---:|
| Original, 16,384, 681 | .001 | 22,298 | 73,996, 136 | 58,640, 2 | 117,280 | 133.12–150.17 |
| Original, 16,384, 681 | .003 | 22,298 | 65,769, 131 | 49,277, 2 | 98,554 | 158.42–178.71 |
| Extended, 16,384, 603 | .001 | 22,298 | 71,251, 140 | 54,429, 2 | 108,858 | 143.42–161.79 |
| Extended, 16,384, 603 | .003 | 22,298 | 63,250, 135 | 47,873, 2 | 95,746 | 163.06–183.95 |
| Extended, 1,024, 7,997 | .001 | 1,396 | 12,494, 1,120 | 11,051, 7 | 22,102 | 706.40–796.87 |
| Extended, 1,024, 7,997 | .003 | 1,396 | 11,485, 1,060 | 10,198, 7 | 20,396 | 765.48–863.52 |

The second column is the additional absolute loss on
the full batch. It can be charged by a union bound.
For the [ordinary 681-draw schedule](quadratic_line_radius_strip_singular_grid_cmspinoddeisternary.md)
the remaining conditional floors are .502026440 and
.500026440. The extended rows need the prime and pair
bounds of their own schedules. All rows use the prior
15,612,801–17,612,443 T4 seconds for the *entire*
acquisition after two setup and decode hours, 75 reserve
days and 86.06894–109.21294 modeled proof and independent
replay days. The prices divide that allowance by the
returned cap. In particular, drawing all inputs, any
excess setup, finding the first two matches, proving
empty and singleton lists, alias processing and retries
must fit within it together. No production output-sensitive
enumerator is established here.

## Reproduction and falsification

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddeisunaryoccupied.py
~~~

| \(M,k,d,s\) | Grids | Selected | Occupied | Odd | Prime | Unequal counts | At most two pairs each, \(1,6\) and \(4,3\) |
|---|---:|---:|---:|---:|---:|---:|---:|
| 5,6,3,2 | 384 | 1,488 | 1,012 | 636 | 524 | 26 | 1,461 and 1,463 |
| 7,6,3,2 | 576 | 2,226 | 1,444 | 1,098 | 961 | 108 | 1,875 and 1,821 |
| 5,7,4,3 | 384 | 2,990 | 1,920 | 1,118 | 921 | 61 | 2,849 and 2,848 |

All 6,704 selected positions and 3,347 holes passed.
Counting occupied slots as odd would have changed 1,524
bits. All 2,406 primes were singletons in both forms.
The two singleton markers kept 161 and 214 composite
positions, each an ordinary false mark. The independent
progression totals equaled the signed counts of occupied
positions. Of 68 squared local Euler coefficients checked,
dropping the correction failed eight. The convex test
compared every integer threshold for one through seven
independent draws taking \(0,1,3\) with probabilities
\(1/2,1/4,1/4\) against the equal-mean law on \(0,3\).
All 91 comparisons held, with 77 strict.

The same program repeats the independent numerical
check in the [integer-mean article](quadratic_line_radius_strip_singular_grid_cmspinoddeisunarymean.md).
Using trial division for the wheel and 72-place decimal
Euler–Maclaurin summation on the eight unit classes modulo
24 gave \(L_Q(2,\chi_{-24})=1.05780661321150442946644\)
and \(L_Q(2,\chi_{-3})=.97662801612060787108398\)
to the displayed precision. The sum of the absolute
analytic remainder bounds over classes fell from
\(1.458\cdot10^{-29}\) at 32 terms per class to
\(3.184\cdot10^{-35}\) at 64. The integer means
were 15,877.793848896801 and 15,877.840797901683
in the order \(4,3\) then \(1,6\).

The first occupancy run used .14 M4 CPU seconds,
.16 wall and 31,883,264 bytes peak RSS. The refinement
including the convex and exponential prices took .17 CPU
seconds, .19 wall and 33,521,664 bytes peak. Combined
**.31 M4 CPU seconds**. The earlier standalone .04 CPU
second integer check is charged in the integer article.
