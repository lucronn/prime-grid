# A prime and a composite mark in one banded grid

## Protocol · 2026-12-19

Use the [unstruck banded grid](quadratic_line_radius_strip_singular_grid_cmspinoddeisbatch.md).
Let \(Z\) count prime positions in the credit range and
\(F\) count composite odd marks. Test whether the upper
on \(\mathbb E[ZF]\) is substantially below the entire
first-moment debit \(F_+\) at \(s=14,b=3\). Require a
bound on the common draw law including both types of
split collision. Freeze the exact local conditions at
small primes and the square-ideal divisibilities of the
second mark. Charge long cofactors and the resulting
shorter finite rectangles. Check whether the same bound
applies after clipping to the centered domain.

Use exact rational checks of the mean and coefficient
bounds. At 7, 17 and 23 enumerate both coordinate
shifts at the first nontrivial square valuation and
every relative displacement in the residue plane.
Compare the sharp and loose collision factors including
coincident signs. Reject any local discrepancy.
This is an upper-sieve calculation with small local
controls. It gives no estimate from fitted labels.

## Two bounds on the same population

Use \(T=2^K,\ X=T^2,\ D=2^d,\ W=K-d=55000000\),
\(K=166490646,\ d=111490646,\ q=2^s,\ B=2^b\).
Use the parameters and slices of the banded draw,
including \(s+b\le24,\ b+2\le s\le20\). Write
\(M_z\) for the upper on the total number of selected
indices in phase slice \(z\), and angle brackets for
the average over the 256 phases. Set
\[
 C=2\left(\frac{I}{\gamma(J-40)}\right)^2,\qquad
 J=51900000,\quad
 \gamma=.6232\cdot.6931/2,\quad
 I=\prod_{p\ {\rm odd\ inert}}(1-p^{-2})^{-1}.
\]
All splitting in this note refers to
\(R=\mathbb Z[\sqrt2]\) over the rationals. Use the
previous [inert product upper](quadratic_line_radius_strip_singular_grid_cmspinoddeislocal.md)
in computing \(C\). The two unconditional bounds are
\[
 \begin{aligned}
 \mathbb E[Z(Z-1)]&\le C\left\langle
       1.0064 M_z^2+26(4B-1)M_z\right\rangle+2^{-256},\\
 \mathbb E[ZF]&\le C\left\langle
       1.0064\cdot.062974\, M_z^2+3.38\cdot4B M_z
                         \right\rangle+2^{-60}.
 \end{aligned}                                                    \tag{1}
\]
Count all prime positions above the lower credit cut
\(X/2^{128}\) for \(Z\). The second bound allows
**all** composite odd marks in the full shell for \(F\),
including those below this cut. The estimates count
ordered pairs of positions, so no further factor of
two enters the mixed bound.

At \(s=14,b=3\) the factorial upper decreases from
.00058841221 to **.00055258987**. The mixed upper is
**.00003500134**, less than 16% of the old GRH-based
first-moment debit .00022264181. This comparison is
between upper bounds. No GRH assumption enters (1).

## Removing the long tail

For a composite odd mark the
[ideal parity test](quadratic_line_radius_strip_singular_grid_cmspinoddeisray.md)
forces
\[
     (x'+y'\sqrt2)=\mathfrak p\,\mathfrak a^2,\qquad
     N'=P n^2,\quad P=\mathrm N\mathfrak p\ {\rm prime},
     \quad n=\mathrm N\mathfrak a>1,\quad (n,6)=1 .
\]
These necessary conditions include all common-content
cases. By the [unit translate count](quadratic_line_radius_strip_singular_grid_cmspinoddeiswhole.md)
there are at most \(4\tau(n)\) positions over all
grids for fixed \(P,n\), even at \(P\mid n\). In
fact the choice of \(\mathfrak p\) and an ideal of
norm \(n\) gives at most \(2\tau(n)\) ideal products
in conjugate pairs. The signed convention selects a
single sign per translate. The four-translate bound
applies at every positive norm in the shell.

The eligible \(P\)'s lie in one residue class modulo
\(6D\). Count integers in this class and divide by
the \(X/(4DqB)\) grids. For \(n>2^{512}\) use
\(P<2X/n^2\). The bound for the first moment of
this part of \(F\) is
\[
 16qB\left(3\cdot2^{-256}
                  +\frac{D}{T}(1+\log T)\right).
\]
Here \(n<T\) and
\(\sum_{n>2^{512}}\tau(n)/n^2\le 2^{-256}\zeta(3/2)^2
<9\cdot2^{-256}\). For \(N'<X/2^{128}\) use
\(P<X/(2^{128}n^2)\) and \(\sum\tau(n)/n^2<4\),
giving the same formula with \(4/(6\cdot2^{128})\)
in place of \(3\cdot2^{-256}\). Multiplying both
bounds by \(Z\le4qB\) costs less than \(2^{-73}\)
in the mixed moment. For the remaining \(n\),
\(P\ge2^{2K-1152}\) is greater than \(2^J\) and
coprime to \(n\).

## Conditioning and sieve error

Let \((i,j)\) be the prime position and \((i',j')\)
the second position. Use the [grid conditioning](quadratic_line_radius_strip_singular_grid_cmspinoddeisbatch.md)
on the common phase slice, low height modulo \(3D\)
and start-index residue modulo three. The two
inputs now range independently over intervals in
steps \(3D\) with log-base-two area at least \(2W-36\).
For the factorial moment use \(\mathfrak a=(1)\).
For each ideal considered, freeze both inputs modulo
\[
      L=n^2\operatorname{rad}(n)
            \prod_{\substack{p\le2048\\p\ {\rm split}}}p .
\]
This overcounts the necessary precision harmlessly.
In particular, at a split prime with exponent \(e\)
in either side of \(\mathfrak a\) we can check the
exact valuation \(2e\). At an inert prime the test
that both coordinates are divisible by \(p^{2e}\)
is sufficient as an upper. All frozen primes are
coprime to \(3D\), and \(L\le2^{3\cdot512+2048\cdot11}\).
The actual frozen frequencies are bounded by their
uniform two-coordinate frequencies times \(1+2^{-512}\),
by rounding each long interval at the endpoints.

On every resulting rectangle apply the
[two-position upper sieve](quadratic_line_radius_strip_singular_grid_cmspinoddeislocal.md)
to the remaining split primes. Both labels have no
factor there up to \(2^J\). Each line difference
still has common scale \(3DL\) invertible at these
primes. Thus the displacement norm and the
constant, axis and mixed error estimates still apply.
In the notation of that calculation the new area
exponent has lower bound
\[
 S=2W-36-2(3\cdot512+2048\cdot11)-2=109951834 .
\]
Put \(\Omega=2^{19}+\lfloor(2W+2)/20\rfloor\).
The largest of
\[
 5+2J+23\cdot27-S,\quad 5+24\cdot27+W-S,\quad
 6+(2J+575\cdot27+26+\Omega-S)/2
\]
is below \(-55000\). Averaging these conditional
errors over residues costs no extra factor. There
are at most \(2^{1024}\) ideals with \(n\le2^{512}\)
by \(\tau(n)\le n\), and fewer than \(2^{52}\)
ordered slot pairs. The combined sieve error is
below \(2^{-512}\). The \(2^{-512}\) relative
rounding loss on the main term also fits inside
the additive debits in (1). For instance the
summed main terms before multiplying by \(C<1\)
are bounded by \(2^{54}\) from the slot count
and the displayed coefficients in (1).

## Local factors of the mixed upper

Write \(h=i'-i,\ t=j'-j,\ A=3q/(4B)\).
At split \(p\) take \(\rho^2=2\bmod p\). The two
split coordinates \(x'\pm\rho y'\) are independent
in the frozen residue box, also at prime powers
by lifting the roots. For one sign set
\[
     c=[h\pm\rho At=0\bmod p],\quad
     u=\frac1{p-1},\quad a=\frac1{p^2-1},\quad
     \beta=(1+u)a .
\]
In the [twofold harmonic lower](quadratic_line_radius_strip_singular_grid_cmspinoddpairprice.md),
freezing this sign removes its two degree-one
Euler factors. Multiply its local density by
\((1-1/p)^{-2}\) to charge these removals.

* If the sign has exponent zero in \(\mathfrak a\),
  both coordinates for this sign must be units.
  The corrected fraction is
  \[
     f(c)=\frac{1-2/p+c/p}{(1-1/p)^2}
             =1-u^2+(u+u^2)c .
  \]
* For exponent \(e>0\), the second coordinate must
  have valuation exactly \(2e\). The first must
  be a unit, which now precludes \(c=1\).
  The corrected fraction is
  \((1+u)p^{-2e}(1-c)\). Summing over \(e>0\)
  gives \(\beta(1-c)\).

For \(p\le2048\) keep both corrections as written.
Above 2048 use \(1+uc\) for zero exponent, valid
both when frozen on account of the opposite sign
and when unfrozen by the earlier collision bound.
For positive exponents drop \(1-c\) and use \(\beta\)
in their sum. Off the diagonal all collisions lie
below \(2^{45}\), by the nonzero integer displacement
norm in the grid proof. Set \(c=0\) above this
limit, also for the formal extensions of the
arithmetic averages. For an inert \(p\ge5\) the
factor for exponent \(e>0\) costs at most \(p^{-4e}\)
from the two divisibilities, in addition to the
inert Euler factors already in \(C\).

For fixed \(t\) let \(D_0(h)\) be the product of
the baseline factors, with both signs of each split
prime and no inert factors. Let \(D_1(h)\) be
the product after adding all the positive-exponent
terms to the local baselines, including the inert
geometric series. Then the respective upper factors
for distinct positions are \(D_0\) and \(D_1-D_0\).
The difference here deletes the **same baseline**
in the expansion over all ideals. All remaining
terms are pointwise nonnegative and extending the
small-cofactor sum only enlarges the upper.

### Complete means over the displacement

For \(p\le2048\) write \(s_p=u+u^2\). The baseline
and the enlarged factors are
\[
        1+s_p(c-1/p),\qquad
        1+a+(s_p-\beta)(c-1/p).
\]
The centered indicators of the two signs have
covariance \(\kappa=(p-1)/p^2\) if \(p\mid At\)
and \(-1/p^2\) otherwise. Consequently the local
baseline mean over \(h\bmod p\) is \(1+s_p^2\kappa
\le1+u^3\). The local excess mean is
\[
 (1+a)^2-1+\big((s_p-\beta)^2-s_p^2\big)\kappa
             \le ((1+a)^2-1)(1+u^3).
\]
Indeed for the negative covariance the added
correction is at most \(2s_p\beta/p^2=2au^3\).
For \(p>2048\) the baseline mean is at most
\(1+r_p/p\), with \(r_p=2u+u^2\). The increment
is bounded by this same upper times
\((1+\beta)^2-1\), since the baseline factors
are individually at least one.

By CRT the global means are bounded by \(U\) and
\(U V\) for \(D_0\) and \(D_1-D_0\), where
\[
 \begin{aligned}
 U&=\prod_{\substack{p\le2048\\p\ {\rm split}}}(1+u^3)
    \prod_{\substack{p>2048\\p\ {\rm split}}}(1+r_p/p)
          <1.0064,\\
 1+V&=\prod_{\substack{p\le2048\\p\ {\rm split}}}(1+a)^2
       \prod_{\substack{p>2048\\p\ {\rm split}}}(1+\beta)^2
       \prod_{p\ge5\ {\rm inert}}(1-p^{-4})^{-1}
           <1.062974 .
 \end{aligned}
\]
For \(U\), charge 7, 17 and 23, then
\(\sum_{j\ge15}(2j)^{-3}\) for the remaining small
primes. For the tail use \(r_p/p<2/(p-1)^2\)
and sum over all integers above 2048. For \(V\)
the original [cofactor product](quadratic_line_radius_strip_singular_grid_cmspinoddeislocal.md)
is \(1+C_F<1.062972898\). The only change is
\((1+\beta)/(1+a)=1+1/(p^2(p-1))\) above 2048,
costing at most \(1/2047^2\) in the logarithm
even with both signs. Use \(\exp(x)\le1/(1-x)\)
for these positive upper bounds less than one.

### Rounding the arithmetic averages

Expand both products as combinations of residue
indicators in \(h\). Fixing \(t\) makes each
intersection empty or one class modulo a split
squarefree integer. For \(D_0\) the coefficients
are positive and their sum is at most
\(\prod_{p\le2^{45},\ {\rm split}}(1+u)^2<26\)
by the [active-prime mass bound](quadratic_line_radius_strip_singular_grid_shortscan.md).
For \(D_1-D_0\) use the sum of absolute coefficients.
At one sign the increment has absolute coefficient
sum at most \(2\beta\), at most \(2a\) times the
baseline coefficient sum \(1+u\). Above \(2^{45}\)
use \(\beta\le2a\) against baseline one. Expanding
with at least one increment gives the absolute upper
\[
 26\left(\prod_{p\ {\rm split}}(1+2a)^2
          \prod_{p\ge5\ {\rm inert}}(1-p^{-4})^{-1}-1\right)
 \le 26((1+C_F)^2-1)<3.38 .
\]
Merging coincident classes at the same prime or
eliminating empty intersections cannot increase it.

Use the actual enlarged cell list for each target
row, consisting of at most four step-three runs.
For a fixed source and target row the count in
each class of modulus \(d'\) differs from the
actual list length divided by \(d'\) by at most
four. For \(D_0\) in the source row the diagonal
occurs in every class and deleting it improves the
upper error to three. For \(D_1-D_0\) include
the diagonal in this finite majorant and use the
two-sided discrepancy with absolute coefficients.
This is legitimate because the difference is
pointwise nonnegative there as well. First complete
the signed expansion against the **actual** list
length. Only then replace it by the available upper.
Sum over sources and average over phase slices
to get (1).

The same argument permits the [centered clipping](quadratic_line_radius_strip_singular_grid_cmspinoddeislocal.md)
\(|x|<y,\ X/8\le N<X\). Use the corresponding
enlarged cell lists in the bands and their new
\(M_z\). The displacement span is no larger and
each row still has at most four step-three runs.

## What can be charged on a parity stop

Let \(w\in[0,1]\) be continuation success after
an even answer. For an ideal parity read with an
odd answer followed by decoding any one odd slot,
the gain over continuation is bounded below by
\[
   (1-w)\big(Z-Z(Z-1)\big)-w F
                        -\max(1-2w,0) ZF .
\]
For \(Z=F=1\) the answer is even and the gain is
zero. For \(Z=1,F\ge2\) the right side is at
most \(-w\). For \(Z\ge2\) its prime term is
nonpositive, and \(F=0\) can only give a gain or
continuation. The cases with \(Z=0\) follow by
charging \(w\) per false slot. Add a separate
exception debit for any omitted prime, distance
failure or nonideal read. This prices the bounded
events jointly without assuming independence.
The selection of the stopping schedule and the
cost of acquiring its answers are separate.

## Scalar and local replay

~~~python
from fractions import Fraction as Q
from math import isqrt
from quadratic_line_radius_strip_singular_grid_cmspinoddeislocal import (
    LEVEL, W, multipliers, pair_coefficient,
)

area = 2*W-36-2*(2048*11+3*512)-2
omega = (1 << 19)+(2*W+2)//20
assert 6+Q(2*LEVEL+575*27+26+omega-area, 2) < -55000
u_bound = Q(10064, 10000)
mixed = Q(62974, 10**6)
mass = Q(338, 100)
log_bound = sum(Q(1, (p-1)**3) for p in (7, 17, 23))
log_bound += (Q(1, 15**3)+Q(1, 450))/8+Q(2, 2047)
assert 1/(1-log_bound) < u_bound
false = multipliers()[1]
assert 1+false < Q(1062972898, 10**9)
assert (1+false)/(1-Q(1, 2047**2)) < 1+mixed
assert 26*((1+false)**2-1) < mass

for p in (7, 17, 23):
    rho = next(z for z in range(p) if (z*z-2) % p == 0)
    u, a = Q(1, p-1), Q(1, p*p-1)
    beta = (1+u)*a
    base, all_powers = [], []
    for delta in range(p):
        # The second coordinate is w, the first w-delta.
        units = sum(w % p != 0 and (w-delta) % p != 0 for w in range(p))
        squares = sum(w % (p*p) == 0 and (w-delta) % p != 0 for w in range(1, p**3))
        baseline = Q(units, p)*(1+u)**2
        first_power = Q(squares, p**3)*(1+u)**2
        assert baseline == 1-u*u+(u+u*u)*(delta == 0)
        assert first_power == (1+u)*(delta != 0)/(p*p)
        base.append(baseline)
        all_powers.append(baseline+first_power/(1-Q(1, p*p)))
    for t in range(p):
        def averaged(values):
            return sum(values[(h+rho*t) % p]*values[(h-rho*t) % p] for h in range(p))/p
        standard = averaged(base)
        assert standard == (1+u**3 if t == 0 else 1-u**4)
        assert averaged(all_powers)-standard <= (1+u**3)*((1+a)**2-1)
    print("Prime, shifts, two-sign displacements", p, p, p*p)

q, bands = 1 << 14, 8
linear = square = 0
for z in range(256):
    count = 0
    for j in range(bands):
        top = q*(256*bands+3*(256*j+z+1))
        cells = 1+isqrt(2*top*top)//(1024*bands)
        count += 2*((2*cells+2)//3)
    linear += count
    square += count*count
constant = pair_coefficient()/256
old = constant*(multipliers()[2]*square+26*(4*bands-1)*linear)
zz = constant*(u_bound*square+26*(4*bands-1)*linear)+Q(1, 1 << 256)
zf = constant*(u_bound*mixed*square+4*bands*mass*linear)+Q(1, 1 << 60)
print("Original main, factorial bound, mixed bound", *map(float, (old, zz, zf)))
~~~

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -c 'from pathlib import Path; exec(Path("quadratic_line_radius_strip_singular_grid_cmspinoddeismixed.md").read_text().split("~~~python")[1].split("~~~")[0])'
~~~

All 47 one-coordinate shift tests and 867 two-sign
displacements passed. The first square-power test
counted nonzero multiples of \(p^2\) modulo \(p^3\)
and verified exclusion on a coincident sign. The
rational upper inputs at \(s=14,b=3\) gave
.0005525898663818674 and .00003500133474452762 when
displayed as floats. One low-priority replay used
**.05 M4 CPU seconds**, .06 wall and 18,153,472
bytes peak RSS. No production powers, accelerator,
cloud or fitted ranking. The local tests do not
estimate the actual joint mark frequencies.
