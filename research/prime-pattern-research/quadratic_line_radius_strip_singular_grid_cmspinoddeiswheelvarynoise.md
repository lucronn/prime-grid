# Semiprime false marks after observing the whole pool

## Paper test · 2026-12-19

Use the [172 preassigned draws](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelearlypool.md)
at wheel exponent 23. At each retained position use a
binary mask on paired slopes in the ordinary positive-pair
sum for \(r^2+6z^2=N=h^2-2t^2\). The mask can differ
at every slot and can use the permitted observations of
**all** the draws simultaneously. Test whether changing
the harmonic orders across positions can bring the event
of any false mark under the earlier allowance of .000226.
This is the event before pooling or cancellation. It counts
marks even on paths the decoder will skip.

Take exactly the observations of the
[geometric comparison](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarygeometry.md),
including the whole clipping pattern, slot index, sign,
the \(B\)-bit prefixes of the normalized height, every
signed address and every norm, low dyadic coordinates
and optionally the whole odd wheel.
Write \(B\) for fractional prefix length, \(Q\ge8\)
for dyadic coordinate precision, \(P\ge4\) for the
dyadic slope period, \(R=4\delta M^2\) when the wheel
is observed and 1 otherwise. Use fixed maximum resolutions
per width, allowing coarser ones by projection, with
\[
 S=2B+\log_2(PQR)\le16990000,\qquad \log_2P\le9000000.       \tag{1}
\]
For example, the full wheel, \(B=1000000\) and
\(P=Q=2^{1000000}\) fit. Allow independent training
and random coins. Each decision at a position must be
a function of the listed current-row features once all
other draws and coins are fixed. In particular the
current row's hidden prime labels, representations or
test results are unavailable for mask selection.

Assume the GRH hypotheses of the
[angular semiprime count](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarygroup.md)
with no extra norm bits and the [joint character estimate](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryjoint.md),
using the indicated finite ray fields and primitive
unitary Hecke characters. No conjecture on pairs of
prime values of polynomials is used.

For a mask of density \(f\) put
\[
 v=f(1-f),\qquad v_*=\frac{127}{16384},\qquad
 \bar v=\sum_i\frac{n_i}{8388518}\,
       \mathbb E_{\text{other draws, coins}}
       \mathbb E_{\text{retained positions at width }n_i}
                       \min(v,v_*).
\]
The inner law is uniform on retained position occurrences
over all possible starts at the indicated width. This
weights a start in proportion to its retained length.

* If \(v\ge v_*\) at every retained position, the probability
  of at least one false mark in the pool exceeds **.00025**.
* Even \(\bar v\ge.96v_*\) gives probability above **.00023**.
  Thus it suffices to use qualifying masks on 96 percent
  of the indicated position mass, with arbitrary masks
  elsewhere.

In particular the first case includes arbitrary nonconstant
combinations of the [binary moments](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarygroup.md)
whose highest active index has at most seven set bits,
with that index and all lower coefficients allowed to
change. The proved weight bound gives
\(1/128\le f\le127/128\). Lifting a smaller period to
\(P\) preserves density and parity.

## Translating the prime count to a product of two primes

Keep the sample parameters
\[
 K=166490646,\quad d=111490646,\quad D=2^d,\quad
 X=T'^2/2>2^{2K-5},\qquad Y=2^{-128}X .
\]
Count only products \(N=pq\) of distinct rational primes
splitting into principal ideals of \(F=\mathbb Q(\sqrt{-6})\)
with
\[
 A=19000000,\quad J=76000000,\qquad
      2^A\le p<2^J,\quad Y/p\le q<X/p .
\]
They exceed the wheel cutoff, \(q>2^J\), and both split
in \(E=\mathbb Q(\sqrt2)\). Demand the usual norm class
\(N=D-1\bmod2D,\ N=1\bmod3\). Use the signed projective
indices \(a,c\bmod P\) of the smaller and larger prime
in \(F\), assigning weight one half to each orientation
including when they coincide. Compatible pairs have
opposite parity.

The [smaller-prime ray calculation](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarygroup.md)
gives, for any one \(a\), with the indicated weights,
\[
 \sum_{\substack{2^A\le p<2^L\\a}}\frac{\mathrm{weight}}p
   =\frac{\log(L/A)}{4P}+O_{\rm abs}(2^{-300}/P),
                       \qquad A\le L\le J .                  \tag{2}
\]
Here \(O_{\rm abs}(z)\) means absolute value at most \(z\).
The endpoint and partial summation error is at most
\((4A\log2+4)2^{-A/2}\), which suffices by (1).

Use \(u=N/X,\ x=\log_{3+2\sqrt2}((h+t\sqrt2)/\sqrt N)\).
For one cell of the geometric mesh of size \(2^{B+180}\)
per axis let \(I\) be its \(u\)-interval and \(b\) its
length in \(x\). Fix the allowed real residue \(\xi\bmod Q\),
the odd residues when revealed, a smaller prime \(p\), and
a compatible signed larger index \(c\). The count of
centered **positions** over \(q\) in this cell, with the
\(F\)-orientation weights on \(q\), is within relative
\(2^{-51}\) of
\[
             \frac{4bX}{pDPQR}
                    \int_I\frac{du}{\log(Xu/p)}.             \tag{3}
\]

To justify the translation in (3), prescribe the norm of
\(q\) modulo \(6D\) by dividing the target class by \(p\).
The rational weighted count at \(c\) has main coefficient
\(1/(DP)\) by the finite ray calculation. In
\(\mathbb Q(\sqrt2,\sqrt{-3})\), for each of the two
choices of a real prime ideal over \(p\), multiply the
real ideal over \(q\) by that fixed ideal before applying
the real character projections. This inserts a phase of
absolute value one into each character, since the small
prime is coprime to all conductors. The finite signed
\(F\)-condition still acts on the ideal over \(q\) alone.
All four pairs of real and imaginary ideal choices over
\(q\) are present.

In the constant angular term, sum over **both** real
ideals over \(p\). Of the four real products over \(pq\),
conjugation pairs them and exactly two admit a totally
positive generator with \(t=1\bmod4\). Each of these
admits the specified \(\xi\) by the free unit orbit at
norm \(pq\). This argument avoids requiring a unique
choice at \(q\) alone when \(q=1\bmod8\). The two positions,
the angular fraction \(2b/Q\), and the odd factor \(1/R\)
give the coefficient in (3). For the last factor, the
nonconstant odd projections stay nonprincipal by the
same local unit argument at the wheel and at three.
Multiplication by a real ideal over \(p\) changes their
values only by phases. A signed \(F\)-index fixed by
conjugation contributes twice with half weight throughout.

For the error apply the [cell estimate](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarygeometry.md)
at radial scale \(X/p\). Allow \(2^{163}\sqrt{X/p}\)
absolute log-weighted error for both real choices.
The main log-weighted mass is at least
\(X/(p\,2^{2B+360}DPQR)\). Its ratio to the error exceeds
\(2^{9000}\) by (1), since
\(\sqrt{X/p}>2^{K-J/2-5/2}\). The radial and angular
smoothing errors are unchanged and
\(\log(Y/p)>2^{27}\). This proves (3) with the stated
slack. The choice of \(p\) changes no conductor, and
the constant term still uses the same finite quotient.

## First moments uniform over the mask family

Write \(G_i\) for the number of the above semiprime
positions in draw \(i\), including unmarked ones. For
each false mark among them give it the analytical weight
\[
        \beta(v)=\min(1,v_*/v)\quad(v>0),\qquad \beta(0)=0,
\]
and call their weighted total \(F_i\). This is a lower
witness for the occurrence of false marks. It requires
no change to the sampling or decoding algorithm.

Given a good geometric cell and the low residue data,
the mask is fixed once the other rows and coins are fixed.
The two positive pairs at \(pq\) have indices
\(\pm(a+c),\pm(a-c)\), counted with multiplicity.
The map from opposite-parity \((a,c)\) to the two odd
signed indices is two-to-one. Thus over the \(P^2/2\)
inputs the mean false bit is \(2v\), and its weighted
mean is \(2\min(v,v_*)\). It is invariant under reversing
either prime orientation. No independence of the labels
within a row has been asserted.

For clarity, use \(1/\log X\) and \(1/\log(Y/2^J)\)
as common lower and upper bounds in (3) before summing
over \(p\). By (2), summing all opposite-parity choices,
\(Q/2\) dyadic classes and \(R\) odd classes gives the
unmarked population coefficient
\[
        \frac{X(1-2^{-128})\log4}{4D}
\]
before the logarithm and the relative arithmetic errors.
For the weighted false marks insert
\(2\min(v,v_*)\) under the uniform average over the
classes and normalized \(du\,dx\). Discard the boundary
cells for a lower, or count all semiprimes there for an
upper. Their normalized area is below \(2^{-130}\).
The [equal-area tiling](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarygeometry.md)
compares this unweighted continuous average of any bounded
observable to the actual retained-position average with
error below \(2^{-100}\), including when odd residues
are hidden. The boundary errors are additive, allowing
arbitrarily small mask support.

Divide by the number of starts
\(H_i=2\delta X C_0/(9Dn_i)\) with
\(C_0=20928507/33554432\). Write \(d_i=n_i/8388518\)
in the following estimates. For \(F=\sum_i F_i\) this gives
\[
 \begin{aligned}
 \mathbb E F &\ge 1.02\log(4)\,\bar v-2^{-80},\\
 \mathbb E(F_i\mid\text{other draws, coins})
          &\le d_i(1.9v_*+2^{-80}),\\
 \mathbb E G_i &\le .95d_i .                                 \tag{4}
 \end{aligned}
\]
Indeed \(9\cdot8388518/(4C_0\delta\log X)>1.022\)
by the [width calculation](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarygeometry.md)
and the corresponding upper with the lower band logarithm
is below 1.04. Replacing that logarithm by
\(\log(Y/2^J)\) costs a factor below 1.30, and
\(1.04\cdot1.30\log4<1.9\). The unmarked coefficient
is half the one multiplying \(v\). These bounds hold
uniformly in the fixed other rows. No union over possible
rules or their number of harmonics is required.

## A longer pair sieve for these semiprimes

Sieving all split primes only up to \(2^A\) wastes the
restriction on the smaller prime. Retain the
[ordered-pair sieve](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelearlypool.md)
at level \(2^J\), except for split rational primes
\(\ell\in[2^A,2^J]\) that are principal split in \(F\).
Every counted semiprime survives. Its large factor exceeds
the full level, and its small factor belongs to the
exception set. These exceptions are all split in \(E\).
The old discrepancy bounds still apply, since
\(J=76000000<76697935\) and they use absolute majorants
over *all* possible moduli with Selberg coefficients
of modulus at most one. The main denominator needs
a new lower bound.

For the odd \(E\)-ideal coefficients \(a_m\), put
\[
 I(t)=\sum_{m\le2^t}a_m/m,\qquad
 D_2(t)=\sum_{mn\le2^t}a_ma_n/(mn),\qquad t\ge0 .
\]
The [twofold lower](quadratic_line_radius_strip_singular_grid_cmspinoddpairprice.md)
and the corresponding elementary upper give
\[
 \frac{.2159^2(t-40)_+^2}{2}
          \le D_2(t)\le \frac{.217^2(t+40)^2}{2}.
\]
Indeed the [odd ideal harmonic expansion](quadratic_line_radius_strip_singular_grid_cmfinite.md)
has inner sum \(\sum_{m\le2^t/r}\chi_8(m)/m\) for odd
\(r\), within \(2r/2^t\) of
\(\log(1+\sqrt2)/\sqrt2\) by summation by parts.
The outer odd harmonic sum is at most \(1+t\log2/2\).
Thus \(I(t)\le.217(t+20)\), and
\(D_2(t)\le.217(\int_0^t I(y)\,dy+20I(t))\)
proves the upper.

Remove all ideals involving any exceptional \(\ell\)
from the twofold sum **before** the ordinary inert,
wheel and collision deletions. Each such occurrence
can be charged by deleting one prime ideal over
\(\ell\) in one of the two copies. The lost sum is at most
\[
 \sum_{\ell\ {\rm exceptional}}\frac4\ell
                       D_2(J-\log_2\ell).
\]
This covers repeated factors too. By (2) summed over
all signed indices, the cumulative harmonic measure
\(\sum 4/\ell\) through \(2^L\) differs from
\(\log(L/A)\) by at most \(2^{-298}\). For the decreasing
weight \((J-L+40)^2\), partial summation therefore
bounds the loss relative to the original lower by
\[
 \left(\frac{.217}{.2159}\right)^2
 \left(\frac{J}{J-40}\right)^2
 \left(\int_{1/4}^1(1-y+40/J)^2\,\frac{dy}{y}
                      +2^{-296}\right)<.37 .
\]
The integral without the shift equals
\(\log4-1-1/32\). The shift costs less than \(2^{-18}\).
All factors subsequently deleted in the
[local sieve proof](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelpair.md)
are handled by their earlier Euler majorants. The
surviving denominator therefore retains at least .63
times its former lower at level \(2^J\).

At the reference level 40,000,000 the sum of the
ordered-pair bounds for these widths was below .983,
including the conservative wheel constants. Scaling
the main bound and allowing the discrepancy separately
now gives
\[
 \sum_i\mathbb E G_i(G_i-1)
 < \frac{.983}{.63}
       \left(\frac{39999960}{75999960}\right)^2
           +172\cdot2^{-256}<.44 .                           \tag{5}
\]
This includes pairs sharing factors or the same norm.
The sieve is used without conditioning on any geometry
revealed to the predictor.

## Dependence within and across draws

The masks can correlate different rows even when the
underlying draws are independent. For \(i\ne j\),
\(F_iF_j\le F_iG_j\), and \(G_j\) is fixed when all
draws other than \(i\) are fixed. Thus (4) bounds the
ordered cross terms by \((1.9v_*+2^{-80})\cdot.95\).
Within a draw, weights lie between zero and one, so
\(F_i^2\le F_i+G_i(G_i-1)\). Combining (4) and (5),
\[
 \mathbb E F^2
  \le .44+(1.9v_*+2^{-80})(1+.95)<.47 .
\]
By Cauchy, for any positive lower in (4),
\[
 \Pr(\text{some false mark})
    \ \ge\ \Pr(F>0)\
    \ge\frac{(1.02\log(4)\,\bar v-2^{-80})^2}{.47}.
\]
The two cases stated above use first-moment lowers
.0109 and .01047 respectively. Debiting at most
\(172\cdot2^{-128}\) for a rejected sampling rank
does not affect either displayed decimal conclusion.

The [ordinary pool price](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarygroup.md)
allows less than .000226 for a replacement debit if it
charges the event of any false mark and keeps the other
terms fixed. This rules out that pricing argument for
the stated mask families. Cancellations and the actual
decoder path could lower the chance of **returning**
a composite. A mask selected from fresh arithmetic on
the current row beyond the listed observations, an
exactly corrected scaled input, or a mask constant
on most positions requires a different analysis.

This is a conditional paper bound. It uses earlier
sieve and geometry constants, with no new arithmetic
jobs, fitted models, candidate tests or proof timings.
An independent reviewer checked the moving real-ideal
translation in (3), deletion before the ordinary wheel
factors in (5), the discrepancy budget and the final
probability constants.
