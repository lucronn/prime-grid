# Simultaneous prime errors for all center classes

## Claim · 2026-12-19

The [pure dilation argument](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarypure.md) originally
charged the worst progression error to a single fixed
center class. Try varying the center over the admissible
classes while keeping the dyadic scale and the wheel.
A separate error of size \(\sqrt X\) in **every** class
would erase the gain. The following conditional bound
allows a single squared error budget for the entire
modulus. This parallels the earlier [smoothed character
estimate](quadratic_line_radius_strip_singular_grid_cmspinoddeisternarybranch.md),
now applied to ordinary sharp intervals with log weights.

Let \(X=2^{332981292}=2^{2K}\), \(1\le m\le X\)
and \(X/2^{35}\le a\le b\le X\). Assume GRH for all
Dirichlet \(L\)-functions. For one common interval
\((a,b]\), put
\[
 E_r=\sum_{\substack{a<p\le b\\ p=r\bmod m}}\log p
      -[(r,m)=1](b-a)/\varphi(m).
\]
Then
\[
            \left(\sum_{r\bmod m}|E_r|^2\right)^{1/2}
                         < 2^{105}\sqrt X .                 \tag{1}
\]
All endpoints may be real. The uniformity in the endpoints
allows partial summation and integration. The conclusion
requires a common interval at each use. One can restrict
the nonnegative square sum to any subset of classes.

## Smooth a single endpoint by at most a square root

For \(X/2^{35}\le x\le X\) take \(\epsilon=X^{-1/2}\).
Average the weighted count with von Mangoldt coefficients
and primitive character \(\chi\) of conductor \(f\mid m\)
at endpoints \(x(1+u\epsilon)\) for \(0\le u\le1\).
This changes the sum by at most
\((\sqrt X+1)\log(2X)\). The associated Mellin kernel is
\[
 K_\epsilon(s)=\frac{(1+\epsilon)^{s+1}-1}
                     {\epsilon s(s+1)}
       =\frac1s\int_0^1(1+u\epsilon)^s\,du .
\]
Mellin inversion on the line two gives the integral of
\(-L'/L(s,\chi)x^s K_\epsilon(s)\) with measure
\(ds/(2\pi i)\). The averaged cutoff is continuous,
with absolute convergence on the initial line.
For \(1/4\le\Re s\le2,\ t=\Im s\),
\[
 |K_\epsilon(s)|\le 2^7\min\{(1+|t|)^{-1},
                                  \sqrt X(1+|t|)^{-2}\}.
                                                               \tag{2}
\]
Shift to \(1/4\), crossing only the nontrivial zeros
and the pole at one for the trivial primitive character.
The latter gives \(x(1+\epsilon/2)\).

## Explicit bounds for the contour

Use the completed-function estimate from the
[smoothed proof](quadratic_line_radius_strip_singular_grid_cmspinoddeisternarybranch.md)
with \(L=m\), including the factor \(s(s-1)\) for zeta.
For \(U(t)=\log(2X(3+|t|))\) it gives
\[
 \sum_{\rho=1/2+i\gamma}\frac{3/2}{9/4+(t-\gamma)^2}
                        \le 100 U(t).
\]
Indeed the completed logarithmic derivative at \(2+it\)
has this real part by reflection, Hadamard factorization
and GRH. Its conductor term, gamma derivative, absolutely
convergent logarithmic derivative and the two rational
terms in the zeta case give the displayed upper. This
bounds the number of ordinates within distance one of
\(t\), with multiplicity, by \(2^8 U(t)\).

On the new line compare the completed logarithmic
derivative with its value at \(2+it\). Each reciprocal
difference is at most
\[
 \frac{7/4}{|1/4+it-\rho|\,|2+it-\rho|}
                   \le\frac{11}{9/4+(t-\gamma)^2}.
\]
The additive Hadamard constant cancels. Removing the
completion gives \(|L'/L(1/4+it,\chi)|<2^{14}U(t)\).
For example the digamma factors at \((s+\kappa)/2\),
\(\kappa=0,1\), have real argument at least \(1/8\).
Split their series at \(\lceil2(|t|+3)\rceil\).
The initial harmonic sums, including the first reciprocal
at most eight, and the tail bounded by
\(2|z-1|\sum_{n>2(|t|+3)} n^{-2}\) at argument \(z\)
cost below \(40+8\log(3+|t|)\). The rational terms
at zero and one are bounded on both comparison lines.
For the horizontal segments choose upper and lower
heights tending to infinity in consecutive unit intervals
at distance \(\gg 1/U(t)\) from all ordinates. Such
choices follow by the unit count. The same subtraction,
separating the ordinates within one, costs \(O(U(t)^2)\)
there, which tends to zero after multiplication by the
kernel's quadratic decay at fixed \(X\).

For explicit summation use bands
\(2^j\le1+|t|<2^{j+1}\), \(j=0,1,\ldots\).
Each can be covered by at most \(2^{j+2}\) unit
intervals, and on these intervals
\(U(t)<2^{30}(1+j/K)\). By (2) the sum over zeros
of the absolute kernel values and the integral of
\(|K_\epsilon L'/L|\) on the new line are each below
\[
  2^{7+2+14+30}
  \sum_{j\ge0}(1+j/K)\min(1,2^{K-j})<2^{84}.
\]
Here the sum through \(K\) is below \(2(K+1)\)
and the remaining geometric tail is below four.
The zero terms have multiplier \(\sqrt x\) and
the vertical integral has multiplier \(x^{1/4}\).
Going back to a sharp endpoint also costs at most
\(\sqrt X/2\) in the pole contribution. Prime powers
beyond the first cost at most \(\sqrt X\log X\)
by counting prime bases. For a character induced
modulo \(m\), removing the missing primes costs at
most \(\log m\). In particular for every character
modulo \(m\),
\[
 \left|\sum_{p\le x}\chi(p)\log p-[\chi=1]x\right|
                            <2^{100}\sqrt X .
\]

## Orthogonality and use in the row estimate

Subtract two endpoints, transform on the reduced
residue group and apply Parseval. The sum of the
squared errors over units equals \(1/\varphi(m)\)
times the sum of the squared character errors,
hence is below \(2^{202}X\). The total weight of
primes in nonunits is at most \(\log m\), proving
(1). For slightly staggered progressions, move each
endpoint to a common one within a modulus step. This
moves at most one prime per endpoint in its class.
If the main-term lengths are unchanged, this adds
at most \(2\sqrt m\log X\) in norm. Even allowing
two extra steps of main length costs at most
\(2\sqrt m\,m/\varphi(m)\), harmless since
\(m/\varphi(m)\le2(1+\log m)\).

At any denominator \(q\), the pair proof uses
modulus \(m=Lq\). For distinct fixed residues
\(C\bmod L\) the sets \(C+Ll\bmod Lq\),
\(0\le l<q\), are disjoint. Orthogonality in
the additive numerator over \(l\bmod q\) costs one
factor \(q\) in squared norm across **all** center
classes. Partial summation with a common length
costs the same bounded-variation multiplier on
the vector norm by the triangle inequality. Thus
one can sum errors before dividing by the number
of sampled classes in the [averaged plan](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryaverage.md).
No conclusion about a prescribed individual class
beyond the original error is used. This is a paper
estimate without large arithmetic or measurements.
