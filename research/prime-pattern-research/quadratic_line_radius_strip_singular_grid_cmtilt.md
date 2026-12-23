# Can a common unit remove the next variation in the roots?

## Protocol · 2026-12-19

The observed orders of
\(\gamma_{i+L}/\gamma_i-(1+z)^L\) are \(3L\)
at dyadic spacings \(L=4,8,16\). For a compressed
spectral sum, test whether that term comes from
one further common geometric multiplier. For a unit
\(B=1+z+\beta z^3+\cdots\) the only possible
coefficients before \(4L\) in \(B^L\) are at
degrees zero, \(L\) and \(3L\), with the last
coefficient \(\beta^L\). Compare the coefficient
there across indices and spacings, then test every
intervening digit through \(4L-1\). Work over the
field of four elements. If a digit disagrees, find
the first obstruction and test separate ratios on the
two index parities. If one rate passes, insert it in
the geometric contribution and price the correction.
Use 16 roots to 36 digits for the pilot, then fresh
indices for confirmation. Keep computation local.

### After the quotient pilot

The ratios at spacings four and eight both force
\(B=1+z+z^3\bmod z^4\). At \(4L-2\) a term with
coefficient \(\omega+(i\bmod2)\) survives. Check
the first departure at this exact degree on fresh
indices 24 through 43 at 64-digit precision, including
spacing 16. Compare a common unit on each parity
and an arbitrary ratio per index raised to \(L\).
Even one surviving degree indivisible by \(L\)
excludes the latter. Use the sharp \(3L\) theorem
when available to sum all relative Newton digits
to a common denominator. Check the resulting formula
against direct walks, including one longer case,
and price how many digits are needed by the final
group projection.

## A dyadic rational approximation

Put \(B=1+z+z^3,\ x=z^{2n},\ A=B^n\), and
\(a_i=\operatorname{Tr}_{4/2}(\gamma_i^n)\).
For odd \(n\) and dyadic \(L\ge4\) the
[three-block proof](quadratic_line_radius_strip_singular_grid_cmjetthree.md)
implies
\[
        a_{i+L}=A^La_i\bmod z^{3L+1}.
\]
Indeed \(B^L=1+z^L+z^{3L}\), and multiplying the
last term by the constant \(\omega\) gives the
exact leading translated error. Hence the trace has
the rational approximation in the first \(L\) units
\[
 P_L(z)=\frac{z^n}{(1+x A)^L}
       \sum_{i=0}^{L-1} x^i a_i,\qquad
 \operatorname{tr}(\mathcal A^n)=P_L(z)
                      \pmod {z^{(2L+1)n+3L+1}}.              \tag{1}
\]
Here the numerator coefficients are still series.
The denominator repeats each residue class in the
pair index with multiplier \(x^L A^L\). The first
unmatched index is \(L\). All later errors have the
same relative bound and greater absolute order.
For \(n=1\bmod6\), replacing \(B\) by \(1+z\) fails
exactly one degree earlier, because the coefficient
of the first error is
\(\operatorname{Tr}_{4/2}(n\omega^n)=1\).
One may also write the exact update
\[
 P_{2L}+P_L=\frac{z^n x^L}{(1+x A)^{2L}}
             \sum_{i<L} x^i(a_{i+L}+A^La_i).
\]
A fast procedure could target this sum as a whole.

### Periodicity of relative Newton digits

Let \(b_r=\Delta^r a_0,\ \alpha=1+A\) and
\(u_i=A^{-i}a_i\). Since \(n\) is odd, \(\alpha\)
has order one. The [Newton formula](quadratic_line_radius_strip_singular_grid_cmstride.md)
gives the normalized coefficients
\[
 H_r=b_r/\alpha^r=\sum_{k\subseteq r}
                  (A/\alpha)^k\Delta^k u_0 .
\]
These are integral. For \(k=1\) the constants cancel,
and for \(k=2,3\) the translated gap-two bound gives
order at least four before division. For \(k\ge4\)
let \(J\) be its highest bit. Since
\(\Delta^J u_i=O(z^{3J+1})\), every such summand
has order at least \(3J+1-k\ge J+2\). Therefore
\(H_r\bmod z^{L+2}\) has period dividing \(L\)
for every dyadic \(L\ge4\).
The stronger absolute approximation (1) also follows
by using the period-\(L\) extension of the first \(L\)
normalized coefficients in the Newton sum
\[
 \frac{z^n}{1+x}\sum_{r\ge0}
                H_r\left(\frac{x\alpha}{1+x}\right)^r.
\]
In fact the resulting numerator over the denominator
in (1) is \(z^n\sum_{r<L}x^r(1+x)^{L-1-r} b_r\).
It has the same \(L\) coefficients as the direct
numerator by the binomial identity and
\((1+x)^L=1+x^L\). Thus the two extensions coincide.

## The first obstruction to a single geometric multiplier

On the pilot and fresh ranges the direct quotient was
\[
 \frac{\gamma_{i+L}}{\gamma_i} =
 B^L+\big(\omega+(i\bmod2)\big)z^{4L-2}
                                      \pmod {z^{4L-1}}
\]
for every tested \(L=4,8,16\). In the pilot the
available spacings were four and eight. The 32 fresh
checks at indices 24 through 43 included 16, 12 and
4 comparisons at the three spacings. The term at
\(4L-2\) is incompatible with an \(L\)-th power
of **any** integral series in \(z\) because \(L\)
does not divide that degree. Even choosing the unit
separately at each index fails this control. This
gives a finite obstruction to an exact geometric
formula. The subsequent [four-block proof](quadratic_line_radius_strip_singular_grid_cmjetfour.md)
establishes this quotient law at every dyadic gap
\(L\ge4\). The bound on each summand for \(k\ge4\)
therefore improves to \(4J-2-k\ge2J-1\), so the
same period suffices modulo \(z^{2L-1}\).
For \(n=1\bmod6\) it gives the sharp error
of (1) at degree \((2L+1)n+4L-2\). The first unmatched
term has coefficient
\(\operatorname{Tr}_{4/2}(\omega^{n+1})=1\), and every
later index starts higher. For odd lengths in the
other classes that degree is a lower bound.

At the actual lag-22 length the smallest dyadic \(L\)
certified by (1) for precision \(D=2^{166096398}\)
is \(2^{166096369}\), since
\(2^{29}<2n<2n+3<2^{30}\) and \(n+1\) is tiny
compared to \(D\). Rounding to a dyadic length gives
the same block size as plain truncation there, even
with the sharper error degree.
The group functional can use the last additive digit
at every address. A dense use of (1) also requires
the first unit to \(D-n\) digits, so (1) alone gives
no affordable price at the scheduled height.

## Checks and cost

The [replay](quadratic_line_radius_strip_singular_grid_cmtilt.py)
verified both equivalent numerators, 886 predicted
additive digits and 864 group slots, including 112 at
length 25, against direct closed walks. At \(n=1\),
\(L=4\), the linear shift first failed at degree 21.
The cubic shift first failed at 23. Using that last
approximation without the precision cutoff broke
seven digits through degree 31.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmtilt.py
~~~

The pilot, longer quotient comparison and full replay
used .17, 1.22 and 1.27 M4 CPU seconds respectively.
Total **2.66 M4 CPU seconds**, 2.71 summed wall, peak
RSS 20,774,912 bytes. Independent review checked
the period of the relative Newton coefficients and
the precision bound. No production-size powers,
candidate screening or accelerator. A further test is
to price a correction depending on the first derivative
of the eigenvector, as suggested by the parity of the
index in the observed error.
