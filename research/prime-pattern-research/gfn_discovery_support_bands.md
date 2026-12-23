# A different four-sign rule in every factor-size band

## Protocol · December 21, 2026

The [fixed profile argument](gfn_discovery_support_signs.md) leaves
height-dependent rules open. Extend the candidate-specific functions
to each doubling of the prime position above X = 13·2⁸⁰, with a
different function for each of the 256 residues of k modulo 256.
Keep normalization within each band and residue. Try to prove a
relative yield limit below 1.005× when keeping 15/16. At an illustrative
inventory of 1,673,666, ask whether the best reduction of the nominal
1,562,424 jobs stays below .5% even when a smaller quota is allowed.
Assume the same Dirichlet GRH hypotheses extended to all the new
inducing characters. State the additional probability calibration.

Use the Fourier norm of the weighted subgroup rather than charging
each residue separately. Use the actual bounds on the conductor of
each nonempty product. A scalar pilot at initial ramp width 10⁻⁶
suggested an absolute log bound .038684. A wider 4·10⁻⁵ initial
ramp gave .033660, sufficient for the second comparison. Check both
by interval arithmetic, including partial last bands. Check finite
Fourier identities, incompatible signs, degenerate square classes
and the integer crossings. Use independent arithmetic and keep the
maximum saving in this mechanism distinct from an observed speedup.

## Result

Under the assumptions below, at least **1,555,226 / 1,571,979**
initial tests are necessary in the equal-height illustration. The
model permits at most .461% / .396% fewer tests. The strongest
allowable rule here can differ for every candidate, every doubling
of q and each of 256 index classes. Information beyond these four
signs, concentration within a single such class and changes to the
normalized mean are outside the calculation. The [observed holdouts](gfn_discovery_support.md#fresh-comparison)
check an actual classifier on smaller integers.

### Profiles and projection

Use the [same signs and square exceptions](gfn_discovery_support_signs.md#which-signs-occur-on-complete-residue-classes).
Let \(A=2^{24}, K=13\cdot2^{56}, X=AK\), and for band j use
\([x_j,\min(2x_j,Y))\), \(x_j=2^j X\), stopping at any finite
\(Y>X\). At each \(q=1+Ak\) prime in that band, the local exclusion
probability changes from \(1/(2k)\) to \(g_{j,k\bmod256}(s(q))/(2k)\).
Each g is nonnegative with mean one on the attainable sign cube of
size \(2^m\), m equal to 3 or 4. For each row allow even a choice
made after seeing all the signs. The bound holds for every collection
of profiles. Form \(Z_B\) by multiplying the ratios of the associated
local survival probabilities.

The additional k resolution is compatible with the [limiting
prime-root calculation](gfn_discovery_support_signs.md#the-training-exponent-has-a-special-identity).
With its notation the extension from \(E=\mathbb Q(\zeta_A)\) to
\(\mathbb Q(\zeta_{256A})\) has cyclic group of order 256, generated
by \(1+A\) since \(v_2((1+A)^{2^j}-1)=v_2(A)+j\). The intersection
with the elementary abelian sign extension is cyclic of exponent
at most two and contains \(E(\sqrt{\zeta_A})\), so equals that
quadratic field. For \(L=A/2\ge8\), fixing k modulo 256 fixes the
first sign and gives the other eight combinations equal limiting
frequency by Chebotarev on the compositum. This statement averages
over changing primes and roots. The normalization for a fixed B
is an additional model assumption.

As in the fixed-profile argument, the error in replacing log \(Z_B\)
by the sum of \(-A(g-1)/(2q)\) is below \(34/(K-1)\). For each
nonempty subset S of signs, let \(f(k)\) be its coefficient in the
sign expansion of \(g_{j,k\bmod256}-1\) on the current band.
Nonnegativity and normalization give \(|f|\le1\). The product sign
is \((q/d_S)\) with odd squarefree \(d_S>1\). For the other weight
put \(M=256A\), and on the unit group modulo M define
\[
 W(u)={\bf1}_{u\equiv1\bmod A}\,f((u-1)/A)
\]
where the value is zero off the indicated subgroup. There are 256
unit classes in its support at most. For the Fourier expansion on
this finite group with coefficients averaged over the unit group,
Parseval and Cauchy–Schwarz give
\[
 \sum_\xi |\widehat W(\xi)|
 \le\sqrt{\varphi(M)\sum_\xi |\widehat W(\xi)|^2}
 =\sqrt{\sum_u |W(u)|^2}\le16 .
\]
Every character multiplied by the odd Jacobi character now induces
a nonprincipal primitive character, with conductor below
\(2^{32+w_S}\). Here \(w_S\) sums the respective widths 36, 40,
40 and 80 of the odd parts. Assume GRH for these primitive twists.

### Summing all bands

Use the [smoothed explicit formula](gfn_sign_tail.md#smooth-explicit-formula)
with \(r=1/\sqrt2,\ h_j=h_0 r^j,\ T_j=40/h_j\). Let
\[
 D_S=((32+w_S)\log2-\log\pi+\log(3/2))/2+1.2 .
\]
This majorizes the logarithmic derivative allowance at two. The
high part of the zero integral uses \(D_S+\tfrac12\log(2u)\).
The bound for one endpoint z, before multiplication by the Fourier
norm, is
\[
 \frac A{2\log z}\left(\frac{C_j}{\sqrt z}
         +\frac1{z(1-z^{-2})}\right),\qquad
 C_j=\frac{3D_S\arctan(2\sqrt2)+(D_S+\log(2)/2)\log T_j+
                      (\log T_j)^2/4}{\arctan(20)} .
\]
Replace both logarithms of endpoint heights by \(\log X\). The sum
of nontrivial terms is at most
\[
 \frac{A(1+r)}{2\sqrt X\log X}\sum_{j\ge0} r^j C_j .
\]
In a full band the endpoints have relative weights 1 and r. In the
final partial band n both weights may be one. Since \(C_j\) increases,
the infinite sum from n onward covers at least
\((1+r)C_n r^n/(1-r)>2 C_n r^n\). The same argument with ratio
1/2 bounds the trivial terms by \(3A/(2X\log X(1-X^{-2}))\).
The kernel is quadratic in j. The [checker](gfn_discovery_support_bands.py)
sums it exactly using the first three geometric moments.

Primitive induction can change only powers of two, costing
\(A/x_j\) per character per band. After projection the weight
again has magnitude at most one on progression entries and
vanishes elsewhere. Thus the Fourier norm multiplies the zeros
and primitive adjustment. The subsequent [ramp and prime-power
charges](gfn_sign_tail.md#recovering-sharp-endpoints-and-rational-primes)
per subset in band j are at most
\[
 1.00005h_j+A/x_j,\qquad A/x_j+1/\sqrt{x_j},\qquad
 3A/(2x_j^{2/3}).
\]
The bound for a partial last band uses only that its upper endpoint
is at least its lower endpoint. Summing these geometrically and
allowing all fifteen subsets covers deletion of a constant sign.

| Initial h | Absolute log bound, rounded up | Max ratio R, rounded up | Lift at retained fraction ≥15/16 |
| ---: | ---: | ---: | ---: |
| .000001 | .038683891 | 1.080440 | ≤1.004675× |
| .00004 | .033659316 | 1.069637 | ≤1.004086× |

### Jobs at fixed supply

The ratio R is the exponential of twice the absolute log bound.
For weights proportional to the multipliers with a common baseline,
any retained fraction t has mean relative to the entire pool at
most \(R/(tR+1-t)\). This follows by giving the discarded group
the smallest allowable weight compared with the retained mean.
It applies to expected prime counts with that probability calibration.

For a separate discovery calculation, set the actual inventory to
\(P=1,673,666\) for illustration, close to the [projected expected
supply floor](gfn_wave_fifth.md#what-the-fifth-count-measures).
Assume independent prime outcomes and conserve the total of
\(-\log(1-p_i)\), taking those log exposures proportional to the
weights. A uniform baseline requiring \(n_0\) tests at fixed gross
odds now needs at least
\[
 \left\lceil\frac{n_0}{1+(R-1)(1-n_0/P)}\right\rceil
\]
tests. Indeed the best n tests contribute at most
\(nRP/(P+(R-1)n)\) units of average exposure. Use the two
[budget quotas](gfn_wave_grant_limit.md#result) for \(n_0\).
For an inverse-height sensitivity multiply R by
333192839/332192807. Use the unrounded 192-bit enclosures.

| Exposure spread | Uniform jobs | Minimum | Maximum reduction | Supply crossing for .5% |
| --- | ---: | ---: | ---: | ---: |
| Signs | 1,562,424 | 1,555,226 | 7,198 (0.4607%) | 1,683,941.43 |
| Signs | 1,578,221 | 1,571,979 | 6,242 (0.3955%) | 1,700,967.04 |
| Signs and width | 1,562,424 | 1,554,895 | 7,529 (0.4819%) | 1,678,172.84 |
| Signs and width | 1,578,221 | 1,571,691 | 6,530 (0.4138%) | 1,695,140.13 |

The last column solves the continuous inequality at .995 times the
uniform jobs. A larger realized supply can weaken this ceiling.
An expected supply floor cannot impose that fixed inventory. This
calculation uses gross odds and gives away scoring costs. The
physical delivery and proof model requires separate treatment.

## Reproduction

Run gfn_discovery_support_bands.py with the [offline one-thread
prefix](gfn_direct_sass.md#reproduction). The M4 run used .26 CPU /
.35 elapsed seconds, peak RSS 65,699,840 bytes. It checked 2,392
small progression cases on two bases, including a constant sign,
the incompatible first sign, extreme normalized profiles and
Fourier reconstruction. Independent ball sums reproduced both
log bounds and both equal-height job crossings in .07 CPU / .12
elapsed seconds, peak 28,901,376 bytes. No hardware time credit.
