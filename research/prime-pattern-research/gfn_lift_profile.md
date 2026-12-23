# Higher residue information after the shared GFN sieve

## Protocol · December 21, 2026

Extend the [quadratic study](gfn_sign_tail.md) to the **entire**
two-primary part, then the two- and three-primary parts together.
At each progression prime q above \(2^{79}\) retain the specified
components of the real unit \(b=256D\bmod q\). Randomize the
remaining coprime components independently across primes. Compare
this local product with the random-unit product. The target is
an upper bound on the log gain, since only gains could help choose
candidates. A positive result for the ceiling retires these full
products as a source of 10× enrichment. This receives no primality
or proof credit. It is conditional on the stated L-function GRH.

A researcher derived prospective bounds .0071 and .0305 with
depth-dependent cutoffs. Check **both** independently with outward
arithmetic. Use \(1\le r\le28\) for the two part, \(0\le e\le18\)
for the three part, retaining a nonnegative omitted tail in the
strike sum. Use \(w=2^r3^e,\ h=\min(1,w^2/8192)\) and lower
endpoint \(X\max(1,w/32)^4\). Compare local multipliers with
direct counts in small cyclic groups. Check all units at progression
primes through 4096 for j=3,4,5,7 including simultaneous lifts,
mixed compatible states, missed higher lifts and truncations.
Expose any needed assumptions for a selector that can change
its depth at each prime. Require independent arithmetic on
the two-primary bound. Use no physical candidate tests.

## Conditional result

At \(q=1+Ak,\ A=2^{24},\ X=2^{79}\le q<Y=\sqrt N\),
the exact order condition for divisibility is that the exponent
of b in a generator of the cyclic group be k modulo \(2k\).
Write \(r=1+v_2(k)\). For the dyadic study take e=0 irrespective
of k. For the joint study take \(e=v_3(k)\). Put
\(w=2^r3^e,\ m=w/2\). The residue condition modulo w is m.
Hence the multiplier F of the random-unit hazard \(1/(2k)\)
is w if b is an m-th power and fails to be a w-th power,
and zero otherwise. There is no randomization of the observed
characters in this formula. The unobserved quotient has \(2k/w\)
residues. Compatibility with all revealed components can force
a strike when that quotient is one.

The log of the product ratio is bounded above by
\[
 \frac A2\sum_{X\le q<Y,\ q\equiv1\bmod A}\frac{1-F(q)}{q}+2^{-53}.
\]
Indeed \(\log(1-F/(2k))\le-F/(2k)\le-AF/(2q)\).
For the baseline use \(-\log(1-1/(2k))\le1/(2k)+1/(4k^2)\)
and \(1/(2k)-A/(2q)\le1/(2k^2)\), summing for all
\(k\ge2^{55}\). A forced strike gives ratio zero.

Under the GRH assumptions below the one-sided log bounds
are **.005371 for the dyadic profile** after refinement and
**.0305 for the joint profile**. Thus the complete products
can at most increase the reference rate by factors 1.00539
and 1.03096 respectively, using the unrounded calculations.
They fail the proposed 10× test. This conclusion concerns
the explicit local models. A bound on the posterior probability
of primality given arbitrary features would require an
additional calibration assumption.

## A positive contribution at each valuation

Let \(K=\mathbb Q(\zeta_{Am},\alpha)\), \(\alpha^m=b\).
The odd prime valuations of b have gcd one on the primitive
grid. At each prime divisor of \(m\) some odd valuation
of b is coprime to that prime, at a place outside 2 and 3
since \(3\nmid b\). These valuations are preserved in every
cyclotomic field used here, whose conductor has only factors
two and three. The ramification index on adjoining \(\alpha\)
must clear each denominator \(m/\gcd(m,v_p(b))\). Their lcm
is m. The same argument applies to \(2m\) over the enlarged
cyclotomic fields. In particular \(n=[K:\mathbb Q]=m\varphi(Am)\)
and adjoining the next radical and cyclotomic steps has the
full product degree. K is Galois because it contains the m-th
roots of unity.

Over K let c be the quadratic character for adjoining
\(\zeta_{2Am}\), and d the one for adjoining \(\sqrt\alpha\).
In the joint study let H be the group of characters of the
extension adjoining \(\zeta_{3Am}\). Its order t is two at
e=0 and three otherwise. These characters are independent
by the degrees above, including the new conductor at three
when e=0. At unramified q a degree-one prime of K occurs
exactly when \(q\equiv1\bmod Am\) and b is an m-th power.
There are then n such primes. On all of them c and d
record passage to the next cyclotomic and radical level.
The sign of d is independent of the chosen m-th root
since all m-th roots of unity are squares modulo q.
The conditions \(c=d=-1\) impose the exact two-valuation
of k and compatibility. At three, failure to split at
the next level imposes the exact three-valuation.

For each character take its primitive Hecke L-function
over K, using the Dedekind zeta function for the identity.
Normalize its logarithmic derivative coefficients by n.
At rational primes their formal linear combination
\[
 \frac w4(1-c)(1-d)
 \begin{cases}
  1 & \text{dyadic},\\
  1-t^{-1}\sum_{\eta\in H}\eta & \text{joint}
 \end{cases}
\]
therefore extracts exactly the contribution to F at the
chosen valuation. Its coefficients have absolute sum w
except at \(e>0\) in the joint case, when it is \(4w/3\).
Only the identity has a pole. Including \(A/2\), its pole
weight is \(1/w\) in the dyadic case, \(1/(2w)\) in the
joint case at e=0 and \(1/w\) otherwise. The weights sum
to one over the infinite set of strata. The baseline
uses the degree-normalized zeta of \(\mathbb Q(\zeta_A)\)
with weight one. All poles here refer to the main term
from the negative logarithmic derivative.

## GRH and endpoint accounting

Assume GRH for these zeta and primitive Hecke functions.
For K the polynomial discriminant bound for \(x^m-b\)
and the cyclotomic discriminant give
\[
 \log|\Delta_K|/n\le\log(Am)+\log m+(1-1/m)\log b.
\]
The relative discriminant of a quadratic step divides
the ideal generated by four times its radicand. For cd
use the single radicand \(\zeta_{Am}\alpha\). For the extra
cyclotomic step at three use \(x^2+x+1\) at e=0 and
\(x^3-\zeta_{Am}\) otherwise. By the conductor-discriminant
formula and the bound on the conductor of a product, the
extra normalized log conductor is at most
\(\log4+(\log b)/m\), plus \(\log27\) in the joint case.

Apply the [explicit formula and kernel argument](gfn_sign_tail.md)
per degree. The fields are totally complex with gamma factor
\(((2\pi)^{-s}\Gamma(s))^{n/2}\) up to constants. Complete
the zeta functions with \(s(s-1)\) before using the Hadamard
product. This adds at most \(1.5/n\) at real \(s\ge2\).
The absolute normalized Euler derivative there is at most
\(\sum_{j\ge2}\log j/j^2<1.2\), since each rational prime
power coefficient divided by n has magnitude at most its
rational counterpart. The logarithmic gamma derivative
contributes at most \(\tfrac12\log(s/(2\pi))\).
Use \(D=10\) for the baseline, \(24+r\) for dyadic and
\(27+\log m\) for joint in place of 22 in the kernel
bound. The same proof gives the bound \(D+\tfrac12\log(2u)\)
above \(u=\sqrt2\). Trivial zeros at the nonpositive
integers have normalized multiplicity at most one.
The Hecke explicit formula has the same contour justification,
with a main term \(F_{\rm Mellin}(1)/n\) for the identity.
Here \(F_{\rm Mellin}(1)\) integrates the ramp against
\(dt/(t\log t)\). This term is distinct from the multiplier F.

For each stratum use the positive lower ramp difference
\(R_Z-R_{Ye^{-h}}\), with Z and h from the protocol.
Drop omitted strata, all nonnegative. For the baseline use
the upper ramp difference \(R_{Xe^{-h_0}}-R_Y\), \(h_0=2^{-13}\).
These inequalities are applied to the **prime** coefficients
after the projection. Write \(L=\log X,\ U=\log Y\).
Charge a loss against full pole mass of
\[
 ( \log(Z/X)+h)/L+h/(U-h)
\]
times the pole weight, and \(h_0/(L-h_0)+h_0/U\) for
the baseline. Omitted mass is \(2^{-28}\) for the dyadic
case, plus \((1-2^{-28})/(2\cdot3^{18})\) for the joint
case. Multiply by \(\log(166600000/79)\), since the
physical range satisfies
\(160000000\log2\le U\le166600000\log2\).

Use the integral kernel with \(T=40/h\). A second bound
at zero distance \(z=|1-\rho|\) uses
\[
 (z^2+2)\min(1/z,2/(hz^2))\le\max(4.5,2/h+h).
\]
Its maximum occurs at \(1/2\) or \(2/h\). Thus the sum
is at most \(\frac23 D\max(4.5,2/h+h)\) by evaluating
the completed derivative at 2. The first pass rounds
\(2/3\) up to one. Use the lesser of the integral and
direct bounds. Charge the absolute coefficient sum times
\(A/2\) for both zero endpoints and trivial zeros, using
\(2^{512}\) as a conservative lower bound on the remote
endpoint. At the upper baseline all prime powers are
nonnegative. For the lower sums, higher powers cost at
most \(3/Z^{2/3}\) before scaling as in the quadratic proof.
All unramified square contributions require \(p^2=1\bmod A\)
since K contains the A-th roots of unity. The four classes
cost \(2/(A\sqrt Z)+2/Z\). Even allowing the extra ramified
bases costs less than \(82/Z\) for squares. Indeed only
primes dividing \(6b\) can ramify, each below \(2^{32}\).

## Refinement and adaptive depth

The second dyadic pass uses \(h_0=2^{-12}\), \(h=2^{2r-11}\)
for \(r\le3\) and \(h=1/2\) thereafter, with
\(\log_2 Z=79+\max(0,4r-22)\). Keep \(2/3\) in the direct
bound. Charge the exact interval loss
\(\log(\log Z/L)\) and triangular areas \(h/(2\log Z)\)
and \(h/(2(U-h))\) for the ramps, halving the two baseline
ramp charges as well.

| Case | Pole loss incl. omission | Zeros | Powers | Log ceiling |
| --- | ---: | ---: | ---: | ---: |
| Dyadic | .003733064 | .003337150 | 2.702e−7 | .007070484 |
| Joint | .017580375 | .012901435 | 9.531e−7 | .030482763 |
| Dyadic refined | .002849592 | .002521007 | 3.490e−7 | .005370947 |

Trivial zeros add under \(6\cdot10^{-17}\) in each row.
Within a fixed dyadic stratum r consider stopping with
\(0\le t<r\) low bits. Compatibility then just means b
is a \(2^t\)-th power. Use
\(K'=\mathbb Q(\zeta_{2^{23+r}},b^{1/2^t})\) and the
combination \(2^{t-1}(1-c)\). The pole weight stays
\(2^{-r}\) and the coefficient and conductor bounds still
hold. Under GRH also for these additional functions this
covers any common stopping rule per stratum, even a choice
depending on D. With a rule using only r and successive
bits, every compatible path sees the same prefix and an
incompatible path can never regain compatibility.

For arbitrary q-specific depth decisions there is a coarser
deterministic bound on a score formed by substituting the
current depth into the uniform-lift formula. If at least
\(\min(r,t_0)\) bits are always exposed, a full compatible
case contributes at least \(2^{\min(r,t_0)}\) at any depth.
Scale the positive r minorant by \(2^{\min(r,t_0)-r}\).
The lost pole weight summed over all r is
\((2/3)2^{-t_0}\), with no increase in any error term.
At minimum depths 0, 1, 4, 8 the resulting optimistic
15-position union ceilings are .10505, .000820, .00001172,
.000006635. These use the same proportional calibration as
the sign study. Looking ahead and then hiding a symbol
can invalidate a conditional uniform-lift interpretation.
These last numbers bound the substituted score only.

## Checks and reproduction

The [192-bit ball calculation](gfn_lift_profile.py)
confirmed both prospective ceilings. Enumeration of 118
progression pairs and 218,192 units checked 5,314 residue
buckets including 4,362 with nontrivial three-part. There
were 141,040 losses of compatibility over successive
binary inspections. An independent root and character
audit checked 385,200 binary instances and 21,376 joint
instances. Another researcher checked 29,312 exponent
observations and 71,472 stopping identities. Independent
dyadic sums agreed through twelve decimals. The initial
driver caught double counting the overlap of omitted tails.
The first refinement also used width 1/8 at r=4, giving
.005462661. Setting the proposed 1/2 at that level
reproduced .005370947.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_lift_profile.py
~~~

Including the three preliminary checks, the M4 used 1.41
CPU / 1.47 wall seconds at low priority with peak RSS
30,900,224 bytes. Independent researchers used 1.23 and
.21 CPU seconds. No new GPU work, production-scale tests
or labeled physical candidates. No enrichment is credited.
