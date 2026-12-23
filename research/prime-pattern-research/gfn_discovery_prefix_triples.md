# Three consecutive checkpoints in the generalized Fermat prime test

## Decision · December 22, 2026

Consider a prime on the [five-field grid](gfn_discovery_parity_grid.md#proof-and-elapsed-time-threshold).
Use one common witness throughout the power and preserve the actual
base-three endpoint. At three consecutive strict binary prefixes with
appended bits 01 or 10, prescribe 75,000 bits in up to two windows per
state, or 2,500 bits at arbitrary positions, in total. Subject to the
cell-size condition below, **every prescription occurs** among the
permitted witnesses at that prime. There are at most 672 transition
triples per input outside the exponent bound. This counts exceptions
only among the 01 and 10 triples. The [subsequent curve proof](gfn_discovery_prefix_curve.md)
removes all of these exceptions and covers 00 as well.

A lossless rule based on a digit cell being impossible under just these
common-witness constraints can reject zero jobs at a covered triple.
The calculation gives no savings against the [1,591,069-test
budget](gfn_discovery_prefix42.md#result-at-matched-odds). The search
uses literal three. A relation using that specific value, more states,
a prime-specific input restriction, or a statistical difference between
prime and composite inputs needs separate evidence. The result makes
no assumption about the distribution of prime labels.

## Which trajectories qualify

Let
\[
 p=M+1,\quad M=C^{2^{21}}=2^T W H,\quad C=dS,\quad
 T=2^{21}v_2(d),\quad m=2^{24}W,\quad U=M/m.
\]
Here S is the product of the five odd fields. Use the whole side
product \(W=S^2\prod w_q\), where for every odd prime q dividing d,
\(w_q\) is its first power at least \(2^{37}\). H is the odd
exponent in the mixed phase. The [grid bounds](gfn_discovery_parity_grid.md#census-and-candidate-supply)
give \(2^{332000000}<M<p<2^{333000000}\). Raising just the two
radix endpoints to power 128 and rounding outward before scaling
by \(2^{14}\) verifies these inequalities. Since each field exceeds
810,024,960, the upper radix implies \(d<2048\). At most two odd primes
divide d on the actual 61-multiplier list. Thus \(m<2^{500}\) by
\(24+10\cdot31+2(37+11)=430\), and \(U=2^{T-24}H\).

Assume p is prime. Let w be uniform on \(3(\mathbb F_p^*)^m\),
using this same w at every multiplication. The actual endpoint
\(w^{M/(2W)}=3^{M/(2W)}\) is fixed because \(2W\mid m\).
This retains the sign and every complement including any inconclusive
answer. If all [order checks](gfn_order_remainders.md#a-deterministic-order-bound)
pass, all these witnesses also have the order of three. Indeed write
\(3=g^b\) for a generator g. The sign makes b odd, and each complement
forces \(w_q\nmid b\), using \(q^2\) for the five fields. Adding a
multiple of m to b preserves its valuation at every prime of M, hence
the orders of all powers too.

For \(j\ge3\) take \(a=\lfloor H/2^j\rfloor>0\). Keep the prefixes
at j, \(j-1\), \(j-2\), all strictly before H. The two cases admit
the following permutation into \((x,x^2,z)=(w^e,w^{2e},w^f)\).

| Appended bits | Chronological exponents | e | f |
| --- | --- | ---: | ---: |
| 01 | \(a,2a,4a+1\) | \(a\) | \(4a+1\) |
| 10 | \(a,2a+1,4a+2\) | \(2a+1\) | \(a\) |

In both cases \(\gcd(e,f)=1\). Thus the triples are uniform on a
translate of a multiplicative group \(\Gamma\) of U points, obtained
by using the same powers on \((\mathbb F_p^*)^m\). Write
\[
 D=\gcd(e,U),\qquad Z=U/\gcd(f,U),\qquad
 F=\min_{r=e,2e,f} U/\gcd(r,U).
\]
Use the triple when \(D\le2^{75000000}\).

For any strict prefix \(r=\lfloor H/2^k\rfloor\), with
\(g_0=\gcd(r,H)\) and \(\tau=v_2(r)\), the positive remainder
\(H-2^kr\) is a multiple of \(g_0\). Thus \(2^\tau g_0^2\le
rg_0<H\), giving \(\gcd(r,U)^2<M\) since
\(2\min(\tau,T)-\tau\le T\). For the positive difference r
of two such exponents t places apart, \(t\le2\), \(g_0\) divides
\[
 (2^t-1)H-2^k r=2^t(H\bmod 2^{k-t})-(H\bmod 2^k)
\]
where k is the earlier shift. The right side is odd and has
magnitude below \(2^k\). Now \(rg_0<2^t H\), giving
\(\gcd(r,U)^2<2^tM\). In particular \(Z\ge F>2^{150000000}\).
The same lower bound holds for the coordinate ratios.

If D exceeds the cutoff, one of its at most seven odd prime powers
exceeds \(2^{7000000}\), since
\(11\cdot2^{21}+7\cdot7000000<75000000\). Fix this prime and one
bit type. For two such prefixes e that are h places apart, the
later equals \(2^h\) times the earlier plus a nonzero h-bit suffix.
For 10 the later e ends in one. For 01 the earlier e is followed by
01 and a second 01 cannot start one place later. The suffix is
divisible by the common prime power, so \(h>7000000\).
This gives at most
\(2\cdot7(1+\lfloor333000000/7000000\rfloor)=672\) exceptions.

## Pair sums cut down the large Fourier coefficients

Let E count ordered quadruples of points of \(\Gamma\) having
equal pair sums. Equality of the first two summed coordinates
fixes the unordered pair of x values, since their product follows
from the sum and sum of squares in odd characteristic. For a fixed
orientation, the matching z values are \(\lambda z_1,\mu z_2\)
where both multipliers lie in the z image of the kernel of x.
That group has D elements by injectivity of the triple map.

If one multiplier is one, both are. Otherwise the third sum
requires \(z_1/z_2=(\mu-1)/(1-\lambda)\). Among the \(U^2\)
first pairs the ratio is uniform on Z values. Allow both
orientations even for ties. Therefore
\[
 E\le2U^2\big(1+(D-1)^2/Z\big)\le4U^2.
\]

Work in \(R=\mathbb F_p^3\) with componentwise operations.
For an additive character \(\psi\) nontrivial on each coordinate
put \(S(r)=U^{-1}\sum_{\gamma\in\Gamma}\psi(r\gamma)\).
A fixed translate under multiplication is absorbed in the character.
Suppose \(|S(1)|\ge\eta=2^{-80000}\), put
\(\rho=\eta^2/2=2^{-160001}\), and let
\(B=\{r:|S(r)|\ge\rho\}\). Fourth-moment orthogonality gives
\[
 |B|\rho^4\le\sum_{r\in R}|S(r)|^4=p^3 E/U^4
 \le4p^3/U^2\le2^{1506}U,
\]
using \(p/U<2^{501}\). The second moment alone would leave a
factor close to p in the bound on \(|B|/U\).

### Growth contradiction

Use the [four-edge walk and dilation argument](gfn_discovery_prefix_digits.md#from-a-large-sum-to-small-differences).
The graph on \(\Gamma\) with edges \(x-y\in B\) has density at least
\(\rho\) by averaging \(S(x-y)\). The argument gives
\(A\subseteq\Gamma\) of size \(a_0\ge\rho U/4\) with at least
\(\rho^5U^3/2^{14}\) four-edge walks for each pair of endpoints.
Choosing one pair for each difference gives
\[
 |A-A|\le 2^{14}|B|^4/(\rho^5 U^3)\le K a_0,\qquad
 K=2^{16+4\cdot1506}\rho^{-22}.
\]
The [popular dilations](gfn_discovery_prefix_digits.md#popular-dilations-and-a-large-sum-of-sets)
use only the group of units and the additive group in this step.
They give \(G\subseteq A/u\) for some \(u\in A\), with
\(|G|\ge a_0/2\). Define
\[
 \mathcal R=\{(g-h)/(i-j):g,h,i,j\in G,\ i-j\text{ a unit}\}.
\]
For every \(r\in\mathcal R+\mathcal R\),
\(|A-rA|\le2^{24}K^{41}\rho^{-8}a_0\).

At most \(3U/F\) points share any coordinate with a fixed point.
Thus G has a unit difference and \(\mathcal R\) contains 0 and 1.
It also contains a nondiagonal element. Otherwise fixing a unit
denominator puts G on a single affine line, impossible because
its first two coordinates follow the parabola at more than two
distinct x values.

If \(\mathcal R\) is closed under addition, its size is at least
\(p^2\) by linear independence of 1 and the nondiagonal element
over the prime field. Choose r uniformly in it. The expected
number of collisions \(x-ry=x'-ry'\) on \(G^2\) with \(y-y'\)
a unit is at most \(|G|^4/p^2\) since each determines r.
If the set is not closed, take r in its sumset outside it, giving
zero such collisions. For every r the nonunit case contributes at
most \(3|G|^2U/F\), by fixing x and y, choosing \(y'\), then solving
for \(x'\). As \(|G|\le U<p\), some allowed r has at most
\(4|G|^2U/F\) total collisions. Cauchy–Schwarz and \(uG\subseteq A\)
give
\[
 |A-rA|\ge |G-rG|\ge |G|^2F/(4U)\ge a_0\rho F/64 .
\]
After dividing by \(a_0\), the upper binary logarithm is
145,848,574 while the lower exceeds 149,839,993. This rules
out the assumed large coefficient.

### Frequencies on fewer coordinates

* For just x and its square, the image has \(L=U/D\) points
  and energy at most \(2L^2\) by the same parabola argument.
  Each frequency nonzero in both coordinates has L distinct
  translates of equal magnitude. Its normalized fourth power
  is at most \(2p^2/L^3<2^{-320000}\) by orthogonality.
* For either pair involving z, the common exponent gcd divides
  two, so its orbit size is at least \(U/2\). In the
  [two-coordinate bound](gfn_discovery_prefix_digits.md#additive-sums-on-multiplicative-orbits),
  the ratio of ambient size to squared orbit size is below
  \(2^{1004}\), and all coordinate and quotient projections exceed
  \(2^{150000000}\). The ambient size divided by orbit size exceeds p.
  This gives discrepancy below \(2^{-100000}\).
* For one coordinate with image size L, \(p/L^2<2^{1002}\)
  by the strict-prefix bound. If \(p/L\ge2^{150000000}\)
  use the same one-dimensional lemma. Otherwise ordinary
  orthogonality over L equal-magnitude coefficients gives
  \(\sqrt p/L<2^{-100000}\).

## Digit cells and scope

Use canonical representatives in \([0,p)\). For each state i let
\(b_i\) be the number of prescribed bits and \(w_i\) the number of
windows. Require at least \(p\,2^{-b_i-1}\) matching integers on
each coordinate. A free or zero top bit suffices. A prescribed
one at the top needs the actual clipped count. Each coordinate has
[absolute normalized Fourier sum](gfn_prefix_digits.md#fourier-cost-of-an-interior-window)
below \(2^{28(1+w_i)}\). The constant term gives the exact mass
under three independent uniform field coordinates. The relative
error of the actual witness fraction is below
\[
 2^{-80000+\sum_i b_i+3+28(3+\sum_i w_i)} .
\]
This is below \(2^{-4745}\) at 75,000 total bits in six windows
and \(2^{-7413}\) at 2,500 scattered bits. In particular every
qualifying cell occurs. The argument also applies to a path of
adaptive digit queries if the entire path stays within one
qualifying triple and the same bit limits. It does not estimate
how often a fixed witness three actually hits any cell across
candidate inputs.

## Reduced checks and reproduction

The [self-test](gfn_discovery_prefix_triples.py) exhausts all subgroups
and one period of starting exponents for both types at
\(p=7,13,17,29,41\). The energy formula passed all 434 panels.
Dropping the kernel restriction would fail the \(4U^2\) bound
in 20 panels.

For the [two earlier reduced primes](gfn_discovery_prefix_digits.md#finite-replay-and-costs)
use \(p=(2d)^2+1\) with \(d=73,343\), respectively, and set
\(W=73,7\), \(m=2W\) so each coset retains the base-three endpoint.
The checker verifies primality by trial division. The two triples
at 21,317 each gave energy 42,486 on 146 witnesses. Both reached
all eight one-bit cells but only 58 of 64 two-bit cells. All five
triples at 470,597 reached all 512 three-bit cells on 33,614
witnesses. These are checks on small inputs outside the numerical
theorem. The same cells were examined in a design pilot.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_discovery_prefix_triples.py
~~~

The pinned M4 replay used .24 CPU seconds, .30 wall seconds
and 32,260,096 peak resident bytes. No target tests, reserved
labels, accelerator or cloud work.
