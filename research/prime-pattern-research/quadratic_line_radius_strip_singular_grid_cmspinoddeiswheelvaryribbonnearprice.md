# Sieve supply and proof price for \(N=L^2-2\)

## Protocol · 2026-12-19

Use one narrow quadratic family throughout. Compare
direct deterministic testing after trial division through
\(2^{45}\) (TF45) with a primitive-representation reader.
The reader may process the original contiguous row
without executing a sieve, or the first four million
screened positions. Require a modeled success above
half after shortfall and execution losses. Charge the
whole read, including its first representation, rejection
of nonprimitive points, decoding, proof and independent
replay. The local supply and certificate are mathematical
statements. The density of primes in this varying
quadratic family and the cost of reading its two moments
require separate evidence.

## Exact labels and the trial sieve

Set
\[
 W=2048,\quad k=166096404,\quad d=k-W+1=166094357,\quad
 D=2^d,\quad H=2k=332192808 .
\]
Take \(7\cdot2^{W-3}\le b<2^W,\ b=5\bmod6\), and put
\[
 L=1+b2^{d-1},\qquad N=L^2-2,\qquad
 N+1=Dc,\qquad c=b^2 2^{d-2}+b .
\]
Since \(d-1\) is even, \(3\mid L\). Thus \(N=7\bmod24\)
and \(c\) is odd. The top eighth of the \(b\)-range gives
\((7/8)2^k<L<2^k\), hence \(2^{H-1}<N<2^H\).
The binary logarithms of the two decimal boundaries
are 332192806.166808 and 332192809.488736 to six
places, by the [sparse size calculation](quadratic_line_radius_strip_singular_grid_sparseproof.md).
Every label has exactly 100 million decimal digits.
Distinct \(b\)'s give distinct labels.

For a local scan choose \(u\) uniformly below \(2^{2040}\),
\[
  b_* = 7\cdot2^{2045}+3,\qquad
  b_i=b_*+6(u+i),\quad 0\le i<S,\qquad
  S\in\{2^{26}-1,2^{26}\}.
\]
Both scans fit inside the stated range. For primes
\(p\ge5\), the map \(i\mapsto L_i\bmod p\) is invertible.
Only \(p=\pm1\bmod8\) have roots, exactly two, given by
\[
      i=\big(2^{1-d}(\pm\sqrt2-1)-b_*-6u\big)/6\bmod p .
\]
One may reduce the single start \(b_*+6u\) and reuse
the shift \(2^{1-d}\) in both roots. This drops the
separate power \(2^{W+2}\) in the [earlier pilot](quadratic_line_radius_strip_singular_grid_shortscan.c).
A speed gain for that change has yet to be measured.

The [short-scan bounds](quadratic_line_radius_strip_singular_grid_shortscan.md)
apply with these new root locations. Over the active
primes through \(2^{45}\) they give
\[
 P=\prod(1-2/p)\in(.0665848,.0666197),\qquad
 \sum 2/p<2.77 .
\]
The entire top eighth has \(J\ge\lfloor 2^{2045}/6\rfloor\)
admissible \(b\)'s. The order-39 lower Bonferroni sum
loses at most \(2.77^{40}/40!\) in complete-period
density and fewer than \(\sum_{j=0}^{39}2^{46j}\)
positions to CRT rounding. Thus this family contains
more than **\(2^{2038}\) distinct TF45 survivors**.
This counts screened positions. A theorem supplying
a prime in this interval remains open.

Let \(X\) be the number of survivors of a local scan,
whether or not TF45 is executed. In the complete wheel
the two-root overlap at lag \(h\) is a sum of four
residue indicators counting ordered differences.
The resulting nonnegative CRT mixture gives
\(\mathbb E X^2\le S^2P^2+S\) for any root spacing.
The same order-39 and order-40 arguments on the actual
start interval give
\[
 |\mathbb E X-SP|\le S a,\quad
 \operatorname{Var}X\le S+S^2(2a+b'),\quad
 a=2.77^{40}/40!+2^{-159},\quad b'=5.54^{41}/41!+2^{-159}.
\]
For the other side of the first moment use the upper
polynomial of order 40 with next term \(2.77^{41}/41!\).
The shared rounding bound uses at most four classes per
prime for a pair and \(\sum_{j=0}^{40}2^{47j-2040}<2^{-159}\).
For either length \(4468400<\mathbb E X<4471000\) and
\(\operatorname{Var}X<67108866\). One two-sided
Chebyshev bound gives
\[
       \Pr(X\notin[4000000,5000000])
          \le67108866/468400^2<.000307 .                    \tag{1}
\]
No independence of the sieve flags is used.

## A shorter shared trace

Let \(\alpha=2+\sqrt3,\ V_j=\alpha^j+\alpha^{-j}\)
and \(P_j(V_i)=V_{ij}\). Put
\[
     l=b2^{d-1}=L-1,\qquad h=b^2 2^{2d-3}=l^2/2 .
\]
Test \(V_h+V_l=0\bmod N\). For prime \(N\),
\((2/N)=1,\ (3/N)=-1\), and
\(\alpha=(1+\sqrt3)^2/2\) gives
\(\alpha^{(N+1)/2}=-1\) by Frobenius.
Since \(h+l=(N+1)/2\), the test passes.
Conversely
\[
 \alpha^h(V_h+V_l)=(\alpha^{h+l}+1)(\alpha^{h-l}+1).
\]
At every prime divisor \(p\) one factor vanishes
in the field containing \(\sqrt3\). Both exponents
have two-adic valuation \(d-1\), so the two-part
of the order is exactly \(D\), and \(p=\pm1\bmod D\).
A composite would have factors \((Df-1)(Dg+1)\)
with \(f,g\ge1\). The [distance criterion](quadratic_line_radius_strip_singular_grid_sparseproof.md)
would force
\[
 \operatorname{dist}(c,D\mathbb Z)
  \le |f-g|<\max(f,g)\le\lfloor(c-1)/(D-1)\rfloor\le2^{2W-2}.
\]
But \(b^2=1\bmod4\) and \(b<D/4\) make the distance
\(D/4+b\), much larger. Thus one passing test is a
rigorous primality certificate, subject to exact
verification of the arithmetic.

Use the factorization of the high coefficient as \(b^2\).
The two appearances of \(b\) permit the first short
ladder to start at the small trace four. With \(w=W-1\)
bits after the leading one, use the [integer half-trace
ladders](quadratic_line_radius_strip_singular_grid_cmspinoddthreeprice.md)
on \(b\). These start at \((2,7)\) for \(U_j=V_j/2\)
and \((2,-7)\) for \(S_j=-(-1)^j U_j\) respectively.
The even and odd formulas are
\[
 \begin{aligned}
 U_{2j}&=2U_j^2-1,&U_{2j+1}&=(U_{j+1}-U_j)^2+1,\\
 S_{2j}&=1-2S_j^2,&S_{2j+1}&=(S_{j+1}+S_j)^2+1 .
 \end{aligned}
\]
Take the indicated even neighbor along with the odd
entry at each bit. Convert at odd \(b\) to \(2U_b\)
or \(-2S_b\), and double \(d-1\) times to obtain
\(Y=V_l\) or \(-V_l\), respectively. The positive
doubling is \(x^2-2\) and the negative one \(2-x^2\).

At this shared checkpoint compute \(P_b(Y)\) starting
with \(Y,Y^2-2\). Every new bit uses
\(P_jP_{j+1}-Y\) and one adjacent square minus two.
The replay forms the product by modular halving of
\(P_j^2+P_{j+1}^2-(P_j-P_{j+1})^2\). Both paths use
the ordinary polynomial here, since odd \(P_b\)
preserves the input sign. Double \(d-2\) more times
with the appropriate sign and add the saved \(Y\).
The two final residues are negatives.

| Path | Squares | Products | Linear operations |
| --- | ---: | ---: | ---: |
| First | \(2d-2+3w\) | \(w\) | \(2d+6w\) |
| Replay | \(2d-2+5w\) | 0 | \(2d+1+11w\) |

Counts include the initial generic neighbor, final
addition and replay halving by conditional addition
and shift. At two square times per product each path
takes **332,198,947 square equivalents**. This saves
8,200 against the [direct TF45 comparison](quadratic_line_radius_strip_singular_grid_shortscan.md)
at \(W=2048\). The two linear counts are 332,200,996
and 332,211,232. A division-free evaluation of
\(P_h(x)+P_l(x)\) as a polynomial in a free input
needs multiplicative depth at least
\(\lceil\log_2 h\rceil=H-1\) by degree doubling.
That limit leaves other certificates and special
values of the input open. For comparison, evaluating
\(V_{(N+1)/4}\) directly with the integer half-trace
ladder on \(c\) would take \(2(H-d-1)+d-2=498291255\)
squares per path.

## A primitive bit with no square-factor debit

Let \(A(N)\) be the number of positive solutions
\[
                 x^2+3y^2=N,\qquad \gcd(x,y)=1 .
\]
In the Eisenstein integers every ideal is principal.
At odd norm the generator has nonzero residue modulo
two in \(\mathbb F_4\). Exactly two of its six associates
reduce to one, the condition for belonging to
\(\mathbb Z[\sqrt{-3}]\). They differ by sign. Neither
axis is possible since \(N=7\bmod24\).
Primitivity excludes inert prime factors and forbids
assigning any rational split prime to both conjugate
ideals. The prime three is absent. Thus if all primes
split there are two allocations for each distinct
prime, with its entire exponent on one side. Pairing
conjugates gives \(A(N)=2^{\omega(N)-1}\), where
\(\omega\) counts distinct prime divisors. An inert
factor gives zero.

An odd count therefore means a split prime power
\(N=p^a\). The exponent must be odd by \(N=7\bmod8\).
Raising units to an odd power is bijective modulo
\(D\), so \(p=-1\bmod D\). An exponent \(a\ge3\)
would give \(N\ge(D-1)^3>2^H\). Every prime label
splits because \(N=1\bmod3\). Consequently
\[
                         A(N)\bmod2=[N\text{ prime}].         \tag{2}
\]
This is an exact identity on all the labels. A direct
point reader must charge the gcd of **every** returned
coordinate pair before aggregating, including points
on composite labels that cancel. A fast method for
the filtered sum is still needed.

Without the primitive condition, a marked composite
must be \(p t^2\) with \(t>1\), by the ordinary divisor
count. Among TF45 survivors any prime \(q\mid t\)
exceeds \(2^{45}\). Up to \(2^{1024}\), the two simple
roots lift uniquely modulo \(q^2\) and a union bound
over the entire scan costs at most
\(2^{26}(2/(2^{45}-1)+2^{1025-2040})<.000004\).
For larger \(q\) this argument loses control of the
summed rounding errors. The unweighted version would
need its own loss bound. In an unsieved scan smaller
square factors must also be included.

## Direct price against the same TF45 baseline

For the fixed residue of \(b\) the forbidden count
at every prime agrees with the [earlier quadratic
family](quadratic_line_radius_strip_singular_grid_sparseproof.md).
The heuristic singular constant is
\[
 C=3\prod_{p\ge5}\left(1-\frac{(2/p)}{p-1}\right),
             \qquad 3.6999<C<3.7003 .
\]
The numerical bracket is for the product. Its use as
a density assumes transfer to this changing polynomial
on this short interval. Model the raw rate as \(C/\log N\)
and the TF45 survivor rate as \(C/(P\log N)\), counting
the local bias once. Retain the unrounded upper from
the [finite-factor calculation](quadratic_line_radius_strip_singular_grid_shortscan.py).
With \(E_1,E_2\) the two tail mass errors in the
[short-scan estimate](quadratic_line_radius_strip_singular_grid_shortscan.md),
\[
 P\le\frac{265801708855961769+1978665}{2^{61}}\,
         \frac{26}{45}\exp(E_1+E_2)<.066619614 .
\]
The higher-order terms of \(\log(1-2/p)\) are negative.
This gives the lower rate endpoint
\(3.6999/(P_{\rm upper}H\log2)\simeq2.4119715869\cdot10^{-7}\).
The coarser .0666197 would round past the claimed lower
rate. Together with \(2^{H-1}<N<2^H\) we obtain
\[
           2.41197\cdot10^{-7}<p<2.41350\cdot10^{-7}.
\]
The central approximation \(p=e^\gamma45/H\) needs
\(\lceil\log(.5)/\log(1-p)\rceil=2872907\) independent
screened tests. The short-scan variance bounds imply
a shortfall below .000027 at this count.

Use the earlier unmeasured T4 extrapolation of
.0066899224 seconds per square equivalent and zero
to .001 seconds per linear operation. For linear price
\(\ell\), set
\[
 \begin{aligned}
 D_1&=(332198947\cdot.0066899224+332200996\ell)/86400,\\
 D_2&=(332198947\cdot.0066899224+332211232\ell)/86400.
 \end{aligned}
\]
The primary test costs **25.722–29.567 T4-days**,
and the successful test plus independent alternate
replay **51.444–59.134 T4-days**. The original pilot
charged .85106 microseconds per active prime for
root generation on one M4 core. Transferring it to
the new roots prices roughly \(5.83356\cdot10^{11}\)
active primes. Include 10 ns per odd integer generated,
50 ns per possible strike up to \(6S+2\#\{p\}\),
1 ms per raw slot and the direct redraw allowance.
This gives about **9.235 serialized M4-days** with an
8 MiB bitmap, 24 MiB of batched records and extra
segmented sieve workspace. A full run and the changed
root kernel have yet to be timed.

With 75 reserve days for construction, validation,
retries and other overhead, the conditional direct cost is
\[
      (75+9.235+2872907D_1+D_2)/365.25
             \simeq \mathbf{202319\text{–}232562}
                    \quad\text{single-T4 years}.
\]
The earlier estimate was 202,324–232,570. Both use
one independent replay for the successful label.
With a 365-day budget the new schedule still fits
nine or eight primary tests plus one replay. Half
odds need 7.4125% or 8.2996% per independent test.
There is no measured ranking gain here.

## Two acquisition schedules

For a physical set of slots assign distinct tags
\(t_i=z^i\), \(z\) primitive in a binary field.
Read the two field elements
\[
             s_1=\sum_i t_i A(N_i),\qquad
             s_3=\sum_i t_i^3 A(N_i).                       \tag{3}
\]
Use zero-based indices in the following order.

* **Contiguous.** Take the original \(2^{26}-1\)
  slots in order, with the full multiplicative group
  of \(\mathbb F_{2^{26}}\). Use geometric tags across
  the original row with zero physical TF45 work.
  The survivor count of (1) is used only to model
  the number of prime labels.
* **Screened.** Execute one TF45 scan of \(2^{26}\)
  slots and retain the first 4,000,000 survivors.
  Reject a short scan. Use \(\mathbb F_{2^{22}}\)
  with tags in survivor order. Account for rank to
  position conversion and the irregular input set.

Equivalently let \(\Theta(q)=\sum_{j>0}q^{j^2}\).
Möbius inversion on the gcd gives the precise
coefficient requests over the respective binary field,
\[
   s_a=[q^{-2}]
       \left(\sum_{v\ge1}\mu(v)\Theta(q^{v^2})
                             \Theta(q^{3v^2})\right)
       \left(\sum_i t_i^a q^{-L_i^2}\right),\qquad a=1,3.
\]
Here the second factor is finite. Interpreting the first
as a formal series is valid because each coefficient
receives finitely many terms. This version charges any
work to implement the Möbius filter in place of
individual gcds.

The [degree-26 field](quadratic_line_radius_strip_singular_grid_cmspinoddeislist.py)
and [degree-22 field](theta_decode.py) use low
polynomial masks 0x47 and 0x3. The [independent
check](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcheck.py) verifies generator
2 in both fields. With one or two
prime labels the first sum is nonzero. Add a zero
dummy for a singleton. The two tags have sum \(s_1\)
and product \((s_1^3+s_3)/s_1\). Solve this quadratic
in the field, remove a zero dummy and invert the tags.
A baby-step giant-step table needs at most \(2^{13}\)
entries at degree 26. Recheck the range, distinctness
and both moments. Prove one decoded label. Give no
credit for larger supports even if they alias a
valid answer. This policy charges at most one proof
attempt and one independent replay.

For probabilities, assume the surviving positions
behave as independent prime trials with the indicated
rate on scans of the sizes in (1). This is a model
of the prime count over fresh starts. The sieve moment
bounds alone leave it unverified. At \(n\) trials with
\(q=1-p\), the credited probability is
\[
           n p q^{n-1}+\binom n2 p^2 q^{n-2}.                \tag{4}
\]
It increases in \(n\) through five million because
adding one trial changes (4) by
\(p q^{n-2}(q^2-\binom n2p^2)>0\). The derivative in
\(p\) has the sign of \(q^2-\binom{n-1}2p^2\), also
positive. Thus both menus give .544996219834 to
twelve places at the worst endpoint, four million trials and
\(p=2.41197\cdot10^{-7}\). Charge .000307 once
for (1) and .002002 for acquisition and execution
risks. This leaves **more than .5426872** under those
assumptions. For \(w_0\) prior discoveries subtract
at most \(w_0 S/2^{2040}\) since each slot is
injective in the random start. The floor uses zero
prior exclusions.

After 75 reserve days and two setup and decoding
hours, the full reader must fit
\[
           (365-75-D_1-D_2-\text{sieve days})86400-7200
\]
serialized seconds, including both moments, feature
generation, any training and inference, validation,
retries and setup overruns. No learned model is used
in these estimates.

| Physical menu | Sieve days | Joint reader seconds | Seconds per physical position in a shared pass |
| --- | ---: | ---: | ---: |
| Contiguous | 0 | 19,939,617–20,604,029 | .297–.307 |
| Screened | 9.235 | 19,141,713–19,806,125 | 4.785–4.952 |

If the implementation materializes \(J\) pairs,
generating those pairs and performing all \(J\)
gcd checks, including the imprimitive rejections,
must fit this same envelope.
The price assumes no free location step. Reading
(3) at either rate, the prime-count model and the
production proof timings remain unverified. A
successful discovery needs the exact proof on the
original label, independent reproduction, and the
[EFF priority and publication requirements](https://www.eff.org/awards/coop/rules).
