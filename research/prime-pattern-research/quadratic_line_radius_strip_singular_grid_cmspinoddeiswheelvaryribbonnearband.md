# A wheel inside the common low section

## Protocol · 2026-12-19

Keep \(H=332192808,\ X=2^H,\ d=166094357,\ D=2^d\)
from the [near-square calculation](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearprice.md).
Replace the sparse high words \(c=b+Db^2/4\) by
a fixed residue of \(c\) modulo twice an odd
primorial. Examine the tradeoff between the number
of cleared primes, the GRH progression error and
the total cost, including proof and independent replay.
Use the full odd part through 1,024 initially.
Check the exact products at 97, 257, 521, 1,024,
1,100 and 1,200 and the largest prefix with bit
length under 1,600. Check also the product of the
smallest primes \(\pm1\bmod8\) for the separate
[split-start calculation](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearvertical.md).

Test one or more ordinary unwrapped arithmetic rows,
with random intercept and slope, two or three odd
moments and exact clipping. Seek a conditional
one-year budget using the ordinary norm series,
charging every false positive even on composites
with large square content. Use Dirichlet GRH only
where stated. Compare with the primitive bit on the
same law. Require the first and second moments after
averaging over the actual draw, without assuming
independence of primality events. Include the high
bits of the chosen coefficients in the price.
No large powers or production tests.

## Frozen comparison after checking the primorial sizes

Fix the cutoff at 1,129, the last prime with the
complete primorial below 1,600 bits. Let \(k=H/2\),
\(W\) be the odd primorial, \(m=2DW\), and \(c_0\)
the odd representative below \(2W\) with \(Dc_0=2\bmod W\).
Use
\[
 \begin{gathered}
 A_0=m\lceil3X/(4m)\rceil+Dc_0-1,\quad
 K=2^{k+300},\quad Y=2^{k+180},\quad B=2^{k+429},\\
 S=m(B+t),\qquad A_j=A_0+m a_j,\qquad
 N_{ji}=A_j+iS,\qquad 0\le i<n=2^{23},\\
 a_0\text{ uniform modulo }K,\quad
 a_1=(a_0+\Delta)\bmod K .
 \end{gathered}
\]
Use independent [short grids](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarygapmean.md)
for \(t<Y,\ \Delta<K\). Test the second grid against
uniform independent starts, including the full conditional
count law at each stride, and charge every possible
ordinary false mark. Use the [two-row tangent](quadratic_line_radius_strip_singular_homogeneous_iid.md)
and norm-one tags of order \(2^{24}+1\).
The objective is a single 48-bit coefficient after
dyadic sectioning with **only one dense random address**
and two short differences. Reject if the probability
bound fails to cover .5 or either scaled difference
still requires an independent long dense input.

* On toy heights \(d=5,7\), then \(9,11\), take
  \(W=15,\ K=8\), width four and four different
  strides, with all starts and all cyclic shifts.
  Keep the exact residue of the base and clip the
  finite mask at the requested width. Check ordinary
  bits via direct divisors and an independent finite
  theta expansion. Check the section after applying
  one or two inert squares by a direct divisor oracle.
  Compare the single word to separate tags and check
  both proof ladders on all labels passing the distance
  condition. Include uncorrected wrap, an infinite
  continuation, and omitted composite marks as controls.
* For every toy count histogram compare a nonuniform
  translation law with the full product experiment
  using Fourier bounds on each count class. Include
  an adversarial shift with identical starts and
  an explicit upper bound for the finite grid bias.
  Check both signs in the borrow of the scaled grid
  and exact endpoint clipping in integer arithmetic.
* Reproduce all wheel and CRT bit counts, the
  squared log estimate and the GRH error exponents
  with exact integers or outward-rounded arithmetic.
  Report the proof and replay price and the total
  available seconds including generation and retries.
  Keep any direct price for this wheel distinct from
  the earlier TF45 model. No fitted predictor.

## A finite affine family with a priced proof

For the parameters above, \(2W\) has 1,591 bits and
\(12.59689<m/\varphi(m)<12.59690\). Thus
\(m<2^{k-456}\), \(mK<X/2^{156}\), and
\(nS<X(1+2^{-249})/16\). Every label is strictly
between \(3X/4\) and \(X\), including the slightly
enlarged intervals used for the pair count. The
[decimal bounds](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearprice.md) give exactly 100 million
digits. Each label is one modulo every odd prime
through 1,129. Since \(d\) is odd, \(c_0=1\bmod6\)
and \(N=Dc-1=7\bmod24\) with \(c=1\bmod6\).
This is an affine subset of the same dyadic section.
It has different label and proof costs from the
quadratic sampling law.

Under Dirichlet GRH apply the [explicit progression
estimate](quadratic_line_radius_strip_grh.md) to the
\(K\) possible starts at any fixed stride and slot.
Each of the two starts is marginally uniform even
at fixed shift. The two-endpoint prime error is
less than \(2^{90}\sqrt X\), since both logarithms
are below \(2^{28}\). Put \(R=m/\varphi(m)\).
The true fraction at that slot lies in
\[
  l=R/\log X-2^{-200}
        \ \le p_i\le\
  h=R/\log(X/2)+2^{-200}.
\]
Numerically these endpoints are about
\(5.47076066284\cdot10^{-8}\) and
\(5.47076067931\cdot10^{-8}\). Each slot has more
than \(2^{k+275}\) prime choices under this hypothesis.
All accepted primes have an exact [trace-four
test](quadratic_line_radius_strip_singular_grid_cmspinoddthreeprice.md)
provided the [distance criterion](quadratic_line_radius_strip_singular_grid_sparseproof.md)
holds. The multiplier \(c\) is uniform over odd
residues modulo \(D\), since \(W\) is odd and \(K\)
is divisible by \(D/2\). The ratio
\((c-1)/(D-1)<2^{4095}\). Discard the draw if
a decoded index has distance below \(2^{4095}\)
from a multiple of \(D\). Its probability even
over all slots is below \(2^{24+4096}/D\).
Hence more than \(2^{k+275}\) choices per slot
also pass the sufficient proof condition.

**Two versions of the marker.** The [primitive
parity](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearorbit.md) is exact throughout. To enable
square dilation, instead use the ordinary bit
\(O(N)=\tau(N)/2\bmod2\) on these nonsquares. This
equals the positive Eisenstein count modulo two or,
with \(E(x)=\prod_{j\ge1}(1+x^j)\) in characteristic
two,
\[
      O(N)=[x^N]\mathcal X(x)^7,\qquad
                        \mathcal X(x)=x E(x^{24}) .
\]
See the [ordinary identity](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbon.md).
A marked composite must be \(pf^2\) with \(p\) prime,
\(f>1129,\ (f,6)=1\). For \(f\le2^{128}\) count
the prime cofactor in its reduced class modulo \(m\)
using the same GRH estimate at the divided endpoints.
The main upper as a fraction of starts is
\(R/(f^2\log(X/2^{258}))\). The two-endpoint error
is below \(2^{90-300}/f\). For larger \(f\) use
\(K/f^2+1\) hits per \(f\le\sqrt X\) since
\((m,f)=1\). The per-slot debit is at most
\[
  e=\frac{R}{\log(X/2^{258})}
     2\left(\frac1{1133^2}+\frac1{6\cdot1133}\right)+2^{-127}.
\]
Indeed the sum of reciprocal squares starts in the
two classes \(6j\pm1,\ j\ge189\). The remainder
covers the harmonic GRH errors, \(2^{-128}\) tail
and \(2^{-300}\) rounding. The total debit is below
.000271463. An inert prime \(r=5\bmod6\) forces
both coordinates at norm \(r^2N\) to be divisible
by \(r\), so \(O(r^2N)=O(N)\), including when
\(r\mid N\). The primitive marker would instead
vanish after this scaling.

## Two short random inputs and one long one

For either \(F=Y\) or \(K\), independently use
\[
      g(F)=\lfloor aF/q\rfloor+u,\quad q=r^2,\quad
      2^{102}<r<2^{103},\ r\text{ prime},\ r=5\bmod6 .
\]
Use uniform \(r\) among those primes, uniform
\(0\le a<q\), and uniform \(0\le u<2^{136}\).
Set \(t=g_1(Y)\) and \(\Delta=g_2(K)\).
The [rational grid proof](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarygapmean.md)
gives discrepancy below \(2^{-66}\) at nonzero
integer frequencies on the corresponding cyclic group,
and below \(2^{-38}\) relative to the uniform interval
at **every real frequency**. Its log and number-of-prime
bounds hold for both lengths since they are shorter
than the reference length and far larger than
\(q2^{136}\). Use the [capped sampler](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbon.md)
including its at most \(2^{17}\) candidates per
denominator and 128 fresh independent strong rounds
for surviving candidates, or exact primality checks.
A single composite accepted in any sampler is counted
as a failure. The uniform rejection and exhaustion
probabilities fit \(2^{-100}\) even for 24 draws.
The cost of all trials is extra work even when only
445 accepted description bits are kept per grid.

**Stride estimate.** For \(i<j,\ g=j-i\), freeze
the first label by writing \(y=a_0+it\) and enlarge
the region to \(0\le y<K+nY,\ 0\le t<Y\).
Given a first prime, the other label runs in a
reduced progression modulo \(mg\). At each prime
of \(g\) outside the wheel the two labels agree
and the first is larger than the prime. The local
increase in the second rate is at most
\(\prod_{r\mid g,\ r>1129}r/(r-1)\), over primes.
The endpoint error relative to \(Yh\) is below
\(2^{-62}\). The enlargement costs \(nY/K=2^{-97}\).
Averaging the local increase with weights \(n-g\),
expand into positive squarefree divisor terms.
The fraction of ordered distinct positions coinciding
modulo \(v\) is at most \(1/v\), by balancing residue
counts. Thus the resulting multiplier is at most
\[
 \exp\left(\sum_{r>1129\ {\rm prime}}\frac1{r(r-1)}\right)
 \le(1-b)^{-1},\quad
 b=2\left(\frac1{1132^2}+\frac1{6\cdot1132}\right).
\]
The [correlation transfer](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarygapmean.md)
on a cyclic interval of length \(2K\) replaces uniform
\(t\) by its grid at additional cost at most
\(2^{-38}(1+2^{-96})h\) per pair. Here the two prime
functions have supports in \([0,K+nY)\) and
\([0,K+2nY)\), with shift \(gt\). Cauchy and Parseval
charge the product of their root mean squares. Hence
\[
       \mathbb E\binom{Z_j}2\le
          c=\binom n2 h^2\cdot1.00038 ,
\]
where \(Z_j\) is the count of genuine primes on one
arm. The replay gives a multiplier below 1.000363.

**Offset estimate.** Hold the stride fixed. Under a
uniform \(\Delta\) the two counts are conditionally iid.
Replacing this offset by its grid changes the probability
of one or two total visits by at most \(2\cdot2^{-66}\).
For count classes \(0,1,\{1,2\}\) on the cyclic
group of starts, the event is the disjoint union of
the rectangles \(0\times\{1,2\},\{1,2\}\times0,1\times1\).
The same normalized correlation argument charges the
sum of the RMS products, at most two. This controls
the event through the actual count functions, with
no higher prime correlation model.

The [two-arm tangent](quadratic_line_radius_strip_singular_homogeneous_iid.md)
with \(nl\le x=\mathbb E(Z_j\mid S)\le nh<1\)
and \(c<.29289nl\) yields
\[
  \Pr(\text{one or two genuine visits, no extra marks})
       \ge 2nl-(nl)^2-2c+2c^2-2ne-2^{-60}.
\]
The last term covers offset error, sampling failure
and the distance exception. The conditional prime
distribution still needs Dirichlet GRH. Subtract
.002002 for acquisition and execution risk and
\(2nw_0/K\) for \(w_0\) prior discoveries. With zero
prior exclusions the floor is **.51646626** at
\(n=2^{23}\). The same conservative expression
crosses half between 7,659,520 and 7,659,521
positions per arm. The numerical crossing is a
sensitivity check. The physical design uses dyadic
width and the larger margin.

## One coefficient with a common middle

Let \(Q=q_1q_2,\ J=Q\max_j N_{j,n-1}\).
Use \(z\) of order \(2^{24}+1\) in the [48-bit
field](quadratic_line_radius_strip_singular_one_word.md).
Then the requested word is
\[
 [x^J]\mathcal X(x)^7
     \left(\sum_{j=0}^1 z^{jn}x^{J-QN_{j,n-1}}\right)
                 (1+z x^{QS})^{n-1}.
\]
The last factor has exactly the \(n\) geometric terms
by Frobenius. Extending past the endpoint introduces
earlier labels. Every occurrence, including repeats,
gets tag \(z^{jn+n-1-i}\). For two tags their product
is the sum divided by its conjugate. A sum of two
distinct tags cannot itself be a tag since the order
is prime to three. Decode at most two visits, verify
both tags and choose one label for a deterministic
proof and independent replay. No credit is assigned
to larger supports or aliases.

Put \(R_j=a_j' F_j\bmod q_j\) for the two grid
numerators \(a_j'\), \(F_1=Y,F_2=K\). Write \(w\)
for the wrap of \(a_0+\Delta\) at \(K\). In units
of \(m\) the scaled stride and numerator difference
use only
\[
 \begin{aligned}
 Q(B+t)&=q_2\{(2^{249}q_1+a'_1)Y+q_1u_1-R_1\},\\
 Q(a_1-a_0)&=q_1\{(a'_2-wq_2)2^{120}Y+q_2u_2-R_2\}.
 \end{aligned}
\]
The short parts have absolute value below \(2^{549}\)
and the coefficients of \(Y\) below \(2^{662}\).
After the \(m\)-section every combined offset is a
multiple of \(Y\) plus a signed value of magnitude
below \(2^{573}\). The remaining long address comes
from the anchor \(a_0\). This removes two independent
dense random inputs compared with unstructured iid
starts and a uniform stride. It does not eliminate
the work of evaluating the wheel section.

There are 166,097,594 accepted random bits, rounded
up to 20,762,200 bytes including both grid descriptions.
The anchor itself has 166,096,704 bits. The unscaled
alternative with independent starts and a uniform
stride uses \(2(k+300)+(k+180)=498289992\) bits.
The 48-bit field uses low polynomial mask 0x2d and
\(z=\mathtt{fed891dbe6c9}\). Index lookup can use
4,097 baby steps.

## Pricing and controls

The ordinary and signed half-trace paths both start
at trace four. With \(H-d-1=166098450\) prefix bits
and \(d-2=166094355\) final doublings each path costs
498,291,255 squares and at most 830,488,157 linear
operations, including conversion. Use the [prior
hardware model](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearprice.md) of .0066899224 T4 seconds
per square and zero to .001 seconds per linear term.
Both paths use **77.165–96.389 modeled T4-days**.
With 75 reserve days and two setup and decoding hours,
all acquisition work has **16,720,764–18,381,740
seconds**, or .997–1.096 seconds per physical slot.
This must also cover the random draws, sectioning,
memory, validation, retries and setup overruns.
Direct iid testing on this new wheel takes 12,670,033
trials for half odds under the GRH bounds. Charging
1 ms per preparation, 75 days and one replay gives
1,338,376–1,671,808 modeled T4-years. The earlier
TF45 near-square model remains faster for direct
testing. No timing of the required coefficient or
production proof is available.

~~~sh
uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearband.py
~~~

The [replay](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearband.py) tested 164 distinct
labels, 44 primes and five extra ordinary marks.
All 119 distance-admitted cases matched both ladders.
All 1,024 words agreed with separate weights, with
485 exact decodes of supports through two. Extending
the reciprocal changed 870 words. Omitting the wrap
changed 403 input patterns and omitting false marks
affected 248 draws. All 80 translation rectangles
and 600 scaled grid identities passed. For the toy
offset uniform on \(0,1,3,4\bmod8\) the maximum
nontrivial Fourier modulus is one half by substitution.
On 15 of 16 profiles its probability differed from
the iid probability. Identical starts changed all 16.
The physical decoder passed 22 boundary supports.
The same run independently verified the integer
prime lists for the [vertical cut](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearvertical.md)
and [two-digit matrix](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearorbit.md), including
upper sums 1991.76282 and 505.85076 at scale 8,192.
