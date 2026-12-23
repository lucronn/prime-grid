# Inert primes as guards for the two edges of a row

## Protocol · 2026-12-19

Use the [72-bit polynomial and three phases](prime_moment_row.md)
with period \(s/8\), where \(s\) is the physical
step. Drop the geometric mask. Tile the annulus
in norm coordinates, allowing \(h\) additional
indices on either side. Require a proof that
each spill is impossible even when clipped to
part of a diagonal. Compare reusing the original
wheel to adding larger guard primes. Charge
thinned slots, square divisibility, rejected
draws, changes in proof time and the actual
number of rectangles. The acquisition test
requires affordable products inside the strips.

Put \(H=332192808=2k,\ X=2^H,\ Q=2^{24}-1\).
Start with the odd primorial \(W_0\) through
\(B=2^{20}\). For \(W\) below, let \(w\) be
its bit length and \(\ell\) the smallest odd
integer at least \(w+457\). Use
\[
 d=k-\ell,\quad D=2^d,\quad m=2DW,\quad
 K=2^{k+\ell-w-8},\quad J=K/2^{34}.
\]
Then \(X/256<mK<X/128\), \(K\ge2^{k+449}\).
Let \(U\) be the product of the \(2h\) guard
primes, all distinct and \(2\bmod3\).

| Case | \(W\) | Guard interval | Length \(l\) | \(h\) | Rectangles at most |
|---|---|---|---:|---:|---:|
| Reuse | \(W_0\) | \((2^{14},2^{20})\) | 16,777,215 | 19,500 | 1,800 |
| Extend | \(W_0U\) | \((2^{25},2^{27})\) | 9,500,000 | 990,000 | 20 |

The [wheel census](prime_cache_compat.md) has
41,024 inert primes from 113 through \(B\),
and \(\pi(2^{14})=1900\), sufficient for reuse.
For extension the [explicit GRH estimate](quadratic_line_radius_strip_grh.md)
at modulus three gives more than
\[
 \frac{2^{27}-2^{25}}{2\cdot27\log2}
       -(27\sqrt{2^{27}}+25\sqrt{2^{25}})\log2
       >2.3\cdot10^6
\]
primes in the required class. The single-endpoint
bound here is \(\sqrt y\log y\), directly from
the cited inequality at both endpoints.
Use the largest \(2h\) eligible primes in each
interval for a deterministic choice.

## One CRT digit per guard

Assign distinct primes to every integer
\[
       z\in[-h,-1]\ \cup\ [l,l+h-1].
\]
Require \(p\nmid z_p\) for the assigned spill
\(z_p\). Process all except \(-1\) in ascending
order, using the largest available admissible
prime each time, then finish at \(-1\).
Since \(0<|z_p|<2^{25}\), at most one prime
in either pool can be forbidden at a step.

Take \(A_0=X/2+Dc_0-1\) with odd
\(0<c_0<2W\), choosing the label residue
one at every odd wheel prime except two at
five. All guarded indices use
\[
 \begin{aligned}
 &0\le\delta<U,\qquad
   \delta=-A_0\big((m/U)z_p\big)^{-1}\pmod p
                                    \quad(p\mid U),\\
 &s_0=(m/U)\delta,\qquad
   L=\left\lfloor\frac{31X}{64lm}\right\rfloor,\qquad
   s=s_0+m\Delta,\qquad A=A_0+ma,\qquad N_i=A+is .
 \end{aligned}
\]
Draw \(a\) uniformly in \([0,K)\) and \(\Delta\)
uniformly in \([L-J,L)\), independently. No
compact winding constraint is needed when the
period is the step itself. Both lengths are
powers of two. We have
\[
 .48X<ls<31X/64,\quad X/2<A,\quad
 A+ls<.993X.
\]
Indeed \(l(J+1)m<X/2^{16}\). These labels have
[100 million decimal digits](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearprice.md),
the original dyadic valuation of \(N_i+1\)
for the chosen \(d\), residue seven modulo
24 and residue two modulo five. The larger
interval uses the same bit count as the
original proof grid.

For every \(p\mid U\),
\[
          p\mid N_i\quad\Longleftrightarrow\quad
                       i=z_p\bmod p .
\]
Call the remaining indices in \([0,l)\)
good. Their labels are units at every wheel
prime. Keep the original powers \(\beta^i\)
on good indices. They are distinct for
\(l\le Q\), even with holes. The decoder can
check the good-index bitmap after locating the
roots. In the extended case every interior
index is good since \(l+2h<2^{25}\).

For each assigned spill reject the draw if
\(p^2\mid N_{z_p}\). With
\[
 c_p=-\frac{A_0+z_p s_0}{p}(m/p)^{-1}\bmod p ,
\]
this requires rejecting just one congruence
\(a+z_p\Delta=c_p\bmod p\). Denote acceptance
by \(E\). At an accepted spill a representation
\(4x^2+3y^2=N_{z_p}\) would force \(p\mid x,y\)
by anisotropy, contradicting the single power
of \(p\). This excludes **every** pair on that
diagonal. A mere parity cancellation on the
complete diagonal would be insufficient.
Filtering out \(p\mid x\) alone could also
remove genuine representations at good slots.

## One quotient, clipped bands

Put \(b=A+(l-1)s\), \(P=s/8\), \(T=z^P\).
Partition \([0,b)\) into intervals \([u,v)\)
of length at most \((h+1)s\). For each one
multiply the two binary polynomials with
exponents \((4x^2-4)/8,\ (3y^2-3)/8\),
respectively, on positive odd coordinates with
\[
       u\le4x^2<v,\qquad
       \max(0,A-v)<3y^2\le b-u .
\]
Use the quotient \(g(z^P)=0\). Write
\((A-7)/8=qP+r\), \(0\le r<P\).
Read the 72 coefficients at \(r+jP\) as the
coefficients of \(T^j\), sum over strips and
multiply by \(T^{-q}\). A term at that residue
has norm \(A+is\). The strip inequalities force
\(-h\le i\le l+h-1\), and the preceding guard
excludes both spill bands. Each true interior
pair occurs once, including on the two extreme
diagonals. Thus the normalized result is exactly
\[
                 \sum_{i<l} f(N_i)T^i\bmod g(T).
\]
There is no requirement that \(P\) be odd.
The residue decomposition uses ordinary division
of exponents by \(P\). The [strip geometry](prime_cache_rect.md)
gives at most
\(\lceil b/((h+1)s)\rceil\le
\lceil25l/(12(h+1))\rceil\) products.

## Conditional prime probabilities

Assume Dirichlet GRH. Let \(M=2h\),
\(\sigma=\sum_{p\mid U}1/p\),
\(\alpha=\prod_{p\mid U}(1-1/p)\).
For reuse the [Mertens bounds](quadratic_line_radius_strip_square_budget.md)
give
\[
 \sigma\le\log\left(\frac{20}{14}
 \frac{1+1/(2\log^2(2^{20}))}{1-1/(2\log^2(2^{14}))}
 \right)<.366 .
\]
For extension \(\sigma<1980000/2^{25}<.060\).
The number \(n\) of good slots satisfies
\(n\ge l(1-\sigma)-M>10590000\) for reuse.
For each fixed slope inclusion and exclusion
on the uniform anchor gives
\[
               |\Pr(E\mid\Delta)-\alpha|\le2^M/K .
\]
Each subset fixes one residue modulo its product.
Thus \(\Pr(E)>.633\) and 128 independent proposals
have exhaustion probability below \(2^{-128}\).
First acceptance gives the conditional law.

Set \(\rho=m/(\varphi(m)\log X)\). The
[directed wheel calculation](prime_cube_compact.md)
gives \(1.07\cdot10^{-7}<\rho<1.08\cdot10^{-7}\)
for reuse. For extension multiply this rate
by \(\alpha^{-1}<1/.94\). The following bounds
hold for **each** good index and distinct pair:
\[
 \Pr(N_i\text{ prime}\mid E)>.99999\rho,\qquad
 \Pr(N_i,N_j\text{ prime}\mid E)<1.0001\rho^2.             \tag{1}
\]

To prove the first bound, fix \(\Delta\) and
minorize the allowed anchor count by inclusion
and exclusion through five forbidden congruences.
For each product \(V\) of selected primes the
label progression has modulus \(mV\), is reduced
and has totient \(V\varphi(m)\). The main term
for that progression is exactly \(1/V\) times
the common logarithmic integral divided by
\(\varphi(m)\), using the physical endpoints of
the whole anchor interval. For \(j\) forbidden
congruences the elementary symmetric sum of
reciprocals is at most \(\sigma^j/j!\). Thus
the resulting main factor is at least
\(\alpha-\sigma^6/720\). The two-endpoint error
per class is below \(F=2^{29}\sqrt X\) from
the same explicit GRH estimate, since all
moduli here are below \(X\). The total additive
error after division by \(K\) is at most
\((M+1)^5 F/K<2^{-310}\). Divide by \(\Pr(E)\)
to obtain the first bound in (1).

For \(i<j\) put \(x=a+i\Delta\) and \(t=j-i\).
At fixed \(x\) with the first label prime,
the slopes obeying the draw and anchor bounds
form an interval of length \(I_x\) in integers.
For a guard \(p\) the bad congruence becomes
\[
               x+(z_p-i)\Delta=c_p\bmod p .
\]
The coefficient is a unit since \(i\) is good.
The second label is \(A_0+j s_0+m(x+t\Delta)\).
For each product \(V\) of guards it is counted
in a reduced class of modulus \(mtV\). Any
new prime dividing \(t\) sees the first prime
label modulo that prime, and it is smaller than
the first label. The only possible extra density
factor is at most \(1+2^{-20}\), since
\(t<2^{24}\). Inclusion and exclusion through
four guards gives the upper count
\[
 I_x\,\rho\frac H{H-1}(1+2^{-20})
                  (\alpha+\sigma^5/120)+(M+1)^4F .
\]
Here too the logarithmic integral has common
endpoints for all \(V\). Summing \(I_x\) over
the first-prime hits by returning to fixed
\(\Delta\) gives at most
\(J(K\rho H/(H-1)+F)\). Fewer than \(2K\)
indices \(x\) are possible since \(lJ<K\).
The additive error after division by \(KJ\)
is below \(2^{-295}\). Since \(\alpha>.634\),
\[
 (H/(H-1))^2(1+2^{-20})
 \left(1+\frac{.366^5}{120\cdot.634}\right)<1.0001
\]
with slack for the errors. This proves (1)
without Fourier transfer or a prime independence
assumption.

## Extra marks on thinned slots

The [ordinary mark](theta_block.md) at a composite
requires \(N_i=\pi f^2\), \(\pi\) prime, \(f>1\).
Then \(\pi=1\bmod3\), so it is never an inert
guard. Put \(b_i=(N_i,m)\), fixed by the index.
It is the squarefree product of the guards
covering \(i\). A mark requires \(b_i\mid f\)
and \((f^2,m)=b_i\).

At fixed \(\Delta\) and \(f\le2^{128}\), the
quotient prime is in a reduced class modulo
\(m/b_i\), with interval length \(mK/f^2\)
in label units. The unconditioned probability
is bounded by
\[
       \rho\frac H{H-258}\frac{b_i}{f^2}
                   +\frac{2^{29}\sqrt X}{K f}.
\]
Indeed \((m/b_i)/\varphi(m/b_i)\le m/\varphi(m)\).
At \(b_i=1\) one needs \(f>B\), giving sum
of the first weights at most \(1/B\). Otherwise
\(\sum_{b_i\mid f} b_i/f^2\le2/b_i<2/2^{14}\).
For \(f>2^{128}\) there are at most \(Kb_i/f^2+1\)
eligible anchors per \(f\). The sum of the
weights on these multiples is at most \(2^{-127}\),
also when \(b_i>2^{128}\). The rounding terms
cost at most \(\sqrt X/K\). The total extra
mark probability divided by \(\Pr(E)\) is below
.00036 for reuse and .000002 for extension.
This charges complete interior diagonals,
including any square powers at thinned slots.

## Probability and costs

With \(\mu=n\rho\), the [three-mark minorant](prime_moment_row.md)
and (1) give credit at least
\[
          (3\cdot.99999\mu-1.0001\mu^2)/4 .
\]
For reuse \(1.133<\mu<1.812\), and for extension
\(1.0165<\mu<1.10\). Evaluating the concave
lower bound at both endpoints and subtracting
.002002 for execution, the respective ordinary
charge and \(2^{-60}\) for the smaller losses
leaves floors **above .526 and .5019**, respectively.
These floors assume zero prior exclusions and
correct affordable reads.

The [proof distance argument](prime_cube_certificate.md)
applies since \(N+1<.994X\). At each fixed
slope the odd residues of \((N_i+1)/D\bmod D\)
are uniform before rejection. Charge at most
\(l\,2^{H-3d+1}/\Pr(E)\). For extension
\(w-w_0\le53460000,\ d\ge111125019\), so
\(3d-H\ge1182249\). Reuse preserves \(d\).
The [two independent trace paths](prime_cube_compact.md)
each add at most \(53460000\) squares and
twice that many linear operations for extension.
At .0066899224 seconds per square and at most
.001 per linear operation this adds under
930,000 seconds over both proofs. With 75
reserve days and two setup hours, more than
17.02 million seconds for reuse and 16.09
million for extension remain for all other
work, including proof inputs. Equal division
at the rectangle caps permits about 9,455 or
804,500 seconds per product before other costs.

For setup the two fresh binary words total
under 41.53 MB per proposal. For \(u=\Delta-L+J\)
one may construct the step using
\[
      ls=31X/64-(31X/64\bmod lm)-lm(J-u)+l s_0.
\]
Charge the wheel and CRT, dense products,
division by \(l\), all guard tests and discarded
draws, the bitmaps, strip evaluation and root
validation. Reuse has **zero extra wheel bits**.
Both constructions avoid inserting the squares
of all guard primes into the wheel.

The period reduction does not price the forward
product. A single dense quotient needs \(72P=9s\)
binary coordinates, above \(2^{H-22}\) in both
cases. Even with only 20 rectangles this misses
the budget. An evaluator accessing just the
needed coefficients remains necessary. The
claims here are analytic, with no production
tests or timing data.

### Small replay controls

On \(m=24\cdot11\cdot17,\ U=11\cdot17,\ l=8,\ h=1\),
take \(A_0=3367\), seven modulo 24 and one modulo
11 and 17. Assign \(z_{11}=-1,z_{17}=8\).
The CRT gives \(\delta=61,\ s_0=1464\). Vary \(a,\Delta\)
on small intervals and compare the two rejection
classes against direct tests modulo \(11^2,17^2\).
Check a whole period of each congruence.
On accepted draws with \(A>s\) compare direct
odd norm parity on the eight labels to the
strip enumeration with widths \(2s\). Count
individual spill representations before XOR.
Deliberately retain only the first CRT digit.
At \(a=3,\Delta=0\), the lower spill
\[
 N_{-1}=15367=11^2\cdot127=4\cdot55^2+3\cdot33^2
\]
passes the strip \([11712,14640)\). For a thinned
variant take \(l=15,\ z_{17}=15\) and recompute
the CRT, so the lower guard
also strikes index ten. Check that each
complete interior occurrence is counted even
when a guard square divides the label.
