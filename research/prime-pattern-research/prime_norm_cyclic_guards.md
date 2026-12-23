# Cyclic reduction shared by the two degree-44 readers

## Protocol · 2026-12-20

Use the [same two affine rows](prime_norm_shared_phase.md),
the [degree-44 reciprocal](prime_norm_circle_sections.md)
and both unary Euler factors clipped individually at
the larger endpoint. Compare two proposals from the
prime-researchers and the parent.

* After sampling, find one modulus in
  \(((I+g)/B,I/(B-1))\), \(B=249944\), protecting
  every needed coefficient on both rows, including
  ages \(n,n+1\). Use the TF25 primes already in the
  wheel. Require a lifting rule that avoids a scan
  of all slots. Verify the prime supply independently
  and bound how far guards of this type can compress.
  Test the proposed obstruction at 80 million turns
  and debit exceptional slopes explicitly.
* For \(R=2^{H-21}\), allow repeated wheel factors.
  Bound every alias before choosing residues. Verify
  the proposed 261,119 separate guards. Also compare
  one more bit of reduction using small primes for
  whole classes and larger primes for the remaining
  offsets. Use the same TF25 prime support. Require
  \(3d-H-24\ge60\), the two GRH moment bounds,
  no uncharged endpoint or anchor loss, exact
  coefficient identities and annual accounting
  including both proof paths. Measure the guard
  count separately from constructing an actual CRT.
* Use \(n=3,\ P=11\cdot17\cdot23\cdot29\),
  \(e_j=(P-1)/4+(3+4j)P\) for \(j=0,1\),
  \(g=lP,\ l=8,12,\ldots,64\). Enumerate increasing
  \(l\), lexicographic permutations of the four
  primes for \(h=-1,1,2,3\), and increasing even
  moduli coprime to five in the indicated intervals
  with \(24hR=-1\bmod p\). Compare the first 80
  valid panels to independent positive norm counts
  on both rows and all four lags. The proposing
  agent previously reported agreement. Repeat with
  the negative positions omitted from the lift test,
  the shorter lower endpoint \(I/2<R\le(I+g)/2\),
  no square-lift test and perturbed modulus \(R+2\).
  Require a failure in each control and exact
  agreement for every accepted panel. Force both
  slope valuation cases on small primes and verify
  the constant-work rule by direct enumeration.
* Test a separate small dyadic construction with
  actual prescribed residues and a binary Hasse
  read. Require exact equality under clipping.
  Retire explicit dense reduction if writing the
  answer array alone exceeds a year at 320 GB/s.
  No calendar gain from formal degree reductions
  alone. Use tiny offline low-priority M4 checks,
  one thread, no GPU or target labels.

### Additional checks before the first local run

Use the agent's small guard rule \(p\parallel h-1\)
at inert \(11\le p<2^{17}\). For a second version,
include the unique compatible residue class at five
with its least positive lift. Count all uncovered
offsets for cuts 21, 22 and 23, requiring a rigorous
bit bound for the additional prime copies. Use one
fresh inert prime larger than the offset magnitudes
for each uncovered position. For the dyadic toy use
\(R=256,512,1024\), one guard at five, and every
positive multiple of 25 as stride with at least two
permitted anchors and maximum alias one. Check a
one-unit change of modulus. These are arithmetic
controls, with no statistical extrapolation.

### Refinement after the independent-prime price

Cut 23 costs up to 7,935,115 extra bits under the
second rule, too many for the distance certificate.
Test the agent's paired construction on the same
offset interval. Use root 172096 below \(2^{19}\)
except 11 as the root at five, then pair offsets
differing by a prime between \(2^{19}\) and
\(2^{20}\) before assigning individual guards.
Verify union coverage by evaluating the congruences
a second way, then reprice with the actual prime
bit lengths. Compare the predicted 18,945 pairs
and 258,153 singletons. Include the independent
normalization to one quarter of the period by
selecting degree one modulo four, checked separately
on the eligible dyadic toy panels.

## Result

A single modulus chosen after the draw divides the
unary degree range by between 249,943 and 249,944
on both original rows. A modified wheel keeps the
same prime support and permits a pure binary cycle
of length \(2^{332192815}\) in normalized degree.
The conditional floor for all 44 lags with correct
acquisition is **.57910896**. These are exact changes
of representation. No practical price for obtaining
the answer follows from either construction.

### Endpoints and a common product

Use \(k=166096420,\ H=2k,\ X=2^H,\ n=2^{22}-1\)
and the [shared slope sampler](prime_norm_shared_phase.md).
Write \(g=s/24,\ e_{j,i}=(A_j+is-7)/24,\ I_j=e_{j,n-1}\),
\(I=\max_j I_j\). The initial indices lie in \([0,g)\).
Clip \(U=\sum_{u\in\mathbb Z}z^{2u(3u-1)}\)
and \(V=\sum_{t\ge0}z^{t(t+1)/2}\) separately
through \(I\). Their product agrees with \(E^7\)
through \(I\), and has degree at most \(2I\).

Set \(p_0=n+2,\ F=\mathtt{0x120400400409}\),
\(L(T)=(1+T^{p_0})/F(T)\). Since \(\deg L=p_0-44\)
and \(I_j<p_0g\), the binary lag \(b=0,\ldots,43\)
is exactly
\[
 [z^{I_j-bg}]\,U(z)V(z)L(z^g).
\]
The ordinary reciprocal would continue with a copy
starting \(p_0\) ages later. At lag 43 the final
age is \(n+1\), so the underlying product positions
extend to \(i=-2\). Negative positions have zero
ordinary coefficient but can have **positive cyclic
lifts**. It suffices to make every diagonal
\(e_{j,i}+hR\in[0,2I]\), \(h\ne0,\ -2\le i<n\),
empty. The identity then holds in the cyclic product
modulo \(z^R-1\), with the coefficient taken at the
least residue. The polynomial \(F(z^g)\) is a unit
there whenever \(5\nmid R\), since the order of
each root of \(F\) is \(p_0\), a multiple of five.
The finite multiplier \(L\) supplies the endpoint.

Equivalently obtain the full field word in one read
per row using the polynomial
\(\prod_{a=0}^{21}(1+(\alpha z^g)^{2^a})\)
at \(I_j\), where \(\alpha=T\bmod F\). Its \(2^{22}\)
terms end with one guarded negative position. This
uses the same unaries for both rows.

### Auxiliary period with the original distribution

Choose
\[
              (I+g)/B<R<I/(B-1),\qquad B=249944.
\]
The possible nonzero \(h\) go from \(1-B\) through
\(2B-1\), since \(e_{j,i}>-2g\) and \(e_{j,i}\le I\).
There are 749,830 such offsets. The [independent sieve](prime_norm_cyclic_guards.py)
counts 749,831 primes \(p=5\bmod6\) between \(2^{23}\)
and \(2^{25}\). All exceed \(2(n+2)\). Assign a
different one to every offset. At that prime the
original anchors are one, and the slope zero,
modulo \(p\). Require \(24hR=-1\bmod p\), then lift
\(R=R_0+pw\bmod p^2\). The forbidden congruences
for exact valuation one are
\[
        24hw+(A_j-2s+24hR_0)/p+i(s/p)=0\bmod p,
                     \qquad 0\le i<n+2.
\]
When \(p^2\mid s\), test three possible values of
\(24hw\) against at most two exceptions. Otherwise
scale by \((s/p)^{-1}\). The forbidden sets become
two cyclic intervals of equal length \(n+2\).
Test the first point after each interval. At least
one is outside both since their union has a terminal
point before a gap. This uses a constant number of
word operations **after obtaining the residues**
of the large inputs. With separate periods there
are 134,151 more inert primes above \(2^{22}\)
and below \(2^{23}\), giving \(B=294661\) per row.

Require \(R=2^v r,\ r=1\bmod10\) and set
\(v=H-50(3B-2)-48=294701292\) for the common
period. The CRT step \(10\cdot2^v\prod p^2\)
is below \(2^{H-44}\). The available width is
\((I-(B-1)g)/(B(B-1))>2^{H-42}\) since
\(I>X/32,\ g<X/(24n)\) by the sampler bounds.
A representative exists with \(r\) at most
37,491,526 bits. These imposed conditions on
the auxiliary period cost no rejected anchors.

For each forbidden lift the corresponding label
\(A_j+is+24hR\) is divisible by \(p\) exactly
once. In a representation \(4x^2+3y^2\), inertness
forces both coordinates zero modulo \(p\), a
contradiction. This argument also excludes terms
on partially clipped diagonals.

### A limit of common divisors of the slope

Suppose a row has a prime. Then \(\gcd(A_j,s)=1\)
since the wheel is avoided and the remaining slope
factor \(\Delta=s/m\) is below \(A_j\). Each odd
inert prime dividing \(s\) can cover at most one
congruence class in the turn \(h\), even allowing
mere divisibility. For \(R\le I/T,\ T=80000000\),
every real row slot has all \(T\) positive offsets
inside the degree bound \(2I\). After striking one
class each at five and eleven, at least
\(40T/55-4\) offsets remain by inclusion-exclusion.
Each later prime strikes at most \(40T/(55p)+4\)
survivors, by the same count on its progression.

There are 1,032,060 odd inert wheel primes. Rounding
each reciprocal above eleven **up** in units of
\(2^{-50}\) gives total below .92032938. Outside
the wheel put \(Y=2^{k+458}>\Delta,\ J=2^{k+368}\).
The divisor count satisfies
\[
 E\tau(\Delta)\le 2\sum_{d\le\sqrt Y}(1/d+1/J)<2^{27}.
\]
With probability above \(1-2^{-61}\) there are at
most 87 distinct prime divisors, since \(2^\omega
\le\tau\). Each outside prime covers at most three
turns. More than **506,884** remain after these
bounds. This rules out covering this entire range
by inert slope divisors alone. It says nothing about
other vanishing mechanisms, clip sparsity or joint
cancellation.

### A pure dyadic period by repeated prime factors

Now change the family. For \(a=21,22,23\) use
\(R=2^{H-a}\), \(D_0=24R\) and \(t=87040\cdot2^{a-21}\),
so \(tD_0=255X/256\). The sampler satisfies
\[
 N_{\max}<tD_0,\qquad
 2N_{\max}-(A_{\min}-2s)<2tD_0+X/2^{25}+X/2^{65}.
\]
Indeed \(A_{\max}<X/2^{26}\) and
\(ns\le tD_0+X/2^{66}\). The upper bound for
\(N_{\max}\) uses the omitted final stride,
\(A_{\max}+X/2^{66}<tD_0/n\).
It suffices to cover \(1-t\le h\le2t,\ h\ne0\).
There are 261,119 guards at the first cut, doubling
the full interval at each further cut.

Include one additional copy of each chosen inert
prime in the odd wheel. Prescribe a unit
\(A_0=-r_pD_0\bmod p^2\) for that prime, so every
anchor and every slope share the guard at
\(p\parallel(h-r_p)\). For an individual position
one can equally choose \(A_0=p-hD_0\bmod p^2\)
when \(p>|h|\). At five require \(A_0=2\bmod5\),
at seven retain three. All other unassigned odd
primes retain one. With \(W'\) the new wheel,
recompute \(\ell\) as the least odd integer at
least \({\rm bits}(W')+457\), \(d=k-\ell,\ D=2^d\).
Choose the unique odd \(0<c_0<2W'\) giving those
residues for \(Dc_0-1\). The original \(m=2DW'\)
bounds, prime support and uniform input words
still apply.

At cut 21 even using one prime per offset in
\((2^{18},2^{24})\) costs at most 6,266,856
additional bits. Instead use \(r_p=1\) at inert
\(11\le p<2^{17}\), and optionally the least
positive compatible root at five. Assign the
remaining offsets the smallest unused inert
primes larger than \(2t\). Summing upper integer
bit lengths gives these sufficient charges.

| Cut | Use five | Remaining | Extra bits | Lower bound on \(3d-H-24\) |
|---:|:---:|---:|---:|---:|
| 21 | no | 97,518 | 2,122,335 | 14,005,525 |
| 21 | yes | 82,215 | 1,785,672 | 15,015,517 |
| 22 | no | 197,237 | 4,404,825 | 7,158,055 |
| 22 | yes | 165,838 | 3,682,651 | 9,324,577 |
| 23 | yes | 344,763 | 7,935,115 | −3,432,815 |

The last row fails the sufficient price test.
For cut 23 the second prime-researcher found
a paired construction. Use \(r_p=172096\) at
inert \(11\le p<2^{19}\), and \(r_5=11\).
This leaves 296,043 positions. For each inert
\(2^{19}<p<2^{20}\) in increasing order put
\(u=\min(t-1,3t-p)\), skipping nonpositive \(u\).
Try \(h=1-t+((2654435761p+j)\bmod u)\) for
\(j=0,\ldots,511\). On the first uncovered pair
\(h,h+p\), assign \(r_p=h-p\). The label residues
are \(pD_0,2pD_0\), both of valuation one. There
were 18,945 pairs in 629,366 probes, then 258,153
singletons assigned in order above \(2^{20}\)
through 8,931,617. A second sieve of the chosen
congruences confirmed the union. The bit charge is
**6,577,169**, giving \(\ell\le55151791,\ d\ge
110944629,\ 3d-H-24\ge641023\).

All target Euler degrees are one modulo four.
Keep \(U\) divided in degree by four and only
the degrees of \(V\) equal to one modulo four,
subtracting one then dividing by four. These are
[the signed quadratics](prime_norm_half_jump.md)
\(u(3u-1)/2,\ 8t^2+3t\), respectively. The stride
is \(g/4\) and the period becomes \(R/4=2^{H-25}\).
The label change per turn is still \(24R\).
For any resulting product \(P\) and address \(e\),
put \(Q=R/4,\ y=1+z\). Its cyclic answer equals
\[
            [z^{Q-1}]\,y^{(-1-e)\bmod Q} P(y)
\]
because \(y^Q=1\bmod z^Q\) and the top coefficient
of \(y^j\) for \(0\le j<Q\) is one just at \(Q-1\).

### Cost, evidence and scope

Keep the [original probability calculation](prime_norm_shared_phase.md)
and zero prior exclusions. For the repeated wheel
the [prime count and composite bounds](prime_norm_prefix.md)
use the same step sizes up to the previous inequalities
and the same prime support. Conditional on Dirichlet
GRH each slot at each slope still has over \(2^{k+377}\)
eligible prime anchors. The pair cap .0790194197
in units of \(2^{-42}\) is averaged over slopes.
The ordinary composite debit is below
\(2n(8.4\cdot10^{-9})/2^{21}\), distance loss
below \(2^{-60}\), execution loss .002002.
The two exact full words give .57910896 gross of
any additional reader loss, .57510896 after .002 per
reply, or .51704635 with the [43-lag projection](prime_norm_one_index.md)
and the same error allowance. All require timely
acquisition.

Under the M4 and T4 schedule charge 75 days reserve,
three setup hours, 60 seconds of input, four seconds
for handoffs and .001 per position. At cut 23 each
[trace-three proof and independent signed replay](prime_cube_compact.md)
uses at most 553,441,047 squares and 774,689,257
linear actions, at .0066899224 and zero to .001
seconds respectively. This leaves **16,082,413–
17,631,792 seconds** for all other costs including
wheel setup overruns, CRT, traffic, reads, decoding
and retries. The original auxiliary construction
retains 16,196,724–17,719,794 seconds, including
large-input modular reductions, lifts and CRT. No
large CRT was built. The auxiliary length exceeds
\(2^{H-24}\) bits and the normalized dyadic length
is \(2^{H-25}\) bits. At 320 decimal GB/s a dense
write alone takes over \(2^{332192749}\) and
\(2^{332192748}\) years respectively.

The [local replay](prime_norm_cyclic_guards.py)
matched all 640 toy lags and 800 underlying counts.
Omitting the negative positions broke 19 lags,
shortening the lower cutoff broke 31, omitting
square checks broke 31, and adding two to the
period broke 225. The independent agent reported
the same 7 and 12 negative-position errors and
7 and 24 short-interval errors on the two late
lags. All 43,242 unit-slope and 2,967 zero-slope
lift checks passed. The separate dyadic test
matched 280 lags and 16 normalized reads. Moving
the period by one broke 37.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_cyclic_guards.py
~~~

Three low-priority M4 runs used 1.31 CPU seconds,
1.48 summed wall seconds and 93,749,248 bytes peak
RSS. No GPU, cloud or target tests.
