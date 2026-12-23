# Removing millions of ternary levels from a shared prime test

## Protocol · 2026-12-20

Use the [one-progression prime law](prime_norm_half_lottery_window.md)
with its plain TF25 wheel, a shorter slope, and a uniform unit
residue from prime 11 onward. Use the [single relative trace](prime_norm_window_depths.md)
with one filtered axis, then both filtered axes, then a tag
for all \(2^{23}-1\) positions in the same sum. Use the
[local partner test](prime_norm_half_lottery_packed_residues.md)
directly on both coordinates. Keep the integer quadratic exponents.
Try to remove at least 1.3 million ternary levels with one filter
and 2.6 million with two. Charge *any* surviving displaced pair
anywhere in the row as failure, before taking parity. Target
probability below \(2^{-150}\) for that event, independently of
any hypothesis on primes.

For a displaced norm \(4r^2+3y^2=N+\delta\), check whether the
two local restrictions become independent tests on \(4r^2-\delta\)
and \(y^2-\delta/3\) after averaging over the target residue.
Include zero squares and primes dividing the displacement. Bound
the cost of all displacements together by expanding the divisors
of the displacement index. Compare the rectangle count with a
thin annulus at a fixed slope. Check every nonzero class at
small primes, a complete miniature CRT product, the actual
short signed interval, both alias signs and a deliberately
short period. Require failures of the unfiltered controls.
Compare direct positive norms to a tagged evaluation with
the actual degree-69 ring and independently to one normalized
root per surviving free coordinate. Check shifted tags and
the last index explicitly. Reject a claimed identity on one
error. Use an exact small sieve, integer bounds for logarithms
and rational probability and calendar calculations. Verify
the costs of generating the masked inputs as well as emitting
the answer. Use one low-priority offline CPU thread, no GPU,
cloud or new training examples.

### Refinement before the larger test

The first local check found a missing axis correction for
one mask at inert primes. The corrected two-mask run passed
354 small row comparisons. To go beyond the common wheel,
try local filters through 99 million at each address. Use
the researcher's Fourier bound for the individual odd masks
and a dyadic permutation graph after splitting the signed
normal index by parity. Charge the cost of packing the slot
itself inside the ternary trace. Test the complete primitive
dyadic sums on both branches and the odd transform bound,
and demonstrate the need to prevent cross-address products.
Use a target of 7.2 million dropped levels with the same
family and an unconditional error below \(2^{-150}\).

After the transform checks, try bounding the variance of
the filtered input lengths on the dyadic classes directly.
This should remove the need for a stationary-phase estimate
and let the cutoff reach 105,250,000. Test full and partial
periods, shifts divisible by some filter primes and intervals
crossing zero. Check the variance input and the resulting
bound on pairs separately.

## Result

One relative trace in characteristic two carries the three
address moments of **8,388,607 candidates**. At the largest
verified cutoff it uses a root of order \(3^{201960998}\).
This removes 7,629,341 levels of the original ternary modulus
and spends 15 on the address. An unconditional union bound
puts the risk of any extra surviving pair below \(2^{-188}\)
on a fresh draw. This probability concerns the representation
of the answer. Computing even one answer at prize size remains
open. The two separate input arrays still have at least
\(2^{160050141}\) surviving entries each on a prime address.

### Sampling and ordinary marks

Write \(k=166096420,\ H=2k,\ X=2^H,\ M=2^{k-18}\).
Take the [plain TF25 wheel](prime_norm_prefix.md) of all
odd primes through \(2^{25}\), with product \(W\).
Let \(\ell\) be the least odd integer at least
\(\operatorname{bits}(W)+457\), \(d=k-\ell\),
\(m=2^{d+1}W,\ K=2^{k+400},\ J=2^{k+368}\).
Then \(117521799\le d\le117698032\) and
\(2^{k-458}<m<2^{k-456}\).

Choose an odd \(0<c_0<2W\) so that \(2^dc_0-1\)
is one at 3, two at 5, three at 7 and uniform among
units at the other primes, independently. Take
independent uniform integers \(a<K,\ b<J\) starting
at zero. Put \(n=2^{23}-1\) and
\[
 A=m\lceil 8M^2/m\rceil +2^dc_0-1+ma,\qquad
 S=m(J+b),\qquad N_j=A+jS,\quad 0\le j<n .
\]
All positions are distinct, \(N_j=31\bmod96\), and
\(8M^2\le N_j<8.000032M^2\) by \(mK<X/2^{56}\)
and \(2nJ<K\). In particular all labels exceed
\(10^{99999999}\). Put \(e_j=(N_j-31)/96=e_0+jg\).

Use \(r=6i+1,\ -M/4\le i<M/4\) and
\(y=16t+3,\ -7M/64\le t<7M/64\). Then
\[
 4r^2+3y^2=96(G(i)+F(t))+31,\qquad
 G(i)=(3i^2+i)/2,\quad F(t)=8t^2+3t .
\]
Every positive representation has one orientation here.
The positive coordinates are odd, \(3\nmid r\), and
\(y^2=9\bmod32\). The two absolute bounds are
\(1.415M,1.634M\), strictly inside the intervals.
The [ordinary mark](prime_row_lambert.md) is their
count modulo two. Every prime is marked. A composite
mark requires a prime times a nontrivial square.

### One product for the whole row

At slot \(j\), retain \(i\) when \((N_j-4r^2)/3\)
is a square modulo every mask prime, and \(t\) when
\(N_j-3y^2\) is a square there. Include zero. Write
\(I_j,J_j\) for these sets. One-sided filtering keeps
all \(i\). For filters within the wheel the sets are
shared. With larger filters they depend on \(j\).

Use the [69-bit ring](prime_norm_half_lottery_window.md)
\(\mathcal R=\mathbb F_2[T]/D(T)\) where the coefficient
bits of \(D\) form hex 20820cd24a0c145433. This combines
the evaluations at \(\beta,\beta^3,\beta^5\) for
\(\beta\) of order \(n\) in the binary field of degree 23.
In particular \(T^n=1\). Extend scalars in each binary
coordinate and take the trace to \(\mathbb F_4\) coordinatewise.

Let \(b_*=3^{209590324-s}\). Take \(v=1\) for shared
masks, \(v=3^{15}>n\) otherwise. For the latter let \(z\)
have order \(v b_*\). Read
\[
 \operatorname{Tr}\left[
 \left(\sum_j T^j\sum_{i\in I_j}
             z^{v(G(i)-e_j)+j}\right)
 \left(\sum_l\sum_{t\in J_l} z^{vF(t)-l}\right)\right].       \tag{1}
\]
The conjugate exponents at order \(3^u\) run once through
all classes one modulo three since 4 has order \(3^{u-1}\).
Consequently the trace retains exactly powers with exponent
divisible by \(vb_*/3\), leaving the corresponding cube root.
First this forces \(j=l\). It then requires
\[
 4r^2+3y^2=N_j+32b_* h,\qquad h\in\mathbb Z .             \tag{2}
\]
A true site contributes one times its tag. The whole box has
norm below \(18.188M^2\), and \(3^{209590324}>M^2\), so
\(|h|\le3^s\). Call any retained pair at \(h\ne0\) an alias.

For shared masks use order \(b_*\), multiply the two
unshifted unaries by
\[
 z^{-e_0}\sum_{j<n}(Tz^{-g})^j
 =z^{-e_0}\left(\prod_{a=0}^{22}
 (1+(Tz^{-g})^{2^a})+z^{-gn}\right).
\]
This deletes the last term of the power-of-two product.
With only the vertical mask there is also a one-root
formula per position. Choose \(2w=\sqrt{N_j-3y^2}\)
modulo \(3b_*\) with root one modulo three. Read
\[
 \operatorname{Tr}\left[(z+z^{-1})^{M/2-1}
                  \sum_{t\in J_j}z^{(w-2)/3}\right].
\]
The geometric sum has exponents \(2i+1\), so the trace
tests \(b_*\mid w+r\). In (2) we have
\(4(r-w)(r+w)=32b_*h\bmod 3b_*\) and \(r-w=2\bmod3\).
Thus \((r+w)/b_*=h\bmod3\). The two calculations even
agree on the phases of the aliases.

### Why independent filters work together

Fix the slope, slot and \(h\ne0\). Write \(\delta=32b_*h\).
On (2) the two mask tests reduce to whether
\(4r^2-\delta\) and \(y^2-\delta/3\) are squares,
respectively for the vertical and normal masks. These
conditions depend on separate coordinates. Each integer
pair determines at most one CRT start and one anchor
\(a\), since the anchor increments by \(m\) and the CRT
part lies in a single interval of length \(m\). Its
probability is at most
\[
          \left(K\prod_{11\le p\le2^{25}}(p-1)\right)^{-1}.
                                                               \tag{3}
\]
All products indexed by \(p\) use primes. This is a counting
argument on the original sampler, including the overlap
of observations across slots.

For \(p\nmid h\), the number of \(x\bmod p\) with
\(x^2-\lambda\) square, \(\lambda\ne0\), is
\((p+\chi_p(\lambda))/2\). Count \((x-u)(x+u)=\lambda\)
and restore the zero roots. For \(p\mid h\) all \(x\)
pass. Before restricting \(N_j\) to units the two counts
multiply. For the exact two-mask count with \(p\nmid h\),
subtract \(p-1\) when \((-3/p)=1\) and zero otherwise,
since at \(N_j=0\) both remaining tests are minus three
times a square up to square factors. With the vertical
mask alone also subtract two at inert primes when
\(\delta\) is square, coming from \(y=0\). At \(p\mid h\)
the unit count is \((p-1)(p-(-3/p))\) for either test.

For an upper bound drop the unit restriction after using
(3). With \(a_*=1,2\) filters and \(t_0=2063685\) primes
from 11 through \(2^{25}\), the odd local density is at most
\[
 2^{-a_*t_0}\,2^{a_*\omega((h,W/105))}
                  \prod_{11\le p\le2^{25}}(1+1/p)^{a_*}.
\]
Cover \([-2M,2M]^2\) by whole \(m\)-tiles of total area
below \(25M^2\). At the power of two the assigned odd target
and (2) allow at most four odd \(y\) per \(r\). Drop all
constraints at 3, 5, 7. For any mask product \(R\),
\[
 \sum_{1\le h\le Z}4^{\omega((h,R))}
   =\sum_{d'\mid R}3^{\omega(d')}\lfloor Z/d'\rfloor
   \le Z\prod_{p\mid R}(1+3/p) .                            \tag{4}
\]
The corresponding one-mask inequality uses \(2,1\) in
place of \(4,3\). The [wheel product](prime_norm_split.md)
gives \(\prod_{11\le p\le2^{25}}(1-1/p)^{-1}<8\).
Using \(M^2/(mK)<2^{22}\), both signs of \(h\), every
slot, and \(25\cdot4\cdot105\cdot2^{22+23+1}8^6<2^{78}\),
the probability of any alias is bounded by
\[
              2^{78-a_*t_0}3^s .
\]
This is below \(2^{-163}\) at \(s=1301888\) with one filter,
and below \(2^{-162}\) at \(s=2603929\) with two.

One can remove the area penalty by covering only tiles
meeting the shifted interval. At fixed slope and slot
the interval has width at most \(m(K+1)\). On such tiles
the full norm range grows by at most \(70mM\) combined
at both ends by expanding the squares. The area of the
enlarged elliptical annulus is at most
\(\pi m(K+1+70M)/(2\sqrt3)<mK\). The numbers above
retain the larger rectangle allowance.

### Using primes outside the candidate wheel

For the larger mask take \(Y=105250000\) and
\(R=\prod_{11\le p\le Y}p\). The [integer log bins](prime_norm_half_lottery_common_guard.py)
give \(t_1=6046250\) primes and \(\log_2 R<151846100\).
These auxiliary primes only restrict the two axes of (1).
The prime sampler, step and the denominator in (3) use
the original wheel. Simply assigning independent residues
to the extra primes in (3) would give an unjustified gain.

Split \(i=2u+e,\ e=0,1\). Put \(D=2^{d-4}\). After dividing
the norm by 32 and inverting three modulo \(D\), the required
dyadic class gives
\[
 6u^2+(6e+1)u+2e+8t^2+3t=E\bmod D .
\]
Here \(E\) depends on the displacement and the fixed low
bits of the label. Both unaries permute modulo \(D\),
by taking differences, so this is a permutation graph
\(t=\phi(u)\bmod D\).

Remove from \(R\) the primes dividing \(h\), leaving
\(R'\) with \(l\) prime factors. For either axis write \(f\)
for its shifted square mask of period \(R'\). Its mean is
\(\rho=\prod\rho_p\le 2^{-l}\prod(1+1/p)=\rho_+\),
with products over the active primes. Each mask variable
is transformed by an invertible affine map at these primes.
For the normalized local additive Fourier coefficients,
\[
 |\widehat f_p(a)|\le (1+1/\sqrt p)/\sqrt p,\quad a\ne0 .
\]
Indeed twice the square indicator minus the zero-root
indicator counts the two-variable solutions to
\(x^2-y^2=\lambda\). Its transform before normalization
is \(\sum_{u\ne0}\exp(2\pi i a(u+\lambda/u)/(2p))\)
with the half taken modulo \(p\). Use the classical Weil
bound \(2\sqrt p\) for complete Kloosterman sums, and
at most two zero roots. The affine changes preserve the bound.

Enlarge the interval of each axis to a consecutive interval
of length \(M\). Each class modulo \(D\) then has
\(T=M/D\) representatives. Set
\[
 B(x)=\sum_{j=0}^{T-1}f(x+Dj)
\]
on one full odd period. The vector of actual counts consists
of \(D\) consecutive samples of this function, one per
dyadic class, possibly cyclically reordered. For frequencies
of exact denominator \(u\mid R'\), each squared coefficient
is bounded by
\[
 u^{-1}\prod_{p\mid u}(1+1/\sqrt p)^2
                      \prod_{p\mid R'/u}\rho_p^2 .
\]
For \(u>1\), the squared magnitudes of the length-\(T\)
geometric sums over those frequencies add to at most \(uT\).
Remove whole periods of \(u\), then apply Parseval to the
remaining interval since \(D\) is invertible modulo \(u\).
By another Parseval and counting repetitions of the odd
period, the squared norm of the errors in the actual vector
is at most
\[
 (D+R')T\prod_{p\mid R'}\big((1+1/\sqrt p)^2+\rho_p^2\big)
 \le (D+R)T(5/4)^l\exp(5\sqrt Y).
\]
Here \(\rho_p\le(1+1/p)/2\) and summing \(p^{-1/2}\)
even over all integers up to \(Y\) costs at most \(2\sqrt Y\).
The empty product case has zero variance.

Divide this bound by \(DT^2\rho_+^2\). The ratio is at most
\[
     (D+R)5^{t_1}\exp(5\sqrt Y)/M<2^{-135900}.
\]
Indeed \(D<2^{117698032}\), \(\log_2 5<2.322\) and
\(5\sqrt Y/\log 2<75000\). Thus each vector has norm
at most \(2\sqrt D\,T\rho_+\). By Cauchy on the permutation
graph, either parity contributes at most
\(4M^2\rho_+^2/D\) pairs. This argument only uses a permutation,
so it covers arbitrary choices of the fixed low target.

The denominator in (3) exceeds \(Km/(2^{15}D)\) by
\(m=32DW\) and the small-prime product bound. Also
\[
 \sum_{11\le p\le Y}1/p
 \le\log 8+\log(Y/2^{25})<3.3 .
\]
Thus \(\prod(1+1/p)^2(1+3/p)<2^{24}\). Combining (3),
(4), both parities, both signs, all slots and
\(M^2/(mK)<2^{22}\) gives the conservative bound
\[
 \Pr(\text{any alias}) <2^{92-2t_1}3^s .
\]
At \(s=7629341\) the log base two is at most
\(-188.60978\). No independence between sites, displacements
or primes of the row was used. The packed order in (1)
has log base two \(320100608.43823\) rounded upward.

### An independent check at the shorter cutoff

There is also a direct graph estimate at \(Y=99000000\).
For conductor \(q>1\) dividing \(D\) a primitive additive
twist \((a,b)\) of the graph vanishes unless both indices
are odd, by simultaneous translation by \(q/2\). In the odd
case the magnitude is at most \(8D/\sqrt q\). Indeed the
derivative of the graph is the negative quotient of
\(12u+6e+1\) and \(16\phi(u)+3\). Its difference between
two inputs has valuation \(2+v_2(u-u')\) because \(\phi\)
preserves dyadic distances. At \(q=2^v\), split by
\(u\bmod 2^{\lceil v/2\rceil}\). The phase on each lift
is linear by direct substitution. A contributing class
needs \(a+b\phi'(u)=0\bmod 2^{\lfloor v/2\rfloor}\),
allowing at most four residues at that lower precision.

For one masked interval the sum of unnormalized Fourier
magnitudes over odd indices at conductor \(q\) is at most
\[
 q\sqrt R(1+\log(qR))\prod_{p\mid R}(1+2/\sqrt p).
\]
Expand the mask at each exact odd denominator \(u\).
The sums of frequencies \(a/q+j/u\) are distinct nonzero
fractions modulo one at denominator \(qu\). The geometric
series bound summed over all such fractions costs at most
\(qu(1+\log(qu))\). Multiply by the local Fourier bound
above, bound the unused means by one, and sum over \(u\).
By Fourier inversion on the two axes, the error from the
zero-frequency count is therefore at most
\(16\sqrt D R (1+\log(DR))^2\exp(8\sqrt Y)\), using the
geometric sum of \(q^{3/2}\). There are 5,707,119 filter
primes and \(\log_2 R<142822523\). The error bound fits
below \(M^2 4^{-5707119}/D\) with over 1.29 million bits
of margin. This verifies the earlier cut of 7,201,405
levels by a second route.

### Selection, proof and expense

With all aliases absent the answer is the old 69-bit
word \(\sum_j m_jT^j\), using forward addresses. The three
odd power sums at 1, 3, 5 give all six moments through
squaring. At most three marks are recovered uniquely,
since a difference of supports of size at most six with
all six moments zero contradicts the Vandermonde determinant
on distinct nonzero tags. Use the [locator](theta_decode.py)
and test the resulting polynomial at the consecutive tags.
Check the moments again and choose the smallest returned
position. Give no credit for four or more marks.

For a probability calculation assume Dirichlet GRH and
zero prior exclusions. Apply the [frozen-index estimate](prime_norm_prefix.md)
conditionally on the CRT start. For each slope there are
\(K\) anchors per position. For pairs at \(i<j\), freeze
\(a+i(J+b)\), with fewer than \(2K\) possible values.
The allowed slopes are consecutive, and the second label
steps by \(m(j-i)\) with the original wheel support.
The two-endpoint errors divided by the sample sizes
are at most \(2^{k+29}/K\) and \(2^{k+30}/J\). The lower
label bound uses \(H-33\) in the logarithm. Each slot
has more than \(2^{k+377}\) eligible prime anchors.
With the [wheel brackets](prime_norm_split.md), take
\[
 u=(.03240017180909\,H\log 2)^{-1}-2^{-180},\qquad
 v=(.03240017066179\,(H-33)\log 2)^{-1}.
\]
For \(Z\) primes, \(Z(4-Z)/4\le 1_{1\le Z\le3}\),
giving \((3nu-n(n-1)(v^2+2^{-180}))/4>.5272340150\).
Debit \(v(H-33)/((H-289)2^{25})+2^{-127}\) per slot
for [composite marks](prime_norm_window_batch.md),
\(2^{-60}\) for the distance test, .002002 for execution,
\(2^{-100}\) for the sampler and \(2^{-160}\) for aliases.
The resulting lower bound is **.52523198** conditional
on obtaining the word within the available time.

For the CRT draw, sample a uniform integer below \(W/105\)
using its binary length, rejecting out-of-range values and
nonunits. Combine the unit with the three fixed residues
and the dyadic condition by CRT. Acceptance per trial
exceeds \((35/16)\cdot .03240017066179\). The cap of
1,024 trials costs below \(2^{-100}\). The two large
words and the residue stream cost at most 6,259,017,065
packed bytes at the cap and below 132,600,757 in expectation.

For a proposed label require the [distance check and deterministic
trace-three proof](prime_cube_certificate.md), with an independent
[signed replay](prime_cube_compact.md). The distance loss
is covered by \(3d-H-24\ge20372533\). The smaller endpoint
gives at most 546,863,813 squares and 761,534,821 linear steps
on each path. At .0066899224 seconds per T4 square and zero
to .001 seconds per linear step, 75 days reserve, three
hours setup, 60 seconds input and four .001-second actions
per slot leave **16,171,562–17,694,632 seconds** for the
remaining computation, including the sieve, rejected draws,
CRT, local masks, products, projection, decoding and retries.

At a prime label every mask prime admits at least
\((p-1)/2\) residues on either axis by the nonsingular
conic count \(p-(-3/p)\) and the two possible partners.
Here \(R<M/2^{14000000}\) and
\(\prod_{p\mid R}(1-1/p)^{-1}<32\) by the wheel bound
and the harmonic sum above it. Counting complete periods
in either interval gives more than \(2^{160050141}\)
survivors even if we require \(3\nmid t\) on the free axis.
The latter restriction is just for a lower bound.
In fact \(G(i)-G(i')=(i-i')(3i+3i'+1)/2\) is nonzero
modulo \(b_*/3\) for distinct indices. For \(3\nmid t\)
the two factors in \((t-t')(8t+8t'+3)\) cannot both
be divisible by three, and neither can reach \(b_*/3\)
in absolute value. Such free terms are also isolated
in their triples. The extra 15 digits separate slots.
Consequently even after reduction by the ternary cyclotomic
polynomial, an explicit term list on either side exceeds
the annual bandwidth of \(2^{67}\) bits at 320 GB/s.
The result permits an implicit method for the scalar.

### Evidence

[Replay](prime_norm_window_masktrace.py) on one low-priority M4 thread.

~~~sh
nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_masktrace.py
~~~

* 2,465,422 unit pairs at 786 local shifts, 730 CRT products
  and 30 content sums passed. An independent check enumerated
  12,830,795 coordinate pairs including nonunits.
* 397 integer positions gave 394 genuine sites. All 354
  reduced rows agreed between the one-sided product and its
  root formula. Each of the 204 alias-free two-mask rows
  matched the ordinary tagged answer. On those rows removing
  both masks changed 81 answers and removing the normal mask
  changed 61. Among 150 rows with a surviving alias, 149
  gave a wrong answer. These deliberately short periods
  test arithmetic and failure modes.
* All 54 position packings matched the direct masked sums.
  Insufficient separation changed 95 answers. The physical
  ring passed 29 locator checks. There were 852 unique unit
  free sites in the separate collision check.
* Numerical controls covered 84,100 odd and 524,244 dyadic
  frequencies. The variance replay covered 576 vectors
  and 288 graph products. A separate implementation checked
  720 vectors and the local transforms through 127.
* Six timed runs of this script, including the initial
  axis correction and a failed assertion that required the
  same prime-log rounding for different bin partitions,
  used 11.63 CPU seconds, 11.80 summed wall seconds and
  123,224,064 bytes peak RSS. The final run used 2.36 CPU
  seconds. Exploration and independent checks are extra.
  No GPU or cloud use.

The next decisive question is whether the common-filter
version admits a direct evaluation of the rational
address multiplier and both masked sums after tracing,
without generating the terms protected above.
