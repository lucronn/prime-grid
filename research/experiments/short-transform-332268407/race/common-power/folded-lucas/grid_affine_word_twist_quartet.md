# How much of a primality calculation can four signs share?

A **single common base-three power** decides any subset of the
[powered Gaussian grid](grid_affine_word_twist.md), including all
6,553,600 candidates at once. The full-grid exponent needs at least
671,913,969 bits. Even for just four signs of one product, writing
one packed residue per binary square would cost at least **1.5398
times** the summed writes in the four separate chains.

Sharing only a leading power gives a closer result. For any 3,078,175
survivors, even crediting all equal formal exponents across all moduli
as a single state, the signed binary schedules below can improve the
step count by at most **1.542 times**. A construction comes within
0.0038% of the minimum step count for the most densely grouped selection.
On reduced grids the common prefix saved less than 0.06% of the packed
output bits. Both shared tests agreed with FLINT on all 660 inputs.
[Replay](grid_affine_word_twist_quartet.py) · [Base-three criterion](grid_affine_word_twist_proof.md)

## One exponent for four orientations

Use \(m=2^j,\ j=21,\ k=54,\ M=4m\). For each product \(P=|ab|^2\)
take the four choices of conjugates of a and b, writing z for their
product, \(w=2^kz,\ \alpha=1+iw^m,\ N=|\alpha|^2\). Put
\[
 B=2^{km}P^{m/2},\quad D=\operatorname{Im}(z^m),\quad
 E=(N-1)/M=2^{km-j-1}(2^{km-1}P^m-D).
\]
The interval checks give \(B+2<2^{166101780}\),
\(332196491\le\lfloor\log_2E\rfloor\le332203535\), and
\(332196514\le\lfloor\log_2N\rfloor\le332203558\).

Let T be the prescribed order-M checkpoint in the base-three proof.
For any \(h=2^s u\) with u odd and \(s\le j+1\), test
\(3^{Eh}=T^h\bmod\alpha\). At a prime this follows by powering.
Conversely raise a pass to \(M/2^{s+1}\). It gives
\(3^{u(N-1)/2}=-1\bmod\alpha\), forcing the order of three at every
rational prime dividing N to be divisible by \(2^{km+1}\). This is
the sufficient condition proved in the [Euler argument](grid_affine_word_twist_proof.md#why-either-pass-suffices-including-nonprimitive-coordinates).
Only \(h\bmod M\) is needed to adjust the target.

Take \(F=\operatorname{lcm}_i E_i\) in a quartet, \(h_i=F/E_i\).
For odd real and even imaginary coordinates, squaring adds one to
the two-adic valuation of the imaginary part, since the real part
stays odd. Thus \(v_2(E)=km-1+v_2(\operatorname{Im}z)\), using
\(|\operatorname{Im}z|<2^{26}\) and its nonvanishing. For
\(a=x+iy,\ b=u+iv\), the largest \(v_2(h_i)\) in the quartet is
\[
 \left|v_2(xv+yu)-v_2(xv-yu)\right|.
\]
Across all 1,638,400 products the maximum is 21. Exactly 1,092,185
products have spread zero.

Across the **entire grid**, \(v_2(\operatorname{Im}z)\) ranges from
1 to 23. The upper endpoint occurs at
\((5405+3062i)(6097+1202i)\) whose imaginary part is 25,165,824.
The resulting global spread of 22 meets the bound \(j+1\) exactly.
Hence the same formula for F works on any subset. One computes
\(3^F\bmod\operatorname{lcm}_i N_i\), projects to each N and compares
against the corresponding powered target. The full-size calculation
has only been priced.

For different orientations within one quartet, a common divisor of
two N values is odd and divides the difference in D values, of
magnitude at most \(2P^{m/2}<2^G,\ G=52855573\). The same difference
bounds the gcd of the two parenthesized factors in E. The product
of any list of integers divided by its LCM divides the product of
pairwise gcds, by comparison at each prime. Thus for t members,
\[
 \log_2 F\ge t\cdot332196491-(t-1)(km-j-1)-\tbinom t2G,\qquad
 \log_2\operatorname{lcm} N_i\ge t\cdot332196514-\tbinom t2G.
\]
The last column divides the product of these bounds by
\(t\cdot332203559\cdot332203535\). It counts packed output writes
alone for a conventional binary power initialized at the leading bit.

| Members | Minimum log₂ F | Minimum packed width in bits | Lower write ratio |
|---:|---:|---:|---:|
| 2 | 498,291,223 | 611,537,455 | 1.3805 |
| 3 | 611,530,382 | 838,022,823 | 1.5479 |
| 4 | 671,913,968 | 1,011,652,618 | 1.5398 |

## Extending the same power across products

Any selection of 3,078,175 survivors has at least one pair in a
quartet, so its F is a multiple of a pair exponent above. Testing
all 4,401,545 survivors includes a full quartet. With one packed
product-modulus write per binary square the resulting lower bounds
at 320 GB/s are as follows. The widths are in decimal terabytes.

| Labels | Minimum log₂ F | Minimum product width | Write years |
|---:|---:|---:|---:|
| 3,078,175 | 498,291,223 | 127.819 | 6,307.07 |
| 4,401,545 | 671,913,968 | 182.772 | 12,161.01 |

Suppose instead we use \(L=\operatorname{lcm}_i N_i\). Call a label
isolated if coprime to all the others. No N divides another since
they are distinct, their ratio in increasing order is below \(2^{7045}\)
and each is 1 modulo \(2^{113246208}\). Hence **every prime is
isolated**. The isolated labels have product dividing L. In the two
rows a one-year LCM write budget would thus require at most **488**
and **361** isolated labels respectively.

Given L and the product Z, the isolated labels are exactly those with
\(\gcd(N_i,Z/L)=1\), by comparing valuations at each prime. Thus
any such extreme compression already gives a way to discard nearly
all the candidates. In the first row, each isolated label contributes
at least \(498291223\cdot332196514\) bits to the common power writes,
over 1.4999 times its own separate upper cost. In the second row the
factor exceeds 2.0225. This comparison concerns the power stage.
The cost of forming L and identifying isolated labels is additional.
The actual number of isolated labels is unknown.

## Shared leading powers and signed tails

Let \(r=166101758\). The common leading exponent
\(H=B^2/(M2^r)\) is an integer since \(2km-j-2\ge r\).
Each E has the form \(2^rH+\delta\) with
\(|\delta|\le 2B/M<2^r\). Compute \(3^H\) once modulo the LCM of
the chosen N values for P, project to each N, and process the r bits
of \(|\delta|\) with digit signs chosen by the sign of \(\delta\).
For a negative bit, divide the squared residue y by three using
\((y+(y\bmod3)N)/3\), exact because \(N=2\bmod3\).

To bound alternative signed prefixes, let each path start at any
\(|e|\le2^{1024}\) and end at its E via \(e\mapsto2e+d\),
\(|d|\le2^{1024}\). Correction powers are free. Equal integer e on
different paths can be combined even when the paths reach them at
different times. This covers bounded signed corrections and arbitrary
repartitioning of shared states. A path using t further steps satisfies
\(|E/2^t-e|<2^{1024}\).

Two positive numbers U,V have relative gap
\(1-\min(U,V)/\max(U,V)\). The following bounds apply after *any*
separate power-of-two rescalings of the two target exponents.

* **Different products.** Normalize each arm norm raised to m into
  \([1,2)\), take its floor at scale \(S=2^{104}\), and multiply
  the two scaled integers. Keep the leading 64 bits c. The product
  truncation before taking those bits is below \(4S\) at scale
  \(S^2\). Thus in the chosen power-of-two scale the true leading
  term lies in \([c,c+2)\), even at a binade boundary. More precisely
  the upper error is below \(1+2^{-39}\). The relative cross term
  is at most \(2/B\), so the scaled E lies in \((c-1,c+2)\).
  The smallest adjacent difference of all 1,638,400 sorted words is
  911,219 and \(2c_{\min}-c_{\max}=10403898221980\). With equal scale
  exponents the absolute gap exceeds 911,216. With unequal ones
  the closest possible ratio is bounded by
  \((c_{\max}+2)/(2(c_{\min}-1))\). Both give relative gap above
  \(2^{-46}\).
* **Same product.** Write \((X,Y)\) and \((U,V)\) for the componentwise
  absolute values of the two normalized complex powers
  \(a^m/|a|^m,b^m/|b|^m\). The four normalized D values are
  \(\pm XV\pm YU\). Half their smallest separation is
  \(\min(XV,YU,|XV-YU|)\). Using floors at scale S, the minimum
  over the grid is approximately \(2.52591\cdot10^{-7}\) with
  absolute truncation error at most \(4/S\). This exceeds \(2^{-22}\).
  The relative gap of E therefore exceeds
  \(4\cdot2^{-22}/(B+2)>2^{-166101800}\). Unequal power-of-two
  rescalings give a gap larger than one third.

The replay uses 192-bit interval enclosures with unique integer floors.
A separate calculation with 144 fractional bits and repeated truncated
integer squaring reproduced the two mantissa gaps and the minimum
phase numerator at scale \(S^2\).

## Step and width accounting

If the gap exceeds \(2^{-g}\), a state \(e\ge2^{1025+g}\) cannot
serve both targets. Their remaining scaled exponents would each be
within \(2^{1024}\) of e. Every path must visit at least
\(332196491-1024-g-1\) such states by counting remaining steps
\(0\le t\le332196491-1024-g-2\). The initial size constraint forces
a path at least this long, and large states increase strictly.

Consequently each path has at least \(A=332195420\) states exclusive
to its product, including at least \(C=166093666\) states exclusive to
its label. For K labels occupying Q products, count the final C states
for every label, plus the preceding \(A-C\) for one member of each
product. The lower and constructive upper counts of distinct updates
are
\[
 KC+Q(A-C), \qquad Kr+Q(332203535-r).
\]
The upper count uses the explicit common leading power. These limits
apply to the signed schedules targeting E. A different power DAG,
modular coincidences between unequal exponents, and a direct decision
without the chain require separate analysis.

For standard packed writes, each of the final C states costs at least
\(L=332196514\) bits. Among the other \(A-C\) states per path,
combining t labels still costs \(tL-\binom t2G\) bits by the LCM
bound. This also holds for a common Gaussian multiple since its norm
is divisible by each N. Each selected pair within a quartet can share
at most \(A-C\) charged states. With R selected within-quartet pairs,
the total is at least \(KLA-RG(A-C)\) bits.

The [42-bit histogram](grid_affine_word_twist.md#shared-divisibility-checks)
has 332,984 full quartets and 652,361 with three survivors. Taking the
largest groups first minimizes Q and maximizes R, by moving a label
from a smaller occupied group to a larger one with remaining capacity,
or equivalently by majorization of the sorted occupancies.
For \(K=3078175\) this gives \(Q=915064,\ R=3744142\).
The distinct step count is between 663,259,105,761,806 and
663,284,035,400,378 for that grouping. The lower bound holds for every
selection of K labels. This grouping optimizes sharing, with no claim
about its chance of containing a prime.

| K | Minimum Q | One L-bit write per distinct state, years | Packed LCM writes, years |
|---:|---:|---:|---:|
| 2,220,391 | 629,136 | 1,946.17 | 2,719.34 |
| 3,078,175 | 915,064 | 2,727.30 | 3,797.84 |
| 4,401,545 | 1,619,518 | 4,112.28 | 5,530.64 |

Times round down under 320 GB/s with 365.25 days per year, charging
one external write at each counted update. The columns are alternatives.
Arithmetic, input traffic and other writes are omitted.

## Reduced checks

For \(k=16,m=16\) the first 12 and next 12 eligible prime norms gave
576 labels, six prime. For \(k=13,m=32\) the first four and next four
gave 64 labels, all composite. The prefix method used 99.9414% and
99.9506% of separate packed binary output bits respectively. The
joint power and signed prefixes agreed with direct modular powers
and FLINT for every label.

Two additional quartets were selected for a prime at the upper limit
\(v_2(h)=j+1\). At \(k=15,m=16\) the norms
5 and 4,933 yield the 714-bit prime with \(z=157-4i\).
At \(k=17,m=32\) the norms 5 and 15,661 yield the 1,609-bit prime
with \(z=137-244i\). Adding three quartets with norms 5 and
13, 29 or 53 to the first of these gave a 16-label check spanning
four distinct products. A single 6,235-bit exponent modulo the
9,957-bit LCM correctly identified the two primes in this group.
Across 165 quartets, 154 of the 660 within-quartet multipliers
were even and nine labels were prime. One replay used 2.31 CPU
seconds after imports.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_affine_word_twist_quartet.py
~~~
