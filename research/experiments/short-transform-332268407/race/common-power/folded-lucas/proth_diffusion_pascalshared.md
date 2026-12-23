# A single shared series for the random wheel

The earlier [8,388,608-position wheel](proth_diffusion_pascalarc.md)
had separate intermediate rows on the tested draw. Changing the
spacing makes every position use **one series at one place**, even
when we sample multiple lines. The shortest design here uses
**5,390,336 positions**, down 35.74%. This counts requests. The
cost of producing their values remains open.

The [probability calculation](proth_diffusion_pascalsharedodds.md)
assumes Dirichlet GRH and exact mark evaluation. The single-line
selection floor is **50.97206%** with 29 levels. Four lines give
**50.07784%** on 5,505,024 positions with 31 levels. The 22-line
design reaches **50.00834%** with 36 levels. Each design calls for
at most one base-three proof and an independent repeat on success.
All candidates exceed \(10^{100000000}\).

I computed the full-size block, the first power, the spacing and the
rotation for one line, and the additional offsets and spacings for the
four-line control. The readout agreed with direct counts on 824 reduced
positions. No prize-size value was obtained. The direct reference remains
[165,480 T4 GPU-years](grid_inspector.md) before confirmation.
[Replay](proth_diffusion_pascalshared.py)

## From labels to one block

Use the [parameters and draws](proth_diffusion_pascalsharedodds.md#parameters)
with
\[
 h=173060000,\quad w=159132864,\quad P=2^h,\quad B=2^w,\quad
 s=110730951,\quad F=2^sW,\quad A=2^{h+3-s}.
\]
All numbers \(N_i=1+4k_i\) are on the same residue modulo \(8P\).
Within a line
\[
    k_i=k_0+2P\,D i,\qquad D=3W(J+v).
\]
Between lines \(k_0\) changes by \(2P\cdot3W\) times the change in y.
For \(\operatorname{fold}_L(n)=\min(n\bmod2L,(-1-n)\bmod2L)\),
take \(d=\operatorname{fold}_P(k_0)\). Since \(2(s-2)>h\),
\(k_0^2=0\bmod2P\), so \(d(d+1)=k_i\bmod2P\).
Write
\[
 u=d\bmod B,\quad r=\operatorname{fold}_B(d),\quad
 g(i)=i\mathbin{\rm XOR}(i\gg1),\quad a=g(\lfloor d/B\rfloor),
 \qquad S=\frac{d-r-\operatorname{wt}(a)}2 .
\]
The low Gray bits are \(g(r)\), giving \(g(d)=Ba+g(r)\).
Here \(\operatorname{wt}\) counts one bits. All labels have the
same a, r and S.

Work over the binary field. Set
\[
 \psi=\sum_{n\ge0}z^{n(n+1)/2},\qquad t=\Delta(z)=z\psi^8,\quad
 f(t)=\sum_{j=0}^{H-1}t^{2\cdot4^j},\qquad G(t)=t f(t)^8 .
\]
Then \(p(N)=[z^N]G(\Delta(z))\) counts the positive square pairs
with even coordinate of valuation \(2,\ldots,H+1\) modulo two.
The [normalized tower](grid_parallel_pelldisklowlog.md) starts
at \(R_0=f\) and sets \(R_{l+1}=\Lambda_0 R_l+B_l\Lambda_1R_l\),
where \(\Lambda_e\) selects positions \(2j+e\) and renumbers to j.
Use \(\mathcal B_m=\prod_{j:m_j=1}B_j\) for binary mask m.
Write the [ordinary table](grid_parallel_pelldiskmix.md) in blocks
over the low field \(E_w\), for \(l\ge w\),
\[
 R_l=\sum_a\mathcal B_{Ba}\mathcal A_{l,a},\qquad
 \mathcal A_{l,a}=\sum_{x<B}C^{(l)}_{Ba+x}(t)\mathcal B_x .
\]
At the low place r use the following Laurent series, where a superscript
in parentheses denotes evaluation at the specified conjugate.
\[
 \Theta_{L,j}=\sum_{n\in\mathbb Z}z^{2Ln^2+(2j+1)n},\quad
 \mathcal F_{l,a}=\Theta_{B,r}\psi^{4\operatorname{wt}(a)}
                         \mathcal A_{l,a}^{(r)}(\Delta).
\]
The readout, subject to the test below, is
\[
 \boxed{\quad
 p(N_i)=[z^{n_0+Di}]\mathcal F_{h,a},\qquad
 n_0=S+\frac{k_0-d(d+1)}{2P}.\quad}                                      \tag{1}
\]
This reads a single coefficient of the high basis as a **series**, with
a different requested power for each label. Materializing its low-field
coordinates could require B rows.

### One block test

For the two neighboring blocks set
\[
 L_*=(u+1)(2d-u),\qquad
 R_*=(B-u)(2P-1-2d-(B-u)).
\]
Omit \(L_*\) if \(d<B\), and \(R_*\) if \(d\ge P-B\).
It suffices that \(k_i\) be at most every retained bound.
For the large grids a common sufficient condition is
\[
   \min(d+1,P-d)\min(u+1,B-u)\ge 2^{m+25},\qquad m=332192809.
\]
In fact \(k_i<2^{m+25}\) and each existing bound is at least the
product on the left. This test uses only the common residue e.

To prove (1), put \(d(d+1)/2=Pq_d+r_d,\ 0\le r_d<P\). By the
[projection formula](grid_parallel_pelldiskdual.md#telescoping-the-relative-duals),
\[
 M_d(z)=\sum_{j\ge0}p(1+8r_d+8Pj)z^j
       = z^{q_d}\Theta_{P,d} R_h^{(d)}(\Delta).
\]
For row \(g(i)\) let \(\lambda_i(d)\) be the order of its basis monomial
at d. A raw coefficient of degree c has
\(b=P(2c+\operatorname{wt}(g(i)))-i(P-1-i)>0\) if nonzero,
by the [weighted order argument](grid_parallel_pelldisklowrank.md#isolating-a-coefficient).
Its first possible output has label parameter \(b+E_i\), where
\[
 E_i=2P(\lambda_i(d)-\lambda_i(i))+d(d+1)-i(i+1).
\]
For \(i=d-j\) this excess is at least \(j(2d+1-j)\).
For \(i=d+j\) it is at least \(j(2P-1-2d-j)\).
These increase over the available offsets. The nearest exterior
offset on each side yields exactly the stated sufficient test.
All rows outside the single high block are therefore excluded.

The order of \(\mathcal B_{Ba}\) is \(-S\) by subtracting the orders
of the full and low diagonal products. For \(w\le l\le h\) put
\(d_l=\operatorname{fold}_{2^l}(d)\). Inserting the
[theta units](grid_parallel_pelldiskdual.md) in the retained block gives
\[
 z^{q_d-S}\mathcal F_{h,a}\,
  \prod_{l=w}^{h-1}\frac{\Theta_{2^{l+1},d_l}}{\Theta_{2^l,d_l}}.       \tag{2}
\]
Indeed a high Gray bit of one replaces the current root by its sibling,
and a zero retains it. In both cases the numerator then uses \(d_l\).
Each factor begins with one and first changes at
\(2^{l+1}-2d_l-1\), the distance from \(2d+1\) to the nearest
odd multiple of \(2^{l+1}\). These boundaries in the index are
multiples of B strictly between 0 and P. Every such distance is at least
the smaller of \(2u+1,2(B-u)-1\) on the sides with a neighbor.
The requested position \(j=(k_i-2r_d)/(2P)\) satisfies
\(j\le k_i/(2P)\), strictly below \(u+1\) and \(B-u\) on those sides
by the test. Every term of (2) after the shift has nonnegative order
by \(b>0,\ E_i\ge0\). Thus no positive power of the product can enter
and (1) follows.

The implementation strips empty powers of each contributing polynomial
before substitution. For \(x<B\) let \(\lambda\) be the order of
\(\mathcal B_x\) at r. Then \(t^{-(S-q_d-\lambda)}C_{Ba+x}\) is
regular by the same termwise order bound. This enables a short
calculation on small controls.

## A transition that leaves the lower field intact

There is also a way to compute the selected series without first listing
the low coordinates. At a high input mask s put
\(I=g^{-1}(s),\, c=I\bmod2,\, D_0=s\mathbin{\rm AND}(\mathbin{\rm NOT}I)\).
For every \(J_0=D_0+T_0,\ T_0\subseteq I\) as bit masks, and
\(e'\in\{0,1\}\), add to output \(J_0+e'2^{l-w}\) the term
\[
 \Lambda_{e'}^t\!\left[
 t^{BI/2+\operatorname{wt}(D_0)-\operatorname{wt}(J_0)}
 B_{w-1}^c\mathcal A_{l,s}\right].                                  \tag{3}
\]
The inverse Gray index of \(Bs\) is \(BI+(B-1)c\). In the
[half-power product](grid_parallel_pelldiskmix.md#half-powers-and-gray-indices),
with \(v^2=t\), the low factors multiply to
\((\sqrt{B_{w-1}}/v^{B/2})^c\). The remaining factors are the
required mask and the free high bits. Squaring the scalar inside
each half-power split gives (3). The ordinary high butterfly sums
the inputs before the shift by \(-\operatorname{wt}(J_0)\).

Write \(\Theta_0=\Theta_{B,r}\), \(\Theta_1=\Theta_{B,B-1-r}\).
Since \(B_{w-1}^{(r)}=z^{B/2-r}\psi^4\Theta_1/\Theta_0\) and
\((\Lambda^t_{e'} f)(\Delta)=\psi^{-4e'}\Lambda^z_{e'}f(\Delta)\),
the corresponding contribution for the series in (1) is
\[
 \boxed{\displaystyle
 \Lambda^z_{e'}\!\left[
 z^{BI/2+(B/2-r)c+\operatorname{wt}(D_0)-\operatorname{wt}(J_0)}
 \psi^{4BI}\Theta_c\mathcal F_{l,s}\right].}                          \tag{4}
\]
Here \(\operatorname{wt}(s)=2\operatorname{wt}(D_0)+c\) cancels
the other powers of \(\psi\). All displayed shifts inside (4)
are nonnegative, since \(r<B\) and the number of optional bits
is at most \(\operatorname{wt}(I)\).

## Testing cancellation before expansion

**Starting the high transition from a supplied low projection.**
At level w write \(r(r+1)/2=Bq_r+r'_0\).
Then \(\mathcal F_{w,0}=z^{-q_r}\sum_{j\ge0}p(1+8r'_0+8Bj)z^j\).
Consequently all the terms in the composition of (4) for a tested
position reduce to a single bit of the low projection, at index
\((k_i/2-r'_0)/B\) before the Laurent shift.
This holds for arbitrary input bits with the coefficient at 1 zero.
Indeed \(\Delta f(\Delta)^8=z(\psi f(\Delta))^8\).
Multiplication by the unit and composition with \(\Delta=z+\cdots\)
are triangular invertible operations on series with zero constant.
Any finite prefix can therefore be realized by a polynomial f.
The identity shows exactly which information the partial transition
would need from a dense low projection. Supplying it would already give
the requested mark.

**Expanding one high coefficient in the original polynomials.**
Set \(x=g(i)\mathbin{\rm XOR}g(d)\).
For \(x>0\), \(0\le E_i<4Px\). In fact, writing \(v_j\) for the
order of \(B_j\) at d, subtraction of the diagonal order gives
\[
 E_i=P\sum_{j:x_j=1}|2v_j-1|
      +(i-d)(P-1-2d)-(i-d)^2 .
\]
The sum is at most \(2x-\operatorname{wt}(x)\), and
\(|i-d|\le g^{-1}(x)\le2x-\operatorname{wt}(x)\) since each set bit
j in x toggles a prefix of numerical value \(2^{j+1}-1\).
At \(x=0\) the excess is zero.
For \(E_i<k_i\) the top raw degree is determined by
\(b=k_i-E_i>0\), integral in c since \(k_i=d(d+1)\bmod 2P\).
Its leading unit contributes one. It cannot enter any smaller
requested position. By the [inverse butterfly](grid_parallel_pelldiskreversebound.md#every-positive-input-can-be-tested-independently)
these formal inputs are independent when the initial polynomial f is
allowed to vary. Thus every nonempty XOR of distinct selected positions
uses at least \(\min(B,\lceil k_{\max}/(4P)\rceil)\) raw rows, taking
the largest k in the XOR. This exceeds **\(2^{159132808}\)** even
for the first position.

**Actual square series.** The formal bound permits dependencies in the
29 to 36 input terms. A [separate density estimate](proth_diffusion_pascalsharedodds.md#counting-real-marks-before-the-random-steps)
shows that for a fresh common residue outside a set of probability
below \(2^{-2000}\), assuming Dirichlet GRH and on passing the block
test, the series has more than **\(2^{134935656}\)** nonzero coefficients
even on the underlying wheel progression in one interior interval.
The selected positions form a sparse sample of this progression.
These two bounds rule out both explicit expansions. Neither bounds a
direct algorithm for a few specified powers.

## A compact request for the first mark

Each line also has an exact expression using a single rotation.
Take \(X=2^{m+27}\), \(K=X/(8P)=2^{159132833}\) and
\(c=D(1-4k_0)\bmod K\). Since \(2s>159132833\),
\(cN_0=D\bmod K\). The unit \(g_*=1+4Pc\) satisfies
\[
             N_0 g_*^{\,2i}=N_0+8PDi=N_i\pmod X
\]
since \((4P)^2=0\bmod X\). Let \(\sigma\) multiply root indices
by \(g_*\) in the [cyclic theta tower](proth_eta_field.md#the-cyclic-tower)
at modulus X for the exponents. If \(\Pi_{N_0}\) selects exponents
\(N_0\bmod X\), the line of length T, a power of two, has first
marked norm equal to the order in z of
\[
             (1+\sigma)^{T-1}\Pi_{N_0}G(\Delta)
\]
capped at X, with the cap meaning empty. In characteristic two
\((1+x)^{T-1}=\sum_{i<T}x^i\). Conjugation carries each residue to
its product by \(g_*^2\). The projected residues are distinct and
each has only one possible term below X. Use the lines separately
to handle duplicates between lines. Expanding all the factors still
visits T leaves.

This power also gives an exact test of whole-series cancellation for
the actual injection set. For any nonempty subset of the H levels the
full trace of the initial projection is the corresponding nonzero
polynomial G. Thus the conjugates form a normal basis by the
[cyclic two-group argument](proth_eta_field.md#the-section-generates-the-field).
The subgroup generated by the rotation has order
\(R=K/2^{\nu_2(D)}\), since its action on residues is translation by
the indicated step on this orbit. On its span the rotation acts as x
in \(\mathbf F_2[x]/((1+x)^R)\). The dimension generated by rotating
the line expression is therefore \(R-T+1\).
On the single-line control \(R=2^{159132832}\).
This excludes cancellation of the entire expression even after dropping
arbitrary injection levels. A leading term below X still needs a
separate computation.

## Measurements and decision

The full control used a 13,927,136-bit high index, a 159,132,862-bit
low root, a 173,059,997-bit starting power and a 159,132,809-bit
stride. The square in (1) only needs the significant bits above the
alignment. For \(\epsilon=d\bmod2\), write
\(d+\epsilon=2^l b\) with b odd. Then
\(q_d=2^{2l-h-1}b^2-\epsilon\), since \(2l>h\).
Three small prime moduli independently checked five positions each.
The M4 used 1.458081 CPU seconds for setup, 0.162323 for the guard
and first power, 0.332741 for the rotation and 2.145599 more for
the four-line address control. The timing covers the addresses.

* Equation (4) agreed with 6,404 series from an independent full
  butterfly on injected and arbitrary polynomial inputs. Of 21,292
  guarded arbitrary projection bits, 10,607 were one and all matched.
  Outside the test 8,602 of 23,591 comparisons failed.
* Independent order calculations checked 87,376 row gaps, 3,076
  exterior tests and 10,800 guaranteed inclusions. A second review
  checked 2,679,696 row comparisons through height nine.
* On 168 reduced wheels, all 824 bits matched direct enumeration,
  all rotation residues matched, and the proof decisions agreed with
  FLINT. The sample included 226 prime occurrences. Of 149 first
  proposals, 91 were prime. The small sample uses much smaller
  wheels and cutoffs than the probability calculation.
* Shared table construction used 0.015642 CPU seconds and block
  recovery 0.584263, versus 0.006917 for direct square counts
  and 0.000591 for direct proof attempts. The entire replay used
  6.751122 Python CPU seconds, 7.28 elapsed and 918,339,584 peak
  resident bytes. These measurements use one low-priority thread.
  Exploratory checks were additional. GPU and Colab use was zero.

The reduction in positions has yet to translate into a measured
discovery-time improvement. At the earlier [one-year allowances](proth_diffusion_pascalrow.md#one-attempt-over-independent-rows)
the 5,390,336-position design could spend 3.34 or 2.50 seconds per
position on average, including all shared work. Proof times in this
family remain unmeasured. Further work needs an operation on the
selected powers or the capped order that can use the special input
without producing either of the two exponential lists.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u proth_diffusion_pascalshared.py
~~~
