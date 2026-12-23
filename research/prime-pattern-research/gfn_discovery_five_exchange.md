# Moving the five base factors to the output side of a square

## Plan · December 23, 2026

Test whether five simultaneous cancellations and a shorter emission
can reduce each proof square on the existing 42-bit grid. Exchange
the five prime factors of the base with the five largest fixed primes.
The sixth fixed prime stays on the output side. A hand calculation
predicted an advantage of roughly 5 to 13 weighted operations versus
the [15-bit binary control](gfn_discovery_trit_narrow.md#matched-price-gate)
before checking field scales and signed ranges.

Require an exact carry, proof scale and parity tag. Keep the 0.995Q
guard, midpoint requirement and all candidates. Bound the word
and projection ranges over the entire grid. Use a triangular average
over small even cofactor multipliers if needed for the rotation outputs.
Test the two public controls d = 484, 538, short connected negacyclic
squares, both multipliers, wrapped signs and damaged lifts. Check the
last term removed from the output matrix and its replacement with
an independent integer calculation. Use seed 20261223197. Test
the terminal preweight and division through an inverse stage.

Charge the new prefix divisions and scale changes. Compare against
both the previous short binary schedule and the cube. Count an
ordinary product as one, an operand add as half, and a wide product
at one and two units. Explicitly price promotion of the lift sum
and an unfavorable fold cost. An operation win calls for further
implementation, with no campaign savings until matched timings
including checkpoints, throughput and verification. Run offline
at low priority with no prize labels, accelerator or cloud access.

### Physical check after the short replay

Test the actual 2,097,152-coordinate signed host transform, preweight
each input lane once, and feed the first output planes directly into
a second square. Use the full raw guard. On the first square, test a
dense vector with a constant coefficient chosen to reach about 0.994Q
and a unit impulse at the halfway point. Check all first coefficients
against the exact formula. Check the second square with separate
ordinary radix-two transforms over twelve larger primes with product
strictly above the difference bound. Reconstruct and check the emitted
integer digits independently of the shortened exit. Exercise the
narrow fallback using an unscreened geometry example at d=638. Compare
a centered prefix against the proposed unsigned variant. These host
measurements test correctness. Use a separate price gate for throughput.

## Results

The two dense connected replays and a sparse counterexample passed on
the full \(n=2^{21}\) ring. Moving five primes across the reconstruction
eliminates six Montgomery reductions per coordinate. Five inverse
transforms now need a division. With the least expensive verified
division, the matched scalar model favors the exchange by **0.95% to
1.64%** at the two price endpoints on controls 484 and 538. That margin
precedes table traffic and synchronization. Actual GPU time remains open.

[Short arithmetic](gfn_discovery_five_exchange.py)
· [Range proof](gfn_discovery_five_exchange_bounds.py)
· [Unsigned terminal](gfn_discovery_five_exchange_prefix.py)
· [Checkpoint replay](gfn_discovery_five_exchange_bridge.py)
· [Physical driver](gfn_discovery_five_exchange_native.py)
· [Host and GMP check](gfn_discovery_five_exchange_native.cpp)
· [Cost calculation](gfn_discovery_five_exchange_price.py)

### Exact recovery with six reductions

Write \(P=B^n+1,\ J^n=-1,\ H=B-J,\ R=2^{32},\ M=2^{15},\
U=2^{48}\). A predecessor crossing coefficient zero changes sign.
Let \(B=dS_0\) for the [original grid](gfn_discovery_parity_grid.md).
The five prime factors of \(S_0\) are \(q_1,\ldots,q_5\). Put the
five largest fixed primes \(s_i\) in \(S=\prod s_i\), and let the
remaining fixed prime \(p=1,091,043,329\) be \(q_6\). Write
\(T=pS_0,\ T_j=T/q_j,\ S_i=S/s_i,\ Q=ST\).
Use the original guard \(|c_i|<0.995Q\) on the negacyclic square
\(c=x^2\), with \(Q/B^2\ge5450\).

For \(\epsilon=(1,1,-1,-1,1)\) and \(1\le\ell\le16\) choose
\[
 L_i=\ell\epsilon_i(s_i-p)/2^{18}
     =\ell(48,42,-32,-18,6)_i.
\]
Compute \(u_i=H^{-1}c/(L_i S_i)\bmod s_i\) with the
[terminal division](gfn_skip_divide8.md). These field primes lack
an element of order \(2n\), so \(H\) is invertible. The integer
vectors \(k=\sum L_iS_i u_i\) and \(D=(c-Hk)/S\) are conceptual.
The numerator vanishes in every \(s_i\), and even \(L_i\) give
\(\beta=D\bmod2=c\bmod2\). Only the two diagonal terms at an even
index contribute to this parity.

Choose \(\kappa_j=1\) or the least nonsquare in \(q_j\) so
\(\sigma_j^2=-R^2M/((n/8)S\kappa_jT_j)\) in that field. The
unscaled inverse of the squared \(\sigma_j x\) plane supplies
\(t_j=-RMc/(S\kappa_jT_j)\). Let brackets center constants in
the current field and let \(\mathcal M_q\) divide by \(R\bmod q\)
using a signed Montgomery reduction. For \(j\le5\), \(q_j\mid B\)
kills the local term. Thus
\[
 v_j=\mathcal M_{q_j}\left(t_j+
 \sum_i (Ju_i)[-RM L_i/(s_i\kappa_jT_j)]_{q_j}\right).
\]
Modulo p the five ratios \(L_i/s_i\) agree up to sign. Form
\(F(b)=b-p\lfloor b/2^{30}\rfloor\),
\(W=F(u_1+u_2)-F(u_3+u_4)+u_5\), and
\(C=RM\ell/(2^{18}\kappa_6S_0)\) in p. Then
\(v_6=\mathcal M_p(t_6+[BC]_pW+[-C]_pJW)\).
The transfer carries five u words and W. All six satisfy
\(v_j=-MD/(\kappa_jT_j)\bmod q_j\).

For \(Y=\sum\kappa_jv_j\), put
\(\alpha=\operatorname{center}_{2M}(Y+M\beta)\). The exact identity is
\[
 MD=T\alpha-\sum_j \kappa_j v_jT_j.
\]
Indeed the right quotient \((MD+\sum \kappa_j v_jT_j)/T\) is
integral, congruent to \(\alpha\) since all primes are 1 modulo
\(2M\), and has magnitude below M by the guard and the bounds below.

### The shortened output

For \(a=1,3\), split the nearest integer to \(aTR/(BM)\) as
\(Rg+f\) with f centered. Round each \(-a\kappa_jT_jU/(BM)\) to
\(\psi_j\). Use independent midpoint draws \(r=(2j+1)U/16384\),
\(0\le j<8192\), with arithmetic right shifts. Compute
\[
 h=\alpha g+\left\lfloor
  (\alpha f+\lfloor(v\cdot\psi+r)/2^{16}\rfloor)/R\right\rfloor,
 \quad \gamma=(\alpha-Y)/M,\quad
 \delta=a((p-1)\alpha/M+\gamma)-d h .
\]
Substitution gives
\[
 e=aD-Bh+Jh=S_0\delta+
 \sum_{j=1}^5 a\kappa_j\frac{S_0-T_j}{M}v_j+Jh.
\]
All the quotients are integral. The exceptional coefficient cancels
because \(T_6=S_0\). Multiply the seven coefficients on the S side by
\(R B^{i\bmod8}\) for coordinate i, then reduce once. On the T side
use \(R\sigma_j(-a\kappa_jT_j/M,1,-B)\) on \(v_j,Jh,h\).
The last weight vanishes on all five rotation primes. The parity is
\(\beta\) XOR the low bit of \(Jh\). This gives eleven final reductions.

The invariant is \(S e(B)=a x(B)^2\bmod P\). Represent z by
\(x(B)=Sz\bmod P\). The next word image therefore represents
\(az^2\), with the same S at every step. A witness of 3 starts as
3S. For export of an image E, compute
\(c_{n-1}=E(B)/P\bmod S\) and descend using
\(c_{i-1}=Bc_i-E_i\bmod S\), centering carries and using
\(c_{-1}=-c_{n-1}\). The ordinary digits are
\((E_i+c_{i-1}-Bc_i)/S\). The checkpoint replay compares a serial
calculation with a tree of affine compositions in the five fields.
Import ordinary digits \(|x_i|\le2B\) using
\(k_i=\operatorname{nearest}(Sx_i/B)\) and \(E=Sx-Hk\).
Refresh from the frozen image with fresh draws before a guarded run.
The restart replay detected 62 damaged inputs and checked twelve
short restarts and 16 midpoint boundaries. Physical restart checks
used repeated coordinates. They also exhibit a valid imported image
that fails the raw guard and needs a fresh draw.

### Signed bounds and a counterexample

The range proof enumerates the bank independently and uses the
relaxed interval \(344\le d\le663\). For \(u_i\) it uses
\(|u_i|\le3s_i/4\). To bound the five rotation words together, choose
\(\ell\) minimizing the sum of their five integer bounds. For a real
\(\theta\) let \(\|\theta\|\) denote distance to an integer. The sum
\(\sum_{r=1}^{16}(17-r)\|r\theta\|\) equals the sum of shorter circular
distances between pairs of the 17 points \(0,\theta,\ldots,16\theta\)
modulo one. Sort the points. Forward arcs of lengths one through
eight positions cover every unordered pair once. For a fixed length
k the arcs sum to k, and each arc bounds the shorter distance.
Hence the weighted mean is at most \(36/136=9/34\). Apply this to
all 25 normalized rotation weights simultaneously. Some common
multiplier attains at most the mean sum.

| Certified quantity | Bound |
| :--- | ---: |
| Absolute W | 1,945,108,482 |
| Sum of five rotation word magnitudes | 4,091,109,040 |
| Exceptional word magnitude | 1,039,634,305 |
| Absolute D divided by T | 0.996064647 |
| Absolute alpha | 32,717 |
| Absolute fractional dot including draw | 5,185,521,928,818,686,911 |
| Projection error including predecessor allowance | 0.000012923 |
| Absolute h | 9,514,914 |
| Absolute delta | 1,672,983 |
| Sum of seven S input magnitudes | 4,102,296,937 |

The projection bound is below \(1/16384\), the distance from the
outer midpoints to their endpoints. The independent
[guard replay](gfn_discovery_parity_check.py) gives a span risk bound
below \(7.462\cdot10^{-12}\) at ratio 5450 under the existing
independent draw model.

One can compute only the low word of \(z=M\delta=a(p\alpha-Y)-Mdh\)
and shift it as signed when
\[
 Md+1+3\sum_{j=1}^5(p-q_j)\kappa_j |v_j|/q_j<2^{31}.
\]
This follows from the shortened output and \(|e|<B\),
\(M|Jh|/S_0<1\), substituting word bounds before launch. The two
controls pass even rounding each positive contribution up. Otherwise
use wide Y and the exact quotient \(\gamma\). Carrying only the low
word everywhere fails on the unscreened geometry at zero-based
indices (2605, 2629), \(d=638\). For \(x=SJ^{n/2}\), a draw of
\(8193/16384\) and \(a=3\), the raw constant is \(-S^2\), all u
vanish, and \(\alpha=-4\). Then \(z=-3,202,449,408\) gives **−97,731**
while signed reinterpretation of the low word gives **33,341**.
The wide path passed both connected squares.

For the five terminal divisions, write \(K=2^{30}\). Use
\(b=(\mathrm{raw}\bmod R)(2-q)\bmod R\) unsigned, then subtract
\(\lfloor bq/R\rfloor\) from the signed high word of raw.
The prefix uses \(x-q\lfloor x/K\rfloor\) after each addition. For
the sum of corrections use \(x-q\lfloor(x+3K/2)/K\rfloor\) with a
logical shift on the biased word. Half-fold their difference.
The preweighted prefix input, correction pair and join have absolute
bounds 1,785,272,410, 1,394,890,880 and 1,730,150,404. All 36,480
words from 2,280 sibling pairs agreed modulo their fields with both
reference implementations. Tests exposed 60 sign or root faults
and ten signed overflows from changing the correction or its bias.

### Full-size checks

The first square used \(a=3\), the second \(a=1\), passing the
eleven signed planes and parity directly to the next square. For
each dense input take an odd x near \(\sqrt{0.994Q/n}\) on every
coordinate and add a unit at index \(n/2\). The exact coefficients
are \((2i+2-n)x^2\pm2x-[i=0]\), with the negative cross term in
the lower half. The second square used a separate untiled radix-two
negacyclic transform on twelve other primes. Their product exceeds
\(nB^2+Q\), so equality in the twelve fields determines the integer
under the checked bounds. GMP recovered D, verified the raw square
via \(SD+Hk\), checked the projection and compared every emitted word
and parity against \(aD-Bh+Jh\).

| d | Prefix | First peak / Q | Second peak / Q | CPU s | Elapsed s | Peak bytes |
| ---: | :--- | ---: | ---: | ---: | ---: | ---: |
| 484 | unsigned | 0.994 | 0.267455 | 11.44 | 11.82 | 318,636,032 |
| 538 | centered | 0.994 | 0.306350 | 11.27 | 11.64 | 320,798,720 |
| 638 | unsigned | <0.000001 | <0.000001 | 8.71 | 11.89 | 318,554,112 |

All six squares passed under Clang undefined-behavior checking.
This covered 12,582,912 raw coefficients and 138,412,032 emitted
words. Each dense step caught a reversed seam and distinguished
1,835,008 first-plane entries from an unweighted output. These
single-core Apple M4 times include compilation and the independent
oracle. The short replay also passed 64 connected squares each with
centered and unsigned division and 256 near-guard coefficients per
version. These are correctness checks for arithmetic inside a test.
A full primality proof and accelerator timing remain outstanding.

### Matched arithmetic prices

Charge 1 for a low or high product or multiply-add, w for a wide
product or accumulate, and 0.5 for an explicit operand addition.
The [exact calculation](gfn_discovery_five_exchange_price.py)
uses \(g_r=\min(2rw,(r+1)w+r)\) for two input words shared
by r rows. At multiplier 3 the exchange before the extra prefix costs
\(47.5+28w+3g_5+2g_6\) with separate last pairs. Sharing
\(v_5,Jh\) with the fifth T output replaces \(g_5+2w\) by \(g_6\).
This is an optimized dot schedule. The host replay uses direct or
paired arithmetic for correctness without implementing every saving.

For 16 S words the unsigned schedule adds 50 units before
rounding increments, including two compressed root decodes. Two
new increments replace 16 old ones at half a unit each. The net
is \(43/16\) per S word. Centered shifts cost \(51/16\) and
centered high products \(60/16\). Charging only eight of the old
increments as displaced raises the fee by 0.25. Three-input joins,
if free, save another 0.5. The matched baseline adds 5.5 to the
published 15-bit count for these eleven fields' old increments.

| Per coordinate at a = 3 | w = 1 | w = 2 |
| :--- | ---: | ---: |
| Earlier direct with matched transform, historical rounding | 1,158.0625 | 1,285.5625 |
| 15-bit control, historical rounding | 1,157.0625 | 1,280.5625 |
| 15-bit control, matched increments | 1,162.5625 | 1,286.0625 |
| Exchange, unsigned and shared, certified low exit | 1,151.5 | 1,265 |
| Saving with separate pairs | 11.0625 | 20.0625 |
| Saving with shared pair | 11.0625 | 21.0625 |
| Saving after forcing full wide Y and subtraction | 10.0625 | 14.0625 |
| Also grant the control a conditional fused row | 7.5625 | 9.5625 |
| Also charge centered high folds | 2.25 | 4.25 |
| Also grant only the control 2.5 for grouping equal weights | −0.25 | 1.75 |

The last stress case crosses at \(w=37/36\). On both public
controls low exits are certified and the grouping discounts cancel.
The fused comparator needs another predecessor word and parity work.
For d = 638 the price code certifies two initial narrow terms and
four promoted terms if sign extension into a wide accumulate is free.
The [trit comparator](gfn_discovery_trit_narrow.md#matched-price-gate)
still loses with its prefix charges at matched exponent length.

Even compressed, the two extra correction roots per 16 S words
cost 5 MiB of logical table reads per square at four bytes per root.
The five S rows use \(8\cdot5\cdot7\) lane-dependent coefficients
per multiplier. Moving the preweight to the first split for uniform
coefficients costs 7.5 units. Absorbing the first upper root into
the prior output could save 16.5 on both arms, so neither receives
that credit. The model omits shifts, register pressure, memory
service, transfer stalls, root setup, checkpoint conversion and
independent verification. The next comparison is the two compiled
schedules at identical boundaries with the same signed ranges.
The campaign estimate remains **93,490.705158 conditional T4-years**
at modeled delivery 0.500089126765061.

### Reproduction

Use the [offline environment](gfn_discovery_prefix42.md#reproduction),
one numerical thread, assertions enabled, Clang and Homebrew GMP.
The driver compiles into a temporary directory for each replay.

~~~sh
nice -n 19 python -B gfn_discovery_five_exchange_bounds.py
nice -n 19 python -B gfn_discovery_five_exchange_prefix.py
nice -n 19 python -B gfn_discovery_five_exchange.py
nice -n 19 python -B -c 'import gfn_discovery_five_exchange as x; from gfn_discovery_five_exchange_prefix import terminal; x.terminal = terminal; x.main()'
nice -n 19 python -B gfn_discovery_five_exchange_bridge.py
nice -n 19 python -B -c 'from gfn_discovery_parity_check import guard_check; guard_check()'
nice -n 19 python -B gfn_discovery_five_exchange_native.py
nice -n 19 python -B gfn_discovery_five_exchange_native.py --case 538 --centered
nice -n 19 python -B gfn_discovery_five_exchange_native.py --case 638
nice -n 19 python -B gfn_discovery_five_exchange_price.py
~~~
