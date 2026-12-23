# Predicting a representation from the candidate address

## Protocol · 2026-12-20

The [last probe bound](prime_norm_window_packets.md) allows
the entire low class and slope, but only 400 bits at the low
end of the uniform anchor. Test three ways of using much more
of the input. The observed event is finding even **one**
integer representation across the whole selected panel,
including composite and cancelling sites. Upper bounds on
this event also bound the chance of finding a prime by
retrieving a representation. An implicit parity calculation
or another primality test may use different information.

1. Predict the 512 low vertical bits using a full-width
   modular affine map of the address followed by a window,
   scattered bits, or several real or modular affine
   features. Allow arbitrary tables with access to the
   entire low class, slope and slot. Bound every prescribed
   address difference by a primitive line count in a
   chart, then count differences available to one table.
   Compare counting all diagonal entries with keeping
   only selected diagonal entries. Test adaptive lists,
   a family chosen after seeing both sampler words and
   a carry-blind control. Aim to exclude \(2^{67}\)
   such probes with probability below \(2^{-120}\)
   for one 512-bit window, even when its location may
   be selected after the draw.
2. Try exposing 13,500,000 bits at **each end** of the
   address simultaneously. Shorten the low chart by
   27,000,000 bits. Recover the proof residue on the
   lifts and the wheel on their differences. High words
   give a real strip. Check the shortest vector of the
   proof lattice, conditioned on good charts, and charge
   bad charts to all true sites. Target a probability
   below \(2^{-150}\) for the same annual number of
   probes. Test a separate odd-modulus fingerprint and
   account for all slot wraps.
3. Reverse the prediction. Give the low vertical word
   away, and predict a high vertical interval directly
   from the full label by affine pieces. Try a uniform
   area estimate at every initial wheel residue, with
   no independence assumptions. Charge real clipping,
   degenerate slopes and the number of possible pieces.
   Determine whether conditioning the calculation on
   actual low and high data gives any positive sampling
   or acquisition result as well as a cost bound.

Use signed integer controls on miniature instances, reject
a proposed identity on one discrepancy and compare counts
with direct finite histograms. Include nonunits, zero
differences, both signs, a large common divisor, carries
and information chosen after the draw. Keep prime-selection
holdouts sealed. Use one low-priority offline M4 thread and
reuse existing exact helpers. Retain the TF25 pricing and
the proof and independent replay unless a shortcut clears
the full acquisition cost.

### Direct selection test before arithmetic

Retrieving a signed representation is only one possible
strategy. Also bound the chance that a rule chooses a prime
**directly**, without a witness. Let the entire low class,
slope and independent learning data be public. Give a table
the quantized fractional parts of \(k'\) arbitrary real
affine maps on the full anchor word. Include multipliers on
all bits, high slices, low slices, overlapping windows, and
Boolean and threshold features. Try simultaneous
approximation of the slopes, then price arithmetic runs of
unchanged feature output by interval Brun–Titchmarsh. Charge
aborted short runs and all address wraps. Countercheck a rule
which sees the anchor before choosing its coefficients.
Compare the uniform bound with the original prime rate at
one window, 512 unrelated bits and 16,384 bits. Test how
many candidate proposals or extra adaptive bits remain
insufficient for .50. Require an unconditional bound below
15-fold at one 512-bit window and below 111,000-fold at
16,384 unrelated bits, relative to the previous GRH rate.
Verify the covering by direct finite tables at all offsets,
including nonunits, and exhaustive maximization within
the tables, with FLINT-certified small labels only.

For the two-ended word test, also try 22 million low and
8 million high bits by retaining the second dyadic row of
the difference equation when its modulus exceeds the chart
depth. Check the determinant and exact lattice identity
for every small valuation. For window predictors charge
only actually selected diagonal entries before applying
the quadratic inequality.

### Adaptive features

After the first fixed-table replay also allow a decision tree.
Try changing the slopes and thresholds on every path. For
small depth, charge only changes of membership in one fixed
bin per test. At greater depth compare with the
[convex lattice bound](prime_norm_rank_lattice.md) on
each leaf, splitting a candidate wrap before lifting. In
particular allow 16,384 adaptive binary tests, with thresholds
chosen freely after earlier responses. Optimizing a classifier
on independent training data can be free in this upper bound.
For the annual comparison allow perfect execution and even
free feature construction, then charge one full deterministic
path per actual proposal and an independent replay on success.
Check both endpoint prices and excess bits that could be
obtained from an external calculation.

## Direct selection

The [population](prime_norm_window_packets.md) is the same in
every calculation. Write \(E=332192840=2k,\ B=k-19,\ H=2^B\).
For the odd primorial \(W\) through \(2^{25}\), let \(w\)
be its bit length and \(\ell\) the least odd integer at least
\(w+457\). Put
\[
 D=2^{k-\ell},\quad P=D/16,\quad L=H/P,\quad
 J=2^\kappa=2^{B+1-w},\quad m_0=32HW,\quad Y=m_0J.
\]
In particular \(117522239\le\kappa\le117698471\),
\(P/J\le2^{-443},\ L/W>2^{442},\ H\le WJ<2H\).
There are \(C=L\varphi(W/105)>LW/840\) allowed classes
\(c<m_0\), equal to \(D-1\bmod 2D\), to \(1,2,3\)
respectively at \(3,5,7\) and units at the other wheel primes.
The initial class \(c_0\) fixes \(c\bmod 2DW\), leaving
\(L\) lifts. Draw \(c\) uniformly from the \(C\) classes,
\(a\) uniformly from \([0,J)\) and \(b\) uniformly from the
odd residues modulo \(J\), independently. For \(n=2^{25}\)
slots take
\[
 x_j=(a+bj)\bmod J,\qquad N_j=Y+c+m_0x_j.
\]
Fix \(c,b\) and independent coins, including training.
All direct prime upper bounds below hold without GRH.

### One table for fixed observations

Observe \(f\) integers
\(\lfloor R_i\{\alpha_i a+\beta_i\}\rfloor\), with arbitrary
real coefficients and positive integer bin counts of product
at most \(2^q\). Choose any slot from the code. Write
\(r=\lfloor(\kappa-q)/(f+1)\rfloor,\ Z=2^r\).
Put the fractional vectors for consecutive inputs into boxes
of widths \(1/(R_iZ)\), ignoring translations. Two inputs in
the first \(1+\prod_i(R_i Z)\) have the same box, giving
\[
  1\le d\le 2^{q+fr}\le J/Z,\qquad
  \|\alpha_i d\|_{\mathbb R/\mathbb Z}<1/(R_i Z).
\]
Split the anchor interval into progressions of step \(d\).
Along a progression of length \(l\), feature \(i\) crosses
at most \(1+(l-1)/Z\) boundaries by following its signed
short increment on the real line. This gives at most
\((2f+1)J/Z\) constant runs in total. On each run the slot is
fixed. Splitting once at its wrap gives at most
\((4f+2)J/Z\) arithmetic progressions of labels.

The step \(s=m_0d<Y\). A common divisor with the first label
makes the entire progression composite. Otherwise the
[interval Brun–Titchmarsh inequality](https://doi.org/10.1112/S0025579300004708)
on an interval of length \(ls\) bounds the prime count by
\(\min(l,C'l/\log l)\), using \(l\) at singleton length, where
\[
 C'=\frac{2}{.03240017066179}
     \exp\left(\frac{\kappa-r}{25\cdot2^{25}}\right).
\]
Indeed the [wheel ratio](prime_norm_split.md) covers every
prime through \(2^{25}\). At most \((\kappa-r)/25\) new
primes can divide the step, each adding at most \(2^{-25}\)
to \(\log(s/\varphi(s))\). The majorant is linear through
\(e^{C'}\), has a downward derivative jump there, and is
concave afterwards by two differentiations. Jensen therefore
bounds the total prime fraction by
\[
       \min\left(1,\frac{C'}{r\log 2-\log(4f+2)}\right)        \tag{1}
\]
when the denominator is positive. Grant extra low and high
anchor words of total length \(v\) before choosing the maps.
Each resulting fiber is an arithmetic progression of length
\(2^{\kappa-v}\) and dyadic step. Substitute \(\kappa-v\)
in (1), since the extra power of two has no totient cost.

For a product window on positions \([h,e)\) of \(u a\)
with integer translations allowed, it suffices to keep
\([h-r,e)\) for the pigeonhole step. Remove any power of
two in \(|u|\) by shifting the endpoints down and clip at
zero. Equality of those bits on the two positive odd products
forces \(\|ud/2^e\|<2^{h-e-r}\), also for a negative sign.
Use unions of these enlarged masks by odd multiplier. One
shared input suffix of length \(t\) buys every lower bit
in the masks. Minimize \(t\) plus the remaining mask sizes
over \(t\), requiring a total at most \(\kappa-r\).
Directly merging undilated windows can lose the increment
bound.

Use the [GRH comparison rate](prime_norm_window_permutations.md)
\(u_*=1/(.03240017180909(E-31)\log 2)-2^{-180}\).
The ratios are ceilings relative to a lower bound, with all
learning and inference free. Each row uses the smaller value
of \(\kappa\) for \(r\) and the larger for step penalties.

| Fixed observations | \(v\) | Prime cap, rounded up | Ratio upper | Proposals still below .50 |
|---|---:|---:|---:|---:|
| One 512-bit window | 0 | .000001625857 | 12.13 | 307,530 |
| Two 512-bit windows | 0 | .000002496411 | 18.63 | 200,287 |
| 25 binary | 0 | .000022547891 | 168.22 | 22,175 |
| 512 binary | 0 | .000447192 | 3,336.24 | 1,118 |
| 4,096 binary | 0 | .003574083 | 26,664.15 | 139 |
| 16,384 binary | 0 | .014321176 | 106,841.92 | 34 |
| One 512-bit window | 30,000,000 | .000002144464 | 16.00 | 233,158 |
| 512 binary | 30,000,000 | .000579434 | 4,322.82 | 862 |

For 10, 100, 1,000, 10,000 and 111,000 times \(u_*\),
(1) certifies respectively no positive count, 14, 152,
1,536 and 17,018 fixed binary observations below the target.
The integer search is monotone. With one 512-bit window,
even 18 extra bits selecting an entire rule after seeing
the anchor leave the cap below .50, by union over the
possible rules. Count all proposals along the all-failure
path if feedback is just success or failure. A new draw
independent of the past also admits the conditional bound.
Richer feedback needs its possible transcripts charged.

### Adaptive affine questions

At a leaf fix all the queries on its path. Each observation
now requires membership in one specified interval of the
fractional part. The same pigeonhole proof with every
\(R_i=1\) controls movement of each phase. An interval has
two boundaries, so at most \(2+2(l-1)/Z\) changes per query
on each progression. For at most \(M_0\) leaves replace
\(4f+2\) by \((8f+2)M_0\) in (1), using
\(r=\lfloor\kappa/(f+1)\rfloor\). This can lose too much
for deep trees.

Use instead one integer \(y_i\) per query and impose
\[
   y_i+l_i\le\alpha_i a+\beta_i<y_i+h_i
\]
for that leaf's interval \([l_i,h_i)\subset[0,1)\).
The lift is unique. Count disconnected outcomes by their
components. Split at the chosen slot's single wrap. Each of
at most \(2M_0\) convex integer sets has dimension at most
\(d_*=f+1\). The [lattice decomposition](prime_norm_rank_lattice.md)
gives disjoint progressions of length at least \(T_*\) except
a fraction bounded by
\[
    \epsilon+\frac{2M_0}{J}(9T_*d_*^4/\epsilon)^{d_*}.
\]
Every projected step is nonzero, since the lift is unique.
For \(f=16384,\ M_0\le2^{16384},\ T_*=2^{7079}\) and
\(\epsilon=2^{-32}\), the second loss is below \(2^{-9019}\).
The factor \(9d_*^4/\epsilon\) is below \(2^{92}\).
Using the [product bound](quadratic_line_radius_strip_square_budget.md)
to \(2^{26}\) and charging all larger step factors gives
\[
 \frac{s}{\varphi(s)}\le
 \frac{1.782(26\log2)(1+1/(2(26\log2)^2))}
 {1-117698471/(26(2^{26}-1))}<34.491.
\]
Interval Brun–Titchmarsh gives the unconditional prime cap
\[
      \frac{69}{7079\log2}+2^{-32}+2^{-9019}
           <.01406215<104910\,u_* .                         \tag{2}
\]
This includes adaptive thresholds. For variable fanout,
a path budget \(\sum_i\log_2 R_i\le F\) implies at most
\(2^F\) leaves by dividing mass equally among children.
Depth alone gives no such guarantee. One observation with
\(R_1=J,\ \alpha_1=1/J,\ \beta_1=0\) reveals the anchor.

## Locating a representation

Set \(S=2^{512}\). As in the [signed count](prime_norm_window_packets.md),
put \(g(z)=2z^2+z,\ f(t)=24t^2+9t\). Sites have
\[
 N=32(g+f)+31=(8z+2)^2+3(16t+3)^2,\qquad
 g+f=P/2-1\bmod P
\]
in \([-2H,2H)\times[-H/2,H/2)\). Both polynomials
preserve dyadic valuations of differences. A query of
\(\tau=t\bmod S\) returns all sites at the queried block
in the selected panel. Allow \(M_1=2^{67}\) queries and
arbitrary tables. Until the first hit a deterministic
policy follows its all-empty path. A composite site or
a site cancelled in the parity count still counts as a hit.

### Exact signed displacement

Take \(R=P/2^m,\ 0\le m\le4096,\ Z=H/R\). A chart fixes
\(z_0=z\bmod R\) and therefore \(t_0=t\bmod R\).
For two distinct points in this chart at the same class
\(c\), write the shifts as \(Ru,Rv\), and the signed
difference of their addresses as \(\delta\). Then
\[
 (4z+1+2Ru)u+(48t+9+24Rv)v=ZW\delta .                        \tag{3}
\]
Here \(|u|<4Z,\ |v|<Z\). When \(v\ne0\), both coordinates
are nonzero and \(\nu_2(u)=\nu_2(v)=j<\log_2 Z\).
Divide the **integer equality** by \(2^j\) before reducing
modulo \(R\). For two chart arguments the left sides now
differ with valuation \(2+\nu_2(\Delta z_0)\), since the
term from \(48\Delta t_0\) has two extra powers of two.
Thus at most **four** charts are possible at each fixed
\((u,v,\delta)\), irrespective of the common divisor.

Let \(s=\max(|u|,|v|)/\gcd(u,v)\). On the chart the
starting lifts lie on an exact line with coefficients
proportional to \(u,12v\). The common divisor after primitive
reduction costs at most 12. If the first reduced coordinate
has size \(s\), the vertical spacing is at least \(s/12\).
Otherwise horizontal spacing is at least \(s\). There are
at most \(1+12Z/s\) starts. There are at most \(8s\)
primitive signed directions and \(4Z/s\) multiples per
direction. If \(v=0\), then \(u=lZ,\ 0<|l|<4\).
Equation (3) fixes \(z\) for each \(l\), leaving at most
\(Z\) values of \(t\). Thus for **each** signed \(\delta\),
including zero, the count across all classes of distinct
ordered pairs in a common chart is below
\[
  128 Z[4Z+12Z(1+\log(4Z))]+6Z<2^{36}Z^2 .                 \tag{4}
\]
The coarser reduction before division would have charged
another factor depending on the valuation.

### Choosing blocks from an address code

For each \(c,b,j\) let there be at most \(Q\) codes of
the anchor. Let \(\Delta\) contain every possible signed
**address** difference for equal codes, uniformly in \(c\).
For a single slot count just the sites \(K\) selected by
the query lists, over all \(c,a\) at fixed slope and coins.
Group by class, code and chart. Each chosen \(\tau\)
allows \(R/S\) charts by isometry. Cauchy and (4) yield
\[
    K^2\le (CQM_1R/S)(K+|\Delta|2^{36}Z^2).
\]
Only selected points contribute to the diagonal. Use the
positive quadratic root, divide by \(CJ\ge H^2/(840P)\),
and sum over slots to obtain
\[
 \Pr(\text{any hit})\le n\left[
   \frac{M_1 Q R}{SJ}+
   \sqrt{\frac{M_1 Q|\Delta|\,2^{46+m}}{SJ}}\right].       \tag{5}
\]

For any \(q\) bits in \(k'\) disjoint runs of an odd affine
permutation modulo \(J\), \(Q=2^q\) and
\(|\Delta|\le2^{k'+1}J/Q\). In the difference each run is
all zeroes or all ones according to the incoming borrow.
The other bits are free. Invert the multiplier and allow
two signed lifts. Translation may vary with \(c,b,j\).
The multiplier may depend on \(b,j\) and independent coins.
A choice of multiplier depending on the full draw needs
the union of the possible difference sets or a separate
selection charge.

For arbitrary real maps on \(x_j\), use the largest occupied
code count \(Q\) over translations. Every possible difference
satisfies \(\|\alpha_i\delta\|<1/R_i\). Take representatives
of all occupied cells for one maximizing translation.
Add every such \(\delta\) of magnitude below \(J\) to each
representative. At each sum in \((-J,2J)\) at most \(3^f\)
representatives can contribute, since each original bin is
equal or adjacent to the resulting bin on the circle. Hence
\(Q|\Delta|\le3^{f+1}J\). Coefficients must have the same
slopes throughout this argument. For a code on \(a\), a
signed difference can give up to two signed differences on
\(x_j\) at the wrap, costing a further factor two here.

| Observed product bits | Runs | \(m\) | Log base two of diagonal cap | Log base two of cross cap |
|---|---:|---:|---:|---:|
| 512 | 1 | 0 | −351 | −173.5 |
| 512 | 64 | 0 | −351 | −142 |
| 512 | 512 | 0 | −351 | 82 |
| 1,024 | 1 | 223 | −62 | −62 |

For a single window, choosing its location after the
whole draw costs fewer than \(2^{27}\) possibilities.
The caps are still below \(2^{-146}\) and \(2^{-34}\)
for 512 and 1,024 bits respectively. The scattered
512-bit bound in (5) is vacuous. Formula (1) can still
price direct prime selection from those bits.

## Revealing both ends of the address

Now put \(U=2^u,\ R=P/U,\ M=H/R=LU,\ Q=2^q,\ T=2^h\).
Disclose \(x\bmod Q,\ \lfloor Tx/J\rfloor\) and the whole
class and slope. In the two cases below \(Q\ge4,\ U\mid R\)
and \(V=\max(1,MQ/R)\le U\). A chart has lifts
\(z=z_0+Rr,\ t=t_0+Rw'\) in a \(4M\) by \(M\) box.
Write \(A=4z_0+1,\ B'=48t_0+9\). The proof condition gives
\(Ar+B'w'=\mathrm{constant}\bmod U\) with exactly
\(4M^2/U\) raw sites per chart.

### Difference conditions

For a pair sharing the disclosures the nonzero difference
\((a',v)\) of lifts satisfies
\[
  Aa'+B'v+R(2a'^2+24v^2+4a'r+48vw')=0\bmod MQW.           \tag{6}
\]
Horizontal differences require \(MQ\mid a'\) and vertical
ones \(MQ\mid v\), both impossible. Write
\(a'=2^j\alpha,\ v=2^j\beta\), both reduced coordinates
odd by (6). Then \(A\alpha+B'\beta=0\bmod\min(R,MQ/2^j)\).
As \(z_0\) varies, the slope \(-A/B'\) is uniform in the
class \(-1\bmod4\) up to this precision by the same
valuation argument as in (3). The allowed chart fraction
is at most \(p_j=4\max(V,2^j)/(MQ)\).

If compatible, the remaining dyadic difference row is
\(\alpha r+12\beta w'=\mathrm{constant}\bmod D_j\), where
\(D_j=\max(1,V/2^{j+2})\). Its determinant with the proof
row is odd. Since \(D_j\mid U\), their joint homogeneous
lattice is exactly \(D_j\) times the proof kernel modulo
\(U/D_j\). To see this, reduce both rows modulo \(D_j\),
force both entries to be multiples of \(D_j\), then divide.
The determinant is \(UD_j\). Intersecting with the wheel
row gives determinant at least \(UD_j W/(3g_0)\), with
\(g_0=\gcd(a',v,W)\), by CRT and
\(\gcd(a',12v,W)\le3g_0\).

### Short vectors and the real interval

For \(D'=U/D_j\) put \(K_0=\sqrt{D'}\,2^{-\eta}\).
A nonzero proof vector shorter than \(K_0\) has two nonzero
coordinates of common valuation \(i\). There are at most
\(4K_0^2/2^{2i}\) possibilities, each costing at most
\(4\cdot2^i/D'\) in chart fraction. Sum to bound the bad
fraction by \(32\cdot2^{-2\eta}\) for each modulus.
Union over at most \(1+\log_2 V\) moduli. Charge every
raw site in a bad chart across all positions, dividing
by \(CJ\). This gives an any-hit loss below
\(2^{42-2\eta}(1+\log_2 V)\). On good charts the shortest
joint vector is at least \(\sqrt{UD_j}\,2^{-\eta}\).
For eligibility still use the unconditional \(p_j\).

A shared high interval forces
\(|\Delta(g+f)|<2H^2/T\). In lift coordinates the strip
has form \(|4a'r+48vw'+\mathrm{constant}|<2M^2/T\).
For \(s=\max(|a'|,|v|)\), slicing along the coordinate
of the larger shift bounds the area by \(M^3/(sT)\).
The convex hull has perimeter at most \(10M\). Pick's
formula in the joint lattice, or the segment length for
collinear points, bounds the number of starts by
\[
    \frac{3g_0 M^3}{s T U D_j W}
            +\frac{6M\,2^\eta}{\sqrt{UD_j}}.                \tag{7}
\]
The additive one fits since \(\sqrt{UD_j}\le U\le M\).

### Summing and applying the moment

Use \(p_j/D_j\le16\cdot2^j/(MQ)\) and
\(p_j/\sqrt{D_j}\le8\cdot2^j\sqrt V/(MQ)\).
Expand \(g_0=\sum_{d\mid g_0}\varphi(d)\). The shell
\(s=i\,d\,2^j\) has at most \(8i\) pairs divisible
in both entries by \(d2^j\). Summing \(1/s\) up to
\(4M\) gives at most \(32M/(d2^j)^2\).
Thus \(\sum p_jg_0/(sD_j)<2^{14}/Q\), using
\(\sum_{d\mid W}\varphi(d)/d^2\le W/\varphi(W)<16\).
For the boundary use at most \(16M^2/2^{2j}\) nonzero
pairs with both entries divisible by \(2^j\).
Thus \(\sum p_j/\sqrt{D_j}\le256M\sqrt V/Q\).

When \(QT\le 2^{442}U\) and
\(T2^\eta\sqrt V\le2^{442}\sqrt U\), the diagonal,
area and boundary in the mean per chart cost at most
\(4,\ 3\cdot2^{14},\ 1536\) times \(M^3/(QTUW)\)
respectively. For counts \(A_0\) of good sites grouped
by \(c\), the two ends and \(\tau\), sum over \(R\)
charts and use Cauchy over the \(R/S\) charts per \(\tau\).
This yields
\[
  \sum A_0^2<50692\,H^2L/(S W Q T).
\]
For the ends of **the anchor**, translation to \(x_j\)
permutes the low word and can split a high interval
between two bins. Splitting by the actual high bin and
using Cauchy costs at most two in the moment. Applying
Cauchy to the lists for all \(CQT\) disclosures gives
\[
   \Pr(\text{good hit})\le
     n\sqrt{2M_1\,50692\cdot840/S}.
\]
The total including bad charts is **below \(2^{-184}\)**
for both choices.

| \(u\) | \(q\) | \(h\) | \(\eta\) | Max \(\log_2 V\) | Bad-site cap |
|---:|---:|---:|---:|---:|---:|
| 27,000,000 | 13,500,000 | 13,500,000 | 120 | 0 | \(2^{-198}\) |
| 30,000,000 | 22,000,000 | 8,000,000 | 140 | 13,052,811 | \(2^{-210}\) |

If the ends of **all** slots are disclosed, the low words
are determined by one low word. At most \(nT\) circular
intervals arise from all high boundaries together. Each
slot's high word is constant on each piece. Use \(CnTQ\)
groups and split counts rather than merging any. This
costs \(\sqrt n\) relative to one unsplit slot, giving
a total below \(2^{-172}\) with the displayed constants.

For a prime \(2^{511}<p<2^{512}\), also try predicting
\(t\bmod p\) with \(x\bmod p\) given. Take
\((u,q,h,\eta)=(22001024,22000000,0,120)\).
At given \(c,x\bmod p,t\bmod p\), the norm leaves at most
two \(z\bmod p\). Split by these roots. In a common chart
both differences are multiples of \(p\). Replace each
shell divisor \(d\) by \(pd\), and each boundary spacing
\(2^j\) by \(p2^j\). This saves \(p^2\) in both terms.
The diagonal fits because \(Qp^2\le2^{442}U\).
Use \(2R\) chart and root choices in place of \(R/S\).
For \(a\bmod p\) there are two possible wrap cases, so
allow another factor two and \(CQp\) disclosures. The
good-hit cap is \(n\sqrt{4M_1\,50692\cdot840/p}\), below
\(2^{-183}\) including the bad-chart loss. This controls a
different fingerprint even though the address wrap is not
a multiple of the prime.

## Predicting the other end of the vertical coordinate

Fix the **initial** wheel class \(c_0\), slope and slot.
There are \(LJ\ge H^2/(PW)\) equally likely labels.
Disclose \(\tau=t\bmod S\) for any \(S\mid P\), and try
\[
    |V'-A'N-B''|\le\delta H,\qquad
    X=8z+2,\quad V'=16t+3,\quad N=X^2+3V'^2 .
\]
The line can depend on \(c_0,b,j,\tau\). At three there
are six wheel pairs. At every other wheel prime \(p\)
there are \(p-\chi_p(-3)\) pairs by the quadratic character
sum at a unit value. Their product is below \(22W\),
using \(2\prod_{p\mid W,p>3}(1+1/p)\le
(4/3)W/\varphi(W)\).

Fix the wheel pair and \(\tau\). The horizontal coordinate
\(z\) is fixed modulo \(SW\). At each \(z\), \(t\) is fixed
modulo \(PW\) by isometry and the vertical wheel residue.
Place disjoint axis-parallel cells of widths \(8SW,16PW\)
at the sites. The label interval gives \(|X|<12H,\ |V'|<7H\).
Cells fit within \(13H,8H\) respectively, and change \(N\)
by at most \(512HPW\). Enlarge the allowed halfwidth to
\(e=\delta H+8PW+512|A'|HPW\).
For \(|A'|H\le1/96\) the vertical derivative has magnitude
at least \(1/2\), giving area at most \(104He\).
Otherwise completing the square gives an elliptical annulus
of area at most \(2\pi e/(\sqrt3|A'|)\), allowing a missing
inner ellipse. Both bounds are below
\(512\delta H^2+8192HPW\). Divide by cell area and \(LJ\),
sum over all \(S\) low words and wheel pairs. The per-slot
probability is at most
\[
                  88\delta+1408PW/H.
\]
With \(\delta=16\cdot2^{-512}\), even \(2^{67}\) affine
pieces per slot give below \(2^{-338}\) for any hit on
the panel. A coefficient selected using additional label
information must be covered by the counted pieces.

## Replay and costs

[Exact controls](prime_norm_window_addresses.py) and Arb
outward bounds run on one low-priority Apple M4 thread.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_addresses.py
~~~

* The optimal code tables chose 61,903 prime slots on
  139,776 inputs in 882 toy panels, versus 52,374 for one
  fixed slot and 137,788 when seeing all flags. These are
  in-sample maxima on \(127+480x\). The run decomposition
  had 20,787 runs, 1,622 wraps and 384 nonunit panels.
  Adaptive controls verified 25,717 intermediate lattice
  points in 176 leaves on 3,584 inputs. An independent
  prime-researcher checked 64 mask plans on 61,440 inputs.
  Merging helped 56 plans and ignoring dilation failed 40.
* At sides 64 through 512 the replay counted 222,558
  ordered pairs in 1,879 displacement cases with 220,926
  nonhorizontal lines, 5,076 same-label pairs and 864
  horizontal pairs. There were 360 code checks and 48
  optimized tables selecting 4,862 sites. The two-ended
  replay tested 1,440 kernels with 48 strict refinements,
  152 failures of the simpler high-precision slope and
  2,632 strip pairs. It found 480 split odd roots and
  672 carry splits. A second signed enumeration agreed
  on 588 labels and 875 unordered repeated pairs.
  The [earlier residue](prime_norm_window_packets.md)
  is corrected to \(A_1A_2=\rho^2(D-1)\bmod 2D\).
  The proof there only uses invertibility. The previous
  value \(-\rho^2\) failed on every repeated pair here.
* Independent checks covered 46,380 displacement keys,
  94,500 lines, 627 sites and 932 offsets, plus 144
  exhaustive bands, 1,695 sites, 64 planted contacts
  and four larger band checks. The agent separately
  reviewed the lifted decision tree, the wheel factor at
  three, the two dyadic rows, the real strip and the
  bad-chart debit. Four timed parent runs used **4.05 CPU
  seconds**, 4.48 summed wall seconds and 85,950,464 bytes
  peak RSS. The separate agent runs used about 1.56 CPU
  seconds. No GPU, cloud or predictive confirmation data.

Under Dirichlet GRH the [previous prime supply](prime_norm_window_permutations.md)
exceeds \(2^{166096821}\) prime anchors per initial class,
slope and slot, \(2^{214494741}\) including all initial
classes. No prior exclusions. The .82291973 net floor
requires exact timely acquisition of the parity bitmap.
It already charges extra marks, distance, sampler and
.002002 execution loss. Only an actual proof and independent
replay count. The packed stream is below 121,142,671
expected bytes and capped at 6,252,966,511 with a 4 MiB
bitmap. The [trace-three path](prime_cube_compact.md)
and signed replay each cost 546,863,815 squares at
.0066899224 T4 seconds and 761,534,824 linear operations
at zero or .001 seconds in this schedule.

| Linear charge | Seconds per path | Primaries after one replay | Annual cap from (2) | With all 365 days free of overhead |
|---|---:|---:|---:|---:|
| 0 ms | 3,658,476.49 | 5 | .070311 | 7 primaries, .098436 |
| 1 ms | 4,420,011.31 | 4 | .056249 | 6 primaries, .084373 |

The charged calendar reserves 75 days, three hours of
setup, 60 seconds input and four .001-second actions per
slot. With one primary plus replay, 16,070,899–17,593,969
seconds remain for all other setup, wheel, CRT, rejected
draws, acquisition, transfer, recovery and retries. The
selection upper bounds grant free features and use the
specified full path per proposal. They do not price a
different cheap composite test or an implicit parity sum.
No exclusion or speed credit follows from the toy rates.

Next test nonlinear functions of the full anchor. A
quadratic phase with a primitive leading coefficient
has a complete sum bound. Test whether it survives every
Fourier combination on a path, interval clipping, odd
sieve steps and selection of the slot. A linear term near
a rational frequency is a necessary adversarial control.



