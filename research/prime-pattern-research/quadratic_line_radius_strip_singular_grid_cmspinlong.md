# A finite-start bound for all very long central runs

## Protocol · 2026-12-19

At the [24-answer populations](quadratic_line_radius_strip_singular_grid_cmspinbudget.md)
with \(K=166490646\), \(W=1180672\) or \(2753536\),
seek to remove all odd central minus runs of length
\(s\ge S=K-W/2+501\) at once, allowing a rigorously charged
error below \(2^{-100}\) on all five starts combined. Test a
separate deterministic cap of one possible projection pair
throughout the entire start space above \(K+W+5\).
Use the [conic](quadratic_line_radius_strip_singular_grid_cmspinruns.md)
\(h^2+7z^2+160y^2=7\cdot2^{2K+3}\) and the branch \(h=z=1\bmod4\).
The signed \(z\) has \(z=1\bmod 2^D,\ D=K-W-1\).
For the error bound enlarge the set to the entire progression
with that prefix. Require that a pair counted there costs at
most one start per lag. Check the role of the exceptional axis.

Predict an explicit affine lattice in the ring of discriminant
minus seven. Test its two basis vectors, index, exact coset,
and shortest-vector bound in both directions on small signed
shells with and without the high valuation. Use a square sieve
with a product of two nonnegative triangular weights on the
lattice coordinates. Bound every additive twist of the required
quadratic character in two variables. Check all frequencies for
primes 3, 11, 13, then 17 and 19, and direct weighted sums for
pairs of distinct primes. Include a bad degeneracy control,
an omitted low sign, a one-bit error and direct square counts.
Compare the production exponents by integer bounds, including
the number of theoretical primes required. No construction of
the large primes or large candidate powers. Charge the actual
surviving work and distinguish an error bound from an exact
exclusion.

### Check sizes

Take \(K=4,6,8\), then \(10,12\), \(D=2,\ldots,K-1\), and odd
\(S\) from \(\max(1,D-2)\) through \(2K+1\) with \(q=S+3-D\ge1\).
Compare direct solution of the signed square congruence with the
lattice generators, including the first admissible projection
and a shifted one. Check all exact conics at each of these heights
using the even palindrome coordinates as an independent generator.
For a direct check of the character sum compare all additive
frequencies and test the positive tent majorant on three
different affine grids. Verify a singular case exceeds the
claimed bound and record both production error debits.

## Population and the congruence lattice

Here \(H=2K+3=332981295,\ N=2^H-z^2\). The [even
palindrome](quadratic_line_radius_strip_singular_grid_cmspinmark.md)
has \(h=5b-2t,\ y=(t+b)/4,\ z=a\) with
\[
          h^2+7z^2+160y^2=7\cdot2^H,\qquad h=z=1\bmod4 .
\]
At \(y\ne0\) the central minus run of its odd mate has length
\(s=1+2v_2(y)\). For a primitive answer the axis \(y=0\) is
absent, since then \(N=7t^2\) and primitivity would require
\(N=7\). The size lower bound exceeds this throughout.

For lag \(a_0\) let \(D=K-W-1\) and draw \(0\le v<2^{W-75}\).
The positions are
\[
           z=1+(27+90v)2^D+j2^{K-a_0-1}.
\]
Distinct starts at a fixed lag have disjoint signed positions
because their total initial range is less than the stride.
Enlarge to **all** \(z=1\bmod2^D\). This drops the selection at
five, the allowed multiplier interval and the detailed stride,
but each resulting pair \((h,z)\) can still charge at most
one start at a given lag. A bound for the entire group covers
every subsequent adaptive question in it.

For odd \(S\) with \(S+4\le H\) and \(q=S+3-D\ge1\), let
\(\rho=\sqrt{-7}\) in the two-adic integers with \(\rho=1\bmod4\).
Since \(h+\rho z\) has valuation one,
\[
       s\ge S\quad\Longleftrightarrow\quad
       h=\rho z\bmod 2^{S+3}.
\]
Write \(\delta=\sqrt{-7}\) in the imaginary quadratic field,
\(\pi=(1+\delta)/2,\ \mathcal O=\mathbb Z[\pi]\).
The differences of the points satisfying the two congruences,
in the coordinate \(h+\delta z\), form the lattice
\[
          \lambda\mathcal O,\qquad
          \lambda=2^{D+1}\pi^{q-1},\qquad
          |\lambda|^2=2^{D+S+4}.                              \tag{1}
\]
In fact both differences are multiples of \(2^D\).
After removing \(2^D\), write the two coordinates \(x,y_0\).
The congruence \(x=\rho y_0\bmod2^q\) implies that
\((x+\delta y_0)/2\) belongs to \(\mathcal O\) and is
divisible by \(\pi^{q-1}\) using the local choice
\(\delta\mapsto-\rho\). Here \(v_2(1-\rho)=2\) because
\((1-\rho)(1+\rho)=8\). The index in \(\mathbb Z[\delta]\)
is \(2^{2D+q}\) on either side, proving equality.

The norm of a nonzero element of \(\mathcal O\) is at least
one. At \(S=K+W+5\), (1) gives minimum squared distance
\(2^{2K+8}>4\cdot7\cdot2^H\). Thus at most **one** possible
signed pair in the full disk remains at and above this threshold
over the entire population. This is a deterministic cap.
For a single requested address at lag \(a_0\), replace \(D\)
by \(K-a_0-1\), with the specified offset in place of one.
The same cap then holds already at \(S=K+a_0+5\), or the next
odd length.

## The earlier cutoff with a charged error

Take \(S=K-W/2+501\). If there is a possible conic pair, center
at one such point and write all others as
\[
       h+\delta z=h_0+\delta z_0+\lambda(u+v_0\pi),
                    \qquad u,v_0\in\mathbb Z.
\]
The centering is for counting only. Since
\[
   \max(|u|,|v_0|)\le \sqrt{8/7}|u+v_0\pi|,\quad
   |(h-h_0)+\delta(z-z_0)|\le2\sqrt{7\cdot2^H},
\]
the allowed coordinates have absolute value at most \(L/2\),
where \(L=2^{3W/4-247}\). This uses
\(H-D-S=3W/2-497\). Set \(P=2^b,\ b=W/2-160\).
In both populations \(2L<P^2\).

Every conic pair in question makes
\[
             F(u,v_0)=160\big(7\cdot2^H-h^2-7z^2\big)
\]
a positive square below \(2^{H+11}\). Write \(\mathcal P\)
for the primes in \((P,2P]\), of cardinality \(A\).
For both sizes \(A>2^{b-22}\). Here is an elementary check.
Write \(\vartheta(m)=\sum_{p\le m}\log p\).
The binomial bound gives \(\vartheta(m)\le m\log4\) by induction.
For \(m=2j\) use \(\binom{2j}j\le4^j\) for the primes above
\(j\). For \(m=2j+1\) use \(\binom{2j+1}j\le 2^{2j}\) for primes
above \(j+1\), since the two central terms are equal.
In \(\binom{2P}P\), primes in \((2P/3,P]\) contribute nothing,
and powers beyond the first cost at most
\(\sqrt{2P}\log(2P)\) by the floor formula. Thus
\[
 A\log(2P)\ge2P\log 2-\log(2P+1)
       -(2P/3)\log4-\sqrt{2P}\log(2P)>P/3 .
\]
Both \(b>590000\) and \(3\log(2P)<2^{22}\).
At most 564 of these primes can divide any positive input
below \(2^{H+11}\), so on a square the sum of their Legendre
symbols exceeds \(A/2\).

### The two-dimensional twist estimate

At a prime \(p\in\mathcal P\) the change from \((u,v_0)\)
to \((h,z)\) is invertible, by the dyadic index in (1).
It suffices to bound the complete additive transforms of
\(\chi_p(160(E-h^2-7z^2))\) where \(E=7\cdot2^H\)
and \(\chi_p\) is the Legendre symbol. Put
\(e_p(t)=\exp(2\pi_{\rm real}it/p)\) and
\(G=\sum_x\chi_p(x)e_p(x)\).
Using \(\chi_p(t)=G^{-1}\sum_a\chi_p(a)e_p(at)\)
and completing the two squares gives at frequencies \(i,j\)
\[
      \chi_p(160\cdot7)\,G\!
        \sum_{a\ne0}\chi_p(a)e_p(Ea+B/a),
             \qquad B=(i^2+j^2/7)/4 .
\]
The inner sum is \(G\chi_p(E)\sum_{x^2=4EB}e_p(x)\).
For example, take its transform in \(B\) against \(e_p(-kB)\)
on both sides. Both are zero at \(k=0\) and equal
\(p\chi_p(k)e_p(E/k)\) elsewhere by completing the square
and \(G^2=\chi_p(-1)p\). The absolute bound is therefore
\(2p\), including zero frequency. By the Chinese remainder
theorem the corresponding bound for a product of symbols at
distinct primes is \(4pp'\).

### Summing the signs

Use \(w(t)=(1-|t|/L)_+\) on integers. Its sum is \(L\).
Its periodization modulo \(m=pp'\) is the autocorrelation
of the indicator of \(0,\ldots,L-1\), divided by \(L\).
The Fourier coefficients in the inversion formula are thus
nonnegative with sum one, since \(w(0)=1\) and \(m>2L\).
The same holds on the product grid. Hence a sum against
\(w(u)w(v_0)\) of two distinct prime characters has absolute
value at most \(4pp'\). The diagonal bound is \(L^2\).
This argument requires no interval approximation.

On the desired box the product weight is at least \(1/4\).
Squaring the sum of symbols and using the last bounds gives
\[
 \#\{\text{possible signed pairs}\}\ \le\
 \frac{16}{A^2}\sum_{u,v_0}w(u)w(v_0)
      \left(\sum_{p\in\mathcal P}\chi_p(F(u,v_0))\right)^2
 \ \le\ 16L^2/A+256P^2 .
\]
The primes and weights have been used solely to prove an upper
bound, so this costs no physical sieve or construction in a
query. By injectivity of signed positions, division by
\(2^{W-75}\) gives a per-group probability at most
\(2^{-233}+2^{-237}\). Over all five starts, the probability
of **any** lost nonzero term is less than \(2^{-230}\), without
a hypothesis on prime frequency or location, and without a
multiplier for the number of slots or questions.

| Physical schedule | \(W\) | First omitted \(S\) | \(q\) | \(b\) | \(\log_2 L\) |
|---|---:|---:|---:|---:|---:|
| TF40 | 2,753,536 | 165,114,379 | 1,377,273 | 1,376,608 | 2,064,905 |
| TF42 | 1,180,672 | 165,900,811 | 590,841 | 590,176 | 885,257 |

In a shortened search charge the loss in addition to the
.002 acquisition budget. The previous rounded-down conditional
floors .50100608 and .50059821 still apply. For exact evaluation
at any specified address the tail must still be accounted for.
The bound above relies on fresh uniform starts.

## How much work is covered?

The [half-word count](quadratic_line_radius_strip_singular_grid_cmspinmark.md)
with center run at least \(S\), including the axis before
the primitive test, is \(2^{K-(S-1)/2}\). The TF40 cutoff
covers \(2^{83933457}\) of the \(2^K\) half words.
An explicit enumeration would still visit more than
\(2^{K-1}\) words. In particular the omitted fraction is
too small to price any end-to-end discovery improvement.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmspinlong.py
~~~

The [replay](quadratic_line_radius_strip_singular_grid_cmspinlong.py)
tested 270 affine lattices, 6,750 lattice points, 131,260
conic threshold comparisons across heights and 55 diameter caps.
Choosing the opposite root failed 18,873 comparisons.
Taking one extra bit failed 9,408 and taking one fewer failed
five, the latter at the finite top boundary. The comparisons
also include small cases above the production condition
\(S+4\le H\), with the direct divisibility tested separately.
The first run caught an off-by-one modulus in the root lift,
corrected by testing bit \(j+1\) before adding \(2^j\).

Every additive frequency at five small primes agreed with the
two Gauss sums. A rank-one control exceeded the bound.
Three weighted tests each contained seven exact square points
and checked all 25 ordered character pairs. Independent paper
review reproduced the lattice, the twist formula and the
exponents in both probability estimates. The two local runs
including the stopped check used **.30 M4 CPU seconds**, .30
summed wall, peak RSS 21,118,976 bytes. No production powers,
large prime lists, GPU or cloud.

## Extension protocol after the single-letter proof

Replace the central minus by an arbitrary odd minus-centered
palindromic block of length \(l\), repeated an odd number of times.
With \(D_0=2^{l+2}-t_0^2\) for its signed trace \(t_0\), predict
\(h^2+D_0z^2+80\cdot2^s c_0^2=D_0 2^H\) for total repeated
length \(s\) and the unpowered cross \(c_0\). Test exact signs,
divisibility, the case of zero cross, and removing the power-of-two
multiplier. For \(l=1,3,5\), then 7,9, use every inner word,
odd repetitions 1,3,5 and outer even lengths 2,4,6,8. Compare
the resulting label with directly folding the long palindrome.
Check a basis in the metric \(x^2+D_0 y^2\) without assuming its
quadratic ring principal. Target one simultaneous error bound
below \(2^{-180}\) for **all** odd \(l\le W\) at
\(s\ge K-W/2+\lceil7l/4\rceil+501\). Include every block,
all repetitions and all five groups. Quantify which half words
remain.

## Repeated central blocks of every short odd length

Take a minus-centered palindrome \(B\) of odd length \(l\) with
normalized spin \((t_0,a_0,b_0)\) and \(D_0=2^{l+2}-t_0^2\).
Let \(m\) be odd, \(s=ml\). The spin of \(B^m\) has the form
\((T,V a_0,V b_0)\) with
\[
 T^2+D_0V^2=2^{s+2},\qquad T=V=1\bmod4 .
\]
Indeed the element for \(B\) has trace \(t_0\) and norm \(2^l\),
so its powers are integral linear combinations of itself and
one by Cayley–Hamilton. The sign is fixed by the normalized
trace. Matching the pure coordinates gives the congruence on \(V\).

Use an even palindrome \(P\) of length \(p=2K+1-s\ge2\)
with spin \((t,a,b)\) for the other part of the
[join](quadratic_line_radius_strip_singular_grid_cmspinjoin.md). Put
\[
 m_0=(aa_0+5bb_0)/2,\qquad c_0=(ab_0-ba_0)/8,\qquad
 h=(D_0Vt+Tm_0)/2 .
\]
Then
\[
 m_0^2+80c_0^2=D_0(2^{p+2}-t^2),\qquad
 tT-Vm_0=\begin{cases}-2z&s=1,\\2z&s>1 .\end{cases}
\]
Here \(z\) is the signed long trace. Thus \(h\) is odd and
squaring the two linear expressions gives
\[
 \boxed{h^2+D_0z^2+80\cdot2^s c_0^2=D_0\,2^H} .             \tag{2}
\]
Only the projected pair is needed, so change the sign of \(h\)
to make \(h=1\bmod4\). Since \(p\ge2\) and \(D_0=7\bmod8\),
we have \(h=\rho z\bmod2^{s+3}\) with the root
\(\rho^2=-D_0,\ \rho=1\bmod4\).

If \(c_0=0\), the two pure parts are parallel. The products
\(PB^m\) and \(BPB^{m-1}\) agree, so by
[unique word recovery](quadratic_line_radius_strip_singular_grid_cmspinmove.md)
the rooted word has period dividing \(l\). At production size
the [primitive period](quadratic_line_radius_strip_singular_grid_cmspinaxis.md)
is \(2K+1\), by the [size condition](quadratic_line_radius_strip_singular_grid_cmspintheta.md).
Thus all relevant terms have \(c_0\ne0\).

### Simultaneous error bound

For each odd \(l\le W\) take the **least odd** \(m\) with
\[
 s=ml\ge K-W/2+\lceil7l/4\rceil+501 .
\]
This is less than the threshold plus \(2l\), giving \(p\ge2\)
at either width. Every longer odd repetition contains this one
at its center. Absorb the extra copies equally into the two
outer halves. It suffices to analyze this single \(s\) for each
\(l\), with all \(2^{(l-1)/2}\) central blocks.

The affine difference lattice in \((h,z)\) has generators
\((2^{s+3},0),(2^D\rho,2^D)\), with determinant \(2^{D+s+3}\).
Divide a nonzero difference by \(2^D\), obtaining \(x,y_0\).
The first factor of \((x-\rho y_0)(x+\rho y_0)\) is divisible
by \(2^{s+3-D}\) and the second is even. Consequently every
nonzero difference has squared length at least \(2^{D+s+4}\)
for the metric \(h^2+D_0z^2\). This argument works in any of
the quadratic orders here. In a Gauss-reduced basis the sine
of the angle is at least \(\sqrt3/2\). Relative to one point
in the disk the absolute values of both coordinates are at most
\[
 \frac{2}{\sqrt3}\frac{2\sqrt{D_0 2^H}}{2^{(D+s+4)/2}}
 <\frac{2}{\sqrt3}2^{(H+l-D-s)/2}< L/2,
 \quad L=2^e,\quad e=3W/4-\lfloor3l/8\rfloor-244 .
\]

Use \(P_*=2^b,\ b=W/2-\lceil l/4\rceil-160\) in the square
sieve above. We have \(2L<P_*^2\), \(b\ge295008\),
\(3\log(2P_*)<3\cdot2^{20}\). Removing the at most four primes
of this interval dividing \(D_0\) still leaves \(A>2^{b-22}\).
The positive input \(160(D_0 2^H-h^2-D_0z^2)\) is a square
by (2), since \(s\) is odd. It is below \(2^{H+l+10}\), so
at most 1,140 of the primes can divide it. The transform
argument uses only invertibility of the affine map and of
\(160,D_0,D_0 2^H\) at the retained primes. It gives the
same \(16L^2/A+256P_*^2\) bound per block.

Multiplying by all block choices for this length and dividing
by the start count gives two upper exponents
\[
 \begin{split}
 4+2e-(b-22)-(W-75)+(l-1)/2&\le-225,\\
 8+2b-(W-75)+(l-1)/2&\le-238 .
 \end{split}
\]
The bounds are affine within each odd residue modulo eight.
Since \(5W/2<2^{23}\), the total probability of losing even
one contributing term is **below \(2^{-201}\)**. This includes
the long single-letter case with the slightly later common
threshold. Retaining its earlier special threshold separately
costs at most the additional \(2^{-230}\) above.

At each length the covered fraction of the full half-word tree
is at most \(2^{(l-s)/2}\). Even their sum is bounded by
\((W/2)2^{-(K-W/2+501)/2}\), leaving more than \(2^{K-1}\)
half words. No practical speedup follows from explicit deletion.

The extended replay compared 2,790 direct folds, 66 commuting
cases and 278 reduced bases. Omitting the power of two failed
all 2,724 noncommuting cases. Using the positive short-end
trace failed at all 30 one-letter joins. The integer checks used
both endpoints of every odd residue at both physical widths.
Independent paper review reproduced the period argument, the
reduced-basis estimate and the two worst exponents. The new
run including the original checks took **.26 M4 CPU seconds**,
.27 wall, peak RSS 21,217,280 bytes.
