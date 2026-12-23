# Starting with a known positive representation

At equal screening through \(2^{24}\), drawing uniform coprime pairs
\((x,y)\) and testing \(x^2+12y^2\) saves **47 draws in 5,386,642**
at the 50% threshold. The extra sampling work has no allowance in
that figure. This comparison uses the [affine prime-count bounds](grid_affine_depth.md)
and the [same progression](grid_order_new_theta36_line.md) for both strategies.
The [replay](grid_order_new_theta36_knownpair.py) verifies the numerical bounds
and enumerates three small controls.

| Screen Y | Yield ratio, all pairs | Yield ratio, coprime pairs | 50% coprime draws |
|---:|---:|---:|---:|
| 19 | 1.06129801 | 1.07230758 | 25,455,340 |
| 4,096 | 1.00165414 | 1.00168039 | 10,732,304 |
| 65,536 | 1.00039283 | 1.00039410 | 8,074,847 |
| 16,777,216 | 1.0000085761 | 1.0000085795 | 5,386,595 |

The ratios compare prime probability per accepted draw against uniform
integers in the same progression that pass the same screen. All draws are
independent with replacement given a fresh q. Different distributions on
pairs, for example weights depending on representation multiplicity, would
require separate analysis.

## Exact test and controls

For \(n=13\bmod24\), the [Eisenstein count](grid_order_new_theta36_line.md#which-coefficient-to-read)
gives one positive pair for each prime. A coprime pair excludes inert
divisors, since any such divisor would divide both coordinates. With only
split prime factors the total positive count is \(\tau(n)/2\). Consequently,
given a coprime pair, uniqueness among **all** positive pairs is equivalent
to primality. Checking only those pairs with coprime coordinates would
misclassify \(13^3\), which has two pairs, one coprime. Dropping the initial
coprimality check would misclassify \(325=5^2+12\cdot5^2\).

The replay enumerated all CRT classes and lifts, checked the resulting
pair set independently by rows, and checked the criterion against FLINT
primality on all 57,735 labels. It agreed on all 8,258 primes and all
49,477 composites. Total uniqueness alone misclassified 587 composites.

| q | X | Labels | Primes | Pairs | Coprime pairs |
|---:|---:|---:|---:|---:|---:|
| 757 | \(2^{27}\) | 7,388 | 1,193 | 6,642 | 6,047 |
| 761 | \(2^{27}\) | 7,349 | 1,178 | 6,685 | 6,072 |
| 2,081 | \(2^{31}\) | 42,998 | 5,887 | 38,954 | 35,601 |

The controls put \(W=6\) and keep \(3X<q^3\). A fast full-size uniqueness
test remains open. A known pair gives no way here to exclude a second one.

## Uniform sampler

Use \(X=2^{332192810}, W=9699690\) and the usual fresh product q of
216,697 distinct 512-bit primes with duplicate abort. Let
\(S=4Wq,\ r=1+2Wq,\ K=\lceil X/S\rceil,\ L=r+KS\).
Require \(L\le n=x^2+12y^2<L+KS,\ n=r\bmod S,\ x,y>0\).

Pick independently uniform allowed residue pairs modulo each CRT component
of S. Modulo 24 take x coprime to six and y odd, giving 96 possibilities.
For each \(p>3\) dividing S, \(n=1\bmod p\).
Write \(\chi(p)=1\) for \(p=1\bmod3\) and \(-1\) for \(p=2\bmod3\).
Draw a uniform projective slope \(t\bmod p\), retrying if
\(d=1+12t^2=0\). Infinity gives \((1,0)\), and finite slopes give
\((1-2/d,-2t/d)\). Each other point determines its slope uniquely.
There are \(p-\chi(p)\) choices because \(-12\) is a square exactly for
split primes. Combine residues \(0\le u,v<S\), then independently draw
\(i,j\) uniformly from zero to \(\lfloor\sqrt{L+KS}/S\rfloor\).
Set \(x=u+iS,\ y=v+jS\). Reject the whole draw for zero coordinates,
outside the annulus, a divisor through Y, or failed optional coprimality.
Every allowed positive pair has exactly one preimage under the lift and
the same probability.

## Counting and error bounds

Put \(T=\prod_{19<p\le Y}p\), \(V=\prod_{19<p\le Y}(1-1/p)\),
\(H=\prod_{3<p\le Y}(1-\chi(p)/p)\), and
\(H_q=\prod_{p\mid q}(1-\chi(p)/p)\).
The progression contains \(KV+O(T)\) screened integers with absolute
error at most T by complete periods. For pairs the quarter-annulus area
is \(\pi KS/(4\sqrt{12})\). The CRT count modulo S is
\(96\prod_{p\mid S,\ p>3}(p-\chi(p))\).
For each prime dividing T, zero norm excludes \(2p-1\) residue pairs
in the split case and one in the inert case. Thus the local retained
fraction is \((1-1/p)(1-\chi(p)/p)\). Multiplying by the area gives
the screened pair count to leading order
\[
  K V\,\frac{\pi}{\sqrt{12}}H H_q.
\]
Each prime occurs once, so the leading ratio to ordinary screened yield
is \(\sqrt{12}/(\pi H H_q)\). The infinite product for H equals
\(\sqrt{12}/\pi\) by \(L(1,\chi_{-3})=\pi/(3\sqrt3)\), omitting
the factor at 2. The table uses finite products with rational outward rounding.

For coprimality apply Möbius inversion over \(m\mid x,y\). Terms vanish
unless \((m,ST)=1\). Up to \(D=2^{25000000}\), imposing \(m\mid x,y\)
keeps the same number of allowed CRT classes modulo \(STm\), dividing
the density by \(m^2\). For mesh \(h=STm\), rounding the number of y
positions in each column costs at most \(2\sqrt X/h+1\) per ellipse and
residue pair. The monotone column heights give a Riemann sum error at
most another \(2\sqrt X/h+1\). Subtracting both ellipses gives relative
error at most \(1000h/\sqrt X<2^{-5000000}\), using
\(S<2^{110948890}\) and \(T<2^{24700000}\).

For \(m>D\), \(m^2\mid n\) permits at most \(K/m^2+1\) labels.
Each has at most \(\tau(n)\le16^{65536}n^{1/16}\) pairs since
\(e+1\le16\cdot2^{e/16}\) and for \(p\ge65536\),
\(e+1\le p^{e/16}\). Summing to \(m<2^{166096406}\) costs less than
\(K2^{-3000000}\), using \(K>2^{221243920}\).
Extending the main Möbius series costs at most \(1/D\). The resulting
additional multiplier on the **yield** is
\[
 \zeta(2)\prod_{p\mid ST}(1-1/p^2).
\]
The factors belonging to q in both formulas differ from 1 by less than
\(2^{-492}\) in total. A relative allowance of \(2^{-100}\) covers the
arithmetic approximations other than the explicitly rounded products.

For each nonexceptional q, use the [prime first moment](grid_affine_depth.md#prime-count-on-one-attempt)
at one position with small modulus \(4W\) and reduced residue r. This
puts prime labels per K between \(a(1-2^{-26})\) and \(a(1+2^{-58})\),
where \(a=W/(\varphi(W)\log X)\). The coprime probability after screening
to \(2^{24}\) lies between \(1.28680018\cdot10^{-7}\) and
\(1.28680021\cdot10^{-7}\). The replay tests the adjacent integer
thresholds with the unrounded bounds in \(1-(1-p)^k\), including the
exceptional q and witness losses. A successful
[order certificate](grid_radial_order_tree.md#certificate) would prove
a winning-size prime. These calculations estimate candidate counts only.
