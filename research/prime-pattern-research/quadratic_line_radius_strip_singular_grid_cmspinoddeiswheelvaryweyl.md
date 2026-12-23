# Small major denominators for pure dilations

## Result · 2026-12-19

The minor-arc calculation in the [pure dilation
proof](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarypure.md) can use the quadratic
coefficient of the phase for Dirichlet approximation.
Choose the first odd multiplier coprime to the wheel
by fixing its residue. The linear phase then cancels
all the additional large-denominator complete sums.
This permits the following common exponents under
Dirichlet GRH. The four cutoffs use the [smaller
wheel schedules](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarythin.md).

| \(B\) | \(m=\lceil\log_2 M\rceil\) | \(e_0\) | \(\log_2 G\) | \(\log_2 Y\) | Groups |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1,376,256 | 1,983,340 | 26,498,308 | 166,510,646 | 82,263,424 | 10 |
| \(2^{21}\) | 3,023,361 | 25,978,297 | 166,510,647 | 81,743,414 | 7 |
| \(2^{22}\) | 6,048,103 | 24,465,926 | 166,510,647 | 80,231,043 | 5 |
| \(2^{23}\) | 12,097,363 | 21,441,296 | 166,510,647 | 77,206,413 | 5 |

The [directed product calculation](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarythintest.py)
retains lower and upper mantissas of the product of primes
from five through \(B\), rounding the two endpoints outwards
at each shift. Equal endpoint bit lengths certify the displayed
\(m\). Here \(M\) is odd and greater than one.

## Scales and clipping

Keep \(K=166490646,\ X=2^{2K},\ D=2^{111490646}\),
\(Z=X/D,\ R_0=\sqrt Z,\ H=3R_0/16,\ A_0=6DH^2\).
Use \(F=2^{e_0},\ R=R_0/F,\ T=R^2/M,\ L=6DF^2M\),
\[
 G=2^{\lfloor\log_2(T/2^{44})\rfloor},\qquad
 Y=2^{\lfloor\log_2(R/(2^{251}M))\rfloor},\qquad
 T_1=2^{\lfloor\log_2 T\rfloor}.
\]
The exact identities
\[
 \log_2 G=K+55000000-2e_0-m-44,\qquad
 \log_2 Y=110745072-e_0-m
\]
give the largest integer exponent leaving at least 20,000
bits between \(G\) and the square-root scale \(\sqrt X\),
\[
              e_0=\left\lfloor\frac{54979956-m}{2}\right\rfloor.
\]
The major-arc comparison below also retains over 20,000 bits.
The first-moment bound itself uses \(G\) and gives no
positive estimate once \(G\) is below the square-root scale.
In particular this change cannot reach \(e_0=27500000\)
with the same fixed CRT class.

Take \(A_*\) as in equation (1) of the pure dilation proof.
In each fresh group of length \(n=2^j\) use
\[
 w_0=H/(2nF),\quad
 w_*=1+2M\lceil w_0/(2M)\rceil,\quad w=w_*+2Mt,\quad
 A=A_*+Lk,\quad N_i=A-6DF^2w^2(4i+1)^2 .
\]
Here \(0\le k<G,\ 0\le t<Y\) are independent uniform integers.
The even integer \(w_0\) gives \(0<w_*-w_0<2M\), so
\[
    w_*\equiv1\bmod 2M,\qquad
    0<w-w_0<2MY\le R/2^{250}.
\]
Thus \(b=Fw\) has the required clip
\(H/(2n)<b<H/(2n)+R_0/2^{250}\).
The chosen signed indices \(-n/2\le i<n/2\) still have
\(|(4i+1)b|<H(1-3/(8n))\).
The nearest exterior absolute root is at least
\((2n+1)b>H(1+1/(2n))>\sqrt{A/(6D)}\).
As before \(X/2^{26}<N_i<X/4\), and the CRT and
trace-four classes hold for every entry.

Write \(d_i=(4i+1)^2,\ \delta=d_i-d_j\) at two distinct
positions, \(0<|\delta|<2^{46}\). The original enlargement
to \([-J,G)\), \(J=\lfloor T/2^{200}\rfloor\), holds
because \(h(t)=(w^2-w_*^2)/M=4Mt^2+4w_*t\) and
\[
    h(Y)\le 2R\,2MY/M\le 2^{-249}T .
\]
Both \(w_*,w_*+2MY\) are below \(R\).
In particular \(|\delta|h(Y)<T_1\) and \(d_i h(t)<J\).

## Why the large denominators disappear

Use \(\mathrm e(x)=\exp(2\pi\mathrm i x)\) and
\[
  W(\alpha)=\sum_{t=0}^{Y-1}\mathrm e\big((A_2t^2+A_1t)\alpha\big),
  \qquad A_2=4\delta M,\quad A_1=4\delta w_* .
\]
Set \(P_0=2^{5000},\ P=2^{504}P_0\). Use the original
major intervals \(|\alpha-b/r|\le P/(rT_1)\) for
reduced \(b/r\) with \(r\le P\) on the unit circle.
They are disjoint by \(2P^2<T_1\). On their complement,
approximate \(\theta=A_2\alpha\) by a reduced \(a/q\)
with
\[
             1\le q\le Y^2/P_0,\qquad
       |\theta-a/q|\le P_0/(qY^2)\le1/q^2.
\]
Here \(Y^2/P_0\) is an integer. Use a real lift of \(\alpha\).

**Large \(q\).** For \(q>P_0\), difference once and
enlarge the indices \(2s\) to all integers through \(2Y\).
The linear term drops out in absolute value. The same
spacing argument as in the pure proof, now with multiplier
two, gives
\[
 \begin{aligned}
 |W|^2&\le Y+2\sum_{s=1}^{Y-1}\min(Y,1/(2\|2s\theta\|))\\
      &\le 2^{40}(Y+q+2Y^2/q+2Y)<2^{-4940}Y^2 .
 \end{aligned}
\]
Indeed in each block of length \(\lfloor q/2\rfloor\)
the fractional parts are separated by at least \(1/(2q)\).
Use \(q/Y^2\le1/P_0,\ 1/q<1/P_0\) and \(Y>2^{77000000}\).

**Small \(q\).** For \(q\le P_0\), write
\(\alpha=b/r+\beta\) by reducing \(a/(A_2q)\) to
\(b/r\) with \(r>0\). Then
\[
       g=\gcd(|A_2|,r),\qquad r=qg,\qquad
       |\beta|\le P_0/(|A_2|qY^2).
\]
The first relation with \(r=qg\) follows by reducing
\(A_2b/r=a/q\). The complete rational mean is
\[
       H_{b,r}=\frac1r\sum_{t\bmod r}
                     \mathrm e\big(b(A_2t^2+A_1t)/r\big).
\]
Shifting \(t\) by \(r/g\) multiplies this mean by
\(\mathrm e(bA_1/g)\), since both quadratic corrections
have integral phase. Hence \(H_{b,r}=0\) unless
\(g\mid A_1\). In the latter case
\[
  g\mid\gcd(|A_1|,|A_2|)=4|\delta|,\qquad
  r<2^{48}P_0,\qquad
  |\beta|\le\frac{P_0}{r M Y^2}
             <\frac{2^{504}P_0}{rT}\le\frac P{rT_1}.
\]
This is a major interval, excluded here. The equality
of the gcd to \(4|\delta|\) uses \(w_*\equiv1\bmod M\).
Even if \(r\) contains an enormous wheel divisor, the
zero mean bounds the rational partial sums by \(r\).
By partial summation against the monotone phase and
\(|\delta|h(Y)<T_1\),
\[
 |W|\le 2^8 r(1+T_1|\beta|)
      \le 2^{513}M P_0 < 2^{-64000000}Y .
\]
Here \(r\le 4|\delta|M P_0\) and
\(rT_1|\beta|\le P_0 T/Y^2<2^{504}MP_0\).

Together the two cases give \(|W|<2^{-2470}Y\)
off the major arcs. By Parseval and Cauchy the contribution
to the enlarged pair integral is below \(2^{-2410}GY\).
The denominator test was made on \(\theta\), but the
major intervals for both prime sums are still in \(\alpha\).

### Range for averaging over dyadic and wheel classes

The preceding split also applies when an additional
uniform \(0\le\rho<F^2\) is used to select the center
modulo \(L\). Take the first admissible lift at least
\(A_0\) of one fixed class modulo \(6DM\), then add
\(6DM\rho\) before the \(Lk\) shift. Each of the new
first lifts lies in \([A_0,A_0+L)\). Thus clipping is
unchanged, \(W\) is identical for every \(\rho\), and
both \(C_i,C_j\) translate by the same \(6DM\rho\).
The same conclusions hold on varying the admissible
wheel class as well, using its own first lift in each
case. The local arithmetic below only uses the
difference \(C_i-C_j\) and their being units modulo \(L\).

In detail, the Weyl argument needs a power-of-two \(Y\)
with \(Y^2\ge P_0\), \(T/Y^2<2^{504}M\), \(2P^2<T_1\)
and \(|\delta|h(Y)<T_1\). For the displayed uniform
minor bound it suffices that
\(\log_2Y\ge43000000,\ m\le12349271\), since even
\(2^{513}MP_0<2^{-30000000}Y\). For the enlargement
and its Parseval estimate use \(G>T/2^{45}\),
\(J/G<2^{-155}\) and \(T>2^{204}\).
The same argument covers the entire range
\[
 \begin{gathered}
          0\le e_0\le55000000,\qquad
          \log_2Y\ge55745072-m\ge43395801,\\
          \log_2T>111490646-m\ge99141375,\qquad
          \log_2G\ge111490602-m\ge99141331 .
 \end{gathered}
\]
Here \(G\) is the length **per class**. The major
denominator, periodic approximation and local-factor
parts therefore transfer to all these classes. The
prime-error, supply and false-mark estimates below use
the table's larger \(G\) and require separate averaged
bounds at the extended exponents.

## Major-arc errors and local factors

Use the prime sums, main terms and errors \(E_i\) in
equations (5)–(7) of the pure proof on these smaller arcs.
The logarithms of \(Lr\) and both counting endpoints are
below \(2^{28}\). All the same endpoint bounds apply.
The exponent in the squared-error comparison is
\[
  2\log_2 T-\log_2 X-3\log_2 P
     >110000000-4e_0-2m-3\cdot5504\ge23576.
\]
Thus the integrated squared error for each prime sum
is at most \(2^{240}XP^3/T<2^{-23290}G\).
Using \(|W|\le Y\) here and Parseval, the two
replacements together cost below \(2^{-11600}GY\).
The periodic approximation to \(W\) costs at most
\(2^9P\) per arc point, negligible on the scale \(Y\).
If one imposes only the 20,000-bit requirement on
the displayed major-arc exponent, the same \(P\)
permits \(\lfloor(54981744-m)/2\rfloor\), an increase
of 894 in \(e_0\). This gives 18,212 or 18,213 bits
in \(\log_2(G/\sqrt X)\). The table enforces both margins.

For squarefree \(r\) coprime to \(L\), the local
Ramanujan argument stays
\(\delta\overline M(w_*+2Mt)^2\bmod r\), by the same
subtraction of \(C_i-C_j=-6DF^2\delta w_*^2\).
At \(p\mid r\) this vanishes once as \(t\) varies
modulo \(p\) if \(p\nmid\delta\), giving zero average.
For \(p\mid\delta\) the average is \(p-1\).
All remaining main terms have denominator dividing
\(\prod_{p\mid\delta,\ p>B}p\), below \(2^{46}<P\).
The real integral on each denominator is bounded by
\((G+J)Y\) using Plancherel. Hence the same upper holds,
\[
 \Pr(N_i,N_j\text{ prime})\le
 (1+2^{-150})\left(\frac{Q}{\log(X/2^{27})}\right)^2
             \prod_{\substack{p\mid\delta\\p>B}}\frac p{p-1},
              \qquad Q=L/\varphi(L).
\]
The empty product is one for \(B=2^{23}\).
At the smaller cutoffs it is at most \((1+1/B)^2\)
by the two factors in \(\delta=8(i-j)(2(i+j)+1)\).

## Supply, debits and coefficient cost

At fixed \(t,i\) the prime probability over \(k\) is
at least \(Q/\log X-2^{90}\sqrt X/G>Q/\log X-2^{-1000}\).
Since \(Q\ge3\) and \(\log X<2^{28}\), this gives
more than \(2^{166510618}\) distinct primes before the
distance cut at every table entry. For the trace-four
distance count use \(F^2M<2^{55000000}\) and
\(G>Z/(2^{45}F^2M)\) in the pure proof. The debit over
all planned visits is still below \(2^{-1400000}\).
The same supply bound survives that cut since the
marginal lower exceeds \(2^{-27}\) before its debit.

In the ordinary false-mark calculation the accumulated
cyclotomic errors up to \(u=2^{1000000}\) are at most
\(2^{90}(\sqrt X/G)(1+1000000\log2)<2^{-19800}\)
per visit. The higher tail contributes at most
\(2^{-1000000}+\sqrt X/G\). The main false-mark
debit over the schedule is below
\(1.3\cdot10^{-7}\,2^{23}/B<8\cdot10^{-7}\).
Known discoveries still cost at most \(2^{23}w_{\rm old}/G\).
The [pricing replay](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarythintest.md) therefore
applies with the same .002002 reader and auxiliary
allowance, subject to its prior-discovery and execution
conditions. Each group uses the tabulated
\(\log_2 G+\log_2 Y\) independent bits.

The root in the first row uses
\(\mathcal X(q)^7\mathcal X(q^{2^{164487263}w^2})^3\),
with odd \(w\) and the prescribed coefficient at \(A\).
Every descendant still requires its full dyadic coset.
The change increases the forced power of two and
reduces seed lengths. There is no measured acquisition
time or improvement to the cost of deterministic proof
and independent replay. This paper derivation used the
existing wheel calculation and no additional arithmetic jobs.
