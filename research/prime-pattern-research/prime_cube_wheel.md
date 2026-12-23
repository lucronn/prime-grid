# Trading dyadic divisibility for a 23-dimensional search

## An independent five-moment certificate · 2026-12-19

For the [larger-wheel protocol](prime_cube_compact.md)
the **untrimmed** \(2^{23}\) positions suffice for a
conditional lower bound above half at both cutoffs.
The proof below uses five moments and coarse rational
bounds. It does not need the seven-set census. With the
ordinary marker, even charging for a 46-bit decoder,
the lower bounds before prior exclusions are **.5116**
and **.5218**, respectively. They assume Dirichlet GRH,
the specified random draw and an exact reader within
the projected budget and execution allowance.

### Parameters and a bounded-size certificate

Write \(k=166096404,\ H=2k,\ X=2^H,\ n=2^{23}\).
For \(B=2^b,\ b=19,20\), define
\[
 W=\prod_{3\le p\le B}p,\quad w=\operatorname{bits}(W),
 \quad\ell=\min\{j\ge w+457:j\ {\rm odd}\},\quad
 d=k-\ell,\quad D=2^d,\quad S=2D,\quad m=SW,
 \qquad K=2^{k+\ell-w-8}.
\]
Products are over primes. Choose the wheel and all
parameters before sampling any offsets or anchors.
We have \(\ell-w\in\{457,458\}\) and
\[
 2^{k-(\ell-w)}<m<2^{k-(\ell-w)+1},\quad
 X/256<mK<X/128,\qquad K/2\le Y=\lfloor X/(256m)\rfloor<K .
\]
The inequalities are strict at the first lower endpoints
because \(W>1\) is odd. The original cutoff 1129 gives
\(w=1590,\ \ell=2047,\ K=2^{k+449}\), so the new
step is between one quarter and twice the old step.

Here is a rational certificate using only short products.
Sieve the integers through \(B\) in blocks of length 512.
For each block record the count, \(P_j=\prod p\),
\(Q_j=\prod(p-1)\), and \(P_j^\circ\) omitting two.
Divide by small primes through 1024 in the sieve,
starting each prime's strikes at its square. The products
have at most 10,240 bits. Include two in the density.

1. For \(R=m/\varphi(m)\) start \(L=U=2^{64}\).
   Replace \(L\) by \(\lfloor LP_j/Q_j\rfloor\) and
   \(U\) by \(\lceil UP_j/Q_j\rceil\). At any block
   endpoint \(L/2^{64}\le R\le U/2^{64}\) for that
   prime prefix. At most 2,048 downward or upward
   roundings each cost at most 25 final units on
   either side by \(R<25\) below. The bracket width
   is below \(2^{-47}\).
2. To recover \(w\) start \(l=h=1,\ E=0\) enclosing
   the running odd product by \([l,h]2^E\).
   At each block form \(l'=lP_j^\circ,\ h'=hP_j^\circ\)
   and put \(a=\max(0,\operatorname{bits}(h')-96)\).
   Replace \(l,h,E\) by \(\lfloor l'/2^a\rfloor\),
   \(\lceil h'/2^a\rceil\), \(E+a\). Equal endpoint
   bit lengths certify \(w=E+\operatorname{bits}(l)\).
   If they differ, refine the mantissa precision before
   assigning \(w\). The bounds below hold for either
   parity of \(w\).

Only the short products, bounded mantissas and counts
enter this check. The physical CRT and computation of
the actual mask still have to account for the wheel.

For independent comparison use the [two-sided
Rosser–Schoenfeld bounds](quadratic_line_radius_strip_square_budget.md)
and \(.69314<\log2<.69315\).
For \(p=R/\log X\), the mean parameter \(\lambda=np\)
satisfies
\[
 \frac{1.781\,n b}{H}(1-\eta_b)<\lambda
   <\frac{1.782\,n b}{H}(1+\eta_b),\qquad
 \eta_b=\frac1{2(.69314\,b)^2}.
\]
In particular \(R<25\) and

| \(b\) | Lower bound for \(\lambda\) | Upper bound for \(\lambda\) |
| ---: | ---: | ---: |
| 19 | .852 | .858 |
| 20 | .897 | .903 |

The preceding certificate specifies how to check the
endpoints independently. The analytical bounds here
use the displayed rational inequalities directly.

### Physical support, boxes and rounding

Use the [circle construction](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcycle.md)
with the new parameters, 23 shifts and \(M=8X,\ C=2048\).
Take the odd \(0<c_0<2W\) solving \(Dc_0=2\bmod W\),
\(A_0=m\lceil3X/(4m)\rceil+Dc_0-1\), and
\[
           N_e=A_0+m(a+e\cdot\Delta),\qquad 0\le a<K.
\]
The labels are in \((3X/4,7X/8)\) since
\(0<A_0-3X/4<2m\) and \(23mY\le23X/256\).
They are one modulo every odd wheel prime, seven
modulo 24 and \(D c-1\) with \(c\) odd. The trace-four
proof, norm identities, triangular normalization and
mod-three clipping are valid. The moment and error
estimates also allow a different **fixed unit residue**
at five if the corresponding \(c_0\) is used and the
residue at three is preserved.

Under independent uniform shifts, the [seven-vertex
box argument](prime_cube_seven.md) still applies. All
prime divisors of every relevant determinant are in
the wheel, \(Y\ge 2^{k+448}\), and \(p>2^{-25}\).
With box side \(2^{k+120}\), all outer endpoints are
inside \((X/2,X)\), the volume error is below
\(1401\cdot2^{-328}\), and the coordinate error relative
to the main term is below \(2^{-62}\) apart from the
logarithmic variation. The latter is below \(2^{-28}\)
per coordinate. The resulting independent-tuple
bounds are \((1\pm2^{-25})p^r\), \(r\le7\).

In the Fourier transfer \(Y<K\le2^{k+450}\). The
nonzero integer of magnitude at most \(2^{115}Y\)
used in the [rounding proof](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcycle.md)
still has fewer than \(2^{21}\) prime divisors larger
than \(2^{102}\), since \((k+565)/102<2^{21}\).
Those denominator primes exceed \(B\). The numerator
range, exceptional frequency, smoothing and boundary
estimates therefore give the same \(2^{-42}\) discrepancy
at every real frequency. The one-or-two event uses
three rectangles per split. With 23 replacements
the error is at most \(69\sqrt2\,2^{-42}\). The
same total \(2^{-35}\) budget covers transfer, sampler
caps, denominator collisions and the distance loss below.

### Five moments at full width

Let \(Z\) count prime visits under the uniform law.
From the [degree-five cube bound](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcubemoment.md)
use just
\[
 [1\le Z\le2]\ \ge\ Z-\binom Z2+2\binom Z4-5\binom Z5.
\]
The number of dependent four-sets is
\(D_4=n(3^{23}-2n+1)/8<10^{17}\), and the number
of dependent five-sets is
\[
 D_5=(n-4)D_4+(8^{23}-3\cdot6^{23}+3\cdot4^{23}-2^{23})/6
      <8.3\cdot10^{23}.
\]
Drop the positive dependent four-sets. Every dependent
five-set contains an independent four-set, so its
probability costs at most \((1+2^{-25})p^4\).
Consequently the probability under uniform shifts exceeds
\[
       F_5(\lambda)-.00057,\qquad
       F_5(x)=x-x^2/2+x^4/12-x^5/24 .
\]
Indeed \((2D_4+5D_5)p^4<.000565\) using \(p<1.08\cdot10^{-7}\).
Replacing the positive fourth binomial coefficient by
\(n^4/24\) costs at most \(\lambda^4/(2n)<6\cdot10^{-8}\).
Replacing the negative terms by their full powers weakens
the lower bound. The \(2^{-25}\) relative errors cost less
than \(2^{-24}\) since the sum of magnitudes is below two.
Now \(F_5'(x)=1-x+x^3(8-5x)/24>0\) for \(0\le x\le1\).
The two lower endpoints give \(F_5(.852)>.5142\)
and \(F_5(.897)>.5244\).

### Mark, decoding and prior losses

The ordinary marker's extra marks have the form \(pf^2\)
with \(f>B\). The [cofactor argument](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearband.md)
through \(2^{128}\) uses only the same unit class and
the bound on \(m\). Its two-endpoint error as a fraction
of starts is at most \(2^{29}\sqrt X/(Kf)\) per \(f\).
The larger-\(f\) count is at most \(K/f^2+1\) per
eligible \(f\le\sqrt X\). Since
\(\sum_{f>B} f^{-2}\le1/B\), the full debit is below
\[
          \frac{\lambda H}{B(H-258)}+n\,2^{-127}
                                      <.0000018 .
\]
The primitive version omits this charge.

The original 48-bit decoder works with the shorter
tag range. In the [46-bit norm-one group](quadratic_line_radius_strip_singular_cancel_projection.md)
the order is \(n+1\), divisible by three. Prioritize
singletons and charge every genuine pair whose sum
also has norm one. A ratio of order three is necessary
and sufficient, so there are fewer than \(n+1\) such
pairs among the \(n\) tags. For each pair choose a
differing coordinate and freeze the other shifts before
conditioning on distinct denominator primes. In the
uniform replacement the first prime has probability
at most \(h=1.08\cdot10^{-7}\) on \(K\) starts, and
the other, given the anchor, at most \(h\) on \(Y\)
starts, by the same progression bound. Both indicators
in the Parseval comparison have mean square at most
\(h\) on their respective intervals of lengths \(K\)
and \(K+Y\). Thus the pair debit totals at most
\[
             (n+1)(h^2+\sqrt2\,h\,2^{-42})<10^{-7}.
\]
Charge distinctness once jointly, as in the transfer
budget above. This extra ambiguity does not arise at
48 bits.

Subtract the .002002 execution allowance and all these
debits from the degree-five lower bound to obtain the
opening figures. Prior discoveries reduce either bound
by at most \(n w_{\rm old}/K\) for \(w_{\rm old}\)
excluded labels. If the decoder finds two primes,
certify one original label and replay it independently.

### Where the cost moves

The [Chebyshev bound](prime_trace_zero.md)
\(\theta(B)<1.017B\) gives \(w<1540000\) and
\(\ell<1541000\). With \(N=Dc-1\) we have
\((c-1)/(D-1)<2^{2\ell+1}\). Since \(c\bmod D\)
is uniform on odd residues by the odd wheel step
and \(D/2\mid K\), the chance that any retained
label is too close to a multiple of \(D\) is at most
\(n2^{2\ell+2}/D\). In particular this is smaller
than \(2^{-150000000}\).

In the [trace-four primary and alternate proof](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearband.md)
each path has \(H-d-1\) prefix steps and \(d-2\)
terminal steps. Relative to the original counts,
put \(v=\ell-2047\). The square count per path
is \(498291255+v\), with up to \(830488157+3v\)
linear operations. At the original hardware proxy
the combined penalty is below 29,830 T4 seconds.
Even subtracting this full penalty from 16,720,764
seconds leaves over 1.989 seconds per retained slot.
The accepted input uses \(\log_2 K+23(103+92)\)
bits, rounded up to 20,762,668 bytes.

The omitted bit halves the number of explicit tags.
The scaled offset arithmetic also changes. With
\(P\) the product of the 23 denominator primes,
\(P<2^{2369}\). Each subset sum \(u_e\) satisfies
\(u_e/S<46WP<2^{w+2375}\). This keeps all offsets
distinct modulo \(P\) by the same singleton-residue
argument and keeps the unscaled carry below \(M\).
The [fixed-coordinate filter](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcyclerow.md)
now has lift exponents \(t=\ell+1,\ell+2\) in the
two orientations. Its required inequality
\(2^{2t+5}\max_e(u_e/S)<2^{d-3}\) still holds.
Those operands can now reach millions of bits where
the original examples used thousands. The circle
length and the unmeasured cost of obtaining the
coefficient remain central to the time estimate.
These are conditional arithmetic bounds, with no
fitted model or production timing.
