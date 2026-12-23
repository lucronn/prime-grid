# Zero symbols at the first reduced pair

## Test and conclusion · 2026-12-19

Freeze any [rounded grid](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcycle.md)
and draw the common anchor uniformly. At each slot use
the actual [prefix-28 index](prime_trace_feature.md)
\(i=\lfloor 2^{28}(N+1)/X\rfloor\) and reject if either
of the two Jacobi symbols with numerators
\[
          A_i=U_{i+1}-U_i,\qquad B_i=(U_{i+1}+U_i)/3
\]
vanishes. Can the rule beat sixteen additional ordinary
sieve primes in expected fraction of raw labels removed?
What remains if a conventional sieve through \(2^{45}\)
is already available on the same inputs?

* This rejection loses no primes. It removes **less than
  .008** of the labels in expectation, against **more than
  .0126** for sixteen ordinary primes. The pooled prime
  fraction among survivors rises by less than \(1/.992\),
  or **1.008065×**.
* Beyond a conventional sieve through \(2^{45}\), the
  expected number of additional rejected labels in the
  entire \(2^{24}\)-slot grid is **below .93**. This
  comparator is hypothetical. It uses the same labels
  and wheel as the symbol rule.

Both estimates hold for every fixed slot before averaging
over slots. They bound rejection by zero symbols. Ranking
by the two nonzero signs, or using the whole pattern of
other slots' zeros to rank a survivor, needs a separate
argument.

## Prime restrictions and averaging the actual prefix

Use \(X=2^{332192808},\ K=2^{166096853}\) and
\(N=C_e+ma\) for \(0\le a<K\), with
\(2^{-8}\le mK/X<2^{-7}\). All labels are between
\(3X/4\) and \(7X/8\) and coprime to every prime
through 1129. Write \(\alpha=2+\sqrt3\),
\(\alpha^j=U_j+\sqrt3 V_j\). The [integer identities](prime_trace_symbols.md)
give
\[
      A_i B_i=V_{2i+1},\qquad 3B_i^2-A_i^2=2.
\]
In particular an odd prime \(p>1129\) in \(A_i\)
requires \((6/p)=1\), and one in \(B_i\) requires
\((-2/p)=1\). No such prime belongs to both.

Use a square root of three in the field of \(p^2\)
elements. Write \(r_p\) for the multiplicative order
of \(\alpha^2\) there. Frobenius gives
\[
       p\mid V_t\ \Longleftrightarrow\ r_p\mid t,\qquad
       2r_p\mid p-(3/p).
\]
Only odd \(r_p\) can occur for \(t=2i+1\). For a prime
label the [proof order condition](quadratic_line_radius_strip_singular_grid_cmspinoddthreeprice.md)
gives the order of \(\alpha\) exact two-part
\(2^{166094357}\), so the order of \(\alpha^2\) is even.
This proves the rejection rule even when the raw
numerators exceed \(N\).

For analysis take \(a\) uniform on the **real** interval
\([0,K)\) and denote this averaging by \(\mathbb E_c\).
The argument of the floor defining \(i\) moves uniformly
over an interval of length \(L=2^{28}mK/X\), where
\(2^{20}\le L<2^{21}\). For any odd \(h\),
\[
           \Pr_c(h\mid t)\le 1/h+1/L .                    \tag{1}
\]
Indeed each full period of \(h\) unit cells contributes
length one, and the remaining partial period at most one.
If \(t_0,t_1\) are the smallest and largest values of \(t\),
then \(t_0>402653184,\ t_1<2^{29}\),
\(t_1-t_0\le 2L+2\) and \(t_1/t_0<1.011\).

For a cutoff \(z\ge1129\) let \(P_z\) be the probability
on **integer** anchors that some prime \(p>z\) divides
both \(N\) and \(V_t\). On a fixed prefix cell of real
length \(l\), there are at most \(l/p+1\) such anchors
for each \(p\mid V_t,\ p>z\), since \(p\nmid m\).
There are fewer than \(2^{22}\) cells and fewer than
\(2^{30}\) distinct primes per cell by \(V_t<4^t\).
Thus
\[
         P_z\le \mathbb E_c \sum_{p>z,\ p\mid V_t}\frac1p
                           +2^{52}/K .                     \tag{2}
\]
The extra term pays for all endpoint errors without
assuming independence of an index and a label residue.

## A rank sum for the original wheel

For \(y\ge1\) put \(k=\lfloor(y+1)/2\rfloor\).
The log mass of primes above 1129 with odd rank at most
\(y\) is bounded by
\[
 \sum_{\substack{r\le y\\r\ {\rm odd}}}\log V_r
   < k^2\log\alpha-k\log(2\sqrt3)
   <1.317k^2-1.24k \le (2k-1)^2/3\le y^2/3 .
\]
The first inequality uses \(V_r<\alpha^r/(2\sqrt3)\);
the quadratic comparison has negative discriminant.
For \(0<y<1\) the log mass is zero.
Writing \(\theta(x)=\sum_{p\le x}\log p\), we obtain
\[
 \sum_{\substack{1129<p\le x\\r_p\ {\rm odd}}}
           \frac{\log p}{r_p}
 \le \int_0^\infty
       \frac{\min(y^2/3,\theta(x)-\theta(1129))}{y^2}\,dy
 =2\sqrt{(\theta(x)-\theta(1129))/3}.
\]
This counts each prime at its own rank just once. Use
\(\theta(1129)\ge1590\log2>1102\) from the bit length
of the [full primorial](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearband.md)
and \(\theta(x)<1.017x\) from the
[Rosser–Schoenfeld upper bound](https://doi.org/10.1215/ijm/1255631807).
Integrating again gives
\[
 \sum_{\substack{p>1129\\r_p\ {\rm odd}}}\frac1{p r_p}
 \le \frac{2}{\sqrt3\log1129}
      \int_{1102/1.017}^{\infty}
               \frac{\sqrt{1.017x-1102}}{x^2}\,dx
 =\frac{1.017\pi}{\sqrt{3\cdot1102}\log1129}.
\]
Here \(1/p=\int_p^\infty x^{-2}\,dx\) and
\(1/\log p\le1/\log1129\). The integral follows by
substitution \(u=\sqrt{1.017x/1102-1}\).

The \(1/L\) term in (1) need only cover primes actually
appearing in the prefix cells. Their reciprocal sum is
below 32. Up to \(2^{52}\) even the sum over all integers
above 1129 is at most \(52\log2-\log1129<30\), and the
remaining fewer than \(2^{52}\) primes cost at most one.
Equations (1) and (2) therefore give
\[
      P_{1129}<
       \frac{1.017\pi}{\sqrt{3306}\log1129}
                  +32\cdot2^{-20}+2^{52}/K < .008 .        \tag{3}
\]
For the last comparison use \(\pi<22/7,\ \sqrt{3306}>57.49\)
and \(\log1129>7\).

## Additional rejections beyond a deep conventional sieve

For fixed odd \(r\), each prime with rank \(r\) above \(z\)
is \(1\) or \(-1\bmod 2r\). There are at most
\(r\log\alpha/\log z\) such primes by the size of \(V_r\).
The number in \((z,z+y]\) is at most \(2+y/r\).
Hence in increasing order the first two reciprocals cost
at most \(2/z\), and the \(j+2\)-th prime is at least
\(z+jr\). Comparing the decreasing sum to its integral,
\[
       \sum_{p>z,\ r_p=r}\frac1p\le
              \frac2z+\frac1r\log(1+c r^2),\qquad
              c=\frac{\log\alpha}{z\log z}.
\]
Sum over \(r\mid t\). The divisor count \(\tau(t)\)
has continuous mean below 23 by pairing divisors and
applying (1) to the odd ones below \(2^{15}\),
\[
            \mathbb E_c\tau(t)\le
                   2(1+15\log2+2^{15}/L)<23 .
\]
In the logarithmic term write \(r=t/h\) and
\(F(u)=\log(1+c t_1^2/u^2)\). By (1),
\[
 \mathbb E_c\sum_{r\mid t}\frac{\log(1+c r^2)}r
 \le \frac1{t_0}\sum_{\substack{h\le t_1\\ h\ {\rm odd}}}
                  (1+h/L)F(h)
 \le \frac{t_1}{t_0}\left(\frac\pi2\sqrt c
                          +\frac{22 c t_1}{L}\right).
\]
For the first part use convexity of \(F\) on \(u>0\)
on each interval \([h-1,h+1]\). The full integral
is \(\pi t_1\sqrt c\) by integration by parts, including
the integrable endpoint at zero. For the second use
\(F(h)\le c t_1^2/h^2\) and \(1+\log t_1<22\).

At \(z=2^{45}\), \(c<1.21\cdot10^{-15}\),
\(\sqrt c<3.48\cdot10^{-8}\) and \(t_1/L<512\).
Consequently
\[
 P_z<\frac{46}{z}+1.011\left(\frac{11}{7}3.48\cdot10^{-8}
                   +22\cdot512\cdot1.21\cdot10^{-15}\right)
                   +2^{52}/K <5.54\cdot10^{-8}.
\]
A label surviving the ordinary sieve and rejected by
the zero rule must belong to this event. Multiplication
by \(2^{24}\) gives the claimed .93 bound, without
any independence between slots.

## Low-cost comparison and setup

Use the sixteen primes
\[
 \begin{gathered}
   1151,1153,1163,1171,1181,1187,1193,1201,\\
   1213,1217,1223,1229,1231,1237,1249,1259 .
 \end{gathered}
\]
The first two inclusion–exclusion terms on the same
anchor progression give a rejected fraction in expectation
at least
\[
           16/1259-\binom{16}2/1129^2-136/K>.0126 .
\]
Each individual probability costs at most \(1/K\) of
rounding allowance and so does each pair by CRT. With
the label base and 24 increments available, take 25
reductions modulo the product of the sixteen primes,
which is below \(2^{165}\), and split these into 400
small residues. In Gray order a full pass takes
\(16(2^{24}-1)=268435440\) signed small modular updates
and \(16\cdot2^{24}\) zero checks. The residue table
needs 800 bytes at 16 bits per entry and one output
bit per slot would take 2 MiB.

The trace alternative can use the two true reduced
neighbors directly, testing the difference and sum
because three is a unit. An unreused full-width
[ladder proxy](prime_trace_feature.md) charges
.3613–.4693 T4 seconds per slot for reaching the pair
alone, before the two symbol computations or their
product equivalent, data traffic and retries. Earlier
steps are shorter and can be shared. Neither this
proxy nor the sixteen-prime count is a measured hardware
comparison. No production arithmetic, empirical labels,
training or timed runs were used here.
