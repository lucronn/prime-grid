# Exact zero symbols for groups of quadratic labels

For \(Y=2^r\), \(s_i=3073+6i\) and \(n_i=1+928Y^6s_i^2\), fix
one nonzero polynomial \(G\in\mathbf Z[t]\) of degree at most five.
Both methods return every \(g_i=\gcd(n_i,G(Y))>1\) over a contiguous
interval. A proper divisor proves compositeness. At \(r=55\,365\,467\)
the replay reproduced two [known factors](proth_diffusion_fareyboxzeros.md).
The survivor count stays at **13,886,960**.
[Single-thread replay](proth_diffusion_fareyboxbatch.py)

## One power per packet of short resultants

Interpolate once at \(z=1,\ldots,\deg G+1\) the integer polynomial
\[
 P(z)=\operatorname{Res}_t(1+928zt^6,G(t)).
\]
Its degree is at most \(\deg G\) by the Sylvester determinant.
The Newton coefficient of order \(j\) in the falling-factorial
basis is an integer since \(P\) has integer monomial coefficients.
The [irreducibility argument](proth_diffusion_fareyboxperiod.md)
gives \(R_i=|P(s_i^2)|>0\), and the resultant identity gives
\(g_i\mid R_i\). For a primitive binomial \(a+bt^j\), \(j\mid6\),
use the smaller
\[
 R_i=\big|b^{6/j}+928(-a)^{6/j}s_i^2\big|.
\]
This follows by multiplying \(n_i\) by \(b^{6/j}\) and reducing
modulo \(G(Y)\), where \(b\) is a unit.

Make a product tree of \(R_i\) for a packet, with root \(T\).
Compute \(y=2^r\bmod T\), \(H=\gcd(T,G(y))\) and \(A=928y^6\bmod H\).
At each child with subtree product \(T'\) replace \(H\) by
\(\gcd(H,T')\) and reduce \(A\) to this new modulus. Discard unit
branches. Since \(T'\) divides the parent product, the child value
is exactly \(\gcd(G(Y),T')\), including prime powers shared with
other branches. At each surviving leaf return
\[
 \gcd(H_i,1+A_i s_i^2)=g_i .
\]
The last check removes primes for which the two polynomials share
some root modulo \(p\) while the actual \(Y\) misses that root.

For \(N\) labels, packet size \(w\), norm bit bound \(b\) and
multiplication cost \(M\), the main tree and powering costs per
packet are \(O(M(wb)(\log w+\log r))\). Fast gcd and descent
add at most logarithmic factors. The full cost is quasi-linear
in \(Nb\), with an extra \(O(1+\log r)\) multiplier.

## Square-root blocking with a materialized probe

Set \(m=|G(Y)|>1,\ L=\operatorname{bitlength}(m)\) and
\(a=928Y^6\bmod m\). The implementation handles \(m=0,1\)
directly. Choose \(k=\lceil\sqrt N\rceil\). At a block midpoint \(v\)
the \(k\) labels have offsets \(h=3(2j-k+1)\), \(0\le j<k\).
Pair \(h\) with \(-h\). The product of the block modulo \(m\)
is \(Q(v^2)\), where
\[
 Q(u)=(1+au)^{k\bmod 2}
 \prod_{h>0}\big((1+ah^2)^2+2a(1-ah^2)u+a^2u^2\big).
\]
Build this degree-at-most-\(k\) polynomial once and evaluate at
the squared midpoints by multipoint evaluation. For a block with
\(H_v=\gcd(m,Q(v^2))>1\), inspect the \(k\) labels modulo \(H_v\)
alone. As \(g_i\mid H_v\mid m\), the gcd at each label is exact.
Padding the last block and reporting only the original indices
is safe. No divisions by a difference of evaluation points occur.

Fast polynomial multiplication and monic remainders use
\(\widetilde O(\sqrt N L)\) bit operations after forming \(m,a\).
The following bound accounts for localizing every hit. Write
\(N'\) for the padded length and \(S\) for the largest padded
\(s_i\). A prime power \(q=p^e\) dividing two labels divides
\((s_i-s_j)/2\) or \((s_i+s_j)/2\), since \(p\) is odd and
cannot divide either \(s\). Thus \(q\le S\). The primes \(2,3,29\)
never divide \(n_i\). For other primes the quadratic has at most
two simple roots modulo \(q\), so at most \(2\lceil N'/q\rceil\)
labels meet \(q\).

For each \(p\mid m\), charge the block containing a maximum
valuation label at most \(v_p(m)\). All other blocks together
cost at most the sum of label valuations excluding the maximizer.
Consequently
\[
 \sum_v\log H_v\le\log m+
 \sum_{p^e\le S}(2N'/p^e+1)\log p=O(L+N'\log S+S).
\]
The last estimate follows from the factorial valuations of \(S!\)
and the [elementary bound on \(\psi(S)\)](proth_diffusion_fareybudget.md).
Localization costs \(\widetilde O(\sqrt N(L+N+S))\), including
reducing \(a\) separately in each positive block. For the full
interval \(S=O(N)\) and generic nonconstant probes \(L\gtrsim N\),
so the total remains \(\widetilde O(\sqrt N L)\). This saves
large-modulus operations. The short-resultant method already
avoids arithmetic at the full probe length.

## Timing and independent checks

All 70 small control intervals, covering 5,121 labels, matched
literal integer gcds and the [per-label reference](proth_diffusion_fareywindowbox.py).
There were 53 empty intervals, 16 with multiple hits and 1,987
extra resultant leaves rejected by the final check. A separate
test of \(G=31^3\), \(r=1,3,15,59,137\) and \(0\le i<1600\)
recovered both \(31\) and \(31^2\) correctly in every interval.

Each target row measures CPU milliseconds for 4,096 consecutive
labels. Packet size one includes the interpolated or binomial
formula and gives the scalar baseline for isolating the effect of
grouping. All four implementations agreed.

| Probe | Start | Previous | One | Eight | 32 | Factor |
|---|---:|---:|---:|---:|---:|---:|
| \(Y^3-31\) | 25,829,300 | 38.299 | 5.230 | 3.663 | 4.866 | 26,132,819 |
| \(Y^3-7709\) | 4,096 | 33.438 | 5.048 | 3.576 | 4.311 | 16,964,989 |
| \((Y^3-31)(Y^2+Y+1)\) | 25,829,300 | 65.745 | 11.902 | 23.720 | 42.767 | 26,132,819 |
| \(Y^2+2Y+5\) | 4,096 | 20.291 | 5.593 | 4.060 | 6.459 | None |

For the small-exponent runs the scalar column uses one materialized
probe and a simple gcd per label. At \(r=163\) the coefficients
of \(G\) in ascending order are \(3,9,177,17,-15,5\).
At \(r=101\) the probe is \(Y^2+2Y+5\). Units are CPU milliseconds.

| \(r\) | Labels | Scalar | Reverse 64 | Blocked | Hits |
|---:|---:|---:|---:|---:|---:|
| 163 | 256 | 0.536 | 0.144 | 0.322 | 0 |
| 163 | 1,024 | 2.074 | 0.414 | 0.395 | 0 |
| 163 | 4,096 | 8.418 | 1.595 | 0.987 | 0 |
| 163 | 16,384 | 38.786 | 7.136 | 2.572 | 0 |
| 101 | 4,096 | 3.244 | 1.556 | 0.995 | 222 |

The single replay took 0.370 CPU seconds inside Python, 0.64
elapsed seconds including launch and 43.2 MB peak RSS. The extra
prime-power control and exploratory runs were separate. Short
timings vary with scheduling. All runs used one low-priority CPU
thread and zero GPU time.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_fareyboxbatch.py
~~~

## Limits at the prize exponent

For \(N=2^{26}\), \(k=8192\). One dense layer of \(k\) full-width
residues costs about 56.7–283.5 GB for generic short-coefficient
probes of degrees one through five, before temporary storage.
Only the short-resultant route ran at the full exponent.

For any free sieve through \(2^d>S\), each remaining hit of one
nonzero probe consumes a distinct prime above \(2^d\), so there
can be at most \(\lfloor L/d\rfloor\) such hits. With coefficients
bounded by \(2^{8\,000\,000}\), \(L\le284\,827\,338\), allowing
at most **45** hits per probe beyond \(d=6\,293\,000\). With
coefficients bounded by \(2^{1\,000\,000}\) all resultants are
below \(2^{6\,000\,356}\), excluding even one such hit. This
cutoff comes from the [conditional local-information analysis](proth_diffusion_fareybudget.md).
The support bound is unconditional for the specified sieve.
Batching alone gives no measured improvement in the chance
that a survivor is prime or in the cost of a final proof.
