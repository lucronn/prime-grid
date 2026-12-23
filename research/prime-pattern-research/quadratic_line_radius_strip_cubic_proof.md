# A deterministic seventh-root witness for the ternary line

## Protocol · 2026-12-18

On the [ternary candidate line](quadratic_line_radius_strip_ternary_line.md)
change the fixed residue at seven to two, keeping the same stride.
Predict a single necessary and sufficient congruence using a trace
initialized at \(-13/7\). Require an elementary proof of both directions,
including inert prime divisors and extra factors of three in the index.
Price the complete modular chain, deterministic replay and reserve.

At \(a=5,\ldots,11\), use the prime products from five through seven
and eleven, and every nonnegative index giving \(1<N<D^2\). Check
the trace, the reversed composition order and an independent power in
the quadratic ring against complete trial division. Check the original
one-modulo-seven family for false rejections with this same trace and
look for primes missed by rational base two at the new residue. One
low-priority local thread, no target powers, accelerators or new training.

## The criterion

Let \(D=3^a,\ a\ge1\), and \(P\) the product of the primes from
five through \(2^{25}\). Put \(B=DP/7\) and choose the unique odd
\(1\le u\le13\) with \(4Bu=1\bmod7\). Then
\[
 C=1+4Bu,\qquad N=C+8DPj=1+4DK,\qquad K=(P/7)(u+14j).
\]
This gives \(N=5\bmod8,\ N=1\bmod B,\ N=2\bmod7\).
In particular no prime through the cutoff divides it. For
\(1<N<D^2\) set \(x=(3N-13)/7\), an exact small division representing
\(-13/7\bmod N\). Define \(V_0=2,V_1=x,V_{m+1}=xV_m-V_{m-1}\).
Then
\[
 \boxed{\quad N\text{ prime}\quad\Longleftrightarrow\quad
            V_{(N-1)/3}=-1\pmod N .\quad}
\]

For \(\omega^2+\omega+1=0\) put
\[
 \alpha=\frac{2+3\omega}{2+3\omega^2}
        =\frac{-5+3\omega}{7}.
\]
The denominator is invertible since the norm of \(2+3\omega\) is
seven. Conjugation inverts \(\alpha\), so \(V_m=\alpha^m+\alpha^{-m}\).

### Necessity by seventh roots

Suppose \(N\) is prime. Take a primitive cube root \(\omega\) in
\(\mathbb F_N\), and a primitive seventh root \(\zeta\) in an extension.
Write \(b_i=\zeta^i+\zeta^{-i}\) for \(i=1,2,3\), and set
\[
 G=b_1+\omega b_2+\omega^2b_3,\qquad
 H=b_1+\omega^2b_2+\omega b_3 .
\]
Since \(b_1+b_2+b_3=-1,\ b_i b_j=b_{i+j}+b_{i-j}\) with
\(b_0=2,\ b_{-i}=b_i=b_{7-i}\), multiplication gives
\[
 GH=7,\quad G^2=(2+3\omega)H,\quad H^2=(2+3\omega^2)G .
\]
The \(N\)-power map cycles \(b_1,b_2,b_3\) in this order, since
\(N=2\bmod7\). Thus \(G^N=\omega^2G,\ H^N=\omega H\).
Consequently \(U=G/H\) satisfies \(U^3=\alpha\) and
\(\alpha^{(N-1)/3}=U^{N-1}=\omega\). This gives the required trace.
At the former residue \(N=1\bmod7\) the three terms are fixed, so the
same powered element would be one and its trace two.

### Sufficiency at every prime divisor

Let \(r\mid N\) be prime. It exceeds three and differs from seven.
Work in a field containing a primitive cube root over \(\mathbb F_r\).
If \(r=1\bmod3\), the order of \(\alpha\) divides \(r-1\).
If \(r=2\bmod3\), Frobenius exchanges the cube roots, so the order
divides \(r+1\). A pass gives \(\beta^2+\beta+1=0\) for
\(\beta=\alpha^{(N-1)/3}\). Its order is exactly three.
Thus the order of \(\alpha\) is divisible by \(3^{a+v_3(K)}\),
including when \(3\mid K\). Hence \(D\mid r\pm1\). Since \(r,D\)
are odd, \(r\ge2D-1>\sqrt N\). A composite would have a prime
divisor at most \(\sqrt N\), proving the converse.

## Cost of a single proof

With \(b\) the bit length of \(K\), start at \((V_1,V_2)\).
Each of the \(b-1\) remaining binary digits of \(K\) uses
\(V_{2m+1}=V_mV_{m+1}-x\) and one of the two doublings
\(V_{2i}=V_i^2-2\) to keep consecutive traces. Double twice more,
then apply \(V_{3i}=V_i(V_i^2-3)\) exactly \(a-1\) times.
The index is \(4K3^{a-1}=(N-1)/3\). This requires a single fixed
base with no retries. A replay can triple first, compute the trace
at index \(K\) of that new input and double twice. It may start at
\((4N+13)/7\) since the final index is even.

At \(a=104795164\) the candidate range \(D^2/2<N<D^2\) lies above
\(10^{99999999}\) and gives \(K<D/4<2^{166096404}\). The
[replay](quadratic_line_radius_strip_cubic_proof.py) bounds the logs by
the first 40 terms of \(2\operatorname{atanh}((x-1)/(x+1))\) and a
geometric tail, using \(\log 10=3\log 2+\log(5/4)\).
Per path the full-width operation counts are at most

* \(a+b+1=270891569\) modular squares,
* \(a+b-2=270891566\) general modular products,
* \(a+2b=436987972\) modular subtractions, including small constants.

The [T4 scenario](cycle_bit.py) takes 6.6899224 ms per modular square.
Let \(M/S\) be the general product to square time ratio. With subtractions
fused into those rates the modeled days are

| \(M/S\) | One path | Two paths | Left after both and 75 reserve days |
| ---: | ---: | ---: | ---: |
| 1 | 41.9501 | 83.9002 | 206.0998 |
| 1.5 | 52.4376 | 104.8752 | 185.1248 |
| 2 | 62.9251 | 125.8502 | 164.1498 |

An additional 1 ms per unfused subtraction would add 5.058 days per
path. Candidate generation, initialization including exact division
by seven, output and independent checks also require time. The arithmetic
counts follow from the ladder. The rates, adequacy of the reserve and
search density remain unverified.

## Controls

The two trace evaluations, direct binary powering of \(\alpha\) in
the quadratic ring, and complete trial division agreed on all 1,035
inputs. There were 183 primes, including 57 with \(3\mid K\).
The rational base two had cubic power one on 57 primes. All 193
primes tested in the old one-modulo-seven family gave trace two.
The M4 used .16 user and .01 system CPU seconds, .18 wall seconds
and 18,481,152 bytes peak RSS.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_cubic_proof.py
~~~
