# A complete two-direction strip of 100-million-digit candidates

One of the six [surviving runs in the visualizer](grid_record_extension.md) starts at \(a=26442399\). The original alignment pairs 18,246,611 with 34,638,187, followed by two more prime pairs six columns apart. This midpoint gives **74,790,399 distinct large numbers** in one class of the [parity grid](grid_record_layer.md). A shared sieve ruled out **69,808,070** of them by small factors, leaving **4,982,329** at the original cutoff.

[Four-pixel mirror pattern](grid_record_overlay.md) · [Replay](grid_record_strip.py) · [Sieve](grid_record_horizon.cpp) · [Packed survivor mask](grid_record_strip.bits)

The [next trial interval and shared trace calculation](grid_record_height.md) removed **640 more** through 1,076,446,807. To recover the current **4,981,689** survivors, clear mask positions \(V+v\) for the shifts \(v\) in the [additional factor list](grid_record_height.csv).

## The whole strip

Use
\[
 p=110564921,\quad s=111062969,\quad j=p+(s-1)/2=166096405,\qquad
 D=2^p,\quad H=2^s,\quad R=2^j .
\]
In the signed class \(z=1\bmod R\) write \(z=1+Rv\). The candidate is
\[
 N(v)=Ha^2(D-1)^2-(1+Rv)^2 .
\]
These are exactly the positive inputs to the individual parity sum \(g_j(0)\). Knowing only that sum would give one bit for the entire list.

For \(V=\lfloor\sqrt{2a^2}\rfloor=37395199\), every integer \(-V\le v\le V\) gives a positive value. Indeed,
\[
 \frac{N(v)}{R^2}
 =2a^2-v^2-\frac{4a^2}{D}+\frac{2a^2}{D^2}
       -\frac{2v}{R}-\frac{1}{R^2}.
\]
At \(|v|\le V+1\) the correction to the integer \(2a^2-v^2\) has magnitude below one. At \(\pm V\) the integer is 21,500,801, and at \(\pm(V+1)\) it is −53,289,598. Beyond these endpoints the square only increases. The maximum occurs at zero and the minimum positive value at \(V\). Interval logarithms with the one-unit error bound give **100,000,008 to 100,000,016 digits**. Equality of squares at distinct positions would imply \(R\mid2\), which is impossible.

## Shared trial division

For each odd prime \(q\) the equation for a strike is
\[
 (v+2^{-j})^2=2a^2(1-2^{-p})^2\bmod q .
\]
For \(q=1,7\bmod8\), strike both roots, taking coincident roots once. Any prime divisor of \(D-1\) has odd order of two and so belongs to those classes. At all other odd primes a strike requires \(q\mid a\). The two factors \(3,8814133\) of \(a\) are both in that case. The sieve visits each prime once, then clears the corresponding positions by strides of \(q\).

| Cutoff | Positions remaining |
|---:|---:|
| 257 | 18,251,132 |
| 1,048,576 | 7,471,700 |
| 16,777,216 | 6,228,246 |
| 268,435,456 | 5,338,617 |
| 536,838,145 | 5,154,718 |
| 1,073,676,289 | 4,982,329 |

The final sieve visited 54,396,843 odd primes including 27,196,911 split primes in 12.86 CPU seconds in one low-priority run. There were 2,490,665 negative survivors, the central candidate and 2,491,663 positive survivors. Both signs survived at 99,790 nonzero distances. In fact \(N(v)-N(-v)=-4Rv\) gives
\(\gcd(N(v),N(-v))=\gcd(N(0),v)=1\)
for \(1\le v\le V\), since \(N(0)\) passed the full cutoff.

Bit \(v+V\) of the saved mask is one for a survivor, with the first bit in the least significant position of byte zero. The file has 9,348,800 bytes. Its SHA-256 is
**eca7e60bf336f66768eb185f74ff517406159131bc34f9d8ff01564fcd28d1d7**.
The function grid_record_strip.load_mask() checks it before use.

## A deterministic test for each survivor

Write \(N=HK-1\), where
\[
 K=a^2-v2^{j-s+1}-a^2 2^{p+1}+(2a^2-v^2)2^{2p-1}.
\]
Only \(a^2\) is odd. Choose an odd \(d\) with \(\gcd(d,N)=1\) and Jacobi symbol \((d^2+4\mid N)=-1\). By reciprocity this sign uses \(N\bmod(d^2+4)\) alone. All survivors admitted such a seed with \(1\le d\le45\). The trial cutoff ensures the gcd condition.

For \(u=d^2+2\) let \(V_i(u)=t^i+t^{-i}\) where \(t+t^{-1}=u\). Form \(X=-V_{H/2}(u)\) by \(s-1\) iterations of \(x\mapsto x^2-2\bmod N\) and negation. Continue the same recurrence from \(X\), saving steps
\[
             0,\quad j-s+1,\quad p+1,\quad 2p-1 .
\]
On each saved trace apply a short trace ladder with the corresponding index
\[
             a^2,\quad |v|,\quad a^2,\quad 2a^2-v^2 .
\]
This yields four traces at the absolute indices of the terms of \(K\), with base \(X\). The main chain uses \(s+2p-2=332192809\) squarings plus four ladders of at most 51 bits each.

For traces \(x,y\), the roots of
\(T^2-xyT+x^2+y^2-4\)
are the traces at the sum and difference of their indices. Combine the first two and last two traces into \(T^2-LT+B\) and \(T^2-UT+E\). Accept exactly when their resultant satisfies
\[
                  (B-E)^2+(L-U)(LE-UB)=0\bmod N .
\]
No division is needed, including for \(v=0\).

**Prime input.** The discriminant of \(t^2-ut+1\) is \(d^2(d^2+4)\). Thus at prime \(N\), \(t^N=t^{-1}\). The relations \((t+1)^2=t(u+2)\) and \((t+1)^{N+1}=u+2\) give \(t^{(N+1)/2}=(u+2\mid N)=-1\). Consequently \(w=-t^{H/2}\) satisfies \(w^K=1\) and \(w+w^{-1}=X\). The signed sum defining \(K\) supplies a common root of the two trace quadratics, so the resultant vanishes.

**Converse.** At every prime \(q\mid N\), the two quadratics share a root over a field extension if the resultant vanishes. Equal traces have arguments that agree or are inverses. Hence \(w^m=1\) for some signed sum \(m\) of the four indices. Each such sum is odd, so \(t^{mH/2}=-1\). The order of \(t\) has two-part \(H\). Frobenius fixes \(t\) or sends it to its inverse, so \(q=\pm1\bmod H\).

Suppose this occurred at every prime divisor of a composite \(N\). Since \(N=-1\bmod H\), group the factors into two positive integers \(Hu-1,Hb+1\), each exceeding one. This is possible by taking a prime congruent to minus one and its complementary divisor. Then
\[
 K=Hub+u-b,\qquad |b-u|\le ub\le K/(H-1)<D/16
\]
using \(32a^2D\le H\) and \(K\le a^2(D-1)^2\). But \(H\mid 2^{2p-1}\) gives
\[
              b-u=2a^2D+v2^{j-s+1}-a^2\bmod H .
\]
Here \(|v|2^{j-s+1}<D/2\) and \(a^2<D/32\), putting the representative strictly between \(D\) and \(H/2\). This contradicts the size bound and proves primality on acceptance.

## Checks and cost

On 3,598 scaled inputs, including both signs, zero and the endpoints, trial flags through 4,096 agreed with direct gcds. The sparse expansion agreed with the original expression. The resultant, the direct Lucas index \((N+1)/2\) and FLINT primality all agreed, including 133 primes. An independent direct-trace implementation agreed with FLINT on 510 smaller inputs, including 26 primes. The previous midpoint sieve also reproduced its 10,910 verified rejections after the common prime iterator was extracted.

The quick screen leaves the dominant cost of a full chain on each chosen input. For scale, the random-integer model with a small-factor correction estimates a per-survivor prime probability of about \(e^\gamma\log(1073676289)/(10^8\log 10)\), or one in 6.22 million. Under independent trials that would require about 4.31 million full tests for a 50% chance. These are heuristic estimates for this strip, with no proven prime count. The grid patterns have yet to reduce that expense.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_record_strip.py --export
~~~
