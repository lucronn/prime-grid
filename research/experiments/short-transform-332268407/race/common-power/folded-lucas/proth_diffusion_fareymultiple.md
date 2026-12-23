# All exponents on inverse odd slopes

For \(h=83,048,201\), let \(P=2^{h+1}\) and fold signs modulo
\(P\) to \(0\le a\le P/2\). At each slope \(a\), add the four
strict counts modulo two. These count positive solutions
\[
 i^2+mv=p4^h,\qquad v>4m,\qquad v-4m\equiv\pm1\bmod32,\qquad
 2i/v\equiv\pm a\bmod P,\qquad p=1,3,5,7 .
\]
The [replay](proth_diffusion_fareymultiple.py) determines all these
bits for \(a=\pm2^j/u\bmod P,\ 1\le j\le h\), with each
\(u=1,3,5,7\). A quotient decomposition reduces the three new
families to 62,857 individual interval checks. Their 41,525,026
odd slopes have even total parity. The number of possible slopes is
\(P/4+1\), so the result covers a negligible fraction of the
[whole coordinate](proth_diffusion_unfold.md).

## Reducing the four heights

Take \(h=2n+1\ge7\) and any odd \(0<u<2^{n-1}\). For \(1\le j\le n\),
\[
 D=u^2+4^j<(5/4)4^n<P/\sqrt7.
\]
Apply the [short vector formula](proth_diffusion_fareyshort.md)
with \(r=2^j,\ w=1\). The orientation correction vanishes at every
height. The extra nonzero-\(C\) term at \(p=1\) cancels the
\(D\equiv1\bmod32\) term of the other three heights. This leaves
a baseline bit
\[
                  [D\bmod32\in\{9,13,21\}]
\]
which is constant from \(j=3\) onward. Only the \(C=0\) interval
can toggle it. This counts
\(0<AD<2^{h+2}Y,\ AD\equiv\pm1\bmod32\), where
\(Y=2^j u^{-1}\bmod D\). Remove complete periods of length 32
in \(A\), each containing two hits. With
\[
   e=\min_{\pm}(\pm D^{-1}\bmod32),\qquad
   R=2^{h-3+j}u^{-1}\bmod D ,
\]
the toggle is exactly
\[
                      eD<32R<(32-e)D.                              \tag{1}
\]
The two thresholds are odd. Replacing \(R\) by \(-R\bmod D\)
preserves (1).

For \(j>n+1\) there are no solutions by the
[valuation bound](proth_diffusion_fareywall.md). For \(j=n+1\)
we have \(i=2^n b'\) with \(b'\) odd. The odd part of \(m\)
is below \(\sqrt p<3\), hence \(m=4^n\). With \(B=2^{n+1}\)
this gives \(v=pB^2-b'^2,\ 0<b'<B\sqrt{p-1}\).
Since \(b'/v\equiv-1/b'\bmod B\), the allowable classes are
\(b'\equiv\pm u\bmod B\). They all pass the trace mark or all
fail, as \(v-4m\equiv-u^2\bmod32\) even when \(B=16\).
Before the trace mark, \(0<u/B<1/4\) gives counts 0, 3, 4, 5
in height order. The total is always even.

Valuation separates distinct \(j\). For \(j\le n+1\) distinct
allowed denominators also give distinct slopes, since they cannot
agree up to sign modulo \(2^{h+1-j}\). Any shared slopes beyond
that point have no solutions.

## Jumping over intervals of exponents

Set \(H_0=h-3\) and
\[
 q=\left\lfloor\frac{H_0+j}{2j}\right\rfloor,\qquad
 t=(2q+1)j-H_0,\qquad M=u^{2q-1}.
\]
Here \(q\ge1,\ 1\le t\le2j\). Since \(4^j\equiv-u^2\bmod D\),
\(R\equiv(-1)^q M2^{2j-t}\bmod D\). After reflection, (1) becomes
\[
 e\le\left(\left\lfloor\frac{32M\,2^{2j-t}}{4^j+u^2}\right\rfloor
                   \bmod32\right)<32-e.                            \tag{2}
\]
At fixed \(q\) the last exponent of the block is
\(\min(n,\lfloor H_0/(2q-1)\rfloor)\).
Write \(b=\lceil\log_2 u\rceil\). If \(t\ge b(2q-1)+5\), the
ratio in (2) is strictly below one. Thus inspect only exponents
up through
\[
       \left\lfloor\frac{H_0+b(2q-1)+4}{2q+1}\right\rfloor .
\]
There are \(O(1+b)\) such exponents per block since \(t\)
increases by \(2q+1\). Splitting at \(j=\sqrt h\) bounds the
number of distinct \(q\) by \(O(\sqrt h)\).

When \(64j^2\le h\), use binary modular powering to form \(M\bmod D\).
For larger \(j\) the full \(M\) has \(O((1+b)\sqrt h)\) bits.
If \(2j\ge5+2b+\operatorname{bitlength}(M)\), then
\(32M u^2<4^j\) and
\[
 \frac{32M-1}{2^t}<
 \frac{32M\,2^{2j-t}}{4^j+u^2}<
 \frac{32M}{2^t}.
\]
The exact floor is \(\lfloor(32M-1)/2^t\rfloor\), including when
the right endpoint is integral. Otherwise \(D\) itself has
\(O((1+b)\sqrt h)\) bits, so divide directly. The method uses
\(O((1+b)\sqrt h)\) individual checks with intermediates of that
same bit order, plus logarithmic powering overhead. For direct
multiples \(a=2^j w\) the analogous reduction produces an inverse
odd power modulo \(1+w^24^j\), outside this bound.

## Results and checks

Each row covers all \(1\le j\le h\). The first four counts split
the \(n=41,524,100\) cases at \(j\le n\) across the methods above.
There were 12,887 quotient blocks per row.

| \(u\) | Skipped | Modular | Direct division | Dyadic endpoint | Interval toggles | Odd slopes | Parity |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 41,524,029 | 25 | 0 | 46 | 69 | 69 | 1 |
| 3 | 41,505,875 | 1,139 | 6,975 | 10,111 | 9,129 | 41,514,972 | 0 |
| 5 | 41,501,784 | 1,139 | 8,682 | 12,495 | 8,707 | 8,708 | 0 |
| 7 | 41,501,784 | 1,139 | 9,659 | 11,518 | 1,347 | 1,346 | 0 |

Direct divisor enumeration agreed on all 138 cases over every
allowed \(u,j\) for \(h=7,9,11\). The original short masks agreed
on 7,070 cases with \(h=17,31,63,127,255,511,1023\). At target
height all 69 indices for \(u=1\) matched the factored list.
Original modular powering in (1) agreed at 288 target samples
across the four denominators, up through \(j=16,384\).

The one-thread low-priority replay used 2.3676 internal CPU seconds,
3.21 elapsed seconds and 48,234,496 bytes peak resident memory.
GPU and Colab use was zero. The full screening bit remains open.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_fareymultiple.py
~~~
