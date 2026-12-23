# A giant-step search for prime Mersenne complements

Let \(p\ge5\) be prime and \(M=2^p-1\). We want every \(G\) in a
chosen interval below \(2^B\) for which \(Q=M/G\) is prime. The
case \(G=1\) screens \(M\) itself. One initial power and successive
multiplications by a fixed integer test whole intervals of possible
\(G\). For \(p=337223773\), one multiplication advances by
186,164,402 possible multipliers at \(B=80\). The new interval above
the reported 84-bit trial depth is considerably more expensive.

The proof gives complete coverage of prime complements. Every output
is an exact divisor \(G\) whose complement passes a power test.
Primality of that complement still needs verification.

## A power with a short residual

Every prime divisor of \(M\) has order \(p\) for the base 2 and is
\(1\bmod 2p\). Thus \(G=1+2pk\) and \(Q\equiv1\bmod2p\). Set
\[
 E=(M-1)/(2p),\qquad E-k=G(Q-1)/(2p).
\]
If \(Q\) is prime, \(3^{E-k}\) is a \(2p\)-th root of unity modulo
\(Q\). Here \(3\nmid M\). The \(2p\) distinct residues
\(\pm2^j,\ 0\le j<p\) exhaust the possibilities. For a block
\(k=s+b,\ 0\le b<L\), the giant value therefore satisfies
\[
 Y_s=3^{E-s}\bmod M,\qquad Y_s\equiv \pm2^j3^b\pmod Q .
\]
Process blocks in decreasing order of \(s\). After the first power,
\(Y_{s-L}=3^L Y_s\bmod M\), which uses a fixed multiplier.
The public low words of \(3^{M-1}\) use a different exponent.
The walk needs full modular states, even though screening each state
uses only a few short windows.

## A deterministic prefix test for every baby position

Choose \(R\) windows, spacing \(w=\lceil p/R\rceil\), guard \(c\ge3\)
and precision \(t=2B+c\). Require \(t+w\le p\). Use
\[
 L=1+\left\lfloor\frac{200(p-w-t)}{317}\right\rfloor .
\]
Since \(3^{200}<2^{317}\), we have \(3^{L-1}\le2^{p-w-t}\).
For each rotation \(\rho=0,w,2w,\ldots<p\), let
\(Z=2^\rho Y_s\bmod M\) in \([0,M)\). This is a cyclic left rotation
of \(p\) bits. The largest circular gap between rotations is \(w\),
so for some rotation \(i=(j+\rho)\bmod p\) is less than \(w\).
At that rotation
\[
 Z=\ell Q\pm T,\qquad T=2^i3^b\le2^{p-t-1}<M/2^t .
\]
In particular \(T<Q\), so \(0\le\ell\le G\). For the leading \(t\)
bits \(u=\lfloor Z/2^{p-t}\rfloor\),
\[
 \frac u{2^t}\le\frac ZM\le\frac{u+1}{2^t},\qquad
 \boxed{\left|\frac{u}{2^t}-\frac{\ell}{G}\right|<2^{1-t}.}
\]
The upper inequality follows from
\(Z\le(u+1)2^{p-t}-1\) and \(u+1\le2^t\).

Two different reduced rationals of denominator below \(2^B\)
are farther apart than \(2^{-2B}\). At most one can be this close.
The nearest bounded-denominator fraction can be found by continued
fractions. If it fails the strict inequality skip this rotation.
Typically a full read of the rotated value is needed only after a hit.

For a hit \(a/d\), require \(d\mid M\), then compute
\[
 T'=\left|Z-a(M/d)\right|.
\]
Reject zero. Strip powers of two, check their count \(i<w\),
and test whether the odd part is exactly \(3^b\) for an allowed
baby position. The reference checker uses binary search with integer
powers. Recover \(G=1+2p(s+b)\) and require \(d\mid G\mid M\).
This also works when the fraction reduces to denominator 1. At the
true match \(a/d=\ell/G\), so \(T'=T\), and every check succeeds.
Conversely the recovered equality modulo \(Q\) gives
\(3^{E-k}=\pm2^{i-\rho}\bmod Q\), precisely the power condition used
by the independent small search.

For \(G\in[2^A,2^B)\) use
\[
 k_{\min}=\left\lceil(2^A-1)/(2p)\right\rceil,\quad
 k_{\max}=\left\lfloor(2^B-2)/(2p)\right\rfloor,\quad
 J=1+\left\lfloor(k_{\max}-k_{\min})/L\right\rfloor .
\]
The seed uses \(s=k_{\min}+(J-1)L\), followed by \(J-1\) products.
The last giant in the walk has \(s=k_{\min}\). If \(A>0\), one
can also recover the parent test \(3^E\) by multiplying that value by
\(3^{k_{\min}}\bmod M\). A search below the square root can have
at most one prime complement, since two such primes exceed \(M\)
in product.

## Prefix collisions

For \(H=2^B-1\), the exact number of \(t\)-bit prefixes passing the
first test, before checking \(d\mid M\), is
\[
 3+\sum_{d=2}^{H}\big(4-[d\ \text{is a power of two}]\big)\varphi(d).
\]
The intervals of radius two around \(2^t a/d\) are disjoint.
The endpoint fractions 0 and 1 supply three integers altogether.
Each interior center has three strictly nearby integers if integral
and four otherwise. A reduced denominator divides \(2^t\) precisely
in the power-of-two case. Bounding the count by \(4\cdot2^{2B}\)
gives a probability bound \(4\cdot2^{-c}\) per uniformly random
prefix. It gives no deterministic guarantee about how many prefixes
the actual powers will pass. Coverage of the prime case is unconditional.

## Projected cost

The table uses eight windows and 64 guard bits. The first two timed
exponents use the measured checked steps on a T4, 6.690 and 7.262 ms.
For \(340124137\) the proxy is their mean. The model prices a product
at 1.2481 checked steps, using the archived Mac ratio. It treats an
arbitrary seed exponent with multiply-by-three flags as having the same
per-bit time as a checked step. Each seed has \(p-1-\operatorname{bitlength}(p)\)
binary steps after its leading bit. Subtracting the block start leaves
the leading bit intact at these sizes. The projections omit fixed
multiplier setup, extracting and testing prefixes, any full-state
recoveries, checkpoints, transfers, retries and final proofs.
[T4 measurements](../../../broad-screen/cuda/summary.json) ·
[Product ratio](../../yields.json) · [Exact counts](giant.json)

| \(p\) | \([A,B)\) in bits | Giant products | Seed days | Extra days | Total days |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 337223773 | 0–80 | 9,628,415 | 26.11 | 0.93 | 27.04 |
| 337223773 | 84–85 | 154,054,656 | 26.11 | 14.89 | 41.00 |
| 337223773 | 84–88 | 2,310,819,904 | 26.11 | 223.32 | 249.43 |
| 332268407 | 82–83 | 39,670,996 | 27.93 | 4.16 | 32.09 |
| 340124137 | 76–80 | 8,873,349 | 27.46 | 0.89 | 28.36 |
| 1000000007 | 75–80 | 1,060,724 | — | — | — |
| 1000000007 | 80–84 | 16,424,124 | — | — | — |

The 80-bit example at the leading exponent already lies below its
reported 84-bit trial depth. For the 84–85 interval the eight windows
require 1,232,437,256 checks of 234 bits each. Even pricing each
giant product as a single checked step adds 11.93 days. In the
[trial-only model](../capacity.py) the chance of an additional prime
complement relative to the parent's own modeled prime chance is at
most
\[
 \frac{p}{p-1-B}\log(B/A)
\]
when \(A\) is the trial depth and \(A<B\le2A\). Indeed only one
removed factor fits, giving the integral of \(dx/x\) from \(A\) to
\(B\) with the denominator of the residual prime density bounded below
by \(p-1-B\). At \(A=84,B=85\) that grants about 1.18% extra chance
against 57.0% extra modeled arithmetic. For the 76–80 example the
corresponding grant is 5.13% against 3.26% extra arithmetic for a
fresh parent. The actual \(340124137\) already has a composite report.
Archived work and prior factoring affect these estimates. The
billion-bit input lies outside the measured transform range.
[Reported histories](../../p1-records/audit.json) ·
[Leading trial depth](../../../broad-screen/ranking.json)

## Checks

The [checker](giant.py) compared 13 complete small searches against
7,141 individual \(k\) values. They used 664 blocks and 5,245 windows.
Of 853 prefix hits with three guard bits, 843 failed exact recovery.
The other ten windows identified six prime complements and three
prime parents, with one duplicate window. Five further checks used
restricted windows around known factors, including a 43-bit removed
product. They covered 162 more \(k\) values with five matches.

Another 2,920 constructed cases tested all phases and both signs
at \(p=73\), with \(G=439\cdot2298041\). The recovered denominators
included 1, both proper prime factors and \(G\). Exhaustive scans
of 512, 4,096 and 8,192 possible prefixes gave the predicted 68, 280
and 1,216 hits. The large-input records use small arithmetic for the
counts and earlier timings. [Recorded controls](giant.json)

    rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B giant.py
