# A one-bit decision from the common power

A single exact reader that accepts **arbitrary** values of the common
power and says whether any [layer](grid_layers_series.md) hits needs
over **4.41 decimal PB** of state on one binary pass, even after the
[existing exclusions](grid_divisor_runs.md). The same bound holds for
one parity bit or a checksum that distinguishes every singleton from
the empty set. This leaves a shortcut specific to the actual power
\(3^{Y/2}\) open. [Replay](grid_run_parity.py)

## Why the aggregate has the full period

Use \(Y=2^mL^2,\ m=186964201,\ A_j=6j+5,\ N=50331647\),
\(n_{j,t}=1+4^tY/A_j\) with \(0\le j<2^{23}\) and \(0\le t<32\).
For any retained subset \(\mathcal N\) let
\[
 M=\operatorname{lcm}_{n\in\mathcal N} n,\qquad
 P(X)=\prod_{t=0}^{31}(1+X^{4^t}),\qquad
 S(x)=\{n\in\mathcal N:n\mid P(x)\}.
\]
At \(x=3^{Y/2}\) the set \(S(x)\) consists of the prime labels exactly.
Write \(F(x)=f(S(x))\), where \(f(\{n\})\ne f(\varnothing)\) for
each retained label. All these labels are distinct by the valuation of
\(n-1\) and its odd part. They lie strictly between \(2^{332192815}\)
and \(2^{332192904}\). Any integral quotient is one modulo \(2^m\),
so no label divides another.

The least period of \(F\) divides \(M\). Suppose it were a proper
divisor \(d\). Choose \(n\in\mathcal N\) with \(n\nmid d\). For each
\(p^e\parallel M\), let \(r=v_p(n)\), \(s=\min(r,v_p(d))\).
Construct two inputs by CRT, setting
\[
 x=-1+p^r\bmod p^e,\qquad x'=-1+p^s\bmod p^e.
\]
They agree modulo \(d\). For exponent zero the chosen input is zero
and \(P(0)=1\). For positive exponent the first factor of \(P\) has
exactly that valuation, capped at \(e\), and each remaining factor is
two modulo \(p\). Thus
\[
 \gcd(M,P(x))=n,\qquad \gcd(M,P(x'))=\gcd(n,d)<n .
\]
The first set is exactly \(\{n\}\) and the second is empty. This
contradicts period \(d\), proving least period \(M\). Any linear
progression \(x=a+bu\) with \(\gcd(b,M)=1\) has the same least
period in \(u\).

## Overlap of the moduli

Within each layer the labels are pairwise coprime. A prime common
to two labels would divide the difference of two offsets and also
exceed \(N\). On layers at distance \(k\ge1\), a common prime power
divides \(4^k A_j-A_{j'}\), a nonzero multiple of three. Since the
labels avoid three, the common prime power is at most
\[
 B_k=\left\lfloor(4^kN-5)/3\right\rfloor .
\]
Add a window of \(w\) consecutive layers to an initially empty lcm.
On adding its layer at zero-based position \(k>0\), the gcd of the
new layer product with the current lcm divides
\(D(B_k)=\operatorname{lcm}(1,\ldots,B_k)\). Indeed each common prime
power comes from one earlier label and one new label.

The elementary bound \(D(h)\le4^h\) follows by induction.
For \(b=\lceil h/2\rceil\), each prime power strictly between \(b\)
and \(h\), including \(h\), contributes a factor of its prime to
\(\binom{h}{b}\) by the factorial valuation formula. There is at most
one such power for each prime. Thus \(D(h)\mid D(b)\binom{h}{b}\).
The binomial is at most \(2^h\) for even \(h\) and at most
\(2^{h-1}\) for odd \(h\) by the two equal central terms.

For \(K\) surviving labels in this window,
\[
 \log_2 M > 332192815\,K - 2\sum_{k=1}^{w-1} B_k .
\]
The full window bound peaks at \(w=14\), giving
36,010,494,629,132,558 bits. Of the original \(31\cdot2^{23}\)
labels on layers 1 through 31, 255,797,744 survive. At least one
of the disjoint windows 1–14 and 15–28 has lost at most 2,124,552.
This gives **35,304,733,719,638,678 bits** for the retained set.

## What an exact reader must remember

Take two adjacent blocks each \(\lceil\log_2 M\rceil\) bits long.
Fix all other bits arbitrarily. The first block read can encode each
of \(0,\ldots,M-1\). Distinct values change \(x\) by a nonzero residue
modulo \(M\), because the positional multiplier is a unit. By the
least period result there is an input where that change alters the
output. The second block can reach every residue modulo \(M\) and
therefore realizes such a continuation. Every pair of first blocks
needs distinct states at this cut. This works in either direction,
including position-dependent updates. Likewise any fixed list of
residues of \(x\) sufficient on all integers must have combined lcm
divisible by \(M\).

The bound concerns exact one-pass evaluation as a function of the
integer \(x\). The specific power has a short description. A method
using that description directly, a randomized filter or an algorithm
reading several passes has different requirements.

The replay exhausts 21,946 inputs across six small grids, finding
the full period for OR, parity and a checksum modulo five. It constructs
all 320 isolated hits on four scaled 32-layer grids. There were 93
layers sharing a factor with an earlier one. The actual common
powers selected exactly the 16 primes certified by FLINT.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_run_parity.py
~~~
