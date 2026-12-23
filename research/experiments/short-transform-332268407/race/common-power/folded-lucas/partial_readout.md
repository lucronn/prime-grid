# How much of the square state can we read classically?

Consider the [single-squaring experiment](keep_square.md) with opposite
inputs identified. At the [reference candidate](../../broad-screen/ranking.json)
\(N=2^{337223773}-1\), assume the recorded 84-bit trial factoring is complete.
Even if the square and all the measured bits are available classically,
the following bounds limit the extra signal from the remaining coherent
bits. The gap is the largest change in probability of any event between
the experiment and a fully dephased input on the same modulus.

| Bits retained coherently | Chosen adaptively | Fixed in advance |
| ---: | ---: | ---: |
| 200 | \(<2^{-1503701}\) | \(<2^{-1503722}\) |
| 1,000,000 | \(<2^{-239}\) | \(<2^{-248}\) |
| 10,000,000 | \(<2^{-42}\) | \(<2^{-57}\) |
| 25,000,000 | \(<2^{-22}\) | \(<2^{-51}\) |
| 100,000,000 | | \(<2^{-21}\) |

For a billion independently prepared outputs at one million adaptive
qubits each, the gap under any joint measurement is below \(2^{-209}\).
This follows by replacing outputs one at a time and using the triangle
inequality for trace distance. The restriction is the order of operations.
Coherently mixing the input bits before measuring them, keeping a coherent
square, or supplying chosen square roots requires a different analysis.

## What is measured

Take \(N=2^p-1\) and put uniform amplitudes on the units
\(1\le x\le N/2\). Compute and measure \(x^2\bmod N\). Read all but
at most \(k\) bits of \(x\) in the computational basis, keeping the
classical transcript. Positions may depend on the square and every
previous classical answer. Fixed positions mean one common set of
retained bits on all branches. Arbitrary final processing is allowed.
For the control, measure every input bit at the outset and use the
same readout procedure. The control can also be sampled classically.

Given a transcript with \(a\) possible inputs, the two states on them
are a uniform pure state and \(I/a\). Their difference has eigenvalues
\(1-1/a\) once and \(-1/a\) with multiplicity \(a-1\). Thus the exact
gap is \(1-\#\text{nonempty transcripts}/\#\text{inputs}\), averaging
over transcripts. A prime always gives gap zero. For composite inputs
the gap is at most the fraction of \(x\) admitting a distinct folded
partner \(y\) with equal square and Hamming distance at most \(k\).
With fixed positions their differing bits must all lie in that set.

Complementing both inputs preserves the mask of differing bits and
corresponds to simultaneous negation modulo \(N\). Hence we can count
on all units, excluding \(y=x,-x\). This also accounts for the fixed
zero leading bit in the folded register.

## Counting sparse differences

Set \(\delta=x-y\bmod N,\ e=\gcd(\delta,N),\ d=N/e\).
For each exact prime power of \(N\), the prime cannot divide both
\(x-y\) and \(x+y\) since \(x\) is a unit. The prime power divides
one of them entirely, so \(d\) is a product of whole prime powers,
\(1<d<N\), and \(2x=\delta\bmod d\). For a fixed \(\delta\) this costs
at most \(1/\varphi(d)\) of the uniform units by CRT.

Write \(\ell=\lceil\log_2 d\rceil\), so \(e\ge2^{p-\ell}\).
Choose one witness \(x,y\) per distinct difference at fixed \(d\).
Multiplication by \(2^j\) rotates both \(p\)-bit words and permutes
the differences injectively for each fixed \(j\).
Fix the signed digits of the difference in the top \(\ell\) positions.
The bottom part is between \(-(2^{p-\ell}-1)\) and \(2^{p-\ell}-1\)
and fixed modulo \(e\). This leaves at most two integers. If the top
digits all vanish, only the zero difference is possible.
Each differing position visits the top window \(\ell\) times in \(p\)
rotations. Thus \(\ell k\ge p\) is necessary.

Put \(\alpha=k/p\). For **fixed positions**, some rotation puts at
most \(\lfloor\alpha\ell\rfloor\) of those positions in the window.
At most \(2\cdot3^{\lfloor\alpha\ell\rfloor}\) differences occur.
For **adaptive positions**, let \(w_{\delta,j}\) count differing top
bits in rotation \(j\). For \(0<\lambda<1\), convexity gives
\[
 \sum_\delta \lambda^{\alpha\ell}
 \le \frac1p\sum_j\sum_\delta\lambda^{w_{\delta,j}}
 \le 2(1+2\lambda)^\ell.
\]
The last step allows signed digits \(0,+1,-1\) with weights
\(1,\lambda,\lambda\). Set \(\lambda=\alpha/(2(1-\alpha))\)
for \(0<\alpha<2/3\). Both cases give at most \(2^{1+c\ell}\)
differences, with \(c=\alpha\log_2 3\) for fixed positions or
\(c=H_2(\alpha)+\alpha\) adaptively. Here \(H_2\) is binary entropy.

## Summing over candidate divisors

If all prime factors exceed \(2^b\), there are at most \(r=\lfloor p/b\rfloor\)
distinct primes. Put \(L=\max(b,\lceil p/k\rceil-1)\). The window
constraint forces \(d>2^L\), while \(\varphi(d)/d\ge1-r2^{-b}\).
For any \(0<s\le1-c\) the gap is at most
\[
 \frac{2^{1+c}}{1-r2^{-b}}\,
 2^{-(1-c-s)L}\left(\exp(r2^{-bs})-1\right).
\]
Indeed \(2^{c\ell}\le 2^c d^c\). Factor out the power of \(2^L\),
then sum \(d^{-s}\) over nonempty subsets of the exact prime powers
by expanding a product. The [interval computation](partial_readout.py)
takes \(s=1-c\) if \(L=b\), otherwise the smaller of \(1-c\) and
\(\log_2(rb/L)/b\) in the displayed examples.

## Checks

For \(N=2047\), three adaptive qubits give gap \(5/121\) and the
best three fixed qubits give \(1/484\). Five give \(36/121\) and
\(3/242\), respectively. Full coherence gives \(1/2\).
A decision-tree search minimized the number of transcripts for every
width on ten small Mersenne inputs. A separate calculation used the
CRT partner \(622x\bmod2047\), checked every mask and reproduced
the adaptive answers by Hamming counts. The [record](partial_readout.json)
covers 883 square labels, 1,876 distinct differences and 95,828
rotations. It took 1.65 seconds on a low-priority Mac CPU thread.

    rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B partial_readout.py
