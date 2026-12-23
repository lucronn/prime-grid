# Can short comparisons replace the last Proth squares?

Extending the [previous screen](grid_return_window.md) from 524,288
to **1,048,576** ruled out **481,862** more composites and left
**9,169,654 unresolved**. Of the new exclusions at least **161,198**
give exactly the prime pattern in all **2,147,450,880** pairwise
comparisons defined below. The shortcut also rejected zero of the
36 composites in a smaller benchmark.

[Replay](grid_return_checkpoint.py) · [Saved mask](grid_return_checkpoint.bits) · [Long jumps](grid_checkpoint_jump.md)

## A bound on polynomial shortcuts

Use \(n=1+d2^m,\ m=332192810,\ H=2^{360}-1\) from the
[product grid](grid_return_supply.md). Every surviving d is a nonsquare.
The 26 blocks are pairwise coprime nonsquares. Only 5 can occur twice,
so the only square possibilities are 1 and 25. The corresponding n
are divisible by 5 and 29 respectively.

Write \(U=2^{m/2}\). At j levels from the end set
\[
 D=2^{j-1},\qquad Y=3^{H2^{m-j}}\bmod n .
\]
At a prime \(Y^D=-1\), by Euler's criterion and the odd multiplier
\(H/d\). Conversely that congruence forces every prime divisor to
exceed \(2^m\), proving primality.

Let \(A(X)=\sum_{i<D}a_iX^i,\ B(X)=\sum_{i<D}b_iX^i\)
with integer coefficients, at least one nonzero. If \(Y^D=-1\)
and \(A(Y)+UB(Y)=0\bmod n\), then
\[
                 n\le\left(d\sum a_i^2+\sum b_i^2\right)^D .
\]
Indeed \(dU^2=-1\bmod n\), so n divides the integer resultant of
\(X^D+1\) and \(dA^2+B^2\) by the common modular root.
The resultant is nonzero. For a primitive \(2^j\)-th root \(\omega\),
the field \(\mathbb Q(\omega)\) is unramified at every odd prime.
An odd valuation of d therefore prevents \(-d\) from being a square
there. Also \(X^D+1\) is irreducible, so A and B cannot both vanish at
\(\omega\). Bound the product over these D roots by the arithmetic
mean of \(d|A(\omega)|^2+|B(\omega)|^2\) raised to D. Orthogonality
gives the claimed sums of squares.

At \(j=12,\ D=2048\) this proves that all \(2^{331804672}\) vectors
with \(0\le a_i<2^{80919}\) and \(0\le b_i<2^{81095}\) give different
residues. In a difference, the base of the bound is below
\(2^{162203}\) and \(2048\cdot162203=332191744<m\). This result is
conditional on Y. It gives no way to generate Y from those vectors.

### Multiplication depth of a final equality

Consider a proposed equality with a nonzero formal difference P
in the checkpoint variable, formed by polynomial operations. Count
the maximum number of multiplications on an input-to-output path.
At depth r the degree is at most \(L=2^r\) with inputs of degree one.
The following bounds also impose explicit limits on the sum of
absolute coefficients after expanding. Unrestricted constants and
bit extraction fall outside them.

* **Ordinary coefficients at \(j=12\).** At depth 10, \(L=1024<D\).
  For coefficient sum below \(2^{158L}\), a zero would force n to
  divide the nonzero resultant of \(X^D+1\) and P, of magnitude below
  \(2^{158LD}=2^{331350016}\). Thus a successful equality in this
  budget needs at least 11 levels, attained by the ordinary squares.
* **Including U at \(j=11\).** At depth 9 use \(L=512<D=1024\).
  Allow P in two variables with degree at most L in each and
  coefficient sum below \(2^{139L}\). Multiply by \(d^{L/2}\) and
  reduce each \(U^2\) to \(-1/d\). Require the resulting formal
  \(A+UB\) to be nonzero. The sum of absolute coefficients grows by
  at most \(d^{L/2}\). The bound above gives
  \(\log_2 n< D(278L+353(L+1))=331187200<m\), again impossible.
  The direct test takes 10 squarings.

The replay enumerated all 6,560 nonzero signed vectors with coefficients
in \(\{-1,0,1\}\) for \(D=4\) at each of the primes 113, 449 and 13,313.
There were 56, 8 and zero vanishing vectors respectively. Exact integer
resultants verified the inequality and divisibility on all three cases.

## Full-size composite controls

At \(j=12\) compare every pair among the 65,536 entries
\[
                 \pm cU^aY^i,\quad 1\le c\le8,\quad
                 a\in\{0,1\},\quad 0\le i<2048 .
\]
At a prime all entries differ by the norm bound applied to their
differences, since \(2048(353+8)<m\). For a prime divisor q of a
composite, distinctness modulo q suffices for distinctness modulo n.
I computed Y modulo each new trial prime using Fermat reduction.
At equal indices a collision requires U to equal a signed ratio
\(c/c'\). At positive index difference r it requires
\(Y^r=\pm(c/c')U^\delta\) with \(\delta=-1,0,1\). These tests cover
every pair. Directly enumerating all entries checked 24 sample primes.

Of 38,635 new trial primes, 13,158 give complete distinctness.
Sieving those first removed 161,198 positions from 9,651,516.
The remaining trial primes removed 320,664 further positions.
For example sorted row 0 and column 624 give
\(d=8293850046215824723,\ q=627101\). Substitution verifies the
divisor, and enumeration gives 65,536 different residues modulo q.

The sieve loops took 5.46 CPU seconds for both axis orders in one run,
excluding compilation, comparison classification, checks and file I/O.
The two passes agreed on every bit. In addition to the replay's 96
direct substitutions, an independent check used all 82,025 primes
through the cutoff at 128 previous exclusions, 128 new exclusions
and 128 survivors. The saved mask uses the original sorted rows
and columns with low bits first. Its SHA-256 is
d527b25e4f1b9fcdc5e5d4f234ea049fdd231c3bf342f1cdfd1d145e69176636.

On reduced labels \(d=7,13,91\), even \(160\le m<250\),
\(H=4095,\ D=8\), division through 257 left 5 primes and 36 composites.
All had distinct entries. Median CPU times over seven runs were
2.812 ms for just the comparison, 0.027 ms for the three remaining
squarings and 1.564 ms for all 41 direct Proth tests.

Under the same independent rough-integer model as before, one survivor
has probability \(1/(m\ln2\prod_{q\le 1048576}(1-1/q))\), about
one in 9,325,115. The 50% count falls from 6,803,405 to **6,463,678**
tests, allowing **4.88 seconds** per test including overhead in a
365-day year. Neither the independence nor the density assumption has
been validated for this structured grid. The change in count comes
from trial division. Direct computation of the common exponent still
requires about 332 million modular squarings per candidate.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_return_checkpoint.py
~~~
