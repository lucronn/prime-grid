# Aligning the two recursive digit weights

For the [33-term mask](proth_diffusion_bandinverse.md) at multiplier
29, a change of coordinates drops the target-length middle rank
after two digit sums from **199 to 32**. Enforcing six low bits of
actual path feasibility and a size constraint lowers it to 31.
A third exact composition gives 117, or 115 with the same constraints.
The reduction makes the small computations cheaper in state space.
The measured ranks still grow at each step. [Replay](proth_diffusion_normalize.py)

## Exact normalized recursion

Use the [unrestricted digit composition](proth_diffusion_compose.md)
with \(H=29,\ M=2^{m-4}\) and odd \(m\). At depth \(j\), let
\(x=x_j,\ A=A_j\) be the remaining binary and radix-four weights.
For one digit \(r\), child weights \(c,b\) give
\[
 x=2c+r,\qquad A=4b+r,\qquad r\subseteq2x+1 .
\]
Define
\[
 T=2A-x,\qquad \kappa_j=2^{j+1},\qquad V_j=\kappa_j T.
\]
Writing \(W=V_{j+1}\) gives the update
\[
 T=x+4(2b-c),\qquad
 \boxed{x=2c+r,\qquad V_j=2W+\kappa_j x.}
\]
Both child coordinates now advance by one bit. The update uses
the entire \(x\) including the digit. At depth zero the two low
tests use the signed expressions
\[
 -V_0-x-\sigma,\quad -V_0+x-\sigma ,
 \qquad \sigma=\operatorname{lowbit}(x).
\]
The first one of \(x\) must occur in an even position.
The low residues have to be disjoint, with the negatives of the
two high parts giving the pair in the mask.

At every step the machine carries the preceding bit of \(x\),
initialized to one. It sums either one or two choices of the
current bit of \(r\) according to that flag. It forms the two
new low bits with the boxed equations and propagates both signed
carries by Euclidean division by two. The high part of \(r\)
uses the same subset test, with the final flag as the low bit
of the mask. On a valid path \(0\le x\le A\le HM/(3\cdot4^j)\), so
\[
 0\le x/M\le H/(3\cdot4^j),\qquad
 0\le V_j/M\le 4H/(3\cdot 2^j).
\]
Taking floors gives the rectangular high-word cutoffs in the code.
This allows extra inputs in the linear representation. All actual
tails satisfy the bounds.

A second experiment uses \(R=(A-x)/2\), an integer on paths because
\(A\equiv x\pmod 2\). Its recurrence is \(R=c+4R_{\rm child}\).
At depth zero replace \(V_0\) with \(2x+8R\). The same bound for
both high words as for \(x\) suffices.

## Rank at the target exponent

Each entry gives the all-length binary dimension and the rank
at the middle cut of \(332\,192\,803\) low bit pairs with high words
on the suffix side. The calculation reuses the exact two-step
span equality check in [the composition replay](proth_diffusion_compose.py).

| Depth | Original \(x,A\) | Residual \(x,R\) | Aligned \(x,V_j\) | Aligned, constrained middle rank |
|---:|---:|---:|---:|---:|
| 0 | 25 / 12 | 42 / 20 | 7 / 3 | 3 |
| 1 | 108 / 49 | 172 / 82 | 29 / 9 | 9 |
| 2 | 409 / 199 | 663 / 328 | 91 / 32 | 31 |
| 3 | — | — | 262 / 117 | 115 |

For the last column, constrain the first \(j+1+p\) low columns
by all path-feasible residues of \(x,T\bmod 2^p\). The first
\(j+1\) bits of \(V_j\) are zero. The following \(p\) bits equal
\(T\bmod2^p\). The remaining \(j+1\) bits of the \(x\) prefix are
free. At \(p=2\) this tests \(T\equiv x\bmod4\).
At any \(p>0\) compute the exact residue set recursively by taking
child residues \(c,t\bmod2^{p-1}\) and every \(0\le r<2^p\) with
\(r\subseteq 2(2c+r)+1\). Output
\((2c+r,2c+r+4t)\bmod2^p\). Every path projects to this set.
Conversely lift the child to one actual path by induction and use
the displayed \(r\) unchanged. The subset test depends only on its
low positions, proving existence. Different paths may cancel.

At the other end read the high words together with the final
\(k=\max(1,2j-2)\) low columns. Set
\(a=\lfloor 2^k x/M\rfloor,\ v=\lfloor 2^k V_j/M\rfloor\).
Keep all
\[
 0\le a\le 2^k H/(3\cdot4^j),\qquad
 \kappa_j a\le v\le 2^k\,4H/(3\cdot2^j)-\kappa_j a .
\]
The inequalities follow from \(x\le A\) and the upper bound on \(A\).
The two ends are independent and every intervening column is free.
The ranks shown are identical for \(p=2\) and \(p=6\). These
calculations leave possible deeper behavior open.

## Exact tail parity and the cost of changing coordinates

Separately, let \(F_j(x,A)\) be the response multiplied by
\([z^A]D_x(z)\) and restricted to the true size bounds. Define
\(G_j(x,V)\) on its transformed support with zeros elsewhere.
At **any** low/high cut \(B=2^\ell\), these two finite matrices
satisfy
\[
                   \operatorname{rank} F_j
                \ \le\ 3\kappa_j\,\operatorname{rank} G_j .
\]
Indeed write \(x=x_0+Bx_1,\ A=A_0+BA_1\). Group the rows of
\(F_j\) by
\[
 h=\left\lfloor\kappa_j(2A_0-x_0)/B\right\rfloor,
 \qquad -\kappa_j\le h<2\kappa_j.
\]
For each group, the row of \(G_j\) is indexed by
\(x_0,\kappa_j(2A_0-x_0)\bmod B\). Its column depends only on
\(x_1,A_1,h\), via \(x_1,\kappa_j(2A_1-x_1)+h\). Out-of-domain
indices give zero. A row and column selection with repetitions
cannot increase rank. Stacking the groups proves the bound. In
particular, an exact-tail lower bound at depth two transfers with
at most a factor of 24 loss.

## Checks

The replay compares each machine against literal digit enumeration
on all 5,440 tested inputs at \(m=9\), counting the two coordinate
choices separately. All 16 complete checks through \(m=15\)
agree with direct square counts including the known terms.
The following diagonal of the replay fixes the tail limit at 309.
The last two columns include exact tail parity and use the cut
\(\ell=\lfloor(m-4)/2\rfloor\) for each small exponent.

| Depth | \(m\) | Inputs | Odd responses | Rank \(F_j\) | Rank \(G_j\) |
|---:|---:|---:|---:|---:|---:|
| 0 | 9 | 2,502 | 80 | 4 | 3 |
| 1 | 11 | 2,502 | 467 | 18 | 8 |
| 2 | 13 | 2,502 | 680 | 58 | 15 |
| 3 | 15 | 2,502 | 718 | 22 | 31 |

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_normalize.py
~~~

The single-thread, low-priority run used 2.5588 internal CPU seconds,
2.90 elapsed seconds and 59,080,704 bytes peak resident memory.
GPU and Colab use was zero. The number of full-size tails to sum
still prevents a practical estimate for finding a qualifying prime.
