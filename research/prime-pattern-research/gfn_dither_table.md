# A 256-coefficient table for the shortened generalized Fermat square

## Method · December 21, 2026

The [full transition experiment](gfn_dither_export.md) draws 4 MiB
after fixing a checkpoint. The earlier four-digit grouping halves
this. The following alternative caps fresh input at **1,168 bytes**
per transition and retains the existing 4 MiB device table. It reduces
the demand for fresh independent randomness by a factor of 3,591.
The following speed measurements are on the host. The T4 transition
measurements used the original table.

Use \(q=2130706433=32512\cdot65536+1\), the first field of
the [existing transform](gfn_dither_transform.cuh). Draw 256 independent
uniform coefficients from the field, allowing the last to vanish.
For \(n=2^{21}\), take a primitive n-th root \(\omega\) and form
\[
 f(z)=\sum_{j=0}^{255} a_jz^j,\qquad
 U_i=\frac{\lfloor65536 f(\omega^{\operatorname{rev}_{21}(i)})/q\rfloor}
             {65536}
\]
using the canonical representative. Each set of at most 256 distinct
points gives a full-rank Vandermonde evaluation map. Their values
are independent and uniform. Applying the deterministic binning map
preserves that independence. Bin zero has 32,513 preimages and each
other bin 32,512. The exact map is zero for x=0 and
\(\lfloor(x-1)/32512\rfloor\) otherwise.

Take the high 31 bits of each fresh 32-bit proposal and reject
values at least q. Under independent uniform proposals each rejection
has probability below \(1/128\). Stop on failure to collect 256
accepted coefficients in 292 proposals. Conditioning on success
preserves all accepted coefficient distributions since each
accept/reject pattern has that property. Over the
437,120,000,000 budgeted transition starts, the chance of any
exhaustion is at most \(437120000000\binom{292}{37}/128^{37}\),
below \(5.25\cdot10^{-20}\). Generate a new table on every retry.
Freeze the incoming state before requesting any proposal.

## Arithmetic assurance

Use the [earlier true-trajectory argument](gfn_dither.md) with
ideal errors \(Y_i\). The altered bin counts increase the bias
allowance to \(\epsilon=1/65536+1/q\). Indeed the ideal rounding
probability at fractional part r is
\(32512\lfloor65536r\rfloor/q\). Consequently
\(0\le E Y_i\le\epsilon\) and
\(E Y_i^2\le1/4+\epsilon^2\). At most one bin per digit can change
a floor under the fixed implementation tolerance. If K counts such
opportunities, its 112th binomial moment equals that of the
independent-coordinate model, so
\[
 \Pr(K\ge144)\le
 \binom n{112}(32513/q)^{112}/\binom{144}{112}
 <1.8\cdot10^{-46}.
\]

For each coefficient remove at most two diagonal terms and
center the sum S of disjoint signed off-diagonal products
\(\pm2Y_iY_j\). Every term in the expansion of \(S^{128}\)
involves at most 256 distinct input coordinates. Its expectation
is exactly that of the model with independent coordinates and
the same marginals. Only in that comparison model apply the
two Bernstein moment-generating-function bounds with
\(V=2n(1/4+\epsilon^2)^2,\ A=2(1+\epsilon^2)\).
The old threshold after allowing 144 possible changes and
\(n\epsilon^2\) bias exceeds 7,181. Since the even terms of
\(\exp(tS)+\exp(-tS)\) are nonnegative, the loose bound
\[
 \Pr(|S|\ge7181)\le
 \frac{2(128)!}{(7181t)^{128}}
 \exp\!\left(\frac{Vt^2}{2(1-At/3)}\right)
\]
holds at \(t=.022\). The exponent is below 64.4. The
[exact verifier](gfn_dither_table.py) uses rational Taylor
upper bounds at 1 and .4. Summing the resulting coefficient
risk over \(Hn\) slots and the ambiguity risk over
\(H=671017100000000\) states, then adding exhaustion,
gives **less than \(3.83\cdot10^{-17}\)**. The argument
does not require independence across steps using one table.
It requires fresh independent coefficients for each fixed
incoming state and the same protected boundary assumptions.
A price replay using this method must include its new error debit.

## Reusing the roots

The [kernel](gfn_dither_table.cuh) evaluates the polynomial
by a cyclic transform. The first 13 forward levels only copy
the first 256 entries into each subtree because all higher
coefficients vanish. Start 8,192 blocks with these same
coefficients. At local depth r, node s in block h takes
the root at natural index \(j=2^rh+s\), i.e.
\(\omega^{\operatorname{rev}_{20}(j)}\). Each child's root
squares to the corresponding signed parent root. This gives
all n evaluations in bit-reversed order. Undo the archived
within-level packing on lookup and replace slot zero, which
holds the modulus, by unity. The eight levels require
8,388,608 butterflies. There is no per-step change to the carry.

The [full host replay](gfn_dither_table_test.cpp) matched every
one of the 2,097,152 raw field values and bins against Horner
evaluation at successive powers of 1,213,133,211. Both endpoints
of all 65,536 bins passed with and without an added modulus.
An independent implementation matched 7,424 evaluations at the
packing boundaries. A smaller exhaustive check over the field of
order seven reproduced the second paired moment 1,104 and fourth
ambiguity moment 104/2401. Removing one independent coefficient
changed them to 1,168 and 15/343. An initial test omitted the
factor two for paired terms. A subsequent compile rejected an
oversized fixture seed. Both are corrected.

M4 host expansion took 16.103 and 16.609 ms on one thread,
excluding root setup and the oracle. The second replay also
tested the bounded sampler with 36 and 37 rejections. The latter
preserves the output buffer and returns failure. Both full
replays used 5.50 CPU / 6.08 wall seconds combined with peak
RSS 113,262,592 bytes. Earlier attempts used 1.28 CPU seconds.
Clang emitted sm_75 PTX using temporary
CUDA declarations, 440 static instructions, nine barriers,
no local loads, stores or external calls in the kernel. That
check took .86 CPU / 1.10 wall seconds and a repeat used .78
CPU / 1.03 wall seconds. Device duration, actual
fresh source and net timing credit for this variant remain open.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_dither_table.py
~~~
