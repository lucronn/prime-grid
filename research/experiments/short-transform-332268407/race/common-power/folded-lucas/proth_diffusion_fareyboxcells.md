# Limits of diffusion on twelve multiplicative signs at prize size

Every one of the 4,096 patterns occurs among the **13,886,960**
remaining 100-million-digit candidates. The smallest group contains
**3,176** labels. Even if supplied the best group, a selector
drawing uniformly inside groups has probability at most **0.676%**
of a discovery in twelve attempts under a mean of 1.78825 primes
across this list. The group count is exact. The mean is a
model input. [Replay](proth_diffusion_fareyboxcells.py)

## Counting each pattern

Use the [twelve signs and ordering](proth_diffusion_fareyboxwalk.md)
at \(u=166\,096\,403\) on the [verified survivor list](proth_diffusion_fareyboxzeros.md).
For each prime norm and orientation the sign is
\(\gamma((c+i)/p)\) by the [progression identity](proth_diffusion_fareyboxsign.md).
Both zero progressions for each prime are already excluded.
The orientation and constant are fixed across labels. For the
five primes below \(10^8\) tabulate all nonzero squares by
reducing \(j^2\) for \(1\le j\le(p-1)/2\), one table at a time.
For the larger prime use FLINT Jacobi symbols directly. Compare
1,697 complete words to the per-probe reciprocity calculation.

| Quantity | Value |
|---|---:|
| Surviving labels \(N\) | 13,886,960 |
| Occupied cells | 4,096 |
| Minimum count \(m\), first attaining word | 3,176 · 3,236 |
| Maximum count | 3,581 |
| Minimum heat mass \(H\), first attaining center | 56,666,506,284 · 465 |

For counts \(n_x\), the mass of center \(y\) is
\(\sum_x n_x3^{12-d(x,y)}\), with Hamming distance \(d\).
The integer diffusion algorithm evaluates all masses. A separate
distance sum at 465 reproduced the minimum. The mass sum over
all centers equals \(4^{12}N\). SHA-256 of the byte survivor
mask and the 4,096 counts as little-endian unsigned 32-bit
integers in increasing word order follow.

~~~text
fd3697af0eca42b48669c30f1d04e8437c8dc24abc4953d4ea884a2905e61ffd
5a71a8cf99d96a859ad067d4a87b77d77ab95f5fcf732a06d2bf230a2a3149e8
~~~

## A bound that allows perfect group selection

Fix any set of \(P\) primes among the unresolved labels.
Grant a selector all the cell prime counts. Within each cell
use a uniformly random permutation independent of the locations
of those primes. Conditional on the counts, any successful
adaptive selection in twelve draws must encounter a prime among
the first twelve entries of some cell. A fixed prime has chance
\(12/n_x\) to be there. The union bound gives
\[
              \Pr(\text{success}\mid P)\le \min(1,12P/m).
\]
This includes no-replacement sampling, and extends to repeated
uniform draws by using twelve independent positions per cell.
If \(P=1\), the bound is 0.378%. Reaching 50% requires at
least 133 primes in this list under this rule. Assuming only
\(\mathbb E[P]=1.78825\) gives 0.6756613% as an upper bound
and requires at least 889 attempts to reach 50% even with perfect
cell choice. These are necessary conditions. The argument
requires no independence of primality events across labels.

For proposals proportional to the heat kernel every single
candidate has probability at most \(3^{12}/H\), even allowing
mixtures and adaptively chosen centers. For twelve draws with
replacement the bound is \(12P3^{12}/H\). When excluding previous
draws, use \(H-11\cdot3^{12}\) as the denominator. At mean
1.78825 the bounds are respectively 0.020126% and 0.020128%.

| Within-group or heat rule | Largest first-draw gain over uniform | Twelve attempts at mean 2.2 |
|---|---:|---:|
| Uniform within group | 4,372.47× | ≤0.83124% |
| Proportional to heat, replacement | 130.24× | ≤0.02476% |

Any model using only these twelve signs or normalized products
of the same probes faces the within-group bound when it selects
uniformly inside tied groups. A deterministic index tie-break,
as used in the reduced experiment, would require a separate
assumption of exchangeable prime locations inside each group.
A score using other arithmetic data may subdivide the groups.
These limits concern this representation and these selection rules.

## Cost

The low-priority one-thread M4 replay used 6.155608 CPU seconds to
rebuild the mask and 6.888229 for signatures, counts and checks.
Total internal CPU was 13.043839 seconds, 14.03 elapsed and
463,568,896 peak resident bytes. GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_diffusion_fareyboxcells.py
~~~
