# Moving a Proth checkpoint between positions

One correction copied **4,066 of 4,066** neighbor checkpoints at the first reduction for \(m=255\). It copied **zero of 16,264** at the later checkpoints. On the three larger late controls each of three methods produced **zero passes in 2,044 attempts with prime targets**.

At full size the correction is guaranteed through square 28. Its guarantee ends at square 29 of 332,192,806. A separate count below limits the benefit of carrying even signed ratios of cubic polynomials across fresh groups at every step. These are bounds on shared states. Timing a faster full search requires another improvement.

[Replay](grid_parallel_pellshiftproof.py) · [Current screen](grid_parallel_pellpositivesquare.md) · [Earlier shared reductions](grid_parallel_quotient.md)

## One common low part and a moving correction

Put \(W=2^m,\ k=2+3t,\ N_k=1+kW\). At full size \(m=332192807,\ 0\le t<2^{26}\). The 4,788,331 screened moduli are pairwise coprime. Any shared prime divides the difference of two k values, which has magnitude below the original \(2^{28}\) trial bound.

Take \(R=3^{2^d}=q_iN_i+x_i,\ 0\le x_i<N_i\), where i denotes a source multiplier. For a target multiplier j try
\[
 \widehat x_j=x_i+\widehat q_i(i-j)W\bmod N_j.
\]
This equals the correct remainder exactly when \(\widehat q_i=q_i\bmod N_j\), since \(N_i\) is invertible there. Three guesses are available.

* Copy the source with \(\widehat q_i=0\).
* For \(d\ge1,\ d+2\le m\) use \((1-x_i)\bmod 2^{d+2}\). Repeated squaring gives \(v_2(R-1)=d+2\).
* Compute \(R\bmod W\) once for the entire panel and use \((R-x_i)\bmod W\). This is \(q_i\bmod W\), since \(N_i=1\bmod W\).

The last version gives the exact answer when \(R<W N_i\). At full size \(3^{2^{28}}<W^2\) by \(3^5<2^8\). At 29 the reverse strict inequality \(3^{2^{29}}>W N_i\) holds for every label by \(3^2>2^3\) and \(N_i<2^{m+28}\). Accidental agreement modulo an individual target is still possible.

For a proposed checkpoint x take \(s=m-d\) and test
\[
                    x^{j2^{s-1}}=-1\bmod N_j .
\]
With \(2^{2s}>N_j\), passing proves primality. The order of x at every prime divisor has a factor \(2^s\), so two prime factors would already exceed \(N_j\). The correct checkpoint always passes for a prime since \(N_j=17\bmod24\) makes 3 a quadratic nonresidue. A failed guess leaves the label unresolved. For a uniformly random unit at a prime target, exactly \(j2^{s-1}\) of the \(j2^m\) units pass by cyclicity, a fraction \(2^{-d-1}\). The copied inputs can be correlated.

## Controls

For each m take the first 512 positions among \(0\le t<4096\) surviving trial division through 4,096. Move by 1, 2, 4 or 8 places in either direction on that ordered list, dropping moves outside it. Each row has 4,066 directed pairs. Within each triple the order is raw copy, low correction, common m-bit correction.

| m | d | Prime targets with repetitions | Exact copies | Prime passes |
|---:|---:|---:|---:|---:|
| 39 | 5 | 1,652 | 2,377 / 4,062 / 4,066 | 969 / 1,651 / 1,652 |
| 255 | 8 | 358 | 0 / 0 / 4,066 | 0 / 1 / 358 |
| 31 | 8 | 1,994 | 0 / 0 / 0 | 5 / 0 / 5 |
| 63 | 24 | 1,179 | 0 / 0 / 0 | 0 / 0 / 0 |
| 127 | 56 | 507 | 0 / 0 / 0 | 0 / 0 / 0 |
| 255 | 120 | 358 | 0 / 0 / 0 | 0 / 0 / 0 |

For example, at \(m=31,d=8\) the residue from \(i=971\) is 1,300,154,341,539. At \(j=887\) the correct residue is 147,357,202,064. Both certify 1,904,817,995,777. A random unit model at this depth gives 3.89 expected passes in 1,994 attempts. The five passes give little reason to expect useful transfer at great depth.

The replay checks every quotient identity independently using \(R\bmod(N_iN_j)\). Ordinary squaring, the divided recurrence below, direct powering and FLINT agree on all 2,560 positions. After the first layer where the smallest input squared exceeded the largest modulus, there were zero further within-layer duplicate ordinary inputs among 244,736 inputs. A run took 2.42 CPU seconds after imports.

## Identical square inputs

Count one slot per distinct operand per layer, allowing free regrouping. For this paragraph suppose the trajectories stay outside \(0,\pm1\). Use either canonical nonnegative residues or the absolute values of balanced residues. Over 30 consecutive input layers each label needs a transition with \(x^2\ne y\) as integers. Otherwise 29 exact squares from at least two give at least \(2^{2^{29}}>N_{\max}\).

For common input x and output y an inexact transition satisfies \(N\mid x^2-y\) or, in the balanced version, \(N\mid x^2+y\). Each sign accommodates at most one label. Two coprime moduli \(n<n'\) would require a nonzero multiple of \(nn'\), yet \(x,y<n\) give \(x^2+y<nn'\). If C slots are used in the window, at most \(C^2/4\) adjacent slot pairs exist by splitting the layers into even and odd indices. Thus \(K\le C^2/4\) for canonical residues and \(K\le C^2/2\) for balanced ones. With \(K=4788331\) these force 4,377 and 3,095 slots respectively. Across \(m-1\) inputs the respective ratios of separate to shared slots are below **32,820** and **46,414**, omitting the final incomplete window.

## Signed cubic rational functions with arbitrary regrouping

Use the [divided chain](grid_parallel_regroup.md) for an unconditional count on all the labels, including composites. Write
\[
 r_i=2^i\bmod3,\quad Y_i=3^{\lfloor 2^i/3\rfloor}\bmod N,\qquad
 Y_{i+g}=3^{\lfloor 2^g r_i/3\rfloor}Y_i^{2^g}\bmod N .
\]
Recover \(3^{2^i}=3^{r_i}Y_i^3\bmod N\), then apply the individual multiplier at \(i=m-1\).

One slot may serve any collection of labels at one layer. It holds two integer polynomials \(P,Q\) of degrees at most three with coefficient magnitudes below \(2^{m+28}\). Require \(Y_i=\pm P(k)/Q(k)\bmod N_k\) using a unit denominator. Each label can choose its own sign. Forming the groups, storing every coefficient in the same slot and all evaluations are free in this count.

Since \(k=-1/W\bmod N_k\), the slot gives a common nonzero rational \(X=P(-1/W)/Q(-1/W)\) up to sign. Clearing \(W^3\) and summing the geometric series shows that its height H, the larger absolute component in lowest terms, is below \(2^b,\ b=4m+29\).

For a pair of slots X and Z at distance g, call the edge exact if \(|Z|=3^{\lfloor 2^g r_i/3\rfloor}|X|^{2^g}\) as rationals. Otherwise each sign gives a nonzero cross product divisible by the moduli using that sign. At \(g=3\) its magnitude is below \(2^{9b+9}<2^{37m}\), allowing at most 36 labels per sign. At \(g=1\) it is below \(2^{3b+3}<2^{13m}\), allowing at most 12 per sign.

### Small endpoints of an exact run

At indices \(i\ge1\) put \(A=3^{r_i}|X|^3\). Its Jacobi symbol at each represented label is +1, since the ordinary power is a square and \(-1\) has symbol +1. On exact edges its height squares once per step. It always has height below \(2^{3b+4}\).

If a run spans 30 steps by exact edges, its first A has height at most 13 since \(14^{2^{30}}>2^{3b+4}\). For \(r_i=1\) the only possibilities are \(3,3/8,1/9,8/9\). Indeed write \(|X|=a/c\) in lowest terms. Cancellation in \(3a^3/c^3\) divides three, so \(a^3,c^3\le39\). For \(r_i=2\) take reciprocals. The first two values and their reciprocals have Jacobi symbol \(-1\) since 2 has symbol +1 and 3 has symbol \(-1\). This leaves at most two starting magnitudes, each giving height nine. It also excludes any height at most three at any layer with index at least one.

An adjacent edge immediately before such a run must be inexact, since otherwise the preceding height would be three. One immediately after it must also be inexact, since \(9^{2^{31}}>2^{3b+4}\).

### Counting a window

In any 33 successive input layers starting at index at least one, take the cheapest of three interleaved streams, each with 11 layers spanning 30 steps. If the window uses D slots, this stream uses \(C\le D/3\). Its inexact edges account for at most \(72C^2/4\) labels by the even and odd split within the stream.

For the stream starting on the first layer use the following adjacent edge, which lies inside the window. For either other stream use the preceding adjacent edge. The exact-run endpoint at this edge has at most two possible magnitudes regardless of how many groups realize it. Its adjacent partner has at most D choices. The one-step bound covers at most \(2\cdot24D\) labels. Consequently
\[
                     K\le 18C^2+48D\le 2D^2+48D .
\]
The full panel therefore needs at least **1,536 slots per window**. Excluding the first input and the last partial window leaves 10,066,448 complete windows, giving
\[
          \frac{K(m-1)}{1536\cdot10066448}<102875 .
\]

This last bound applies to carrying all labels through the divided chain with a fresh count per layer. Earlier exits, cross-time caching, skipped layers and different primality criteria require separate analysis. Combining improvements in candidate odds and per-step throughput could also change the overall search cost.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --python 3.12 python -B -u grid_parallel_pellshiftproof.py
~~~
