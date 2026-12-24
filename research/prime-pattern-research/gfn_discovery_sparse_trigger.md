# Can a sparse branch skip the rest of a square?

## Protocol before replay · December 23, 2026

Allow the decision to depend on the current field input. Consider
the first two butterfly levels of the [binary carry](gfn_discovery_parity_grid.md),
plus a third level as a scaling control. For a branch modulo
$X^L-r$, count its exact nonzero coefficients. Try replacing its
remaining forward, square and inverse work by the unordered pairs of
those entries. Compare three thresholds, zero, one and the largest
list fitting a deliberately generous proportional visit budget with
one scalar operation per pair. Charge a scan separately.

* Bound the number of compatible binary rounding vectors for each
  possible support. Check injection of the folded bits in every field,
  test small rings exhaustively and break the unit hypothesis. Use the
  published [first timed energy](gfn_discovery_plane_capacity.md)
  at $d=484$ with the independently reconstructed exponent prefix.
  Allow every legal projection error, adaptive selection across branches
  and arbitrary dependence between uses of a table. Report uniform
  true residues separately.
* Check the exact seed and certify as many early sparse inputs as
  possible using the ordinary size of each unreduced power. Distinguish
  guaranteed coefficient guards from statements on clean paths.
* On both public timing plans compare the direct branch result against
  the projected full negacyclic square at short lengths under physical
  field scales. Include cancellation, wrap, late nonzeros, refusal on
  overflow and a wrong-wrap control. Reject any incorrect accepted
  square, rank claim, energy inequality or missed overflow.
* One low-priority host thread. Use the archived energy as an input and
  avoid regenerating the full power. No new candidate outcomes or
  device runs. Price the exact trigger in instructions with zero
  campaign credit pending a trajectory-wide frequency and device cost.

## Result

The shifted seed gives **30 zero half or quarter branches** out of
66. The other 36 are monomials. This case is known before any
transform. On the $d=484$ schedule the first 19 square inputs
meet both a simple guard and a generous sparse price for all three
splits. Even eliminating all 28 warmup squares for free would remove
$8.421\cdot10^{-8}$ of this schedule's 332,504,890 squares.

At the first timed true residue, the chance of reaching **any** branch
within the sparse budgets below is less than $2^{-530218}$ under
independent uniform midpoint draws. One fixed midpoint costs at most
one bit in this bound. The [pilot](gfn_discovery_parity_trial.cu)
uses a fixed pseudorandom stream and pins the last draw. The probability
applies to an ideal redraw of that residue. The fixed stream and the
frequency on later true residues remain open.

## Exact trigger and budget

Let $k=2,4,8$, $L=n/k$, $n=2^{21}$. In each of eleven fields there
are k roots with $r^k=-1$. Work in the quotient $X^L=r$ and take the
ordinary coefficient projection
$$
 (P_r x)_i=\sum_{j=0}^{k-1}r^j x_{i+jL}\pmod q .
$$
The signed field scale is a unit. After the corresponding one, two or
three forward splits each group can reduce its words modulo q and
list nonzero locations. Any overflow immediately selects the ordinary
path. Even a single warp can reject a proposed zero or monomial branch
by finding one or two nonzeros. Acceptance requires a complete count
or prior proof. With a list of size t, use the $t(t+1)/2$ unordered
products. Double off-diagonals and multiply by r at every wrap. Fill
every unoccupied output with zero. Since projection is a ring map, the
result is exactly the projection of the full square, including the
squared input scale. The field interface would still require the
implementation's inverse normalization, signed representatives and
shared upper joins.

Credit the entire proportional share of
[transform work](gfn_discovery_trit_dispatch.md), $4096(641+591+1286)/k$
warp instruction visits. Even granting one visit per 32 scalar pair
products, the direct list has to meet $t(t+1)\le64B$ for budget B.
This prices literal pair enumeration. A method exploiting special
coefficients or structured supports can have a different cost.

| k | B | Maximum t | Full scan at one vote per 32 | One-vote break-even hit rate |
| ---: | ---: | ---: | ---: | ---: |
| 2 | 5,156,864 | 18,166 | 32,768 | $1.94\cdot10^{-7}$ |
| 4 | 2,578,432 | 12,845 | 16,384 | $3.88\cdot10^{-7}$ |
| 8 | 1,289,216 | 9,082 | 8,192 | $7.76\cdot10^{-7}$ |

A full scan alone needs a hit rate of at least 0.6354% if every hit
saves B. These optimistic comparisons omit field reduction, gathering,
cross-block coordination, accumulation, shared work and output stores.
The sampled vote can only reject. The decisions occur after early
butterflies, while the seed exception is available from the schedule.

## The early deterministic exception

Put $C=dS$, $M=C^n+1$, $Jx=Xx$ with negation at wrap and $H=C-J$.
The [seed](gfn_discovery_parity_schedule.py) is $-3SX^{n-1}$ for
the scaled true value $3/d\bmod M$. It vanishes in the five fields
dividing S. The [first square](gfn_discovery_parity_chain.md#allocation-and-physical-wrap-check)
gives $1+475SX^{n-1}$ or $-9SX^{n-1}$ at the two test draws.

After j warmup steps take the exponent E from the first $j+1$ bits
of the mixed schedule. For $0\le j<28$ write $3^E=dQ+a$,
$0\le a<d$. If $3^E<dC^u$, a representative y consists of the u
ordinary low digits of Q and $-aS$ at position $n-1$. Multiplying
its value by d recovers $3^E$ modulo M. Every coordinate outside
these positions has $|(H^{-1}y)_i|\le1/(C-1)$ by the geometric
series. The midpoint margin below forces the corresponding rounding
integer to be zero. At most one further digit, at u, can appear via
J. Thus every clean emission has support at most $u+2$.

The [replay](gfn_discovery_sparse_trigger.py) encloses u by interval
logarithms. The support ceilings at indices 18 through 21 are 3,585,
7,168, 14,335 and 28,667. The first 21 inputs for halves and 20 for
quarters and eighths fit the pair ceilings on clean paths. Through
index 18 even the bound $tC^2$ on every square coefficient passes
the $0.995ST$ guard with t equal to the whole input support ceiling.
These claims address a single initial prefix of this fixture.

## Why a single branch determines the rounding bits

Fix a true scaled residue Y independently of the table. As in the
[carry identity](gfn_discovery_field_reuse.md#carry-identities-and-error-budget)
and [weighted rounding argument](gfn_axis_convolution.md#from-digits-to-a-weighted-bernoulli-sum),
put $f=\{H^{-1}Y\}$ coordinatewise, $b=Hf$ and
$$
 x=b-Hv,\qquad v_i=\lfloor f_i+U_i+e_i\rfloor\in\{0,1\}.
$$
Integral representatives of Y differ by $H$ times an integer vector,
since evaluation at C has kernel $(C-X)$ in the negacyclic ring.
This cancels the integer part inside the floor. Each $U_i$ is uniform
on the $\ell=8192$ bin midpoints, independently across positions.
Allow $|e_i|\le2^{-15}$ with arbitrary table dependence. Indeed
the [parity projection](gfn_discovery_parity_check.py) rounds an
approximation to $aD_i/C$, where $a\le3$ and $|D_i|<T$. Its error
plus the geometric tail to $(H^{-1}aD)_i$ is bounded by
$2^{32}/2^{49}+13/2^{25}+3T/(C_{\min}(C_{\min}-1))<0.000008017$.
Bound joint events of
a clean path and a trigger before the first failure. This avoids
conditioning the table on successful earlier steps.

The map $(v_{i+jL})_{j<k}\mapsto(P_r v)_i$ is injective. A collision
would give a nonzero difference polynomial A with coefficients in
$\{0,\pm1\}$ of degree below k. Multiplication by A modulo $Z^k+1$
has nonzero integer determinant by irreducibility. Its columns are
signed rotations with Euclidean norm at most $\sqrt k$. Hadamard's
bound gives determinant magnitude at most $k^{k/2}\le4096$. Vanishing
at r makes this determinant zero modulo $q\ge810024961$, impossible.

On the projected ring H is invertible. The five S fields have $C=0$
and the other six have $2n\nmid q-1$, precluding $C^n=-1$ modulo q.
For a fixed support of size s, the $L-s$ vanishing equations on
$P_r b-H P_r v$ have full row rank. Choosing s free entries of
$P_r v$ gives at most $2^{ks}$ assignments by the fiber bound.
Each assignment determines all remaining entries, hence all n bits.
The same proof allows a fixed invertible linear basis change on the
branch, with an extra union factor for choosing among several bases.

Write $d_i=\min(f_i,1-f_i)$. Each bit value is possible on at most a
$1-d_i+1/\ell$ fraction of midpoints. The grid discrepancy costs
at most half a bin and the permitted error a quarter bin.
For $0\le z\le1/2$, $1-z\le2^{-4z^2}$ since
$\ln(1-z)+4z^2\ln2$ is convex with zero endpoints. Thus a specified
vector has compatible draw probability at most
$(1+2/\ell)^n 2^{-4\sum_i d_i^2}$. This multiplies probabilities
of admissible draws, including ambiguous draws, independently of
how the errors are selected. A pinned coordinate can drop its factor
at a multiplicative cost of at most two since $4d_i^2\le1$. Finally
$$
 \Pr(\text{clean and }|\operatorname{supp}P_r x|\le s)
 \le {L\choose s}2^{ks}(1+2/\ell)^n2^{-4\sum_i d_i^2}.
$$
A smaller support lies inside some s-set. No independence of
branches is needed.

## First timed energy and uniform comparison

The [archived integer calculation](gfn_discovery_plane_capacity.md)
uses the 29-bit prefix $E=\mathtt{0x15e064a8}$,
$Y=((3^E\bmod M)+407M)/484$ and its ordinary radix digits y.
It records $W=\lceil E_0/\sqrt n\rceil$ for
$E_0=\sum_i(\min(y_i,C-y_i)-2^{20})_+^2$.
Since $\|H^{-1}y\|_\infty\le1$, $C(H^{-1}y)_i$ differs from $y_i$
by at most one. Distance to the nearest multiple of C therefore gives
$$
 4\sum_i d_i^2\ \ge\ 4E_0/C^2\
 >\ 4(W-1)\sqrt n/C^2\ >\ 699558 .
$$
The midpoint factor costs under 739 bits. The replay reads W directly
and checks the schedule and radix. It relies on the archived full
power and digit reduction.

For comparison take a uniform true residue with any selection of
signed digits in $[-C,C]$. Each vector represents only one residue.
In the uniform digit box the fibers are independent. Fixing the other
$k-1$ digits in a fiber bounds its zero probability by
$\lceil(2C+1)/q\rceil/(2C+1)<2^{-29}$. The ratio of box size to
residue count is below $2^{n+1}$, even for the nonzero residues.
Counting all possible representatives gives a bound of
$2^{n+1}{L\choose s}2^{-29(L-s)}$ per branch. When M is prime
and a *uniform nonzero* starting value undergoes j squarings with
fixed nonzero multipliers, subtract $\min(j,n v_2(d))$ bits from
this exponent saving for the largest fiber of the power map. This
comparison uses $M-1=(dS)^n$ and S odd.

Each entry below gives b for a probability below $2^{-b}$. Each pays
for all 154 branches. Taking the smallest b in one column across k
therefore bounds the complete adaptive choice at that threshold.

| k | Redraw, zero | Redraw, at most one | Redraw, pair ceiling | Uniform, pair ceiling |
| ---: | ---: | ---: | ---: | ---: |
| 2 | 698,811 | 698,789 | 530,218 | 27,652,468 |
| 4 | 698,811 | 698,788 | 560,402 | 12,647,657 |
| 8 | 698,811 | 698,785 | 569,232 | 5,184,714 |

## Replay

All 896 field-root injections and 16,384 short row restrictions
passed. Setting $C=r=2$ at $q=17$, $k=n=4$ collapsed all sixteen
images. Removing the digit halo broke 3,104 of 6,208 distance
checks. There were 3,100 ambiguous midpoint positions. Both public
plans at lengths 16, 32 and 64 passed 5,544 scaled branch squares,
including 924 cancellations. The trigger rejected all 3,276
overflows, and all 924 deliberate missing wraps changed the output.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_discovery_sparse_trigger.py
~~~

The main run used 1.09 CPU / 1.12 elapsed seconds and 78,577,664
peak resident bytes on one low-priority Apple M4 thread. This
experiment gives no measured device time saving. Further testing
would need a source of low-energy residues frequent enough to cover
the trigger cost or a cheaper operation on dense branches.
