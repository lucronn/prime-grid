# Field volume and candidate supply for a shorter smooth twist

## Protocol before the integer replay · December 23, 2026

An exploratory calculation with a rounded field ceiling suggested
at most 4,488 raw candidates for $k\ge20$ and 1,317,890 for
$k\ge19$. Check those upper bounds independently. The question
is whether reducing the number of stored field residues per square
can supply an entire list at the published diagnostic job counts.

* Use the [binary comparison](gfn_discovery_parity_grid.md) with
  $W=11\cdot2^{21}$ field words, signed field ceiling
  $q_*=1,103,626,241$, $1\le f\le22$ fields and **strictly**
  $fm<W$. Check the best continuous volume reduction under
  $Q\ge R^2$ and the ten-field case at $Q\ge5450R^2$.
  $Q$ is the odd product and $R=(N-1)^{1/m}$. Grant every
  field the ceiling, free parity and zero data movement.
* Separately impose the first [smooth-twist lift bound](gfn_discovery_smooth_twist.md#integer-square-and-field-checks)
  with $\beta=9/16$ and $.99Q$. Consider even $B\ge2$,
  $N=B^{2^k}+1$, $10^{99,999,999}\le N<2^{333192839}$,
  $m=r2^s$, odd positive $r$ and $0\le s\le k$. Count only
  the prime factors of B with nonzero exponent modulo r in
  the support product D. Allow shared prime factors between
  this support and the integral power in B. Handle $D=1$
  and the pure power-of-two length separately.
* Check all potentially relevant lengths for the integral
  factor greater than one by integer inequalities. Check the
  two sides of the continuous support cutoff. For integral
  factor one, pool the bases over every odd r, including r
  outside the finite loop. Bound the number of choices for the
  smallest support exponent by the strip width and check each
  integer root against both adjacent powers. Give every raw
  choice full survival and allow all witnesses.
* Independently factor every even base in the two toy strips
  $20<\log_2(B^2)<24$ and $23<\log_2(B^2)<24$ for
  $r=3,5,7,9$. Check coverage and occupancy of the counting
  groups for each support through 21. Include shared primes,
  integral factor one, odd supports and empty supports. Require
  the exact guard decisions to agree with direct exponentiation
  on short examples and with a separate logarithmic calculation
  on the physical lengths.
* A raw ceiling below both the [fourth-power](gfn_family_four_roots.md)
  and [binary](gfn_family_four_height_floor.md) job counts of
  1,548,532 and 1,582,313 rules out filling either list under
  these assumptions. Treat this as a supply comparison only.
  Use one low-priority CPU thread, with no screening, candidate
  outcomes, holdout data, device work or timing credit.

### Follow-up before imposing the field congruences

The relaxed count passed and left only 19 possible odd orders
for $d\ge2$. At every passing length in that loop require
distinct odd field primes $q\le q_*$ with
$q\equiv-1\bmod r$ and $q\equiv1\bmod 2^{s+1}$. Grant the
largest f compatible primes, checking the progression in both
directions by the two congruences and using independent trial
division and the existing small-integer prime check. If fewer
than f exist, use their entire product. Keep $3\mid r$ optional,
permit fields dividing B and carry over the whole $d=1$ ceiling
without requiring a bank. This tests only the additional
congruence restriction. Do not infer that every passing order has
an implemented transform.

## Result

With the smooth-twist guard and field congruences, at most
**2,713** potentially prime bases remain before screening across
all $k\ge19$. The bound falls to **901** for $k\ge20$.
Even granting any f fields at the ceiling gives only 1,317,890
and 4,488 respectively. Neither inventory fills either diagnostic
list. A subset with different odds needs its own yield model.

### Field volume

Put $M=N-1$ and

$$
L=332192806 < \log_2 M < H=333192839,\qquad
W=23068672,\qquad c=\log_2 q_*.
$$

The lower bound follows by [rounding down](gfn_discovery_plane_capacity.py)
in binary powering of $10^{99999999}$. M is even, so an eligible
odd N has $M\ge10^{99999999}$. The upper bound uses the
[existing height strip](gfn_discovery_odd_supply.md#which-bases-are-available).

For any layout requiring $Q\ge R^2$, the field count obeys
$fm>2L/c=22116989.309\ldots$. Rounding up to 22,116,990
limits the volume saving to 4.125431%. This counts residue
positions in one field array. Runtime also depends on the
transforms, carry, memory traffic and checks.

The [binary design ratio](gfn_discovery_parity_grid.md) needs
$\log_2(Q/R^2)\ge\log_2(5450)=12.4120405\ldots$.
For $fm<W$ the available guard is strictly less than
$f(c-2L/W)$. Since $c>30>2L/W$, this increases with f.
At ten fields even the continuous relaxation gives only
12.392639 bits. The largest integral length 2,306,867 gives
12.392614 bits. Thus ten or fewer fields fail that ratio even
when m can change. This comparison uses the same ratio as the
binary design. A different digit distribution can change the
required ratio.

### A support bound under the deterministic guard

Now use the separate smooth-twist rule. Write
$B=\prod_p p^{e_p}$ with positive exponents, and set
$b_p=e_p2^{k-s}$. The weights
$W_i=\prod_p p^{\lceil b_pi/r\rceil}$ give $W_m=M$ and
positive integral radices $W_{i+1}/W_i$. In $W_i/R^i$ the
error exponent on p is $((-b_pi)\bmod r)/r$. As r is odd
and $s\le k$, $r\mid b_p$ exactly when $r\mid e_p$. Thus

$$
D=\prod_{p:r\nmid e_p}p,\qquad 1\le W_i/R^i\le D.
$$

This includes the empty support with ratio one. Under the
[published first bound](gfn_discovery_smooth_twist.md#integer-square-and-field-checks),
digits bounded by $9/16$ of their local radix give
$|c_j|\le m(9/16)^2R^2D^2$ for a square coefficient. Exact
diagonal parity permits a signed lift modulo $2Q$. Require
that first bound below $.99Q$. Granting a candidate-specific
guard instead of charging the top of the strip gives the
necessary test for this rule

$$
D^2 < \frac{704}{225m}\,2^{fc-2L/m}.
$$

The right side increases for $m<2L\ln2$, which includes
the whole budget. At $m=10^6,f=22$ it is below one, so
shorter lengths fail even for $D=1$. At $m=W/f$ it equals

$$
\frac{704f}{225W}\,2^{f(c-2L/W)}.
$$

This increases through $f=22$. At that endpoint its square
root is 21.9283864 to seven decimal places. The integer
comparison admits 21 and rejects 22. D is squarefree, so
$2\cdot3\cdot5>21$ leaves at most two primes in its support.

For $D=1$ and $r>1$, $B=d^r$ with $d\ge2$, and
$d^{2^k}+1$ is a proper divisor of N. For $r=1$ the remaining
dyadic lengths $2^{20},\ldots,2^{24}$ all fail the guard at
their largest permitted f. This checks the empty support
separately from the other cases.

### Counting the possible bases

Unique division of the exponents by r gives

$$
B=d^r a^u V,\qquad
V=1\ \text{or}\ p^v,\quad
1\le u<r,\quad 1\le v<r\ \text{when present},
$$

where a is the smaller (or only) support prime, $p>a$ is the
second, and $d\ge1$ can share factors with D. If D is odd,
d must be even. There is no additional coprimality assumption.
Because $B\ge2$, $2^k<H$ and $k\le28$. Let

$$
C_k=\lceil H/2^k\rceil,\qquad t_k=\lceil(H-L)/2^k\rceil.
$$

With $d,r,V$ fixed, consecutive choices of u differ by at
least one bit in $\log_2 B$. The strip therefore permits at
most $t_k$ choices, two at $k=19$ and one thereafter.

* For $d\ge2$, $2^r\le B<2^{C_k}$ implies
  $r\le C_k\le636$. Check each positive odd r through 636
  with $s=0,\ldots,24$, even granting $s>k$ in this loop.
  Skip lengths below the proved floor or above the word budget.
  Use $f=\min(22,\lfloor(W-1)/m\rfloor)$, since a larger
  allowed product only helps. Pool passing r over all s for
  each D. For each V with $2^r V\le2^{C_k}$ compute
  $T=\lfloor(2^{C_k}/V)^{1/r}\rfloor$. Allow $T-1$
  positive choices starting at two, or $\lfloor T/2\rfloor$
  when d must be even. Multiply by $t_k$.
* For $d=1$ only even supports contribute. Pool **all** r,
  including those beyond 636. B is then $2^u V$ independent
  of r. Allow $t_k$ choices for each V up to $2^{C_k}$,
  dropping the restrictions on r and the exponents. This
  contributes at most 900 bases for $k\ge20$ and 2,702 for
  $k\ge19$, before any guard or field test on those bases.

Counting multiple presentations or k values of the same N
can only inflate the bound. The counts give full survival to
every choice after dropping the empty-support odd powers.

### Distinct fields and replay

For $d\ge2$ the relaxed guard left 19 pairs $(r,s)$ with
nonempty support. For each, the two field congruences give
one class modulo $2m$ by coprimality. Taking the largest allowed
product of distinct primes in this class left only
$(r,s,m,f)=(255,12,1044480,22)$ and $(511,11,1046528,22)$,
both with $D=2$. The original quadratic extension with
$\theta^2=-3$ uses $3\mid r$. The count also grants 511,
which would need its own extension check. It grants inverse
scales and the carry even where the implementation would need
to check nonzero field elements and minimum radices.

| D | Ceiling fields, $k\ge20$ | Ceiling fields, $k\ge19$ | Compatible fields, $k\ge20$ | Compatible fields, $k\ge19$ |
| ---: | ---: | ---: | ---: | ---: |
| 2 | 1,330 | 1,054,468 | 10 | 22 |
| 3 | 227 | 150,443 | 0 | 0 |
| 5 | 19 | 759 | 0 | 0 |
| 7 | 17 | 747 | 0 | 0 |
| 11 | 16 | 738 | 0 | 0 |
| 13 | 0 | 2 | 0 | 0 |
| 6 | 1,528 | 61,272 | 398 | 1,200 |
| 10 | 1,128 | 48,698 | 270 | 816 |
| 14 | 223 | 763 | 223 | 675 |
| 15, 17, 19, 21 | 0 | 0 | 0 | 0 |
| **Total** | **4,488** | **1,317,890** | **901** | **2,713** |

The [integer replay](gfn_discovery_twist_capacity.py) compares
$A/B'>2^{e/m}$ by taking a positive integer power j and
bracketing the right side between adjacent powers of two using
$\lfloor je/m\rfloor$. It increases j on overlap. Direct
powers agreed in 2,100 short cases, including equality.
Independent logarithms matched 18,889 physical comparisons.
Trial division and the deterministic prime check agreed on all
19 field progressions. The two toy strips populated 96 and 38
counting groups respectively. Every group fit its allowance,
including 60 cases with a prime shared between d and D and 57
with odd D. Two empty-support powers were checked separately.

Run `nice -n 19 python3 -B gfn_discovery_twist_capacity.py`.
On one Apple M4 CPU thread with Python 3.14.6, the replay used
0.23 CPU seconds, 0.24 elapsed seconds and 21,594,112 bytes
peak resident memory. It uses the standard library and local
arithmetic helpers only.

### Scope

The obstruction applies to strict field-word savings in this
height strip, native field cap, maximum field count and first
smooth-twist guard. It leaves open the sharper per-row or
phase bounds, randomized lifts, different field sizes,
$k<19$, other transform weights and layouts with equal or
greater volume but fewer operations. A bank passing the
relaxation would still need a carry, an order certificate,
verified candidate yield, screening and end-to-end timing
including independent verification. No campaign price changes
follow from these counts.
