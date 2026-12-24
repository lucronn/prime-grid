# Resetting a ternary block inside its 17 fields

## Protocol before the connected check · December 23, 2026

The [five-field exit](gfn_discovery_trit_coset.md) divides each
cube by S. Test the same division on a product. Start a second
trajectory at S and apply $m$ ordinary trits with multiplier one.
Its expected residue is $S^{(3^m+1)/2}$. A product followed by
division by S should apply the desired $S^{(3^m-1)/2}$ correction.
This could keep the entire mixed phase in one field layout.

* Use both published arithmetic inputs, the same 12/5 partition,
  seed 20261223221, and lengths 2, 8, 16 and 32. Check every
  three-trit word, at least two consecutive resets using the same
  cached value and an additional block size. Compare exact modular
  powers, both carry schedules and a direct product. Force errors
  in the correction exponent and in the scale of the T inputs.
* Check each available physical terminal width and both signs of
  its root. Interpolate products back from a short ring, accounting
  for the last trit's multiplier, the cached operand's scale and
  the reset output scale. Verify the deterministic product envelope
  separately from the probabilistic cube assumption.
* Compare preparation work against the binary construction on both
  archived exponents. Keep the existing two-binary-step charge for
  each product. Price 8,192 and 16,384 trits per block on the mixed
  phase, with the existing quota and worst-width assumptions. Include
  one-time preparation of a transformed cache as a separate cost
  and quantify storage. Treat all source prices as conditional.
* Use one low-priority CPU thread and the public arithmetic fixtures.
  Avoid device work and new candidate outcomes.

## Result

The reset works as **one product in the same 17 fields**.
Starting the cache at S supplies exactly the extra factor
consumed by the product's ordinary carry. At 8,192 trits the
new setup saves 12,912 binary-step equivalents per job under
the published price assumptions. At 16,384 trits the tightest
mixed-phase allowance rises to 9.427 binary steps per block,
including the cost of applying each reset.

[Integer and terminal replay](gfn_discovery_trit_reset.py)
· [Carry contract](gfn_discovery_trit_coset.md)
· [Original block correction](gfn_discovery_trits.md#exact-power-and-block-correction)

## One extra S in the cache

Use $P=B^n+1$, $n=2^{21}$, $J^n=-1$, $H=B-J$.
Let S be the product of the twelve input primes and T the
product of the other five. The same field inverses are required
as in the carry contract. The old unscaled reference update on
residues is $v\mapsto 3^t v^3$, $t=0,1,2$. Starting from the
same residue, the native update divides the result by S each
time. After $m$ trits the reference is $C_m$ times the native
value, where

$$
C_m=S^{(3^m-1)/2}\pmod P.
$$

Prepare $Y_0=S$ and use the same cube with multiplier one for
$m$ steps. The exponent of S satisfies $b_0=1$ and
$b_{j+1}=3b_j-1$. Thus

$$
Y_m=S^{(3^m+1)/2}=S C_m\pmod P.
$$

At every block end form the negacyclic product $c=xY_m$.
Run the existing carry with $a=1$. Its defining equation is
$S e(B)=c(B)\bmod P$, so $e(B)=x(B) C_m\bmod P$. The next
block starts at the unscaled reference residue with last
multiplier one. The leading binary prefix can absorb the partial
block. Only the mixed phase uses ternary arithmetic.

The twelve seed factors are each below $2^{31}$, giving
$S<2^{372}$. Since the grid has $B>2^{157}$, we have
$S<B^3/4$. A centered encoding uses at most three digits.
Its first cube has magnitude at most
$9B^3$ per coefficient by counting pairs of digit positions.
The reset itself satisfies $|c_i|\le n B^2$ deterministically
because both operands have digits of magnitude at most B.
Both bounds fit the existing $7.5nB^3$ envelope. The carry proof
uses only the raw bound and the field identities, so the product
also produces the correct midpoint recoding.

Subsequent cubes still require the
[envelope assumptions](gfn_discovery_trit_envelope.md). The
exact cache and main residues are fixed before the draws. Even
if an encoding of the cache depends on earlier draws, its
residue before a first loss is fixed. For each new segment
supply valid initial recoding and the required independent
coordinate draws, keeping the reuse limit of $n+683$ states.
At maximum block count the setup, block cubes and resets total
208,692,095 or 208,679,359 updates respectively. Both fit the
capacity of 100 such segments. Boundary recoding, checkpoint
work and independent confirmation still need pricing.

## Product in a terminal

Write $D=2,4,8$ for a supported terminal width, $M=n/D$,
$X^D=\beta$ and $R=2^{32}$. The cached multiplier can include
the division by H. This removes the need to perform prefix
division on each product. The formulas below include the
factor $M$ from an unnormalized inverse transform. A product
has one Montgomery finish, dividing by R.

For an S field $q=s_i$ set $S_i=S/q$. Write
$D_\delta f(X)=f(\delta X)$. Use $\delta=B$ in the seven
nonrotation fields and $\delta=1$ in the five rotation fields.
The stored operands are $\sigma D_\delta x$ and
$\sigma D_\delta Y_m$, where $\sigma=1$ except for an optional
fixed rotation scale. Multiplication in these coordinates uses
the twist $\beta/\delta^D$. Prepare the second operand once
per terminal as

$$
K=\frac{R}{M S_i \sigma^2 (B^D-\beta)}
    \left(\sigma D_\delta Y_m\right)
    D_\delta\left(\sum_{j=0}^{D-1} B^{D-1-j} X^j\right).
$$

Multiplying the geometric sum by $B-X$ gives $B^D-\beta$.
This denominator is invertible since $B^n+1$ is a unit in the
field. The formula covers $B=0\bmod q$ as well. Multiply the
live operand by K and undo $\delta^i$ in the final weights at
slot i. The inverse returns $H^{-1}c/S_i\bmod s_i$.

For $q=q_j$ in T write $T_j=T/q$. If the last trit used
$a_0=1,3,9$, the stored values are $x/(a_0 T_j)$ and $Y_m/T_j$.
Cache

$$
K=\frac{R^2 T_j}{M S}\frac{Y_m}{T_j}.
$$

Use twist $\beta$ and put $a_0$ in the final inverse scale.
After multiplication, Montgomery reduction and the inverse
transform, the result is $R c/(S T_j)\bmod q_j$. Thus one cache
serves all three possible incoming scales. The carry then emits
$e/T_j$ because its own multiplier is one.

With centered terminal inputs and centered straight and wrapped
cache words, each raw dot is bounded by
$D\lfloor q/2\rfloor^2<2^{63}$. A single 32-bit word per field
and coordinate costs 136 MiB. Storing both wrap choices costs
at most 272 MiB per active job. These figures cover the added
cache only. Physical transform orientation, loads, centering,
register pressure and the actual cost of staging the final
scales require a matched implementation.

## Checks and prices

The two carry schedules processed 160 preparation cubes, 1,520
main cubes and 464 resets. All 31,088 coefficients and 373,056
S output checks passed. Each short chain reused one cache across
all 27 three-trit words, then another across two seven-trit
blocks. Direct powers caught omitted resets and caches missing
the extra S. The production block lengths were checked separately
by scalar modular recurrence on the length-two ring.

Both root signs passed in 254 physical cases. Interpolation of
actual reset operands over four roots agreed with direct products
in 127 cases covering 2,664 field outputs. The checks include
missing incoming and cached T scale factors. The field tests
check congruences separately from the connected carry replay.

The [published quota model](gfn_discovery_trit_coset.md#what-the-grid-guarantees)
places each fully charged trit below $\log_2(3)$ binary steps
even before applying the quota credit. Charge the cache setup
$\lceil m\log_2(3)\rceil$ binary steps, reserve two more once
for preparing its field transforms and keep the previous charge
of two per reset product. These last two charges are assumptions
to validate on device. At $m=8192$ this replaces 12,983 squares
and 6,458 products by 12,985 binary equivalents plus two.
Including their respective binary prefixes and all resets, the
full-power overheads on 484 and 538 change from 87,406 and
78,651 to 74,494 and 65,739.

For the mixed phase reserve three further binary steps for the
prefix length comparison. Use the original quota credit
$1{,}606{,}193/1{,}582{,}313$ only on the main cubes. The
replay checks the same price crossings and worst rotation
widths. The smallest allowance on both rows is at $w=12/11$.

| Trit block length | Full block range | Overhead ceiling | Remaining steps per job | Per block |
| ---: | ---: | ---: | ---: | ---: |
| 8,192 | 24,131–25,471 | 63,932 | 107,570.94 | 4.223 |
| 16,384 | 12,065–12,735 | 51,444 | 120,051.83 | 9.427 |

This is a conditional allowance for all unpriced work. The
$93{,}490.705158$ T4-year campaign reference still applies.

## Additional check after the replay

A stationary encoding $x=\lambda v$ with the original trit
multipliers would require $\lambda^2=S$. Both public fixtures
have Jacobi symbol $(S/P)=-1$. By quadratic reciprocity, since
$P\equiv1\bmod4$, evaluate $(P/q)$ at each prime q in S. The
five primes dividing B give $+1$. The other seven give three
negative signs on 484 and one on 538. Even a fixed signed
rotation cannot repair the square class, since
$(\pm B/P)=1$ by reciprocity and $P\equiv1\bmod8$.

For a periodic scale with the original update, put
$L=3^m-1$. Returning to the same unit scale requires
$\lambda^L=S^{L/2}$. Some prime divisor of P has S nonsquare.
At that divisor, B has order exactly $2n=2^{22}$. In a cyclic
group whose order is divisible by $2^{22}$, the exponent of
the right side in any generator has two-adic valuation
$v_2(L)-1$, while that of the left is divisible by $2^{v_2(L)}$
whenever $v_2(L)\le22$. Hence the equation fails at both
tested block lengths, with valuations 15 and 16. This argument
concerns those two fixtures with unchanged multipliers.

## Reproduction

Use the same Python 3.12 environment as the five-field replay.

~~~sh
nice -n 19 python -B gfn_discovery_trit_reset.py
~~~

One low-priority Apple M4 thread used 5.13 CPU seconds and
5.32 wall seconds with 78,348,288 bytes peak resident memory.
The initial development run was separate. The check used no
accelerator or new candidate labels.
