# How much information must cross a paired carry boundary?

## Protocol before the sparse family replay · December 24, 2026

In the [connected square](gfn_family_local512_native.md), the
second dense calculation survived a wrong partner on all seven
transfers at once. Test whether a fixed-width local message can
discard those transfers for all valid input squares. Use the
same eleven fields, $C=484S$, both multipliers, fixed draws and
two local post-transform coefficients. Construct independently
selectable predecessor and slope contributions from actual
bounded digit polynomials. Require the full coefficient guard
and an injective count above $2^{160}$ for distinct emitted pairs.
Test separately whether a lossless encoding of the existing
intermediate values can fit into six 32-bit words.

Check a physical polynomial with an independent integer product.
Replay the corner cases, signed inputs and extreme draws on
the compiled host carry, with algebraic controls for crossed
positions and corrupted transfers. Apply the conclusions only
to local fixed-width messages. A side channel, access to earlier
inputs, a different output representation or special promises
about reached states change the question. Charge no elapsed
savings from this bound.

Strengthen the test before execution. Place the cut at the
first physical strip edge, after column 103. Hold the entire
input parity map fixed. Force both columns 104 and 105 of the
inverse to vanish across all 512 rows. Allow the recipient to
see both zero columns. Count the information in the variable
row's message when other rows cannot send information about
it. Check a separately damaged support against those two
zeros. Include the minimum multiplier and radix bounds from
the current five-variable family.

Use the stronger stride-512 construction with 1,000 pairs
in each independent group, keeping all of columns 104 through
207 fixed in the original input and zero in the inverse.
Require the same thresholds with the entire receiving strip
available. Evaluate the physical square via exact integer
polynomial products split by degree modulo 512.

The first strip passed. Replicate at columns 416 through 519,
stride 256, left offset 143 and 2,000 pairs per group. Require
the original input there to be entirely zero as well. Check an
explicit reconstruction of both ordinary output digits in six
words on these zero strips. Test replacing both incoming values
by zero in the compiled carry.

## Result

The current exact carry state needs **seven 32-bit words** in
the worst case. On the zero strips below, **six words suffice
and five fail** for the two ordinary output digits alone. These
are fixed-width bounds on all guarded squares at the specified
local interface. They apply even with a fixed parity map and
the whole receiving strip available after inversion.

The [integer replay](gfn_family_local512_carry.py) evaluated 14
full squares and four damaged supports. The [compiled carry](gfn_family_local512_carry.cpp)
agreed with the independent integer calculation on 1,924
five-position cases at the physical $d=484$ plan. Replacing
the incoming state by zeros changed the output pair in 1,912.
The twelve zero controls cover the two strips, two multipliers
and three draws. These counts describe the constructed tests.

### What cancels

Use the [current parity convention](gfn_discovery_parity_grid.md#arithmetic-and-restart-checks).
Write $X_i=r_i+Sb_i$ for a coefficient of a negacyclic
square, $C=dS$, $Q=ST$, and $a\in\{1,3\}$. The first five
fields fix $r_i$. The remaining six send $b_i$ in scaled
residues with one parity tag. The projection sends $h_i$.
Away from wrap, put $H_i=ab_i+h_i$. The emitted digit is

$$
e_i=a(dr_i+b_{i-1})-Ch_i+h_{i-1}
   =adX_i-CH_i+H_{i-1}.
$$

In the [second dense control](gfn_discovery_parity_dense.py)
the small coefficient bound gives $r_i=X_i+m_iS$ and
$h_i=3m_i$. Hence $b_i=-m_i$ and $H_i=0$. The same small
error bound on the predecessor holds when substituting another
bounded $m_j$. Replacing both incoming parts together can then
leave every output residue intact. Corrupting only the last
shuffle breaks this cancellation.

### Constructing independent incoming values

Take $n=2^{21}$, $344\le d\le662$ even, $C$ in the current
radix strip, and $ST\ge5450C^2$. Write $k=d/2-1$.
Let $D$ be the largest even integer strictly below $C/2$.
Use these two geometries. The receiving strip contains 104
consecutive columns in each of 512 rows of pitch 4,096.

| Pairs $L$ | Stride $s$ | Offset $t$ | First receiving column $f$ | Square support modulo $s$ |
| ---: | ---: | ---: | ---: | --- |
| 1,000 | 512 | 104 | 104 | 102, 103, 208, 253, 358, 359, 464, 508, 510 |
| 2,000 | 256 | 143 | 416 | 30, 31, 32, 158, 159 |

Let $m=255\cdot4096+f-1$, $A_j=sj+t$ and $B_j=A_j+s/2$.
For $0\le j<L$, set input digits at $A_j$ and $B_j$ to
$kS$, at $m-A_j$ to $v_j$, and at $m-1-B_j$ to $u_j$.
Use $S$ at $A_L$ and $w$ at $m-A_L$. All other digits are
zero. Choose the $v_j,u_j$ even in $[-D,D]$ and $w$ even in
$[0,2k-2]$. The complete old parity map is fixed. In the first
geometry all original digits in the receiving strip are fixed.
In the second they are zero.

Every digit has magnitude below $C/2$, and each coefficient is
bounded by $(4L+2)C^2/4<.995ST$. Twice the largest input degree
is less than $n$. The sums of two left indices lie below $m-2$
and the sums of two right indices lie above $m+2$. Adding the
support residues gives the table and avoids every receiving
column. All eleven physical inverse words there are uniquely
zero since their signed magnitudes are strictly below their
field moduli. Only the intended mixed pairs can hit $m-1,m$.
Writing $U=\sum u_j$ and $V=\sum v_j$ gives

$$
(X_{m-2},X_{m-1},X_m,X_{m+1},X_{m+2})
=(0,2SkU,2S(kV+w),0,0).
$$

Every one of these has $r_i=0$ since the first five residues
vanish. The sum $V$ ranges over all even integers from $-LD$
to $LD$. Thus $b_m=2(kV+w)$ runs through $B=k(LD+1)$ consecutive
multiples of four. Their spread is less than $4B<T$ since
$T\ge5450dC$. Distinct values remain distinct modulo $T$.

Independently choose any integer $h$ with $|h|\le a(kL-1)$.
Take $U$ to be the nearest even integer to $hC/(2ak)$. It
fits because $C/(2k)>2L+1$. Then $|2akU/C-h|\le2ak/C$.
With the fixed draw $32772/65536$ and the
[projection error](gfn_discovery_parity_check.py) below $4/65536$,
the floor returns exactly $h_m=h$. The second receiving
projection has zero input and returns $h_{m+2}=0$.

### Counting distinguishable states

Losslessly recovering the six residues of $b_m$ and the slope
requires at least $B(2a(kL-1)+1)$ different messages. For the
output question, the receiver sees fixed data and must produce

$$
e_{m+1}+Ce_{m+2}=a b_m+h_m.
$$

Already $h=0,\ldots,4a-1$ gives $4aB$ distinct values. The
two ordinary digits are distinguishable by their scaled field
outputs because $ST>2C$. These base-two logarithms use
$D=C/2-2$ as a conservative lower bound at the smallest radix
and its exact value on the $d=484$ control. Both counts increase
with $k,D$.

| Geometry and parameters | Joint state, ×1 / ×3 | Output, ×1 / ×3 |
| --- | ---: | ---: |
| 1,000 at lower bounds | 193.169 / 194.754 | 176.786 / 178.370 |
| 1,000 on control | 194.308 / 195.893 | 177.430 / 179.014 |
| 2,000 at lower bounds | 195.169 / 196.754 | 177.786 / 179.370 |
| 2,000 on control | 196.308 / 197.893 | 178.430 / 180.014 |

The joint counts exceed $2^{192}$ and the output counts exceed
$2^{160}$. Conversely, for a zero receiving strip the second
digit equals $h_{m+1}$ with magnitude at most 10,800,829. All
subsequent digits in that row of the strip vanish. A mixed
radix code for the two digits fits because
$(2C+1)(2\cdot10{,}800{,}829+1)<2^{192}$.
This proves the six-word result on the zero strip. A general
nonzero recipient still needs a way to compute its projection.

These bounds concern one variable edge, counting all information
supplied about it. There is no factor of 512 from the other rows.
The actual two-column kernel rereads its halo, which supplies
information about earlier coefficients. The bound also permits
a different representation, access to remote data, variable
message lengths and trajectory-specific algorithms. Only the
fixed-width local shortcut has been eliminated.

### Replay and cost

Run the following in the [pinned host environment](gfn_direct_sass.md#reproduction)
with Clang and Python FLINT.

~~~sh
nice -n 19 python -B gfn_family_local512_carry.py
~~~

The polynomial check groups powers by residue modulo the stride
and multiplies exact integer polynomials in the remaining
variable. Moving the last right position by one introduced a
nonzero receiving coefficient in all four damaged cases. The
compiled tests use the generated carry header, signed inverse
representatives, extremal and random draws and both multipliers.
The final M4 run took 3.11 CPU / 3.66 wall seconds with
116,768,768 bytes peak RSS. Zero GPU time or discovery credit.
