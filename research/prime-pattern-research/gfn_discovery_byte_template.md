# Can the carry make the low byte predictable?

## Protocol before replay · December 23, 2026

The [quarter repair](gfn_discovery_interval_repair.md) needs a
negacyclic square modulo 512. Try writing the input as a known
template plus exceptions. Grant free template generation, its square,
all mixed products and selection of the best signed representation.
Test two necessary counts for literal sparse enumeration.

* For every exception modulo 256 count the unordered pair sites, even
  when contributions later vanish. Separately count exceptions modulo
  16. Every pair of distinct nibble exceptions contributes a nonzero
  term before aggregation modulo 512. Charge either 32 scalar pairs
  or 128 packed byte products per warp instruction against 2,578,432
  saved visits. Bound the excess price or remaining room.
* At $d=484$ use the exact mixed exponent immediately after 24 steps,
  before the unreduced power reaches full size. Stream the ordinary
  digits through the existing balanced division routine. Check the
  prefix independently and verify the digit reduction by a small
  modular evaluation. Avoid generating the first timed full power.
  Test every adaptive period through 256 and the additional powers
  of two through 4,096, with arbitrary bytes at the chosen phases.
  Include polynomial sequences when their periods qualify.
* For the actual prefix, allow arbitrary carries under the original
  signed digit bound, then remove the digit bound and use only the
  original square guard. Test whether four consecutive byte matches
  force the incoming carry byte. Price large carries at magnitude 32.
  Exhaust small signed examples and deliberately change the carry
  sign and the window length.
* For arbitrary short template menus and arbitrary exception sites
  also bound coverage under uniform true residues, with all signed
  representatives permitted by the guard. For ideal fresh redraws
  at the first timed residue use the [archived energy argument](gfn_discovery_sparse_trigger.md)
  and a menu of up to $2^{65536}$ templates. Distinguish a freely
  selected representative from the existing midpoint emission.
* Use an exact short-ring tag oracle including dense high nibble
  changes. Reject a wrong wrap or omitted mixed product. One
  low-priority CPU thread, no candidate labels or device work.
  No campaign credit for an instruction count.

## Result

On the actual $d=484$ mixed input after 24 updates, **at least
148,481 low nibbles must differ** from any template in the tested
period family, even choosing the signed digits and the template
together. The existing digit bound is $|x_i|\le C$. Every one of
the 11,023,377,921 unordered pairs of those differences gives a
nonzero contribution modulo 512 before terms are combined. Even
at 128 products per warp visit this needs 86,120,141 visits,
**33.40 times** the gross saving from the missing quarter.

Removing the digit bound and requiring only the raw square guard
still forces at least **33,988 byte differences**. Literal enumeration
of all these pairs at 128 products per visit costs 4,512,571 visits,
1.75 times the saving. Products of two byte differences divisible
by 16 can disappear off the diagonal, so this second count allows
further pruning.

Both deterministic statements use the actual prefix before the
timed portion. They concern one scaled true value. Separate bounds
below address ideal fresh redraws at the first timed input and
uniform true residues. The fixed pilot stream, the fraction of
later witnesses admitting a cheap representation and the cost of
more general convolution algorithms remain open.

## What a sparse square can omit

Let $n=2^{21}$, $C=dS$, $M=C^n+1$, $J=X$ acting by signed shift
and $H=C-J$. All products below use $X^n=-1$. Only $x\bmod256$ is
needed for $x^2\bmod512$, by the [low-bit identity](gfn_discovery_parity_lift.md#getting-nine-or-ten-output-bits).
For template t write $x=t+\delta=t+e+16u$ where $0\le e_i<16$.
Then
$$
 x^2=t^2+2t\delta+e^2+32eu+256\sum_{j=0}^{n-1}(u_j\bmod2)X^{2j}
 \pmod{512}.
$$
The last term uses only the two opposite parities at each even row.
If $e=0$ this genuinely eliminates the expensive correction square.
For every two sites with $e_i,e_j\ne0$, their exponents of 2 are
both at most 3. The off-diagonal contribution $2e_i e_j$ and each
diagonal $e_i^2$ survive modulo 512. This is also true for the
corresponding terms of $\delta^2$.

Give away all work except the unordered pair sites of $e^2$ or,
for the literal byte list, $\delta^2$. With $B=2,578,432$ visits
and w pair products per visit, the largest affordable support
satisfies $s(s+1)\le2wB$. The limits are 12,845 at $w=32$ and
25,691 at $w=128$. The latter grants four byte products per lane
and ignores the arrangement of terms into output rows. For the
nibble count above, breaking even would require at least 4,276
pair products per warp visit. Summing, cancellation, fixed low
precision and sharing work across products can change the price
of a different algorithm.

## A deterministic obstruction in the true mixed prefix

The [schedule](gfn_discovery_parity_schedule.py) gives $E=22,939,210$
after 24 updates. Write $3^E=dQ+1$. An exact representative of
$3^E/d\bmod M$ consists of the ordinary low radix digits y of Q,
zeros and $-S$ at position $n-1$. Indeed $dQ-C^n$ is congruent
to $3^E$. The [replay](gfn_discovery_byte_template.py) streamed
$L=229,314$ low digits, all in $[3,C-3]$. Evaluating the quotient
modulo $2^{61}-1$ gave 426,448,386,586,783,963, and the resulting
power matched independent modular exponentiation.

Every other integral representation has $x=y-Hh$ for an integer
vector h by evaluation at C. For the signed digit bound,
$(C-1)\|h\|_\infty\le2C$ gives $\|h\|_\infty\le2$. On the L
ordinary positions, $h_i\le-1$ would give $x_i>C$, and $h_i\ge2$
would give $x_i<-C$. Thus $h_i$ is zero or one. For $1\le i<L$,
$$
 x_i\bmod16\in y_i+\{0,1,-C,1-C\}\bmod16 .
$$
For each period P, count the largest number of hits of a single
nibble at each phase separately. Add these maxima and subtract
from $L-1$. This even grants neighboring carry choices that need
not be mutually consistent.

Now grant arbitrary digits satisfying
$\|x^2\|_\infty\le ST$, relaxing the original $.995ST$.
The [energy bound](gfn_discovery_plane_capacity.md#a-required-input-after-28-warmup-steps)
gives $\|x\|_2^2\le G=\lfloor\sqrt n\,ST\rfloor$, hence
$\|h\|_\infty\le(\sqrt G+C)/(C-1)<3126$.
A carry of magnitude at least 32 forces
$|x_i|\ge31C-3125$ at that site. At most
$\lfloor G/(31C-3125)^2\rfloor=10,160$ carries can be so large.

At this radix $C=228\bmod256$ and $C^4=0\bmod256$. Whenever
four consecutive bytes agree with t, the telescoping recurrence
forces
$$
 h_{i-1}\equiv\sum_{j=0}^3 C^j(t_{i+j}-y_{i+j})\pmod{256}.
$$
Use all $1\le i\le L-4$. The weighted template sum is P-periodic.
At each phase permit an independent center and maximize the number
of weighted y sums within circular distance 31 of it. If the total
number of hits is A, at least $L-4-A-10160$ windows must contain
an exception. Each exception covers at most four windows.

| Allowed periods | Nibble exceptions under digit bound | Byte exceptions under guard alone |
| --- | ---: | ---: |
| 1 | 171,752 | 40,575 |
| 1 through 16 | 170,460 | 40,213 |
| 1 through 256 | 166,026 | 38,976 |
| Above and 512 | 163,703 | 38,311 |
| Above and 1,024 | 160,378 | 37,325 |
| Above and 2,048 | 155,441 | 35,913 |
| Above and 4,096 | 148,481 | 33,988 |

The choices include arbitrary phase shifts and all integer-coefficient
polynomials modulo 256, which repeat after 256 indices. Integer-valued
polynomials through degree 31 also qualify. Their integer Newton
coefficients multiply $\binom{i}{j}$, and Vandermonde's identity
gives period 4,096 since $256\mid\binom{4096}{k}$ for $1\le k\le31$.

## Coverage of more general recipes

Allow a menu of up to $2^{65536}$ arbitrary templates, then choose
the best one and any s positions after seeing the input. This
covers the whole period family together. The position cost is
$D=\lceil\log_2\binom ns\rceil$. A smaller support can be extended
to an s-set.

For **uniform true residues**, fix the menu before drawing the
residue. Each integer vector represents one value, so we can
count all aliases. At b bits of agreement, the digit box allows
at most $(2C+2^b)^n 2^{-b(n-s)}$ vectors for a specified template
and s-set. The first factor is less than $2^{n+1}C^n$.

For the guard alone, center a box of side $2^b$ in each constrained
direction and side one elsewhere on every passing vector.
Their interiors are disjoint for a fixed template and s-set.
Each volume is $2^{b(n-s)}$. Since $ST/C^2=T/(dC)<7901$,
the enlarged Euclidean ball has radius at most
$n^{1/4}\sqrt{ST}+128\sqrt n<3384C$.
Its volume is less than
$(2\pi e\cdot3384^2/n)^{n/2} C^n<94^{n/2}C^n$ by the
factorial bound. The replay rounds the ball excess up to
6,873,088 bits. Subtract either excess and $65536+D$ from
$b(n-s)$ to obtain the bits in the table.

For **clean midpoint emissions** at the first timed residue, the
[energy and rounding bound](gfn_discovery_sparse_trigger.md#first-timed-energy-and-uniform-comparison)
gives probability below $2^{-698819}$ for any one binary rounding
vector v. The menu may now depend on the true residue before
the independent draws. Since $C$ is even, $x=b_0-Hv$ for fixed
$b_0$ gives $x=b_0+Jv\bmod2$. Outside the s exceptions even
parity alone fixes all but s of the rounding bits. The probability
bound thus costs just $65536+D+s$ bits. One pinned midpoint can
cost one additional bit. This estimate concerns the actual
emission law under ideal independent draws. A later re-encoding
chosen freely from all aliases requires the other arguments.

Each entry gives B for coverage below $2^{-B}$ after the menu
and location costs.

| Allowed exceptions | First timed redraw | Uniform, signed nibble | Uniform, guarded nibble | Uniform, signed byte | Uniform, guarded byte |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 12,845 | 507,546 | 6,061,647 | 1,285,712 | 14,398,875 | 9,622,940 |
| 25,691 | 407,600 | 5,923,163 | 1,147,228 | 14,209,007 | 9,433,072 |

## Reproduction

The short checks exercised 26,244 carry windows. Using the wrong
sign or dropping the fourth term each broke 17,496. All 416 tag
coefficients matched independent signed squares. Changing the mixed
wrap, omitting the mixed products and dropping the high diagonal
changed 378, 411 and 101 respectively. Direct counts on small
periods also matched both histogram implementations.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_discovery_byte_template.py
~~~

The complete replay took 2.28 CPU / 2.32 elapsed seconds with
164,741,120 peak resident bytes on one low-priority Apple M4
thread. An earlier short control stopped on an endpoint indexing
error, corrected before the physical prefix calculation.
