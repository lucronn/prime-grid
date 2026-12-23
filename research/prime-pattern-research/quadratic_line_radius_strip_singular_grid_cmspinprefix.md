# Low signed digits after a fixed central suffix

## Protocol · 2026-12-19

Use the [even palindrome](quadratic_line_radius_strip_singular_grid_cmspinmark.md)
at the signed address \(z=1\bmod4\). In the equivalent tree,
let the first \(r\) signs vary freely and hold a nonempty
suffix fixed. A direct inversion would be possible if the
prefix permuted the next \(r\) address digits. Test this
also after fixing a few low bits of the target. Look for
an exact obstruction using the signed logarithm modulo
eight. The low-bit test concerns the whole prefix before
filtering for primitive content.

The two-bit pilot suggests an exact quadratic phase
with interactions between neighbors. Its complete sum
can vanish when \(r=2\bmod3\). A third-bit pilot suggests
a four-state transfer whose bulk step to power 273 is
a unit scalar modulo nine. Verify the matrix identity,
then check all the remaining third-bit sums over a
full period. Reject an identity on the first error.

Compare the phase to independent even spins for
prefix lengths 3 through 6, then 7 and 8, with every
suffix of lengths 1 through 3. Check that omitting the
distance-two terms changes answers. At production
height \(K=166490646\) test all suffix lengths 1 through
128. Predict that **each** of the four classes after
two low bits has unequal children on the third bit,
including the scheduled residue. Use modular arithmetic
on the transfer, with no full powers or production labels.

### Further prediction after the modular checks

For \(m\ge2\) use several disjoint groups of signs,
each containing \(2m-1\) separated switches. Predict
that the [minor law](quadratic_line_radius_strip_singular_grid_cmfivecut.md)
gives an exact permutation of \(m\) low bits on a
restricted \(m\)-cube in each group. Require three
such permutations to add independently. Test every
setting in each group at \(m=2,3\), then \(4\), and
all simultaneous settings at \(m=2\). Use these to
test whether any fixed nonzero XOR mask on the
whole free prefix can give a constant response
on one prescribed low-bit slice.

## Three low address digits

In the [signed tree](quadratic_line_radius_strip_singular_grid_cmfivebranch.md)
write \(d_i=1-2b_i\) for the signs in time order. These
are the outer-to-inner even signs with first and last
flipped. Write \(z\) for the signed output. Define
\(Y\bmod 2^m\) by \(5^Y=z\bmod 2^{m+2}\). This is a
bijection on the units congruent to one modulo four,
since \(v_2(5^{2^a}-1)=a+2\) by successive squaring.
The zero digit string addresses \(z=1\bmod 2^{m+2}\).

At a fixed suffix of length \(l\ge1\) and prefix
length \(r\ge3\), let \(C\) be the output logarithm
with all free bits zero. Then
\[
 Y-C=\sum_{i=1}^r c_i b_i+
       2\sum_{i=1}^{r-1}b_i b_{i+1}+
       4\sum_{i=1}^{r-2}b_i b_{i+2}\pmod8 .                 \tag{1}
\]
Start all \(c_i\) at five except \(c_2=1\). With suffix
bits \(s_1,s_2,\ldots\), replace the last coefficient by
\[
 c_r=\begin{cases}
 7+2s_1 & l=1,\\
 5+2s_1+4s_2+4[l=2] & l\ge2 .
 \end{cases}
\]
Add four to \(c_{r-1}\) if \(c_r=3\bmod4\). For \(r\ge4\)
the four possible end pairs modulo eight are
\((5,1),(5,5),(1,3),(1,7)\).

Here is a local derivation also useful at higher precision.
At positive height the normalized ratios \(R=u/z,\ S=v/z\)
are odd and \(S=3\bmod8\). The next multiplier of \(z\)
is \(1+2d(S-3R)\). For two positive-height inputs,
the ratio differences have orders at least one and three.
Under \(j\) matching letters these lower bounds increase
to \(j+1,j+3\) by the
[forward recurrence](quadratic_line_radius_strip_singular_grid_cmfivecut.md).
Consequently the logarithmic increment modulo \(2^m\)
depends only on the current and preceding \(m\) bits once
there is a positive-height state before those \(m\) bits.

For \(m=3\), put \(a=b_i,\ b=b_{i-1},\
c=b_{i-2},\ d=b_{i-3}\) in the following increment table.
It follows by substituting the signs in the tree recurrence,
using the eight powers \(1,5,25,29,17,21,9,13\bmod32\).
At \(i=4\) the seed gives the same table as at \(i=5\).
At \(i=5\) either first sign gives that row, which then
applies at every later step by locality.

| Step | Increment modulo eight |
|---|---|
| 1 | \(1+2a\) |
| 2 | \(5+2a+5b+2ab\) |
| 3 | \(3+6a+b+2ab+2c+4ac\) |
| 4 onward | \(7+6a+b+2ab+2c+4ac+4d\) |

Summing and fixing the suffix gives (1).

## An obstruction for every nonempty suffix

Let \(G=\sum_{\mathbf b}i^{Y-C}\). The modulo-four
phase in (1) has polar matrix \(I+A\) over the binary
field, with \(A\) the adjacency matrix of the path.
Indeed translating by a bit vector \(v\) introduces
the linear term \(2\mathbf b^{\rm t}(I+A)v\bmod4\).
In \(|G|^2\) summing first over \(\mathbf b\) kills
every \(v\) outside the kernel. The kernel recurrence
\(v_{j+1}=v_j+v_{j-1}\) with zero endpoints leaves
just zero unless \(r=2\bmod3\). There it also has
the truncated repetition \(110110\ldots11\).
Each pair of ones in this vector contributes zero
modulo four, except that the final pair contributes
two if \(c_r=3\bmod4\). Thus
\[
 |G|^2=
 \begin{cases}
 2^r&r\ne2\bmod3,\\
 2^{r+1}&r=2\bmod3,\ c_r=1\bmod4,\\
 0&r=2\bmod3,\ c_r=3\bmod4 .
 \end{cases}                                                \tag{2}
\]
One bit is exactly balanced since every free sign toggles
it. The last line of (2) is therefore the only possible
permutation case after two bits.

For the third bit let \(\xi\) be a primitive eighth root.
Accumulate the sum of \(\xi^{Y-C}\) in four states,
indexed by the last two bits \(00,01,10,11\), padding
on the left with zeros. Appending a bit of coefficient
\(k\) in (1) acts by
\[
 T_k(a,b,c,d)=(a+c,\ \xi^k(a-c),\ b+d,\ \xi^{k+2}(b-d)).
                                                               \tag{3}
\]
Start at \((1,0,0,0)\), apply \(T_5,T_1\), then
\(r-4\) copies of \(T_5\), and finally the two end
coefficients. The sum of the resulting states is
\(\sum_{j=0}^3 D_j\xi^j\) where \(D_j\) counts occurrences
of residue \(j\) minus those of \(j+4\), relative to \(C\).

The [finite certificate](quadratic_line_radius_strip_singular_grid_cmspinprefix.py)
works modulo nine in the basis \(1,\xi,\xi^2,\xi^3\).
On all four columns it checks
\[
            T_5^{273}=7(\xi-\xi^3)I\pmod9.
\]
The scalar squares to \(-1\bmod9\), hence is invertible.
For \(4\le r\le276,\ r=2\bmod3\) and terminal pair
\((1,3)\) or \((1,7)\), every one of the 182 sums
has a nonzero coefficient modulo nine. Since 273 is
divisible by three, this covers the exceptional line of
(2) at **all** \(r\ge4\). The case \(r=3\) already
fails by (2). Thus **no free outer prefix of length at
least three permutes the corresponding signed address
digits**, whatever the nonempty fixed suffix.

### The actual low target after conditioning

At \(K=166490646\), for every \(1\le l\le128\) and
each of the four terminal pairs, **every** \(D_j\)
is nonzero. The certificate evaluates (3) modulo
\(p=998244353\) at the four primitive eighth roots,
starting by binary powering to \(r=K-128\).
Multiplying each evaluation by \(\xi^{-j}\) and summing
over those roots gives \(4D_j\). The computation checks
\(\xi^4=-1\) and all 2,048 nonzero residues. A nonzero
result modulo this integer suffices. It even covers both
unused terminal pairs at length one.

Translation by \(C\) permutes the pairs of residues
and may swap their children. Hence at each of these
suffixes, within the scheduled \(z=1\bmod16\) slice,
the two possible values modulo 32 have unequal counts.
This rules out a permutation onto the remaining bits
after this conditioning. The conclusion holds for every
residue modulo sixteen congruent to one modulo four.

## A permutation on a restricted set of signs

For general \(m\ge2\) define \(B=4m^2-2m+2\). In
a block of \(B\) prefix bits, number local positions
from one and take centers
\[
             m+2+2mj,\qquad 0\le j\le 2m-2 .
\]
Start the block at all zeros with the following
exceptions. For \(1\le s<m\) put a fixed one at
distance \(s\) to the right of center \(2s-1\)
and a one at center \(2s\). The first switch toggles
center zero. Switch \(s\ge1\) simultaneously sets
center \(2s-1\) to one and center \(2s\) to zero.

By locality the logarithmic change at a flipped center
depends only on its radius-\(m\) neighborhood. Only
the increments from that center through \(m\) steps
later can change. All of them have the required
positive-height predecessor. In the absence of a
marker each upward change would be the same odd
number, since all these centers have a later sign.
Thus switch \(s\ge1\) gives exactly the mixed difference
between its first center and the marker. For two bits at
distance \(s\), the four signed outputs have determinant
of order \(s+2\) by the
[minor law](quadratic_line_radius_strip_singular_grid_cmfivecut.md).
Dividing by the odd off-diagonal product and taking the
logarithm proves that switch \(s\) has order exactly
\(s\). All these switch increments add independently
since distinct centers are \(2m\) apart.

This constructs an **exact permutation on a restricted
\(m\)-cube**. Given the target, set the switches from
low to high, correcting one bit per switch. The choices
of all prefix signs outside this block can be arbitrary.
The price is that only \(2^m\) of the \(2^B\) block
words belong to this construction.

## No fixed XOR pairing on an entire conditioned prefix

Suppose \(r\ge4B+9\). For any nonzero mask \(d\) of
the \(r\) free bits and **any** prescribed class
\(Y=y\bmod 2^m\), the response
\[
           F(b)=Y(b\mathbin{\rm xor}d)-Y(b)\pmod8
\]
is nonconstant on that class. In particular no fixed
mask can exchange the next two children of that class.

To prove it, choose any four consecutive test bits.
Set aside four disjoint blocks of length \(B\) with
gaps of three. The test bits can meet at most one
block, leaving three independent restricted permutations.
Fix the remaining background. By locality the changes
in \(Y\bmod 2^m\) add separately over these three
blocks and the test bits. In \(F\bmod8\) all
distance-two terms of (1) lose their quadratic part
on subtraction. Thus \(F\) is additive between the
same sets of varying bits, since every varying center
is separated from outside its block by at least \(m+1\).

Parametrize each block by its change \(x_i\bmod2^m\)
in \(Y\). If \(F\) is constant on the target, for fixed
test bits there are functions \(f_i\) with
\(\sum f_i(x_i)\) constant when \(\sum x_i\) is fixed.
Adding \(h\) to one coordinate and subtracting it
from a second, with the third free to enforce the
constraint, shows that every \(f_i\) has the same
constant first differences. Thus each has the form
\(\lambda x_i+\text{constant}\bmod8\). Returning
to the test bits and using the three blocks to absorb
their change gives \(F=\lambda Y+\text{constant}\)
on the entire four-bit cube. The slope is even since
the response modulo two is fixed and each free bit
toggles \(Y\bmod2\).

For adjacent test positions \(i,i+1\), the mixed
coefficient of \(F\) in (1) is
\(4(d_i+d_{i+1})\bmod8\). At an interior test bit
the linear coefficient is
\(2(d_{i-1}+d_i+d_{i+1})\bmod4\). Comparing with
\(\lambda Y\), both
\[
         d_i+d_{i+1},\qquad d_{i-1}+d_i+d_{i+1}
\]
must equal \(\lambda/2\bmod2\) wherever defined on
the four bits. Subtracting shows the first and last
bits vanish. The three adjacent equations then force
both interior bits to vanish too. Repeating at every
four-bit window contradicts a nonzero mask.

At \(m=3200\) the bound \(4B+9=163814417\) is below
every production prefix length in the 128-suffix test.
This excludes a fixed translation even when many more
than the first two digits have already been imposed.
The argument permits masks chosen from the suffix
and target. It does not cover changes that depend
on the individual free word.

## Checks and price

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmspinprefix.py
~~~

All 7,056 independent even spins agreed with (1).
Of 84 fixed-suffix cases, 14 were balanced after
two digits and none after three. Dropping the
distance-two terms changed 3,080 outputs. Three
of the 182 periodic sums were zero modulo three
and nonzero modulo nine. All 84 individual block
settings and 64 simultaneous settings passed the
permutation and independence checks. The five
pilots and two replays used **.37 M4 CPU seconds**,
.48 summed wall, peak RSS 19,693,568 bytes.

At \(m=3200\) a single constructed block covers a
fraction \(2^{-40950402}\) of its words. At lag 22 the
full address has \(K-25\) free binary digits. Even a
single such block at that precision would exceed the
whole prefix. No demonstrated full-address saving
follows from the restricted permutation. The tests
concern input words before conditioning on content.
No production candidate, model fit or accelerator was
used. The [24-answer allowance](quadratic_line_radius_strip_singular_grid_cmspinbudget.md)
is still 9.36804–9.74055 T4-days per TF40 answer.
A next test is to look for word-dependent choices
of the paired neighborhoods that can be made
invertibly on most of the actual prefix population.
