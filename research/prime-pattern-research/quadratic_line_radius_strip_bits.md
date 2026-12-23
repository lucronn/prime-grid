# Locating one mark with small binary projections of screened cubes

## Protocol · 2026-12-18

Use the [screened cube](quadratic_line_radius_strip_cube.md),
including its cofactor, fixed-period sieve, sampling
loss, exterior and composite debits, prime mean bracket
and two proof paths. Replace all five 64-bit answers
by short detection words. At any nonzero binary reply
restrict to its contributing positions and descend
by parity. A hit on a support of size three or more
is useful. Count all known sieve work and each new
measurement, including descent.

* At \(k=9,10,11,12\) test primitive period-seven
  tags in each array separately and compare with four
  arrays. Count every equal-tag pair by its actual
  cube-vertex type. Require coverage over the whole
  density interval including the high endpoint.
* Mix the five independent responses into six bits.
  Use independent nonzero field multipliers embedded
  on bit masks 47, 31, 31, 31 and 15. Query bits from
  low to high until the first one and descend by
  rank within that support. Predict \(k=11\) reaches
  half odds within 26 binary replies. Compare all
  five masks 31 and all five masks 63. Bound both
  raw taps and binary subset work.
* Verify field periods 7, 15, 31 and 63, equal-color
  counts on short dyadic cubes and all five-array
  patterns of active words over small overlapping
  subspaces. Compare the character calculation with
  exact XOR convolution. Require examples where a
  repeated tag misses a pair, two different arrays
  cancel, and a support larger than two yields a
  correct location. At \(X=2^{11},2^{13},L=1\),
  \(P=7\cdot17,H=11\) draw 128 five-array groups
  per height using seed 61207, width eight and four
  vertices. Use fresh local rejection at every
  prime. Compare signed positive-point counts,
  weighted projections, zero paths and extracted
  marks. No production powers or fresh training,
  one low-priority thread.

### Refinement after the first comparison

Keep the five independent words. Try four low bits
of period 15 in every group, then independent random
affine parities on the index bits with group masks
\((5,3,2,1,1)\) listed by group. Compare a 25-bit
version using only three low bits of period seven.
Test all affine rows of three-bit indices against
their one- and two-position character formulas and
the coefficient of a square-zero variable in the
mask. Count all randomness and adaptive support sizes.

## Stopping on any odd set

Use independent [screened cube words](quadratic_line_radius_strip_cube.md)
of length \(n=2^{20}\) and \(m=2^k\) low vertices.
Keep the additional split-prime sieve through \(2^{26}\),
with every selected slot clear. Allow one binary answer
to be the parity of a specified subset across any of
the five arrays. On the first one, query the parity
of the first \(\lfloor s/2\rfloor\) selected indices
in the current list of length \(s\). Retain that part
on one and its complement on zero. This preserves
odd support and finds a mark, even when more than two
were present. For response \(j\) starting at one,
a support cap \(s_j\le 2^{b-j}\) gives at most
\(b\) replies including descent.

Each query here is a mathematical sum. For the tape
\(C(Z)=\sum_{j\bmod Q}c(j)Z^j\) the field response
with weights \(\beta^i\) is the [same coefficient](quadratic_line_radius_strip_cube.md)
with \(\beta\) in place of \(\alpha\). Multiply
by a known scalar and project to the desired binary
coordinate. To restrict to an index interval, partition
it into dyadic intervals, fix the corresponding high
directions and retain the product over the low directions.
Order selected indices by array and then by original
slot. An interval in the selected list is the restriction
of a raw interval to that row, so these formulas also
apply in descent. All products require actual acquisition
of the indicated coefficient.

Replace the true flags by the binary theta markers
only after computing the success bound. A union bound
over all original positions charges **any** composite
mark and exterior prime, covering all later adaptive
choices simultaneously. For \(r\) arrays subtract
\(rn(.0004/2^{23}+2^{-45})/[s_-(1-Z_*)]\) and
the original sampler failure bound. The extra random
draw used in mixing costs an additional \(2^{-100}\)
in probability. Check the recovered core label by the
deterministic base-two quarter power and independent
replay. The underlying lower prime fraction is still
assumed to be .87 per \(2^{23}\) positive odd arguments.
All tests below keep the same tilted mean bracket,
the cap \(U=2.75\cdot10^{-6}\) and the same supply
above \(2^{82292756}\) distinct surviving core labels.

## Periodic tags

For \(d=3,4,5,6\) take \(\beta\) the polynomial-basis
variable over the binary field of size \(2^d\) with
low modulus bits 3, 3, 5 and 3 respectively. Each
runs through all \(g=2^d-1\) nonzero elements.
Use its powers as tags and let \(D\) be the event
of a nonzero aggregate on the true flags. If \(K\)
is their number and \(R\) counts marked pairs at
equal tags, then
\[
            [D]\ge K-\binom K2-R .
\]
Check singleton and pair supports directly. For
larger support the right side is nonpositive.

Write \(b(t,g)=g\binom l2+l(t\bmod g)\) with
\(l=\lfloor t/g\rfloor\). This counts equal colors
among \(t\) consecutive powers. Within a vertex
the stride \(m\) is coprime to \(g\), giving the
same counts on \(n/m\) indices. At actual marginal
\(\rho\), put \(J=\rho[\rho+\xi(U-\rho)]\) for
the [distinct-vertex bound](quadratic_line_radius_strip_cube.md).
Define
\[
 \begin{aligned}
 B &= \binom n2 J+m\binom{n/m}2(U\rho-J),\\
 C_g &= b(n,g)J+m\,b(n/m,g)(U\rho-J),\\
 h_g &= n\rho-B-C_g .
 \end{aligned}
\]
The first two terms bound \(\mathbb E\binom K2\)
and \(\mathbb E R\) from above. Thus
\(\Pr(D)\ge h_g\). Each \(h_g\) is concave,
so its smaller endpoint works over the full
allowed interval. At \(k=11\), \(h_7\) at the
two ends is .12976999 and .38301451. For \(g=15\)
the corresponding values are .13053776 and .43629223.

For separate period-seven words, stop on the first
nonzero one and use any active binary coordinate.
The floor before charges is \(1-(1-h_7)^r\).
Five such words use at most 15 initial bits and
20 further parities. Four at \(k=11\) give only
.426235815746 after charges.

## One binary response shared by several arrays

For each group independently multiply its field
answer by a uniformly chosen nonzero scalar. Embed
its \(d\) binary coordinates into the set bits of
its assigned mask in increasing order. XOR across
arrays. Use masks \((47,31,31,31,15)\) for the
six-bit mixture. The first four rows combine all
groups, the fifth uses groups two through four,
and the sixth uses group one only. Each nonzero
response is now uniform on the nonzero elements
of its coordinate subspace, conditionally on the
original flags. The common scalar for a group is
equivalently a uniform cyclic shift of its tags.

For a binary character \(t\) intersecting a group
mask its expectation is \(1-(g+1)\Pr(D)/g\).
Its absolute value is at most
\(a_g=\max(1/g,1-(g+1)h_g/g)\).
A disjoint character is identically one.
Independence of the groups and the character
expansion of the zero indicator give
\[
     \Pr(\text{all zero})\le
         [60 a_{31}^4a_{15}+(1+a_{31})(1+a_{31}^3)]/64 .
\]
The first 60 characters touch a low coordinate.
The other four choose any subset of the high two.
The replay also uses five identical masks 31 or 63.
These are probabilities before the original debits.

For one active bit in a group the row contains
at most \((g+1)\lfloor n/g\rfloor/2+
\min(n\bmod g,(g+1)/2)\) positions. Thus the
six rows of the mixed plan have maximum populations
2,724,045 four times, then 1,623,603 and 541,201.
Stopping on the first one takes at most 26 bits
including descent. A full six-bit answer obtained
in one call would charge all six even on an early
one. The 26-bit bound is for sequential single-bit
queries.

## Affine rows as the final three questions

A prime-researcher supplied this stronger alternative.
Use the same \(d=4\) low rows for all five groups.
Append three binary rows with incidence masks by group
\((5,3,2,1,1)\) in the extra coordinates. On each
active group-row independently select positions
satisfying \(\ell\cdot i+c=1\) with \(\ell\)
a uniform nonzero binary 20-vector and \(c\) a
fair bit. Each set contains exactly half the group.
For the start and shifts of the cube its coefficient
is the \(\epsilon\) part of
\[
 [Z^a] C(Z)(1+c\epsilon)
        \prod_{j=0}^{19}
        [1+(1+\ell_j\epsilon)Z^{-B_j}],\qquad
               \epsilon^2=0 .
\]
The coefficient of each expanded term is
\(1+\epsilon(c+\ell\cdot i)\). The same restriction
to dyadic intervals works during descent. The row
caps are 2,796,205 four times, followed by
2,097,152, 1,048,576 and 524,288. Thus even
the seventh question leaves 19 bits for descent
under the **26-bit** cap.

When a character touches any extra row in a
group, the constant makes its conditional mean
zero for a singleton. At a pair the linear form
on the nonzero difference gives absolute mean
\(1/(n-1)\). Multiplying by other independent
signs costs at most one. For larger supports allow
absolute mean one. Consequently the absolute mean
in that group is at most
\[
                w=1-n\rho+B+B/(n-1)
\]
by \([1\le K\le2]\ge K-\binom K2\).
Use the larger endpoint by convexity. For each
extra character the number \(j\) of touched groups
in binary order is \(0,4,2,5,1,4,3,5\). Averaging
over all low and extra characters now bounds
the zero probability by the average of
\(w^j(1+g a_g^{5-j})/(g+1)\) over this list.
With \(d=3\) the analogous supports fit 25 bits.
All comparisons below include the full loss.

| \(k\) | Separate period 7 | Five masks 31 | Mixed | Five masks 63 | Affine 25 | Affine 26 |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 9 | .49981743 | .49891664 | .49945950 | .50151775 | .49801524 | .50119879 |
| 10 | .50041488 | .49944060 | .49998929 | .50203770 | .49855196 | .50172472 |
| 11 | .50059426 | .49958434 | .50013557 | .50217809 | .49870236 | **.50186818** |
| 12 | .50000812 | .49898590 | .49953633 | .50157027 | .49810894 | .50126243 |

An independent calculation gave .50013557027 for
the mixed scheme and .501868183 for the affine
scheme at \(k=11\). The simpler affine 25-bit
calculation falls short across the tested widths.

## Work and controls

Use a single uniformly reduced block with 128
surplus bits for all scalar shifts and affine choices,
aborting on the last incomplete multiple. The rank
modulus for the 26-bit affine schedule is
\(15^5(2(n-1))^7\), taking 37 bytes. This is in
addition to the [cube generation](quadratic_line_radius_strip_cube.md),
at \(k=11\) under 578,260,316 expected random bytes
and at most 3,240,455,930. The base array has
5,242,880 nominal slots. In binary descent the
additional number of tested memberships after a
positive reply on \(s\) positions is at most \(s-1\),
by induction on the two possible retained lists.
With separate row scans the affine plan therefore
uses at most 15,379,123 visits, including descent.
Computing all row values together at each position
and repeating the needed descent visits uses at most
8,039,084, with the charge for all initial bits when
they are jointly read. Retaining every individual
flag would permit local descent once obtained.

Use 75 reserve days including setup, sampling,
lookup, retries and reconstruction, 1 ms per
nominal slot and two projected T4 paths of
25.722–38.582 days for proof and replay. This
leaves 707,066–792,541 seconds per single-bit
reply on average over 26, including any shared
work. The cost per explicit visit on the separate
row bound is about 1.20–1.34 seconds. A small
number of answers leaves their arithmetic cost
and the core prime fraction unverified.

The [replay](quadratic_line_radius_strip_bits.py)
checked all 256 character entries across the 32
small patterns of active groups. There were 23
patterns permitting cancellation. All 60 balanced
color counts, 14 affine masks and 36 one- or
two-site character identities passed. At the
two signed heights, FLINT agreed with the
quarter-power test at 136 positive labels. Among
256 groups of five small arrays, 116 had zero
mixed result and 140 located a mark, including
13 supports larger than two. This test concerns
the mixed scheme, with the extra affine masks
checked separately. The first and second M4
runs used 1.01 CPU seconds and 1.13 wall seconds
combined with at most 60,243,968 bytes peak RSS.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_bits.py
~~~
