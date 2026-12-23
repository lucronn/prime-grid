# Cyclic kernel of an untwisted screened cube

## Protocol · 2026-12-18

Use the [23-reply design](quadratic_line_radius_strip_blocks.md),
with the same six independent groups, 2,048 low vertices and
453 retained high blocks. Study the actual direction law,
including zero and nonunit cofactor strides. Keep both signed
representatives and compare with the identical surviving slices.

* Predict that the eleven low factors remove no additional
  cyclic frequencies from the image of any initial row.
  Determine the common kernel and try to rule out extra roots
  in the first high polynomial by filtering its binary factors
  against the small primes excluded from the period. Check a
  shared prefix identity using at most four high endpoints per
  row. Price all prefix preparation.
* Fix an accepted low cube including its intercept. At uniform
  cofactor stride predict that all 127 nonempty binary row sums
  retain more than half the cofactor shift rank carried by the
  union of their input slices, provided at least one slice has
  a mark. Require failure probability below \(2^{-100}\) at the
  target size. Test actual marker tapes and account separately
  for cubes with no marked slice. A loss of half the rank on a
  nonnegligible fraction of strides would favor compression.
* On signed tapes at exponents 9, 11 and 13, \(L=1\), use prime
  7 for the low CRT digit and cofactors 11, 13 and 15. Enumerate
  cofactor strides and all cofactor starts for four selected
  clean two-bit cubes per height. Check the cyclic kernel by
  direct binary rank and the seven original high row masks by
  coefficient enumeration, including the repeated high periods.
  Compare rank loss to the Fourier root count. Search for
  cancellations beyond the forced kernel. The small orders
  challenge the identities and do not model target-size odds.
  Use one low-priority offline process.

### Additional permutation after the root check

The original first row left a possible degree-103 exception.
Try the same 453 high blocks with the tail between the two copies
of the six half-intervals. Put \(e=(0,85,127,148,158,163,165)\).
Predict that the new seven rows are adjacent differences of
288-block windows at these edges, starting with the window at
zero. Require identical weights for every original binary row
sum and identical worst-case discovery and descent bounds.
Check the first-one decision and use the smaller symmetric
difference on descent. Repeat the rank and signed arithmetic
controls with this permutation. Report the cost of recomputing
each full window independently as well as updating the edges.

## Seven translates of one window

For one group put \(T\) equal to translation by the CRT vector
\((0,b)\) modulo \((P,H)\), where \(b\) is the uniform cofactor
stride. Use \(W=T^{2048}\) and write
\[
 U=\prod_{d=0}^{10}(1+S_d),\qquad
 S_d=A_d T^{2^d}.
\]
Here \(A_d\) translates only the \(P\) digit by the accepted low
direction. All factors commute. A translation acts by sampling
the input at the shifted index. The signed marker is \(c(j)\),
as in the [cube construction](quadratic_line_radius_strip_cube.md).
The following permutation uses exactly the same initial 453
blocks and all 2,048 low vertices per block.

Take \(e=(0,85,127,148,158,163,165)\). Query the window starting
at zero, then successively the differences between neighboring
windows, each of length 288. In binary arithmetic differences
are sums. With \(G_l(w)=1+\cdots+w^{l-1}\), the first polynomial
is \(G_{288}(w)\). For \(0\le i<6\) the next six are
\[
 (w^{e_i}+w^{e_{i+1}})G_{288}(w)
   =w^{e_i}(1+w^{288})G_{e_{i+1}-e_i}(w).
\]
The support of each is the interval \([e_i,e_{i+1})\) together
with its translate by 288. They are disjoint and have lengths
170, 84, 42, 20, 10 and 4. The first window contains the entire
first half of every pair and the 123 extra blocks 165 through
287. Every sum of rows involving the first still selects exactly
288 blocks. The other sums still have the same subset weights.
In fact the seven-bit tags have only been permuted.

Thus the seven initial replies are an invertible first-difference
transform of seven samples of a single function per group
\[
       F=G_{288}(W)\,U c,\qquad F_i=W^{e_i}F .
\]
Take the XOR over the six groups separately for each \(i\).
Alternatively ask for these seven window values in order until
the first one. If a previous window was zero the symmetric
difference with that window is odd, and the ordinary descent
can use its shorter list. The first nonzero index is invariant
under this triangular transform. In particular the 23-reply
cap and [conditional .500529519851 floor](quadratic_line_radius_strip_blocks.md)
are preserved. The new first row has the exact factorization
\[
 G_{288}(w)=(1+w)^{31}(1+w+w^2)^{32}
                         (1+w^3+w^6)^{32}.
\]
This needs five binary and two ternary factors in addition to
the eleven low factors. It uses only the original independent
draws and preserves the common sieve and sampling charges.

## Exact kernel for the actual directions

Use the [aligned period](quadratic_line_radius_strip_repair.md)
\(Q=PH\), with \(P\) the product of split primes from \(2^{20}\)
to \(2^{26}\), \((P,H)=1\), and every prime divisor of \(Q\)
greater than \(2^{20}\). Put \(g=(b,H)\) and \(h=H/g\).
Both \(T\) and \(W\) have order \(h\). There are \(Pg\)
high orbits, each of size \(h\).

Since \(Q\) is odd the cyclic shifts diagonalize over a
splitting field of characteristic two. On a joint eigenvector
write \(\tau\) for the eigenvalue of \(T\) and \(\alpha_d\)
for that of \(A_d\). If any low binomial vanishes then
\(\alpha_d\tau^{2^d}=1\). The two orders divide \(P,H\)
respectively and are coprime, so \(\tau=1\). This is equivalent
to \(W=1\) on the same mode. Every high polynomial under study
has even weight and already vanishes there. Consequently for
every such \(R\)
\[
 \ker(UR(W))=\ker R(W),\qquad
 \dim\ker(UR(W))=Pg\,\deg\gcd(R(w),w^h+1).
\]
This holds for every admissible low cube and stride, even
when some directions repeat. For \(b=0\) the full tape lies
in the kernel.

Each individual new row has only \(w=1\) as an \(h\)-th root
of its polynomial. Indeed 288 and all six edge increments are
units modulo \(h\). The same holds for each of the original
six interval rows. Thus their full cyclic operator rank is
exactly \(Q-Pg\). The common kernel comprises the functions
constant on each high orbit. The new first row and all its
translates have this same kernel. Explicitly, the projection
onto the removed part is \(J=G_h(W)\), since \(h\) is odd.
Changing the tape by \(Jc\) never changes these replies.

For signed data the involution \(j\mapsto-1-j\bmod Q\)
pairs the sites, with zero at its unique fixed point.
It pairs the \(Pg\) orbits in the same fashion, with one
fixed orbit containing the fixed point. Restrict the input
to this symmetric space with empty center. The kernel
then has dimension \((Pg-1)/2\) and the image dimension
\((Q-Pg)/2\). These are dimensions for arbitrary symmetric
inputs and full cyclic output. The actual marker with
restricted intercepts requires a separate argument below.

### What the original first row loses

For the original \(R=wG_{165}(w^2)+w^{330}G_{123}(w)\),
\[
                  (1+w)^2 R=w+w^{330}+w^{453}+w^{454}.
\]
The [finite check](quadratic_line_radius_strip_kernel.py)
factors \(R\) over the binary field as \(w(1+w)^3\) times six
distinct irreducibles of degrees 2, 9, 21, 73, 103 and 240.
For all but degree 103 their roots have orders divisible by
3, 7, 7, 439 and 3 respectively. For each degree \(d\) remove
all factors of each tested prime from \(2^d-1\) successively
and check when raising \(w\) to the remaining exponent first
fails to give one modulo that factor. Earlier removals had
left a multiple of the order. The first failed removal
therefore names a prime divisor of the order. The check also
multiplies the factors back. For degree 103 the order survives
removal of all small primes. Thus the original first kernel
has dimension \(Pg\) or \(104Pg\), according as this last
factor does not or does divide \(w^h+1\). The actual huge
cofactor was never constructed. The permutation removes this
exception from the formula.

There is a prefix identity even for that original layout.
Put \(D=W+W^3+\cdots+W^{h-2}\), empty for \(h=1\).
Then \((1+W)D=1+J\), and \((1+J)^2=1+J\). Every even
high row annihilates \(J\). For the six intervals take the
seven endpoints at offsets \(0,170,254,296,316,326,330\)
of \(DUc\). For row one take the four offsets
\(1,330,453,454\) of \(D^2Uc\). Those two prefixes cost
\((h-1)/2\) taps each per literal endpoint before reuse.
The new windows avoid constructing these full-period sums.

## Actual cofactor shifts on accepted slices

Operator rank alone need not survive restriction to the
randomly chosen low intercept. Fix the entire accepted
\(P\) cube, including its intercept. Let \(r_v\) be the
residue of vertex \(0\le v<2048\), and let \(c_v(t)\)
be the marker at \((r_v,t)\) in CRT coordinates. These
slices can repeat. Denote the union of their nonzero
cofactor Fourier supports by \(\mathcal S\), with size \(r\).
For a fixed nonempty binary sum of the seven rows let
\(R\) be its high polynomial. Each such \(R\ne0\), because
all six intervals are disjoint and the first row alone
covers the extra tail. This applies to both layouts.

At an \(H\)-th root \(\zeta\) the response as a function
of the free cofactor start has coefficient
\[
 R(\zeta^{2048b})\sum_{v=0}^{2047}
                  \widehat c_v(\zeta)\zeta^{vb}.
\]
Choose the shift eigenbasis with eigenvalue \(\zeta\) for
translation by one. For every \(\zeta\in\mathcal S\), this is
a nonzero polynomial in \(\zeta^b\), of degree at most
\(453\cdot2048-1<2^{20}\). Different low indices give
different monomials even for repeated slices. At uniform
\(b\bmod H\) the chance of losing this frequency is at most
\(\min(1,2^{20}/\operatorname{ord}\zeta)\). No independence
of different frequencies is assumed.

### A nonempty slice has large rank

Restrict the [triangular shift argument](quadratic_line_radius_strip_rank.md)
to translations by multiples of \(P\). Any one marked signed
argument \(y_0\) in a slice is enough. Put \(\sigma=1\) for
\(y_0<0\) and \(-1\) otherwise. Use \(m=1190000\) primes
\(p_i=7\bmod8\) in \((2^{26},2^{28}]\) outside
\(A=2^{166096417}-1\). The cited Chebyshev and reciprocal
sum estimates give more than 2,580,732 available primes.
All are coprime to \(P\). Choose a simple root \(s_i\)
of the label distinct from \(y_0\bmod p_i\). At such primes
a valuation-one divisor forces both positive theta counts
to vanish since \(-1,-2\) are nonsquares.

For each binary vector \(v\) of weight \(m/2\), choose
\[
 d_v\equiv v_i(s_i-y_0)/(2\sigma P)\pmod {p_i},\qquad
 0\le d_v<\prod_i p_i .
\]
Add to \(d_v\) a multiple of \(\prod_i p_i\) with multiplier
uniform in \([0,2^m)\), independently for each vector, and
call the result \(h_v\). For \(v,w\) with \(k\ge1\) switches
from zero to one in \(v\), the argument
\(y_0+2\sigma P(h_v-h_w)\) lands at the selected roots.
The probability all \(k\) roots also lift to squares of the
primes is at most \(2^{-26k}+2^{-m}\), by the unique simple
lift at each prime and the finite multiplier interval.
Join any two vectors with this exception in either direction.
The mean degree plus one has expectation at most
\[
              1+2((1+2^{-13})^m+1)<2^{212}.
\]
This follows by summing \(\binom{m/2}k^2 2^{-26k}\) as in the
original argument. Some realization has an independent set
of size greater than \(2^{m-21-212}\), by the reciprocal
closed-degree bound and \(\binom m{m/2}\ge2^m/(m+1)\).

Order that set by increasing \(h_v\). All signed displacements
are smaller than \(P2^{29m+1}<2^{-27}Y\), so for \(h_v>h_w\)
the movement toward the origin stays in the full signed
interval, without wrap. The matrix of these translations on
the same residue slice has ones on the diagonal and zeros
below it. The coordinates are distinct modulo \(H\), since
\((P,H)=1\) and all \(h_v<H\). Consequently a nonempty
slice has cofactor shift rank greater than \(2^{1189000}\).
The proof also works with the true core-prime indicator.

For \(T_0=2^{396000}\), fewer than \(T_0^2\) roots have
order at most \(T_0\), by summing over possible orders.
Thus on every nonempty cube the expected fraction lost is
at most
\[
          T_0^2/r+2^{20}/T_0 <2^{-395979}.
\]
Markov's inequality and a union bound over both layouts,
all six groups and 127 nonempty row sums show that except
with probability below \(2^{-295968}\), **each nonempty
group retains more than \(1-2^{-100000}\) of the union
rank for every such sum**. This is over independent uniform
cofactor strides after the low digits have been accepted.
It counts the linear dimension over all possible admissible
cofactor starts. It does not require evaluating that many
entries for one start. In a sum over independent starts
of several groups, varying one start alone only adds an
unknown constant to its response.

### Empty slices

The preceding rank estimate is unconditional given one mark.
For a population estimate use the original prime-density
assumption. Let \(p_v\) be the core-prime fraction on a
sampled slice. With \(\rho=\mathbb E p_v\), the [screened
pair bound](quadratic_line_radius_strip_flats.md) gives
\(\rho\ge.141285/2^{20}\), \(0\le p_v\le U_*=2.75\cdot10^{-6}\)
and covariance at most \(.0000077\rho(U_*-\rho)\) between
distinct vertices. Thus the relative variance of the mean
over vertices is at most
\[
              V=(U_*/\rho-1)(1+2047\cdot.0000077)/2048 .
\]
Cauchy–Schwarz bounds the probability of zero mean by
\(V/(1+V)<.009535\) per group and below \(7.515\cdot10^{-13}\)
for all six independently. Each core prime supplies a mark.
These calculations use the ideal draw law. The existing
sampling failure charge covers the bounded implementation.

## Work and exact checks

The original full prefix has prohibitive literal setup cost.
Here \(H>2^{34650771}\), and at most \(J_0^2\) strides have
order at most \(J_0=2^{17325280}\), so their probability is
below \(2^{-211}\). Reading even one bit per tap of a longer
half-orbit at 320 decimal GB/s takes over \(2^{17325212}\)
years. The translated windows require no such prefix.

Updating the two changed edges preserves the 7,716,863
worst-case separate visits including ordinary descent.
Restarting each translated window from scratch would take
up to 24,821,759 visits. Caching the outgoing 165 blocks
of the first window as raw flags across six groups costs
253,440 bytes. This permits a bound of 7,077,887 visits
even charging full ordinary descent again. At first one
in row \(i\) the initial distinct count is
\(6\cdot2048(288+e_{i-1})\), followed by at most the size
of the original row minus one. This cache presumes access
to individual computed bits internally. One returned parity
alone supplies no such cache.

Use the same 3,888,547,116 random-byte cap, preparation,
sieve and retry allowance of 75 days, 1 ms per padded slot
and two projected deterministic paths of 25.722–38.582 T4
days including independent replay. At 23 replies the
799,246–895,870 seconds available per reply imply ceilings
of 2.382–2.670 seconds per edge-update visit, .741–.830
per independently restarted visit or 2.597–2.911 with
the cache. There is no training or inference charge.
Neither the density assumption nor an acquisition time at
this scale has been independently established. The next
test is to share the 288-window arithmetic on real theta
sections, including construction and descent.

The [replay](quadratic_line_radius_strip_kernel.py) verified
all 128 row-sum weights, all 128 possible window reply
patterns and the binary factor identities. It tested 12
nonempty signed cubes, four at each of
\((a,H)=(9,11),(11,13),(13,15)\), with \(X=2^a,L=1\).
Local clean cubes were sampled without replacement by
seed \(230453+a\), including any merged roots. All 2,184
full operator ranks agreed with direct binary elimination.
The full-prefix and translated identities agreed at 201,880
cyclic starts. At 28,840 permitted starts both agreed with
direct sums over the original positive-point markers on
the same residues. Restricted output ranks agreed with a
separate polynomial gcd calculation. There were 592 operators
with extra high roots and 583 nonzero restricted responses
losing more than one dimension at nonzero stride. The small
cofactors deliberately allow short orders. These are finite
counterexamples to unconditional preservation of restricted
rank without the production order estimates.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --python 3.12 python -B quadratic_line_radius_strip_kernel.py
~~~

The first M4 pass used .41 user and .03 system CPU seconds,
.49 wall seconds and 29,720,576 bytes maximum RSS. The full
replay with both layouts took .66 user and .03 system CPU
seconds, .74 wall seconds and 29,818,880 bytes maximum RSS.
Total 1.13 CPU and 1.23 wall seconds with no cloud, GPU
or target-sized powers.
