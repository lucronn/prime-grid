# Direct residue carry for packed generalized Fermat squares

## Result · December 21, 2026

A 22-field carry can keep every digit in the residue number system through
repeated squaring. Two short fixed-point projections replace the division
of a roughly 654-bit coefficient by a 318-bit radix. The rounding can choose
a different representative at each step. The integer represented modulo
\(B^n+1\) is exact. The same construction works with 12 fields at twice
the length.

The [host model](gfn_rns_exact.py) checks all bounds with rational arithmetic.
Both designs still have a dense matrix product. At 22 fields the estimated
product count nearly ties the six-field square after pairing terms, and
the pairing needs 576,716,800 extra scalar additions. The smaller field
image and fewer butterflies give the 22-field design a better case for
testing than the 12-field one. The costs below are operation counts.
Device timing and a second engine validating an actual packed run remain open.

## Fields and invariant

Let \(D\) range from 3,256,033,567 through 3,536,515,888, inclusive. Use
\(n=2^s,\ B=(256D)^{2^{23-s}}\), so the two designs have the same modulus
as the [six-field packed carry](gfn_doubled_carry.md). Set \(R=2^{32}\).
All primes \(q_j=k_j n+1<2^{30}\) admit a primitive n-th root. This is
the order needed by the [two-term fold](gfn_tail.md), which stops with
quadratics. The number m counts fields.

| s | m | k values |
| ---: | ---: | --- |
| 20 | 22 | 1005, 1003, 997, 966, 961, 958, 952, 940, 931, 930, 927, 918, 913, 906, 900, 897, 895, 892, 883, 882, 877, 876 |
| 21 | 12 | 224, 221, 219, 198, 185, 183, 180, 131, 129, 123, 119, 110 |

The first row takes the largest admissible primes. The second keeps
\(Q/B^2\) small enough for a signed multiplier, with \(Q=\prod_j q_j\)
and \(M_j=Q/q_j\). For the same length eleven narrow fields give at most
330 bits. Even the half-radix input bound at the low end would allow
335.80-bit square coefficients before tripling.

An input word represents \(x_i/R^2\bmod q_j\) with \(|x_i|\le K=5B/8\).
Let c be the signed negacyclic square of x and \(X_i=a c_i,\ a\in\{1,3\}\).
Thus \(|X_i|\le3nK^2\). A previous-position reference always changes
sign across position zero. Apply this convention twice to a two-position
reference. Choose integers
\[
 Z_i=X_i/B+X_{i-1}/B^2+e_i,\qquad |e_i|\le\rho<5/8.
\]
Emit
\[
 d_i=X_i+Z_{i-1}-B Z_i
     =X_{i-2}/B^2+e_{i-1}-B e_i .
\]
The Z terms telescope modulo \(B^n+1\). Also
\(|d_i|\le 3n(5/8)^2+(1+B)\rho\le K\) by the interval bounds below.
This closes the induction, including both negacyclic wraps. The proof
needs neither statistical assumptions about residues nor a parity channel.

## Two projections

Write \([y]=\lfloor y+1/2\rfloor\), including negative ties.
The folded transform returns \(w_{ij}=c_i(n/2)R^{-5}\bmod q_j\)
in canonical form. Use the centered residue of
\(aR^6/(M_j(n/2))\) as the Montgomery weight. The resulting centered
value is \(t_j=X_i/M_j\bmod q_j\) in \([-q_j/2,q_j/2]\), with i implicit.
The constant low-word product uses \(q_j^{-1}=2-q_j\bmod R\).
Every weight uses two high-half products and a low-half product.

Choose \(p=59\) for 22 fields and \(p=58\) for 12. Form

\[
 S=\sum_j t_j[2^p/q_j],\quad h=[S/2^p],\quad
 V_i=\left\lfloor\frac{S-2^p h}{2^{p-31}}\right\rfloor [128Q/B^2].
\]

Set \(T=\sum_j\lfloor q_j/2\rfloor,\ H=m/2,\ C=Q/B^2,\ F=2^{38}\).
The error in \(S/2^p\) is at most \(E=T/2^{p+1}\). Since
\(3nK^2/Q+E<1/2\), this h is the exact integer giving
\(X_i=\sum_j t_j M_j-h Q\), and \(|h|\le H\).
The residual before the multiplication in V is bounded by \(2^{30}\).
Rounding its constant therefore costs at most \(1/512\) after division by F.
Consequently

\[
 |V_i/F-X_i/B^2|\le C(E+2^{-31})+1/512.
\]

Append \(-h\) to t and Q to M. For every resulting column k prepare

\[
 A_k=[M_k/B],\quad f_k=M_k/B-A_k,\quad
 u_k=[2^{30}f_k],\quad l_k=[F f_k]-256u_k .
\]
Then \(|u_k|\le 2^{29},\ |l_k|\le128\). The small correction is

\[
 \kappa_i=\left\lfloor
 \frac{\sum_k t_k u_k+\left\lfloor(\sum_k t_k l_k+V_{i-1}+F/2)/256\right\rfloor}
      {2^{30}}\right\rfloor .
\]

The exact oracle materializes \(Z_i=\sum_k t_k A_k+\kappa_i\).
The device needs only its field residues. Two integer floors implement
one final rounding of the projected fraction. The combined bound is

\[
 \rho=1/2+C(E+2^{-31})+1/512+(T+H)/(2F).
\]

| m | log₂ Q | Maximum \(3nK^2/Q\) | Upper bound on \(\rho-1/2\) | Largest certified dot magnitude |
| ---: | ---: | ---: | ---: | ---: |
| 22 | 656.835876 | 0.469062 | 0.117201 | 5,638,033,129,988,685,832 |
| 12 | 340.201678 | 0.430652 | 0.051610 | 497,999,605,023,113,221 |

The maximum load occurs at the upper endpoint and maximum C at the lower.
For the first projection \(|S|+2^{p-1}\le(m+1)2^{p-1}+T/2\).
For the second, \(|V|\le2^{61}\), hence the magnitude before division
by 256 is at most \((T+H)128+2^{61}+F/2\). After this division the
additional upper dot has magnitude at most \((T+H)2^{29}\). The script
checks signed 64-bit range at every stage. Use signed arithmetic shifts
for negative floors and unsigned low-word wrapping where indicated.

## Field output and matrix cost

For field j let \(b_j\), \(a_{jk}\), \(g_j\) be the centered residues
of \(B,\ A_k,\ M_j/R\) modulo \(q_j\). Define
\(\mathrm{mont}(z)=(z-m' q_j)/R\) with signed low word
\(m'=(2-q_j)z\bmod R\). The low words cancel. Two product halves
and a high-word subtraction implement the reduction. Compute

\[
 Y_{ij}=\mathrm{mont}\left(\sum_k t_k a_{jk}+\kappa_i\right),\qquad
 o_{ij}=q_j+\mathrm{mont}(t_j g_j-b_j Y_{ij}+Y_{i-1,j}).
\]

The diagonal identity \(t_j M_j=X_i\bmod q_j\) gives
\(R^2 o_{ij}=d_i\bmod q_j\). With \(J=\lfloor q_j/2\rfloor\)
the first dot has magnitude at most
\(P=(T+H)J+\lceil(T+H)/2\rceil+2^{23}+2\).
Thus \(|Y_{ij}|\le Y_{\max}=\lceil P/R+q_j/2\rceil<2^{31}\).
The final argument has magnitude at most \(J^2+(1+J)Y_{\max}\),
which gives \(0<o_{ij}<2q_j\). The next Shoup pass accepts this range.

The optional Winograd form replaces each pair of products
\(t_0 a_0+t_1 a_1\) by
\((t_0+a_1)(t_1+a_0)-t_0t_1-a_0a_1\). Precompute the constant pair sum
per row and share the input pair sum across all m residue rows and the
three projections S, upper and lower. Both factors fit signed 32 bits.
Accumulate in unsigned arithmetic modulo \(2^{64}\), then recover the
signed result by the proven dot bound. The last column \(-h\) stays
separate. The m+3 rows together save \(m(m+2)/2\) wide products at
the price of \(m(m+3)\) scalar additions plus row corrections.

## Work and traffic thresholds

Count a wide 32-by-32 product as two product halves. This proxy gives
no discount for instruction fusion. The dense carry uses \(m\) wide
products for S, \(2(m+1)\) for the upper and lower dots, one for V,
\(m(m+1)\) for the residue matrix and \(2m\) for final output.
Add \(3m\) product halves for the initial weights and \(4m\) for the two
reductions. The paired variant keeps those halves.

| m | Dense wide | Paired wide | Additional halves | Paired extra scalar adds | MiB per field image |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 22 | 619 | 355 | 154 | 550 | 88 |
| 12 | 219 | 135 | 84 | 180 | 96 |

For comparison the [deferred six-field carry](gfn_deferred_carry.md)
with [signed encoding](gfn_signed_carry.md) has an estimated 148 product
halves per position. This counts 18 for the weights, 72 for the CRT
matrix, 13 for h times Q including its long top column, one reciprocal
high product for h, 20 for the five division steps and 24 for the six
output conversions. The model treats scaling by three as a shift and add.
The [two-term kernel](gfn_tail.cuh) costs 13 product halves per pair and
each [Shoup butterfly](../eff-prime-search/quartet_lazy.cuh) three. Count
\(mn(s-1)\) butterflies across forward and inverse.

| m | Saved butterflies | Saved transform product halves | Change in total product halves, dense | Change, paired |
| ---: | ---: | ---: | ---: | ---: |
| 22 | 90,177,536 | 284,164,096 | \(+529\cdot2^{20}\) | \(+1\cdot2^{20}\) |
| 12 | 25,165,824 | 75,497,472 | \(+380\cdot2^{20}\) | \(+44\cdot2^{20}\) |

These counts exclude halos, shifts, additions, interlane movement, barriers,
table loads, spill traffic and checkpoint conversions. One adjacent exchange
takes a 64-bit V and m 32-bit Y words. An implementation using shared planes
for all 256 lanes consumes 24 KiB at 22 fields and 14 KiB at 12 fields,
with a barrier before reading V and another before reading Y. The two
predecessor positions require two halo lanes. Aligning with eight as in
the earlier test gives \(\lceil n/248\rceil\) blocks. Three full field
read/write passes and the carry then request
\(4m(7n+256\lceil n/248\rceil)\) field bytes, excluding root tables.
The results in MiB are 771.100 for six, 771.105 for twelve and 706.857
for twenty-two. Only the six-field kernel also moves parity.

If carry occupies fraction f of an old step, and the remaining transforms
take ratio r of their earlier time, the carry must stay below
\(1+(1-f)(1-r)/f\) times its old time for a gain. At a hypothetical
\(f=0.20\), 22 fields allow a ratio below 1.683 when transforms scale
with butterfly count or 1.333 when scaling with field-image size.
The 12-field limits are 1.190 and 1.000. These scenarios motivate
measuring complete steps before assigning any price change.

## Host controls

The command below used 0.44 CPU seconds and 0.46 wall seconds with peak
RSS 18,776,064 bytes on a low-priority thread.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B -u gfn_rns_exact.py
~~~

At both endpoints and both live D values (3,256,033,660 and 3,536,515,844)
each grid used two batches of 128 full-range synthetic coefficients,
including exact endpoints and half-radix ties, followed by twelve successive
16-digit negacyclic squares alternating multipliers three and one.
The recurrent path squares the emitted words in each field and compares
with an independent integer square and the residue modulo the small-ring
modulus. The inverse scaling factor uses the production n. All 3,584 digits,
60,928 field outputs and both dot-product implementations agreed. The 224
negative controls changed the predecessor sign at either projection or
emission, or removed one output scale. A small projection can round
identically under either sign, so that sign control uses a full-range
predecessor.

A target comparison needs an independent decoder at the checkpoints.
Undo \(R^{-2}\), reconstruct the signed digits with enough fields for
a product above \(2K\), and check every field and digit bound before
comparison modulo the original integer. Different redundant carries can
encode the same residue. The present tests cover the carry equations and
short-ring recurrence. They provide no completed primality test.
