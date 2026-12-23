# Applying the final weights through Euler's series

The [first two queries](grid_parallel_pelldiskmidprobe.md#the-first-unresolved-calculation)
admit a formula that uses the final weights while avoiding the large
list of powers in the [second ternary dissection](grid_parallel_pelldiskmidjump.md).
It groups the two sums into 29 progressions. Each weighted input
is an XOR of a linear number of coefficients of a single power of
the inverse odd-square unit. A cutoff and collection of equal shifts
leave **217,709,795,763,685** coefficient requests over all 29
progressions and one explicitly computable contribution. At the actual
exponent this contribution is **1, 0**. Unknown terms can change either bit.

The [replay](grid_parallel_pelldiskmidweight.py) calculated the ten
complete bits on five reduced grids. At prize size the shortest common
cut for the particular finite unit below gives degree
\(3\cdot 2^{166096416}\). Reading the selected coefficients efficiently
remains open.

## A single weight for each progression

Take \(q=332192808,\ H=2^{27},\ P=2^{q+5}\). The multipliers are
\(k=224\pm1+256t\), \(0\le t<2^{21}\), with \(N=1+2^qk\).
The weights on the two signed labels at t are the same. The two rows
are packed as one two-bit value, with bit zero for \(V_{134201400}\)
and bit one for \(V_{134135864}\).
[Weight formula](grid_parallel_pelldiskmidtheta.md#exact-support-of-the-two-queries)

An odd valuation at three gives a zero mark. Otherwise put
\(d=9^e\) for the entire three-part of N and \(m=N/d\).
Every prize label is a nonsquare. The
[norm criterion](grid_parallel_pelldisklog.md#compressing-the-marks)
gives \(p(N)=p(m)\), the parity of positive \(x^2+8y^2=m\).
Write \(r=m\bmod24\), necessarily 1 or 17. Over the binary field take
\[
 \psi(z)=\sum_{i\ge0}z^{i(i+1)/2},\quad
 \Delta(z)=z\psi(z)^8,\quad \Psi(\Delta(z))=\psi(z),\quad
 f(u)=\sum_{a\ge0}u^{4^a}.
\]
The series \(A(z)=\Delta(z)+\Delta(z^9)\) satisfies
\(A^3=\Delta(z^3)\). Thus \(A(z)=z E(z^{24})\) with
\(E=\psi^{1/3}\), Euler's pentagonal series modulo two.

* For \(r=1\), the mark equals the parity of positive
  \(x^2+24y^2=m\). The [class-number-two argument](grid_parallel_pelldiskmidtheta.md#choosing-the-form-with-residues-at-3-and-5)
  for discriminant \(-24\) only needs \(m\equiv1\bmod24\) here.
  All ideals of norm m are principal by the character at three.
  A unique odd-exponent prime in m must be 1 modulo 24 and hence
  splits. In the count x is coprime to three, giving the series
  \(A f(A^3)^8=\sum_{a\ge0}A^{1+24\cdot4^a}\).
* For \(r=17\), the [first ternary dissection](grid_parallel_pelldiskmidjump.md#first-dissection)
  gives \(A f(A)^{16}=\sum_{a\ge0}A^{1+16\cdot4^a}\) exactly in the
  desired residue. This counts \(x^2+16y^2=m\) with both
  coordinates odd and coprime to three at each scale after removing
  powers of two from y.

Put \(b=(m-r)/24\). In the two cases set
\[
 F_1(u)=\sum_{a\ge0}u^{4^a},\qquad
 F_{17}(u)=\sum_{a\ge0}u^{2(4^a-1)/3}.
\]
For each displayed power \(A^{r+24s}\), its coefficient at m is
\([z^{b-s}]\psi(z)^{m/3-8(b-s)}\). The logarithmic Jacobian
\(z\Delta'/\Delta=1\) therefore gives the weighted identity
\[
 \boxed{\quad p(m)=[u^b] F_r(u)\Psi(u)^{m/3}.\quad}             \tag{1}
\]
For controls at squares \(N=d v^2\), \(3\nmid v\), add
\(e+[(3/v)=-1]\) modulo two. Indeed after removing the axis
the split-prime valuations of the square root give the parity.
Three splits in the original field. At the other odd primes
the product of the two splitting characters is the character of three.

## Moving the query weights to the inputs

For fixed sign, d and r take the smallest \(t_0\ge0\) with
\(1+2^q(224\pm1+256t_0)\equiv dr\bmod 3d\).
The indices are \(t=t_0+3d i\). With \(k_0=224\pm1+256t_0\),
\(m_0=(1+2^q k_0)/d\), \(b_0=(m_0-r)/24\), we have
\[
 0\le b_0<P,\qquad m_i=m_0+24Pi,\qquad b_i=b_0+Pi.
\]
Consequently all entries in this progression use one weight.
Define
\[
 Z_i=[u^{b_0+Pi}]F_r(u)\Psi(u)^{m_0/3},\qquad
 Z(u)=\sum_{i\ge0} Z_i u^i .
\]
By Frobenius and (1),
\[
 p(m_i)=[u^i]Z(u)\Psi(u)^{8i}=[z^i]Z(\Delta(z)).
\]
For the two-bit query rows \(w_i\) on this progression, the required
contribution is \(\bigoplus_s Z_s\widehat w_s\), with
\[
 \widehat w_s=\bigoplus_{i\ge s}w_i[z^i]\Delta(z)^s.
\]
The transpose processes bits of s from low to high. At bit j, keep
entries with that bit clear. For each index with it set, XOR in
the entries at offsets \(2^j(a^2-1)\) for odd \(a\ge3\), all from
the array before the update. This accounts for multiplication by
\(\Delta^{2^j}\) on that branch, including the original entry for
\(a=1\).

The following counts use the valuation at three alone, before
[other zero certificates](grid_parallel_pelldiskmidfirst.md).
The last column counts positions used by either transposed row.

| d | Progressions | Lengths summed | Used before transpose | First | Second | Union |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 4 | 2,796,203 | 2,097,575 | 1,397,123 | 1,398,029 | 2,096,761 |
| 9 | 4 | 310,690 | 232,964 | 155,490 | 155,501 | 233,270 |
| 81 | 4 | 34,520 | 25,939 | 17,234 | 17,215 | 25,837 |
| 729 | 4 | 3,836 | 2,891 | 1,940 | 1,936 | 2,883 |
| 6,561 | 4 | 426 | 328 | 229 | 210 | 330 |
| 59,049 | 4 | 47 | 37 | 27 | 25 | 38 |
| 531,441 | 4 | 6 | 4 | 4 | 2 | 4 |
| 4,782,969 | 1 | 1 | 1 | 1 | 1 | 1 |
| Total | 29 | 3,145,729 | 2,359,739 | 1,572,048 | 1,572,919 | 2,359,124 |

## Cutting the shifts on the four coprime progressions

Put \(K=2^{q-3}\) and \(k=k_0+768i\) for \(d=1\).
For scale a, let \(c=3\) at \(r=1\) and \(c=2\) at \(r=17\).
The weight coefficient index is
\[
 n=(Kk-c4^a)/3,\qquad v=2a+[r=17].
\]
If \(v<q-3\), n has valuation v. Write
\[
 \Psi^{m_0/3}=\Psi^{1/3}\Psi(u^{2^q})^{k_0/3}.
\]
In the section of multiples of \(2^v\) of the first factor, after
dividing indices by \(2^v\), the first positive index is
\[
 g_v=(2^{v+1}+(-1)^v)/3 .
\]
Indeed zero sections at powers of two commute with substitution by
\(\Delta\). After substitution the factor is E, which retains
the multiples of three in \(\psi\) and divides the indices by three.
This follows also by listing the triangular numbers with index
0 or \(-1\) modulo three. The [zero section of the triangular series](grid_parallel_pelldisklog.md#zero-sections-and-normalization)
has powers \(2^{v+1}j^2+j\) for integral j. Of \(j=\pm1\), precisely
one power is divisible by three and gives the stated minimum.

The second factor has even indices after the section, whereas
\(n/2^v\) is odd. Thus we need \(n/2^v\ge g_v\).
For odd \(k>1\) the number of possible low shifts per requested
\(Z_i\) is
\[
  1+\left\lfloor
      \frac{q+\lfloor\log_2 k\rfloor-4-2[r=17]}{4}
       \right\rfloor .
\]
For \(r=1\) the inequality includes an additional 4 on the right
of \(2^{q-3-v}k\ge2^{v+1}+4\). Where the two sides are close,
the left and \(2^{v+1}\) differ by a multiple of at least four,
and equality of those two is excluded by odd \(k>1\).
Distinct surviving requests within a progression have different
indices because n determines v, hence a and k.

For \(v>q-3\), a nonnegative n divided by K is odd and below
\(g_{q-3}\), so it contributes zero. Equality of v and \(q-3\)
is possible only for \(r=17,\ 2a=q-4\). Return this whole scale to
the physical rows. Its power \(A^{1+2^q}\) counts
\(x^2+2^q y^2=1+2^q k\). The bound on x and
\(x^2\equiv1\bmod2^q\) force \(x=1\). Thus k must be a square.
The replay finds 241 such multipliers, of which 70 appear in neither
row, 51 in the first alone, 70 in the second alone and 50 in both.
Their contribution is **1, 0**.

The four coprime progressions use up to 83,048,209 remaining shifts
per selected sample, for 174,132,244,003,658 reads in total.

## Collecting equal shifts at the other 25 progressions

Write \(\delta_a\) for the shift in \(F_r\).
For \(r=1\) the low range is \(a<q/2+3\), and for \(r=17\) it
is \(a<q/2+2\). Within these ranges the shifts have distinct
residues modulo P, also distinct from every higher shift. Indeed
for \(a<b\) the difference has valuation \(2a+[r=17]\).
Every low shift fits at \(i\ge1\). At \(i=0\) require
\(c d 4^a\le k_0 2^q-(d-1)\), with \(c=24,16\) respectively.
Near equality the difference of the two terms involving the powers
of two is a multiple of \(2^{q-32}>d-1\), since \(d\le9^7\)
and \(k_0\ge223\). Thus a strict comparison after dividing by
\(2^q\) suffices.

Starting at the first high shift, number the remaining terms by
\(j\ge0\). Their shifts are
\[
 \delta_a=
 \begin{cases}
  2P4^j & r=1,\\
  (P-2)/3 + P(4^j-1)/3 & r=17 .
 \end{cases}
\]
They all lie on one progression of weight positions. At \(r=1\)
XOR the transposed array shifted down by \(2\cdot4^j\) entries.
At \(r=17\) use \((4^j-1)/3+[k_0<256d]\), where the last bit
accounts for \(b_0<(P-2)/3\). Discard negative positions.

These progressions add 43,577,551,498,496 low and 261,531 high
requests, giving the total above. It counts individual positions
in each weight power separately. A method combining these reads
could change the cost.

## A finite representative of the weights

Write \(P_h\) for the section of \(\Psi\) at multiples of \(2^h\),
renumbered, and \(Y_h=\Psi/P_h^{2^h}\). For each required weight
\[
 \Psi^{m_0/3}=Y_h^{m_0/3}
       \pmod{u^{2^h(2^{h+1}-1)}}.
\]
The first difference is exactly at the stated precision since
\(m_0/3\) is odd in the binary integers and the first positive index
of \(P_h\) is \(2^{h+1}-1\).
The largest selected position is
\((536805601\cdot2^q-16)/24\), using the zero shift of \(F_{17}\).
It lies above the precision for \(h=q/2+11\) and below that for
\(h=q/2+12=166096416\).

Over \(\overline{\mathbf F}_2(u)\) the exact degree of
\(Y_h^{m_0/3}\) is \(3\cdot2^h\) for every \(h\ge1\).
Indeed \(Y_h^8=u/\Pi_1 u\), with \(\Pi_1\) retaining z powers
1 modulo \(2^{h+3}\) in \(u=\Delta(z)\). The
[cyclic odd-square field](grid_parallel_pelldisklowlog.md#the-raw-projection-has-a-basis)
of degree \(2^h\) contains this quotient and its eighth root by
the even-odd decomposition. The conjugates replace the denominator
by the odd square classes with least positive roots
\(b=1,3,\ldots,2^{h+1}-1\). Thus the orders of the conjugates of
\(Y_h^{m_0}\) are the distinct \(m_0(1-b^2)/8\). This power generates
the entire field. At \(b=3\) the order is \(-m_0\), indivisible by
three. Every field element has integral order there, so the power
cannot be a cube. Taking its cube root gives the claimed degree.
This concerns the full representative. A different method could
read only selected bits.

## Reduced checks

With \(H=4096\), offset 25 and step 16 the replay used (1) and the
transpose. Both bits agreed with direct norm counts and the original
inverse generator. Recomposition also agreed on all 479 retained
positions. The times include a dense construction of the inverse
unit, the weights, and applying the two rows.

| q | Positions | Bits | CPU ms |
|---:|---:|:---:|---:|
| 3 | 97 | 0, 0 | 4.1 |
| 4 | 96 | 0, 0 | 10.7 |
| 5 | 95 | 1, 1 | 18.7 |
| 6 | 96 | 0, 1 | 46.7 |
| 7 | 95 | 1, 0 | 94.6 |

Independent FLINT compositions agreed in 15 transpose checks.
At \(q=64\) direct collection by the full integer index agreed
with the shift formula in all eleven tested progressions.
At \(q=10,12,14\) the cutoff check read the 216 omitted or special
shifts on 66 coprime labels. Only the nine predicted square-multiplier
terms were set.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskmidweight.py
~~~
