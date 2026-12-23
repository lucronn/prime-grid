# Can complementary positions give the prime count directly?

The [packed axis](grid_axis_packed.md) permits an exact count from the
reduced denominator of one reciprocal sum. Every finite truncation of
its geometric series gives **gcd 2** on every nonempty selection.
The full reciprocal sum may cancel factors beyond those removed by an
LCM. The [replay](grid_axis_reciprocal.py) checks both effects.
The [global bound](grid_axis_gram.md) shows that even after cross-block
cancellation the original survivor set requires at least 842,270,388
bytes for its reduced denominator.

## Exact denominator and finite moments

Use \(M=2^{23},\ Q=2^{114371854},\ n_j=1+Q(Ft_j)^2\) and put
\[
 C=2E=Q(Ft_0t_{M-1})^2,\quad W=3^E+1,\quad
 u_j=t_{M-1-j}^2,\quad n_j-1=C/u_j.
\]
Write \(\operatorname{den}\) for positive denominator in lowest terms.
For any selection J let
\[
 S_J=\sum_{j\in J}\frac1{n_j}=\sum_{j\in J}\frac{u_j}{C+u_j}.
\]
The [proper-divisor exclusion](grid_axis_packed.md) ensures that each
prime label divides W and occurs in only one summand's denominator.
Every composite label is coprime to W. Thus each prime label p in J
has \(v_p(S_J)=-1\), giving
\[
 D_J=\frac{\operatorname{den}(S_J)}{\operatorname{den}(W S_J)}
    =\gcd(\operatorname{den}(S_J),W)
    =\prod_{j\in J,\ n_j\ {\rm prime}}n_j.
\]
The count is the least residue of
\((D_J-1)(F t_0)^{-2}/Q\) modulo \(2^{24}\), with the exact division
by Q performed before the odd modular inverse.

Set \(H_r(J)=\sum_{j\in J}u_j^r\). For the full grid this is
\(\prod_{i<23}(A_i^{2r}+B^{2r})\). On an aligned block keep just
the chosen terms for the fixed bits and both terms for free bits.
Ordinary interval inclusion and exclusion carries over to these sums.
The m-term expansion has an exact signed error
\[
 S_{J,m}=\sum_{r=1}^m\frac{(-1)^{r+1}H_r(J)}{C^r},\qquad
 (-1)^m(S_J-S_{J,m})=\sum_{j\in J}\frac1{n_j(n_j-1)^m}.
\]
For every positive m its denominator divides \(C^m\). Every odd prime
of C divides F, B or some \(A_i\), hence is smaller than Q since
\(A_i^2\le t_{M-1}^2<2^{8396659}\). Every odd prime of W is one
modulo Q by the order of three. This separation applies to any
expression built from integers with addition, subtraction,
multiplication and division by powers of C, including overlapping sums.

For nonempty J all \(u_j\equiv t_0^2\bmod 2^{49}\) by the tag
congruences. Hence \(v_2(H_r(J))=v_2(|J|)\le23\). The last term of
the expansion has uniquely smallest valuation \(v_2(|J|)-114371854m<0\).
Since \(v_2(W)=1\), the gcd is exactly two. Recovering the exact
rational by another procedure would require a separate cost analysis.

## Bounding cancellations within an aligned block

Fix the high \(23-b\) bits and select any K labels from this block.
Write P for their product, L for their LCM and H for
\(\operatorname{den}(S_J)\). For each prime p dividing P, anchor a
label attaining the maximum valuation among \(a_j=v_p(n_j)\).
Write \(s=\sum a_j,\ m=\max a_j\). Its contribution to \(P/L\)
has valuation \(s-m\). A unique maximum gives \(v_p(H)=m\).
With a tie \(s\ge2m\), so even a complete cancellation costs at
most \(s\le2(s-m)\) copies. Thus \(P/H\) divides \((P/L)^2\).

Compare every other label with positive valuation to the anchor.
Cancel the common bit factors in their squared multipliers, which
are units modulo p. Orient the changed bits as disjoint masks
\(x>y\) with \(x,y<2^b\), putting the larger index's set bits
on the x side. Then \(p^{a_j}\) divides
\[
 \Delta_{x,y}=B^{2|y|}\prod_{i\in x}A_i^2-
              B^{2|x|}\prod_{i\in y}A_i^2>0
\]
where \(|x|\) counts set bits. For a fixed anchor the masks determine
the partner by flipping just their union. Each pair therefore occurs
at most once for each p. Since every label is coprime to six, \(P/L\)
divides the product over mask pairs of these differences stripped of
all powers of two and three.

Let \(h=|x|+|y|,\ v=v_2(x-y)\). The tags modulo \(2^{144}\)
give \(v_2(\Delta_{x,y})=49+v\) by lifting the exponent, and
\(3\mid\Delta_{x,y}\). Strict doubling of the squared multipliers
gives \(t_x^2/t_0^2<2^{x+3}\) using
\(t_0^2>2^{8049}\) and \(t_{M-1}^2<2^{8396659}\).
The first product in the difference equals \(B^{2h}t_x^2/t_0^2\).
Thus the stripped difference has binary log below
\(350h+x-47-v\).

Sum this last bound over mask pairs to obtain \(U_b\).
For highest changed bit i, put \(c=3^i\). The lower i bits each
have three choices. Each bit occurs on either side in \(2c/3\)
of the pairs. The valuation v counts the initial unchanged bits.
The totals within that group are
\[
 \sum h=c+2ic/3,\qquad
 \sum x=2^ic+(2^i-1)c/3,\qquad
 \sum v=(c-1)/2.
\]
With \(\lambda=332192810\) from the smallest label's bit length,
\[
 \log_2 L>\lambda K-U_b,\qquad
 \log_2 H>\lambda K-2U_b.
\]

## Cost on the 8,388,094 survivors

Group the [514 excluded positions](grid_axis_strips.tsv) by their high
\(23-b\) bits. Subtract the fewest exclusions in any block from \(2^b\)
to obtain the largest block population K. Its LCM divides the full selection's LCM.
The H column refers to this single block. The final column sums the
width bounds over every block when each has a separate reciprocal
denominator. The table gives lower bounds in decimal TB rounded down.

| b | \(U_b\) | K | LCM | H | Sum of widths |
|---:|---:|---:|---:|---:|---:|
| 11 | 319,847,795 | 2,048 | 0.0850 | 0.0849 | 347.9805 |
| 16 | 831,620,320,476 | 65,536 | 2.6173 | 2.5134 | 321.6962 |
| 17 | 4,766,815,239,680 | 131,069 | 4.8466 | 4.2508 | 272.0390 |
| 18 | 27,886,972,331,815 | 262,138 | 7.3991 | 3.9133 | 125.2122 |

At 320 GB/s, one dense write for each of 340,589,466 binary
squarings takes over **249.72 device-years** on the full LCM,
over **143.46** on the single b=17 denominator and over **11,744**
across the b=11 denominators. These estimates assume 365-day years
and the common exponent. The exact size of one globally reduced
denominator remains open above the [determinant bound](grid_axis_gram.md).

## Reduced checks

The replay uses \(F=1\), the original multiplier generator, and
\(n_j<Q^2\) for the reduced proper-divisor exclusion. All six grids
agreed with independent FLINT primality decisions. Each of the six
partial sums per grid gave gcd two and its predicted exact error.

| Depth | B | Radix bits | k | Prime indices | P/L | L/H |
|---:|---:|---:|---:|:---|---:|---:|
| 3 | 1 | 0 | 36 | 3, 6 | 13 | 13 |
| 3 | 1 | 0 | 42 | None | 47,125 | 5 |
| 4 | 5 | 0 | 46 | 3, 4, 11 | 1,313 | 1 |
| 4 | 5 | 10 | 264 | 9 | 3,757 | 1 |
| 4 | 5 | 10 | 270 | None | 333,900,229 | 29 |
| 4 | 5 | 10 | 308 | 9, 13 | 377 | 13 |

The first case also passed on all 255 nonempty selections. Among
these, 64 had two primes and 64 had \(L/H>1\). In the full first
case \(P/H=(P/L)^2\), attaining the tie bound. Direct mask
enumeration reproduced the formula for \(U_b\) through b=8.
The run used 0.46 CPU seconds after imports on one low-priority thread.
The prize-size prime count remains unknown.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_axis_reciprocal.py
~~~
