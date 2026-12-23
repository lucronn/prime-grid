# Selecting a sparse set of coefficients after a reflection

At \(n=1+29\cdot2^{332192807}\) the last **166,096,400**
even sections can be expressed as one coefficient lookup. Its
index is \(29\cdot2^{166096400}\). Truncating the series at a
practical width before the lookup loses the answer even for the
known prime \(1+29\cdot2^{93}\).
[Implementation and controls](proth_diffusion_cartier.py)

## A level-by-level formula

Use characteristic two. Write
\[
 t=\Delta(q)=\sum_{x>0,\ x\ {\rm odd}}q^{x^2},\quad
 A=\sum_{y>0}q^{y^2}=t+A^4,\quad F^*=tA^4 .
\]
At the requested indices \(n=17\bmod24\) a contributing pair
necessarily has both coordinates prime to three. Thus the
[filtered calculation](proth_diffusion_cusps.md) and this one
agree at those final indices. Intermediate quotients can differ.
This is the parity of a count of positive representations,
which can also be one at a prime times a square.
[Interpretation and proof step](proth_eta.md)

Put \(Y_j=\sum_{x\equiv1\bmod 2^j}q^{x^2}\) over the integers,
so \(Y_2=t\). Use the [theta ratios](proth_eta_paths.md)
\[
 A_2=1,\qquad A_j^2+A_{j-1}A_j=t^{2^{j-2}-1},\qquad
 \rho_j=(Y_{j-1}/Y_j)^{1/2^j}=1+t^{2^{j-2}-1}/A_j^2 ,
\]
where each \(A_j\) has constant one. Define \(R_j\) by
\[
 R_j(q)^{2^{j+1}}=
 \frac{\sum_{n\equiv1\bmod2^{j+1}}[q^n]F^*\,q^n}{Y_j}.
\]
This quotient has exponents divisible by \(2^{j+1}\).
Use the even and odd sections in the coordinate \(t\), so that
\(f=U(f)^2+tV(f)^2\). Substitution of \(t=\Delta(q)\) preserves
the even section because the exponents of \(\Delta\) are odd.
In going from \(j-1\) to \(j\), division by \(Y_j/q\)
commutes with projection to exponents divisible by \(2^{j+1}\).
Dividing out the leading \(q\) from numerator and denominator
and taking the \(2^j\)-th root thus gives
\[
 R_2=A^2,\qquad
 R_j=U(\rho_j R_{j-1})
    =U(R_{j-1})+\frac{t^{2^{j-3}}}{A_j}V(R_{j-1}).
\]
The initial section requires the even coordinate to be a
multiple of four, giving \(tA^{16}\) before normalization.

## Reflection identity

At level \(j\) set \(k=j-2,\ D=2^k\).
Use the [merged basis](../tower-rank/merged.md)
\[
 H_r=\prod_{i:r_i=1}(h_i+r_{i+1}),\quad
 h_i(1+h_i)=\alpha_i,\quad
 \alpha_0=\beta_0=t,\quad
 \alpha_{i+1}=\beta_i h_i^2,\quad
 \beta_{i+1}=\beta_i(1+h_i)^2 .
\]
Here \(r_i\) is bit \(i\) of \(r\), and \(h_i\) has constant
zero. The identities there give
\(\alpha_i\beta_i=t^{2^{i+1}}\) and
\(\operatorname{ord}_t h_i=2^{i+1}-1\).
Also \(A_j=\prod_{i<k}(1+h_i)\) by the defining quadratic,
so \(H_{D-1}=t^{D-1}/A_j\) for \(k\ge1\).
For \(0\le s<D/2\),
\[
 \boxed{H_{D-1}H_s=t^s H_{D-1-s}.}
\]
To prove this, take a run of ones in \(s\) from bit \(l\) to
bit \(u\). Its contribution to the left side divided by
\(H_{D-1-s}\) is
\(\alpha_u\prod_{i=l}^{u-1}(1+h_i)^2=t^{2^{u+1}}/\beta_l\).
For \(l>0\) the bit immediately below the run supplies another
factor \((1+h_{l-1})/h_{l-1}=\beta_l/t^{2^l}\). For \(l=0\)
the latter quotient \(\beta_0/t\) is one. The disjoint runs
therefore give the desired exponent.

## Updating pairs of integers

Represent \(R_j\) as \(A\) for odd \(k\), or \(A^2\) for even
\(k\), plus a binary sum of terms \(t^{(w-r)/2}H_r\).
Start at \(k=0\) with no pairs. To enter level \(k\ge1\),

1. Insert \((1,D-1)\) for even \(k\). This follows from
   \(U(A)=A^2,\ V(A)=1,\ U(A^2)=A,\ V(A^2)=0\).
2. For each old pair set \(w'=(w+r)/2\) and
   \(\epsilon=(w'-r)\bmod2\). For each subset \(b\) of the set
   bits of \(r\), toggle the pair
   \[
    (w',r'),\qquad r'=(r-2b-\epsilon)\bmod D .
   \]

Indeed the [merged recurrence](../tower-rank/merged.md) expands
\(H_r=\sum_{a\le r,\ a\subseteq2r+1} t^a H_{r-a}^2\).
Write \(e=(w-r)/2\). For \(a=2b+\epsilon\le r\) the even part
gives \(t^{(e+a)/2}H_{r-a}\). If \(a>r\) instead use the
complementary subset \(a'=2r+1-a\le r\) from the odd part.
Its index \(s=r-a'=a-r-1\) is below \(D/2\). Reflection gives
\[
 \frac{t^{(e+a'-1)/2+D/2}}{A_j}H_s
 =t^{(e+a-D)/2}H_{D+r-a}.
\]
This accounts for every term in both parts once. The powers can
be negative in the factored expression. Each product has order at
least \((w+r)/2\) since \(\operatorname{ord}_t H_r\ge r\).

There is a further limit on cancellation within one new row.
Fix \(w'\) and write column \(r'\) as \(z^{r'}\) in
\(\mathbf F_2[z]/(z^D-1)\). Before pruning, an old column
\(r<D/2\) contributes \(z^{-\epsilon}(z+z^{-1})^r\).
Its order in \(z+1\) is exactly \(2r<D\), and the old row
\(w=2w'-r\) is forced. Distinct old columns have distinct orders,
so their images are independent. This concerns the full row
before the final scalar evaluation.

## When the reflection can be omitted

A reflected column has the top bit set. Its \(H_{r'}\) thus
starts at degree at least \(D-1\), and \(w'\ge1\) gives order
at least \(D/2\) after the power of \(t\). The injection has that
same order. Each later step can reduce order by at most a factor
of two, rounding up. For the odd section the prefactor has order
at least one. To compute through degree \(H>0\) at depth \(K=m-3\)
the last level that could need a reflection is therefore
\[
 s=\min\left(K,\left\lfloor
            \frac{K+\operatorname{bitlength}(H)}2\right\rfloor\right).
\]
All later steps amount to taking the even section. In the quotient
the coefficient at \(h\le H\) is exactly \([q^{h2^{K-s}}]R_{s+2}\).
To undo the normalization multiply the final series by
\(\sum_{i\in\mathbb Z}q^{2^{K+1}i^2+i}\), a unit equal to one
through all the requested degrees in the large examples.

| Exponent \(m\) | Height \(H\) | Last possible reflection \(s\) | Even sections \(K-s\) | Bits in the largest index at the split |
|---:|---:|---:|---:|---:|
| 93 | 29 | 47 | 43 | 48 |
| 332,192,807 | 29 | 166,096,404 | 166,096,400 | 166,096,405 |
| 332,192,807 | 201,326,591 | 166,096,416 | 166,096,388 | 166,096,416 |

For \(m=93\) a base-three Proth proof and FLINT certify the
prime. Its positive odd/even coordinates are
\(525975762176665,102720916647412\). The two-square theorem
gives exactly one such point. Hence coefficient
**255,086,697,644,032** of the intermediate series is one.
Retaining just the first \(2^{28}\) coefficients and treating the
rest as zero would return zero for this prime.

## Direct checks and costs

The [replay](proth_diffusion_cartier.py) checked 255 reflection
identities through precision 512. It matched all 2,816 raw bits
at depths 0 through 10 and heights 0 through 255 against integer
square enumeration. The 49 narrower windows agreed with the exact
cutoff. Truncating at the final width at the split failed in 30.
At depth 10 the implementation retained 11,748 pairs, using
0.04338 CPU seconds versus 0.00385 for the direct count. The
transfer timing excludes preparation of the common basis.

On one low-priority Apple M4 thread the entire script took 0.1487
CPU seconds internally, 0.31 seconds elapsed and 38,191,104 bytes
peak resident memory.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_cartier.py
~~~
