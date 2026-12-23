# Jacobi symbols on the product grid's diagonals

Among the [201,647 labels screened through 16,411](grid_parallel_quotient.md),
the diagonal test found **43 additional composites**. Applying their divisors
across the whole grid ruled out **306 labels including those 43**. A control
using the next 43 consecutive primes ruled out **521** of the original
201,647. Together these two filters removed **825 distinct labels** and
left **200,822 unresolved** in this experiment.

The nonzero signs gave 8,248 primes in two reduced holdouts against 8,180.7
expected, a difference of 0.89 reference standard deviations. The data give
no reliable advantage for choosing candidates by this score.

[Replay](grid_parallel_predict.py) · [Diagonal scan](grid_parallel_predict.cpp)

## One short calculation per diagonal

For even \(m\ge44\), put \(R=2^{m/2}\) and
\[
 u=1+6x,\qquad v=402653185+6y,\qquad n=1+uvR^2,\qquad 0\le x,y<1024.
\]
For \(a=1,\ldots,8\), take \(d_\pm=1\pm auR\).
Set \(D=a^2u+v\) and let \(D_o\) be its odd part. The exact identity is
\[
 \left(\frac{d_\pm}{n}\right)
    =\left(\frac{d_\pm}{D_o}\right).
\]
Indeed, for signed \(d=d_\pm\) one has \(d=1\bmod 8\). Since \(n=1\bmod4\),
quadratic reciprocity gives \((d\mid n)=(n\mid |d|)\). Also
\(a^2u n=a^2u+v(auR)^2=D\bmod |d|\).
The symbol of \(a^2\) at \(|d|\) is one, and
\((u\mid |d|)=(d\mid u)=1\). Here the sign of d for the minus choice
cancels the reciprocity sign. Hence \((n\mid |d|)=(D\mid |d|)\).
Removing powers of two costs no sign since \(|d|=\pm1\bmod8\).
The same signed reciprocity step gives \((D_o\mid |d|)=(d\mid D_o)\).

D is constant on \(a^2x+y=k\), so one evaluation of \(R\bmod D_o\)
serves a whole diagonal. Also use the exchanged orientation for
\(a=2,\ldots,8\). In total the 15 directions require 431,721 diagonal
entries before screening and the largest D is 25,770,202,811, below
\(2^{35}\). A useful check on the two signs is
\[
 \left(\frac{d_+}{n}\right)\left(\frac{d_-}{n}\right)
 =\left(\frac{1-(auR)^2}{D_o}\right)=\left(\frac{n}{D_o}\right),
\]
because \(v=-a^2u\bmod D_o\). A zero occurs exactly when
\(\gcd(D_o,uv+2^{-m}\bmod D_o)>1\), using the modular inverse of \(2^m\)
in that expression. This independent check reproduced all 3,024,705
pair flags on the prize grid.

## Exact rejections at \(m=332192810\)

For each zero the replay extracts \(q=\gcd(D,1\pm auR)\) using R reduced
modulo D and checks \(1+uv\,2^m=0\bmod q\) directly. All 43 extracted
divisors were distinct primes between 17,623 and 802,183. For example
\((x,y)=(702,794)\) with \(a=3\), positive sign and the original
orientation gives \(q=802183\). The verification uses only the modular
power of two and the two coordinates.

For each witnessed prime q, strike every label with
\(uv=-2^{-m}\bmod q\). Run the control separately with all primes from
16,417 to 16,843 inclusive. The filter counts overlap in two labels.
The survivor IDs \(1024x+y\), in increasing order as little-endian unsigned
32-bit integers, have SHA-256
`ccf361c6c4e1c7168fe504dbd3a8cd57fa3ec4b3071eb83a0892a6e33db678d8`.
The diagonal method also paid for finding its 43 divisors. The control
already had the higher yield before charging for that extra work.

## Testing the other signs

Use three disjoint sets of integers from the same 1,024 by 1,024 layout,
with the specified m values below. Keep survivors through 16,411, drop the
Jacobi zeros and partition each row into four groups of 256 consecutive
columns. The 45 features F are the 30 signs and the 15 within-direction
products. For true prime indicator Y, fit once at \(m=46\)
\[
 w=\sum_i (Y_i-\overline Y_{\mathrm{group}(i)})F_i.
\]
Rank in each group by decreasing \(w\cdot F_i\) and then increasing column.
Take the first \(\lfloor s/10\rfloor\) of s eligible labels. For each other m
the code constructs and hashes the selection before evaluating the labels.
The score never serves as a prime certificate.

| m | Screened | Zeros | Eligible | Primes | Picks | Hits | Matched mean | Reference SD | z |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 46, fit | 201,660 | 39 | 201,621 | 58,763 | 18,350 | 5,549 | 5,347.74 | 58.68 | +3.43 |
| 64 | 201,983 | 42 | 201,941 | 48,720 | 18,338 | 4,480 | 4,422.92 | 55.23 | +1.03 |
| 82 | 201,933 | 38 | 201,895 | 41,337 | 18,351 | 3,768 | 3,757.75 | 52.15 | +0.20 |

Means and variances sum over independent uniform draws without replacement
in the fixed groups. For s available positions, t primes and k draws, the
mean is \(kt/s\) and the variance is \(kt(s-k)(s-t)/(s^2(s-1))\) when
\(s>1\). Each zero is a certified composite. For every eligible input the
base-three Proth criterion is exact since \(n=17\bmod24,\ uv<2^m\).
FLINT primality agreed for every chosen label. Direct Jacobi symbols
at the unreduced n matched the short formula for all probes on every
503rd screened label at each of the three reduced exponents.

The replay compiles its C++ helper in a temporary directory, uses a single
low-priority CPU thread and requires no GPU.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_predict.py
~~~
