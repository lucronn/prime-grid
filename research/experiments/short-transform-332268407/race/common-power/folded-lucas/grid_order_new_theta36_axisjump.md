# Reading a prime's position from an unweighted product

The new grid uses **6,815,744 distinct labels**, 18.58% fewer slots than
the [earlier two-round grid](grid_order_new_theta36_axisrounds.md).
The position of each candidate is encoded in the candidate's own low
bits. If the exact products below are available, 23 bits from them and
one final certificate give a **50.0251% lower bound** on success over
fresh draws with 65,536 rows per group. The earlier 53.3174% bound
used more positions and fewer independent starts.

I tested the cheap approximation on a deliberately composite grid
of 100,000,001-digit numbers. It picked a label with **2,429 distinct
verified prime divisors**. The exact products are both one by construction
and give no proposal. On fresh draws, even giving away every correction
through \(2^{65536}\) limits success to **20.158%** with 731 nominations
in the observation model below. The implemented exact recurrence still
requires exponential work. The one-year target remains open.

[Bounds and reduced experiments](grid_order_new_theta36_axisjump.py) ·
[Full-size negative control](grid_order_new_theta36_axisjumpcheck.py) ·
[Earlier weighted dilation equation](grid_order_new_theta36_weighted.md)

## Putting the address in the number

Use \(N=332192810,\ X=2^N,\ R=2^{22},\ W=9699690,\ Y=150000000\),
the [fresh certified product](grid_radial_seed.md#distribution-of-the-product)
q of 216,697 distinct 512-bit primes and \(L=\prod_{19<p\le Y}p\).
For the adaptive version use \(S=4Wq,\ r=1+S/2,\ K=\lceil X/S\rceil\).
In group \(g=0,1\) with m rows and width \(w_g\), draw each start
independently and uniformly in its indicated class
\[
 K\le A_{gi}<2K,\qquad A_{gi}\equiv L(gR+iw_g)\pmod{2R},
 \qquad 0\le i<m .
\]
Accept if \(\gcd(r+SA_{gi},L)=1\), trying at most 512 times and
aborting on exhaustion. Set
\[
 n_{gij}=r+S(A_{gi}+jL),\qquad 0\le j<w_g.
\]
All labels pass the same screen since the stride is SL. The numbers
\((n-r)/S\) occupy distinct residues modulo \(2R\), as L is odd and
\(mw_g\le R\). The [primorial bound](grid_order_new_theta36_screenyield.md)
gives \(L<2^{216442000}\) while \(K>2^{221243920}\), so
\(X<n<3X<q^3\). All labels are 5 modulo 8.

Write \(U(x)=\operatorname{lcm}\{a:1\le a\le x,\ a\text{ odd}\}\),
with \(U(0)=1\). The jump \(J(n)=U(n)/U(n-1)\) is p when n is a
positive power of an odd prime p and one otherwise. Compute the product
\[
             P_g=\prod_{i,j} J(n_{gij})\pmod{8R}.
\]
For any label that is a prime power the exponent must be odd, hence
its base is 5 modulo 8. Bit two of \(P_0\), counting from zero, gives
the parity of the number of prime powers in group zero. Choose that
group if odd and group one otherwise. Ask for bits 3 through 24 of
the chosen product. Decode the zero-based index
\[
 s=\left(\left\lfloor P_g/8\right\rfloor-\lfloor r/8\rfloor\right)
        (SL/8)^{-1}\bmod R.
\]
With one prime and no other prime powers in that group, \(P_g\equiv
r+SLs\bmod8R\) and \(s=iw_g+j\). Reject \(s\ge mw_g\). Otherwise
try the [order and discriminant certificate](grid_radial_order_tree.md#certificate)
at the indicated label with a fresh independent base.

For a fixed 44-bit reply use \(S=2Wq,\ r=1\) and add one to
\(gR+iw_g\) in the start congruence. Use \(mw_g<R\). Multiply
the jumps modulo \(4R\), choosing the sign of each final product to
make it one modulo four. Each group word \((P_g-1)/4\bmod R\)
now fits 22 bits. Choose group zero if its word is nonzero and group
one otherwise. Multiply the chosen word by \((SL/4)^{-1}\bmod R\)
and subtract one. Reject invalid indices. An empty group has word
zero and a singleton prime has nonzero word. The two signed products
are a single element of an abelian group of order \(2^{44}\).

## Success across fresh draws

| Reply | Rows per group | Widths | Total labels | Success above |
|---|---:|---:|---:|---:|
| Adaptive, 23 bits | 1,024 | 4,096 and 2,670 | 6,928,384 | 50.0085% |
| Adaptive, 23 bits | 32,768 | 128 and 80 | 6,815,744 | 50.0180% |
| Adaptive, 23 bits | 65,536 | 64 and 40 | 6,815,744 | 50.0251% |
| Fixed, 44 bits | 32,768 | 116 and 116 | 7,602,176 | 50.1044% |

Put \(C_y=\prod_{p\le y}p/(p-1)\). The number T of raw starts per
row exceeds \(2^a,\ a=221243896\). Complete periods give acceptance
\(H=C_{19}/C_Y\pm2^{-1000}\) since \(2RS\) is a unit modulo L.
The [directed product](grid_order_new_theta36_screenyield.py) gives
\(33.53087395208<C_Y<33.53087395218\). Use the resulting endpoints
\(H_-,H_+\). The label step as a raw start varies is \(2RS\).
Its small part divides \(8RW<2^{60}\) and any primitive quadratic
conductor supported there divides \(4W\), below the
[exception threshold](grid_radial_smooth_pnt.md). Thus the
[prime estimate](grid_affine_depth.md#prime-count-on-one-attempt)
for good q applies uniformly at every column. The label interval
length exceeds \(X/2\) and the endpoints lie between \(X/2\) and \(3X\).
Primality implies acceptance, giving the conditional bounds
\[
 p_-=\frac{C_{19}(1-2^{-59})}{(N+2)\log(2)H_+},\qquad
 p_+=\frac{C_{19}(1+2^{-58})}{N\log(2)H_-}<1.456227351\cdot10^{-7}.
\]

For two columns the difference is \(SL(j-i)\), with every prime
of the nonzero gap dividing WL. Except at primes dividing \(2RS\),
the forbidden classes coincide just at primes dividing L. Thus the
[fixed-gap Selberg bound](grid_order_new_theta36_stride.md#a-prime-pair-bound-for-fixed-stride)
at \(z=2^{110585000}\) gives a joint upper bound \(D=D_0+E\), where
\[
 D_0=\frac{2 C_{19}C_Y(1+2^{-492})^2}{H_-(\log z)^2},
 \qquad E=\frac{z^2(1+\log z)^2}{2^aH_-}.
\]
Here \(D<3.827158\cdot10^{-13}\). For width w the row singleton
probability is at least \(wp_- - w(w-1)D\) by the first two factorial
moments. Independence of the starts given q yields group bounds
\[
 s_w=m(wp_- -w(w-1)D)(1-wp_+)^{m-1},\quad
 e_w=\tfrac12(1+(1-2wp_+)^m),\quad b_w=(1-wp_+)^m
\]
for exactly one prime, even prime count and zero primes respectively.
The parity estimate multiplies the row parity expectations, all positive.
Use \(s_{w_0}+e_{w_0}s_{w_1}\) for the adaptive rule and replace e
by b for the fixed rule. Proper powers cost at most
\(2R(N+2)2^{(N+2)/2-a}/H_-<2^{-55147400}\), by counting possible
bases and exponents. Subtract \(2^{-40}\) in total for these, bad q,
witness misses and exhaustion. Even at 65,536 rows the last probability
is at most \(131072(1-H_-)^{512}<2^{-120}\).

### How many bits are necessary?

Give the selector q, the schedule and independent coins, with starts
revealed only through answers and one final nomination. For the
128 and 80 layout, any 22 adaptive bits allow at most R possible
nominations. If t of them are in a row it misses with probability
at least \(1-tp_+\ge (1-128p_+)^{t/128}\), by concavity of the
logarithm. Independence puts success below **45.708%**.

On the fixed layout, consider any product of preassigned slot tags
in an abelian group, one tag for each prime, with arbitrary decoding.
The [two-erasure bound](grid_order_new_theta36_axisrounds.md#why-43-fixed-xor-bits-fall-short)
applies verbatim with division by a known tag in place of XOR.
After removing a decoded tag and another representative, knowing
the old and new products and the decoded tag determines the other
tag uniquely. The bound includes the row multiple-prime charge
\(m\cdot116\cdot115D\). At group order at most \(2^{43}\) the
success ceiling is **48.936%**. Proper powers can be charged to the
same exceptional event for both directions. The signed products
above attain the 44-bit minimum in this model.

## Cost of the exact product

Define \(V(t)=\prod_{1\le i\le t,\ i\ {\rm odd}}i\bmod2^{25}\).
It is inexpensive even for 100-million-digit inputs. A complete
period multiplies to one by pairing inverses and multiplying the
four self-inverses. Keep 4,096 prefix products of the first odd
integers and the corresponding inverse sums modulo 4,096. For a
block translated by \(8192b\), the multiplier of each prefix is
\(1+8192b\sum i^{-1}\) because \(8192^2=0\bmod2^{25}\).
The full block inverse sum vanishes modulo 4,096 by pairing opposites.
Its product is one modulo 8,192, so raising it to the block count
also uses a linear formula.

Each odd n satisfies \(n=\prod_{d\mid n}J(n/d)\) by prime-power
multiplicities. Multiplying through t gives
\[
 U(t)=V(t)\left(\prod_{\substack{3\le d\le t\\d\ {\rm odd}}}
                  U(\lfloor t/d\rfloor)\right)^{-1}\pmod{2^{25}}.
\]
The replay groups equal quotients and caches recursive calls. Already
at the first full-sized endpoint, the odd d up to \(\sqrt t\)
give distinct quotients, more than \(2^{166096403}\) iterations.
Subtracting adjacent endpoints multiplicatively cancels every d
except divisors of n. The resulting approximation retains only
\(3\le d\le 2^b\) in
\[
 J(n)=n\left(\prod_{\substack{d\mid n\\d>1}}J(n/d)\right)^{-1}.
\]
The uncorrected product of the first group's labels is always one
modulo \(8R\). Their residues run through the coset of all numbers
5 modulo eight. The subgroup of units one modulo eight is cyclic
of order R, with product \(1+4R\) by inverse pairing. The multiplier
\(5^R\) is also \(1+4R\bmod8R\) by successive squaring.

## What a truncated calculation can predict

Give the selector the residue of every label modulo \(8R\), and at
every slot every nontrivial correction \(n=dp^e\) with
\(3\le d\le 2^b\), including d and the base prime modulo \(8R\).
Even revealing the full starts of all rows with such reports is
allowed. Unreported starts remain hidden. Grant q, independent coins,
arbitrary processing and binary success or failure on up to 731
nominations. This covers exact evaluation of the truncation and any
other use of these reports. It does not bound methods using other
arithmetic information from the starts.

| Cutoff b | Widths 128 and 80, success below | Widths 64 and 40, success below |
|---:|---:|---:|
| 1,024 | 0.971% | 0.487% |
| 65,536 | 40.680% | 20.158% |

A report requires every prime divisor of d to exceed Y. For
\(s=256,2048\) respectively define
\[
 T_b=\frac{1+(b+s)\log2}{C_Y(1-56/s)}.
\]
Then \(\sum_{d\le2^b,\ (d,WL)=1}1/d\le T_b\). To see this, restore a
multiplier h supported on primes through Y, weighting it by
\(1/(hC_Y)\). This is a probability law with
\(E\log_2h=\sum_{p\le Y}\log_2p/(p-1)\le56\). In each dyadic interval
\((2^{k-1},2^k]\) the primes divide the corresponding central binomial
coefficient, so the contribution is at most two. Markov puts mass
at least \(1-56/s\) below \(2^s\). The products dh have unique
decomposition and harmonic sum at most \(1+(b+s)\log2\).

Charge reports with \(e\ge2\) anywhere by
\(A=2^b\cdot 2R(N+2)2^{(N+2)/2-a}/H_-<2^{-55000000}\).
For a possible d we have \(\gcd(d,2RS)=1\). Requiring \(d\mid n_j\)
selects one class of raw starts modulo d. There are at least
\(2^{a-b-1}\) choices, with relative rounding cost below \(2^{-1000}\).
On that class \(n_j/d\) advances by \(2RS\). Brun–Titchmarsh bounds
the probability of a report in a width-w row by
\[
 u_w=A+w\frac{2C_{19}(1+2^{-492})(1+2^{-1000})T_b}
                   {(a-b-1)\log(2)H_-}.
\]

For \(i\ne j\), bound a prime \(n_i\) together with a report \(n_j=dp\).
On the same class, \(n_i\) advances by \(2RSd\). At primes dividing d
it is fixed nonzero since \(0<|i-j|<Y\). There is only one excluded
class there and at primes of L. The extra factor in the Selberg bound
is at most \(d/\varphi(d)\le\exp(b/(27(Y-1)))\). The rounding error
per d, divided by the original row length, remains E. Sum over d to
get a mixed pair bound
\[
 V_b=D_0\exp(b/(27(Y-1)))(1+2^{-1000})T_b+2^bE.
\]
Charge all rows containing both a prime and a report by a union bound.
For the remaining rows follow the path of 731 failures. Conditional
on all reported data, a slot on a silent row has prime probability at
most \(p_+/(1-u_w)\) by row independence. Hence total success is at most
\[
 m\sum_{w=w_0,w_1}w(w-1)V_b+731p_+/(1-\max_w u_w)+A+2^{-40}.
\]

## Full-size negative control

I used the [saved certified q](grid_radial_seed.md#full-size-run)
and the 64 and 40 layout. To make a check with known answers,
give each column j a disjoint product \(P_j\) of 2,429 consecutive
primes above Y. Two independent primality checks verified the
155,456 primes from 150,000,001 through 152,933,101. Put \(P=\prod P_j\).
A balanced CRT tree gave \(z=j\bmod P_j\) for each j.

Write \(F=2WqL\) and take \(A=(L-1)/2+Lt\), giving labels
\(1+F(1+2(t+j))\). Choose t with
\(2(t+z)=-1-F^{-1}\bmod P\). Lift near \(3X/(4F)\), then add
\(hP,\ 0\le h<2R\), to give each row its prescribed address class.
The replay checked every row class. The bit lengths of q, L, P and
F were 110,852,886, 216,386,815, 4,224,424 and 327,239,725.
All labels are between \(5X/4\) and \(7X/4\), putting their starts
inside the specified interval. All are one modulo L.

Every label in column j is divisible by \(P_j\), so every jump
is one. Even after removing any single prime power, at least 2,428
distinct primes above \(2^{27}\) remain. Any nontrivial correction
therefore needs \(d>2^{65556}\). The truncated products through
\(2^{65536}\) equal the raw products, **1 and 25,165,825**. I computed
both by 4,096-term blocks and again by direct multiplication of every
low word. The exact products give an invalid address. The truncated
ones select group one, slot 2,406,813, row 60,170, column 13, all
zero-based. The replay materialized that 332,192,811-bit integer
and verified division by the 65,987-bit \(P_{13}\). This constructed
failure tests the formula. The fresh-draw bounds use independent rows.

## Smaller experimental checks

The odd-product formula matched five million consecutive prefixes.
The cached recurrence matched every queried jump against an independent
prime-power sieve on 1,024 draws per method with \(W=6,\ q=257,\ X=2^{21}\),
\(L=35,\ R=8\), two rows per group and widths 3 and 2. All 465 adaptive
and 347 fixed singleton-prime cases decoded correctly. The adaptive
rule proved 677 primes overall and the fixed rule 502. Many short
labels are prime, so some multi-hit words work by chance. For adaptive
correction limits of 1, 31, 255 and 4,095, the numbers of proofs were
0, 110, 114 and 124.

On the full 6,815,744 positions at \(q=1048573,\ X=2^{54}\), \(W=6\),
\(L=35\), widths 128 and 80, a vector calculation verified every
address. This run used individual FLINT primality decisions and a
separate table of proper prime powers to supply the products.
The groups contained 485,493 and 304,413 primes and no proper powers.
The residues 0x8c581d and 0x711fd5 nominated the composite
33,871,908,542,634,013. Constructing the products by those decisions
took 1.418 CPU seconds. Direct testing proved 26,177,104,118,790,901
on attempt eight in 0.030 ms. No full-size random product was obtained.

### Sharing the LCM cache across the same ten labels

For each row of this table, draw the two groups with seed 2310, \(W=6\),
\(L=35\), \(R=8\), two rows per group and widths 3 and 2. Compute both
products modulo \(2^{25}\) with a cold cache per label or one cold cache
per draw. The direct check uses FLINT primality and checks composites
for proper powers with GMP. All 40 jumps and all eight products agreed
after reducing the prime bases modulo \(2^{25}\).

| \(\log_2 X\) | q | Per-label cache, ms | Shared cache, ms | Direct, ms |
|---:|---:|---:|---:|---:|
| 19 | 257 | 91.101 | 48.349 | 0.002 |
| 21 | 257 | 267.551 | 140.455 | 0.002 |
| 23 | 1,021 | 764.758 | 386.662 | 0.002 |
| 25 | 1,021 | 2,019.203 | 1,036.863 | 0.002 |

These are single-thread CPU medians across three runs of each Python
recurrence and 51 direct runs. Direct times are approximate at this
timer resolution. In the last draw sharing reduced the number of LCM
evaluations from 108,612 to 30,659. The first endpoint still requires
the full quotient loop described above.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_order_new_theta36_axisjump.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_order_new_theta36_axisjumpcheck.py
~~~
