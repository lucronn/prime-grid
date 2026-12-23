# Checking the extra hits on the Prime Grid diagonal

The original rule kept every number with an odd count of representations as a sum of two squares. On **79,874 eligible numbers**, it kept 16,830 primes and 2,723 composites. Grouping the representations by the power of two in the even coordinate removed all 2,723 composites. Prime Grid and FLINT agreed on every decision. The viewer's ordinary sieve ran faster. The cost of finding the representations at 100 million digits still prevents a practical search.

[Diagonal image](<../../../../../figures/Two false hits on the diagonal.png>) · [Viewer](<../../../../../../Explore Prime Grid.html>) · [Replay](grid_parallel_sqjointlevels.py) · [Plot](grid_parallel_sqjointlevels_picture.py)

## Reproduce the pattern

At width 32,767 start at 1 and take \(k=2u^2\) steps up and left for \(1\le u\le90\) with \(3\nmid u\). Each step adds 32,768, giving \(n=1+(256u)^2\). The replay runs the viewer's own diagonal scanner and checks the reflected pixels in the bottom half. The two halves repeat the same values, so each pair supplies one sample.

Write \(C\) for the number of positive representations \(n=x^2+y^2\) with x odd. The original pattern marks nine of the 60 samples. Here are the only two composite marks. The final column lists the largest powers of two dividing y, including repetitions.

| Steps from 1 | Number | Factorization | Powers of two |
|---:|---:|---|---|
| 968 | 31,719,425 | \(5^2\cdot1268777\) | 4, 8, 512 |
| 1,568 | 51,380,225 | \(5^2\cdot13^2\cdot12161\) | 4 four times, 8 three times, 16, 1024 |

The two values of u are 22 and 28, or \(-3,3\bmod25\). Both solve \(1+256^2u^2=0\bmod25\). The seven primes occur at steps 2, 800, 1,250, 3,200, 6,962, 8,450 and 10,082. Each has only the displayed representation with \(x=1\).

## An exact test under a size bound

Suppose \(n=X^2+Y^2=17\bmod24\), X odd, \(\gcd(X,Y)=1\), \(2^m\mid Y\), \(m\ge3\). Impose the strict bound
\[
 n<(1+2^{2m})(1+2^{2m-2})^2 .
\]
For each \(d\ge2\) let \(w_d\) be the parity of the number of representations counted by C with \(\nu_2(y)=d\). Every y is divisible by four. Then
\[
 n\text{ prime}\quad\Longleftrightarrow\quad
 C\equiv1\bmod2\quad\text{and}\quad w_2=\cdots=w_{m-1}=0 .
\]

Every prime dividing n is one modulo four by primitivity. Also n is a nonsquare modulo three. Gaussian factorization gives \(C=\tfrac12\prod_{q\mid n}(e_q+1)\) with \(e_q=\nu_q(n)\). For each q, distribute the \(e_q\) copies between its two conjugates. Identify overall conjugation, since signs and the choice of odd coordinate are fixed. The nonsquare assumption excludes a fixed real direction.

When C is odd there is just one odd exponent \(e_p\), congruent to one modulo four. Write \(n=p s^2\), \(p=a^2+b^2\), a odd and b even. Then \(p=1\bmod8\), so \(d_0=\nu_2(b)\ge2\).

**The first odd group is exactly \(d_0\).** Choose the orientation with more copies of \(a+ib\) than of its conjugate. There are \((e_p+1)/2\) such choices, an odd number. For each one, this part of the product is \(A+iB\) with A odd and \(\nu_2(B)=d_0\). Removing conjugate pairs leaves an odd power, whose linear imaginary term has valuation \(d_0\) and all higher terms are divisible by \(2^{3d_0}\).

Pair the allocations of all other primes by conjugation. For \(U\pm iV\), U odd and V even, the two imaginary coordinates are \(BU\pm AV\). When \(\nu_2(V)<d_0\), both have that smaller valuation. When it exceeds \(d_0\), both have valuation \(d_0\). At equality, both valuations exceed \(d_0\). Each pair contributes even counts through \(d_0\). The sole unpaired allocation has \(V=0\) and contributes once at \(d_0\). This proves the assertion across all orientations.

If all low parities vanish, \(2^m\mid b\). The primitive representation uses only one conjugate above each prime. Up to conjugation and sign it has the form
\[
 X+iY=(a+ib)(c+it)^2,\qquad c^2+t^2=s,\quad c\ \text{odd}.
\]
Indeed the odd coordinate fixes the unit up to sign, and multiplication of the square root by i can exchange its coordinates. The imaginary part gives \(2^m\mid2act\), hence \(2^{m-1}\mid t\). If \(s>1\), primitivity forces \(t\ne0\). Then \(p\ge1+2^{2m}\) and \(s\ge1+2^{2m-2}\), contradicting the bound. A prime has \(C=1\) and its known representation supplies only a high group.

The strict inequality matters. At equality \((1+2^m i)(1+2^{m-1}i)^2\) gives passing composites for \(m=4,8\), respectively 1,085,825 and 17,594,602,061,825. At \(m=3\), \(6425=5^2+80^2=67^2+44^2\) illustrates failure when dropping coprimality or divisibility, respectively.

## Experiments and controls

The dense experiment first enumerates all distinct eligible n below \(2^{24}\) at \(m=5\), using only X and Y. It then runs a shared binary calculation on the entire \(17\bmod24\) progression and reads those positions. Of the 2,723 composite odd counts, 2,301 first have odd parity at \(d=2\), 386 at 3 and 36 at 4. Independent factorization and a prime sum-of-squares construction recovered the same first odd group every time. The smallest repeated prime was 5 in 1,902 cases and never exceeded 773 in the sample.

| Method | Median CPU ms over five runs |
|---|---:|
| Binary groups on the whole progression, then select indices | 3.421 |
| Ordinary integer counts on that progression, then select \(C=1\) | 3.267 |
| FLINT primality calls on the 79,874 selected integers | 7.160 |
| Prime Grid progression sieve on all 699,050 entries | 2.360 |

These are local implementation timings. They exclude process startup, generating the common selection, and checking the results. The viewer timing uses a warm Node process and ends before gathering selected values. Plain \(C=1\) also characterizes primes under primitivity and nonsquareness by the same product formula.

For \(n=1+Y^2\) the sparse implementation can read one number without filling the grid. At depth d choose the unique sign of x giving \(x=1+2^{2d-1}t\), possible since \(x^2=1\bmod 4^d\). Test whether
\[
 v^2=(n-1)/4^d-t-4^{d-1}t^2 .
\]
For \(d<m\), v must be odd. Hence t is odd and \(t=(n-1)/4^d-1-4^{d-1}\bmod8\). At \(d=m\) include all remaining depths by accepting every positive square. On the 60 diagonal samples this took 28,859 square checks and 2.158 ms compared with 0.006 ms for FLINT. An unrestricted enumeration of each circle agreed on every bit.

## What transfers to 100 million digits

The [previous family](grid_parallel_sqtheta.md) has \(X=1\), \(Y=2^{55609604}Lj\), \(2^{332192818}<n<2^{332192876}\). Taking \(m=55365480\) suffices because \(6m-4=332192876\). The replay regenerated the scale and matched every row of the [saved sieve](grid_parallel_sqtheta.csv). It confirmed all **5,051 previous exclusions**. This leaves 700,750,247 candidates with unknown primality.

For each excluded label a known prime \(q\parallel n\) has a quadratic nonresidue witness \(5\le r\le37\), meaning \((q/r)=-1\) for prime r. Even after the largest allowed denominator, \(r\mid Y\). Hence \(n/q\) is a nonsquare modulo r. At least two prime exponents are odd, forcing C even. This certifies a zero total parity directly. In addition the saved rotation \(A^2+B^2=q^2\) gives a second representation with \(y=|B\pm AY|/q\) for the integral sign. Its depth is \(\nu_2(B)\). Depths 2 through 9 occurred 2,505, 1,177, 710, 401, 154, 56, 29 and 19 times. These are individual representations, with full group parities undetermined. This check reuses known factors and adds zero new exclusions.

Over the binary field write \(D(z)=\sum_{j>0,\ (j,6)=1}z^{j^2}\). Then \(w_d=[z^n]D(z)D(z^{4^d})\), since neither coordinate is divisible by three. A shared calculation can XOR independent uniform 128-bit tags for low groups and keep the total parity separately. At a fixed composite with odd C, condition on all tags except one odd group. The remaining uniform tag gives collision probability \(2^{-128}\). The union bound over the fixed family is at most \(2.06\cdot10^{-30}\). The replay uses fixed small test vectors for the code path. Any probabilistic pass would still require a deterministic proof such as the [base-three criterion](grid_parallel_sqtheta.md).

The direct read at \(d=2\) alone tests one signed x every 64 integers between \(-Y\) and Y, over \(2^{166096404}\) checks per candidate. The tag trick compresses the output and leaves this cost intact. This bound is specific to the implemented scan. The [shared modular test](grid_parallel_sqjointtorus.md) on a different family also lost to individual tests on the reduced inputs.

The [historical T4 comparison](../../broad-screen/cuda/summary.json) replays to 1,546,929 tests and 110,663 GPU-years under independent equal odds, 365-day years and the fastest short benchmark for the leading [Mersenne exponent](../../broad-screen/ranking.json). This extrapolation supplies no ETA for the grid candidates.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_sqjointlevels.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with matplotlib==3.11.2 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_sqjointlevels_picture.py
~~~
