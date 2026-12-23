# Which early color patterns can a prime produce?

A 273-bit Proth prime produced **every one of the 65,536 binary
images** of its 16 digits in the first 833,331 equivalent base-three
tests. The terminal value was the same in every test. This gives a
counterexample to treating an early image as a necessary consequence
of the terminal value alone.

For a prime in the [prize grid](grid_affine_word_bands.md), every
possible 256-color image of all **16,777,216** digits occurs at any
fixed positive exponent of at most 4,096 bits, over equivalent choices
of the starting base. Even three complete four-color images at
different such exponents can be specified jointly. This includes
every overlap count, position and crosshair computed from those images.

The qualifier about the starting base matters. This result concerns a
rule required to retain primes for **every** allowed variant. A
predictor specialized to the ordinary unmodified base 3 is a separate
experiment. The [literal-base holdouts](grid_affine_word_predict.md)
use precisely that restriction. Neither calculation assumes a
distribution of residues at composite labels.

[Replay](grid_affine_word_pixels.py) ·
[Terminal value](grid_affine_word_orientation.md) ·
[Earlier single-output bit result](proth_diffusion_cosets.md)

## Two ways to keep an exact test

Take \(n=1+2^s b^D=1+2^K u^D\), \(D=2^{24}\), \(s=16k\),
\(b=2^h u,\ K=hD+s\) and \(m=4\gcd(s,D)=2^\ell\).
Let \(E=(n-1)/m\) and T be the two-digit target for \(3^E\).

* For any unit w take \(z=3w^m\). If n is prime then \(z^E=T\)
  by Fermat. Conversely a pass forces \(z^{(n-1)/2}=-1\), which
  proves primality by the Proth size condition. The original test
  is \(w=1\). Here the observations are colors of \(z^a\) for distinct
  positive a and, if desired, of w.
* Alternatively compute \(w^a\) and \((3/w)^a\). Their product is
  exactly \(3^a\) **at every modulus**. Observe colors of the two
  individual arrays. Reading their product gives a different model.
  Both arrays at a given exponent count separately toward the budget.

The rule can use n, precomputed data independent of w, private coins
and the previous responses to choose each new observation. Repeated
reads of a cell use the same answer. The choice of w is hidden except
for stated observations. Free access to w can enforce correlations
absent from this model.

For the first construction at \(a=2^j u^D\), the same joint values
of \(z^a\) are attainable using only base three and multiplying each
exponent by a common \(q=1+mr\). Indeed at a prime \(3^{u^D}\) has exact order
\(2^K\). The powers \(3^{m u^D r}\) therefore run through all
\(2^{K-\ell}\) possible \(w^{m u^D}\). Further squares retain the
same correspondence. Every positive q of that form gives the same
target, with the full two-part of the exponent preserved.

## How many observations fit?

Use the mixed radices \(B_i=W_{i+1}/W_i\) with
\(W_i=b^i2^{\lceil si/D\rceil}\). For C equal colors take the high
part of each digit with \(L_i=B_i/C\) values per bin. Take \(L_i\)
even and at least 16. For a nonzero residue X use the unsigned digits
of \(X-1\). The native signed convention is handled below.

Let A be the largest exponent queried. At a hypothetical prime \(p=n\),
every assignment to the selected cells is possible when
\[
 \boxed{\quad
 \log_2(m A)+1+
 \sum_{\text{cells }i}\log_2\left(\frac{C}{1/2-7/L_i}\right)
 < \tfrac12\log_2 p .
 \quad}                                                    \tag{1}
\]
The sum counts cells across all arrays. Choose the encoding and
resolution for each array in advance. The same sufficient inequality
works for either construction individually.

These are conservative capacities for all 81 rows and all even columns.
The second column allows all positive exponents below \(2^{4096}\).
The third goes through the largest leading half of \(u^D\), rounding
up its bit length. The last two columns allow the full odd exponent
and another eight squarings, respectively.

| Colors | Early | Halfway through odd part | Odd part | Eight later |
|---:|---:|---:|---:|---:|
| 2 | 83,047,104 | 41,124,792 | 17,757 | 17,753 |
| 4 | 55,364,327 | 27,416,326 | 11,838 | 11,835 |
| 8 | 41,522,633 | 20,561,941 | 8,878 | 8,876 |
| 16 | 33,217,225 | 16,449,116 | 7,102 | 7,101 |
| 256 | 18,443,696 | 9,133,288 | 3,943 | 3,942 |

For early powers the replay uses \(\tfrac12\log_2 p>166102003\),
\(\ell\le25\) and \(b\ge913408\). The longest halfway prefix has
at most 83,850,573 bits. For the later columns subtract the actual
\(D\log_2 u\) from each row's half-length. The worst shift term is
\(\min_k(8k-v_2(k))=15\) at \(k=2\). At the odd part the remaining
budget exceeds 35,515 bits even at \(b=1045504\), the worst row.
The replay uses interval logarithms and never expands a prize label.

## A consequence for early rejection

For any fixed label and path through an adaptive rule, freeze its
queries and chosen answers. If the label is prime and (1) holds,
some allowed w realizes that path. Hence a rule proven to retain
primes for every w must accept **every consistent transcript** at
each prime label. An algorithm that finds a rejecting transcript for
such a rule can replay it using synthetic pixels and the label alone.
One replay may miss a rejection. Finding a rejecting transcript may
itself be expensive.

In particular, if a single rule sees only the colors, has the same
queries available for a whole group and rejects even one consistent
pattern, its soundness for all variants would imply the entire group
is composite. The result rules out deriving a nontrivial pixel veto
solely from the fact that every variant must reach T. It leaves
methods using the specific unmasked trajectory or additional
label-dependent mathematics open.

## Proof of support

Assume \(p=n\) prime. Write \(y=X-1\) in \([0,p-2]\).
Fix the color v at position i and put
\[
 Q=(p-1)/W_{i+1},\qquad N=(p-1)/C,\qquad J=N/L_i .
\]
The affine coordinate \(t=Qy-vN+Q-1\bmod p\) lies in \([0,N)\)
exactly for this color. Indeed, writing
\(y=hW_{i+1}+vL_iW_i+l\), \(0\le l<L_iW_i\), gives
\(t=Ql+Q-1-h\). It fills that interval bijectively as h and l vary.
The bucket \(\lfloor t/J\rfloor\) is the low part of the same digit.
The extra field point \(y=p-1\) lies outside every such interval.

Put \(H=(L_i/2-5)J\) and use the triangular weight
\[
 f(t)=\max(0,1-|t-N/2|/H)
\]
on canonical t. It is supported in the required interval and only
where the low part lies in \([5,L_i-6]\). Its normalized Fourier
coefficients on the p-point field have absolute sum one. In fact f
is a translate of the autocorrelation of an interval of H points
divided by H. Before translation the coefficients are nonnegative
and sum to the peak value one. The affine change to y preserves
that absolute sum.

For a fixed low part j, regardless of all other digits, f is bounded
below by
\[
 \frac{\max(0,\min(j-5,L_i-6-j))}{L_i/2-5}.
\]
Averaging this expression over j gives \(1/2-6/L_i\). Under a
uniform field point for each distinct array, conditional on avoiding
its extra point, all the digits in that array are independent.
Use the lower bounds before multiplying, since the triangular
weights can depend on other digits. Thus the reference mean of the
product is at least
\[
 (1-1/p)^{\#\text{arrays}}\prod_i \frac{1/2-6/L_i}{C}
 \ \ge\ \prod_i\frac{1/2-7/L_i}{C}.
\]

Expand the product in normalized Fourier series and collect the
net frequency for each array. The total absolute coefficient sum
is at most one. Terms with all net frequencies zero give exactly
the reference mean. Substitute the actual arrays with uniform
nonzero w. In the first construction every other term has a
nonconstant phase consisting of distinct monomials
\(3^a w^{ma}\) and possibly w. Its degree d is at most mA.
Condition (1) implies \(mA<\sqrt p\). The additive polynomial
Weil bound on the complete sum, omitting w zero, gives absolute
mean at most \(((d-1)\sqrt p+1)/(p-1)\).

For the product construction the monomials are \(w^a\) and
\(3^a w^{-a}\). With only one sign invert w if needed and use the
same polynomial bound. With both signs there are two poles of
orders at most A and prime to p. The additive Weil bound on the
projective line minus the poles gives at most \(2A\sqrt p/(p-1)\)
after normalization. In both constructions the error is at most
\(2mA/\sqrt p\), strictly smaller than the reference lower bound
by (1). The product therefore has positive mean, proving existence.
This argument proves support. It does not assign equal probabilities
to the possible images.

## Carry and tie check for native arrays

With the [native carry convention](grid_affine_word_carry.md),
\(|x_i|\le B_i/2+3[i=0]\). For the canonical comparison use
\(y=(X+\sum_i W_i B_i/2)\bmod p\). The preceding Fourier argument
uses this translation in place of subtracting one. Exclude the same
extra point. Let \(c_i\) be digit i of y minus \(B_i/2\).
Then \(\sum_i(x_i-c_i)W_i=q p\), so there are integral carries
\(r_{-1}=-q,\ r_{D-1}=q\) with
\[
 x_i-c_i+r_{i-1}=B_i r_i.
\]
Their maximum magnitude R obeys \(R\le1+(3+R)/\min_i B_i\), so
\(R\le1\). At a guarded low part the canonical digit is at least
five units from either extreme. Hence \(|x_i-c_i|\le B_i-2\),
forcing \(r_i=0\) and \(|x_i-c_i|\le1\). The high color of
\(x_i+B_i/2\) agrees with the canonical one even on the first
digit. Use clipping or wrapping into the C-color alphabet at ties.
Separate extra symbols for out-of-range digits would change the claim.

## Checks

* The [script](grid_affine_word_pixels.py) checked the interval
  and triangle on 1,384,478 cases. It enumerated 152,295 signed
  vectors, including all permitted corrections to the first digit.
  All 252,852 guarded colors agreed. Outside the guards 23,096 raw
  shifted high parts differed.
* At the auxiliary prime 1,179,649, with radices 1,536 and 768, all
  16 binary images of two two-digit shares occurred. Three powers
  of \(3w^4\) produced all 64 possible joint words, with 17,904 to
  18,876 units per word. This example tests the character-sum setup.
* For the prime \(p=1+2^8(23\cdot2^{12})^{16}\), FLINT and the
  ordinary Proth test agreed. Put \(A=23^{16}\). Starting with
  \(3^A\), multiply by \(3^{32A}\) at each step. The last new
  binary image appeared at exponent \(26666561 A\). Independent
  modular powers every 4,096 positions and at the last image checked
  the recurrence and terminal equality. Inequality (1) also covers
  all \(4^{16}\) four-color images with over nine bits to spare.
  The four-color assertion uses the bound, while the binary images
  were explicitly observed.

For four particular images the replay independently evaluated both
the displayed power and the full terminal power by GMP. In the table
the leftmost bit is the least significant digit, colored one when
its value is in the upper half of its radix.

| Image of \(3^{qA}\) | First multiplier q |
|---|---:|
| 0000000000000000 | 629,185 |
| 1111111111111111 | 2,430,337 |
| 0101010101010101 | 4,404,929 |
| 1010101010101010 | 5,023,937 |

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_affine_word_pixels.py
~~~
