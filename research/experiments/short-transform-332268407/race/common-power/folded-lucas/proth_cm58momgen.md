# Generating failure moments from short progressions and divisor tables

For the [waiting rule](proth_cm58renew.md) put
\(M=332192807,\ s_i=3073+6i,\ k_i=29s_i^2,\ n_i=1+2^M k_i\),
\(f_i=1-\varphi(n_i)/(n_i-1)\). Write \(w_i\) for the same positive
weight used there. Consider computing \(f_i^j\) or
\((w_i/2^{140})f_i^j\) for any fixed integer \(j\ge1\).

Short congruence sums approximate all first terms at once with
**less than 2.7 total absolute error** for the unweighted inputs.
The approximation assigns zero to every survivor. On the
actual interval, a polynomial in \(s_i\) generating either
term to absolute error at most \(1/(16\cdot64^j)\) needs degree
at least **443,222**. A sum indexed by arbitrary chosen divisors
of \(k_i\), with one constant per divisor, needs **315,600**
distinct divisors above 29. Even the complete periodic divisor
tables below at period 89,088,000 give 7,003 pairs of labels
with equal inputs but substantially different first moments
in aggregate. [Replay](proth_cm58momgen.py)

These tests include labels with known small factors. They concern
termwise generation on the original pool or reuse across subsets.
A rule specific to the survivors, a direct modular evaluation, or
a calculation specific to a single whole-pool sum remains open.

## A bound on the entire rough contribution

Take \(46\,995\,891\le i<66\,462\,439\), a block of
\(H=19\,466\,548\) labels. Here \(2^{28}<s_i<2^{29}\) and
\(2^{61}<k_i<2^{62}\). Retain the 2,973,056 labels with \(s_i\)
prime. Define the following disjoint groups.

* The 697,397 rough labels have no prime factor of \(n_i\)
  through \(2^{21}\).
* The 317,001 high labels have \(w_i\ge2^{139}\) and at least
  one factor \(31,37,47,59,61\) of \(n_i\).

For a rough label the union bound on nonunits gives
\(f_i\le\sum_{p\mid n_i}1/p\), summing over distinct primes.
For \(2^b<p<2^{b+1}\) let
\[
 m_b=\begin{cases}2\lceil H/2^b\rceil&b<29,\\1&b\ge29.\end{cases}
\]
A prime meets at most \(m_b\) labels by the two progressions
for \(s_i\bmod p\). Above \(2^{29}\) a common prime would divide
\(|i-i'|\) or \(3073+3(i+i')\), both smaller than this bound
by [the sharing identity](proth_diffusion_fareysharing.md).
Every prime in the band divides \(\binom{2^{b+1}}{2^b}\),
so the number in the band is below \(2^{b+1}/b\).
There are fewer than \((M+62)/51\) factors above \(2^{51}\)
per label by size. Consequently
\[
  \sum_{\rm rough} f_i <
  \sum_{b=21}^{50}\frac{2m_b}{b}+
          \frac{H(M+62)}{51\cdot 2^{51}} <5.474155 .
\]
At most 1,401 rough labels have \(f_i\ge1/256\). Call the
others low. This argument requires no assumptions on prime supply.

## A short approximation in the reals

Let \(Y=2^{24}\) and generate
\[
 d_i=1-\prod_{p\le Y,\ p\mid n_i}(1-1/p)
\]
by multiplying the two root progressions for each split prime.
Euler's product and the normalization by \(n_i-1\) give
\[
   -1/(n_i-1)\ \le\ f_i-d_i\ \le\
                  \sum_{p>Y,\ p\mid n_i}1/p .
\]
Repeat the bound above with \(H=2^{26}\), bands \(24\le b<53\),
and \(M+63\) bits per label. It gives \(2.69996261\) rounded up,
and the sum of normalization errors is below \(2^{-100}\).
Hence on the **whole original interval**
\[
  \sum_i |f_i-d_i|<2.7,\qquad
  \sum_i |f_i^j-d_i^j|<2.7j.
\]
The second inequality follows by factoring the difference of
powers. The normalized weighted error is at most \(5/4\) times
that bound. This approximation includes all labels at once.

On the [13,876,596 survivors](proth_cm58lowpart.md) every
\(d_i=0\). For a uniformly chosen survivor a uniform residue
draw fails with probability below \(1.946\cdot10^{-7}\).
By the union bound, even 2,569,740 such draws at the chosen
label have probability below one half of detecting a nonunit.
This is an average over the starting label.

A separate pointwise bound gives a small real tail even with
the original unscaled weights. For a survivor list the distinct
prime factors \(p_1<p_2<\cdots\) of its candidate. Every prime
splits, meaning \((-58/p)=1\). For
\(W=8\cdot3\cdot5\cdot7\cdot29=24360\) this restricts the primes
to 2,688 invertible classes modulo \(W\), since
\((-58/p)=(-2/p)(p/29)\). Thus
\(j\le2688(1+(p_j-Y)/W)\), so \(p_j>A+9j\) for \(A=Y-W\).
There are at most \(K=\lfloor(M+63)/24\rfloor\) factors.
Using \((1-1/p_j)^9\ge1-9/p_j\) and telescoping gives
\[
  \left(\frac{\varphi(n_i)}{n_i}\right)^9
       \ge \frac{A}{A+9K} > (63/80)^9,\qquad f_i<17/80.
\]
Therefore on any subset of these survivors the weighted real
waiting sum after degree 65 has tail
\[
 \sum_i w_i\sum_{j\ge66} f_i^j
 < 2.7\cdot(5/4)\,2^{140}\frac{(17/80)^{65}}{1-17/80}
 < 0.114 .
\]
The prime locator needs a two-adic residue. The [finite truncation
test](proth_cm58renew.md) shows why this real accuracy does not
supply that residue. The real approximation's zero value for
every survivor also gives no ranking within that group.

## Counting forced changes of sign

At a high label a witnessed factor \(p\le61\) gives
\(f_i\ge(n_i/p-1)/(n_i-1)>1/64\). The weight formula with
field size \(2^{26}+15\) gives \(0<w_i/2^{140}<5/4\).
For either choice of term \(g_i\),
\[
  64^j g_i>1/2\quad\text{at high labels},\qquad
  64^j g_i<5/16\quad\text{at low labels}.
\]
Hence an approximation at the claimed accuracy lies strictly
on the correct side of \(3/8\) after scaling by \(64^j\).

Group by \(s_i\bmod L\), equivalently \(i\bmod L/\gcd(6,L)\).
In increasing order within each class retain just high and
rough labels. Count changes of type. Dropping one unknown
exception from the rough group costs at most two changes, or
one when a class has size at most two. Also sum the smaller of
the two group sizes in each class. This gives the minimum number
of errors for a constant prediction by class, up to a loss of
at most 1,401. Both final columns give lower bounds.

| \(L\) | Stride | Raw changes | Forced changes | Constant errors |
|---:|---:|---:|---:|---:|
| 1 | 1 | 446,024 | 443,222 | 315,600 |
| 256 | 128 | 444,766 | 441,964 | 315,600 |
| 87,000 | 14,500 | 444,655 | 441,853 | 315,598 |
| 262,144 | 131,072 | 388,842 | 386,040 | 293,507 |
| 89,088,000 | 14,848,000 | 7,003 | 5,602 | 5,602 |

Each change forces a distinct real root of a shifted polynomial.
For a different polynomial per class, the sum of their degrees
must reach the changes bound. For a rational function \(P/Q\)
defined at the labels one can instead charge at most
\(\max(\deg P,\deg Q)+\deg Q\) changes per class by considering
\((64^jP-3Q/8)Q\). For an additive scheme producing every
prefix to half the displayed termwise tolerance, differencing
two successive approximations gives the same termwise accuracy.

## What the divisor tables reveal

At each of \(s_i,k_i,2^M k_i\) supply the full table
\[
 T_L(x)_{a,b}=\#\{d\mid x:\ d\equiv a,\ x/d\equiv b\bmod L\}.
\]
The [periodic Lambert model](proth_cm58lambert.md) includes
every sum of an arbitrary periodic function of the divisor and
its complementary divisor. Here every divisor of \(2^M k_i\)
is \(2^a29^b s_i^c\), with \(0\le a\le M,\ 0\le b\le1,\
0\le c\le2\). The ranges for the other inputs are restrictions.
All three tables therefore depend only on \(s_i\bmod L\).
The statement also permits arbitrary simultaneous periods
dividing \(L\). The common exponent can enter the decoder.

Short tests \([d\mid k_i]\) for \(d<281978419\) give only the
constant answers for \(d=1,29\) and zero otherwise. Even adding
arbitrary larger tests, every extra nonconstant answer can
change only one label in this prime-multiplier set, because
\(s_i\) is its only possible prime factor other than 29.
Thus the constant-error column lower-bounds the number of
extra divisors required, even with arbitrary decoding. For
tests on \(2^M k_i\), strip the power of two first.

At the last period, take the 7,003 disjoint pairs identified by
the replay. Use their high sides as one subset and their rough
sides as the other. Their table multisets coincide exactly.
For \(j=1\) the difference of the two sums of the normalized
weighted terms exceeds
\[
           7003/128-(5/4)\cdot5.474155 >47.8 .
\]
For unweighted terms it exceeds \(7003/64-5.474155>103.9\).
An aggregate using just these multisets loses this distinction.
Including the full label weights separately may reveal the labels.

## Validation

At exponent 19, the sieve approximation with cutoff 256 passed
direct checks of powers 1, 2 and 5 against FLINT totients and
factorizations for all 512 initial labels.

A progression sieve for the prime multipliers and modular square
roots for the factors produced the tags. Each root was checked
with the alternative exponent \(4^{166096403}\). A forward scan
reproduced both edge rows of raw changes. FLINT verified all
14,006 paired prime multipliers. Direct substitution verified
each paired high witness and all trial primes on eight paired
rough labels. The SHA-256 of tags in increasing index order
(rough 1, high 2, all others 0) was

~~~text
960b2d24714c210699f6274bdadb12edd2eaac190010e877d72ec1bc9b74392f
~~~

The final nice-19 single-thread replay used 1.87 CPU seconds,
1.90 elapsed and 83,132,416 peak resident bytes. Pilots were
additional. No GPU or Colab use.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_cm58momgen.py
~~~
