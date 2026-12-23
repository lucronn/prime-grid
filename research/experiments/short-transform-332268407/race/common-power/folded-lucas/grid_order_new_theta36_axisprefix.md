# One binary prefix series for the entire search

On the [two long progressions](grid_order_new_theta36_circle.md) with
45 million reduced labels, the 52-bit sum yielded
[no proposal](grid_order_new_theta36_spacing.py). With the same first
progression, 26 adaptive binary reads located **226,582,736,017,597**.
The order proof and FLINT both confirmed primality. This took 223.371 ms.
Testing from the beginning took 0.362 ms to prove a different prime.

For fresh prize-size inputs the supported schedules use **one fixed
series per draw**, one coefficient per decision and at most one final
proof. Only one group ever needs screening. The conditional bounds below
assume all required coefficients can be obtained. The original dense reader
would allocate more than \(2^{332192806}\) bits at the prize size.

In a [same-run comparison](grid_order_new_theta36_axisperiod.md),
reusing all 26 answers cut the reduced search from 188.211 to 23.027 ms.
The direct search took 0.349 ms. A [sparse sweep](grid_order_new_theta36_axissparse.md)
also handles large strides with limited storage. At full digit length
it would still need more than \(2^{166096415}\) coordinate visits.

Two attempts to predict the answers illustrate the limits of partial
information. [Folding the stride](grid_order_new_theta36_axisbridge.md)
can produce opposite answers with the same endpoint and 3,473 low
stride bits. In the 23-read plan, a rule given only the stride, q
and the [ten screening maps](grid_order_new_theta36_axisbypass.md)
through \(2^{28}\) needs at least 20 more binary answers to reach
50% success with one nomination.

The [two-round search](grid_order_new_theta36_axisrounds.md) builds
the screen into the common stride. The second answer gives an address
in one of two groups. A [three-start version](grid_order_new_theta36_axispilot.md)
uses independent strides and a screen on the chosen line. Other tests
bounded selection from [rounded inputs](grid_order_new_theta36_axisends.md)
and counted [horizontal strips](grid_order_new_theta36_axisstrip.md)
in one operation per strip.

[Bounds and reduced replay](grid_order_new_theta36_axisprefix.py) ·
[Binary reader](grid_order_new_theta36_axisprefix.cpp) ·
[Exact prime interval alternative](grid_order_new_theta36_axisinterval.md)

| Maximum reads k | Additional screen through Y | Width multiplier u | Positions in ten groups | Success above |
|---:|---:|---:|---:|---:|
| 26 | none | 1 | 52,838,896 | 54.5449% |
| 25 | 127 | 1.5019 | 44,498,484 | 50.9600% |
| 24 | 16,384 | 2.9586 | 44,120,056 | 50.7077% |
| 23 | 150,000,000 | 5.7345 | 43,355,257 | 50.2332% |
| 22 | \(2^{55}\) | 11.6 | 43,629,445 | 50.2012% |

The last row buys one bit at a high cost. At a rough prime count
\(Y/\log Y\) and [21.188 µs per residue pair](grid_order_new_theta36_axisreduce.md)
the coefficient reductions alone would take about 635 CPU-years when
the screen runs. The timing came from a 50-bit block. The first row
avoids these reductions, leaving about 14 days per bit even if the
entire year could go to reading the series.

## Sampling and decisions

Use the [long-stride draw](grid_order_new_theta36_circle.md#one-series-and-two-starts)
with \(N=332192810,\ X=2^N,\ W=9699690,\ S=4Wq,\ r=1+S/2\),
\(K=\lceil X/S\rceil\) and a fresh certified q from the linked
512-bit plan. Choose one uniform \(B\in[2K,3K)\) and ten independent
uniform starts \(A_i\in[K,2K)\), all integral. Group i, numbered from
one, has capacity \(c_i=2^{k-i}\) and width
\(w_i=\min(19350000,\lfloor u c_i\rfloor)\). Its labels are
\[
 n_{i,j}=r+S(A_i+jB),\qquad 0\le j<w_i .
\]
The largest is below \(2^{27}X<q^3\). Put \(b_i=(n_{i,0}-13)/24\)
and \(d=SB/24\). Over the binary field use
\[
 E(t)=\prod_{m\ge1}(1-t^m),\qquad F(t)=E(t)^{13}/(1+t^d).
\]
Since \(0\le b_i<d\), the parity of marks in the first h slots
is a single coefficient \([t^{b_i+(h-1)d}]F\) for \(h>0\).
At zero length return zero. The [mark identity](grid_order_new_theta36_line.md#which-coefficient-to-read)
includes every prime and certain products of primes and squares.

Query each entire group until the first odd answer, or fail after
ten even answers. On that group only, list indices that survive
screening through Y, in increasing order. Without a screen use
every index. If there are more than \(c_i\) survivors keep a uniform
subset of exactly \(c_i\) and sort it. Fail on an empty list.

Split immediately before the first index of the right half. The
prefix parity at this cut determines whether to keep the left half
(odd) or the right half (even). The lower and upper raw boundaries
of the retained interval always have prefix bits zero and one
respectively. If every prime is retained and there are no extra
marks, this isolates an actual prime after at most \(k-i\) cuts,
regardless of the number of primes in the group. At one remaining
index attempt the [order and discriminant proof](grid_radial_order_tree.md#certificate)
with an independent uniform base. Every output requires that proof.

## One shared stride and ten independent starts

Use the [long-stride probability estimates](grid_order_new_theta36_circle.md#the-moment-bound-with-a-common-stride)
on each group separately. Write \(a=(W/\varphi(W))/(N\log 2)\),
\(a_-=a(1-2^{-59})N/(N+28)\) and \(a_+=a(1+2^{-58})\).
Given good q, for prime count \(J_i\) the single-position estimates
apply at each B. The second factorial moment averages over B.
\[
 w_i a_-\le E(J_i\mid B)\le m_i=w_i a_+,\qquad
 E[J_i(J_i-1)]\le U_i<1.014344(w_i a)^2.
\]
The replay uses the unrounded pair factor. The earlier bounds apply
since every width here is below 22,500,000. Use its per-label
extra-mark bound \(f'\) and global allowance for q and the witness.

Let \(h_i(B)\) be the conditional probability of an odd prime count.
Then \(h_i(B)\le m_i<1\), and \(E h_i\ge w_i a_- -U_i\).
Although the search stops at the first odd group, partition the
event that some group is odd by the **last** odd group. Independence
of starts given B gives
\[
 \Pr(\text{some odd prime count})
 = E_B\sum_i h_i(B)\prod_{j>i}(1-h_j(B))
 \ge \sum_i(w_i a_- - U_i)\prod_{j>i}(1-m_j).
\]
This avoids imposing independence after averaging over the stride.
Charge \(f'\sum_iw_i\) for extra marks anywhere in the draw.

## Thinning an oversized group

For a single screened group drop the subscript i. Put
\[
 v=\prod_{19<p\le Y}(1-1/p),\qquad
 C_B=\prod_{19<p\le Y,\ p\mid B}p/(p-1),\qquad \lambda=wv .
\]
Here and below products over p use primes. Let H indicate no
screening prime divides both B and the starting label, and let s
count survivors. Then \(sH=s\). For fixed B the
[fixed-stride variance argument](grid_affine_sanity.md#survivor-count-at-fixed-b)
gives
\[
 E(s\mid B)=\lambda,\quad
 E(s^2\mid B)\le\lambda+\lambda^2 C_B,\quad
 E(H\mid B)=1/C_B
\]
up to rounding. In the pair estimate, a prime dividing B excludes
one residue of the start. Every other prime excludes two unless it
divides the index difference. The positive divisor expansion averages
those latter ratios to at most one. The complete-period probabilities
for each event differ from the actual ones by less than \(2^{-820}\):
truncate inclusion–exclusion at orders 255 and 256. The local mass is
below ten and the absolute error is bounded by
\(10^{256}/256!+3\cdot 2^{56\cdot256+15}/K\).
Expanding the square and using \(w<2^{25}, C_B<80\) gives
\(E(s-\lambda C_B H)^2\le\lambda+2^{-700}\).

Define \(g(s)=(1-c/s)_+\), with \(g(0)=0\). If \(s>c\), any particular
prime is lost with probability \(g(s)\). Charge the union bound
\(E[Jg(s)]\) across every group, including groups never reached.
The function g has Lipschitz constant \(1/c\). For a verified upper
bound \(z\ge\lambda/c\), \(z\le1\), Cauchy–Schwarz yields
\[
 E[Jg(s)]\le m E(1-1/(z C_B))_+
                +\sqrt{(m+U)(z/c+2^{-700})}.
\]
The first term uses the uniform conditional bound \(E(J\mid B)\le m\).
For its expectation take the smaller of \(0.010641\) and
\[
       z^{100}\frac{100^{100}}{101^{101}} E C_B^{100}.
\]
The first bound follows from \(E(C_B-1)\) and the second maximizes
\((1-1/x)/x^{100}\) over \(x\ge1\). In each positive divisor expansion
for \(E C_B^j\), replace divisibility probability by \(1/e+1/K\)
at divisor e. The extra term costs at most \(80^j/K\).
The [gap product](grid_affine_depth.md#prime-count-on-one-attempt)
and [100th moment](grid_order_new_theta36_line.md#cost-of-discarding-an-oversized-line)
bound the remaining sums. The replay uses directed bounds on v.

For 23 reads the detection bound is 0.5241626790, the extra-mark
loss is below 0.011421324, and thinning costs below 0.010409338.
For 26 reads the thinning loss is zero. Subtracting the global q
and witness allowance gives the table.

## Independent checks

On 768 reduced draws with q = 257, the 3,671 requested coefficients
agreed using formal series division, a direct prime-times-square
enumeration and a native quadratic-form sweep. The search thinned
104 groups and proposed 671 labels. Of those, 577 were certified.
The reduced examples exercise the branches at much higher mark densities.

On the larger reduced test with q = 131071, \(d=917497\), the two
22,500,000-position lines had 2,609,775 and 2,611,161 marks. Each
line had odd parity. The first line had 2,400,821 primes. Bisection
selected index 10,289,894. Independent divisor counts on the disjoint
pieces between successive sorted cuts reconstructed all 26 prefix
answers. At the selected n, \(n-1=1728702276q\) and
\(2^{(n-1)/q}\bmod n=167747638765215\), with \(2^{n-1}\bmod n=1\).
The control used the same base-two proof at successive positions and
found 737,667,589 on attempt 34. Timings are single-thread CPU medians
over five descents and 21 sequential searches.

The binary reader walks \(a=(x^2-1)/24\) downward for positive x
coprime to six. It toggles one bit for each \(b=(y^2-1)/2\) with y
odd as \(a+b\) first enters the requested cutoff. Lookup uses the
complementary residue modulo d. Storage falls from one 64-bit word
per residue in the weighted sweep to one bit here. At prize size
\(d\ge X/12\) and the first full-width read already visits more than
\(2^{166096404}\) coordinates. This is the cost of the implemented
reader. A time estimate for economical coefficient extraction remains open.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_order_new_theta36_axisprefix.py
~~~
