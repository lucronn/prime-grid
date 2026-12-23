# Sharing binary Euler steps with a 20 MiB allowance

One 365-day year at 320 GB/s covers **at most 151,892 distinct full
tests** on the [fresh grids](grid_order_new_theta36_rowuniform.md#what-is-counted)
under the gate charge below, except on draws of probability below
\(2^{-39}\). This limit permits any test order, signed integer
representatives and different groups at every step. It holds even
with the first 20 MiB of both input and output free at every step.
[Replay](grid_order_new_theta36_rowcache.py) ·
[Measured prefix sharing](grid_order_new_theta36_rowprefix.md) ·
[What a selector can do with this budget](grid_order_new_theta36_rowjoint.md)

## Model

For each distinct survivor n, read the digits d of \((n-1)/2\)
left to right, including the leading one. Start at 1. Each gate
has integer input x and output y with \(y=2^d x^2\bmod n\).
One gate may serve any number of labels using exactly the same
x, d and y. On one label's path each digit uses a distinct gate
occurrence, even when a triple repeats. The next input is the
previous output as a signed integer. Let \(w_x\) be the bit length of \(|x|\).
Charge each gate once, at
\[
 \max(0,w_x-C,w_y-C),\qquad C=20\cdot8\cdot2^{20}=167772160 .
\]
This grants free arithmetic, a free part of each operand and a
charge only for the larger remaining transfer. It models explicitly
materialized steps. A fused computation that streams several steps
without exposing each boundary, different encodings and arbitrary
addition chains require separate analysis. C is a modeling choice.
The experiment measured CPU time and counted operand bits.

## Three constraints on small representatives

Use the [uniform draw bounds](grid_order_new_theta36_rowuniform.md#simultaneous-bounds-over-the-whole-draw)
with \(N=332192810,\ L=221243946,\ U=N-20000,\ D>2^L,\ qD\ge2^N\).
There are at most \(R=160071680\) positions. Each start has D
equiprobable values. For a fixed position, specifying n fixes its
start. Work outside the exceptional draws of probability below
\(2^{-40}\). A survivor has a private divisor larger than \(2^U\),
a part supported through \(2^{1024}\) below \(2^{20000}\), at most
100 other prime factors counted with multiplicity, and order of
two greater than \(2^{82178102}\).

A step is exact when \(a x^2=y\) over the integers, with \(a=2^d\).
Otherwise \(a x^2-y\) is a nonzero multiple of every label served.

1. Every inexact step has \(w_x+w_y>221000000\) except on an
   event of probability below \(2^{-190000}\). For a sum at most
   S there are fewer than \(2^{S+32}\) signed pairs and choices of a
   at \(S=221000000\). The difference has fewer than \(2^{29}\)
   bits and thus fewer than \(2^{29}\) distinct prime divisors.
   Each possible n is specified by its small part and a list of
   at most 100 larger prime divisors, padded with a blank code.
   This gives at most \(2^{20000+2900}\) choices per nonzero
   difference. Multiply by \(R/D\).
2. No inexact step has both \(w_x\le A=178000000\) and
   \(w_y\le B=130000000\) except with probability below
   \(2^{-385000}\). In \(a x^2-y=t n\) one has
   \(1\le t<2^{2A-N+2}\). Once x, a and t are fixed,
   \(y=a x^2-t\bmod q\) since \(n=1\bmod q\).
   There are fewer than \(2^{B+2}/q\) choices for y since \(q<2^B\).
   Each fixes n. Summing gives at most \(2^{3A+B-2N+36}\).
3. Call an inexact step small if both widths are at most
   \(W=175200000\). Except with probability below \(2^{-500000}\),
   no label has two consecutive small steps. Otherwise write
   \(a x^2-y=t n,\ b y^2-z=u n\) with
   \(1\le t,u<2^M,\ M=2W-N+2\). Then
   \[
   z=b y^2+(u/t)y-(ua/t)x^2.
   \]
   Also \(|y|\ge2^{N/2-1}\) by the second discrepancy. At fixed
   x, a, b, t, u, two y values of the same sign give a difference
   in z of magnitude at least \(2^{N/2-1}\) times their separation,
   since \(u/t<2^M\). So fewer than \(2^{W-N/2+4}\) values of y
   across both signs can satisfy \(|z|<2^W\). Each fixes n.
   Summing over the tuple and positions gives at most
   \(2^{2W+2M-N/2+40-L}\).

After a small step, \(|y|\ge2^{130000000}\) by the second constraint.
If the next step is exact, its output already exceeds the small
threshold and further exact steps only increase it. Thus between
successive small steps there is a larger inexact step even after
ignoring exact transitions.

## Paying for chains of exact steps

Define \(P(x)=\log_2\max(1,\log_2 |x|)\). All states are nonzero
since n is odd. Every exact step with \(|x|\ge2\) increases P by
at least one. The potential stays below 67 because the annual
budget plus C is less than \(2^{67}\) bits.

Each inexact step needs \(1+P(x)-P(y)\) units of credit. A small
step needs less than 1.5 units, by the 130-million-bit lower bound
on the output width. Charge this to the next larger inexact step.
At most one small step per chain has no such successor. Each larger
inexact step can pay \(1600000[2.5+P(x)-P(y)]\) bits per label.
To see this, put \(v=\max(w_x,w_y)\) and k equal to the number
of distinct labels using this gate among the completed chains.
The private divisors give \(2v+2\ge kU\).

* For \(k\ge2\) and \(v\le2^{36}\), each label receives at least
  \((U-2)/2-C/2>82000000\) bits, enough for 38.5 units.
  Above that width each receives at least
  \((U-2)(1-C/2^{36})/2\), enough for 69.5 units.
* For \(k=1\) and \(v\ge N\), the charge \(N-C\) also covers 69.5
  units. The remaining cases use the table below. Widths are in
  millions of bits, with actual integer bounds in the replay.

| Input width | Output width implied or assumed | Charge at least, millions | Required units below |
|---|---|---:|---:|
| Through 178 | Above 130 | 7.427 | 3.0 |
| Above 178 through 185 | Above 36 | 10.227 | 4.9 |
| Above 185 | Above 3 | 17.227 | 9.4 |
| Above 185 | Through 3 | 50.227 | 30.9 |

The last case uses \(w_x>218000000\). For each ratio use
\(P(x)-P(y)\le\log_2(w_x/(w_y-1))\) when \(w_y>1\), or
just \(P(x)\le\log_2 N\) for the last case.

## Unit inputs and endpoints

The input after reading a prefix e is \(2^e\bmod n\).
If two such inputs are \(\pm1\) with j intervening digits,
the order divides twice the integer formed by those j digits.
For \(j<82178102\) those digits must all be zero. Except with
probability below \(2^{-68}\), no exponent has 128 consecutive
zeros. Indeed a block starting at bit k from the low end forces
\(q(D+Z+h)\bmod 2^{k+129}<2^{k+1}\). When \(k+129\le L\),
invert q and count periods, giving at most \(2^{-127}\).
Otherwise \(2^{k+1}>q\). There are at most
\(3\cdot2^{N-k-129}+1\) possible periods, each giving at most
\(2^{k+1}/q+1\) starts. Divide by D and use \(k+128\le N+1\)
to get at most \(16\cdot2^{-128}\). Sum over \(R(N+1)<2^{56}\)
positions and blocks.

Grouping unit inputs by distance from the first remaining visit
there are at most five clusters, each of at most 128 visits. The
unpaid exact unit inputs, terminal potential and one unmatched small
step cost fewer than 1,024 units combined. Summing the potential
differences telescopes. Each completed chain therefore costs at least
\(1600000(N-1024)\) charged bits. The annual budget divided by this
number gives the stated integer limit. The replay checks 1,950
ordinary and centered integer chains, including 8,898 adjacent
discrepancies. The limit depends on the full-size argument above.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_order_new_theta36_rowcache.py
~~~
