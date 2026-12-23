# The first contributing tail in the 59-band formula

Define
\[
 n=332192803,\quad M=2^n,\quad L=166096401,\quad
 R=2^L,\quad S=2^{83048198}.
\]
Thus \(M=2R^2\) and \(S^2=R/32\). For the
[59-band identity](proth_diffusion_minproject.md) after two
digit sums, the interval \(0\le x<R/4+S\) contains exactly one
nonzero product of the response and the actual tail coefficient,
at
\[
                  (x,A)=(R/4+1,\ R^2/16+1).
\]
It contributes one, cancelling the known constant in
\(J_1(29)=1+Q\). The remaining sum starting at \(x=R/4+S\)
therefore gives the full raw screening bit. [Independent replay](proth_diffusion_quadraticcheck.py)

## Two tests with the same binary span

Use the [aligned machine](proth_diffusion_normalize.md) with the
59 selected terminal pairs. The depth-two machine has 93 states
and reads \(x,V=16A-8x\) from the low end. The replay proves
\[
\begin{aligned}
 f_2(x,A)&=0 &&(0\le x\le A<3R^2/64),\\
 f_2(R/4+y,R^2/16+b)&=[(y,b)\in\{(1,1),(2,2)\}]
                  &&(0\le y\le b<R/32).
\end{aligned}
\]

Both checks read a pair of low words \(u,w\). At each bit the
state carries the signed integer for \(16w-8u\) and the borrow
for \(w-u\). With current input bits \(i,j\), signed carry \(c\)
and borrow \(r\), divide \(c+16j-8i\) by two rounding down, feed
\(i\) and the remainder to the machine, and update the borrow to
\([i+r>j]\). After the first two positions attach a marker bit
for \(u=w\in\{1,2\}\). Clear it upon any later nonzero symbol.

For each carry and borrow, store the binary span of the resulting
rows with their markers. All further transitions are linear on
these augmented rows. The sum of the dimensions is 988 at lengths
9 and 11. The replay also checks inclusion separately in each
carry and borrow group, proving exact equality. The update is
independent of length, so the even space at length 10, of total
dimension 1,248, applies at both required even lengths.

* For the first test, take \(n-7\) low positions, since
  \(3R^2/64=3\cdot2^{n-7}\). The high part \(a\) of \(A\)
  can be 0, 1 or 2. The high part \(h\) of \(x\) can range
  from zero through \(a-r\). Process seven final columns for
  \(h,16a-8h+c\) and ignore the marker. The three cases give
  651, 1,899 and 3,147 zero pairings.
* For the second, take \(L-5\) low positions and require zero
  final borrow. The high parts are
  \[
    \left\lfloor x/(R/32)\right\rfloor=8,\qquad
    \left\lfloor V/(R/32)\right\rfloor=2^{L+5}-64+c,
    \quad 0\le c<16.
  \]
  Reading the high part of \(V\) from the top gives one zero,
  \(L-1\) ones, then the six bits of \(c\). Skip a run only upon
  exact vector repetition. Testing the output XOR the marker
  gives zero on all 651 basis rows.

The replay also evaluates 528 small offsets directly. Just outside
the triangle, \((y,b)=(1,R/32+1)\) has response one. That offset
exceeds the possible tail cost for \(y=1\).

## Applying the actual digit bounds

For a [legal tail](proth_diffusion_bands.md) write
\(x=\sum 2^i d_i,\ A=\sum4^i d_i\). In this interval \(x<R/2\),
so no digit above \(L-2\) can occur. If \(d_{L-2}=0\), then
\[
 A\le (R/8)x<(R/8)(R/4+S)<3R^2/64
\]
and the first test gives zero. Otherwise \(d_{L-2}=1\).
Write the remaining weights as \(y,b\), with \(0\le y<S\).
Carrying binary pairs strictly increases the radix-four weight,
so
\[
 y\le b\le\sum_i4^i\operatorname{bit}_i(y)
 \le (S^2-1)/3<R/32 .
\]
Only the two matching offsets from the second test remain.
Equality \(b=y\) forces every positive-index remaining digit
to vanish. At \((2,2)\) the digit two fails its subset condition
since \(x\) is even. At \((1,1)\) both nonzero digits are one,
each passes its subset test, and the path is unique.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_quadraticcheck.py
~~~

The low-priority one-thread replay used 0.0695 internal CPU
seconds, 0.31 elapsed seconds and 40,943,616 bytes peak
resident memory. GPU and Colab use was zero.
