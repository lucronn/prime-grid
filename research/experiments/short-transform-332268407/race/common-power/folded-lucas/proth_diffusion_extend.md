# All high responses after two unrestricted digit sums

For the 33-term mask at the prize exponent, the [aligned
coordinates](proth_diffusion_normalize.md) give exactly **131,745
distinct nonzero responses** of binary rank **31** over the full
range of the high words. Every class already occurs using eleven
high bits of \(x\). The calculation treats the two sides of the
cut independently. It leaves the problem of summing the actual tail
parities in these classes. [Replay](proth_diffusion_extend.py)

## The input split

Let \(n=m-4=332192803,\ L=\lfloor n/2\rfloor,\ B=2^L,\ M=2B^2\).
Use the depth-two function for the 33-term formula with
\[
 V=8(2A-x),\quad x=hB+x_0,\quad V=qB+v_0,\qquad 0\le x_0,v_0<B .
\]
Each \((h,q)\) defines a binary response on all low words with
\(v_0\equiv8x_0\bmod32\), as required by \(A\equiv x\bmod2\).
The same count and rank hold when the low words must themselves
arise from some legal digit path. The high words can independently
range over the rectangle \(0\le x<M,\ 0\le V<10M\).
This contains every allowed input since
\(x\le A\le29M/48\) gives \(0\le V\le29M/3\).
The machine extends the response to that rectangle by its signed
carry tests. The interior witnesses below show that restricting
the high words to respect the true size bounds still gives every
class.

The [earlier high-word count](proth_diffusion_actualrank.md)
cuts \(x,A\) at the same bit and uses \(h=0\), with the extra
cost bound for that case. Switching to \(x,V\) changes which
low words belong to a given column. Both the coordinate choice
and the high range enter a class count.

## A complete row span from legal low words

The aligned machine has dimension 91. Start by testing all 32
five-bit prefixes of \(x\), taking \(V=8x\bmod32\). Close the
reachable binary row space under the four symbols to **exactly**
\(L\) columns using the [verified span cycles](proth_diffusion_compose.md).
Its dimension is 40.

Let \(F=2^{L-9}\) and take the three digits
\[
 (d_0,d_1,d_2)=(aF,bF,2^j F-1),\qquad
 0\le a,b<512,\quad 0\le j\le9.
\]
The last digit is all ones. With \(c=2^{j+1}+b\), \(u=2c+a\),
the subset tests are \(b\subseteq2c-1,\ a\subseteq2u-1\).
Indeed \(x_1=cF-2,\ x=uF-4\). With \(w=16\cdot2^j+4b+a\),
the other weights are \(A=wF-21,\ V=8(2w-u)F-224\).
Thus the low \(L-9\) bits come from \(-4,-224\), with simultaneous
ones above bit seven. The final nine bits use
\(u-1,8(2w-u)-1\). Add the empty path and the single digit one.
All these weights fit the size bounds. The 1,370 distinct resulting
rows span exactly the previous space. This verifies feasibility
of the low residues separately. The coefficient \([z^A]D_x(z)\)
still depends on the full pair.

## Compressing the reverse transitions

Read from the high end. The head of \(x\) above its \(n\) bits
is zero, and the head of \(V\) is in \(0,\ldots,9\). The remaining
high part has \(n-L=L+1\) paired columns, an even number.
Starting at the ten terminal columns, the spans after three and
four reverse steps both have dimension 32. The replay checks
that every symbol takes every basis vector of either space into
the other space. Subsequent steps can therefore use a 32-bit
coordinate vector and position parity.

The even space paired with the 40 low rows has rank 31.
Consequently two vectors give the same column exactly when they
are equal or differ by the unique nonzero kernel vector. Count
the pairs once each and omit the zero class. The implementation
precomputes the four byte contributions of each transition by
binary linearity.

## Exact growth and closure

First take three zero bits of \(x\) and read
\(s=\lfloor8V/M\rfloor\). Read further zero bits of \(x\) with
either bit of \(V\) allowed. For both \(0\le s<80\) and the
interior choice \(8\le s\le62\), the complete sets agree at
lengths 13 and 15 within each calculation. Both calculations reach
the same even and odd sets \(C_0,C_1\) of 871 vectors each.
This applies to arbitrarily long zero prefixes. For each
parity \(p\) use \(C_{1-p}\) and append one \(x\)-bit equal to one
with either \(V\)-bit. The resulting set \(E_p\) corresponds to
\(h=1\). At the final even cut this gives 1,468 nonzero responses,
already of rank 31.

For \(2\le h<4\), append one arbitrary symbol to \(E_{1-p}\).
To increase the upper exponent \(k\) in \(2\le h<2^k\) by one,
keep the previous sets and append every symbol, interchanging
the parities. Indeed every newly allowed integer arises by
appending a bit to an already allowed one. The prefix lengths
are much larger than the verified transient, so the two stabilized
sets supply precisely the initial columns for every needed length.
Only vectors added at the last step need to be expanded.

| \(k\) | Nonzero classes for \(2\le h<2^k\) | Nonzero classes for \(1\le h<2^k\) |
|---:|---:|---:|
| 2 | 4,470 | 5,859 |
| 3 | 17,293 | 18,527 |
| 4 | 46,841 | 47,562 |
| 5 | 88,224 | 88,357 |
| 6 | 117,497 | 117,505 |
| 7 | 128,347 | 128,349 |
| 8 | 130,971 | 130,971 |
| 9 | 131,584 | 131,584 |
| 10 | 131,725 | 131,725 |
| 11 | 131,745 | 131,745 |

The sets stay unchanged from \(k=11\) to 12. They have 141,359
even and 140,925 odd vectors before projection, are closed under
all four transitions, and include the even \(h=0,1\) sets.
To cover **arbitrary** high \(x\), start instead with all eight
initial three-bit patterns and all \(0\le s<80\). Discard states
as soon as they enter the closed sets. The numbers remaining
at lengths 3 through 7 are \(26,40,32,9,0\). Thus even the
longest possible \(h\) adds no new response.

Finally every class has a witness with \(B\le x<2048B\)
and \(M\le V<63M/8\) because the interior zero-prefix calculation
gave the same sets. For each compatible low word,
\[
 x\le A=(V+8x)/16<M/2<29M/48,\qquad 2A-x>M/256 .
\]
The maximum radix-four weight \(\sum_i4^i\operatorname{bit}_i(x)\)
is at least \(B^2=M/2\) here. These witnesses therefore respect
both the [response threshold](proth_diffusion_boundary.md) and
the maximum possible cost. Requiring one common legal path or
odd tail multiplicity is a further constraint.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_extend.py
~~~

The low-priority one-thread replay used 1.8076 internal CPU seconds,
3.09 elapsed seconds and 86,343,680 bytes peak resident memory.
GPU and Colab use was zero.
