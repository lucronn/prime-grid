# Exact sums inside skipped butterfly products

## Scope and hypothesis · December 21, 2026

Start from the [direct layout](gfn_skip_direct.md). The
[generator](gfn_skip_butterfly_scout.py) offers separate forward and
inverse changes. In either direction the goal is to use both available
low-word multiply-adds to form a sum, then derive the difference in
one three-input addition.

Four local runs each have 16 eligible forward butterflies and eight
eligible inverse joins per lane. At 45,056 warp traversals per run,
one fewer instruction at each eligible site would save 2,883,584
forward and 1,441,792 inverse visits, 3.0164% of the direct internal
step together. This estimate excludes the separate ordinary first
level and assumes no other instruction changes. Compiler scheduling,
register pressure and the longer dependency from sum to difference
can change the result. Hardware elapsed time requires a paired run.

## Integer identities

Take \(R=2^{32}\), field q, root \((w,t)\) and
\[
 h(y)=\lfloor (yt+R/2)/R\rfloor,\qquad D(y)=yw-qh(y).
\]
All low-word identities below are modulo R. The product creating h
uses the original signed arguments. The new code uses unsigned
32-bit words for all intermediate additions, subtractions and low
products. Returning to the original signed bit patterns at each
boundary preserves the [signed bounds](gfn_skip_wings_range.md).

In a skipped forward split take x as the plain input and y as the
weighted input, after any input exchange. Form \(p=x+yw\).
The ordinary outputs are \(s=p+h(y)(-q)\) and \(2x-s\), giving
\(x+D(y),x-D(y)\). In reverse, form \(s=h(y)q-p\) and output
\(2x+s,s\), giving \(x-D(y),-(x+D(y))\). Keeping the sign outside h
matters at half ties. Corrected splits use a floor product and an
extra subtraction of q in the sum. Recovering the difference then
requires \(2x-q-s\), so the same single-add estimate does not apply.

In the inverse, group four registers \(a,b,c,d\) at offsets
\(i,i+2,i+4,i+6\) for \(i=0,1,8,9\). Local depth two returns
\[
 (P_0,W_0)=(a+b-q,D_{\rm even}(b-a)),\qquad
 (W_1,P_1)=(D_{\rm odd}(c-d),c+d-q).
\]
Local depth one joins the first members and the second members.
Both use direct differences. Compute
\[
 s_0=P_0+W_1,\quad s_1=P_1+W_0,\qquad
 d_0=2P_0-s_0,\quad d_1=s_1-2P_1.
\]
The recovered differences are \(P_0-W_1,W_0-P_1\). Each sum
folds its plain term directly into the first low product. The
original fold on the sums and floor products on the differences
follow, exchanging output roles at \(i=8,9\). The outer depths
still receive exactly the original words.

## Signed host comparison

The checker compiles both generated headers together under Clang
C++17 with undefined-behavior checks and compares whole columns.
It uses two vectors, one rotating through edge values and one
deterministic pseudorandom vector, at each of 8,738 starts in each
direction across bases 2, 32, 512 and 8192. It also checks the
ordinary forward start at all 16 positions, in all eleven fields.
The two shifts exercise distinct first-level weights.

An extra reversed split uses the encoded unit with \(t=4\),
\(x=0,\ y=2^{29}\). The correct two outputs equal \(q-y\), while
moving the minus sign inside the rounded product returns \(-y\).
All 11 fields detect the difference for each build.

| Direct build | Matching signed words | Tie controls | User s | System s | Wall s | Peak RSS bytes |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| constant_one | 6,157,184 | 11 | 1.47 | 0.17 | 2.10 | 172,097,536 |
| constant_four | 6,157,184 | 11 | 1.20 | 0.11 | 1.56 | 168,968,192 |

Single-thread Mac M4 runs include compilation. From the project
directory, supply the two generated direct build directories.

~~~sh
python3 -B gfn_skip_butterfly_scout.py tested/constant_one
python3 -B gfn_skip_butterfly_scout.py tested/constant_four
~~~
