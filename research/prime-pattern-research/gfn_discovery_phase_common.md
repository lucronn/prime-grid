# Sharp common product count for the first five column layers

One mask per unrolled register site can use **39 products per
thread instead of 40** in either direction of the d = 484
[column layout](gfn_discovery_phase_lanes.md). This is optimal
for natural binary butterflies with one scale on each pair of
outputs and zero phases at both ends. Each nonunit edge requires
one separate root product. Signs and exchanging arm roles are free.
With 256 blocks of 16 warps in each of 11 fields, the single slot
saved in each direction removes 90,112 warp product slots per
square, or 270,336 units in the three-operation product model.
Reductions, role selection, root loading and timing remain separate.

## Construction

An XOR-16 partner pair covers 32 wires. In units of a primitive
64th root, the natural root at layer \(l\), group \(g\), has
exponent \(s(1+2\operatorname{rev}_l(g))\), with \(s=16/2^l\).
The two edge exponents are \(z-p,z+e-r\) for inherited labels
\(p,r\), local root e and new common label z. Work modulo 32
for costs and modulo 64 for arithmetic.

Use zero labels on the first split. For the lower and upper
branches use \(c=1,3\) respectively in these four rows, in natural
group and offset order.

~~~text
0 c 0 3c+8 0 5c 0 7c+8
0 c 0 3c+8 0  c 0 3c+8
0 c 0 c+24 0  c 0 c
0 0 0    0 0  0 0 0
~~~

The [checker](gfn_discovery_phase_common.py) pins the generated
source and follows the two physical register arrays. The first
pair of lanes starts with even and odd indices respectively. The
forward shuffle interleaves both lanes' register k in the lower
half and register \(8+(k\mathbin{\mathrm{xor}}2)\) in the upper.
That permutes the first local sites by XOR 4 and reverses the
upper lane's physical arm roles one layer later. At inverse exit
the upper lane exchanges halves before the shuffle back. With
digits 1 and 2 marking weighted logical left and right arms,
the common forward masks are

~~~text
22222222     8
23232323    12
20202222     6
22212022     7
02202222     6
~~~

The inverse uses the same rows in reverse. All 32 basis vectors
in all eleven fields matched direct polynomial evaluation at
11,264 output words and the expected inverse scale of 32.

## Lower bound

The first four layers preserve input offset parity. The fifth
has fixed zero outputs, so its two input costs separate. The
minimum scalar costs for even and odd offsets are **31 and 46**.
Both are attained together by the [search](gfn_discovery_phase_search.cpp)
at length 32. Every common instruction can serve at most two
of these 77 products per partner pair. Rounding up gives 39.
The common witness spends 32 even and 46 odd products.

For arbitrary nonzero scales in the field modulo signs, connect
vertices along currently free edges. Their differences lie in
the subgroup of the roots. Translate each unanchored component
into this subgroup without breaking any free edge. Anchored
components already lie there. For even offsets, replacing each
layer-three scale by zero saves both outgoing products whenever
the old scale was nonzero, costing at most two incoming products.
All remaining constants are then even. Apply the same component
argument to restrict to even labels.

Number layers from zero. In either parity keep the two middle
layers' variables \(X_{ac}[b]\) and \(Y_{ac}[d]\). Here a and
d are the first two frequency bits, b and c the respective
input bits consumed at layers two and three. All four are bits.
Eliminate each vertex at layers zero and three by taking the
most frequent of its four incident labels. Write \(D\) for four
minus that frequency, with labels reduced modulo 32.

For each fixed b,c and \(u=X_{0c}[b],v=X_{1c}[b]\), the input
cost is

\[
 F(u,v)=\sum_{t=0}^1 D(0,16,u+8t,v+24t).
\]

For each a,d put \(u=Y_{a0}[d],v=Y_{a1}[d],j=1+2a+4d\).
The output cost for parity p is

\[
 G_j(u,v)=\sum_{k\in\{j,j+8\}}
 D(u,v-2k,pk,p(k+16)).
\]

On odd offsets the checker verifies both tables are individually
periodic modulo 16 in each argument over all 32² pairs. Use
the projected labels in the middle. On even offsets divide all
labels and shifts by two, computing exactly modulo 16.

Within each cell a,c count the four possible equalities
\(X_{ac}[b]=Y_{ac}[d]+4b(1+2a+4d)\) in the appropriate units.
The alternating sum of shifts around this cycle is 16 modulo
32, so at most three equalities can hold before projection.
Four minus the smaller of three and the projected hit count
is therefore a lower bound on the center cost \(C_a\).

Each X or Y pair has \(16^2=256\) states. Write A for the sum
of F over b, and \(B_a\) for the sum of \(G_j\) over d, applied
coordinate by coordinate. With min-plus multiplication, eliminating
both Y pairs gives \(S_a=C_a B_a C_a^\mathsf{T}\). The minimum
entry of \(A S_1 + S_0 A\), using ordinary entrywise addition
between the two paths, gives the two stated bounds.

## Reproduction

The final host run took 0.88 CPU / 0.90 elapsed seconds, with
78,643,200 bytes maximum RSS.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_discovery_phase_common.py
~~~
