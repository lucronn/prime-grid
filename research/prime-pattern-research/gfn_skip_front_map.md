# Moving the first split to the preceding carry

## Protocol · December 21, 2026

Check the proposed physical map independently of the new
implementation. Compile the original [preweighted
transform](gfn_skip_divide8_native.py) with the actual pitched
reads and first split on the host. Use the entire 512-row
by 4096-column geometry, both physical bases and all eleven
fields. Require bitwise equality of the two signed outputs of
each old butterfly after moving its separate rounded products
to their carry positions. Check the two orientations, all
eight degrees, both arms, both half-columns, the held tile
and each scratch slot. Stress signed values near both field
limits and deliberately change the arm, sign and degree map.
Use a single low-priority CPU and no device.

## Result · December 21, 2026

The [host replay](gfn_skip_front_map.py) matched **23,068,672
signed first-split outputs per timing base**. It compiled the
original generated header and extracted the pitched reads,
root index and call to the original first split. An independent
carry-side lookup used the physical output coordinates and a
plain sum and difference. The test uses the old arithmetic
and bank generator as its control. The [new carry implementation](gfn_skip_front.py)
has its own staged lane tests.

### Physical coordinates

For original forward register r in 0 through 15, let t be
the thread number after exchanging bits 4 and 8 of the lane.
Write \(h=\lfloor t/256\rfloor\). With column half offset
\(b\in\{0,16\}\) and tile d, the external position is

\[
 \mathrm{row}=\lfloor t/16\rfloor+32(r\mathbin{\mathrm{xor}}2h),
 \qquad \mathrm{col}=32d+b+(\mathrm{lane}\bmod16).
\]

The XOR leaves bit 3 of r intact. Therefore \(\mathrm{row}\ge256\)
exactly for the upper eight registers, h is bit 4 of the row,
and the low three bits of the column are the original degree
\(i=\mathrm{lane}\bmod8\). Each pair is separated by 256 rows
and shares its orientation and degree. Tagged input addresses
covered all 16,384 positions once per tile layout. The arithmetic
test used all 128 tiles including the last, rotating the three
scratch slots. Each 16-row carry block has a single arm and sign.

Let \(D(z,r)\) denote the existing signed rounded root product.
Let \(s=(-1)^h w_0\) for the original fourth root. Keep the
first split's exact signed operands as follows.

| Physical rows | First six fields | Last five fields |
| --- | --- | --- |
| 0 through 255 | \(D(z,C^i)\) | z |
| 256 through 511 | \(D(z,sC^i)\) | \(D(z,s)\) |

Use the existing encoded root for the combined product. Rounding
twice can change the signed representative. Even \(D(q-1,1)=-1\)
at these primes, so the lower first-group arm must keep the
rounded unit at degree zero. In the last five fields the lower
arm passes through unchanged. A synthetic pair consisting of
value 1 and quotient 0 implements that exact copy.

On valid inputs \(|z|<q\). Each rounded operand has magnitude
at most \(q/2+q\lfloor q/2\rfloor/2^{32}<q\). The signed sum
and difference meet the original [first-layer bound](gfn_skip_layers.md#forward-and-inverse)
because the operands coincide exactly. Keep true-digit parity
unweighted. Only the interior scratch image has these weights.
Use the original entry, inverse, terminal, ordinary exit and
protected checkpoint for restart.

### Controls and work

The input panel included zero, ±1, both signed field edges,
both sides of the midpoint and seeded random words. Across the
two bases all 176 arm changes, 176 sign changes and 96 degree
changes in the first six fields altered the selected test word.
All 22 unit-weight representative controls passed. The
last-group lower copy was checked on every occurrence.

Per interior step the old first split uses 17,825,792 root
products. A uniform eleven-field carry with synthetic copies
executes 23,068,672 root products if none are optimized away.
The extra 5,242,880 copies cost up to 15,728,640 ordinary
products in this implementation. Include shared reads, block
setup, occupancy and instruction placement in a native
comparison. These checks establish signed equality.

### Reproduction

Use the original pair of staged directories from the
[native replay](gfn_skip_scale_native.md#reproduction-and-resources).
The driver needs the scaled_one and scaled_four children.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 /opt/homebrew/bin/python3 -B -u \
  gfn_skip_front_map.py /tmp/gfn-scaled.ZDVPN3Ot/compiled
~~~

One low-priority M4 thread, C++17 with undefined-behavior
sanitizer, .96 CPU / 1.37 elapsed seconds including compilation
and 124,272,640 bytes maximum RSS. Preliminary driver fixes
used 4.33 CPU seconds. No VM or GPU request.
