"""Audit the type seams and signed envelopes of the generated inverse stripes."""

from math import prod
from pathlib import Path
import re
from struct import iter_unpack
from subprocess import check_output, run
from tempfile import TemporaryDirectory

from gfn_carry_center_audit import K, LIMIT, R, error, rounded
from gfn_carry_center_back import sources
from gfn_skip_bank import front
from gfn_skip_bank_map import extract, host
from gfn_skip_compact_sets import READ, dictionary, labels


def banks(data):
    probe = READ.replace("bank.stripe, sizeof(bank.stripe)", "bank.stripe[1], sizeof(bank.stripe[1])")
    probe = probe.replace("return 1;", """return 1;
        if (std::fwrite(bank.scaled, sizeof(bank.scaled), 1, stdout) != 1) return 2;""")
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        for name, source in data.items():
            (folder/name).write_text(source)
        path = folder/"read.cpp"
        path.write_text(probe)
        exe = folder/"read"
        run(["clang++", "-std=c++20", "-O1", "-I", folder, path, "-o", exe], check=True)
        values = tuple(iter_unpack("=ii", check_output([exe])))
    assert len(values) == 11*1056
    return [values[i:i+1056] for i in range(0, len(values), 1056)]


def seams(layout):
    vector, code = extract(layout)
    assert not vector
    src, store, load, _ = host([code])[0, 1].transpose(1, 0, 2)
    assert "return 512+(physical%32)*16+physical/32;" in layout
    assert "return (t&1)*8;" in layout
    assert "data+pos+(8^inverse_mask(row))*256" in layout
    assert "data+pos+(0^inverse_mask(row))*256" in layout
    for high in (0, 1):
        # Every adjacent pair in a group of 16 wide registers.
        tags = ((src//4096)//32 % 2) ^ high
        assert (tags[:, ::2] != tags[:, 1::2]).all()
        damaged = tags ^ ((src//4096)//32 % 2)
        assert (damaged[:, ::2] == damaged[:, 1::2]).all()
    scratch = [-1]*8192
    for lane in range(512):
        for i, slot in enumerate(store[lane]):
            assert scratch[slot] == -1 and (slot >> 8)&1 == i//8
            scratch[slot] = i//8
    for lane in range(512):
        for i, j in zip(load[lane, ::2], load[lane, 1::2], strict=True):
            assert scratch[i] != scratch[j] == scratch[i^256]
            assert scratch[i] == scratch[j^256]
    exchange = layout.split("ColumnWords exchange(", 1)[1].split("    } else {\n", 1)[1]
    exchange = exchange.split("    return y;", 1)[0]
    for k in range(8):
        assert f"y.r{k} = x.r{2*k};" in exchange
        j = 2*(k^5)+1
        assert f"y.r{k+8} = __shfl_xor_sync(0xffffffffu,x.r{j},16);" in exchange
        assert f"back_pair(x.r{k},x.r{k+8});" in layout
        assert (2*k)//8 != j//8 and (2*k)//8 == (j^8)//8
    print("Seam type checks and wrong-mask failures, d8/d4/d0", 8192, 4096, 8)


def dependencies(layout):
    """Trace the exact delayed-product expressions, in source order."""
    body = layout.split("PAIR_INLINE ColumnWords stripe_run(", 1)[1].split("    } else {\n", 1)[0]
    plain = {}
    delta = {}
    graph = []
    for line in body.splitlines():
        source = re.search(r"const U sum(\d_\d+) = (.*);", line)
        if source is None:
            continue
        label, expression = source.groups()
        d, i = map(int, label.split("_"))
        half = 8 >> d
        group = i//(2*half)
        j = i+half
        slot = (1 << d)+group
        root = "header.b" if slot == 1 else f"root{slot//2}.{'ab'[slot%2]}"
        if d == 3:
            assert expression == f"U(x.r{i})+U(x.r{j})"
            a, b = (i, j) if group%2 else (j, i)
            diff = f"U(x.r{a})-U(x.r{b})"
        else:
            a, b = (i, j) if i in plain else (j, i)
            prev, (other, twiddle) = plain.pop(a), delta.pop(b)
            assert expression == f"add_weighted({prev},{other},{twiddle},nq)"
            left = (d < 2 or group%2) == (a == i)
            diff = f"{prev}+{prev}-sum{label}" if left else f"sum{label}-{prev}-{prev}"
        assert f"const S delta{label} = S({diff});" in body
        value = f"U(half_fold(S(sum{label}),nq))" if d%2 else f"sum{label}"
        assert f"const U plain{label} = {value};" in body
        a, b = (j, i) if group%2 else (i, j)
        plain[a] = "plain"+label
        delta[b] = ("delta"+label, root)
        graph.append((d, a, b, slot))
    assert len(graph) == 32 and len(plain) == len(delta) == 8
    for i in range(8):
        w, root = delta[i+8]
        assert f"x.r{i} = S({plain[i]});" in body
        assert f"x.r{i+8} = oriented::times({w},{root},q);" in body
    return graph


def verify(bank, moduli, index, point):
    """Bind every compiled root to the independent signed tree or terminal scale."""
    q = moduli[index]
    tree = dictionary(q)
    for base, offset in ((2, 0), (32, 512)):
        for lane in range(32):
            for slot, node in enumerate(labels(base, lane%base, True)):
                assert bank[offset+64*(slot//2)+2*lane+slot%2] == tree[node]
    base = 425666959249*2 if point == "one" else 55826137939*16
    step = pow(base, 4, q) if index < 6 else 1
    cofactor = prod(moduli[:6] if index < 6 else moduli)//q
    target = pow(R, 5 if index < 6 else 6, q)
    nonresidue = next(g for g in range(2, q) if pow(g, q//2, q) == q-1)
    fourth = pow(nonresidue, (q-1)//4, q)
    for j, (w, _) in enumerate(bank[1024:]):
        exponent = (j//2)%8+1
        factor = (1 << 18)*cofactor*pow(step, exponent, q)
        expected = target*(1 if j%2==0 else (fourth if j<16 else -fourth))
        assert (w*factor-expected) % q == 0
        assert (w*factor+expected) % q != 0


def bound(bank, graph, uniform):
    q = bank[0][0]
    # Biasing the plain term is confined to the old middle.
    pad = max(q-K, 2*(K-q))
    start = q+2*((q+3)//4)
    for d in (16, 14, 12, 10):
        start = q+pad+(start*(q//2)+R-1)//R
        start += rounded(start, q//2, q)
        assert start < LIMIT
    peaks = [0]*9
    for first, offset in ((8, 512), (4, 0)):
        plain = weighted = 0
        for lane in range(32):
            words = [None]*16
            for d, a, b, slot in graph:
                w, t = bank[offset+64*(slot//2)+2*lane+slot%2]
                depth = first-3+d
                assert pow(w, 1 << (depth+1), q) == q-1
                residual = error(w, q)
                assert abs(R*w-q*t) == residual
                value = start if d==3 else words[a]+words[b]
                peaks[depth] = max(peaks[depth], value)
                words[a] = K//2+2*abs(q-K) if d%2 else value
                words[b] = rounded(value, q//2 if uniform else residual, q)
            plain = max(plain, *words[:8])
            weighted = max(weighted, *words[8:])
        assert 2*plain >= LIMIT
        start = plain+weighted
    peaks[0] = start
    if not uniform:
        assert max(peaks) < LIMIT
        assert 4*rounded(start, q//2, q) <= 3*q
    output = 0
    for w, t in bank[1024:]:
        assert abs(R*w-q*t) == error(w, q)
        output = max(output, rounded(start, error(w, q), q))
    return peaks[::-1], output


def audit(point):
    data = sources(point)
    layout = data[front.LAYOUT]
    seams(layout)
    graph = dependencies(layout)
    actual, failed, exits = [], [], []
    records = banks(data)
    moduli = [bank[0][0] for bank in records]
    for index, bank in enumerate(records):
        verify(bank, moduli, index, point)
        physical, cap = bound(bank, graph, False)
        uniform, _ = bound(bank, graph, True)
        actual.append(physical)
        exits.append(cap)
        if max(uniform) >= LIMIT:
            failed.append((bank[0][0], max(uniform)))
    assert len(failed) == 2
    print(point, "depths 8 to 0", *map(max, zip(*actual, strict=True)))
    print("Uniform failures", failed, "largest scaled exit", max(exits))
    return actual


if __name__ == "__main__":
    assert audit("one") == audit("four")
