"""Transfer all sixteen layers of the longest straight Prime Grid run to a new interval."""
from collections import Counter
from hashlib import sha256
from pathlib import Path
from struct import iter_unpack, pack
from subprocess import run
from tempfile import TemporaryDirectory

import numpy as np
from flint import ctx, fmpz

from grid_circle_overlay import END, GRID, compile_native, remaining_mask as previous_mask
from grid_companion_powers import viewer_sieve
from grid_straight_runs import RECORD
from proth_eta import COUNT, EXPONENT
from proth_eta_artin import clear

LAYERS, FIRST, GAP = RECORD
STOP = END + LAYERS*GAP
BEFORE = 4_792_240
PAIR_FILE = Path(__file__).with_suffix(".pairs")
PAIR_HASH = "bf890b8ca855d96384fc596c0bf0d458641bc7b1168f10d6537b53e522f8d336"
MASK_HASH = "7583f9be9061dbc607bb0dc89dd76158093cf9458190ef11f1af7e955292a423"
ELIGIBLE = 4_790_479


def layers():
    """Bit i indicates that END + 1 + r + GAP*i is prime."""
    source = GRID.with_name("Explore Prime Grid.html").read_text()
    sieve = source[source.index("function sieveRow("):source.index("const centerComposite")]
    data = viewer_sieve(STOP, sieve+f"""
        const codes=new Uint16Array({GAP});
        for(let i=0;i<{LAYERS};i++) {{
            const start={END+1}+i*codes.length;
            for(let r=0;r<codes.length;r+=262144) {{
                const length=Math.min(262144,codes.length-r);
                const high=start+r+length-1;
                const row=primeProgression(high,length,1);
                for(let j=0;j<length;j++) codes[r+j]|=row[length-1-j]<<i;
            }}
        }}
        process.stdout.write(Buffer.from(codes.buffer));
    """)
    mask = np.frombuffer(data, np.uint16)
    assert len(mask) == GAP
    for p in (2, 3, 5, 7, 11, 13, 17, 19):
        assert not np.any(mask[(-END-1) % p::p])
    r = (FIRST-END-1) % GAP
    print("At the original residue, offsets with prime divisors to test",
          [i for i in range(LAYERS) if int(mask[r]) >> i & 1])
    return mask


def search(before, exe):
    mask = layers()
    sizes = np.bitwise_count(mask)
    print("Groups by number of prime positions", np.bincount(sizes, minlength=LAYERS+1))
    count = np.zeros(LAYERS+1, np.int64)
    expected = np.zeros(LAYERS+1)
    found = np.zeros(LAYERS+1, np.int64)
    pairs = []
    total = 0
    for i in range(LAYERS):
        rows = np.flatnonzero(mask & (1 << i))
        q = (rows+END+1+i*GAP).astype(np.uint64)
        total += int(q.sum())
        group = sizes[rows]
        count += np.bincount(group, minlength=LAYERS+1)
        expected += np.bincount(group, weights=BEFORE/q, minlength=LAYERS+1)
        result = run(["rtk", "proxy", exe, "--grid"], input=before+q.tobytes(),
                     check=True, capture_output=True)
        words = np.frombuffer(result.stdout, np.uint64)
        indices = np.searchsorted(q, words >> 26)
        assert np.all(q[indices] == words >> 26)
        found += np.bincount(group[indices], minlength=LAYERS+1)
        for word in words.tolist():
            p, t = divmod(word, COUNT)
            pairs.append((t, p))
    assert count.sum() == sizes.sum() == 6_574_601
    assert total == 117_004_265_758_775_787
    assert count[8:].sum() == 306_202 and found[8:].sum() == 72
    print("Prime sum", total)
    for k in (1, 4, 8, 10, 12):
        print("At least, primes tested, expected, observed", k, count[k:].sum(),
              round(expected[k:].sum(), 5), found[k:].sum())
    t, q = max(pairs, key=lambda pair: sizes[(pair[1]-END-1) % GAP])
    r = (q-END-1) % GAP
    print("Densest example", t, q, END+1+r, bin(int(mask[r])), pow(2, EXPONENT, q))
    return b"".join(pack("<IQ", t, p) for t, p in pairs)


def verify(data, before):
    if sha256(data).hexdigest() != PAIR_HASH:
        raise ValueError("Unexpected divisor list")
    pairs = list(iter_unpack("<IQ", data))
    last = END
    for t, q in pairs:
        assert last < q <= STOP and fmpz(q).is_prime()
        assert t < COUNT and (before[t//8] >> (t % 8)) & 1
        assert (1+(2+3*t)*pow(2, EXPONENT, q)) % q == 0
        last = q
    counts = Counter(t for t, q in pairs)
    after = clear(before, pairs)
    if sha256(after).hexdigest() != MASK_HASH:
        raise ValueError("Unexpected mask after the sixteen layers")
    assert int.from_bytes(after, "little").bit_count() == BEFORE-len(counts) == ELIGIBLE
    assert after[0] & 3 == 0
    print("Pairs, multiplicities, survivors", len(pairs), Counter(counts.values()), BEFORE-len(counts))
    print("SHA256", sha256(data).hexdigest(), sha256(after).hexdigest())
    return after


def remaining_mask():
    return verify(PAIR_FILE.read_bytes(), previous_mask())


def replay():
    before = previous_mask()
    with TemporaryDirectory() as folder:
        data = search(before, compile_native(folder, "proth_eta_band34"))
        verify(data, before)
        other = compile_native(folder, "grid_circle_verify", "-DSTRAIGHT_GRID")
        independent = run(["rtk", "proxy", other], input=before, check=True, stdout=-1)
        assert data == independent.stdout
    if PAIR_FILE.exists():
        assert data == PAIR_FILE.read_bytes()
    else:
        PAIR_FILE.write_bytes(data)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    replay()
