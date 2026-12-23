"""Check direct base-3 exponent shifts to neighbors of archived Mersenne moduli."""

from collections import Counter, defaultdict
import csv
import gzip
from hashlib import sha256
import json
from random import Random
import re

from check import HERE, SNAPSHOT, require


WORD = 1 << 64
MAX_UP = 128
INDEX_BITS = 29


def read_archive():
    reports = json.loads((SNAPSHOT / "delta.json").read_bytes())["reports"]
    sources = {}
    by_type = Counter()
    endpoints = defaultdict(set)
    with_errors = 0
    for name in ("all-prp.csv.gz", "all-prpcf.csv.gz"):
        raw = gzip.decompress((SNAPSHOT / name).read_bytes())
        digest = sha256(raw).hexdigest()
        require(digest == reports[name]["sha256"], "archive changed")
        lines = iter(raw.decode().splitlines())
        count = 0
        for heading in lines:
            if not heading:
                continue
            length, section = heading.split(" ", 1)
            fields = next(lines).split(",")
            records = csv.DictReader((next(lines) for _ in range(int(length))), fieldnames=fields)
            pattern = r"[0-9A-F]{14}__" if "Unverified" in section else r"[0-9A-F]{16}"
            for row in records:
                count += 1
                p = int(row["Exponent"])
                kind = row["ResidueType"]
                word = row["Residue"].upper()
                require(p >= 67 and p % 2 == 1, "expected a large odd exponent")
                require(row["ResidueBase"] == "3", "expected a base-3 endpoint")
                require(re.fullmatch(pattern, word), "unexpected word or mask")
                require(kind in ("0", "1", "4", "5"), "unknown endpoint type")
                by_type[kind] += 1
                if kind == "0":
                    continue
                with_errors += bool(row["Error code"])
                # Types 1 and 5 represent the same whole-parent exponent.
                mode = int(kind == "4")
                endpoints[mode, p, word].add(kind)
        sources[name] = dict(rows=count, sha256=digest, url=reports[name]["url"])

    keys = sorted(endpoints)
    require(len(keys) == len({(mode, p) for mode, p, _ in keys}),
            "multiple words per exponent and mode")
    counts = Counter(("half" if mode else "standard") +
                     ("_masked" if "_" in word else "_full") for mode, _, word in keys)
    parents = {p for _, p, _ in keys}
    audit = dict(sources=sources, raw_rows_by_type=dict(sorted(by_type.items())),
                 skipped_type_0=by_type["0"], retained_rows_with_error_codes=with_errors,
                 type_5_also_type_1=sum(kinds == {"1", "5"} for kinds in endpoints.values()),
                 duplicate_rows=sum(by_type.values()) - by_type["0"] - len(keys),
                 unique_endpoints=len(keys), by_mode_and_mask=dict(sorted(counts.items())),
                 exponents=len(parents), exponent_range=[min(parents), max(parents)])
    return keys, audit


def max_down(p):
    # 3^190537 < 2^301994 is checked with exact integers in run().
    return (p - 2) * 190537 // 301994 - 1


def down_word(mode, parity, sign, index):
    t = 2 * index + parity
    power = pow(3, t + mode, WORD)
    if sign > 0:
        return power
    return (-1 - 2 * t - power) % WORD


def recover_down(mode, parity, sign, word):
    """Invert the predicted low word one binary digit at a time."""
    offset = 3 if sign > 0 else 2
    index = 0
    if (word - down_word(mode, parity, sign, index)) % (1 << offset):
        return None
    for bit in range(INDEX_BITS):
        difference = word - down_word(mode, parity, sign, index)
        if (difference >> (offset + bit)) & 1:
            index += 1 << bit
    if down_word(mode, parity, sign, index) == word:
        return 2 * index + parity
    return None


def up_word(mode, p, h):
    """Return the necessary word, or None if 3 divides the neighbor."""
    distance = (1 + mode) * h
    n12 = (7 + distance) % 12
    if n12 % 3 == 0:
        return None
    sign = 1 if mode == 0 or n12 in (1, 11) else -1
    power = 3 ** (h - mode)
    n_mod_power = (pow(2, p, power) + distance - 1) % power
    multiplier = -sign * pow(n_mod_power, -1, power) % power
    return (sign + multiplier * (distance - 1)) * pow(power, -1, WORD) % WORD


def scan(keys):
    smaller_pairs = larger_pairs = inversions = upper_words = 0
    smaller_hits = []
    larger_hits = []
    # For the same p, the half-exponent range contains the standard range.
    widths = defaultdict(int)
    for mode, p, text in keys:
        first_word = int(text.replace("__", "00"), 16)
        completions = 256 if text.endswith("__") else 1
        limit = max_down(p)
        require(0 < limit < 2 << INDEX_BITS, "insufficient lifting precision")
        stride = 2 - mode
        smaller_pairs += limit // stride
        widths[p] = max(widths[p], limit // stride)
        for parity in range(1 + mode):
            for sign in ((1, -1) if mode else (1,)):
                for word in range(first_word, first_word + completions):
                    inversions += 1
                    t = recover_down(mode, parity, sign, word)
                    if t is not None and 1 <= t <= limit:
                        smaller_hits.append([mode, p, text, sign, t])

        for h in range(stride, MAX_UP + 1, stride):
            larger_pairs += 1
            predicted = up_word(mode, p, h)
            if predicted is None:
                continue
            upper_words += 1
            if first_word <= predicted < first_word + completions:
                larger_hits.append([mode, p, text, h])

    half_count = sum(mode for mode, _, _ in keys)
    distinct_up = half_count * MAX_UP + (len(widths) - half_count) * (MAX_UP // 2)
    limits = [max_down(p) for p in widths]
    return dict(smaller=dict(limit_range=[min(limits), max(limits)], pairs=smaller_pairs,
                             distinct_moduli=sum(widths.values()), inversions=inversions,
                             compatible=smaller_hits),
                larger=dict(limit=MAX_UP, pairs=larger_pairs, distinct_moduli=distinct_up,
                            coprime_to_three=upper_words, compatible=larger_hits),
                pairs=smaller_pairs + larger_pairs,
                distinct_moduli=sum(widths.values()) + distinct_up)


def controls():
    rng = Random(0)
    indices = [0, 1, (1 << INDEX_BITS) - 1]
    indices.extend(rng.randrange(1 << INDEX_BITS) for _ in range(100))
    checks = 0
    for index in indices:
        for mode, parity, sign in ((0, 0, 1), (1, 0, 1), (1, 1, 1), (1, 0, -1), (1, 1, -1)):
            t = 2 * index + parity
            word = down_word(mode, parity, sign, index)
            require(recover_down(mode, parity, sign, word) == t, "failed inversion")
            require(recover_down(mode, parity, sign, word ^ (1 << 63)) is None,
                    "accepted flipped high bit")
            checks += 2

    direct = 0
    for p in (67, 89, 97, 127, 257, 521, 607, 1231):
        parent = (1 << p) - 1
        for mode in (0, 1):
            for shift in range(-max_down(p), MAX_UP + 1):
                if shift == 0 or (mode == 0 and shift % 2):
                    continue
                n = parent + (1 + mode) * shift
                if n % 3 == 0:
                    if shift > 0:
                        require(up_word(mode, p, shift) is None, "missed factor 3")
                    continue
                sign = 1 if mode == 0 or n % 12 in (1, 11) else -1
                residue = sign * pow(3, mode - shift, n) % n
                if residue >= parent:
                    continue
                if shift < 0:
                    t = -shift
                    require(residue + n >= parent, "multiple possible source residues")
                    require(recover_down(mode, t % 2, sign, residue % WORD) == t,
                            "direct negative-shift mismatch")
                else:
                    require(up_word(mode, p, shift) == residue % WORD,
                            "direct positive-shift mismatch")
                direct += 1

    # Synthetic low words with a hidden byte must survive the full scan.
    masked = 0
    for mode, p, t in ((0, 521, 12), (1, 607, 10)):
        lower = down_word(mode, 0, 1, t // 2)
        upper = up_word(mode, p, 6)
        for direction, word, parameters in (("smaller", lower, [1, t]), ("larger", upper, [6])):
            text = f"{word:016X}"[:14] + "__"
            hits = scan([(mode, p, text)])[direction]["compatible"]
            require([mode, p, text] + parameters in hits, "missed masked positive control")
            masked += 1
    return dict(inverse_lift_checks=checks, direct_residues=direct, masked_positive=masked)


def run():
    require(3**190537 < 1 << 301994, "bad logarithm bound")
    keys, audit = read_archive()
    return dict(archive=audit, shifts=scan(keys), controls=controls())


if __name__ == "__main__":
    actual = run()
    expected = json.loads((HERE / "shift.json").read_bytes())
    require(actual == expected, "shift results changed")
    print(json.dumps(actual["shifts"], indent=2))
    print(actual["controls"])
