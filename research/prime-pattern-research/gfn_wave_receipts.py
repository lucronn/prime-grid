"""Small single-writer fault simulation for the split GFN span and its retry receipt."""

from collections import Counter
from copy import copy
from dataclasses import asdict, dataclass, replace
from decimal import Decimal as D
from hashlib import sha256
import json
from pathlib import Path
from tempfile import TemporaryDirectory

from gfn_skip_scale_checkpoint import direct
from gfn_stream import synced, sync_dir
from gfn_wave_bisect_price import PLANS, YEAR


HEADER = 4096


@dataclass(frozen=True)
class Span:
    run: int = 19
    rank: int = 11
    span: int = 14
    parent: int = 29
    modulus: int = 7
    seed: int = 1
    first: int = 3
    width: int = 3
    split: int = 2
    chunks: tuple = (0, 0, 0, 0)

    def identity(self):
        # The physical controller uses its existing input and schedule digest.
        return sha256(json.dumps(asdict(self), sort_keys=True).encode()).hexdigest()

    def reference(self):
        bits = self.first+(len(self.chunks)-1)*self.width
        exponent = 0
        for word in self.chunks:
            exponent = (exponent << self.width)+word
        return pow(self.seed, 1 << bits, self.modulus)*pow(3, exponent, self.modulus) % self.modulus


@dataclass(frozen=True)
class Ticket:
    attempt: int = 1
    mode: str = "original"
    source: int = 0
    values: tuple = ()

    def encode(self, job):
        sizes = {"original": 0, "left": 2, "right": 1}
        if self.mode not in sizes or len(self.values) != sizes[self.mode]:
            raise ValueError("mode and payload disagree")
        if type(self.attempt) is not int or type(self.source) is not int:
            raise ValueError("invalid integer fields")
        if not 1 <= self.attempt <= 8 or not 0 <= self.source < self.attempt:
            raise ValueError("attempt order")
        if bool(self.source) != bool(self.values):
            raise ValueError("source not bound")
        if self.values and not 0 < self.values[0] < job.modulus:
            raise ValueError("invalid midpoint")
        if any(type(v) is not int or not 0 <= v < job.modulus for v in self.values):
            raise ValueError("invalid packed value")
        fields = [job.identity(), self.attempt, self.mode, self.source]
        header = json.dumps(fields, separators=(",", ":")).encode()
        width = (job.modulus.bit_length()+7)//8
        assert len(header)+1 <= HEADER
        return header+b"\n"+b"".join(value.to_bytes(width, "big") for value in self.values)

    @classmethod
    def decode(cls, job, payload):
        header, marker, body = payload.partition(b"\n")
        if not marker:
            raise ValueError("missing boundary")
        identity, attempt, mode, source = json.loads(header)
        if identity != job.identity():
            raise ValueError("wrong parent or schedule")
        width = (job.modulus.bit_length()+7)//8
        values = tuple(int.from_bytes(body[i:i+width], "big") for i in range(0, len(body), width))
        ticket = cls(attempt, mode, source, values)
        if ticket.encode(job) != payload:
            raise ValueError("noncanonical encoding")
        return ticket


class Disk:
    """Two alternating generations in a temporary directory. One trusted writer."""

    def __init__(self, folder):
        self.folder = folder

    def __setitem__(self, key, data):
        with TemporaryDirectory(dir=self.folder) as stage:
            path = Path(stage)/"pending"
            synced(path, data)
            path.replace(self.folder/key)
            sync_dir(self.folder)

    def __getitem__(self, key):
        return (self.folder/key).read_bytes()


class Controller:
    """Model an atomic trusted head. Every call runs on the serialized control lane."""

    def __init__(self, job, copies, cap=7):
        self.job = job
        self.copies = copies
        self.cap = cap
        self.phase = "ready"
        self.paid = 0
        self.anchor = None
        self.live = None
        self.diagnoses = 0

    def key(self, replica):
        return f"{self.paid % 2}-{replica}"

    def claim(self):
        if self.phase != "ready":
            raise ValueError("head is not ready")
        self.phase = "claimed"
        if not self.paid:
            self.live = Ticket()
            return self.live
        try:
            first, second = (self.copies[self.key(j)] for j in (0, 1))
            if first != second or sha256(first).digest() != self.anchor:
                raise ValueError("corrupt or stale pair")
            ticket = Ticket.decode(self.job, first)
            if ticket.attempt != self.paid+1:
                raise ValueError("spent generation")
            self.live = ticket
            return self.live
        except (ValueError, KeyError, OSError):
            self.phase = "unresolved"
            raise

    def authorize(self, current):
        if self.phase != "claimed" or current is not self.live or current.attempt != self.paid+1:
            raise ValueError("stale claimant")

    def reserve(self, current, decide):
        self.authorize(current)
        if current.attempt == 8:
            self.phase = "quarantine"
            return None
        if self.paid == self.cap:
            self.phase = "denied"
            return None
        self.paid += 1
        self.phase = "reserved"
        next_ticket = decide()
        if next_ticket.attempt != self.paid+1:
            raise ValueError("invalid successor")
        data = next_ticket.encode(self.job)
        self.anchor = sha256(data).digest()
        self.phase = "sealed"
        return data

    def publish(self, data, cut=None):
        # Persistence can be retried using only the exact already sealed bytes.
        if self.phase != "sealed" or sha256(data).digest() != self.anchor:
            raise ValueError("late writer or conflicting receipt")
        for replica in (0, 1):
            key = self.key(replica)
            self.copies[key] = data
            if cut == 2*replica:
                return
            if self.copies[key] != data:
                raise ValueError("readback failed")
            if cut == 2*replica+1:
                return
        self.phase = "ready"

    def lose_executor(self):
        if self.phase not in ("claimed", "reserved", "sealed"):
            raise ValueError("no in-flight attempt")
        self.phase = "unresolved"


def blocked(call):
    try:
        call()
    except ValueError:
        return
    raise AssertionError("uncommitted action accepted")


def tree(control, count):
    """Exercise the head on each distinct prefix, regardless of arithmetic frequency."""
    def forbidden_diagnosis():
        raise AssertionError("diagnosis after quarantine")

    targets = {"original": ("original", "left", "right", "finish"),
               "left": ("left", "finish", "right", "finish"),
               "right": ("right", "finish")}
    current = control.claim()
    mode = current.mode
    for dest in targets[mode]:
        branch = copy(control)
        branch.copies = control.copies.copy()
        count["prefixes"] += 1
        if dest == "finish":
            branch.phase = "complete"
            blocked(branch.claim)
            count["completed"] += 1
            continue
        if current.attempt == 8:
            assert branch.reserve(current, forbidden_diagnosis) is None
            assert branch.phase == "quarantine"
            count["quarantine"] += 1
            continue
        retained = mode == dest != "original"
        count["grants"] += 1
        count["retained"] += retained
        source = current.source if retained else current.attempt
        values = {"original": (), "left": (3, 4), "right": (1,)}[dest]
        successor = Ticket(current.attempt+1, dest, source if values else 0, values)

        def decide():
            blocked(branch.claim)
            count["cuts"] += 1
            return successor

        data = branch.reserve(current, decide)
        blocked(branch.claim)
        count["cuts"] += 1
        for step in range(4):
            branch.publish(data, cut=step)
            blocked(branch.claim)
            count["cuts"] += 1
        branch.publish(data)
        assert branch.phase == "ready" and branch.paid == current.attempt
        assert Ticket.decode(branch.job, branch.copies[branch.key(0)]) == successor
        tree(branch, count)


def receipt_checks():
    job = Span()
    count = Counter()
    tree(Controller(job, {}), count)
    assert tuple(count[k] for k in ("prefixes", "completed", "quarantine", "grants")) == (312, 148, 45, 119)
    assert count["cuts"] == 714 and count["retained"] == 77
    print("Independent tree", dict(count))
    left = Ticket(2, "left", 1, (3, 4))
    raw = left.encode(job)
    for field in asdict(job):
        new = (0, 0, 0, 1) if field == "chunks" else getattr(job, field)+1
        blocked(lambda: Ticket.decode(replace(job, **{field: new}), raw))
    for bad in ((0, 1), (7, 1), (1, 7), (1, -1), (1,), (1, 2, 3)):
        blocked(lambda: replace(left, values=bad).encode(job))
    assert Ticket.decode(job, replace(left, values=(3, 0)).encode(job)).values == (3, 0)
    bad_records = [raw[:i] for i in range(len(raw))]
    bad_records += [raw[:i]+bytes([raw[i] ^ 1])+raw[i+1:] for i in range(len(raw))]
    bad_records += [replace(left, source=1, values=(3, 1)).encode(job),
                    replace(left, attempt=4).encode(job), raw+b"\0"]
    for bad in bad_records:
        for targets in ((0,), (1,), (0, 1)):
            store = {}
            control = Controller(job, store)
            payload = control.reserve(control.claim(), lambda: left)
            control.publish(payload)
            for index in targets:
                store[control.key(index)] = bad
            blocked(control.claim)
            assert control.phase == "unresolved" and control.paid == 1
            blocked(control.claim)
    print("Binding fields, invalid values, replica mutations", len(asdict(job)), 6, 3*len(bad_records))

    # On committed generations two and four the same two file names are reused.
    with TemporaryDirectory() as tmp:
        control = Controller(job, Disk(Path(tmp)))
        current = control.claim()
        for generation in range(2, 5):
            blocked(control.claim)
            payload = control.reserve(current, lambda: replace(left, attempt=generation))
            blocked(control.claim)
            if generation > 2:
                blocked(lambda: control.publish(raw))
            for step in range(4):
                control.publish(payload, cut=step)
                blocked(control.claim)
            control.publish(payload)
            blocked(lambda: control.publish(raw))
            if generation < 4:
                current = control.claim()
                assert current.attempt == generation and current.source == 1
        for i in (0, 1):
            control.copies[control.key(i)] = raw
        blocked(control.claim)
        assert control.paid == 3 and control.phase == "unresolved"
    for phase in ("claimed", "reserved", "sealed"):
        control = Controller(job, {})
        claimed = control.claim()
        if phase == "sealed":
            control.reserve(claimed, lambda: left)
        elif phase == "reserved":
            def cut():
                raise InterruptedError
            try:
                control.reserve(claimed, cut)
            except InterruptedError:
                pass
        assert control.phase == phase
        control.lose_executor()
        blocked(control.claim)
        blocked(lambda: control.publish(raw))
        assert control.paid == int(phase != "claimed")
    print("Disk stage cuts, generation rollback, unresolved cuts", 12, 1, 3)


def attempt(control, current, observations, flips=()):
    """Execute checked original or repair segments using observed transition outputs."""
    control.authorize(current)
    job = control.job
    split = job.split
    end = len(job.chunks)
    trace = list(observations)
    fresh_right = current.mode == "right"
    if fresh_right:
        trace[:split+1] = [None]*split+[current.values[0]]
    else:
        trace[0] = job.seed

    def passed(start, stop, index, label):
        first = job.first if start == 0 else job.width
        expected = direct(trace[start:stop+1], job.chunks[start:stop], first, job.width, index, job.modulus)
        return (expected == trace[stop]) ^ (label in flips)

    def accept(result):
        control.phase = "complete"
        return result

    def retry(mode, values=(), retain=False):
        source = current.source if retain else current.attempt
        return Ticket(current.attempt+1, mode, source if values else 0, values)

    def reject(decide):
        data = control.reserve(current, decide)
        if data is not None:
            control.publish(data)
        return None

    mid, final = trace[split], trace[-1]
    if current.mode == "original":
        if not mid or not passed(0, split, 0, "L0"):
            return reject(lambda: retry("original"))
        if not passed(split, end, 0, "R0"):
            return reject(lambda: retry("right", (mid,)))
        if final and passed(0, end, 1, "all"):
            return accept(final)

        def diagnose():
            control.diagnoses += 1
            if passed(0, split, 1, "L1"):
                return retry("right", (mid,))
            return retry("left", (mid, final))

        return reject(diagnose)
    if not fresh_right:
        if not mid or not all(passed(0, split, row, f"L{row}") for row in (0, 1)):
            return reject(lambda: retry("left", current.values, True))
        previous, saved = current.values
        if previous == mid and saved:
            return accept(saved)
    if not final or not all(passed(split, end, row, f"R{row}") for row in (0, 1)):
        return reject(lambda: retry("right", (mid,), fresh_right))
    return accept(final)


def recovery_checks():
    clean = (1, 1, 1, 1, 1)
    masked = (1, 3, 3, 2, 4)
    zero = (1, 1, 5, 0, 0)
    mixed = Span(modulus=1009, seed=3, first=2, chunks=(1, 3, 7, 4))
    samples = [mixed.seed]
    for i, word in enumerate(mixed.chunks):
        width = mixed.first if i == 0 else mixed.width
        samples.append(pow(samples[-1], 1 << width, mixed.modulus)*3**word % mixed.modulus)
    assert samples[-1] == mixed.reference() and samples[2] != samples[-1]
    examples = (
        (Span(), ((masked, ()), (clean, ())), ("original", "left")),
        (Span(), ((masked, ()), (clean, ("R1",)), (clean, ())), ("original", "left", "right")),
        (Span(modulus=25), ((zero, ("L0",)), (clean, ())), ("original", "left")),
        (Span(), ((clean, ("all", "L1")), (clean, ("L0",)), (clean, ())),
         ("original", "left", "left")),
        (Span(), ((clean, ("R0",)), (clean, ("R1",)), (clean, ())), ("original", "right", "right")),
        (Span(), ((clean, ("L0",)), (clean, ("all",)), (clean, ())), ("original", "original", "right")),
        (mixed, ((samples, ("all", "L1")), (samples, ("L1",)), (samples, ())),
         ("original", "left", "left")),
        (mixed, ((samples, ("all",)), (samples, ())), ("original", "right")),
    )
    for job, sequence, expected in examples:
        with TemporaryDirectory() as tmp:
            control = Controller(job, Disk(Path(tmp)))
            for index, ((observed, flips), mode) in enumerate(zip(sequence, expected, strict=True)):
                current = control.claim()
                assert current.mode == mode and current.attempt == index+1
                if current.mode == "right" and expected[index-1] == "left":
                    assert current.values == (1,) and current.source == 2
                if current.mode == "left" and job.modulus == 25:
                    assert current.values == (5, 0)
                observed_result = attempt(control, current, observed, flips)
                assert (observed_result is None) == (index+1 < len(sequence))
            assert observed_result == job.reference() and control.phase == "complete"
            blocked(control.claim)
    control = Controller(Span(), {})
    first = control.claim()
    foreign = Controller(Span(run=20), {}).claim()
    blocked(lambda: attempt(control, foreign, clean))
    assert attempt(control, first, clean, ("L0",)) is None
    second = control.claim()
    blocked(lambda: attempt(control, first, clean))
    assert attempt(control, second, clean) == 1
    blocked(lambda: attempt(control, second, clean))
    for cap in (0, 7):
        control = Controller(Span(), {}, cap)
        for i in range(cap):
            assert attempt(control, control.claim(), clean, ("L0",)) is None
        assert attempt(control, control.claim(), clean, ("all", "L1")) is None
        assert control.paid == cap and control.diagnoses == 0
        assert control.phase == ("denied" if cap == 0 else "quarantine")
        blocked(control.claim)
    # Same midpoint and modulus with a different suffix of the exponent.
    alternate = Span(chunks=(0, 0, 0, 1))
    assert alternate.reference() == 3 and Span().reference() == 1
    wrong = Ticket(2, "left", 1, (1, alternate.reference())).encode(alternate)
    blocked(lambda: Ticket.decode(Span(), wrong))
    print("Disk recoveries, ticket denial, quarantine, stale splice, stale results", len(examples), 1, 1, 1, 3)


def costs():
    """Charge storage again outside the prior protected-save allowance."""
    packed = (333_192_839+7)//8
    replica = 2*packed+HEADER
    controller = 4*HEADER
    assert replica == 83_302_306
    for repeats in (0, 1):
        traffic = (6+4*repeats)*replica
        minimum = D(traffic+controller)/D("90.69")/10**6
        print("Additional stages, MB/s in residual, worst span bytes", repeats, round(minimum, 6),
              7*traffic+8*controller)
    rate = 100_000_000
    latency = D(".040")
    probability = D(".006222981")
    exposure = 318*sum(probability**j for j in range(8))
    for loss, margin in ((D("1.5e-10"), D("5.2685390e-8")), (D("7e-16"), D("2.4132272e-13"))):
        assert exposure*loss+D("1.1e-22") < margin
        print("Loss per attempt, loss bound", loss, exposure*loss)
    for plan, base in zip(PLANS, ("112578.506777751", "113700.730344538",
                                  "112521.576692088", "113638.870347869"), strict=True):
        attempts = 318*plan.jobs+plan.retries
        volume = attempts*controller+6*replica*plan.retries
        # Allow the four protected head transitions to be separately read back too.
        repeated = 2*attempts*controller+10*replica*plan.retries
        gain = D(plan.years)-D(base)
        price = (D(repeated)/rate+latency*attempts)/YEAR
        saving = gain-price
        new_total = D(base)+price
        assert saving > 100 and D(plan.score)-exposure*D("2e-7") > D(".5")
        break_even = D(volume)/(gain*YEAR)
        allowance = (gain*YEAR-D(volume)/rate)/attempts
        print(plan.case, "traffic once, twice, MB/s break-even and seconds of slack",
              volume, repeated, round(break_even/10**6, 8), round(allowance, 8))
        print("Adverse I/O years, saving, total, %, speedup, loss sensitivity",
              *(round(x, 12) for x in (price, saving, new_total, 100*saving/D(plan.years),
                                        D(plan.years)/new_total, D(plan.score)-exposure*D("2e-7"))))
        starts = plan.jobs+plan.retries
        # Independently price all serial head starts and the remaining handoffs.
        serial = D(4625*starts)
        cold = 400
        overlapped = D((1025+60)*starts+3600*cold)
        combined = new_total-(serial-overlapped)/YEAR
        matched = D(plan.years)
        print("Storage and staging years, saved vs late signs, %, speedup, host years",
              *(round(x, 9) for x in (combined, matched-combined, 100*(1-combined/matched),
                                       matched/combined, D(3600*starts)/YEAR)))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all restart controls")
    receipt_checks()
    recovery_checks()
    costs()
