"""Small exact examples. Run with python -B -S examples.py at the repository root."""
from fractions import Fraction as F
from pathlib import Path
import sys
import gzip
import json

root = Path(__file__).resolve().parent
sys.path.insert(0, str(root / "delivery/v8407100"))
from online8407100 import Scheduler, rules, bound
from finite_profile import balanced, relocate, settings

def schedule():
    jobs = [26715929] * 4 + [73284071] * 4
    s = Scheduler()
    reply = [s.push(x) for x in jobs]
    assert reply == [2, 3, 0, 1, 1, 0, 2, 0]
    assert s.loads == [173284071, 100000000, 100000000, 26715929]
    assert rules.opt4(sorted(jobs, reverse=True)) == 100000000
    assert max(s.loads) / F(100000000) == bound
    other = Scheduler()
    assert [other.push(F(p, 3)) for p in jobs] == reply
    assert all(x == 3*y for x, y in zip(s.loads, other.loads, strict=True))
    print("Tight rule example", reply, "ratio", bound)

def joint_front():
    # Follow the provided rule until the front stops. Tie-breaking matches loads to slots.
    price, front, tail = json.loads(gzip.decompress((root / "delivery/mk55joint.json.gz").read_bytes()))
    lower = F(3521550838293073156, 2032244058669885625)
    assert F(price) < lower and len(tail) == 6912
    s = Scheduler()
    node, jobs = 0, []
    while node >= 0:
        x, word, loads, children = front[str(node)]
        before = s.loads.copy()
        assert sorted(before) == sorted(loads)
        machine = s.push(x)
        jobs.append(x)
        node = children[loads.index(before[machine])]
    cap = max(sum(p for p, label in zip(jobs, word, strict=True) if label == i) for i in "0123")
    b12 = max(F(sum(jobs), 4), rules.opt4(sorted(jobs, reverse=True)[:12]))
    assert lower * cap <= max(s.loads) <= bound * b12 <= bound * cap
    print("Joint tree, one path", len(jobs), "jobs, ratio to supplied packing", max(s.loads) / F(cap))
    print("Exact gap", bound - lower)

def groups():
    assert settings(8) == (2, 3, 8)
    assert balanced(3, 14) == (4, 5, 5)
    diff, labels, moves = relocate([([5, 8], [0, 3], [8, 5])])
    assert diff == (0, 0, 0, 0) and moves == 1 and labels == [[3, 0]]
    print("Within-class exchange", moves, "swap, load changes", diff)

if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions must be enabled.")
    schedule()
    joint_front()
    groups()
