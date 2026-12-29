"""Fixed-input checks for the four-machine notebook. Python standard library."""
import argparse
import hashlib
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
GROUPS = {
    "quick": [
        "examples.py",
        "delivery/verify_forced.py",
        "tools/src/test_dag71.py",
        "tools/src/strict36_70.py",
    ],
    "lower": [
        "delivery/verify_mark55joint.py",
        "tools/src/stream73.py delivery/mk55joint.json.gz",
        "checks/lower.py",
    ],
    "upper": [
        "delivery/v8415/check.py",
        "tools/src/archive71.py --fixed partial",
        "tools/src/bend_tables.py fixed",
        "tools/src/check_event71.py",
        "tools/src/test_faces71.py",
        "tools/src/joint_table71.py high roof o0 o1 o3 o4 low near_low",
        "delivery/v8407100/check_bridges.py",
        "delivery/v8407100/test_general71.py general y z",
        "delivery/v8407100/check_seam71.py",
        "checks/upper.py",
    ],
    "finite": [
        "tools/src/test_finite_scale.py",
        "tools/src/test_finite_counts.py",
        "tools/src/test_finite_profile.py",
    ],
    "local": [
        "tools/src/newpacket70.py",
        "tools/src/packet70.py",
        "tools/src/checkmix70.py",
        "tools/src/support70.py",
        "tools/src/checkdirect70.py",
        "tools/src/barrier70.py",
        "tools/src/join36_70.py",
        "tools/src/peakverify70.py a prefix roof o0 o1",
        "tools/src/peakverify70.py b prefix roof o0 o1",
        "tools/src/core36_70.py",
        "tools/src/stranded70.py b",
        "tools/src/interior70.py",
        "tools/src/extension70.py",
        "tools/src/strict36_70.py",
        "checks/local.py",
        "tools/lib/handoff70/u4/u4.py",
    ],
    "lemmas": [
        "delivery/check_subset19.py", "delivery/check_funnel20.py",
        "delivery/hidden_tail.py", "delivery/test_five.py",
        "delivery/test_five_shape.py", "delivery/test_five_guard.py",
        "delivery/test_five_boundary.py", "delivery/test_five_four.py",
        "delivery/test_five_eight.py", "delivery/test_five_sixteen.py",
        "delivery/check6555.py", "delivery/resolution6555.py",
        "tools/src/test_farther.py", "tools/src/test_farther_boxes.py",
        "tools/src/test_height_rank71.py", "tools/src/test_polygon71.py",
        "tools/src/test_interval71.py", "tools/src/test_pinned_rows71.py",
    ],
}

def integrity():
    seen = set()
    for line in (ROOT / "SHA256SUMS").read_text(encoding="utf8").splitlines():
        expected, name = line.split("  ", 1)
        path = (ROOT / name).resolve()
        if not path.is_relative_to(ROOT) or name in seen:
            raise ValueError(name)
        if hashlib.sha256(path.read_bytes()).hexdigest() != expected:
            raise ValueError("SHA-256 mismatch in " + name)
        seen.add(name)
    print("Matched", len(seen), "SHA-256 entries", flush=True)

def main():
    if not __debug__:
        raise SystemExit("Assertions must be enabled.")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("group", nargs="?", default="quick", choices=["hash", *GROUPS, "all"])
    group = cli.parse_args().group
    integrity()
    groups = list(GROUPS) if group == "all" else ([] if group == "hash" else [group])
    commands = dict.fromkeys(task for name in groups for task in GROUPS[name])
    for task in commands:
        print("\n>", task, flush=True)
        subprocess.run([sys.executable, "-B", "-S", "-X", "utf8", *task.split()],
                       cwd=ROOT, check=True)
    print("Passed", len(commands), "checks")

if __name__ == "__main__":
    main()
