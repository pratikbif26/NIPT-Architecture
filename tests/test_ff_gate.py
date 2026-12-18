import subprocess
import sys


def gate(tmp, seqff_text):
    sf = tmp / "s.txt"
    sf.write_text(seqff_text)
    cmd = [sys.executable, "bin/ff_decision_gate.py", "--sample-id", "X", "--seqff", str(sf),
           "--report", str(tmp / "r"), "--summary", str(tmp / "s.json"), "--gate-tsv", str(tmp / "g.tsv")]
    return subprocess.run(cmd, capture_output=True, text=True), tmp / "g.tsv"


def test_pass(tmp):
    r, g = gate(tmp, "sample_id\tseqff_fraction\nX\t0.05\n")
    assert r.returncode == 0 and g.read_text().strip().endswith("PASS")


def test_fail(tmp):
    r, g = gate(tmp, "sample_id\tseqff_fraction\nX\t0.03\n")
    assert r.returncode == 0 and g.read_text().strip().endswith("FAIL")


def test_boundary_passes(tmp):
    r, g = gate(tmp, "sample_id\tseqff_fraction\nX\t0.04\n")
    assert g.read_text().strip().endswith("PASS")


def test_garbage_fails_loudly(tmp):
    r, _ = gate(tmp, "garbage\n")
    assert r.returncode != 0 and "ERROR" in r.stderr
    r, _ = gate(tmp, "sample_id\tseqff_fraction\nX\tabc\n")
    assert r.returncode != 0
