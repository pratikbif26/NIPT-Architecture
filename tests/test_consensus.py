import json
import subprocess
import sys

BIN = "bin/generate_consensus_report.py"
BM = "test_data/biomarkers.csv"


def run(tmp, sample, arm1, arm2, aberrations=None, biomarkers=BM):
    """arm1/arm2: {chr: z}; others 0.0. Returns the summary dict."""
    cmd = [sys.executable, BIN, "--sample-id", sample, "--fetal-fraction", "0.08", "--mapping-rate", "99",
           "--biomarkers", biomarkers, "--summary-json", f"{tmp}/s.json", "--summary-html", f"{tmp}/s.html",
           "--consensus-report", f"{tmp}/r.txt"]
    for c in range(1, 23):
        cmd += [f"--zscore-{c}", str(arm1.get(c, 0.0)), f"--arm2-z{c}", str(arm2.get(c, 0.0))]
    if aberrations:
        cmd += ["--aberrations", aberrations]
    subprocess.run(cmd, check=True, capture_output=True)
    return json.load(open(f"{tmp}/s.json"))


def test_high_z_normal_biomarkers_both_arms(tmp):
    d = run(tmp, "S_NORMAL", {21: 5.0}, {21: 4.8})
    assert d["consensus_status"] == "High Risk - Confirmed by Both Algorithms"
    assert d["arm1_assessments"]["chr21"] == "High Confidence RCA"


def test_high_z_abnormal_biomarkers_is_suspected_cpm(tmp):
    d = run(tmp, "S_ABNORMAL", {21: 5.0}, {21: 4.8})
    assert d["consensus_status"] == "Suspected CPM - Confirmed by Both Algorithms"
    assert d["arm1_assessments"]["chr21"] == "Potential False Positive (Suspected CPM)"
    assert d["rca_detected"] is False


def test_one_arm_high_is_disagreement(tmp):
    d = run(tmp, "S_NORMAL", {21: 5.0}, {})
    assert d["consensus_status"].startswith("High Risk - Algorithm Disagreement")
    assert d["algorithm_agreement"] is False
    d = run(tmp, "S_NORMAL", {}, {18: -4.0})
    assert d["algorithm_agreement"] is False


def test_both_high_confirmed(tmp):
    d = run(tmp, "S_NORMAL", {18: 3.5}, {18: 3.2})
    assert d["consensus_status"] == "High Risk - Confirmed by Both Algorithms"


def test_missing_biomarkers_never_high_confidence(tmp):
    d = run(tmp, "S_MISSING", {21: 5.0}, {21: 5.0})
    assert "Biomarkers Unavailable" in d["consensus_status"]
    assert d["biomarkers"] is None
    assert "High Confidence" not in json.dumps(d["arm1_assessments"])


def test_unparsable_biomarkers_unavailable(tmp):
    d = run(tmp, "S_BADVAL", {21: 5.0}, {21: 5.0})
    assert d["biomarkers"] is None


def test_substring_id_does_not_match(tmp):
    d = run(tmp, "S_NORM", {}, {})
    assert d["biomarkers"] is None


def test_moderate_and_low(tmp):
    assert run(tmp, "S_NORMAL", {13: 2.7}, {})["consensus_status"] == "Moderate Risk - Follow-up Recommended"
    assert run(tmp, "S_NORMAL", {}, {})["consensus_status"] == "Low Risk"


def test_1p36_microdeletion_flagged(tmp):
    d = run(tmp, "S_NORMAL", {}, {}, aberrations="test_data/del1p36_aberrations.bed")
    assert d["rca_detected"] is True
    assert d["subchromosomal_cnvs"][0]["chr"] == "1" and d["subchromosomal_cnvs"][0]["end"] == 28000000
    assert d["consensus_status"].startswith("Sub-chromosomal CNV")


def test_euploid_aberrations_not_flagged(tmp):
    d = run(tmp, "S_NORMAL", {}, {}, aberrations="test_data/euploid_aberrations.bed")
    assert d["subchromosomal_cnvs"] == [] and d["consensus_status"] == "Low Risk"


def test_missing_z_arg_fails(tmp):
    r = subprocess.run([sys.executable, BIN, "--sample-id", "x"], capture_output=True)
    assert r.returncode != 0
