#!/usr/bin/env python3
import argparse
import json
import os
import csv
import sys

Z_HIGH = 3.0
Z_MODERATE = 2.5
MOM_LOW, MOM_HIGH = 0.5, 2.0


def load_biomarkers(biomarkers_file, sample_id):
    """Return {"PAPPA_MoM", "PlGF_MoM"} for an exact Sample_ID match, else None (never a default)."""
    if not biomarkers_file or not os.path.exists(biomarkers_file):
        print(f"WARNING: biomarkers file not found: {biomarkers_file}", file=sys.stderr)
        return None
    try:
        with open(biomarkers_file, newline="") as f:
            for row in csv.DictReader(f):
                if row["Sample_ID"].strip() == sample_id:
                    return {"PAPPA_MoM": float(row["PAPPA_MoM"]), "PlGF_MoM": float(row["PlGF_MoM"])}
    except (KeyError, ValueError) as e:
        print(f"WARNING: unparsable biomarkers for {sample_id}: {e!r}", file=sys.stderr)
        return None
    print(f"WARNING: no biomarker row for {sample_id}", file=sys.stderr)
    return None


def biomarkers_abnormal(biomarkers):
    return any(not (MOM_LOW <= biomarkers[k] <= MOM_HIGH) for k in ("PAPPA_MoM", "PlGF_MoM"))


def assess_chromosome_risk(z_score, biomarkers):
    """Per-chromosome call from |Z| and placental biomarkers (None = unavailable)."""
    if abs(z_score) > Z_HIGH:
        if biomarkers is None:
            return "High Risk (Biomarkers Unavailable)"
        if biomarkers_abnormal(biomarkers):
            # abnormal PAPP-A/PlGF suggests a placental origin (e.g. CPM): possible false positive
            return "Potential False Positive (Suspected CPM)"
        return "High Confidence RCA"
    if abs(z_score) > Z_MODERATE:
        return "Moderate Risk"
    return "Normal"


def read_aberrations(path):
    """Return WisecondorX aberration segments with |zscore| > Z_HIGH (header: chr start end ratio zscore type)."""
    segs = []
    if not path:
        return segs
    with open(path) as f:
        rows = [ln.rstrip("\n").split("\t") for ln in f if ln.strip()]
    for r in rows[1:] if rows and rows[0][0] == "chr" else rows:
        try:
            z = float(r[4])
        except (ValueError, IndexError):
            sys.exit(f"ERROR: bad aberrations row in {path}: {r!r}")
        if abs(z) > Z_HIGH:
            segs.append({"chr": r[0].replace("chr", ""), "start": int(r[1]), "end": int(r[2]), "zscore": z,
                         "type": r[5] if len(r) > 5 else ""})
    return segs


def get_overall_status(assessments):
    vals = list(assessments.values())
    if any("High Confidence RCA" in v for v in vals):
        return "High Risk - High Confidence RCA Detected"
    if any("Biomarkers Unavailable" in v for v in vals):
        return "High Risk - Biomarkers Unavailable"
    if any("Suspected CPM" in v for v in vals):
        return "High Risk - Potential False Positive (Suspected CPM)"
    if any("Moderate Risk" in v for v in vals):
        return "Moderate Risk - Follow-up Recommended"
    return "Low Risk"


def consensus(arm1_status, arm2_status, biomarkers, cnvs):
    """Return (consensus_status, algorithm_agreement)."""
    h1, h2 = "High Risk" in arm1_status, "High Risk" in arm2_status
    if h1 and h2:
        if biomarkers is None:
            return "High Risk - Biomarkers Unavailable (Both Algorithms High)", True
        if biomarkers_abnormal(biomarkers):
            return "Suspected CPM - Confirmed by Both Algorithms", True
        return "High Risk - Confirmed by Both Algorithms", True
    if h1 != h2:
        return "High Risk - Algorithm Disagreement (Requires Follow-up)", False
    if cnvs:
        return "Sub-chromosomal CNV Detected (Arm 1 only) - Follow-up Recommended", True
    if "Moderate Risk" in arm1_status or "Moderate Risk" in arm2_status:
        return "Moderate Risk - Follow-up Recommended", True
    return "Low Risk", True


def main():
    parser = argparse.ArgumentParser()
    for chr_num in range(1, 23):
        parser.add_argument(f"--zscore-{chr_num}", type=float, required=True)
        parser.add_argument(f"--arm2-z{chr_num}", type=float, required=True)
    parser.add_argument("--sample-id", required=True)
    parser.add_argument("--fetal-fraction", type=float, required=True)
    parser.add_argument("--mapping-rate", type=float, required=True)
    parser.add_argument("--plot")
    parser.add_argument("--ideogram-dir")
    parser.add_argument("--biomarkers", required=True)
    parser.add_argument("--aberrations")
    parser.add_argument("--summary-json", required=True)
    parser.add_argument("--summary-html", required=True)
    parser.add_argument("--consensus-report", required=True)
    args = parser.parse_args()

    biomarkers = load_biomarkers(args.biomarkers, args.sample_id)
    cnvs = read_aberrations(args.aberrations)

    arm1_zscores, arm2_zscores, arm1_assessments, arm2_assessments = {}, {}, {}, {}
    for chr_num in range(1, 23):
        k = f"chr{chr_num}"
        arm1_zscores[k] = getattr(args, f"zscore_{chr_num}")
        arm2_zscores[k] = getattr(args, f"arm2_z{chr_num}")
        arm1_assessments[k] = assess_chromosome_risk(arm1_zscores[k], biomarkers)
        arm2_assessments[k] = assess_chromosome_risk(arm2_zscores[k], biomarkers)

    arm1_status = get_overall_status(arm1_assessments)
    arm2_status = get_overall_status(arm2_assessments)
    consensus_status, algorithm_agreement = consensus(arm1_status, arm2_status, biomarkers, cnvs)

    data = {
        "sample_id": args.sample_id,
        "fetal_fraction": args.fetal_fraction,
        "mapping_rate_pct": args.mapping_rate,
        "biomarkers": biomarkers,
        "arm1_zscores": arm1_zscores,
        "arm2_zscores": arm2_zscores,
        "arm1_assessments": arm1_assessments,
        "arm2_assessments": arm2_assessments,
        "arm1_status": arm1_status,
        "arm2_status": arm2_status,
        "subchromosomal_cnvs": cnvs,
        "consensus_status": consensus_status,
        "algorithm_agreement": algorithm_agreement,
        "rca_detected": bool(cnvs) or any("RCA" in v for v in list(arm1_assessments.values()) + list(arm2_assessments.values())),
    }

    bm_pappa = f"{biomarkers['PAPPA_MoM']:.2f}" if biomarkers else "unavailable"
    bm_plgf = f"{biomarkers['PlGF_MoM']:.2f}" if biomarkers else "unavailable"

    # Write JSON
    with open(args.summary_json, 'w') as f:
        json.dump(data, f, indent=4)

    # Write consensus report text
    with open(args.consensus_report, 'w') as f:
        f.write(f"NIPT Consensus Report for {args.sample_id}\n")
        f.write("=" * 60 + "\n")
        f.write(f"Sample ID: {args.sample_id}\n")
        f.write(f"Fetal Fraction: {args.fetal_fraction:.1%}\n")
        f.write(f"Mapping Rate: {args.mapping_rate:.1f}%\n")
        f.write(f"PAPPA (MoM): {bm_pappa}\n")
        f.write(f"PlGF (MoM): {bm_plgf}\n")
        for c in cnvs:
            f.write(f"Sub-chromosomal CNV: chr{c['chr']}:{c['start']}-{c['end']} z={c['zscore']:.2f} {c['type']}\n")
        f.write("\n")
        
        f.write("CHROMOSOME ANALYSIS:\n")
        f.write("-" * 40 + "\n")
        f.write(f"{'Chr':<5} {'ARM1 Z':<8} {'ARM1 Risk':<25} {'ARM2 Z':<8} {'ARM2 Risk':<25}\n")
        f.write("-" * 40 + "\n")
        
        for chr_num in range(1, 23):
            chr_name = f"chr{chr_num}"
            f.write(f"{chr_num:<5} {arm1_zscores[chr_name]:<8.3f} {arm1_assessments[chr_name]:<25} {arm2_zscores[chr_name]:<8.3f} {arm2_assessments[chr_name]:<25}\n")
        
        f.write("\nALGORITHM COMPARISON:\n")
        f.write("-" * 40 + "\n")
        f.write(f"ARM1 (WisecondorX) Status: {arm1_status}\n")
        f.write(f"ARM2 (NIPTeR) Status: {arm2_status}\n")
        f.write(f"Algorithm Agreement: {'Yes' if algorithm_agreement else 'No'}\n\n")
        f.write(f"FINAL CONSENSUS: {consensus_status}\n")
        
        if not algorithm_agreement:
            f.write("\nNOTE: Algorithm disagreement detected. Clinical follow-up recommended.\n")
        if data["rca_detected"]:
            f.write("NOTE: Rare Chromosomal Abnormality (RCA) detected.\n")

    # Generate HTML report
    html_content = f"""
<!DOCTYPE html>
<html lang="en">
<head>
    <meta charset="UTF-8">
    <meta name="viewport" content="width=device-width, initial-scale=1.0">
    <title>NIPT Report - {args.sample_id}</title>
    <style>
        body {{
            font-family: Arial, sans-serif;
            margin: 20px;
            background-color: #f5f5f5;
        }}
        .header {{
            background-color: #2c3e50;
            color: white;
            padding: 20px;
            text-align: center;
            border-radius: 8px;
        }}
        .content {{
            background-color: white;
            padding: 20px;
            margin: 20px 0;
            border-radius: 8px;
            box-shadow: 0 2px 4px rgba(0,0,0,0.1);
        }}
        .metrics {{
            display: flex;
            justify-content: space-around;
            margin: 20px 0;
            flex-wrap: wrap;
        }}
        .metric {{
            text-align: center;
            padding: 10px;
            background-color: #ecf0f1;
            border-radius: 5px;
            margin: 5px;
            min-width: 120px;
        }}
        .chromosome-table {{
            width: 100%;
            border-collapse: collapse;
            margin: 20px 0;
        }}
        .chromosome-table th, .chromosome-table td {{
            border: 1px solid #ddd;
            padding: 6px;
            text-align: center;
            font-size: 0.9em;
        }}
        .chromosome-table th {{
            background-color: #3498db;
            color: white;
        }}
        .high-risk {{ background-color: #e74c3c; color: white; }}
        .moderate-risk {{ background-color: #f39c12; color: white; }}
        .normal {{ background-color: #27ae60; color: white; }}
        .fp-risk {{ background-color: #9b59b6; color: white; }}
        .status {{
            font-size: 1.2em;
            font-weight: bold;
            margin: 20px 0;
            padding: 10px;
            border-radius: 5px;
        }}
        .low-risk {{ background-color: #27ae60; color: white; }}
        .high-risk {{ background-color: #e74c3c; color: white; }}
        .moderate-risk-bg {{ background-color: #f39c12; color: white; }}
        .algorithm-comparison {{
            background-color: #ecf0f1;
            padding: 15px;
            border-radius: 5px;
            margin: 20px 0;
        }}
        .warning {{
            background-color: #f39c12;
            color: white;
            padding: 10px;
            border-radius: 5px;
            margin: 10px 0;
        }}
    </style>
</head>
<body>
    <div class="header">
        <h1>NIPT Analysis Report</h1>
        <h2>Sample ID: {args.sample_id}</h2>
        <p>Comprehensive RCA Detection with Biomarker Integration</p>
    </div>

    <div class="content">
        <div class="metrics">
            <div class="metric">
                <h3>Fetal Fraction</h3>
                <p>{args.fetal_fraction:.1%}</p>
            </div>
            <div class="metric">
                <h3>Mapping Rate</h3>
                <p>{args.mapping_rate:.1f}%</p>
            </div>
            <div class="metric">
                <h3>PAPPA (MoM)</h3>
                <p>{bm_pappa}</p>
            </div>
            <div class="metric">
                <h3>PlGF (MoM)</h3>
                <p>{bm_plgf}</p>
            </div>
        </div>

        <h3>Chromosome Analysis (All 1-22)</h3>
        <table class="chromosome-table">
            <tr>
                <th>Chr</th>
                <th>ARM1 Z-score</th>
                <th>ARM1 Risk</th>
                <th>ARM2 Z-score</th>
                <th>ARM2 Risk</th>
            </tr>"""

    for chr_num in range(1, 23):
        chr_name = f"chr{chr_num}"
        z1 = arm1_zscores[chr_name]
        z2 = arm2_zscores[chr_name]
        risk1 = arm1_assessments[chr_name]
        risk2 = arm2_assessments[chr_name]
        
        # Determine CSS class for risk level
        def get_risk_class(risk):
            if "High Confidence RCA" in risk or "Unavailable" in risk:
                return "high-risk"
            elif "Potential False Positive" in risk:
                return "fp-risk"
            elif "Moderate Risk" in risk:
                return "moderate-risk"
            else:
                return "normal"
        
        html_content += f"""
            <tr>
                <td>{chr_num}</td>
                <td>{z1:.3f}</td>
                <td class="{get_risk_class(risk1)}">{risk1}</td>
                <td>{z2:.3f}</td>
                <td class="{get_risk_class(risk2)}">{risk2}</td>
            </tr>"""
    
    html_content += f"""
        </table>

        <div class="algorithm-comparison">
            <h4>Multi-Algorithm Assessment</h4>
            <p><strong>ARM1 (WisecondorX):</strong> {arm1_status}</p>
            <p><strong>ARM2 (NIPTeR):</strong> {arm2_status}</p>
            <p><strong>Algorithm Agreement:</strong> {'Yes' if algorithm_agreement else 'No'}</p>
        </div>"""
    
    if not algorithm_agreement:
        html_content += f"""
        <div class="warning">
            <strong>⚠️ Algorithm Disagreement Detected:</strong> The two analysis methods produced different risk assessments. Clinical follow-up is strongly recommended.
        </div>"""
    
    if data["rca_detected"]:
        html_content += f"""
        <div class="warning">
            <strong>🧬 Rare Chromosomal Abnormality (RCA) Detected:</strong> This sample shows abnormalities in chromosomes beyond the common trisomies (13, 18, 21).
        </div>"""
    
    consensus_class = "low-risk"
    if any(w in consensus_status for w in ("High Risk", "Suspected CPM", "Sub-chromosomal")):
        consensus_class = "high-risk"
    elif "Moderate Risk" in consensus_status:
        consensus_class = "moderate-risk-bg"
    
    html_content += f"""
        <div class="status {consensus_class}">
            FINAL CONSENSUS: {consensus_status}
        </div>
    </div>
</body>
</html>"""

    with open(args.summary_html, 'w') as f:
        f.write(html_content)

if __name__ == "__main__":
    main()
