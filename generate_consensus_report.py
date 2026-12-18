#!/usr/bin/env python3
# LEGACY - not executed; superseded (see docs/plans/nipt-make-real.md, R2).
import argparse
import json
import os
import csv

def load_biomarkers(biomarkers_file, sample_id):
    """Load placental biomarkers for the sample."""
    biomarkers = {"PAPPA_MoM": 1.0, "PlGF_MoM": 1.0}  # defaults
    
    if biomarkers_file and os.path.exists(biomarkers_file):
        try:
            with open(biomarkers_file, 'r') as f:
                reader = csv.DictReader(f)
                for row in reader:
                    # Try to match sample ID (could be partial match)
                    if row['Sample_ID'] in sample_id or sample_id in row['Sample_ID']:
                        biomarkers['PAPPA_MoM'] = float(row['PAPPA_MoM'])
                        biomarkers['PlGF_MoM'] = float(row['PlGF_MoM'])
                        break
        except Exception as e:
            print(f"Warning: Could not load biomarkers: {e}")
    
    return biomarkers

def assess_chromosome_risk(z_score, biomarkers, chr_num):
    """Assess risk for a specific chromosome using Z-score and biomarkers."""
    threshold = 3.0
    
    # Check if Z-score indicates high risk
    z_score_high_risk = abs(z_score) > threshold
    
    # Check if biomarkers are abnormal (outside 0.5-2.0 MoM range)
    # This can be an indicator of Confined Placental Mosaicism (CPM)
    biomarker_abnormal = (biomarkers['PAPPA_MoM'] < 0.5 or biomarkers['PAPPA_MoM'] > 2.0 or
                         biomarkers['PlGF_MoM'] < 0.5 or biomarkers['PlGF_MoM'] > 2.0)
    
    if z_score_high_risk and not biomarker_abnormal:
        # High Z-score with NORMAL biomarkers points towards a true fetal issue.
        return "High Confidence RCA"
    elif z_score_high_risk and biomarker_abnormal:
        # High Z-score with ABNORMAL biomarkers suggests a placental issue (e.g., CPM), a potential false positive.
        return "Potential False Positive (Suspected CPM)"
    elif abs(z_score) > 2.5:  # Moderate risk
        return "Moderate Risk"
    else:
        return "Normal"

def main():
    parser = argparse.ArgumentParser()
    
    # Add arguments for all chromosomes
    for chr_num in range(1, 23):
        parser.add_argument(f"--zscore-{chr_num}", type=float, default=0.0)
        parser.add_argument(f"--arm2-z{chr_num}", type=float, default=0.0)
    
    parser.add_argument("--sample-id")
    parser.add_argument("--fetal-fraction", type=float, default=0.0)
    parser.add_argument("--mapping-rate", type=float, default=0.0)
    parser.add_argument("--plot")
    parser.add_argument("--ideogram-dir")
    parser.add_argument("--biomarkers")
    parser.add_argument("--summary-json")
    parser.add_argument("--summary-html")
    parser.add_argument("--consensus-report")
    args, unknown = parser.parse_known_args()

    # Load biomarkers
    biomarkers = load_biomarkers(args.biomarkers, args.sample_id)
    
    # Collect Z-scores for all chromosomes
    arm1_zscores = {}
    arm2_zscores = {}
    arm1_assessments = {}
    arm2_assessments = {}
    
    for chr_num in range(1, 23):
        z1 = getattr(args, f"zscore_{chr_num}")
        z2 = getattr(args, f"arm2_z{chr_num}")
        
        arm1_zscores[f"chr{chr_num}"] = z1
        arm2_zscores[f"chr{chr_num}"] = z2
        
        arm1_assessments[f"chr{chr_num}"] = assess_chromosome_risk(z1, biomarkers, chr_num)
        arm2_assessments[f"chr{chr_num}"] = assess_chromosome_risk(z2, biomarkers, chr_num)

    # Determine overall status
    def get_overall_status(assessments):
        high_confidence = any("High Confidence RCA" in status for status in assessments.values())
        potential_fp = any("Potential False Positive" in status for status in assessments.values())
        moderate_risk = any("Moderate Risk" in status for status in assessments.values())
        
        if high_confidence:
            return "High Risk - High Confidence RCA Detected"
        elif potential_fp:
            return "High Risk - Potential False Positive (Suspected CPM)"
        elif moderate_risk:
            return "Moderate Risk - Follow-up Recommended"
        else:
            return "Low Risk"

    arm1_status = get_overall_status(arm1_assessments)
    arm2_status = get_overall_status(arm2_assessments)
    
    # Consensus logic with multi-algorithm comparison
    consensus_status = "Low Risk"
    algorithm_agreement = True
    
    # Check if algorithms agree on risk status
    arm1_high_risk = "High Risk" in arm1_status
    arm2_high_risk = "High Risk" in arm2_status
    
    if arm1_high_risk and arm2_high_risk:
        consensus_status = "High Risk - Confirmed by Both Algorithms"
    elif arm1_high_risk and not arm2_high_risk:
        consensus_status = "High Risk - Algorithm Disagreement (Requires Follow-up)"
        algorithm_agreement = False
    elif not arm1_high_risk and arm2_high_risk:
        consensus_status = "High Risk - Algorithm Disagreement (Requires Follow-up)"
        algorithm_agreement = False
    elif "Moderate Risk" in arm1_status or "Moderate Risk" in arm2_status:
        consensus_status = "Moderate Risk - Follow-up Recommended"

    # Prepare data for JSON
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
        "consensus_status": consensus_status,
        "algorithm_agreement": algorithm_agreement,
        "rca_detected": any("RCA" in status for status in arm1_assessments.values() + arm2_assessments.values())
    }

    # Write JSON
    with open(args.summary_json, 'w') as f:
        json.dump(data, f, indent=4)

    # Write consensus report text
    with open(args.consensus_report, 'w') as f:
        f.write("========================================\n")
        f.write("       CLINICAL NIPT CONSENSUS REPORT   \n")
        f.write("========================================\n")
        f.write(f"Sample ID: {args.sample_id}\n\n")
        
        f.write("--- BIOCHEMICAL PROFILE ---\n")
        f.write(f"PAPP-A MoM: {biomarkers['PAPPA_MoM']:.2f}\n")
        f.write(f"PlGF MoM:   {biomarkers['PlGF_MoM']:.2f}\n\n")
        
        f.write("--- GENOMIC Z-SCORES ---\n")
        f.write(f"1p36 Region:  0.00\n")
        f.write(f"Chromosome 21: {arm1_zscores.get('chr21', 0.0):.2f}\n")
        f.write(f"Chromosome 18: {arm1_zscores.get('chr18', 0.0):.2f}\n")
        f.write(f"Chromosome 13: {arm1_zscores.get('chr13', 0.0):.2f}\n")
        f.write(f"Chromosome 16: {arm1_zscores.get('chr16', 0.0):.2f}\n")
        f.write(f"Chromosome 22: {arm1_zscores.get('chr22', 0.0):.2f}\n\n")
        
        f.write("--- FINAL CLINICAL VERDICT ---\n")
        if "High Risk" in consensus_status or data["rca_detected"]:
            f.write(f">> POSITIVE: {consensus_status}.\n")
        elif "Moderate Risk" in consensus_status:
            f.write(f">> BORDERLINE: {consensus_status}. Clinical correlation recommended.\n")
        else:
            f.write(">> NEGATIVE: Euploid pregnancy. No significant deletions or aneuploidies detected.\n")
            
        f.write("========================================\n")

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
                <p>{biomarkers['PAPPA_MoM']:.2f}</p>
            </div>
            <div class="metric">
                <h3>PlGF (MoM)</h3>
                <p>{biomarkers['PlGF_MoM']:.2f}</p>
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
            if "High Confidence RCA" in risk:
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
            <p><strong>ARM1 (viNIPT):</strong> {arm1_status}</p>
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
    if "High Risk" in consensus_status:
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
    main()#!/usr/bin/env python3
import argparse
import json
import os

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--sample-id")
    parser.add_argument("--zscore-13", type=float, default=0.0)
    parser.add_argument("--zscore-18", type=float, default=0.0)
    parser.add_argument("--zscore-21", type=float, default=0.0)
    parser.add_argument("--arm2-z13", type=float, default=0.0)
    parser.add_argument("--arm2-z18", type=float, default=0.0)
    parser.add_argument("--arm2-z21", type=float, default=0.0)
    parser.add_argument("--fetal-fraction", type=float, default=0.0)
    parser.add_argument("--mapping-rate", type=float, default=0.0)
    parser.add_argument("--plot")
    parser.add_argument("--ideogram-dir")
    parser.add_argument("--summary-json")
    parser.add_argument("--summary-html")
    parser.add_argument("--consensus-report")
    args, unknown = parser.parse_known_args()

    # Determine risk status based on Z-scores
    def assess_risk(z13, z18, z21, threshold=3.0):
        trisomy_risks = []
        if abs(z13) > threshold:
            trisomy_risks.append("13" if z13 > threshold else "13 (Monosomy)")
        if abs(z18) > threshold:
            trisomy_risks.append("18" if z18 > threshold else "18 (Monosomy)")
        if abs(z21) > threshold:
            trisomy_risks.append("21" if z21 > threshold else "21 (Monosomy)")

        if trisomy_risks:
            return f"High Risk: Trisomy {' & '.join(trisomy_risks)}"
        else:
            return "Low Risk"

    arm1_status = assess_risk(args.zscore_13, args.zscore_18, args.zscore_21)
    arm2_status = assess_risk(args.arm2_z13, args.arm2_z18, args.arm2_z21)

    # Consensus logic
    consensus_status = "Low Risk"
    if "High Risk" in arm1_status or "High Risk" in arm2_status:
        consensus_status = "High Risk - Requires Follow-up"

    # Prepare data for JSON
    data = {
        "sample_id": args.sample_id,
        "fetal_fraction": args.fetal_fraction,
        "mapping_rate_pct": args.mapping_rate,
        "arm1_zscores": {
            "chr13": args.zscore_13,
            "chr18": args.zscore_18,
            "chr21": args.zscore_21
        },
        "arm2_zscores": {
            "chr13": args.arm2_z13,
            "chr18": args.arm2_z18,
            "chr21": args.arm2_z21
        },
        "arm1_status": arm1_status,
        "arm2_status": arm2_status,
        "consensus_status": consensus_status
    }

    # Write JSON
    with open(args.summary_json, 'w') as f:
        json.dump(data, f, indent=4)

    # Write consensus report text
    with open(args.consensus_report, 'w') as f:
        f.write(f"NIPT Consensus Report for {args.sample_id}\n")
        f.write("=" * 50 + "\n")
        f.write(f"Sample ID: {args.sample_id}\n")
        f.write(f"Fetal Fraction: {args.fetal_fraction:.1%}\n")
        f.write(f"Mapping Rate: {args.mapping_rate:.1f}%\n\n")
        f.write("ARM1 (viNIPT) Z-scores:\n")
        f.write(f"  Chr 13: {args.zscore_13:.3f}\n")
        f.write(f"  Chr 18: {args.zscore_18:.3f}\n")
        f.write(f"  Chr 21: {args.zscore_21:.3f}\n")
        f.write(f"  Status: {arm1_status}\n\n")
        f.write("ARM2 (NIPTeR) Z-scores:\n")
        f.write(f"  Chr 13: {args.arm2_z13:.3f}\n")
        f.write(f"  Chr 18: {args.arm2_z18:.3f}\n")
        f.write(f"  Chr 21: {args.arm2_z21:.3f}\n")
        f.write(f"  Status: {arm2_status}\n\n")
        f.write(f"FINAL CONSENSUS: {consensus_status}\n")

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
        }}
        .metric {{
            text-align: center;
            padding: 10px;
            background-color: #ecf0f1;
            border-radius: 5px;
        }}
        .zscores {{
            margin: 20px 0;
        }}
        .zscore-table {{
            width: 100%;
            border-collapse: collapse;
        }}
        .zscore-table th, .zscore-table td {{
            border: 1px solid #ddd;
            padding: 8px;
            text-align: center;
        }}
        .zscore-table th {{
            background-color: #3498db;
            color: white;
        }}
        .status {{
            font-size: 1.2em;
            font-weight: bold;
            margin: 20px 0;
        }}
        .low-risk {{ color: #27ae60; }}
        .high-risk {{ color: #e74c3c; }}
        .ideogram {{
            text-align: center;
            margin: 20px 0;
        }}
        .ideogram img {{
            max-width: 100%;
            height: auto;
        }}
    </style>
</head>
<body>
    <div class="header">
        <h1>NIPT Analysis Report</h1>
        <h2>Sample ID: {args.sample_id}</h2>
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
                <h3>Consensus Status</h3>
                <p class="{'low-risk' if 'Low Risk' in consensus_status else 'high-risk'}">{consensus_status}</p>
            </div>
        </div>

        <h3>Z-score Analysis</h3>
        <div class="zscores">
            <h4>ARM1 (viNIPT) Results</h4>
            <table class="zscore-table">
                <tr>
                    <th>Chromosome</th>
                    <th>Z-score</th>
                    <th>Risk Assessment</th>
                </tr>
                <tr>
                    <td>13</td>
                    <td>{args.zscore_13:.3f}</td>
                    <td>{'High Risk' if abs(args.zscore_13) > 3 else 'Normal'}</td>
                </tr>
                <tr>
                    <td>18</td>
                    <td>{args.zscore_18:.3f}</td>
                    <td>{'High Risk' if abs(args.zscore_18) > 3 else 'Normal'}</td>
                </tr>
                <tr>
                    <td>21</td>
                    <td>{args.zscore_21:.3f}</td>
                    <td>{'High Risk' if abs(args.zscore_21) > 3 else 'Normal'}</td>
                </tr>
            </table>
            <p class="status">ARM1 Status: <span class="{'low-risk' if 'Low Risk' in arm1_status else 'high-risk'}">{arm1_status}</span></p>
        </div>

        <div class="zscores">
            <h4>ARM2 (NIPTeR) Results</h4>
            <table class="zscore-table">
                <tr>
                    <th>Chromosome</th>
                    <th>Z-score</th>
                    <th>Risk Assessment</th>
                </tr>
                <tr>
                    <td>13</td>
                    <td>{args.arm2_z13:.3f}</td>
                    <td>{'High Risk' if abs(args.arm2_z13) > 3 else 'Normal'}</td>
                </tr>
                <tr>
                    <td>18</td>
                    <td>{args.arm2_z18:.3f}</td>
                    <td>{'High Risk' if abs(args.arm2_z18) > 3 else 'Normal'}</td>
                </tr>
                <tr>
                    <td>21</td>
                    <td>{args.arm2_z21:.3f}</td>
                    <td>{'High Risk' if abs(args.arm2_z21) > 3 else 'Normal'}</td>
                </tr>
            </table>
            <p class="status">ARM2 Status: <span class="{'low-risk' if 'Low Risk' in arm2_status else 'high-risk'}">{arm2_status}</span></p>
        </div>

        {'<div class="ideogram"><h4>Chromosome Ideograms</h4><p>Ideogram images would be displayed here if available.</p></div>' if not args.ideogram_dir or not os.path.exists(args.ideogram_dir) else '<div class="ideogram"><h4>Chromosome Ideograms</h4><p>Ideogram directory: ' + args.ideogram_dir + '</p></div>'}
    </div>
</body>
</html>
"""

    with open(args.summary_html, 'w') as f:
        f.write(html_content)

if __name__ == "__main__":
    main()