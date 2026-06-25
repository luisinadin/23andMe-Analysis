import argparse
import pandas as pd
import numpy as np
import json
from pathlib import Path
import matplotlib.pyplot as plt
import seaborn as sns
from pathlib import Path
import sys
sys.path.append(str(Path(__file__).resolve().parents[1] / "src"))
from download_datasets import *
from reportlab.platypus import SimpleDocTemplate, Paragraph, Spacer, Table, TableStyle
from reportlab.lib import colors
from reportlab.lib.styles import getSampleStyleSheet
from reportlab.lib.pagesizes import letter
from datetime import datetime

project_root = Path(__file__).resolve().parents[1]

# ---------------------------------------------------
# Helper functions
# ---------------------------------------------------

def detect_assembly(raw_file):
    assembly = None
    with open(raw_file) as f:
        for line in f:
            if not line.startswith("#"):
                break
            if "build 37" in line:
                assembly = "GRCh37"
            elif "build 38" in line:
                assembly = "GRCh38"
    return assembly


def load_clean_data(clean_file):
    return pd.read_parquet(clean_file)


def load_clinvar_subset(rsid_set, assembly):
    clinvar_file = download_clinvar()
    chunksize = 200000
    clinvar_hits = []
    for chunk in pd.read_csv(
        clinvar_file,
        sep="\t",
        chunksize=chunksize,
        low_memory=False):
        chunk["rsid"] = "rs" + chunk["RS# (dbSNP)"].astype(str)
        subset = chunk[chunk["rsid"].isin(rsid_set)]

        if not subset.empty:
            clinvar_hits.append(subset)

    clinvar_hits = pd.concat(clinvar_hits, ignore_index=True)

    # correct assembly
    clinvar_hits = clinvar_hits[
        clinvar_hits["Assembly"] == assembly]

    review_status = ["multiple submitters","reviewed"]
    status_pattern = '|'.join(review_status)
    high_confidence = clinvar_hits[
        clinvar_hits["ReviewStatus"].str.contains(status_pattern, case=False, na=False) &
        clinvar_hits["ClinicalSignificance"].notna()]

    return high_confidence


def annotate_variants(df_clean, clinvar_hits):
    cols = [
        "rsid",
        "GeneSymbol",
        "ClinicalSignificance",
        "PhenotypeList",
        "ReviewStatus",
        "ReferenceAlleleVCF",
        "AlternateAlleleVCF"]

    clinvar_hits = clinvar_hits[cols]

    annotated = df_clean.merge(
        clinvar_hits,
        on="rsid",
        how="inner")

    return annotated


def count_alt_alleles(genotype, alt):
    if pd.isna(genotype):
        return 0
    if pd.isna(alt):
        return 0
    return genotype.count(alt)


def classify_zygosity(n):
    if n == 2:
        return "Homozygous"
    elif n == 1:
        return "Heterozygous"
    return None


def generate_pathogenic_table(annotated):
    annotated["alt_alleles"] = annotated.apply(
        lambda row: count_alt_alleles(
            row["genotype"],
            row["AlternateAlleleVCF"]),axis=1)
    annotated = annotated[
        annotated["alt_alleles"] > 0]
    pathogenic = annotated[
        annotated["ClinicalSignificance"].str.contains(
            "pathogenic",
            case=False,
            na=False)].copy()
    pathogenic["Zygosity"] = pathogenic[
        "alt_alleles"].apply(classify_zygosity)

    return pathogenic


def compute_metrics(df_clean, annotated, pathogenic):
    clinvar_metrics = {

        "Variants with clinvar annotation":
            annotated["ClinicalSignificance"].notna().sum(),

        "Clinvar coverage":
            annotated["ClinicalSignificance"].notna().sum() / len(df_clean),

        "Benign variants":
            annotated["ClinicalSignificance"].str.contains(
                "benign",
                case=False,
                na=False).sum(),

        "Pathogenic variants detected":
            len(pathogenic),

        "Heterozygous pathogenic":
            (pathogenic["Zygosity"] == "Heterozygous").sum(),

        "Homozygous pathogenic":
            (pathogenic["Zygosity"] == "Homozygous").sum(),

        "Genes with pathogenic variants":
            pathogenic["GeneSymbol"].nunique()}

    return clinvar_metrics
    
def safe_paragraph(value, style):

    if pd.isna(value):
        value = ""

    return Paragraph(str(value), style)

# ---------------------------------------------------
# PDF report
# ---------------------------------------------------

def generate_pdf(metrics, pathogenic, output_file, raw_filename):
    doc = SimpleDocTemplate(str(output_file))
    styles = getSampleStyleSheet()
    content = []
    content.append(
        Paragraph(
            "Variant Annotation Report",
            styles["Title"]))
    content.append(Spacer(1, 12))

    content.append(
        Paragraph(f"<b>Source file:</b> {raw_filename}", styles["Normal"]))
    analysis_date = datetime.now().strftime("%Y-%m-%d")
    content.append(
        Paragraph(f"<b>Analysis date:</b> {analysis_date}", styles["Normal"]))
    content.append(Spacer(1, 12))

    # disclaimer
    content.append(
        Paragraph(
            "Clinical variants annotations are "
            "research-oriented and should not "
            "be interpreted as medical advice.",
            styles["Italic"]))

    # metrics section
    content.append(
        Paragraph(
            "Annotation Metrics",
            styles["Heading2"]))
    for k, v in metrics.items():
        content.append(
            Paragraph(f"<b>{k}:</b> {v}", styles["Normal"]))

    content.append(Spacer(1, 12))

    # pathogenic table
    content.append(
        Paragraph(
            "Pathogenic Variants",
            styles["Heading2"]))
    table_data = [[
        "rsid",
        "Gene",
        "Genotype",
        "Zygosity",
        "Clinical \nSignificance",
        "Associated condition"]]
    for _, row in pathogenic.iterrows():
        table_data.append([
            safe_paragraph(row["rsid"], styles["BodyText"]),
            safe_paragraph(row["GeneSymbol"], styles["BodyText"]),
            safe_paragraph(row["genotype"], styles["BodyText"]),
            safe_paragraph(row["Zygosity"], styles["BodyText"]),
            safe_paragraph(row["ClinicalSignificance"], styles["BodyText"]),
            safe_paragraph(row["PhenotypeList"], styles["BodyText"])])
    t_style = TableStyle([
        ('LINEABOVE',(0,0), (-1,0),2, colors.black),
        ('LINEBELOW',(0,0), (-1,0),1, colors.black),
        ('GRID',(0,0), (-1,-1),0.25, colors.grey),
        ('VALIGN',(0,0), (-1,-1),'TOP'),
        ('FONTNAME',(0,0), (-1,0),'Helvetica-Bold')])
    table = Table(table_data, colWidths=[40, 40, 55, 50, 90, 235])
    table.setStyle(t_style)

    content.append(table)

    doc.build(content)


# ---------------------------------------------------
# Main
# ---------------------------------------------------

def main(raw_file, clean_file):

    results_dir = project_root / "results" / "Clinvar"
    results_dir.mkdir(parents=True, exist_ok=True)
    
    print("Loading cleaned dataset...") 
    df_clean = load_clean_data(clean_file)
    rsid_set = set(df_clean["rsid"])
    
    print("Detecting assembly...")
    assembly = detect_assembly(raw_file)
    print(f"Assembly detected: {assembly}")
    
    print("Loading ClinVar subset...")
    clinvar_hits = load_clinvar_subset(
        rsid_set,
        assembly)
    
    print("Annotating variants...")
    annotated = annotate_variants(
        df_clean,
        clinvar_hits)
    
    print("Extracting pathogenic variants...")
    pathogenic = generate_pathogenic_table(annotated)
    
    print("Computing metrics...")
    metrics = compute_metrics(
        df_clean,
        annotated,
        pathogenic)

    # save outputs
    annotated.to_csv(
        results_dir / "clinvar_matches.csv",
        index=False)
    pathogenic.to_csv(
        results_dir / "pathogenic_variants.csv",
        index=False)

    # generate report
    with open(results_dir / "annotation_metrics.json","w") as f:
        json.dump(metrics, f, indent=4,
                 default=lambda x: int(x) if isinstance(x, np.integer) else x)
        
    print("Generating PDF report...")
    raw_filename = Path(raw_file).name
    generate_pdf(metrics,pathogenic,results_dir / "ClinVar_report.pdf", raw_filename)

    print("ClinVar pipeline complete.")

