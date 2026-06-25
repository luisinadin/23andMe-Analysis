import argparse
import json
from pathlib import Path
from download_datasets import *
from datetime import datetime
import pandas as pd
import numpy as np
import sys
sys.path.append(str(Path(__file__).resolve().parents[1] / "src"))
from reportlab.platypus import SimpleDocTemplate, Paragraph, Spacer, Table, LongTable, TableStyle
from reportlab.lib import colors
from reportlab.lib.styles import getSampleStyleSheet


# ---------------------------------------------------
# Helper functions
# ---------------------------------------------------

def load_clean_data(clean_file):
    return pd.read_parquet(clean_file)


def load_pharmgkb():
    clinical_annotation, allels_annotation = download_pharmgkb()
    pharmgkb_hits = pd.read_csv(clinical_annotation, sep='\t', index_col=False)
    
    #filter by reliable evidence
    evidence_level = ["1A","1B"]
    pharmgkb_hits = pharmgkb_hits[pharmgkb_hits["Level of Evidence"].isin(evidence_level)]
    
    #add allele and function information
    pharmgkb_allels = pd.read_csv(allels_annotation, sep='\t', index_col=False)
    pharmgkb_hits = pharmgkb_allels.merge(
        pharmgkb_hits,
        on="Clinical Annotation ID",
        how="inner")
    pharmgkb_hits = pharmgkb_hits.rename(columns={"Variant/Haplotypes":"rsid", "Genotype/Allele":"genotype"})
    return pharmgkb_hits


def annotate_variants(df_clean, pharmgkb):
    variant_list = df_clean["rsid"].unique()
    pharmgkb = pharmgkb[pharmgkb["rsid"].isin(variant_list)]
    annotated = df_clean.merge(
        pharmgkb,
        on=["rsid", "genotype"],
        how="inner")

    return annotated


def safe_paragraph(value, style):
    if pd.isna(value):
        value = ""
    return Paragraph(str(value), style)


# ---------------------------------------------------
# Metrics
# ---------------------------------------------------

def compute_metrics(pharm_annotated):

    metrics = {
        "Variants with pharmgkb annotation":
            len(pharm_annotated),
        "Unique drugs":
            pharm_annotated["Drug(s)"].nunique(),
        "Unique genes":
            pharm_annotated["Gene"].nunique(),

        "Toxicity variants":
            (pharm_annotated["Phenotype Category"]
                == "Toxicity").sum(),
        "Efficacy variants":
            (pharm_annotated["Phenotype Category"]
                == "Efficacy").sum(),
        "Metabolism variants":
            (pharm_annotated["Phenotype Category"]
                == "Metabolism/PK").sum(),
        "Dosage variants":
            (pharm_annotated["Phenotype Category"]
                == "Dosage").sum()}

    return metrics


# ---------------------------------------------------
# Report helpers
# ---------------------------------------------------

def add_variant_table(
    content,
    title,
    df,
    styles):

    content.append(
        Paragraph(title, styles["Heading2"]))
    content.append(Spacer(1, 12))

    table_data = [[
        "rsid",
        "Genotype",
        "Drug",
        "Gene",
        "Annotation"]]

    for _, row in df.iterrows():
        table_data.append([
            safe_paragraph(row["rsid"], styles["BodyText"]),
            safe_paragraph(row["genotype"], styles["BodyText"]),
            safe_paragraph(row["Drug(s)"], styles["BodyText"]),
            safe_paragraph(row["Gene"], styles["BodyText"]),
            safe_paragraph(row["Annotation Text"], styles["BodyText"])])

    table = LongTable(
        table_data,
        colWidths=[55, 55, 70, 55, 275])

    table.setStyle(TableStyle([
        ('LINEABOVE',
         (0,0), (-1,0),
         2, colors.black),
        ('LINEBELOW',
         (0,0), (-1,0),
         1, colors.black),
        ('GRID',
         (0,0), (-1,-1),
         0.25, colors.grey),
        ('VALIGN',
         (0,0), (-1,-1),
         'TOP'),
        ('FONTNAME',
         (0,0), (-1,0),
         'Helvetica-Bold')]))

    content.append(table)
    content.append(Spacer(1, 24))


# ---------------------------------------------------
# PDF report
# ---------------------------------------------------

def generate_pdf(
    metrics,
    toxicity,
    efficacy,
    metabolism,
    dosage,
    output_file,
    raw_filename):

    doc = SimpleDocTemplate(str(output_file))
    styles = getSampleStyleSheet()
    content = []

    # title
    content.append(
        Paragraph(
            "PharmGKB Annotation Report",
            styles["Title"]))
    content.append(Spacer(1, 12))

    # metadata
    content.append(
        Paragraph(
            f"Source file: {raw_filename}",
            styles["Normal"]))
    analysis_date = datetime.now().strftime("%Y-%m-%d")
    content.append(
        Paragraph(
            f"Analysis date: {analysis_date}",
            styles["Normal"]))
    content.append(Spacer(1, 12))

    # disclaimer
    content.append(
        Paragraph(
            "Pharmacogenomic annotations are "
            "research-oriented and should not "
            "be interpreted as medical advice.",
            styles["Italic"]))
    
    # metrics
    content.append(
        Paragraph(
            "Annotation Metrics",
            styles["Heading2"]))

    for k, v in metrics.items():
        content.append(
            Paragraph(
                f"{k}: {v}",
                styles["Normal"]))
    content.append(Spacer(1, 24))

    # tables
    add_variant_table(
        content,
        "Variants Associated with Drug Toxicity",
        toxicity,
        styles)

    add_variant_table(
        content,
        "Variants Associated with Drug Efficacy",
        efficacy,
        styles)

    add_variant_table(
        content,
        "Variants Associated with Drug Metabolism",
        metabolism,
        styles)
    add_variant_table(
        content,
        "Variants Associated with Drug Dosage",
        dosage,
        styles)


    doc.build(content)


# ---------------------------------------------------
# Main
# ---------------------------------------------------

def main(raw_file,clean_file):

    results_dir = project_root / "results" / "pharmGKB"
    results_dir.mkdir(parents=True, exist_ok=True)
    raw_filename = Path(raw_file).name
    
    print("Loading cleaned dataset...")
    df_clean = load_clean_data(clean_file)
    
    print("Loading PharmGKB...") 
    pharmgkb = load_pharmgkb()
    
    print("Annotating variants...")   
    pharm_annotated = annotate_variants(df_clean,pharmgkb)

    # split categories
    toxicity = pharm_annotated[pharm_annotated["Phenotype Category"] == "Toxicity"]
    efficacy = pharm_annotated[pharm_annotated["Phenotype Category"] == "Efficacy"]
    metabolism = pharm_annotated[pharm_annotated["Phenotype Category"] == "Metabolism/PK"]
    dosage = pharm_annotated[pharm_annotated["Phenotype Category"] == "Dosage"]

    print("Computing metrics...")
    metrics = compute_metrics(pharm_annotated)

    # save tables
    toxicity.to_csv(
        results_dir / "toxicity_variants.csv",
        index=False)
    efficacy.to_csv(
        results_dir / "efficacy_variants.csv",
        index=False)
    metabolism.to_csv(
        results_dir / "metabolism_variants.csv",
        index=False)
    dosage.to_csv(
        results_dir / "dosage_variants.csv",
        index=False)

    # save metrics
    with open(
        results_dir / "pharmgkb_metrics.json",
        "w") as f:

        json.dump(
            metrics,f,indent=4,
            default=lambda x: int(x) if isinstance(x, np.integer) else x)

    print("Generating PDF report...")
    generate_pdf(metrics,toxicity,efficacy,metabolism,dosage,
    results_dir / "pharmGKB_report.pdf", raw_filename)
    
    print("PharmGKB pipeline complete.")

