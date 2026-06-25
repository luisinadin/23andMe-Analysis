import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
import json
from pathlib import Path
from reportlab.platypus import SimpleDocTemplate, Paragraph, Spacer, Image
from reportlab.lib.styles import getSampleStyleSheet
from reportlab.lib.pagesizes import letter
from datetime import datetime
project_root = Path(__file__).resolve().parents[1]
# -------------------------
# Helper functions
# -------------------------

def load_data(file_path):
    df = pd.read_csv(
        file_path,
        comment="#",
        sep="\t",
        names=["rsid","chrom","pos","genotype"],
        dtype={
            "rsid": "string",
            "chrom": "string",
            "pos": "Int64",
            "genotype": "string"})
    return df

def clean_data(df):
    df = df[df["genotype"] != "--"]
    df = df[df["rsid"].str.startswith("rs")]
    processed_dir = (project_root /"data" /"processed")
    df.to_parquet(processed_dir/"23andme_clean.parquet",index=False)
    return df

def compute_heterozygosity(df):
    df_diploid = df[df["genotype"].str.len() == 2]
    heterozygous_mask = df_diploid["genotype"].str[0] != df_diploid["genotype"].str[1]
    heterozygous_count = heterozygous_mask.sum()
    return float(heterozygous_count / len(df))

def qc_per_chromosome(df):
    chrom_total = df.groupby("chrom").size()
    chrom_missing = df[df["genotype"] == "--"].groupby("chrom").size()
    chrom_qc = (
        chrom_total
        .to_frame("total_snps")
        .join(chrom_missing.to_frame("missing_snps"), how="left")
        .fillna(0))
    chrom_qc["missing_percentage"] = (
            chrom_qc["missing_snps"] / chrom_qc["total_snps"] * 100)
    chrom_qc = chrom_qc.sort_index(key=lambda x: pd.to_numeric(x, errors='coerce'))
    return chrom_qc
    

    
# -------------------------
# Plot functions
# -------------------------

def plot_missing(data, output_path):
    f, (ax_top, ax_bottom) = plt.subplots(nrows=2, ncols=1, sharex=True, gridspec_kw={'height_ratios': [1,2], 'hspace': 0.08})
    ax_top = sns.barplot(x=data.index, y="missing_percentage", data=data, ax=ax_top)
    ax_bottom = sns.barplot(x=data.index, y="missing_percentage", data=data, ax=ax_bottom)
    
    ax_top.set_ylim(98,100) 
    ax_bottom.set_ylim(0, 4)
    ax_top.get_xaxis().set_visible(False)
    sns.despine(ax=ax_top, bottom=True)
    sns.despine(ax=ax_bottom, top=True)
    
    ax_top.set_ylabel("")
    ax_bottom.set_ylabel("")
    f.text(0.01, 0.55, "Missing percentage", va="center", rotation="vertical")
    
    ax_top.set_title("Percentage of missing values per chromosome")
    ax_top.xaxis.tick_top()
    ax_bottom.xaxis.tick_bottom()
    
    plt.savefig(f"{output_path}/missing_per_chromosome.png", dpi=300, bbox_inches="tight")
    plt.close()

def plot_heterozygisity(df, output_path):
    f = plt.plot
    df_diploid = df[df["genotype"].str.len() == 2]
    heterozygous_mask = df_diploid["genotype"].str[0] != df_diploid["genotype"].str[1]
    hetero_by_chrom = (
        df.assign(hetero=heterozygous_mask)
        .groupby("chrom")["hetero"]
        .mean()).sort_index(key=lambda x: pd.to_numeric(x, errors='coerce')).round(3)
    sns.barplot(hetero_by_chrom)
    plt.ylabel("Heterozygosity ratio")
    plt.title("Heterozygosity ratio per chromosome")
    sns.despine(top=True)
    plt.savefig(f"{output_path}/heterozygosity.png", dpi=300, bbox_inches="tight")
    plt.close()



# -------------------------
# PDF report
# -------------------------

def generate_pdf(metrics, results_dir, raw_filename):
    from reportlab.platypus import SimpleDocTemplate, Paragraph, Spacer, Image
    from reportlab.lib.styles import getSampleStyleSheet

    doc = SimpleDocTemplate(str(results_dir / "qc_report.pdf"))
    styles = getSampleStyleSheet()
    content = []

    # Title
    content.append(Paragraph("Genomic QC Report", styles["Title"]))
    content.append(Spacer(1, 12))

    # Section: File name
    content.append(Paragraph(f"<b>Source file:</b> {raw_filename}", styles["Normal"]))
    analysis_date = datetime.now().strftime("%Y-%m-%d")
    content.append(Paragraph(f"<b>Analysis date:</b> {analysis_date}", styles["Normal"]))
    content.append(Spacer(1, 12))

    # Section: Dataset overview
    content.append(Paragraph("Dataset Overview", styles["Heading2"]))
    for k, v in metrics.items():
        content.append(Paragraph(f"<b>{k}:</b> {v}", styles["Normal"]))
    content.append(Spacer(1, 12))

    # Section: Plots
    content.append(Paragraph("QC Plots", styles["Heading2"]))
    content.append(Spacer(1, 12))
    
    plt1_path = results_dir / "missing_per_chromosome.png"
    if plt1_path.exists():
        content.append(Image(str(plt1_path), width=400, height=300))
    content.append(Spacer(1, 12))

    plt2_path = results_dir / "heterozygosity.png"
    if plt2_path.exists():
        content.append(Image(str(plt2_path), width=400, height=300))
    content.append(Spacer(1, 12))

    doc.build(content)


# -------------------------
# Main pipeline
# -------------------------

def main(input_path):

    results_dir = project_root / "results" / "QC"
    results_dir.mkdir(parents=True, exist_ok=True)

    print("Loading data...")
    df = load_data(input_path)

    print("Cleaning data...")
    df_clean = clean_data(df)

    print("Computing metrics...")
    heterozygosity = compute_heterozygosity(df_clean)
    missing_pct = (df["genotype"] == "--").sum()

    qc_chr = qc_per_chromosome(df)

    print("Saving plots...")
    plot_missing(qc_chr, results_dir)
    plot_heterozygisity(df_clean, results_dir)

    metrics = {
        "Total SNPs": len(df),
        "SNPs after QC": len(df_clean),
        "Missing data points": missing_pct,
        "Heterozygosity rate": heterozygosity}

    print("Saving metrics...")
    with open(results_dir / "qc_metrics.json", "w") as f:
        json.dump(metrics, f, indent=4,
                 default=lambda x: int(x) if isinstance(x, np.integer) else x)

    pd.DataFrame([metrics]).to_csv(results_dir / "qc_metrics.csv", index=False)

    print("Generating PDF report...")
    input_path = Path(input_path).name
    generate_pdf(metrics, results_dir, input_path)

    print("QC pipeline complete.")
