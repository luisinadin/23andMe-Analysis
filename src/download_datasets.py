import requests
import gzip
import zipfile
import shutil
from pathlib import Path

# -------------------------
# Create directories
# -------------------------
project_root = Path(__file__).resolve().parents[1]
clinvar_dir = project_root/"data"/"clinvar"
pharmgkb_dir = project_root/"data"/"pharmgkb"

clinvar_dir.mkdir(parents=True, exist_ok=True)
pharmgkb_dir.mkdir(parents=True, exist_ok=True)

# -------------------------
# Download ClinVar summary
# -------------------------

def download_clinvar():
    clinvar_url = "https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/variant_summary.txt.gz"
    clinvar_gz = clinvar_dir / "variant_summary.txt.gz"
    clinvar_txt = clinvar_dir / "variant_summary.txt"
    
    if not clinvar_txt.exists():
    
        print("Downloading ClinVar dataset...")
    
        r = requests.get(clinvar_url, stream=True)
        r.raise_for_status()
    
        with open(clinvar_gz, "wb") as f:
            for chunk in r.iter_content(8192):
                f.write(chunk)
    
        print("Extracting ClinVar...")
    
        with gzip.open(clinvar_gz, "rb") as f_in:
            with open(clinvar_txt, "wb") as f_out:
                shutil.copyfileobj(f_in, f_out)
    
        print("ClinVar ready")
    
    else:
        print("ClinVar already downloaded")
    return clinvar_txt.resolve()

# -------------------------
# Download PharmGKB clinical annotations
# -------------------------

def download_pharmgkb():
    pharmgkb_url = "https://api.pharmgkb.org/v1/download/file/data/clinicalAnnotations.zip"
    pharmgkb_zip = pharmgkb_dir / "clinicalAnnotations.zip"
    clinical_annotation = pharmgkb_dir / "clinical_annotations.tsv"
    allels_annotation = pharmgkb_dir / "clinical_ann_alleles.tsv"
    required_files = [clinical_annotation,allels_annotation]
    
    if not all(f.exists() for f in required_files):
        print("Downloading PharmGKB...")
    
        r = requests.get(pharmgkb_url, stream=True)
        r.raise_for_status()
    
        with open(pharmgkb_zip, "wb") as f:
            for chunk in r.iter_content(8192):
                f.write(chunk)
        print("Extracting PharmGKB...")
    
        with zipfile.ZipFile(pharmgkb_zip, "r") as zip_ref:
            zip_ref.extractall(pharmgkb_dir)
        print("PharmGKB ready")
    
    else:
        print("PharmGKB already downloaded")
        
    return (clinical_annotation.resolve(), allels_annotation.resolve())
