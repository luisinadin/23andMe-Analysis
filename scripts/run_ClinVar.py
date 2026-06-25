import argparse
import os
import sys
from pathlib import Path
sys.path.append(str(Path(__file__).resolve().parents[1] / "src"))
from ClinVar import *

if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--raw",
        required=True,
        help="Path to raw 23andMe file")
    parser.add_argument(
        "--clean",
        required=True,
        help="Path to cleaned parquet dataset")
    args = parser.parse_args()
    main(args.raw,
        args.clean)