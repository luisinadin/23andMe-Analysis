import argparse
import sys
from pathlib import Path

# Add src/ to Python path
sys.path.append(str(Path(__file__).resolve().parents[1] / "src"))

from pharmGKB import *


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--raw",
        required=True,
        help="Path to raw 23andMe file")
    parser.add_argument(
        "--clean",
        required=True,
        help="Path to cleaned parquet file")
    args = parser.parse_args()
    main(args.raw,
         args.clean)