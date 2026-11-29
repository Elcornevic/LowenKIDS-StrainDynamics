#!/usr/bin/env python3
import os
import re
import glob
import csv

# Path containing the 932 species folders
BASE_DIR = "/vol/projects/vcornejo/original_data/strainphlan_trees"
OUTPUT_FILE = "sgb_sample_counts.tsv"

def count_fasta_samples(filepath):
    """Counts sequences (lines starting with '>') in a FASTA alignment."""
    if not filepath or not os.path.isfile(filepath):
        return 0
    count = 0
    with open(filepath, "r", encoding="utf-8", errors="ignore") as f:
        for line in f:
            if line.startswith(">"):
                count += 1
    return count

def count_tsv_rows(filepath):
    """Counts non-empty data rows (excluding header) in a TSV file."""
    if not filepath or not os.path.isfile(filepath):
        return 0
    count = 0
    with open(filepath, "r", encoding="utf-8", errors="ignore") as f:
        header = f.readline()  # Skip header
        if not header:
            return 0
        for line in f:
            if line.strip():
                count += 1
    return count

def find_file(folder_path, suffix):
    """Finds a file inside folder_path ending with the exact suffix."""
    matches = glob.glob(os.path.join(folder_path, f"*{suffix}"))
    files = [m for m in matches if os.path.isfile(m)]
    return files[0] if files else None

def main():
    results = []

    # Iterate through all subdirectories in BASE_DIR
    for entry in sorted(os.scandir(BASE_DIR), key=lambda e: e.name):
        if not entry.is_dir():
            continue

        folder_path = entry.path
        folder_name = entry.name

        # Locate the 3 files inside the species folder
        poly_file = find_file(folder_path, "polymorphic")
        mut_file = find_file(folder_path, "mutation")
        aln_file = find_file(folder_path, "concatenated.aln")

        # Skip folders that don't contain any of the target files
        if not any([poly_file, mut_file, aln_file]):
            continue

        # Extract the SGB code from folder name or filenames (e.g., SGB1626 or t__SGB1626)
        sgb_code = folder_name
        for fpath in [aln_file, poly_file, mut_file, folder_name]:
            if fpath:
                match = re.search(r"((?:t__)?SGB\d+)", os.path.basename(fpath))
                if match:
                    sgb_code = match.group(1)
                    break

        # Count samples in each file
        poly_count = count_tsv_rows(poly_file)
        mut_count = count_tsv_rows(mut_file)
        aln_count = count_fasta_samples(aln_file)

        results.append([sgb_code, poly_count, mut_count, aln_count])

    # Write output TSV table
    with open(OUTPUT_FILE, "w", newline="", encoding="utf-8") as out_f:
        writer = csv.writer(out_f, delimiter="\t")
        writer.writerow(["SGB", "polymorphic", "mutation", "concatenated.aln"])
        writer.writerows(results)

    print(f"Done! Processed {len(results)} species folders.")
    print(f"Output saved to: {os.path.abspath(OUTPUT_FILE)}")

if __name__ == "__main__":
    main()