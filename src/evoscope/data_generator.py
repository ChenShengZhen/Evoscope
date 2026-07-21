import os
import shutil
import random
import pandas as pd
from Bio import SeqIO
from pathlib import Path

# =========================================================
# Configuration
# =========================================================
PARENT_DIR = Path(__file__).resolve().parent.parent  # WORK_DIR/publish_code
SOURCE_DIR = PARENT_DIR
TEST_DIR = PARENT_DIR / "code" / "test"
OUTPUT_PEP_DIR = TEST_DIR / "pep"
OUTPUT_EGGNOG_DIR = TEST_DIR / "eggnog"

# Sample size per species
SAMPLE_SIZE_PER_SPECIES = (500, 1000)  # min, max

print("=" * 60)
print("TEST DATA GENERATION SCRIPT")
print("=" * 60)
print(f"Source directory: {SOURCE_DIR}")
print(f"Test directory: {TEST_DIR}")
print()

# =========================================================
# Step 1: Create output directories
# =========================================================
print("Step 1: Creating output directories...")
TEST_DIR.mkdir(parents=True, exist_ok=True)
OUTPUT_PEP_DIR.mkdir(parents=True, exist_ok=True)
OUTPUT_EGGNOG_DIR.mkdir(parents=True, exist_ok=True)
print(f"✅ Created: {OUTPUT_PEP_DIR}")
print(f"✅ Created: {OUTPUT_EGGNOG_DIR}")
print()

# =========================================================
# Step 2: Read source annotation file
# =========================================================
print("Step 2: Reading source eggnog annotation file...")
anno_file = SOURCE_DIR / "eggnog" / "merge.emapper.annotations"

# Read annotation file with header check
with open(anno_file, 'r', encoding='utf-8') as f:
    lines = f.readlines()

# Find header line (starts with #)
header_idx = -1
for i, line in enumerate(lines):
    if line.strip().startswith('#') and not line.strip().startswith('##'):
        header_idx = i
        break

if header_idx >= 0:
    # Parse header
    header = lines[header_idx].strip().lstrip('#').split('\t')
    data_lines = lines[header_idx + 1:]
else:
    # If no header found, assume first line is header
    header = lines[0].strip().split('\t')
    data_lines = lines[1:]

print(f"Header columns: {header}")

# Create DataFrame from data lines
data = []
for line in data_lines:
    if line.strip():
        parts = line.strip().split('\t')
        if len(parts) == len(header):
            data.append(parts)

anno_df = pd.DataFrame(data, columns=header)
print(f"Total annotations loaded: {len(anno_df)}")
print(f"Sample annotation row: {anno_df.iloc[0].to_dict() if len(anno_df) > 0 else 'N/A'}")
print()

# =========================================================
# Step 3: Read species classification
# =========================================================
print("Step 3: Reading species classification...")
species_file = SOURCE_DIR / "info_datadownload.tsv"
species_df = pd.read_csv(species_file, sep="\t", encoding="utf-8")
print(f"Species count: {len(species_df)}")
print(f"Species columns: {list(species_df.columns)}")
print(f"Sample species row:\n{species_df.iloc[0].to_dict() if len(species_df) > 0 else 'N/A'}")
print()

# =========================================================
# Step 4: Sample annotations by species
# =========================================================
print("Step 4: Sampling annotations by species...")

# Assume 'query' column contains gene IDs that relate to species
# We'll sample from each species found in pep folder

pep_dir = SOURCE_DIR / "pep"
species_files = sorted([f for f in pep_dir.glob("*.fasta")])
species_names = [f.stem for f in species_files]

print(f"Found {len(species_files)} species FASTA files")

# For each species, extract gene IDs and sample
sampled_genes = {}
for species_name in species_names:
    # Get all genes for this species from annotation
    # (We'll filter by looking at FASTA file content)
    print(f"  Processing {species_name}...")
    
    fasta_file = pep_dir / f"{species_name}.fasta"
    gene_ids = []
    
    for record in SeqIO.parse(str(fasta_file), "fasta"):
        # Extract gene ID from FASTA description
        gene_id = record.description.split()[0]
        gene_ids.append(gene_id)
    
    # Sample a subset
    sample_count = random.randint(*SAMPLE_SIZE_PER_SPECIES)
    sample_count = min(sample_count, len(gene_ids))
    sampled_ids = random.sample(gene_ids, sample_count)
    sampled_genes[species_name] = sampled_ids
    print(f"    ✅ Sampled {sample_count} genes from {len(gene_ids)} total")

total_sampled = sum(len(v) for v in sampled_genes.values())
print(f"Total sampled genes: {total_sampled}")
print()

# =========================================================
# Step 5: Filter annotations to sampled genes
# =========================================================
print("Step 5: Filtering annotations to sampled genes...")

# Collect all sampled gene IDs
all_sampled_ids = set()
for ids_list in sampled_genes.values():
    all_sampled_ids.update(ids_list)

# Filter annotation dataframe
anno_filtered = anno_df[anno_df['query'].isin(all_sampled_ids)].copy()
print(f"Filtered annotations: {len(anno_filtered)} rows")
print()

# =========================================================
# Step 6: Write filtered annotations to test eggnog
# =========================================================
print("Step 6: Writing filtered annotations...")

output_anno_file = OUTPUT_EGGNOG_DIR / "merge.emapper.annotations"

# Write header with # prefix
with open(output_anno_file, 'w', encoding='utf-8') as f:
    f.write("#" + "\t".join(header) + "\n")
    # Write filtered data
    for _, row in anno_filtered.iterrows():
        f.write("\t".join(row.astype(str)) + "\n")

print(f"✅ Written: {output_anno_file}")
print()

# =========================================================
# Step 7: Sample FASTA sequences for each species
# =========================================================
print("Step 7: Sampling FASTA sequences...")

for species_name in species_names:
    if species_name not in sampled_genes:
        continue
    
    sampled_ids = sampled_genes[species_name]
    input_fasta = pep_dir / f"{species_name}.fasta"
    output_fasta = OUTPUT_PEP_DIR / f"{species_name}.fasta"
    
    # Read all records
    all_records = {record.description: record for record in SeqIO.parse(str(input_fasta), "fasta")}
    
    # Find matching records
    matching_records = []
    for record in SeqIO.parse(str(input_fasta), "fasta"):
        gene_id = record.description.split()[0]
        if gene_id in sampled_ids:
            matching_records.append(record)
    
    # Write to output
    SeqIO.write(matching_records, str(output_fasta), "fasta")
    print(f"✅ {species_name}: {len(matching_records)} sequences")

print()

# =========================================================
# Step 8: Copy info_datadownload.tsv (filtered to used species)
# =========================================================
print("Step 8: Copying species info file...")

# Get unique species from sampled annotations
used_species = set()
for species_name in sampled_genes.keys():
    used_species.add(species_name)

# Filter species_df
species_filtered = species_df[species_df['species'].isin(used_species)].copy()

output_species_file = TEST_DIR / "info_datadownload.tsv"
species_filtered.to_csv(output_species_file, sep="\t", index=False, encoding="utf-8")
print(f"✅ Written: {output_species_file}")
print(f"   Species count: {len(species_filtered)}")
print()

# =========================================================
# Step 9: Copy go-basic.obo
# =========================================================
print("Step 9: Copying go-basic.obo...")

source_obo = SOURCE_DIR / "go-basic.obo"
output_obo = TEST_DIR / "go-basic.obo"

if source_obo.exists():
    shutil.copy(str(source_obo), str(output_obo))
    print(f"✅ Copied: {output_obo}")
else:
    print(f"⚠️ Warning: {source_obo} not found")

print()

# =========================================================
# Step 10: Create GO_term.txt and species_term.txt
# =========================================================
print("Step 10: Creating term files...")

# Extract unique GO terms from filtered annotations
go_terms = set()
for val in anno_filtered.get('GOs', []):
    if pd.notna(val) and val != "-":
        # Split multiple GOs
        terms = str(val).split(",")
        go_terms.update([t.strip() for t in terms if t.strip()])

go_terms = sorted(list(go_terms))[:10]  # Limit to first 10 for test

output_go_file = TEST_DIR / "GO_term.txt"
with open(output_go_file, 'w', encoding='utf-8') as f:
    for term in go_terms:
        f.write(term + "\n")

print(f"✅ Written: {output_go_file} ({len(go_terms)} terms)")

# Create species_term.txt
output_species_term_file = TEST_DIR / "species_term.txt"
species_list = sorted(list(used_species))[:5]  # Limit to first 5 for test
with open(output_species_term_file, 'w', encoding='utf-8') as f:
    for sp in species_list:
        f.write(sp + "\n")

print(f"✅ Written: {output_species_term_file} ({len(species_list)} species)")
print()

# =========================================================
# Summary
# =========================================================
print("=" * 60)
print("TEST DATA GENERATION COMPLETED SUCCESSFULLY")
print("=" * 60)
print(f"Output directory: {TEST_DIR}")
print(f"Annotations: {len(anno_filtered)} records")
print(f"Species: {len(used_species)}")
print(f"Total sequences: {total_sampled}")
print("=" * 60)
