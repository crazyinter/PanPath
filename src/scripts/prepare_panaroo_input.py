"""Prepare Prokka-style GFFs (GFF + ##FASTA + genomic FASTA) for Panaroo.

RefSeq GFFs do not embed sequence; Panaroo requires the FASTA inside the GFF.
We pick a deterministic 50-genome subset and write one GFF per genome.
"""
import gzip
import os


def read_any(gdir, names):
    """Read a plain or gzip file, preferring the uncompressed version."""
    files = os.listdir(gdir)
    for target in names:
        plain = [f for f in files if f == target]
        if plain:
            with open(os.path.join(gdir, plain[0])) as fh:
                return fh.read()
    for target in names:
        z = [f for f in files if f == target + ".gz"]
        if z:
            with gzip.open(os.path.join(gdir, z[0]), "rt") as fh:
                return fh.read()
    raise FileNotFoundError(f"none of {names} in {gdir}")

ROOT = "/mnt/g/DoubaoData/chats/2026-12-17/PanPath"
GEN = f"{ROOT}/data/01_raw/genomes"
OUT = f"{ROOT}/data/05_results/wp12_baseline/panaroo_input"
os.makedirs(OUT, exist_ok=True)

folders = sorted(os.listdir(GEN))
folders = [f for f in folders if f.startswith("GCF")]
subset = folders[:50]
print(f"selected {len(subset)} genomes")

for gcf in subset:
    gdir = os.path.join(GEN, gcf)
    gff_files = [f for f in os.listdir(gdir) if f.endswith(".gff") or f.endswith(".gff.gz")]
    fna_files = [f for f in os.listdir(gdir) if f.endswith(".fna") or f.endswith(".fna.gz")]
    gff_name = next((f for f in gff_files if f.endswith(".gff")), gff_files[0])
    fna_name = next((f for f in fna_files if f.endswith(".fna")), fna_files[0])
    gff_text = read_any(gdir, [gff_name.replace(".gz", "")]).rstrip("\n")
    fna_text = read_any(gdir, [fna_name.replace(".gz", "")]).rstrip("\n")
    with open(os.path.join(OUT, f"{gcf}.gff"), "w") as fh:
        fh.write(gff_text + "\n##FASTA\n" + fna_text + "\n")

with open(f"{ROOT}/data/05_results/wp12_baseline/selected_50.txt", "w") as fh:
    fh.write("\n".join(subset) + "\n")
print("wrote", len(os.listdir(OUT)), "GFFs to", OUT)
