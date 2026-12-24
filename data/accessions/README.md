# Accession and genome-identifier lists

These machine-readable lists support the Data Availability statement of the manuscript.

| File | Count | Identifier | Source |
|---|---|---|---|
| `construction_genomes_308.txt` | 308 | NCBI Assembly accession (GCF) | Genomes used to build the pangenome; one directory per assembly under `data/01_raw/genomes` |
| `bvbrc_genome_ids_9412.txt` | 9,412 | BV-BRC genome ID | Internal *E. coli* cohort; `data/04_external/bvbrc/full_cohort.csv` |
| `kp_genome_ids_355.txt` | 355 | BV-BRC genome ID | *Klebsiella pneumoniae* cohort; `data/07_kpneumoniae/kp_cohort.csv` |
| `sa_genome_ids_400.txt` | 400 | BV-BRC genome ID | *Staphylococcus aureus* cohort; `data/08_saureus/sa_cohort.csv` |

The 762 external University of Liverpool isolates carry BioSample accessions in
`data/06_external/liverpool/accession_mapping.csv` (columns: Accession, Organism, Tax ID, Isolate).

One identifier per line. BV-BRC genome IDs are stable identifiers within the BV-BRC resource
(and its predecessor PATRIC); GCF values are NCBI Assembly accessions. The two identifier systems
are not interchangeable and are kept in separate files.
