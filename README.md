# macrocephalus-multigene-families

Workflow and scripts for the characterization of multigene families (5S rDNA, U1, U2, U4, U5 and U6 snRNA genes, and 45S rDNA) in *Arhinolemur macrocephalus* (= *Megaleporinus macrocephalus*), with comparisons to *A. elongatus* and *Leporinus friderici*.

The workflow reconstructs the repetitive units directly from short reads, annotates the coding regions, validates unit organization with long reads (PacBio HiFi), measures intragenomic variation (SNPs) and draws track plots of the units.

> Companion repository of the manuscript on genomic and cytogenomic characterization of repetitive multigene families in *A. macrocephalus*. **[CONFIRMAR: título final, revista e DOI]**

---

## Table of contents

1. [Workflow overview](#workflow-overview)
2. [Repository structure](#repository-structure)
3. [Input data](#input-data)
4. [Installing dependencies](#installing-dependencies)
5. [Running the workflow](#running-the-workflow)
6. [Final script: `plot_snps_units.py`](#final-script-plot_snps_unitspy)
7. [Outputs](#outputs)
8. [Troubleshooting](#troubleshooting)
9. [Citation](#citation)
10. [License](#license)

---

## Workflow overview

```
Short reads (SRA)                         Long reads (HiFi)
      │                                         │
 1. Trimmomatic + seqtk                    5. pbccs (subreads → CCS)
      │                                         │
 2. MEGAHIT + SPAdes                       6. Validation of unit organization
    (assembly of repetitive units)            (BLAST)
      │                                         │
 3. Infernal/cmscan + Rfam ─────────────────────┤
    (annotation of 5S, U1, U2, U4, U5, U6)      │
      │                                         │
 4. Read mapping onto circular consensus        │
    sequences → SNPs / frequencies              │
      │                                         │
 7. plot_snps_units.py (SNPs per unit)    8. Track plot of the units
```

| Step | Purpose | Tool |
|------|---------|------|
| 1 | Quality trimming and subsampling of short reads | Trimmomatic, seqtk |
| 2 | Assembly of repetitive units (circular/tandem consensus) | MEGAHIT + SPAdes |
| 3 | Annotation of 5S rRNA, U1, U2, U4, U5 and U6 genes | Infernal (`cmscan`) + Rfam covariance models |
| 4 | Mapping of reads onto the circular consensus sequences; SNP calling and frequencies | Geneious Prime (manual step) |
| 5 | Generation of CCS/HiFi reads from PacBio subreads | pbccs |
| 6 | Validation of the structural organization of the units with long reads | BLAST+ |
| 7 | Track plot of SNPs along each unit | `plot_snps_units.py` |
| 8 | Track plot of the gene/spacer organization of the units | **[CONFIRMAR: nome do script, ex.: `plot_multigene_units.py`]** |

The repeat-assembly strategy (steps 1–2) is adapted from Mann et al. (2024); the original scripts are available at <https://github.com/crimBubble/repeats_and_circles_assembly>.

---

## Repository structure

**[CONFIRMAR: ajuste esta árvore à estrutura real do repositório.]**

```
.
├── README.md
├── LICENSE
├── environment.yml            # conda environment (see below)
├── scripts/
│   ├── blast_to_features.py   # BLAST hits → features.tsv
│   ├── plot_multigene_units.py# track plot of unit organization (step 8)
│   └── plot_snps_units.py     # track plot of SNPs per unit (step 7, final script)
├── data/
│   ├── features.tsv           # gene/spacer coordinates per unit and species
│   └── snps/                  # variant tables exported from Geneious (*.tsv)
└── figuras/                   # output figures (created automatically)
```

---

## Input data

Public sequencing data used in the manuscript:

| Species | Data type | Accession |
|---------|-----------|-----------|
| *A. macrocephalus* | Illumina short reads | SRR37045176 |
| *A. elongatus* | Illumina short reads | SRR25308063 |
| *L. friderici* | Illumina short reads | SRR37045175 |
| *A. macrocephalus* | PacBio subreads (→ HiFi/CCS) | SRR27672905 |

Download with the SRA Toolkit, for example:

```bash
prefetch SRR37045176
fasterq-dump SRR37045176 --split-files -O reads/
```

Rfam covariance models used for annotation:

| Gene | Rfam family |
|------|-------------|
| 5S rRNA | RF00001 |
| U1 snRNA | RF00003 |
| U2 snRNA | RF00004 |
| U4 snRNA | RF00015 |
| U5 snRNA | RF00020 |
| U6 snRNA | RF00026 |

---

## Installing dependencies

### Requirements

- Linux or macOS (64-bit), [conda/mamba](https://docs.conda.io/) recommended
- Python ≥ 3.8 with `matplotlib` (the only non-standard-library dependency of the plotting scripts)
- Trimmomatic, seqtk, MEGAHIT, SPAdes, Infernal, BLAST+, pbccs (`ccs`), SRA Toolkit
- **Geneious Prime** (commercial, graphical interface) for step 4. Version used: 2026.0.2. This step cannot be run from the command line; see [Step 4](#step-4--mapping-and-snp-calling-geneious-prime).

### With conda (recommended)

```bash
git clone https://github.com/Gisloti/macrocephalus-multigene-families..git
cd macrocephalus-multigene-families.

conda create -n multigene -c conda-forge -c bioconda \
    python=3.11 matplotlib \
    trimmomatic seqtk megahit spades infernal blast pbccs sra-tools
conda activate multigene
```

Download and prepare the Rfam covariance models:

```bash
wget https://ftp.ebi.ac.uk/pub/databases/Rfam/CURRENT/Rfam.cm.gz
gunzip Rfam.cm.gz
cmpress Rfam.cm
```

If you only want to reproduce the final figures (steps 7–8) from the provided tables, you just need Python and matplotlib:

```bash
pip install matplotlib
```

---

## Running the workflow

The commands below are the general form of each step. **[CONFIRMAR: substitua pelos comandos/scripts exatos usados no trabalho.]**

### Step 1 — Trimming and subsampling

Trimmomatic was run in paired-end mode **without adapter clipping** (no `ILLUMINACLIP`), with the explicit parameters below (Trimmomatic has no "default parameters"):

```bash
trimmomatic PE -phred33 \
    sample_1.fastq.gz sample_2.fastq.gz \
    sample_1.paired.fq.gz sample_1.unpaired.fq.gz \
    sample_2.paired.fq.gz sample_2.unpaired.fq.gz \
    LEADING:3 TRAILING:3 SLIDINGWINDOW:4:15 MINLEN:100 CROP:100
```

Subsampling to the same number of reads per species (9 million read pairs; 18 million reads) with seqtk, using the same seed for both mates:

```bash
seqtk sample -s100 sample_1.paired.fq.gz 9000000 > sub_1.fq
seqtk sample -s100 sample_2.paired.fq.gz 9000000 > sub_2.fq
```

### Step 2 — Assembly of repetitive units

Assembly with MEGAHIT and SPAdes, following the strategy of Mann et al. (2024) (see link above):

```bash
megahit -1 sub_1.fq -2 sub_2.fq -o megahit_out
spades.py -1 sub_1.fq -2 sub_2.fq -o spades_out
```

### Step 3 — Annotation with Infernal and Rfam

```bash
cmscan --cut_ga --rfam --nohmmonly --fmt 2 \
    --tblout annot_units.tbl --clanin Rfam.clanin \
    Rfam.cm units_consensus.fasta > annot_units.out
```

(`Rfam.clanin` is available from the same Rfam FTP directory.)

### Step 4 — Mapping and SNP calling (Geneious Prime)

Done manually in Geneious Prime 2026.0.2:

1. Import the circular consensus sequences of each unit class (5S-I, 5S-II, U1, U2, U4).
2. Map the reads onto each consensus.
3. Run *Find Variations/SNPs* and annotate the gene regions.
4. Export the annotations/variants of each class as a **TSV** (one file per unit class).

The final script expects these columns: `Name, Type, Minimum, Maximum, Length, Change, Coverage, Polymorphism Type, Variant Frequency, Variant P-Value (approximate)`.

### Step 5 — CCS/HiFi reads

```bash
ccs subreads.bam hifi.bam --min-rq 0.99
```

**[CONFIRMAR: parâmetros usados no pbccs]** — 127,679 HiFi reads were obtained from SRR27672905.

### Step 6 — Validation of unit organization (BLAST)

```bash
makeblastdb -in monomers.fasta -dbtype nucl -out db_macro
blastn -query genes.fa -db db_macro -outfmt 6 -out genes_vs_monomers.tsv
```

BLAST hits are converted into a `features.tsv` (see [format](#featurestsv-optional-recommended)) with `blast_to_features.py` **[CONFIRMAR]**. Regions without a hit are treated as spacers.

### Step 8 — Track plot of the units

```bash
python3 scripts/plot_multigene_units.py --features data/features.tsv -o figuras/   # [CONFIRMAR]
```

---

## Final script: `plot_snps_units.py`

Draws one track per repetitive unit (gene + spacer), with every SNP as a black tick at its position. Optionally writes the substitution and position above each tick (e.g. `C>A 106`).

### Quick start

```bash
python3 scripts/plot_snps_units.py \
    data/snps/5s1_annot_snp_fride.tsv \
    data/snps/5s2_annot_fride.tsv \
    data/snps/u1_annot_fride.tsv \
    data/snps/u2_annot_fride.tsv \
    data/snps/u4_annot_fride.tsv \
    --features data/features.tsv --species L_friderici --labels -o figuras/
```

The unit of each file is detected from the **file name** (`5s1*` → 5S-I, `5s2*` or `5s-ii*` → 5S-II, `u1*` → U1, `u2*` → U2, `u4*` → U4). If the name does not follow this pattern, pass it explicitly with `--snp`.

Only one class, without `features.tsv`, with a 350 bp monomer:

```bash
python3 scripts/plot_snps_units.py --snp 5S-I=5s1annot.tsv --length 5S-I=350
```

### Inputs

**Variant TSV (one per unit class)** — exported from Geneious (step 4). Rows whose `Type` is not `Polymorphism` (e.g. `CDS`) become the gene track when no `features.tsv` is given. Rows without `Variant Frequency` are ignored (a warning is printed).

#### `features.tsv` (optional, recommended)

Tab-separated table, the same file produced by `blast_to_features.py`. It provides the real monomer length and gene positions.

| Column | Description |
|--------|-------------|
| `Species` | `M_macrocephalus`, `M_elongatus` or `L_friderici` (full names are also accepted) |
| `Unit` | `5S-I`, `5S-II`, `U1`, `U2`, `U4`, ... |
| `Feature` | Gene name (e.g. `5S`, `U1`, `U2`, `U4`, `U5`, `U6`) or `unit` (row giving the monomer length) |
| `Start`, `End` | Coordinates in bp |
| `Strand` | `+` or `-` (optional; default `+`) |

Without `features.tsv`, the unit length is the largest coordinate observed; use `--length UNIT=bp` to set it.

### Options

| Option | Description |
|--------|-------------|
| `-s, --snp UNIT=file.tsv` | Variant table for a unit (repeat for each class) |
| `-f, --features FILE` | `features.tsv` with unit length and gene positions |
| `--species NAME` | Species to use from `features.tsv` (required if there is more than one) |
| `--length UNIT=bp` | Force the monomer length (e.g. `5S-I=350`) |
| `--min_freq X` | Ignore SNPs with frequency below X (%) |
| `--all_polymorphisms` | Include indels and other polymorphisms (default: SNPs only) |
| `--xmax BP` | Fixed axis width, to keep the same scale across separate figures |
| `--labels` | Write substitution and position above each tick |
| `--separate` | Only individual figures (one per unit, same bp scale) |
| `--joint` | Only the single stacked figure |
| `--both` | Joint figure plus one figure per class |
| `--free` | Each row uses the full width (own scale) |
| `--name NAME` | Output file prefix (default: `snps_units`) |
| `-o, --out DIR` | Output folder (default: `figuras`) |

By default the script produces both the joint figure and one figure per unit; `--joint` or `--separate` restrict it.

### Example with common settings

```bash
python3 scripts/plot_snps_units.py data/snps/*.tsv \
    --features data/features.tsv --species M_macrocephalus \
    --min_freq 1 --labels --both --xmax 1400 --name macro_snps -o figuras/
```

---

## Outputs

- `figuras/<name>.png` and `.svg` — joint figure (all units stacked)
- `figuras/<UNIT>_snps.png` and `.svg` — one figure per unit
- Console report listing, for each SNP: position, change, type (transition/transversion), frequency, coverage and whether it falls inside a gene or in the spacer.

Colors: 5S (green), U1 (pink), U2 (red), U4 (magenta), U5 (black), U6 (yellow-green), 45S rRNA genes (red); SNPs are black ticks.

---

## Troubleshooting

- **`nao consegui descobrir a unidade de <file>`** — the file name does not contain `5s1`, `5s2`, `u1`, `u2`, `u4`... Use `--snp UNIT=file.tsv`.
- **`<unit> existe em varias especies`** — `features.tsv` contains more than one species for that unit; add `--species`.
- **Unit length looks too short** — no `features.tsv`/`--length` given; the script falls back to the largest coordinate seen.
- **SNPs missing from the plot** — they have no `Variant Frequency`, are below `--min_freq`, or are not SNPs (use `--all_polymorphisms`).
- **Figure shows no window** — expected: the script uses the non-interactive `Agg` backend and only writes files.

---


## License

Released under the [MIT License](LICENSE).
