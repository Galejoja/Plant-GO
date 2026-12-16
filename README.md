# Plant-GO: Functional annotation pipeline

Plant-GO is a pipeline to generate reproducible, consistent functional annotations (Gene Ontology terms) across plant species, especially non-model species.

It was developed for the functional annotation of *Selaginella* species in the associated manuscript (see [Citation](#citation)).

## Table of contents

1. [Pipeline overview](#pipeline-overview)
2. [Requirements](#requirements)
3. [Installation](#installation)
4. [Configuration file](#configuration-file)
5. [Usage](#usage)
6. [Output files](#output-files)
7. [Notes and troubleshooting](#notes-and-troubleshooting)
8. [Citation](#citation)
9. [License](#license)

## Pipeline overview

| Step | Script | What it does |
|------|--------|--------------|
| 1 | `1-Plant-GO_data_builder.sh` | Recovers all plant sequences in the Swiss-Prot database (the manually curated section of UniProt) and removes GO terms inferred from electronic annotation (IEA) from the GAF files used to extract GO terms. The primary species is excluded from the plant Swiss-Prot dataset. |
| 2 | `2-Sequence_similarity_search.sh` | Runs BLASTP searches of the query proteins against the primary species (e.g., *Arabidopsis thaliana*) and against the plant Swiss-Prot dataset. Optionally applies a Reciprocal Best Hit (RBH) filter against the primary species. |
| 3 | `3-Prot_domains_search.sh` | Runs a standard InterProScan analysis, including the `-goterms` flag. |
| 4 | `4-GO_recovering.sh` | Recovers GO terms from all significant hits and writes the final GAF file, including gene descriptions and gene synonyms when available. |

```mermaid
flowchart TD
    DB["Swiss-Prot plants (.dat, .fasta)<br>UniProt GAF + primary species GAF"]
    Q["Query proteins (FASTA)"]
    S1["Step 1: Data builder<br>plant Swiss-Prot FASTA + IEA-free GAFs"]
    S2["Step 2: Sequence similarity search<br>BLASTP"]
    S3["Step 3: Protein domain search<br>InterProScan -goterms"]
    S4["Step 4: GO recovering"]
    OUT["Species GAF + non-redundant GO table"]
    DB --> S1
    Q --> S2
    Q --> S3
    S1 --> S2
    S1 --> S4
    S2 --> S4
    S3 --> S4
    S4 --> OUT
```

Steps 2 and 3 are independent of each other and can be run in either order (or at the same time, in separate directories; see [Notes](#notes-and-troubleshooting)).

## Requirements

Plant-GO is a set of Bash scripts plus one R script. It runs on Linux (x86_64) and needs the following software. The versions listed are those used to develop and test the pipeline.

| Software | Tested version | Used in step |
|----------|----------------|--------------|
| Bash, GNU coreutils (`realpath`, `sort`, `split`), GNU `grep` (with `-P`), `awk`, `sed` | standard Linux | all |
| [SeqKit](https://bioinf.shenwei.me/seqkit/) | `<VERSION>` | 1, 2, 3 |
| [BLAST+](https://blast.ncbi.nlm.nih.gov/) | 2.16.0 | 2 |
| [InterProScan](https://github.com/ebi-pf-team/interproscan) | 5.74-105.0 | 3 |
| [R](https://www.r-project.org/) | 4.5.0 | 4 |
| R packages: `GO.db`, `magrittr`, `stringr`, `dplyr`, `tidyr` | current | 4 |
| Java and Python 3 (required by InterProScan) | see the InterProScan documentation | 3 |

Input data:

| Input | Description |
|-------|-------------|
| Query proteins | FASTA file with the protein sequences of the species to annotate |
| UniProt Swiss-Prot | `uniprot_sprot.fasta` and the plant taxonomic division file `uniprot_sprot_plants.dat` |
| UniProt GAF | GO annotations for UniProt proteins (GAF 2.2) |
| Primary species proteins | FASTA file of the primary species (default: *A. thaliana*, Araport11) |
| Primary species GAF | GO annotations for the primary species (GAF 2.2) |

## Installation

### 1. Get the pipeline

```bash
git clone https://github.com/Galejoja/Plant-GO.git
cd Plant-GO
```

The repository is organized as follows:

```
Plant-GO/
├── README.md
├── LICENSE
├── Plant-GO.cfg.example
└── scripts/
    ├── 1-Plant-GO_data_builder.sh
    ├── 2-Sequence_similarity_search.sh
    ├── 3-Prot_domains_search.sh
    ├── 4-GO_recovering.sh
    └── Rscript_GO_recovering.R
```

Make the scripts executable:

```bash
chmod +x scripts/*.sh
```

### 2. Install or locate the required tools

You do not need to install the tools in a specific place. If a tool is already installed on your system, you only need to set its path in the [configuration file](#configuration-file). The commands below show how each tool was installed during development.

**SeqKit**

```bash
# replace <VERSION> with the version you want (see https://github.com/shenwei356/seqkit/releases)
wget https://github.com/shenwei356/seqkit/releases/download/v<VERSION>/seqkit_linux_amd64.tar.gz
tar -zxvf seqkit_linux_amd64.tar.gz
```

**BLAST+ (v2.16.0)**

```bash
wget https://ftp.ncbi.nlm.nih.gov/blast/executables/LATEST/ncbi-blast-2.16.0+-x64-linux.tar.gz
tar zxvpf ncbi-blast-2.16.0+-x64-linux.tar.gz
```

> `LATEST` in the URL points to the newest release. To reproduce the exact version, use the archived release directory of BLAST+ 2.16.0.

**InterProScan (v5.74-105.0)**

```bash
wget https://ftp.ebi.ac.uk/pub/software/unix/iprscan/5/5.74-105.0/interproscan-5.74-105.0-64-bit.tar.gz
# the file is large; check the download with md5sum
wget https://ftp.ebi.ac.uk/pub/software/unix/iprscan/5/5.74-105.0/interproscan-5.74-105.0-64-bit.tar.gz.md5
md5sum -c interproscan-5.74-105.0-64-bit.tar.gz.md5

tar -pxvzf interproscan-5.74-105.0-64-bit.tar.gz
cd interproscan-5.74-105.0/
python3 setup.py -f interproscan.properties
```

**R (v4.5.0)**

Any working R installation can be used (system, conda, or module). To build R from source:

```bash
wget https://cran.r-project.org/src/base/R-4/R-4.5.0.tar.gz
tar -xvzf R-4.5.0.tar.gz
cd R-4.5.0/
./configure
make
make check
```

Then install the R packages required by step 4. Start R (`R`) and run:

```r
if (!require("BiocManager", quietly = TRUE))
    install.packages("BiocManager")
BiocManager::install("GO.db")

if (!require(magrittr)) { install.packages("magrittr"); library(magrittr) }
if (!require(stringr))  { install.packages("stringr");  library(stringr)  }
if (!require(dplyr))    { install.packages("dplyr");    library(dplyr)    }
if (!require(tidyr))    { install.packages("tidyr");    library(tidyr)    }
```

### 3. Download the databases

Create a directory for the databases and run the commands below inside it.

```bash
mkdir databases && cd databases
```

**UniProt Swiss-Prot database**

```bash
# Swiss-Prot proteins
wget https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/complete/uniprot_sprot.fasta.gz
gunzip uniprot_sprot.fasta.gz

# taxonomic division file for plants
wget https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/taxonomic_divisions/uniprot_sprot_plants.dat.gz
gunzip uniprot_sprot_plants.dat.gz
```

**GO annotations for UniProt (GAF)**

Use the GO annotations for the canonical accessions of the UniProt reference proteomes (`goa_uniprot_gcrp.gaf`). The reference proteomes provide one protein per gene and comprise the sequences annotated in Swiss-Prot or, if there is no Swiss-Prot record, the longest TrEMBL transcript.

```bash
wget https://ftp.ebi.ac.uk/pub/databases/GO/goa/UNIPROT/goa_uniprot_gcrp.gaf.gz
gunzip goa_uniprot_gcrp.gaf.gz
```

**Primary species: *Arabidopsis thaliana* (Araport11)**

```bash
# representative gene model proteins
wget "https://www.arabidopsis.org/api/download-files/download?filePath=Proteins/Araport11_protein_lists/Araport11_pep_20250411_representative_gene_model.gz" \
     -O Araport11_pep_20250411_representative_gene_model.gz
gunzip Araport11_pep_20250411_representative_gene_model.gz

# Gene Ontology annotations (GAF)
wget "https://www.arabidopsis.org/api/download-files/download?filePath=GO_and_PO_Annotations/Gene_Ontology_Annotations/gene_association.tair.gz" \
     -O gene_association.tair.gz
gunzip gene_association.tair.gz
```

To use a different primary species, provide its protein FASTA file and its GAF file (GAF format 2.2 is required) and set the species name in the configuration file.

> **Note:** `Rscript_GO_recovering.R` matches the BLAST hits to the primary species GAF file using the first 9 characters of the hit ID (the length of *A. thaliana* locus IDs such as `AT1G01010`; line 22 of the script: `str_extract(V2, ".{9}")`). For another primary species, edit this line so that the extracted ID matches column 2 of its GAF file.

> **Reproducibility tip:** the UniProt `current_release` and GOA files change with every release. Record the download date and the UniProt release in your notes (the release number is in `reldate.txt`, in the same FTP directory as `uniprot_sprot.fasta.gz`). The databases used for the manuscript were downloaded between May and June 2025.

## Configuration file

All scripts read their parameters and software paths from a single configuration file. Copy the example and edit it:

```bash
cp Plant-GO.cfg.example Plant-GO.cfg
```

Example (`Plant-GO.cfg`):

```bash
#Plant-GO config file

#Species information
species_name=Selaginella_convoluta   #name for temporary files and GAF file
tax_id=1914635                       #NCBI taxid to be included in the GAF file. It can be retrieved from: https://www.ncbi.nlm.nih.gov/taxonomy

#Primary species to retrieve GO terms; use '_' underscore for the binomial nomenclature. This species will be excluded from the SwissProt dataset.
primary_species=Arabidopsis_thaliana

#Plant-GO parameters
bit_score=60                         #Bit score as threshold for BLASTP results. Please avoid low bit scores; they could be produced by random occurrences. Default: 60
RBH=NO                               #Reciprocal Best Hit option ('NO' or 'YES'). Only recommended when the primary species is closely related. Default: NO
threads=40                           #Number of threads for BLAST analysis
iprs_split=5000                      #Number of sequences per FASTA subset for InterProScan (parallelization alternative)

#Software paths
Plant-GO_PATH=/path/to/Plant-GO/scripts/                                    #directory containing Rscript_GO_recovering.R
SEQKIT_PATH=/path/to/seqkit                                                 #path for the SeqKit executable
BLAST_PATH=/path/to/ncbi-blast-2.16.0+/bin/                                 #directory of the BLAST+ executables (blastp, makeblastdb, etc.)
IPRS_PATH=/path/to/interproscan-5.74-105.0/interproscan.sh                  #path for the InterProScan script
R_PATH=/path/to/R-4.5.0/bin/                                                #directory of the R/Rscript executables
```

| Parameter | Description |
|-----------|-------------|
| `species_name` | Name of the species to annotate (use `_` instead of spaces). Used to name temporary directories and output files. |
| `tax_id` | NCBI Taxonomy ID of the species to annotate. It is written in the GAF file as `taxon:<tax_id>`. |
| `primary_species` | Primary species used to transfer GO terms (e.g., `Arabidopsis_thaliana`). Its Swiss-Prot records are removed from the plant Swiss-Prot dataset to avoid redundancy when identifying significant hits. |
| `bit_score` | Minimum BLASTP bit score for a hit to be considered significant (default: 60). |
| `RBH` | `YES` or `NO`. Enables the Reciprocal Best Hit analysis against the primary species. Recommended only if the primary species is closely related to the species being annotated. |
| `threads` | Number of threads for BLASTP. |
| `iprs_split` | Number of sequences per subset in which the query FASTA is split for InterProScan. |
| `Plant-GO_PATH` | Directory that contains `Rscript_GO_recovering.R` (the `scripts` folder of this repository). |
| `SEQKIT_PATH`, `BLAST_PATH`, `IPRS_PATH`, `R_PATH` | Locations of the required software. |

**Formatting rules.** The scripts read each value as the first word after `=`. Therefore:

- do not put spaces around `=`;
- do not use spaces inside values or paths;
- anything after the value, separated by a space or tab, is treated as a comment.

## Usage

Each script has a built-in help message (`--help`) that describes its arguments:

```bash
bash scripts/1-Plant-GO_data_builder.sh --help
```

**Run each step in its own working directory.** The scripts write their outputs in the directory where they are launched, and steps 2 and 3 create a temporary folder with the same name (`tmp_<species_name>`). A suggested layout is:

```
project/
├── Plant-GO.cfg
├── databases/            # downloaded databases (see Installation)
├── query/                # proteins of the species to annotate
├── step1_data_builder/
├── step2_blastp/
├── step3_interproscan/
└── step4_go_recovering/
```

Relative paths are accepted; the scripts convert them to full paths.

### Step 1: Build the plant datasets

Extracts the plant Swiss-Prot sequences (excluding the primary species), filters the UniProt and primary-species GAF files to remove IEA annotations.

```bash
mkdir step1_data_builder && cd step1_data_builder

bash ../Plant-GO/scripts/1-Plant-GO_data_builder.sh \
    --uniprot_dat   ../databases/uniprot_sprot_plants.dat \
    --uniprot_fasta ../databases/uniprot_sprot.fasta \
    --uniprot_gaf   ../databases/goa_uniprot_gcrp.gaf \
    --primary_gaf   ../databases/gene_association.tair \
    --cfg           ../Plant-GO.cfg
```

| Argument | Description |
|----------|-------------|
| `--uniprot_dat` | UniProt plant taxonomic division file (`uniprot_sprot_plants.dat`) |
| `--uniprot_fasta` | UniProt Swiss-Prot FASTA file (`uniprot_sprot.fasta`) |
| `--uniprot_gaf` | GAF file for UniProt proteins, GAF 2.2 (e.g., `goa_uniprot_gcrp.gaf`) |
| `--primary_gaf` | GAF file of the primary species, GAF 2.2 (e.g., `gene_association.tair` from TAIR) |
| `--cfg` | Plant-GO configuration file |

Outputs:

- `uniprot_sprot_plants.fasta`: Swiss-Prot sequences of plants, without the primary species
- `goa_uniprot_plants.gaf`: GO annotations of those sequences, without IEA
- `goa_primary-mod.gaf`: GO annotations of the primary species, without IEA

This step only needs to be repeated when you update the databases. Its outputs can be reused for any number of species.

### Step 2: Sequence similarity search (BLASTP)

Runs BLASTP of the query proteins against (i) the primary species and (ii) the plant Swiss-Prot dataset. If `RBH=YES`, it also searches the primary species proteins against the query proteins.

```bash
mkdir step2_blastp && cd step2_blastp

bash ../Plant-GO/scripts/2-Sequence_similarity_search.sh \
    --query           ../query/Selaginella_convoluta_proteins.fasta \
    --primary_species ../databases/Araport11_pep_20250411_representative_gene_model \
    --uniprot_plants  ../step1_data_builder/uniprot_sprot_plants.fasta \
    --cfg             ../Plant-GO.cfg
```

| Argument | Description |
|----------|-------------|
| `--query` | Protein FASTA file of the species to annotate |
| `--primary_species` | Protein FASTA file of the primary species |
| `--uniprot_plants` | Plant Swiss-Prot FASTA file (output of step 1) |
| `--cfg` | Plant-GO configuration file |

Outputs (in `tmp_<species_name>/`):

- `blastp_<species_name>-primary.filtered.outfmt6`: best hit per query against the primary species (bit score ≥ `bit_score`)
- `blastp_<species_name>-uniprot.filtered.outfmt6`: best hit per query against plant Swiss-Prot (bit score ≥ `bit_score`)
- `RBH_<species_name>-primary.outfmt6` (only if `RBH=YES`): reciprocal best hits against the primary species
- `ProtIDs_significant_Xs.txt` (only if applicable): query proteins excluded because they contain 10 or more consecutive unknown amino acids (`X`)

### Step 3: Protein domain search (InterProScan)

Splits the query FASTA into subsets of `iprs_split` sequences and runs InterProScan (`-goterms`, TSV output) on each subset.

```bash
mkdir step3_interproscan && cd step3_interproscan

bash ../Plant-GO/scripts/3-Prot_domains_search.sh \
    --query ../query/Selaginella_convoluta_proteins.fasta \
    --cfg   ../Plant-GO.cfg
```

| Argument | Description |
|----------|-------------|
| `--query` | Protein FASTA file of the species to annotate |
| `--cfg` | Plant-GO configuration file |

Outputs (in `tmp_<species_name>/`):

- `<species_name>.iprs.tsv`: merged InterProScan results
- `iprs.log`: merged InterProScan logs

### Step 4: Recover GO terms and generate the GAF file

Combines the filtered BLASTP results, the InterProScan results, and the filtered GAF files from step 1.

```bash
mkdir step4_go_recovering && cd step4_go_recovering

bash ../Plant-GO/scripts/4-GO_recovering.sh \
    --blastp_primary ../step2_blastp/tmp_Selaginella_convoluta/blastp_Selaginella_convoluta-primary.filtered.outfmt6 \
    --blastp_uniprot ../step2_blastp/tmp_Selaginella_convoluta/blastp_Selaginella_convoluta-uniprot.filtered.outfmt6 \
    --iprs           ../step3_interproscan/tmp_Selaginella_convoluta/Selaginella_convoluta.iprs.tsv \
    --primary_gaf    ../step1_data_builder/goa_primary-mod.gaf \
    --uniprot_gaf    ../step1_data_builder/goa_uniprot_plants.gaf \
    --cfg            ../Plant-GO.cfg
```

| Argument | Description |
|----------|-------------|
| `--blastp_primary` | Filtered BLASTP results against the primary species (step 2). If `RBH=YES`, use `RBH_<species_name>-primary.outfmt6` instead. |
| `--blastp_uniprot` | Filtered BLASTP results against plant Swiss-Prot (step 2) |
| `--iprs` | InterProScan results in TSV format (step 3) |
| `--primary_gaf` | Filtered GAF file of the primary species (`goa_primary-mod.gaf`, step 1) |
| `--uniprot_gaf` | Filtered GAF file of plant Swiss-Prot (`goa_uniprot_plants.gaf`, step 1) |
| `--cfg` | Plant-GO configuration file |

#### How GO terms are assigned

GO terms are collected from three sources. Each one is labeled in column 15 of the GAF file, and the evidence code depends on the source:

| Source (column 15) | GO terms taken from | Evidence code | Reference (column 6) |
|--------------------|---------------------|---------------|----------------------|
| `BLAST-Primary` | Filtered GAF of the primary species, matched through the best BLASTP hit | `ISS` when `RBH=NO`; `ISO` when `RBH=YES` | `Primary_species:<hit>` |
| `BLAST-UniProt` | Filtered UniProt GAF, matched through the best BLASTP hit | `ISS` | `UniProt:<hit>` |
| `InterProScan` | GO column of the InterProScan results | `IEA` | `<analysis>:<signature>` (multiple hits are separated by `\|`) |

Other details of the final GAF file:

- The description column (11) holds the description of the hit: the protein name for UniProt hits, the synonym field (column 11) of the primary-species GAF, and the InterPro entry description for InterProScan.
- The qualifier (column 4) is assigned from the GO aspect: `enables` (molecular function), `acts_upstream_of_or_within` (biological process), and `located_in` (cellular component).
- GO terms without an ontology in the installed `GO.db` package (likely obsolete) are removed.

## Output files

The final results are written in the directory where step 4 was launched:

| File | Description |
|------|-------------|
| `<species_name>.gaf` | Redundant functional annotation in GAF 2.2 format, including gene descriptions and gene synonyms when available |
| `<species_name>.nr.tab` | Non-redundant, two-column table (`Protein_ID`, `GO_term`) derived from the GAF file |

## Notes and troubleshooting

- **IEA annotations are removed from the transferred sources.** GO terms inferred from electronic annotation (evidence code `IEA`) are discarded from both GAF files in step 1, so annotations transferred by sequence similarity come only from non-IEA evidence. GO terms obtained directly from InterProScan are written with evidence code `IEA`.
- **Primary species exclusion.** Swiss-Prot records of the primary species are removed from the plant dataset, so the primary species is searched only through its own FASTA and GAF files.
- **Sequences with many unknown residues.** Query proteins with 10 or more consecutive `X` are excluded from steps 2 and 3. The excluded IDs are listed in `ProtIDs_significant_Xs.txt` and a warning is printed.
- **Identifier handling.** To keep identifiers compatible with the tools, `|` is temporarily replaced by `#` and `.` by `@` in sequence IDs, and FASTA headers are truncated at the first space. The original characters are restored in the final GAF file. In step 3, internal periods in the sequences are replaced with `X`.
- **Bit score.** Only the best hit per query (highest bit score) that passes the `bit_score` threshold is kept. Avoid low thresholds, which can retain random matches.
- **RBH.** Use `RBH=YES` only when the primary species is closely related to the query species.
- **Obsolete GO terms.** Step 4 removes GO terms that are not found in the installed `GO.db` package (likely obsolete), so the final annotation depends on the `GO.db` version. Record the `GO.db` (Bioconductor) version you used.
- **Paths in step 4.** The paths given to step 4 are substituted into the R script with `sed`; avoid spaces and special characters (e.g., `&`) in them.
- **InterProScan resources.** InterProScan can overwhelm a system. Reduce `iprs_split` or the number of simultaneous jobs if you run out of memory.
- **Paths in the configuration file.** If a script cannot find a tool, check that the path has no spaces and that there is no space around `=`.

## Citation

If you use Plant-GO, please cite:

> `<Authors>. <Title>. <Journal>. <Year>. <DOI>`

Please also cite the resources used by the pipeline: UniProt/Swiss-Prot, the Gene Ontology and GOA, BLAST+, InterProScan, and SeqKit.

## License

This project is licensed under the `<LICENSE NAME>` license. See the [LICENSE](LICENSE) file for details.
