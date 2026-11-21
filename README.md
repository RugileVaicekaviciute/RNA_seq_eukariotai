# RNA_seq_eukariotai

Reproducible Snakemake workflow for human paired-end RNA-seq: read QC and trimming,
HISAT2 alignment + featureCounts, kallisto quantification, RSeQC / deepTools quality
assessment and a MultiQC report. Software is managed with Conda; jobs run on SLURM.

## Data

GEO series **GSE52778** (Himes et al. 2014, *PLoS One* 9(6):e99625, PMID 24926665):
primary human airway smooth muscle cells, untreated or treated for 18 h with 1 µM
albuterol or dexamethasone. Illumina HiSeq 2000, paired-end.

| Run        | GEO        | Donor   | Treatment     |
|------------|------------|---------|---------------|
| SRR1039512 | GSM1275866 | N052611 | untreated     |
| SRR1039518 | GSM1275872 | N080611 | albuterol     |
| SRR1039520 | GSM1275874 | N061011 | untreated     |
| SRR1039521 | GSM1275875 | N061011 | dexamethasone |

ENA also provides a file of unpaired reads for SRR1039520 and SRR1039521; only
properly paired reads (`_1` / `_2`) are used.

## Reference (GENCODE Release 50, GRCh38.p14)

| File | Used for |
|------|----------|
| [GRCh38.primary_assembly.genome.fa.gz](https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_50/GRCh38.primary_assembly.genome.fa.gz) | HISAT2 index, alignment |
| [gencode.v50.annotation.gtf.gz](https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_50/gencode.v50.annotation.gtf.gz) | featureCounts, RSeQC / deepTools gene model |
| [gencode.v50.transcripts.fa.gz](https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_50/gencode.v50.transcripts.fa.gz) | kallisto index |

- Genome: primary assembly (chromosomes + unplaced scaffolds, no alternative haplotypes,
  which would make reads look multi-mapped).
- Annotation and transcripts: comprehensive set on the reference chromosomes, from the
  same release, so gene and transcript IDs match between featureCounts and kallisto.

## Repository contents

```
Snakefile                  the whole workflow
config.yaml                paths, parameters, resources (edit this, not the Snakefile)
samples.tsv                sample table; first column = run ID
envs/                      one conda environment per stage
  qc.yaml                    FastQC, fastp
  align.yaml                 HISAT2, samtools
  quant.yaml                 featureCounts (subread), kallisto
  rseqc.yaml                 RSeQC, UCSC gtfToGenePred / genePredToBed, R
  deeptools.yaml             deepTools
  multiqc.yaml               MultiQC
profiles/slurm/config.yaml SLURM settings (partition, default resources, conda)
download_reads.sh          downloads FASTQ files from ENA (with MD5 check)
```

Not in git (`.gitignore`): `data/`, `ref/`, `results/`, `logs/`, `.snakemake/`.

## Requirements

- Conda (Miniconda / Miniforge), with `conda` on `PATH`;
  recommended: `conda config --set channel_priority strict`
- Snakemake 9 and `snakemake-executor-plugin-slurm` (for running on SLURM)

## How to run

All commands are run from the repository folder.

**1. References** (once):

```bash
mkdir -p ref && cd ref
BASE=https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_50
wget $BASE/GRCh38.primary_assembly.genome.fa.gz \
     $BASE/gencode.v50.annotation.gtf.gz \
     $BASE/gencode.v50.transcripts.fa.gz
gunzip *.gz
ln -s GRCh38.primary_assembly.genome.fa genome.fa
ln -s gencode.v50.annotation.gtf annotation.gtf
ln -s gencode.v50.transcripts.fa transcripts.fa
cd ..
```

**2. Reads:**

```bash
bash download_reads.sh        # -> data/raw/{run}_1.fastq.gz, {run}_2.fastq.gz
```

**3. Workflow:**

```bash
snakemake -n                                         # dry run
snakemake --sdm conda --conda-create-envs-only -c 1  # build conda envs (needs internet)
snakemake --profile profiles/slurm                   # run on SLURM
```

Without SLURM: `snakemake --sdm conda -c 8`.

The HISAT2 index, kallisto index and the RSeQC gene model are built only if missing
and are kept in `ref/`, so they are reused by later runs.

## Workflow steps

| Step | Tool | Output |
|------|------|--------|
| Raw / trimmed read QC | FastQC | `results/fastqc_raw/`, `results/fastqc_trimmed/` |
| Trimming (auto adapter detection, Q20 tail cut, min. 25 bp) | fastp | `results/trimmed/` |
| Genome index, alignment, sort, index | HISAT2, samtools | `ref/hisat2_index/`, `results/aligned/` |
| Gene counts (read pairs, unstranded) | featureCounts | `results/featurecounts/counts.txt` |
| Transcript quantification | kallisto | `ref/kallisto_index/`, `results/kallisto/` |
| Alignment stats, strandedness, read distribution, gene body coverage, inner distance | RSeQC | `results/rseqc/` |
| Sample correlation, PCA | deepTools | `results/deeptools/` |
| Report | MultiQC | `results/multiqc/multiqc_report.html` |

RSeQC and deepTools use a BED12 gene model with one canonical transcript per
protein-coding gene (GENCODE `Ensembl_canonical` tag), made from the GTF by the
workflow (`ref/annotation.canonical_pc.bed`).

Every rule writes its log to `logs/`.

## Using other data

For other human paired-end RNA-seq data: put the run IDs in `samples.tsv` and the
reads in `data/raw/` as `{run}_1.fastq.gz` / `{run}_2.fastq.gz` (or change
`raw_reads` in `config.yaml`). Set `featurecounts_strand` in `config.yaml`
(0 = unstranded, 1 = stranded, 2 = reverse) according to RSeQC `infer_experiment`.
The Snakefile does not need to change.
