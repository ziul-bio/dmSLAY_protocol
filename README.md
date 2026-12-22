# dmSLAY protocol

This repository provides a reproducible Pixi workflow for processing paired amplicon reads:
merge reads, identify and extract amplicon sequences, count peptide sequences, and finally
run differential-expression analysis with DESeq2.

## 1. Clone the repository

Clone the GitHub repository and navigate to its root directory:
```bash
git clone https://github.com/ziul-bio/dmSLAY_protocol.git
cd dmSLAY_protocol
```

## 2. Install the environment

If Pixi is not installed on your system, follow the [official installation instructions](https://pixi.prefix.dev/latest/#installation) to install it.

Once installed, navigate to the repository root directory and run the following commands:

```bash
pixi install
pixi run analyze --help
```

Pixi installs the tools and R/Python packages declared in `pixi.toml`. The committed
`pixi.lock` records the resolved versions for reproducible environments.

### Operating system support

This workflow is designed for Unix-like systems (Linux and macOS) and is not
supported when run natively on Windows. It depends on Bash scripts and
bioinformatics tools available for the supported Pixi platforms. On Windows,
install [WSL2](https://learn.microsoft.com/windows/wsl/install), set up a Linux
distribution, and run the workflow from its terminal.

## 3. Prepare paired-read inputs

Place all FASTQ files in the following directory structure:

```text
data/<parent-name>/FASTQ/
```

Replace `<parent-name>` with a descriptive name for the analysis or sample set. This name 
will also be used to generate and organize the corresponding output directories.

The workflow recognizes common naming patterns such as:

```text
sample_R1.fastq.gz   sample_R2.fastq.gz
sample_1.fastq.gz    sample_2.fastq.gz
sample_F.fastq.gz    sample_R.fastq.gz
sample_L001_R1_001.fastq.gz   sample_L001_R2_001.fastq.gz
```

Every sample must have both mates. If a mate is missing, merging stops and prints the sample and 
unmatched filename. If the name of your reads do not match one of the above, you will get a error message: 
"no paired FASTQ files found!" To fix, just rename your reads accordanlly. A commom issue could be
a read named with suffixes, such as sample_R1_trimmed.fastq.gz.


### Identifying the 5-prime and 3-prime inputs

The 5-prime and 3-prime values are the flanking sequences immediately outside the
region of interest, see figure below.  

<img src="data/example/PG-1_SLAY_amplicon.svg" alt="Flank region" width="600">

Both sequences are required; see below the sequences in the example data:
```text
5-prime: GGAGGAACC
3-prime: GTCGACCTG
```

For amplicon selection and extraction, the 5-prime flank is passed to
`seqkit amplicon -F`, and the reverse complement of the 3-prime flank is passed to
`seqkit amplicon -R`. The extraction region is calculated from both flank lengths,
so the matching flanks are excluded, remaining only the peptide library sequence. 
The selected reads are converted directly from
FASTQ to FASTA with `seqkit fq2fa`; read identifiers are preserved.


## 4. Configure DESeq2 analysis

DESeq2 requires a group for every sample. Supply this information in a TSV/CSV
metadata file with `--coldata-file`.

For a metadata file, the script recognizes these sample-column names:
`sample`, `sample_id`, `sample_name`, `Sample`, `SampleID`, or `name`. It recognizes
these group-column names: `group`, `condition`, `treatment`, or `phenotype`.

```tsv
sample	condition
S1	Control
S2	Control
S3	Control
S4	Treated
S5	Treated
S6	Treated
```

Every count-table sample must occur exactly once in the metadata. If no reference
group is specified, the first group is used. If no treatment is specified, each
non-reference group is compared against the reference. Set `--deseq2-output-dir`
to change the output location. DESeq2 filters peptides using the sum of reads in
the reference-group samples; this threshold defaults to 30. In the full workflow,
set it with `--deseq2-minimum-count`. This is independent of `--minimum-count`,
which filters peptides by total reads across all samples before the count table
is written (default: 10). The two thresholds can be set to different values.
When running DESeq2 directly, use its `--minimum-count` option instead.

To see a full list of arguments available for Deseq2, run:
```bash
pixi run deseq2 --help
```


## 5. Run the full analysis

Run the complete workflow with all required arguments:

```bash
pixi run analyze --input-dir data/example/FASTQ/ \
  --five-prime-sequence GGAGGAACC \
  --three-prime-sequence GTCGACCTG \
  --coldata-file data/example/coldata.tsv \
  --wt RGGRLCYCRRRFCVCVGR \
  --deseq2-reference Control \
  --minimum-count 10 \
  --deseq2-minimum-count 30 \
  --threads 4
```

`--input-dir`, `--five-prime-sequence`, `--three-prime-sequence`, and
`--coldata-file` are required. The script reports any missing arguments before
starting the pipeline. `--wt` is optional; without it, DESeq2 still writes
per-comparison results but does not produce the combined wild-type-based results.
When `--deseq2-treatment` is omitted, DESeq2 compares every non-reference group
against `--deseq2-reference`; this lets all comparisons be considered for the
combined results. A comparison is added to the combined file and gets a volcano
plot only when the wild-type peptide is classified as Active. Per-comparison
result tables are written for every comparison. The Active classification is
based on `--alpha` and `--lfc-threshold` (default: `0`); specify
`--deseq2-treatment` only to limit the comparisons.

The workflow reads input data from the directory provided with `--input-dir`. By
default, all generated files are written under `results/` using the name of the
input directory's parent. For example, `--input-dir data/PG1/FASTQ` writes
outputs under `results/PG1/`:

- **Merge:** `fastp` writes merged and unmerged FASTQ files to
  `results/PG1/FASTQ_merged/` and HTML/JSON reports to
  `results/PG1/fastp_reports/`.
- **Amplicon extraction:** `seqkit amplicon` identifies reads and removes both
  matching flanks in one operation, then `seqkit fq2fa` writes FASTA files to
  `results/PG1/FASTA_trimmed/`.
- **Count:** translated peptide sequences are counted across samples and written to
  `results/PG1/counts/peptide_read_counts.txt`. Unprocessed nucleotide sequence
  counts are saved separately for each sample in
  `results/PG1/counts/raw_counts/`, for example
  `S1_raw_read_counts.tsv`. By default, peptides with fewer than 10 total reads
  are filtered out; a minimum peptide length can also be specified.
- **DESeq2:** uses the required `--coldata-file`. Results are written to
  `results/PG1/deseq2/` by default.

The main workflow options are:

| Option | Purpose | Default |
| --- | --- | --- |
| `--input-dir DIR` | Paired FASTQ input directory | Required |
| `--merged-dir DIR` | Merged FASTQ output | `results/<parent-name>/FASTQ_merged/` |
| `--trimmed-dir DIR` | Trimmed FASTA output | `results/<parent-name>/FASTA_trimmed/` |
| `--results-dir DIR` | Peptide-count output directory | `results/<parent-name>/counts/` |
| `--report-dir DIR` | fastp HTML/JSON reports | `results/<parent-name>/fastp_reports/` |
| `--deseq2-output-dir DIR` | DESeq2 output directory | `results/<parent-name>/deseq2/` |
| `--coldata-file FILE` | Sample and group metadata | Required |
| `--deseq2-reference GROUP` | Reference group for DESeq2 comparisons | First group in metadata |
| `--deseq2-treatment GROUP[,GROUP...]` | Limit comparisons to these treatment groups | All non-reference groups |
| `--wt SEQUENCE` | Wild-type peptide sequence used in DESeq2 combined results | Optional |
| `--lfc-threshold N` | Minimum absolute LFC for differential-expression calls | `0` |
| `--threads N` | Worker threads for amplicon extraction | `32` |
| `--minimum-count N` | Minimum total reads per peptide across all samples before writing the count table | `10` |
| `--deseq2-minimum-count N` | Minimum summed reads in reference-group samples for DESeq2 | `30` |
| `--minimum-peptide-length N` | Minimum translated peptide length | `1` |
| `--five-prime-sequence SEQ` | 5-prime flank | Required |
| `--three-prime-sequence SEQ` | 3-prime flank | Required |

Run `pixi run analyze --help` for the complete option list.



## 6. Run individual stages

These tasks are useful when you want to run or repeat a single stage. Run them in
pipeline order, using the previous stage's output as the next stage's input.

```bash
pixi run merge --input-dir data/example/FASTQ

pixi run trim -i results/example/FASTQ_merged \
  -5 GGAGGAACC \
  -3 GTCGACCTG

pixi run count -i results/example/FASTA_trimmed

pixi run deseq2 \
  --count-file results/example/counts/peptide_read_counts.txt \
  --coldata-file data/example/coldata.tsv \
  --reference Control \
  --treatment Treated \
  --wt RGGRLCYCRRRFCVCVGR
```

## Troubleshooting installation

If Pixi is interrupted while installing or got stuck, rerun `pixi install`.

```bash
# First remove the generated workspace environment
rm -rf .pixi
rm -f pixi.lock

# And Then: On a network-backed cache, point Pixi to a local cache to reduce filesystem I/O:
export PIXI_CACHE_DIR="/tmp/pixi-cache-${USER}"
export PIXI_NO_PROGRESS=1

# and recreate it:
pixi install
```
