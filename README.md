# ATACAmp

[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)
[![Python](https://img.shields.io/badge/Python-3.7%2B-blue.svg)](https://www.python.org/)

ATACAmp detects co-amplified genomic regions—candidate extrachromosomal DNA
(ecDNA) or homogeneously staining regions (HSRs)—from bulk or single-cell
ATAC-seq data.

## Overview

Oncogenes and regulatory elements can be amplified as ecDNA or reintegrated
into chromosomes as HSRs. Because ecDNA often has highly accessible chromatin,
ATAC-seq can enrich these sequences while reducing interference from ordinary
chromosomal DNA. ATACAmp combines coverage and breakpoint evidence to identify
candidate amplified regions and connects those regions into graphs.

> ATACAmp reports candidate ecDNA/HSR regions. Its output should be interpreted
> with appropriate controls and, where possible, orthogonal validation.

## Contents

- [Requirements](#requirements)
- [Installation](#installation)
- [Input](#input)
- [Usage](#usage)
- [Outputs](#outputs)
- [Repository layout](#repository-layout)
- [Citation](#citation)

## Requirements

- Python 3.7 or later
- A coordinate-sorted BAM file and its index
- A GTF annotation whose chromosome naming convention matches the BAM

Python dependencies are listed in [`requirements.txt`](requirements.txt).

## Installation

```bash
# Clone the repository
git clone https://github.com/chsmiss/ATAC-amp.git
cd ATAC-amp

# Create an isolated environment (recommended)
conda env create -f environment.yml
conda activate atacamp
```

If you already have a Python environment, install with
`python -m pip install -r requirements.txt`. This pins `interval==1.0.0`,
which provides the `interval.Interval` class. Confirm that the command-line
interface is available.

```bash
python AtacAmp.py --help
```

## Input

| Input | Description |
| --- | --- |
| BAM | Coordinate-sorted bulk or single-cell ATAC-seq alignments. Single-cell reads must carry `CB` tags. |
| BAM index | The corresponding `.bai` file. |
| GTF | Gene annotation containing `transcript` records. |
| Breakpoint file | Required only with `--mode 1`; this reuses previously detected discordant breakpoints. |

## Usage

```text
python AtacAmp.py --bam INPUT.bam --gtf ANNOTATION.gtf \
  --type {bulk,sc} --mode {0,1} [options]
```

### Options

| Option | Default | Description |
| --- | ---: | --- |
| `--bam` | required | Coordinate-sorted, indexed input BAM. |
| `--gtf` | required | Gene annotation in GTF format. |
| `--type {bulk,sc}` | required | Library type. |
| `--mode {0,1}` | required | `0`: detect breakpoints from the BAM; `1`: reuse `--discbk`. |
| `--discbk`, `-d` | — | Discordant-breakpoint file; required in mode 1. |
| `--name`, `-n` | BAM basename | Output prefix. |
| `--isize_value`, `-i` | `1000` | Insert-size threshold for discordant read pairs. |
| `--interval_size`, `-s` | `1000` | Window size used for breakpoint-nearby coverage. |
| `--mapq`, `-q` | `0` | Minimum mapping quality for split and discordant read extraction in mode 0. |
| `--threads` | `1` | Worker process count for genome-wide depth. |
| `--blacklist` | — | Optional BED file in the same assembly and chromosome naming as the BAM. A breakpoint pair is excluded if either candidate region overlaps a BED interval. |

### Bulk ATAC-seq example

```bash
python AtacAmp.py \
  --bam /path/to/sample.sorted.bam \
  --gtf /path/to/hg38.annotation.gtf \
  --type bulk \
  --mode 0 \
  --name sample \
  --isize_value 1000 \
  --interval_size 1000 \
  --mapq 20 \
  --threads 12
```

### Single-cell ATAC-seq example

Use the same command with `--type sc`. For Cell Ranger ARC, use the ATAC
alignment BAM (`atac_possorted_bam.bam`) and its index. The report annotates
supporting reads that carry corrected cell barcode (`CB`) tags and logs how
many supporting read names had those tags. A representative report is available
in [`examples/Example_scATAC.result`](examples/Example_scATAC.result).

### Reusing breakpoint calls

```bash
python AtacAmp.py \
  --bam /path/to/sample.sorted.bam \
  --gtf /path/to/hg38.annotation.gtf \
  --type bulk \
  --mode 1 \
  --discbk sample.discordant.disc_bk \
  --name sample_rerun
```

In single-cell mode, reused read names are looked up in the input BAM. Use the
same input sample and read names used to generate the breakpoint file.
The output prefix may include an existing directory.

## Outputs

ATACAmp creates intermediate BAM, breakpoint, interval, and amplicon files in
addition to the final `<name>.result` report. The final report describes linked,
co-amplified regions and their annotations.

Each component reports its segment IDs, supporting alignment count, and the sum
of its segment lengths, followed by the segments and overlapping transcript
annotations. Single-cell reports then list the distinct barcodes with supporting
alignments. If the longest-cycle search exhausts its budget, the report labels
the best cycle found as `approximate max cycle`. Alignment counts and barcodes
measure support in this assay. They cannot establish ecDNA copy number.
Components are written in descending order of supporting alignments. On sparse
ATAC data the genome-wide depth can be very low, so the report may include a
long tail of weakly supported components; rank or filter by the supporting
alignment count rather than treating every listed component as equally credible.

The coverage threshold is the average BAM pileup depth over all reference bases
in the BAM header, including uncovered bases. The log reports the number of
discordant breakpoint pairs and how many failed the support, interval length, or
optional blacklist filters. Both candidate regions must exceed 2 kb and a
breakpoint pair must have at least five supporting alignments. The `.disc_bk`,
`.disc_bk.amplicon`, `.bkline_interval`, and `.bkline_dif_interval` files show
the evidence at each of those stages. The `.split_bk` diagnostic uses 0-based
reference boundaries. Candidate regions are built from discordant read pairs.

`.bkline_dif_interval` normally holds breakpoints that link two distinct
candidate regions. When both ends of a breakpoint merge into the same region (a
single focal, circular amplicon), that region is kept as a self-loop so a lone
amplification is still reported instead of producing an empty graph. An empty
report therefore means that no candidate region survived the filters, not that
all breakpoints stayed within one region. Regions already joined by a
cross-region link are not double-counted through self-loops.

### Example report

![Example ATACAmp result table](docs/images/result_example.png)

### Example co-amplification graph

The graph below shows links among the highest-scoring co-amplified regions in
the COLO320-DM cell line.

![Example co-amplification graph](docs/images/result_figure.png)

### Single-cell expression heterogeneity

![MYC expression heterogeneity in COLO320-DM](docs/images/1684413741222.jpg)

## Repository layout

```text
ATAC-amp/
├── AtacAmp.py            # Command-line entry point
├── atacamp/              # Coverage, breakpoint, and graph modules
├── docs/images/          # README figures
├── examples/             # Example result files
├── tests/                # Automated tests
├── requirements.txt      # Python dependencies
└── LICENSE
```

## Testing

The coverage-window tests can run without native bioinformatics dependencies.
Install the requirements to also run the end-to-end BAM regression tests.

```bash
python -m unittest discover -s tests -v
```

## License

ATACAmp is distributed under the [MIT License](LICENSE).

## Citation

If you use ATACAmp, please cite:

> Cheng, H., Ma, W., Wang, K. et al. ATACAmp: a tool for detecting ecDNA/HSRs
> from bulk and single-cell ATAC-seq data. *BMC Genomics* **24**, 678 (2023).
> <https://doi.org/10.1186/s12864-023-09792-6>
