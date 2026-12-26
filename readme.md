# fastq-qc

A command-line tool that checks the quality of a FASTQ file, summarises it, filters out low-quality reads, and optionally draws plots.

I built it as a learning project in plain Python. The parsing, validation and statistics are written from scratch, with only `matplotlib` used for plots. Mature tools like FastQC already exist, so this is not a replacement for them. It is a way for me to understand what a QC report actually calculates.

---

## What it does

- Reads plain `.fastq` and compressed `.fastq.gz` files
- Validates every read and stops with a clear message if the file is broken
- Reports read counts, read lengths, N bases, GC content, and quality statistics
- Writes a new FASTQ file containing only the reads that pass a mean-quality threshold
- Saves three plots: quality per position, read length distribution, and GC content per read
- Runs multiple samples reproducibly via a `Snakemake` workflow (Snakefile), automatically discovering `.fastq` and `.fastq.gz` files in `data/`
- Filters paired-end data (two files, R1 and R2): a pair is kept only if both reads pass the threshold, so the two outputs always stay in sync

### Statistics reported

| Statistic | How it is calculated |
|---|---|
| Total reads / bases | Counted from the file |
| N bases | Bases that are `N` (unidentified) |
| Mean quality | Average Phred score over all bases |
| Q20 / Q30 percentage | Share of bases with Phred score at least 20 / 30 |
| GC content (file) | (G + C) divided by identified bases, N excluded |
| GC content (per read) | Same formula for each read, then Minimum, Maximum and Average |
| Read length | Minimum, maximum and average |
| Mean quality per position | Average score at position 1, 2, 3 and so on across all reads |
| Reads passed / removed | A read passes if its mean quality is at least the threshold |

Reads made only of N bases are left out of the per-read GC statistics, because they have no G or C information to measure.

### Validation checks

Each read must pass these, in this order:

1. The header line starts with `@`.
2. The third line starts with `+`.
3. The sequence contains only `A`, `C`, `G`, `T`, `N` (lowercase is accepted).
4. The sequence and quality lines have the same length.

The tool also reports an empty file, and a file whose line count is not a multiple of 4.

## Paired-end mode

Give two files, R1 with `-i` and R2 with `--input2`, to run in paired-end mode:

```bash
python3 program.py -i paired1.fastq --input2 paired2.fastq -o out1.fastq --output2 out2.fastq
```

How it works:

1. Both files are checked with the same format rules as single-end mode.
2. R1 and R2 must have the same number of reads, and the read names must match pair by pair (anything after a `/` is ignored).
3. A pair is kept only if the mean quality of both reads is at least the threshold. If either read fails, the pair is removed from both output files, so the two outputs always stay in sync.
4. The tool prints the number of pairs checked, kept and dropped.

If a check fails, the tool stops and says which file or which problem it found.

Paired-end mode does not yet report full statistics or save plots. Use single-end mode on each file if you need those.

---

## Installation

Developed and tested with Python 3.14.

```bash
git clone https://github.com/prasiddhi5725-cpu/fastq-qc.git
cd fastq-qc
python3 -m venv venv
source venv/bin/activate
python -m pip install -r requirements.txt
```

`matplotlib` is needed for plots, and `pytest` for the tests. The core analysis uses only the Python standard library.
`snakemake` is needed to run multi-sample workflow (installed in your environment/ `requirements.txt`)

---

## Usage

```bash
python3 program.py -i test.fastq
```

### Options

| Option | Meaning | Default |
|---|---|---|
| `-i`, `--input` | Input FASTQ file (required) | none |
| `-t`, `--threshold` | Minimum mean read quality to keep a read | 20 |
| `-o`, `--output` | File that receives the reads that pass | `filtered.fastq` |
| `--plot` | Save the three plots | off |
| `--verbose` | Print per-read lines, read lengths, and per-position means | off |
| `--input2` | Second FASTQ file (R2). Turns on paired-end mode | none|
| `--output2` | Output file for R2 reads that pass | `filtered2.fastq` |
| `--prefix` | Adds a prefix to the plot file names | empty |

Without `--verbose`, only the summary is printed. This matters on large files, because printing a line for every read is very slow.

## Snakemake workflow

Place input `.fastq` or `.fastq.gz` files inside `data/`. The pipeline finds all samples automatically and writes outputs to `results/`.

```bash
# preview what will run
snakemake -n

# run all samples
snakemake --cores 1

# override the quality threshold (default is 20)
snakemake --cores 1 --config threshold=25
```

### Examples

```bash
# summary only
python3 program.py -i test.fastq

# compressed input works the same way
python3 program.py -i test.fastq.gz

# stricter threshold, custom output file, with plots
python3 program.py -i test.fastq -t 25 -o strict.fastq --plot

# print everything, one line per read
python3 program.py -i test.fastq --verbose

# paired-end: R1 and R2 filtered together
python3 program.py -i paired1.fastq --input2 paired2.fastq -o out1.fastq --output2 out2.fastq
```

### Output files

| File | Created when |
|---|---|
| `filtered.fastq` (or the name given with `-o`) | always |
| `quality_plot.png` | with `--plot` |
| `read_length_plot.png` | with `--plot` |
| `gc_plot.png` | with `--plot` |
| `filtered2.fastq` (or the name given with `--output2`) | paired-end mode |

If a read in the input is invalid, the tool stops, prints which read and why, and warns that the output file is incomplete.

---

## Example

Running on the included `test.fastq` (6 short reads made by hand to test edge cases) gives:

```text
Mean quality of the file: 30.77
GC content is: 50.0 % .
Maximum read length is:  20
Minimum read length is:  10
The average read length is:  18.33
Total number of reads is:  6
Total number of bases is:  110
4  bases were unidentified.
106 bases were identified as nucleotide bases.
Quality threshold:  20
Reads passed:  6
Reads removed:  0
Bases with Q20 or higher:  92.73 %
Bases with Q30 or higher:  70.91 %
Minimum GC content:  0.0
Maximum GC content:  100.0
Average GC content:  50.83
```

Running paired-end mode on included `paired1.fastq` and `paired2.fastq` gives:

```text
Paired-end mode selected.
Both input files have the correct FASTQ format.
Total number of pairs checked: 4
Total number of pairs kept: 2
Total number of pairs dropped: 2
```

---

## Results on real data

I ran the tool on a public sequencing run from NCBI SRA (accession `SRR11180057`, about 435 MB).

```text
Total number of reads:    903,571
Total number of bases:    203,043,831
Mean quality of the file: 36.59
Bases with Q20 or higher: 96.76 %
Bases with Q30 or higher: 95.0 %
GC content:               51.41 %
Read length:              35 to 251 (average 224.71)
Reads passed (Q >= 20):   901,359
Reads removed:            2,212
```

Run time: about 50 seconds for `python3 program.py -i actual.fastq` (435 MB, 903,571 reads), measured with `time` on a laptop, run from the Windows drive through WSL2.

### Plots

Mean quality per position. The quality is high along the whole read and drifts down toward the end, which is the usual pattern for this kind of data.

![Quality per position](example_quality_plot.png)

GC content per read. A single smooth peak around 52 percent.

![GC content per read](example_gc_plot.png)

Read length distribution (log scale). Most reads are 250 to 251 bases long. The rest are spread fairly evenly between 35 and 245, which is typical of reads shortened by trimming.

![Read length distribution](example_read_length_plot.png)

---

## Tests

```bash
pytest
```

The tests cover the small functions: GC counting, GC percentage, quality decoding, per-position means, read validation, and opening `.fastq.gz` files. Expected answers were calculated by hand.

---

## Project layout

```text
.
├── Snakefile         # multi-sample Snakemake workflow
├── program.py        # reading, validation, statistics, report, command line
├── plot.py           # the three plotting functions
├── test_main.py      # pytest tests
├── test.fastq        # small hand-made file for trying the tool
├── requirements.txt
├── .gitignore
└── README.md
```
---

## Limitations

- Assumes Phred+33 quality encoding, which is what current Illumina data uses.
- Written in plain Python, so it is much slower than established tools on large files.
- Paired-end mode filters pairs but does not yet report full statistics or plots. The Snakemake workflow handles single-end files only

## Planned

- Statistics and plots for paired-end mode

---

## Author

Prasiddhi Regmi, BSc Bioinformatics student at Kathmandu University.
