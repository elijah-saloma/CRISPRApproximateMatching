# Comparing CRISPR-Cas Spacer Extraction Accuracy with Exact and Approximate Matching

This project compares three methods for predicting CRISPR spacer start indices:

- Exact matching with k-mer indexing (`k = 3`).
- Sliding-window Hamming distance at mismatch tolerances from 0% to 90%, in 10% increments.
- A hidden Markov model (HMM) with Viterbi decoding.

Array sequences and reference spacer start indices are reconstructed from the repeats and spacers supplied in the dataset. Predictions are evaluated using precision, recall, Jaccard similarity, and F1 score.

## Project files

Place `main.py` and `algorithms.py` in the same project directory. Place the dataset at:

```text
big_data/supplementary_crispr_array_complete_data.csv
```

The `big_data` directory should be beside `main.py`. Keep the Python module named `algorithms.py` so the imports work.

## Requirements and setup

Use Python 3. Matplotlib is required for generating the plots; the remaining imports are from the Python standard library.

From the project directory, create and activate a virtual environment, then install Matplotlib:

```bash
python3 -m venv .venv
source .venv/bin/activate
python3 -m pip install matplotlib
```

When returning in a new terminal session, activate the environment again:

```bash
source .venv/bin/activate
```

## Quick start

Process the first 500 arrays:

```bash
python3 main.py 500
```

The number selects the first CSV data rows in their existing order. Each row represents one array. All three methods use the same selected rows. If the requested count exceeds the number available, all available arrays are processed.

To test the setup with one array:

```bash
python3 main.py 1
```

To process every array, omit the count:

```bash
python3 main.py
```

## Command-line options

| Argument | Purpose |
| --- | --- |
| `count` | Optional positive integer specifying how many arrays to process. Defaults to all arrays. |
| `--time` | Enable runtime measurements. |
| `--space` | Enable peak Python memory measurements using `tracemalloc`. |
| `--csv PATH` | Read a different CSV file. Relative paths are resolved from the current working directory. |
| `--help` | Show command usage and available options. |

Metrics and plots are produced regardless of the measurement flags. Runtime and memory measurements are disabled unless requested.

### Runtime

```bash
python3 main.py 500 --time
```

Reports average algorithm runtime per array. K-mer timing includes both index construction and exact-match searching. Measurements exclude CSV loading, sequence reconstruction, metric calculation, and plotting.

### Memory

```bash
python3 main.py 500 --space
```

Reports the mean of the per-array peak traced Python memory allocations, in KiB. This measures allocations during the algorithm calls, rather than total process or dataset memory.

### Both measurements

```bash
python3 main.py 500 --time --space
```

For runtime comparisons, run `--time` separately from `--space`: memory tracing adds runtime overhead.

### Different dataset location

```bash
python3 main.py 500 --csv /path/to/supplementary_crispr_array_complete_data.csv
```

## Dataset and CSV format

The dataset comes from the supplementary material of Mitrofanov et al. (2026), *Comprehensive analysis of CRISPR array repeat mutations reveals subtype-specific patterns and links to spacer dynamics*.

To use a different dataset, provide a local CSV file:

```bash
python3 main.py 500 --csv /path/to/my_arrays.csv
```

`--csv` accepts a file path, not a web URL. Download the CSV first if it is provided through a link.

### Required columns

Each CSV data row represents one annotated CRISPR array. Save the file as a UTF-8, comma-separated CSV containing the following column names with the same spelling, capitalization, and spaces. Additional columns are ignored.

| Column | Expected contents |
| --- | --- |
| `accession number` | Sequence accession or an accession-style identifier such as `EXAMPLE001`. |
| `CRISPR array index` | An integer identifying the array, such as `1`. One accession can contain multiple arrays. |
| `Organism` | Organism name or description. |
| `Consensus` | Consensus repeat sequence, written as a continuous DNA string. |
| `List of repeats` | Repeat sequences in array order, separated by whitespace. |
| `List of spacers` | Spacer sequences in array order, separated by whitespace. |
| `Array Orientation` | Orientation metadata, such as `Forward`. The column is read, but its value does not change reconstruction order or reverse-complement the sequence. |

### Example CSV

This example contains three 20-base repeats and two 35-base spacers. It illustrates the input format rather than a biological dataset.

```csv
accession number,CRISPR array index,Organism,Consensus,List of repeats,List of spacers,Array Orientation
EXAMPLE001,1,Example bacterium,GTTTTTGTACTCTCAAGATT,GTTTTTGTACTCTCAAGATT GTTTTTGTACTCTCAAGATT GTTTTTGTACTCTCAAGATT,CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC GGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGG,Forward
```

Use whitespace between sequences in the repeat and spacer fields. Do not use Python-list or JSON-list notation such as `["ACGT", "TGCA"]`. Standard CSV quoting is required when a field itself contains a comma, such as an organism description containing a comma.

### Array structure and input assumptions

- Lists must be in the order needed to reconstruct the array as `repeat -> spacer -> repeat -> spacer -> repeat`.
- Each row must contain one more repeat than spacer. Include the terminal repeat in `List of repeats`.
- Every listed repeat must have the same length as that row's consensus, although its bases may differ. The driver raises an error if these lengths differ.
- The consensus must contain at least three bases because the exact method uses `k = 3`.
- Use nonempty sequence strings and consistent uppercase DNA notation. Character comparisons are literal: the code does not normalize letter case or interpret ambiguous nucleotide codes as wildcards.
- The consensus and repeat sequences must already use compatible orientations. The orientation field does not correct their orientation automatically.

The script reconstructs the sequence from the repeat and spacer lists. Reference spacer start indices are calculated from the lengths of these annotations, and predictions are compared against those reference starts. Coordinates are zero-based positions within the reconstructed array, rather than absolute genome coordinates.

Both repeat and spacer annotations are needed to run the existing evaluation. A raw genomic sequence or FASTA file alone does not supply this CSV structure. The program assumes the alternating array structure described above; it does not check every possible malformed input.

The HMM currently uses a mismatch probability of `0.10` and an expected spacer length of `35.0`, defined inside `hmm_viterbi()` in `algorithms.py`. Spacers can vary in length; `35.0` is the model's expected-length parameter.

## Results and progress

The terminal displays progress every 100 arrays and at the end of each processing stage:

1. K-mer indexing and all ten Hamming tolerances.
2. HMM/Viterbi decoding.

Metric summaries appear after each stage finishes. Each reported metric is the arithmetic mean of that metric across the processed arrays; it is not computed by pooling all predicted indices across arrays. Evaluation requires exact agreement with reference spacer start indices, rather than matching both ends of an extracted spacer.

Algorithm processing ends with:

```text
Finished all methods.
```

The plotting section then saves five PNG files in a `plots` directory beside `main.py`:

| File | Figure |
| --- | --- |
| `hamming_repeat_divergence.png` | Per-array F1 versus repeat divergence at each Hamming tolerance. |
| `kmer_repeat_divergence.png` | Exact-matching F1 versus repeat divergence. |
| `viterbi_repeat_divergence.png` | HMM/Viterbi F1 versus repeat divergence. |
| `tolerance_plot.png` | Hamming precision, recall, and F1 across tolerances, with exact-matching and Viterbi F1 reference lines. |
| `zoomed_tolerance_plot.png` | Tolerances from 10% through 40%, displayed on a 97%–100.1% score axis. |

Figures use the selected arrays from the current run. On KOA, the `Agg` plotting backend saves images without opening a graphical window. Later runs overwrite the same plot filenames. The full tolerance plot displays scores that fall below the zoomed plot's axis range.

## Troubleshooting

- **`Permission denied` when running `./main.py`:** use `python3 main.py 500`, or run `chmod +x main.py` once before using `./main.py 500`.
- **`No module named algorithms`:** ensure `algorithms.py` is beside `main.py` and has that exact filename.
- **`No module named matplotlib`:** activate the virtual environment and run `python3 -m pip install matplotlib`.
- **CSV file not found:** check the `big_data` filename or supply `--csv PATH`.
- **Only `Processing ... arrays` appears:** the script may still be running. If the shell prompt returns without summaries, check that the complete `main.py`, including its processing and plotting sections, was copied.