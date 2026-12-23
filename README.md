# MOPSS 2.0 C5a phage-display library sequencing

Read processing and repertoire analysis for the phage-display selection
experiment in *High-Purity, Programmable Synthesis of Highly Diverse
Mutational Gene Libraries* (Figure 5).

Two libraries built from the same designed oligo pool — one purified with
MOPSS 2.0, one carried forward unpurified — were biopanned against recombinant
mouse C5a for three rounds under identical conditions. This code takes the
sequencing reads and produces every value plotted in Figure 5.

## Requirements

* Python 3.9 or later with NumPy (`pip install -r requirements.txt`)
* PEAR 0.9.11 on `PATH` (`conda install -c bioconda pear=0.9.11`)

## Running it

```bash
./run_all.sh /path/to/fastq
```

The argument is the directory holding the sequencing archives. The script
processes the eight samples and writes the three files listed under Output. On
four cores the whole run takes about twenty minutes.

The scripts also run on their own. `preprocess.py` takes one sample at a time;
`fig5.py` needs the output of all eight.

```bash
python3 src/preprocess.py --sample mouse_M1_3 --raw-dir <dir> --out-dir prep
python3 src/fig5.py --prep-dir prep --out-dir results
```

Both random steps draw from `random.Random(seed)`, so a given seed gives the
same numbers on any platform and with any NumPy version.

## Input

Eight samples: the pre-panning input (`R0`) of each library and the output of
each of the three panning rounds, named `mouse_<library>_<round>`, where the
library is `M1` (unpurified) or `M2` (MOPSS 2.0 purified). Each sample is a
pair of gzipped FASTQ files, `<sample>_R1.clean.fastq.gz` and
`<sample>_R2.clean.fastq.gz`, held in zip archives in the input directory;
`preprocess.py` finds the archive that holds a given sample.

### Amplicon layout

R1, 151 nt, 5' adapters already trimmed:

```
[14 nt UMI, NNNNTNNNNTNNNN][22 nt CTGAAACCTGAGGACACGGCCG][framework … TATCGCTGT][CDR3, 51 nt by design][TGGGGCCAGGGG … reverse primer]
```

The merged amplicon is about 226 bp, so the forward and reverse reads overlap.

## What the code does

`src/preprocess.py`, once per sample:

| Step | Operation | Condition |
|---|---|---|
| 1 | Subsample | 1,000,000 read pairs drawn at random without replacement (`--n`, `--seed`, default 1) |
| 2 | Paired-end merge | PEAR, default settings (p = 0.01, minimum overlap 10, OES, scaled score) |
| 3 | CDR3 excision | both flanking anchors must be found, each allowing `--probe-mismatch` substitutions (default 1), with a reverse-complement retry; the 14-nt UMI must carry its two fixed T positions |
| 4 | Quality filter | minimum Phred 30 at every position of the CDR3 |

It writes `<sample>_qpass_cdr3_nt.csv`, the read count of each distinct CDR3
nucleotide sequence that passed, and `<sample>_stats.csv`, the read count at
every step.

`src/fig5.py`, across all eight samples:

| Step | Operation | Condition |
|---|---|---|
| 5 | Depth normalisation | one draw per sample, without replacement, to a common depth (`--depth`, default the smallest sample), seed 1, no averaging over repeats; depth is equalised on quality-passing rather than on functional reads, because the fraction that remains functional is itself one of the properties under comparison |
| 6 | Functional filter | CDR3 length a multiple of three and free of TAA and TGA; TAG translated as glutamine, because the display host *E. coli* ER2738 carries *supE* (*glnV*) |

It then computes the panels and collects the per-sample statistics.

## Panels

| Panel | Counts | Level | Set |
|---|---|---|---|
| 5b | reads whose CDR3 length differs from the designed 51 nt, frameshifted and in-frame length variants alike | nucleotide | depth-normalised, before the functional filter |
| 5c | distinct sequences, with no detection threshold | nucleotide | functional |
| 5d | Shannon entropy, natural logarithm, so the unit is nats | nucleotide | functional |
| 5e | shared and arm-specific sequences, round 3 only | amino acid | functional |
| 5f | sequences with a rising four-round trajectory | amino acid | functional |

The criteria that define *arm-specific*, *shared* and *rising*, and the reasons
for them, are in the Methods of the paper. Their parameters are the constants
at the top of `src/fig5.py`: `MIN_READS`, `RATIO_T` and `STEP_LOG2`.

## Output

```
results/fig5_values.csv              every plotted value, one row per panel
results/read_processing_summary.csv  read count at every step, all samples
results/per_sample/                  the same, one file per sample
```

`run_all.sh` writes all three. The intermediate per-clone count tables go to
`results/prep/`, which is not tracked. The `results/` files in this repository
are the output of one run, for comparison with your own.

## Data

Sequencing reads: NCBI SRA, BioProject accession PRJNA1580056.

## Licence

MIT (`LICENSE`).
