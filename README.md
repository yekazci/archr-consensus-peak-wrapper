# ArchR consensus peak sets

A bash wrapper around `createIterativeOverlapPeakSet.R` from Granja and Corces (Corces, Granja et
al., *Science* 2018). The R script does the merging and is not modified here. The wrapper sets up
its R environment, derives its metadata, calls it once or several times depending on the
experimental design, and keeps a record of what went into each call.

MACS2 produces one peak set per sample, with boundaries that shift slightly between samples.
Counting reads across samples needs a single fixed-width, non-overlapping peak catalogue instead.
That catalogue is what this produces.

## Running it

```bash
bash run_consensus_peaks.sh
```

The script reads its settings from the configuration block at the top of the file. Every setting
can also be given on the command line, where it overrides the default:

```bash
bash run_consensus_peaks.sh -m my_metadata.txt -o my_consensus_peaks
```

Flags are optional. An unrecognised flag, or one missing its value, stops the script immediately.

Four defaults ship as `/path/to/...` placeholders: the R library, the Rscript binary, the summits
directory and the blacklist. The script does not run until these are replaced.

The same call with every flag written out:

```bash
bash run_consensus_peaks.sh \
  -l "/path/to/R/library" \
  -r "/path/to/conda/env/bin/Rscript" \
  -a "createIterativeOverlapPeakSet.R" \
  -m "my_metadata.txt" \
  -d "/path/to/macs2_summits/" \
  -o "my_consensus_peaks" \
  -x "_summits.bed" \
  -b "/path/to/hg38-blacklist.v2.bed" \
  -g "hg38" \
  -c 5 \
  -n "ceiling(n/2)" \
  -e 250
```

## Metadata

The metadata file is tab-delimited with a header row. Its column count decides how many times the R
script runs.

Two columns run it once. The first column is the sample prefix and must match the summit filename
exactly, so `D43` for `D43_summits.bed`. The second must be named `Group`, case-sensitive. Samples
sharing a `Group` value are merged into one consensus set.

```
Sample	Group
D43	13h_0h_control
D19	13h_0h_control
D68	13h_0h_treatment
```

The result is one peak set per group, plus an `All_Samples` set merged across all of them.

A third column named `Subgroups` labels which experiment or timepoint each sample belongs to.

```
Sample	Group	Subgroups
D43	13h_0h_control	13h_0h
D68	13h_0h_treatment	13h_0h
D57	13h_2h_control	13h_2h
```

The wrapper then calls the R script once per distinct `Subgroups` value, and once more across
everything. The file does not need splitting by hand. Each call's derived two-column metadata is
written into that call's own output folder, so the sample and label composition of any peak set
remains readable afterwards.

## Output

Two-column metadata produces one folder per group under `<out_dir>`, next to
`All_Samples.fwp.filter.non_overlapping.{bed,rds}`. Three-column metadata nests that same structure
inside one subdirectory per `Subgroups` value, with an `all_groups/` directory for the call across
everything.

```
<out_dir>/
├── all_groups/
│   ├── <derived>_all_groups_metadata.txt
│   ├── <group_name>/...
│   └── All_Samples.fwp.filter.non_overlapping.{bed,rds}
├── 13h_0h/
└── 13h_24h/
```

`All_Samples.fwp.filter.non_overlapping.bed` is the peak set used downstream.

## What All_Samples contains

The name suggests a union of every group's peaks. It is not one.

Wherever two groups' peaks overlap by even a single base pair, only the higher-scoring peak enters
`All_Samples`. The other remains in its own group's BED and RDS files but is absent from the merged
set. The result is a non-redundant locus catalogue.

Within one call the competition is fair, since all groups were scored on the same basis, CPM over
that call's sample pool. Between calls the scores are not comparable: a score in
`13h_0h/All_Samples.bed` and a score in `13h_2h/All_Samples.bed` were normalised against different
sample pools.

A cross-experiment consensus therefore has to come from `all_groups/All_Samples.bed`, where every
group was scored together in a single call. Combining the per-experiment `All_Samples.bed` files
afterwards produces something different, because each was scored in isolation.

## Flags

| Flag | Variable | Meaning |
|---|---|---|
| `-l <path>` | `libs_path_R` | Conda R library path, exported as `R_LIBS_USER` for this script's Rscript calls only |
| `-r <path>` | `rscript_bin` | Full path to the `Rscript` binary |
| `-a <path>` | `archr_script` | Path to `createIterativeOverlapPeakSet.R` |
| `-m <path>` | `metadata` | Metadata TSV, 2 or 3 columns |
| `-d <path>` | `summits_dir` | Directory of MACS2 `_summits.bed` files, must end in `/` |
| `-o <path>` | `out_dir` | Output directory, or its parent with three-column metadata |
| `-x <string>` | `suffix_bed` | Summit filename suffix, default `_summits.bed` |
| `-b <path>` | `blacklist_file` | Uncompressed blacklist BED |
| `-g <string>` | `genome_version` | BSgenome short name, default `hg38` |
| `-c <number>` | `spm_cut_off` | Score-per-million cutoff, default 5, useful range 2 to 5 |
| `-n <string>` | `num_sample_rule` | Replicate support rule, default `ceiling(n/2)` |
| `-e <integer>` | `extendbp` | Extension each side of the summit, default 250, giving 501 bp peaks |

## Replicate support rule

`-n` takes an R expression, evaluated with `n` set to the number of replicates in a group. It sets
how many replicates must call a peak for it to survive into that group's consensus set.

| Rule | n=2 | n=3 | n=4 |
|---|---|---|---|
| `"2"` | 2 (100 %) | 2 (67 %) | 2 (50 %) |
| `"ceiling(n/2)"` | 1 (50 %) | 2 (67 %) | 2 (50 %) |
| `"(n+1)/2"` | 2 (100 %) | 2 (67 %) | 3 (75 %) |

A fixed count such as `"2"` becomes stricter as a group gets smaller, which matters when one group
has four replicates and another has two. `ceiling(n/2)` holds the proportion near half in both
cases, and is the default. Expressions containing spaces need quoting.

## Requirements

R 4.x in the library path given by `-l`, with `optparse`, `dplyr`, `yaml`, `rtracklayer`,
`Biostrings`, `SummarizedExperiment`, `GenomeInfoDb`, `GenomicRanges` above 1.44.0, `readr`,
`edgeR`, `BSgenome`, and the BSgenome package matching the `-g` value.

MACS2 summit files, one per sample, from a run with `--call-summits`.

An uncompressed blacklist BED for the genome in use. The [Boyle Lab
blacklists](https://github.com/Boyle-Lab/Blacklist) are distributed gzipped and the R script does
not decompress them.

## Failures

`there is no package called '...'` means the package is absent from the library that `-l` points
at, which is not necessarily the library an interactive R session uses.

A long pause at `Creating merged peak sets in output directory...` is usually normal. That step
computes CPM scores and resolves overlaps across all groups at once, which takes minutes on
genome-scale input.

Any failure stops the whole script, by design: `set -Eeuo pipefail` with an ERR trap. Calls that
completed keep their output, and the error names the failing command and line number.

Two runs can be compared directly:

```bash
diff -q run_a/All_Samples.fwp.filter.non_overlapping.bed \
        run_b/All_Samples.fwp.filter.non_overlapping.bed
```

No output and exit code 0 means the two sets are identical.
