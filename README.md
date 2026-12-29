# Consensus ATAC-seq peak sets, the ArchR way

MACS2 gives you one peak set per sample, with slightly different boundaries every time. Before you
can count reads across samples you need one fixed-width, non-overlapping catalogue that every
sample is counted against. This wrapper produces that catalogue.

The merging itself is `createIterativeOverlapPeakSet.R` by Granja and Corces (Corces, Granja et al.,
*Science* 2018). That file is third-party and this wrapper never touches it. What the wrapper does
is set up its R environment, build its metadata, run it as many times as your design needs, and
keep a record of what went into each run.

## Quick start

```bash
bash run_consensus_peaks.sh
```

That uses the defaults in the configuration block at the top of the script, which is the block you
edit. Anything there can also be overridden on the command line:

```bash
bash run_consensus_peaks.sh -m my_metadata.txt -o my_consensus_peaks
```

Flags are optional overrides, never required arguments. An unrecognised flag, or one missing its
value, stops the script immediately.

Four of the defaults ship as `/path/to/...` placeholders: the R library, the Rscript
binary, the summits directory and the blacklist. Nothing runs until you replace them.

Spelling every flag out, which is the form worth keeping in a lab notebook:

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

## The metadata file decides how many runs happen

Tab-delimited, header row required. Two columns gives you one run; three gives you several.

**Two columns.** Column 1 is the sample prefix and must match the summit filename exactly, so `D43`
for `D43_summits.bed`. Column 2 must be called `Group`, case-sensitive. Samples sharing a `Group`
value get one consensus set between them.

```
Sample	Group
D43	13h_0h_control
D19	13h_0h_control
D68	13h_0h_treatment
```

The wrapper runs the R script once and you get one peak set per group, plus an `All_Samples` set
merged across all of them.

**Three columns.** Add a `Subgroups` column naming which experiment or timepoint each sample
belongs to.

```
Sample	Group	Subgroups
D43	13h_0h_control	13h_0h
D68	13h_0h_treatment	13h_0h
D57	13h_2h_control	13h_2h
```

Now the wrapper runs the R script once per distinct `Subgroups` value, plus once more over
everything. You do not split the file yourself. Each run's derived two-column metadata is written
into that run's own output folder, so months later you can still see exactly which samples carried
which labels for any given set.

## Output

Single-run mode puts one folder per group under `<out_dir>`, alongside
`All_Samples.fwp.filter.non_overlapping.{bed,rds}`. Multi-run mode wraps that same structure in one
subdirectory per `Subgroups` value, plus an `all_groups/` directory holding the run over everything.

```
<out_dir>/
├── all_groups/
│   ├── <derived>_all_groups_metadata.txt
│   ├── <group_name>/...
│   └── All_Samples.fwp.filter.non_overlapping.{bed,rds}
├── 13h_0h/
└── 13h_24h/
```

`All_Samples.fwp.filter.non_overlapping.bed` is the peak set you take downstream.

## What All_Samples actually contains

Read this before you interpret anything, because the name is misleading in a way that matters.

At any locus where two groups' peaks overlap by even one base pair, **only the higher-scoring peak
survives into `All_Samples`**. The loser is not deleted from the run, it is still in its own group's
BED and RDS files, but it is gone from the merged set. So `All_Samples` is a non-redundant locus
catalogue, not a union.

Three consequences follow, and the third is the one people get wrong.

Within one run, every group's scores were computed on the same basis, CPM over that run's sample
pool, so the competition between them is fair.

Across runs, scores are not comparable at all. A peak's score in `13h_0h/All_Samples.bed` and a
peak's score in `13h_2h/All_Samples.bed` were normalised against different sample pools and cannot
be ranked against each other.

Therefore `all_groups/All_Samples.bed` is the only correct way to get a cross-experiment consensus.
Concatenating or intersecting the per-experiment `All_Samples.bed` files afterwards gives you
something different, because those files were each scored in isolation.

## Flags

| Flag | Variable | Meaning |
|---|---|---|
| `-l <path>` | `libs_path_R` | Conda R library path, exported as `R_LIBS_USER` for this script's Rscript calls only |
| `-r <path>` | `rscript_bin` | Full path to the `Rscript` binary |
| `-a <path>` | `archr_script` | Path to `createIterativeOverlapPeakSet.R` |
| `-m <path>` | `metadata` | Metadata TSV, 2 or 3 columns |
| `-d <path>` | `summits_dir` | Directory of MACS2 `_summits.bed` files, must end in `/` |
| `-o <path>` | `out_dir` | Output directory, or its parent in multi-run mode |
| `-x <string>` | `suffix_bed` | Summit filename suffix, default `_summits.bed` |
| `-b <path>` | `blacklist_file` | Uncompressed blacklist BED |
| `-g <string>` | `genome_version` | BSgenome short name, default `hg38` |
| `-c <number>` | `spm_cut_off` | Score-per-million cutoff, default 5, useful range 2 to 5 |
| `-n <string>` | `num_sample_rule` | Replicate support rule, default `ceiling(n/2)` |
| `-e <integer>` | `extendbp` | Extension each side of the summit, default 250, giving 501 bp peaks |

## The replicate support rule

`-n` is an R expression evaluated with `n` set to the number of replicates in that group. It decides
how many replicates must call a peak for it to survive.

| Rule | n=2 | n=3 | n=4 |
|---|---|---|---|
| `"2"` | 2 (100 %) | 2 (67 %) | 2 (50 %) |
| `"ceiling(n/2)"` | 1 (50 %) | 2 (67 %) | 2 (50 %) |
| `"(n+1)/2"` | 2 (100 %) | 2 (67 %) | 3 (75 %) |

A fixed count like `"2"` changes stringency depending on group size, which is a problem when one
group has four replicates and another has two. `ceiling(n/2)` holds the proportion near half in both
cases, which is why it is the default. Quote the string if it contains spaces.

## What you need installed

R 4.x in the library path you pass to `-l`, with `optparse`, `dplyr`, `yaml`, `rtracklayer`,
`Biostrings`, `SummarizedExperiment`, `GenomeInfoDb`, `GenomicRanges` above 1.44.0, `readr`,
`edgeR`, `BSgenome`, and the BSgenome package matching your `-g` value.

MACS2 summit files, one per sample, from a run with `--call-summits`.

A blacklist BED for your genome, uncompressed. The [Boyle Lab
blacklists](https://github.com/Boyle-Lab/Blacklist) ship gzipped and the R script will not
decompress one for you.

## When something goes wrong

**`there is no package called '...'`** means the package is missing from the library `-l` points at,
not from your session. Install it there specifically.

**It looks stuck at "Creating merged peak sets in output directory..."** It probably is not. That
step computes CPM scores and resolves overlaps across every group at once, which takes minutes on
real genome-scale input. Wait for the next log line before intervening.

**One run fails in multi-run mode** and the whole script stops, by design (`set -Eeuo pipefail` plus
an ERR trap). Runs that finished keep their output; the error names the command and line that
failed.

## Checking a rerun reproduced itself

```bash
diff -q run_a/All_Samples.fwp.filter.non_overlapping.bed \
        run_b/All_Samples.fwp.filter.non_overlapping.bed
```

Silence and exit code 0 means identical.
