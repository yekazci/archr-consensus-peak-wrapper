#!/usr/bin/env bash
# This line tells the operating system to run this script using bash,
# found wherever bash lives on this system (portable across machines).

set -Eeuo pipefail
# set -E  : cause the ERR trap to be inherited by functions, command
#           substitutions, and subshells. Without -E, a failure inside
#           a function or $(...) subshell does not fire the ERR trap —
#           the error propagates silently. -E closes this gap.
# set -e  : exit immediately if any command returns a non-zero exit code.
#           This is what makes "abort the whole script if any run fails"
#           happen automatically — no extra logic needed in the run loop.
# set -u  : treat unset variables as errors and exit.
#           Without this, a typo in a variable name silently expands to empty string.
# set -o pipefail : if any command in a pipe fails, the whole pipe fails.
#           Without this, "failing_command | tee output.txt" reports success
#           because tee succeeded even though the upstream command did not.
# Together these four settings make bash behave safely by default.

trap 'echo "ERROR: command \"${BASH_COMMAND}\" failed at line ${LINENO} with exit code $?" >&2' ERR
# We register a trap that runs automatically whenever any command exits
# with a non-zero status. Because we use set -E, this trap fires inside
# functions and subshells as well as at the top level — no failure goes
# unreported regardless of where it occurs in the script, including inside
# the per-subgroup run loop below.
# trap             : a bash built-in that registers a handler for a signal or condition.
# ERR              : the condition — fires whenever a command exits non-zero.
# ${BASH_COMMAND}  : expands to the exact command string that triggered the ERR signal.
# ${LINENO}        : line number in the script where the failure occurred.
# $?               : exit code of the command that just failed.
# >&2              : write to stderr so it appears in error logs.

# ══════════════════════════════════════════════════════════════════════════════
# SCRIPT : run_consensus_peaks.sh
# PURPOSE: thin wrapper around createIterativeOverlapPeakSet.R — sets the conda
#          R library path in an isolated way (via R_LIBS_USER exported only for
#          the Rscript call, not .libPaths() inside the R script) and runs the
#          iterative overlap peak merging procedure. The R script itself is
#          NEVER modified by this wrapper.
#
#          If the metadata file has exactly 2 columns (Sample, Group), this
#          wrapper performs a single run — identical to its original behavior.
#
#          If the metadata file has a 3rd column literally named "Subgroups"
#          (case-sensitive, matching the README's case-sensitivity convention
#          for "Group"), this wrapper instead performs FOUR separate runs of
#          the unmodified R script:
#            1. "all_groups" — every sample, using the Sample+Group columns.
#            2..4. one run per distinct value found in the Subgroups column,
#               using only that subset's rows (Sample+Group columns only).
#          Each run gets its own output subdirectory under ${out_dir}, and its
#          own derived 2-column metadata file is kept on disk inside that
#          subdirectory as a provenance record of exactly what was fed to R.
#
# INPUTS :
#   - metadata TSV (2 or 3 columns) : ${metadata}                 (-m)
#   - MACS2 summit files             : ${summits_dir}/<sample>${suffix_bed}  (-d / -x)
#   - hg38 blacklist BED             : ${blacklist_file}           (-b)
#
# OUTPUTS:
#   - no Subgroups column  : per-group consensus BED/RDS and All_Samples BED/RDS
#                             directly under ${out_dir}.
#   - Subgroups column     : ${out_dir}/all_groups/...  and
#                             ${out_dir}/<subgroup_value>/...  for each distinct
#                             value, each containing the same per-group and
#                             All_Samples outputs plus its derived metadata file.
#
# TOOLS  :
#   - Rscript (conda env: conda_based_r45_main)
#   - createIterativeOverlapPeakSet.R (Granja & Corces, Corces & Granja et al. Science 2018)
#
# USAGE  :
#   bash run_consensus_peaks.sh
#     # runs with all defaults from the configuration block below.
#
#   bash run_consensus_peaks.sh -m other_metadata.txt -o other_output_dir
#     # overrides only metadata and out_dir; every other flag keeps its default.
#     # if other_metadata.txt has a 3rd "Subgroups" column, this triggers the
#     # 4-run mode automatically — no separate flag needed.
#
# FLAGS  :
#   -l <path>    libs_path_R       — conda R library path (R_LIBS_USER).
#   -r <path>    rscript_bin       — full path to the Rscript binary to use.
#   -a <path>    archr_script      — path to createIterativeOverlapPeakSet.R.
#   -m <path>    metadata          — path to the metadata TSV file (2 or 3 cols).
#   -d <path>    summits_dir       — directory containing MACS2 summit BED files.
#   -o <path>    out_dir           — output directory for this run.
#   -x <string>  suffix_bed        — summit filename suffix (e.g. "_summits.bed").
#   -b <path>    blacklist_file    — uncompressed blacklist BED file.
#   -g <string>  genome_version    — BSgenome short name (e.g. "hg38").
#   -c <number>  spm_cut_off       — score-per-million cutoff.
#   -n <string>  num_sample_rule   — sample support rule, e.g. "ceiling(n/2)".
#   -e <integer> extendbp          — bp to extend on each side of the summit.
#
# NOTES  :
#   - Any flag not supplied keeps its hardcoded default from the configuration
#     block — flags are optional overrides, not required arguments.
#   - An unrecognized flag causes the script to error and exit immediately.
#   - Because of "set -Eeuo pipefail", if any of the (possibly 4) R script
#     runs fails, this wrapper aborts immediately — it does not attempt the
#     remaining runs.
# ══════════════════════════════════════════════════════════════════════════════

# ── CONFIGURATION (DEFAULTS) ──────────────────────────────────────────────────
# All paths and parameters are declared here as defaults. Each one may be
# overridden by its corresponding getopts flag, parsed further below.
# To change a default permanently, edit this block. To override for a single
# run, pass the matching -<letter> flag instead.

libs_path_R="/path/to/R/library"
# Path to the conda-managed R library directory. Exported as R_LIBS_USER only
# for each Rscript call below, so the library path is isolated to this script's
# own invocation and does not leak into the parent shell or any other process.

rscript_bin="/path/to/conda/env/bin/Rscript"
# Full absolute path to the Rscript binary inside the target conda environment.
# Never called by bare name "Rscript" — always the full path, per lab convention.

archr_script="createIterativeOverlapPeakSet.R"
# Path to the consensus peak merging R script itself (Granja & Corces).
# This wrapper never edits or regenerates this file — it is only ever called.

metadata="example_metadata_with_subgroups.txt"
# Path to the metadata TSV file. Either 2 columns (Sample, Group) for a single
# run, or 3 columns (Sample, Group, Subgroups) to trigger the 4-run mode.

summits_dir="/path/to/macs2_summits/"
# Directory containing the MACS2 _summits.bed files for all samples. Must end in "/".

out_dir="consensus_peaks_output"
# Output directory. In single-run mode, outputs land directly here. In 4-run
# mode, this becomes the parent directory containing all_groups/ and one
# subdirectory per distinct Subgroups value.

suffix_bed="_summits.bed"
# Filename suffix of the MACS2 summit files. Combined with sample prefixes from
# the metadata file to build each full input path.

blacklist_file="/path/to/hg38-blacklist.v2.bed"
# Path to the uncompressed hg38 blacklist BED file (Boyle Lab v2). Verified
# uncompressed ASCII text — the R script does not decompress this itself.

genome_version="hg38"
# BSgenome short name. Must match an installed BSgenome package
# (BSgenome.Hsapiens.UCSC.hg38) in the libs_path_R library path above.

spm_cut_off=5
# Score-per-million cutoff for peak significance filtering (edgeR::cpm-based).
# Recommended range 2–5; higher values are more stringent.

num_sample_rule="ceiling(n/2)"
# Selection rule string, evaluated inside the R script as an R expression with
# n = number of replicates in that group. ceiling(n/2) requires at least half
# of the replicates (rounded up) to support a peak — proportional, matched
# stringency across groups with different replicate counts.

extendbp=250
# Number of base pairs to extend on each side of every summit. 250 -> 501 bp
# fixed-width peaks.

# ── END CONFIGURATION (DEFAULTS) ──────────────────────────────────────────────

# ── ARGUMENT PARSING (getopts) ────────────────────────────────────────────────
# We parse command-line flags using getopts, the POSIX-standard bash builtin
# for short-flag option parsing. Each flag below overrides its matching default
# from the configuration block above. Any flag the user does not supply leaves
# the default untouched, since the variable was already assigned above.

while getopts ":l:r:a:m:d:o:x:b:g:c:n:e:" opt; do
  # getopts : bash builtin that parses one option per call from the script's
  #           own positional parameters ($1, $2, ...).
  # ":l:r:a:m:d:o:x:b:g:c:n:e:" : the option-string. Each letter is one valid
  #           flag. A colon immediately AFTER a letter means that flag requires
  #           a value (e.g. "-m file.txt"), which getopts stores in ${OPTARG}.
  # leading ":" (before the first letter) : switches getopts into "silent error
  #           mode" — on an unrecognized flag or a flag missing its required
  #           value, getopts does NOT print its own message; instead it sets
  #           opt to "?" (unknown flag) or ":" (missing value) so we can handle
  #           both cases explicitly below with our own clear error message.
  # opt     : the matched option letter for this iteration, without the dash.

  case "${opt}" in
    l) libs_path_R="${OPTARG}" ;;
       # -l : override the conda R library path.
    r) rscript_bin="${OPTARG}" ;;
       # -r : override the path to the Rscript binary.
    a) archr_script="${OPTARG}" ;;
       # -a : override the path to createIterativeOverlapPeakSet.R.
    m) metadata="${OPTARG}" ;;
       # -m : override the path to the metadata TSV file.
    d) summits_dir="${OPTARG}" ;;
       # -d : override the directory containing MACS2 summit BED files.
    o) out_dir="${OPTARG}" ;;
       # -o : override the output directory.
    x) suffix_bed="${OPTARG}" ;;
       # -x : override the summit filename suffix.
    b) blacklist_file="${OPTARG}" ;;
       # -b : override the blacklist BED file path.
    g) genome_version="${OPTARG}" ;;
       # -g : override the BSgenome short name.
    c) spm_cut_off="${OPTARG}" ;;
       # -c : override the score-per-million cutoff.
    n) num_sample_rule="${OPTARG}" ;;
       # -n : override the sample support rule expression.
    e) extendbp="${OPTARG}" ;;
       # -e : override the summit extension size in bp.
    \?)
      # \? : matched when getopts encounters a flag not listed in the option
      #      string above — i.e. a typo or an unsupported flag letter.
      echo "ERROR: unrecognized flag: -${OPTARG}" >&2
      # ${OPTARG} : in this specific error case, getopts stores the offending
      #             flag letter itself here (not a value), so this names it.
      exit 1
      # We exit immediately on any unrecognized flag — strict by design, so a
      # typo in a flag name is caught here rather than silently using defaults.
      ;;
    :)
      # : : matched when a flag that requires a value (every flag here does,
      #     since every letter above is followed by a colon) was given with
      #     no value following it — e.g. "-m" with nothing after it.
      echo "ERROR: flag -${OPTARG} requires a value but none was given." >&2
      exit 1
      ;;
  esac
done
# done : closes the while loop. After this point, all flags supplied by the
# user have overridden their matching defaults; everything else still holds
# its hardcoded default value from the configuration block above.

shift $((OPTIND - 1))
# OPTIND : maintained internally by getopts — the index of the next unparsed
#          positional parameter after the loop finishes.
# shift $((OPTIND - 1)) : removes all parsed flags (and their values) from the
#          script's positional parameters, leaving only any unflagged trailing
#          arguments. Not strictly required here since this script takes no
#          positional arguments, but included as standard practice so a stray
#          trailing argument is not silently swallowed elsewhere.

# ── END ARGUMENT PARSING ──────────────────────────────────────────────────────

# ── HELPER FUNCTIONS ──────────────────────────────────────────────────────────

log_progress() {
  # function contract ──────────────────────────────────────────────────────────
  #   name    : log_progress
  #   purpose : print a timestamped progress message to stdout.
  #   param 1 : message — string — the message to print.
  #   returns : nothing. Side effect: prints one line to stdout.
  # ────────────────────────────────────────────────────────────────────────────

  local message="${1}"
  # local: declares this variable as local to the function, not visible outside it.
  # ${1}: the first argument passed to the function.

  echo "[$(date '+%Y-%m-%d %H:%M:%S')] ${message}"
  # date '+%Y-%m-%d %H:%M:%S' prints the current date and time in a readable format.
}

verify_inputs() {
  # function contract ──────────────────────────────────────────────────────────
  #   name    : verify_inputs
  #   purpose : confirm every shared input path/file/binary required by every
  #             run exists before any R script is invoked. Catches a missing
  #             path here, on the login node, rather than deep inside R.
  #   params  : none — reads the shared configuration variables directly.
  #   returns : nothing on success. Exits the script on failure.
  # ────────────────────────────────────────────────────────────────────────────

  if [[ ! -f "${archr_script}" ]]; then
    # -f : true if the path exists and is a regular file.
    echo "ERROR: R script not found: ${archr_script}" >&2
    exit 1
  fi

  if [[ ! -f "${metadata}" ]]; then
    echo "ERROR: metadata file not found: ${metadata}" >&2
    exit 1
  fi

  if [[ ! -d "${summits_dir}" ]]; then
    # -d : true if the path exists and is a directory.
    echo "ERROR: summits directory not found: ${summits_dir}" >&2
    exit 1
  fi

  if [[ ! -f "${blacklist_file}" ]]; then
    echo "ERROR: blacklist file not found: ${blacklist_file}" >&2
    exit 1
  fi

  if [[ ! -x "${rscript_bin}" ]]; then
    # -x : true if the path exists and is executable.
    echo "ERROR: Rscript binary not found or not executable: ${rscript_bin}" >&2
    exit 1
  fi

  log_progress "OK: all shared inputs verified."
}

run_one_consensus() {
  # function contract ──────────────────────────────────────────────────────────
  #   name    : run_one_consensus
  #   purpose : run the UNMODIFIED createIterativeOverlapPeakSet.R once, given
  #             a specific metadata file and output directory. Creates the
  #             output directory, exports R_LIBS_USER only for this one call,
  #             runs R, then verifies the expected All_Samples outputs exist
  #             and are non-empty.
  #   param 1 : run_metadata — string — path to the 2-column metadata file
  #             (Sample, Group) for this specific run.
  #   param 2 : run_out_dir  — string — output directory for this specific run.
  #   returns : nothing on success. Exits the whole script on any failure,
  #             because set -Eeuo pipefail propagates any non-zero exit code
  #             out of this function and out of the script.
  # ────────────────────────────────────────────────────────────────────────────

  local run_metadata="${1}"
  # local: scopes this variable to the function only, avoiding collision with
  # the outer "metadata" variable when this function is called in a loop.

  local run_out_dir="${2}"
  # local: scopes this variable to the function only, avoiding collision with
  # the outer "out_dir" variable when this function is called in a loop.

  mkdir -p "${run_out_dir}"
  # mkdir -p : create the directory and any missing parent directories;
  # does not fail if the directory already exists.

  log_progress "STEP STARTED: running ${archr_script} for ${run_metadata} -> ${run_out_dir}."

  R_LIBS_USER="${libs_path_R}" \
  "${rscript_bin}" \
  "${archr_script}" \
    --metadata "${run_metadata}" \
    --macs2dir "${summits_dir}" \
    --outdir "${run_out_dir}" \
    --suffix "${suffix_bed}" \
    --blacklist "${blacklist_file}" \
    --genome "${genome_version}" \
    --spm "${spm_cut_off}" \
    --rule "${num_sample_rule}" \
    --extend "${extendbp}"
  # R_LIBS_USER="${libs_path_R}" : prefixing the command with a variable assignment
  #   exports it into the environment of this one command only — isolated, with
  #   no "export" statement leaking it into the rest of this shell or into any
  #   other iteration of the run loop below.
  # "${rscript_bin}"  : full absolute path to Rscript inside the target conda env.
  # "${archr_script}" : the unmodified R script, passed as its first positional argument.
  # --metadata, --outdir : vary per call — everything else is shared across all runs.

  log_progress "STEP COMPLETE: R script finished for ${run_metadata}."

  local merged_bed="${run_out_dir}/All_Samples.fwp.filter.non_overlapping.bed"
  # Path to the final cross-group merged peak set BED file written by the R script.

  local merged_rds="${run_out_dir}/All_Samples.fwp.filter.non_overlapping.rds"
  # Path to the final cross-group merged peak set RDS file written by the R script.

  if [[ ! -f "${merged_bed}" ]]; then
    echo "ERROR: expected merged BED file not found: ${merged_bed}" >&2
    exit 1
  fi

  if [[ ! -s "${merged_bed}" ]]; then
    # -s : true if the file exists AND has size greater than zero.
    echo "ERROR: merged BED file exists but is empty: ${merged_bed}" >&2
    exit 1
  fi

  if [[ ! -f "${merged_rds}" ]]; then
    echo "ERROR: expected merged RDS file not found: ${merged_rds}" >&2
    exit 1
  fi

  local n_peaks
  # local: declared separately from assignment below, since the assignment
  # uses a command substitution and "local var=$(...)" can mask a non-zero
  # exit code from the substitution under some bash versions — declaring
  # first, then assigning, avoids that ambiguity.

  n_peaks=$(wc -l < "${merged_bed}")
  # wc -l : counts the number of lines in the BED file, i.e. the number of peaks.
  # The < redirect feeds the file to wc without printing the filename in the output.

  log_progress "OK: merged peak set verified — ${merged_bed} (${n_peaks} peaks)."
}

# ── END HELPER FUNCTIONS ──────────────────────────────────────────────────────

log_progress "SCRIPT STARTED: run_consensus_peaks.sh."

log_progress "Effective shared configuration for this invocation:"
# We print every effective shared value (default or overridden) so a re-entrant
# reader can see exactly what ran without having to diff flags against
# the configuration block by hand. Per-run metadata/outdir are logged later,
# since in 4-run mode there are multiple distinct values for those two.

cat <<EOF
  libs_path_R      = ${libs_path_R}
  rscript_bin      = ${rscript_bin}
  archr_script     = ${archr_script}
  metadata         = ${metadata}
  summits_dir      = ${summits_dir}
  out_dir          = ${out_dir}
  suffix_bed       = ${suffix_bed}
  blacklist_file   = ${blacklist_file}
  genome_version   = ${genome_version}
  spm_cut_off      = ${spm_cut_off}
  num_sample_rule  = ${num_sample_rule}
  extendbp         = ${extendbp}
EOF
# cat <<EOF ... EOF : a here-document — prints the enclosed block verbatim,
# with ${variable} expansions resolved, so the user sees the actual values used.

verify_inputs
# Confirms every shared path/file/binary exists before we attempt to read the
# metadata header or run anything — fails loudly here if something is missing.

# ── BLOCK 1: detect whether the metadata file has a Subgroups column ─────────
# We read only the header line and count fields, then check whether the 3rd
# field is literally "Subgroups" (case-sensitive, matching the README's own
# case-sensitivity convention for the "Group" column name).

header_line=$(head -n 1 "${metadata}")
# head -n 1 : reads only the first line of the metadata file (the header row).
# $(...) : captures that line into the variable header_line.

n_columns=$(awk -F'\t' '{print NF; exit}' "${metadata}")
# awk -F'\t' : sets the field separator to a literal tab, matching the
#              metadata file's tab-delimited format.
# '{print NF; exit}' : NF is the number of fields on the current line; we
#              print it and exit immediately after the first line, since we
#              only need the column count, not to process the whole file.

third_column_name=""
# Initialise as empty; only populated below if a 3rd column actually exists.

if [[ "${n_columns}" -ge 3 ]]; then
  # -ge : numeric "greater than or equal to" test — we only attempt to read a
  # 3rd column name if the header actually has at least 3 fields.

  third_column_name=$(awk -F'\t' '{print $3; exit}' "${metadata}")
  # awk -F'\t' '{print $3; exit}' : prints the 3rd tab-delimited field of the
  #              first line only (the header), then exits.
fi

has_subgroups="false"
# Boolean-style flag, as a string, used below to branch between single-run
# mode and 4-run mode.

if [[ "${third_column_name}" == "Subgroups" ]]; then
  # == : exact string comparison — case-sensitive by default in bash, so this
  # naturally enforces the literal "Subgroups" match requirement with no
  # extra case-folding logic needed.

  has_subgroups="true"
fi

log_progress "Header inspected: ${n_columns} column(s) detected; 3rd column name = '${third_column_name}'; Subgroups mode = ${has_subgroups}."

# ── END BLOCK 1 ────────────────────────────────────────────────────────────────

if [[ "${has_subgroups}" == "false" ]]; then
  # ── SINGLE-RUN MODE (no Subgroups column) ───────────────────────────────────
  # This branch reproduces the wrapper's original behavior exactly: one run,
  # using the metadata file and out_dir exactly as supplied or defaulted.

  log_progress "No Subgroups column detected — running in single-run mode."

  run_one_consensus "${metadata}" "${out_dir}"

else
  # ── FOUR-RUN MODE (Subgroups column present) ────────────────────────────────
  # We derive four 2-column (Sample, Group) metadata files from the master
  # metadata file: one using every row ("all_groups"), and one per distinct
  # value found in the Subgroups column. Each derived file is written into
  # its own output subdirectory as a provenance record, and the unmodified
  # R script is run once per derived file.

  log_progress "Subgroups column detected — running in four-run mode."

  metadata_basename=$(basename "${metadata}")
  # basename : strips the directory path, leaving just the filename, e.g.
  #            "all_groups_metadata.txt" from "/path/to/all_groups_metadata.txt".
  # Used below to build descriptive names for each derived metadata file.

  # ── ALL_GROUPS RUN ────────────────────────────────────────────────────────
  all_groups_dir="${out_dir}/all_groups"
  # Output subdirectory for the run that uses every sample (all subgroups
  # pooled), keyed on the Group column exactly as the single-run mode would.

  mkdir -p "${all_groups_dir}"
  # mkdir -p : create this subdirectory (and out_dir, if missing) up front,
  # so the derived metadata file below has somewhere to be written.

  all_groups_metadata="${all_groups_dir}/${metadata_basename%.txt}_all_groups_metadata.txt"
  # ${metadata_basename%.txt} : strips a trailing ".txt" suffix from the
  #              basename if present, so we do not end up with a filename
  #              like "foo.txt_all_groups_metadata.txt".
  # The result is written inside all_groups_dir, so it is kept on disk as a
  # provenance record alongside that run's actual outputs.

  awk -F'\t' 'BEGIN{OFS="\t"} NR==1{print $1, $2; next} {print $1, $2}' "${metadata}" > "${all_groups_metadata}"
  # awk -F'\t' : read the master metadata as tab-delimited fields.
  # BEGIN{OFS="\t"} : set the OUTPUT field separator to tab as well, so the
  #              derived file is itself a valid tab-delimited 2-column TSV.
  # NR==1{print $1, $2; next} : for the header row only, print just the first
  #              two field VALUES (e.g. "Sample" and "Group" literally, as
  #              found in the master file's own header) and skip to the next
  #              line — this preserves whatever the master file's actual
  #              column-1 header name is, while always treating column 2 as
  #              the Group column regardless of its literal header text.
  # {print $1, $2} : for every other row, print only columns 1 and 2 (sample
  #              prefix and Group label), dropping the 3rd Subgroups column
  #              entirely — every row is included, since this run pools all
  #              subgroups together.
  # > "${all_groups_metadata}" : write the result to the derived file path.

  log_progress "Derived all_groups metadata written: ${all_groups_metadata}."

  run_one_consensus "${all_groups_metadata}" "${all_groups_dir}"

  # ── PER-SUBGROUP RUNS ─────────────────────────────────────────────────────
  subgroup_values=$(awk -F'\t' 'NR>1{print $3}' "${metadata}" | sort -u)
  # awk -F'\t' 'NR>1{print $3}' : for every row except the header (NR>1),
  #              print the 3rd field — the Subgroups value for that sample.
  # sort -u : sorts the list and removes duplicates, leaving exactly one
  #              entry per distinct Subgroups value (e.g. 13h_0h, 13h_2h,
  #              13h_24h), in alphabetical order.
  # subgroup_values : a newline-separated string, one distinct value per line.

  log_progress "Distinct Subgroups values detected:"
  echo "${subgroup_values}"
  # We print the detected values directly so a re-entrant reader can see
  # exactly which subgroup runs are about to be (or were) executed.

  while IFS= read -r subgroup_value; do
    # while IFS= read -r subgroup_value : reads subgroup_values one line at a
    #              time into the variable subgroup_value.
    # IFS= : prevents read from trimming leading/trailing whitespace from
    #              each line, so a subgroup value is taken exactly as written.
    # -r   : treats backslashes literally — subgroup values are read verbatim.

    if [[ -z "${subgroup_value}" ]]; then
      # -z : true if the string is empty. Skips a fully blank line, e.g. a
      # trailing newline artefact from the awk/sort pipeline above.
      continue
      # continue : skip to the next line without attempting a run on an
      # empty subgroup value.
    fi

    subgroup_dir="${out_dir}/${subgroup_value}"
    # Output subdirectory for this specific subgroup's run, e.g.
    # "${out_dir}/13h_0h".

    mkdir -p "${subgroup_dir}"
    # mkdir -p : create this subdirectory before writing its derived
    # metadata file into it.

    subgroup_metadata="${subgroup_dir}/${metadata_basename%.txt}_${subgroup_value}_metadata.txt"
    # Derived metadata file path for this subgroup, kept on disk inside its
    # own run's output subdirectory as a provenance record.

    awk -F'\t' -v target="${subgroup_value}" \
      'BEGIN{OFS="\t"} NR==1{print $1, $2; next} $3==target{print $1, $2}' \
      "${metadata}" > "${subgroup_metadata}"
    # -v target="${subgroup_value}" : passes the current subgroup value into
    #              awk as the variable "target", so the awk script can
    #              compare against it without re-writing the script per value.
    # NR==1{print $1, $2; next} : header row — same handling as the
    #              all_groups derivation above, preserving the master file's
    #              own column-1 header text.
    # $3==target{print $1, $2} : for every data row, only print columns 1
    #              and 2 if this row's Subgroups value (field 3) exactly
    #              matches the current target — i.e. only this subgroup's
    #              samples are included in this derived file.

    log_progress "Derived ${subgroup_value} metadata written: ${subgroup_metadata}."

    run_one_consensus "${subgroup_metadata}" "${subgroup_dir}"

  done <<< "${subgroup_values}"
  # done <<< "${subgroup_values}" : a here-string — feeds the subgroup_values
  #              variable to the while loop's stdin as if it were a file,
  #              without needing a temporary file on disk.

fi

log_progress "SCRIPT COMPLETE: consensus peak generation finished for ${metadata}."

# ── RE-ENTRY STATE SUMMARY ───────────────────────────────────────────────────
# If you are returning to this script after an interruption, read this block.
#
# Single-run mode (no Subgroups column):
#   - one consensus peak set per group in ${out_dir}/<group_name>/
#   - one cross-group merged peak set: ${out_dir}/All_Samples.fwp.filter.non_overlapping.{bed,rds}
#
# Four-run mode (Subgroups column present):
#   - ${out_dir}/all_groups/        — all samples pooled, Group-keyed, plus its
#                                      derived metadata file and All_Samples output.
#   - ${out_dir}/<subgroup_value>/  — one such directory per distinct Subgroups
#                                      value, each with its own derived metadata
#                                      file and All_Samples output.
#
# To reuse this wrapper for a different dataset:
#   - either edit "metadata" and "out_dir" in the configuration block above,
#   - or pass overrides directly, e.g.:
#       bash run_consensus_peaks.sh -m master_metadata.txt -o test_output
#   - all other flags (-l, -r, -a, -d, -x, -b, -g, -c, -n, -e) are shared
#     across every run and do not need to change.
#   - the R script createIterativeOverlapPeakSet.R is never modified by this
#     wrapper, regardless of single-run or four-run mode.
# ─────────────────────────────────────────────────────────────────────────────
