#Originally written by Jeff Granja and Ryan Corces
# Script authors — Jeff Granja and Ryan Corces from the Corces Lab.

# NOTE: I annotated this script with comments and verified that its code is intact (YEK.).

#From: Corces & Granja et. al. Science 2018
# Original publication where this method was described — Corces & Granja et al., Science 2018.

################################################################################################################

#Load Required Packages
# We load all required packages here before any other code runs.
# suppressPackageStartupMessages() silences the verbose loading messages each package would otherwise print.

#--------------

suppressPackageStartupMessages(library(optparse))
# optparse: provides Unix-style command-line argument parsing so the script can be called with --flags.

suppressPackageStartupMessages(library(dplyr))
# dplyr: provides data frame manipulation functions used throughout (filter, select, etc.).

suppressPackageStartupMessages(library(yaml))
# yaml: provides YAML file reading/writing — loaded as a dependency but not called directly in this script.

suppressPackageStartupMessages(library(rtracklayer))
# rtracklayer: provides import.bed() and export.bed() for reading/writing BED files as GenomicRanges.

suppressPackageStartupMessages(library(Biostrings))
# Biostrings: provides letterFrequency() used to count N bases in peak sequences.

suppressPackageStartupMessages(library(SummarizedExperiment))
# SummarizedExperiment: provides the SummarizedExperiment container that stores peak scores alongside genomic ranges.

suppressPackageStartupMessages(library(GenomeInfoDb))
# GenomeInfoDb: provides keepStandardChromosomes() and seqlevels() for chromosome name management.

suppressPackageStartupMessages(library(GenomicRanges))
# GenomicRanges: the core package for all genomic interval operations (GRanges, findOverlaps, resize, etc.).

suppressPackageStartupMessages(library(readr))
# readr: provides read_tsv() used inside readSummits() for fast tab-delimited file parsing.

suppressPackageStartupMessages(library(edgeR))
# edgeR: provides cpm() (counts per million) used to compute score-per-million normalisation.

suppressPackageStartupMessages(library(BSgenome))
# BSgenome: provides getBSgenome() and getSeq() for loading genome sequence and extracting peak sequences.

options(scipen = 999)
# scipen = 999: suppresses scientific notation in all printed numbers throughout the session.
# Without this, large genomic coordinates would print as e.g. 1.5e+08 instead of 150000000.

################################################################################################################

# Inputs --
# We define the command-line interface using optparse so users can pass parameters without editing the script.

#--------------

## uses optparse package to read in command line arguments
# We build a list of option definitions — one per accepted command-line flag.

option_list <- list(
# option_list: a named list of option objects that together define the full CLI interface.

  make_option(c("--metadata"), action="store", type="character", default=NULL),
  # --metadata: path to the sample metadata TSV file. action="store" means the value is stored as-is.
  # type="character": expects a string. default=NULL: no default — must be supplied by the user.

  make_option(c("--macs2dir"), action="store", type="character", default=NULL),
  # --macs2dir: path to the directory containing MACS2 summit BED files. Required — no default.

  make_option(c("--outdir"), action="store", type="character", default=NULL),
  # --outdir: path to the desired output directory. Required — no default.

  make_option(c("--suffix"), action="store", type="character", default=NULL),
  # --suffix: the filename suffix of the summit files (e.g. "_summits.bed"). Required — no default.

  make_option(c("--blacklist"), action="store", type="character", default=NULL),
  # --blacklist: path to the blacklist BED file for removing anomalous regions. Required — no default.

  make_option(c("--genome"), action="store", type="character", default=NULL),
  # --genome: BSgenome short name (e.g. "hg38" or "mm10"). Required — no default.

  make_option(c("--spm"), action="store", type="double", default=5),
  # --spm: score-per-million cutoff for peak significance filtering. type="double": numeric.
  # default=5: peaks must exceed 5 CPM to be retained unless the user overrides this.

  make_option(c("--rule"), action="store", type="character", default="2"),
  # --rule: R expression (as a string) defining the minimum number of samples that must call a peak.
  # default="2": at least 2 samples must overlap a summit. Can also be e.g. "(n+1)/2" for majority rule.

  make_option(c("--extend"), action="store", type="integer", default=250)
  # --extend: number of base pairs to extend on each side of the summit. type="integer".
  # default=250: produces 501 bp peaks (summit ± 250 bp).
)

opt = parse_args(OptionParser(option_list=option_list))
# parse_args(): reads the actual command-line arguments passed when the script was invoked.
# OptionParser(option_list=option_list): builds the parser from the list defined above.
# opt: a named list where each element corresponds to one --flag and holds the value passed by the user.

if (is.null(opt$metadata) || is.null(opt$macs2dir) || is.null(opt$outdir) || is.null(opt$suffix) || is.null(opt$blacklist) || is.null(opt$genome) || is.null(opt$spm) || is.null(opt$rule)) {
  # We check whether any of the required arguments were left unspecified (still NULL).
  # is.null(): returns TRUE if the value was not supplied and therefore remains at its NULL default.
  # ||: logical OR — if any one of these is NULL, the whole condition is TRUE and we enter the block.

  # print usage information if required inputs are not properly specified
  cat("\n Usage: Rscript /path/to/ArchR_Create_Extended_PeakSet.R \n

      --metadata </path/to/metadata.txt> \n

      --macs2dir </path/to/macs2/dir/with/summit.bed> \n

      --outdir </path/to/output/dir> \n

      --suffix <suffix of MACS2 summit files> (typically \"_summits.bed\") \n

      --blacklist </path/to/blacklist.bed> \n

      --genome <genome name> (from BSGenome, i.e. \"hg38\") \n

      --spm <score per million cutoff> (recommended between 2 and 5 as a starting point), default 5 \n

      --rule <character string denoting the selection rule for peak filtering> \n

      --extend <integer of how many base pairs on either side of the summit to extend the peak>, default 250 \n\n")
  # cat(): prints the usage message to stdout so the user knows what arguments are required and in what format.

  stop("ERROR --- check command line input")
  # stop(): halts execution immediately with an error message if any required argument is missing.
}

write(paste0("\nCreating merged peak sets in output directory ",opt$outdir), stdout())
# write(): prints a progress message confirming the output directory path to standard output.
# paste0(): concatenates the fixed string and the user-supplied outdir path without a separator.
# stdout(): directs the message to standard output (the terminal), not to a file.

metadata <- opt$metadata
# metadata: assigns the metadata file path from the parsed options to a shorter variable name for use below.

macs2_dir <- opt$macs2dir
# macs2_dir: assigns the MACS2 summit directory path to a shorter variable name.

out_dir <- opt$outdir
# out_dir: assigns the output directory path to a shorter variable name.

end <- opt$suffix
# end: assigns the summit file suffix string — used later to construct full file paths per sample.

blacklist_bed <- opt$blacklist
# blacklist_bed: assigns the blacklist BED file path to a shorter variable name.

genome <- opt$genome
# genome: assigns the BSgenome short name string (e.g. "hg38") to a shorter variable name.

spm <- opt$spm
# spm: assigns the score-per-million cutoff numeric value to a shorter variable name.

selectionRules <- opt$rule
# selectionRules: assigns the selection rule string (e.g. "(n+1)/2") to a shorter variable name.

extend <- opt$extend
# extend: assigns the integer extension size (bp on each side of summit) to a shorter variable name.

################################################################################################################

#FUNCTIONS
# We define all custom functions here before they are called in the MAIN block below.

#--------------

extendedPeakSet <- function(df, BSgenome = NULL, blacklist = NULL, extend = 250, scorePerMillion = 2, selectionRules = "(n+1)/2"){
  # extendedPeakSet: the main workhorse function that orchestrates the entire iterative overlap peak merging procedure.
  # param df: data frame with columns "samples", "groups", "summits" — one row per replicate.
  # param BSgenome: BSgenome object or character string identifying the reference genome.
  # param blacklist: GRanges or path to a blacklist BED file; peaks overlapping these regions are removed.
  # param extend: integer; number of bp to extend on each side of each summit.
  # param scorePerMillion: numeric; CPM threshold a peak must exceed to be retained.
  # param selectionRules: character string; R expression evaluated to compute the minimum number of samples required.
  # returns: a list with two elements — groupSE (per-group SummarizedExperiments) and finalGR (merged GRanges).

  #a lot faster than import.bed from rtracklayer
  readSummits <- function(file){
    # readSummits: a nested helper function that reads one MACS2 summit BED file into a GRanges object.
    # Defined inside extendedPeakSet so it is scoped locally and not exposed globally.
    # param file: character scalar — full path to one MACS2 _summits.bed file.
    # returns: a GRanges object with one range per summit and a "score" metadata column.

    df <- suppressMessages(data.frame(readr::read_tsv(file, col_names = c("chr","start","end","name","score"))))
    # readr::read_tsv(): reads the tab-delimited summit BED file faster than read.table().
    # col_names: assigns column names explicitly since BED files have no header row.
    # suppressMessages(): silences readr's column type messages to keep output clean.
    # data.frame(): converts the tibble output of read_tsv to a plain data frame for downstream compatibility.

    df <- df[,c(1,2,3,5)] #do not keep name column it can make the size really large
    # We subset to columns 1 (chr), 2 (start), 3 (end), and 5 (score) — dropping column 4 (name).
    # The name column in MACS2 summit files contains long strings that inflate memory usage unnecessarily.

    return(GenomicRanges::makeGRangesFromDataFrame(df=df,keep.extra.columns = TRUE,starts.in.df.are.0based = TRUE))
    # makeGRangesFromDataFrame(): converts the data frame to a GRanges object using chr/start/end columns.
    # keep.extra.columns = TRUE: retains the score column as a metadata column (mcols) on the GRanges.
    # starts.in.df.are.0based = TRUE: BED format uses 0-based start coordinates; this corrects to 1-based internally.
  }

  #Error-------
  # We validate all required inputs before any computation begins, to fail early with informative errors.

  stopifnot(extend > 0)
  # Ensures the extension size is a positive integer — a value of 0 or negative would produce degenerate peaks.

  stopifnot("samples" %in% colnames(df))
  # Ensures the input data frame has a "samples" column — required to name the score matrix columns.

  stopifnot("groups" %in% colnames(df))
  # Ensures the input data frame has a "groups" column — required to iterate over cell type groups.

  stopifnot("summits" %in% colnames(df))
  # Ensures the input data frame has a "summits" column containing file paths — required by readSummits().

  stopifnot(!is.null(BSgenome))
  # Ensures a BSgenome was provided — required for chromosome size lookups and N-base filtering.

  # stopifnot(all(apply(df,1,function(x){file.exists(paste0(x[3]))})))
  # This check (file existence for each summit path) is commented out — left as a note for optional re-enabling.

  #--------------

  #Deal with blacklist
  # We handle three possible states of the blacklist argument: NULL (no blacklist), a file path, or an existing GRanges.

  if(is.null(blacklist)){
    # If no blacklist was provided, we create an empty GRanges so downstream subsetByOverlaps() calls still work.

    blacklist <- GRanges()
    # GRanges(): constructs an empty GRanges object — subsetByOverlaps against an empty GRanges removes nothing.
  }else if(is.character(blacklist)){
    # If the blacklist argument is a file path string, we import it as a GRanges.

    blacklist <- rtracklayer::import.bed(blacklist)
    # import.bed(): reads the BED file and returns a GRanges object with one range per blacklisted region.
  }

  stopifnot(inherits(blacklist,"GenomicRanges"))
  # After the conditional block, blacklist must be a GenomicRanges object regardless of input type.
  # inherits(): checks the class of the object — fails if the blacklist is still a non-GRanges type.

  #--------------

  chromSizes <- getChromSizes(BSgenome = BSgenome)
  # getChromSizes(): a custom function defined below that returns a GRanges of chromosome name → length.
  # This is used later to remove peaks that extend past chromosome ends.

  groups <- unique(df$groups)
  # unique(): extracts the distinct group labels from the groups column of the metadata data frame.
  # groups: a character vector of unique cell type / condition names — one iteration of the loop per group.

  groupSEList <- lapply(seq_along(groups), function(i){
    # lapply(): iterates over the integer index of each group and applies the anonymous function.
    # seq_along(groups): generates the integer sequence 1, 2, ..., length(groups).
    # The result is a list of SummarizedExperiment objects, one per group.

    message(groups[i])
    # message(): prints the name of the current group to stderr so the user can track progress.

    df_group = df[which(df$groups==groups[i]),]
    # df$groups==groups[i]: logical vector — TRUE for rows belonging to the current group.
    # which(): converts to integer row indices.
    # df[...]: subsets the metadata data frame to only the rows for this group.
    # df_group: a data frame with one row per replicate in this group.

    #--- 1. read in summit files
    grList <- GenomicRanges::GRangesList(lapply(paste0(df_group$summits),readSummits))
    # paste0(df_group$summits): extracts the summit file paths for this group as a character vector.
    # lapply(..., readSummits): applies readSummits() to each file path, returning a list of GRanges objects.
    # GRangesList(): wraps the list of GRanges into a GRangesList container for downstream operations.
    # grList: one GRanges per replicate in this group, each containing all summits from that sample.

    #--- 2. resize
    #--- 3. within chromsizes
    #--- 4. not in blacklist
    #--- 5. non-overlapping
    #--- 6. score-per-million
    # Steps 2–6 are applied inside the lapply below — one replicate at a time.

    grList <- lapply(seq_along(grList),function(x){
      # lapply(): iterates over each replicate's GRanges within this group.

      extended_summits <- grList[[x]] %>%
        # grList[[x]]: the GRanges for replicate x — all summits from one sample.

        resize(., width = 2 * extend + 1, fix = "center") %>%
        # resize(): extends each summit to a fixed width centered on the summit position.
        # width = 2 * extend + 1: e.g. extend=250 gives 501 bp peaks.
        # fix = "center": the midpoint of the original range (the summit) is kept fixed during resizing.

        subsetByOverlaps(.,chromSizes,type="within") %>%
        # subsetByOverlaps(): retains only peaks that fall entirely within a valid chromosome range.
        # type="within": requires the peak to be fully contained in a chromSizes interval — not just overlapping.
        # This removes "cliffed" peaks that extend past the end of a chromosome.

        subsetByOverlaps(.,blacklist,invert=TRUE) %>%
        # subsetByOverlaps() with invert=TRUE: removes any peak that overlaps a blacklisted region.
        # Blacklisted regions have anomalous signal unrelated to true chromatin accessibility.

        convergeClusterGRanges(., by = "score", decreasing = T)
        # convergeClusterGRanges(): the iterative overlap resolution function defined below.
        # Iteratively selects the highest-scoring summit from each cluster of overlapping peaks,
        # removes it from consideration, and repeats until no overlapping peaks remain.
        # by = "score": ranks peaks by their MACS2 score column.
        # decreasing = T: highest score wins — the top-scoring summit is chosen from each overlapping cluster.

      mcols(extended_summits)$score <- edgeR::cpm(mcols(extended_summits)$score)
      # mcols(): accesses the metadata columns of the GRanges (here the score column).
      # edgeR::cpm(): converts raw MACS2 scores to counts per million (CPM) for cross-sample comparability.
      # The result overwrites the raw score with the normalised CPM value in place.

      return(extended_summits)
      # Returns the filtered, extended, non-overlapping, CPM-normalised GRanges for this replicate.
    })
######## I AM HERE !!!!
    #--- 7. non-overlapping overlaps determined score-per-million
    grNonOverlapping <- GenomicRanges::GRangesList(grList) %>%
      # GRangesList(grList): wraps the per-replicate GRanges list back into a GRangesList.

      unlist %>%
      # unlist(): collapses the GRangesList into a single GRanges containing all peaks from all replicates in this group.

      convergeClusterGRanges(., by = "score", decreasing = T) %>%
      # convergeClusterGRanges(): resolves overlaps across all replicates combined — again keeping highest-scoring summit.
      # This cross-replicate resolution produces the group-level non-overlapping peak universe.

      sortSeqlevels %>%
      # sortSeqlevels(): sorts the chromosome names in standard order (chr1, chr2, ..., chrX, chrY).

      sort
      # sort(): sorts the GRanges by genomic coordinate within each chromosome.

    #--- 8. select those meeting score-per-million threshold
    grNonOverlapping <- grNonOverlapping[which(mcols(grNonOverlapping)$score > scorePerMillion),]
    # mcols(grNonOverlapping)$score: the CPM-normalised score for each peak in the group-level universe.
    # > scorePerMillion: keeps only peaks whose score exceeds the user-supplied SPM threshold.
    # which(): returns the integer indices of peaks passing the filter.
    # grNonOverlapping[...]: subsets to only the peaks meeting the significance threshold.

    #--- 9. get score-per-million for each sample
    scores <- lapply(seq_along(grList), function(x){
      # lapply(): iterates over each replicate to compute per-sample overlap scores against the group peak universe.

      columnOverlaps(query = grNonOverlapping,
                     # query: the group-level non-overlapping peak set — the rows of the score matrix.

                     subject = grList[[x]],
                     # subject: the per-replicate peak set — used to determine which group peaks this replicate supports.

                     colname = "score",
                     # colname: the metadata column in the subject GRanges to pull values from.

                     decreasing = TRUE)
                     # decreasing = TRUE: when multiple subject peaks overlap a query peak, the highest-scoring one is used.
    }) %>% data.frame()
    # data.frame(): converts the list of per-sample score vectors into a data frame — one column per replicate.

    colnames(scores) <- df_group$samples
    # Assigns the sample names from the metadata as column names of the score matrix.

    #--- 10. create summarized experiment
    se <- SummarizedExperiment(assays = SimpleList(scores = as.matrix(scores)), rowRanges = grNonOverlapping)
    # SummarizedExperiment(): constructs a container linking genomic ranges (rowRanges) to a score matrix (assays).
    # assays = SimpleList(scores = as.matrix(scores)): stores the per-sample score matrix as the "scores" assay.
    # as.matrix(): converts the data frame to a numeric matrix required by SummarizedExperiment.
    # rowRanges = grNonOverlapping: links each row of the score matrix to its corresponding genomic interval.

    #free up some memory
    remove(grList,grNonOverlapping)
    # remove(): explicitly deletes the intermediate GRanges objects from the function environment.
    # This frees RAM — important for large experiments with many replicates and millions of peaks.

    #--- 11. apply selection rules
    n = ncol(se)
    # ncol(se): number of columns in the SummarizedExperiment = number of replicates in this group.
    # n: used as the variable in the selectionRules expression (e.g. "(n+1)/2" references n directly).

    minSamples <- eval(parse(text=selectionRules))
    # parse(text=selectionRules): converts the rule string (e.g. "(n+1)/2") into a parseable R expression.
    # eval(): evaluates the expression in the current environment where n is defined.
    # minSamples: the computed minimum number of samples that must support a peak for it to be retained.

    if(n >= minSamples){
      # We only apply the selection rule if the group has at least as many samples as the rule requires.
      # If n < minSamples (e.g. only 1 sample in the group), no peak could ever pass — handled by the else branch.

      message("Applying selection criteria: minimum of ", minSamples," samples with a score-per-million of ", scorePerMillion)
      # Prints the effective selection threshold so the user can confirm the rule was applied as expected.

      keep <- which(rowSums(assay(se) > scorePerMillion) >= minSamples)
      # assay(se): the score matrix — rows are peaks, columns are replicates.
      # assay(se) > scorePerMillion: logical matrix — TRUE where a replicate's score exceeds the SPM threshold.
      # rowSums(...): counts how many replicates exceed the threshold for each peak.
      # >= minSamples: TRUE for peaks where enough replicates support the call.
      # which(): returns integer indices of peaks passing the filter.

      message("Final ", groups[i], " Peak Set ", length(keep))
      # Prints the number of peaks retained for this group after applying the selection rule.

      se <- se[keep,]
      # Subsets the SummarizedExperiment to only the peaks that passed the selection filter.
    }else{
      warning("group with less than min samples required by selectionRules (most likely 1 summit for group)")
      # If the group has fewer samples than the rule requires, we warn but do not filter.
      # This handles edge cases like a group with a single replicate.
    }

    #--- 12. re-normalize score-per-million
    mcols(se)$score <- edgeR::cpm(mcols(se)$score) #Re-scale for final comparison #10^6*mcols(se)$score/sum(mcols(se)$score)
    # edgeR::cpm(): re-normalises the peak scores to CPM after the selection filter has changed the peak set.
    # Re-normalising ensures that scores are comparable across groups in the final merged peak set.
    # The commented-out formula shows an alternative manual CPM calculation that was considered.

    mcols(se)$name <- paste0(groups[i],"_",seq_len(nrow(se))) #add short name
    # paste0(): constructs a short unique identifier for each peak: "GroupName_peakIndex".
    # seq_len(nrow(se)): generates integers 1 through the number of peaks in this group.
    # This name is stored as a metadata column and written to the output BED file.

    return(se)
    # Returns the filtered, normalised SummarizedExperiment for this group.

  }) #END groupSEList lapply
  # End of the lapply over groups — groupSEList is now a list of per-group SummarizedExperiment objects.

  names(groupSEList) <- groups
  # Assigns the group name strings as names of the groupSEList for easy access by group label.

  #Create GRanges List for all Groups
  groupGRlist <- lapply(groupSEList, rowRanges)
  # lapply(groupSEList, rowRanges): extracts the rowRanges (GRanges) from each group's SummarizedExperiment.
  # groupGRlist: a named list of GRanges objects — one per group — containing the group-level peak sets.

  #Get Non Overlapping Peaks for all groups
  message("Now Getting Non Overlapping Peak Set Between Groups...")
  # Progress message indicating the script is now resolving overlaps across all groups combined.

  #there may be some R version-specific errors from this command
  finalGR <- Reduce("c",groupGRlist) %>%
    # Reduce("c", groupGRlist): concatenates all per-group GRanges into a single GRanges using the c() combiner.
    # Reduce() applies c() iteratively across the list: c(group1, c(group2, c(group3, ...))) etc.
    # The comment warns that some R versions may have issues with this Reduce+c pattern on GRanges.

    convergeClusterGRanges(., by = "score", decreasing = T) %>%
    # convergeClusterGRanges(): resolves overlaps across all groups — keeps highest-scoring peak from each cluster.
    # This produces the final non-redundant peak universe spanning all cell types.

    sortSeqlevels %>%
    # sortSeqlevels(): sorts chromosome names in standard genomic order.

    sort
    # sort(): sorts peaks by coordinate within each chromosome.

  message("Determined ", length(finalGR), " Peaks")
  # Prints the total number of peaks in the final merged, non-overlapping peak set across all groups.

  return(list(groupSE = groupSEList, finalGR = finalGR))
  # Returns a named list with two elements:
  # groupSE: per-group SummarizedExperiment objects (used to save per-group BED and RDS files).
  # finalGR: the final merged GRanges across all groups (used to save the all-samples BED and RDS).
}

columnOverlaps <- function(query, subject, colname = "score", decreasing = TRUE){
  # columnOverlaps: for each range in query, finds the best-scoring overlapping range in subject
  # and returns that score. Ranges in query with no overlap get a score of 0.
  # param query: GRanges — the reference peak set (group-level non-overlapping peaks).
  # param subject: GRanges — the per-replicate peak set to overlap against the query.
  # param colname: character scalar — name of the metadata column in subject to pull scores from.
  # param decreasing: logical — if TRUE, the highest score wins when multiple subject peaks overlap one query peak.
  # returns: numeric vector of length equal to length(query) — one score per query peak.

  #First get overlaps
  o <- findOverlaps(query, subject) %>% data.frame()
  # findOverlaps(): finds all pairs of overlapping ranges between query and subject.
  # Returns a Hits object with two columns: queryHits (index in query) and subjectHits (index in subject).
  # data.frame(): converts the Hits object to a plain data frame with columns queryHits and subjectHits.

  #Then append information
  o$col <- mcols(subject)[[colname]][o[,2]]
  # mcols(subject)[[colname]]: extracts the score vector from the subject GRanges metadata.
  # [o[,2]]: indexes it by the subjectHits column — gets the score for each overlapping subject peak.
  # o$col: a new column on the overlaps data frame storing the score of each overlapping subject peak.

  #Order it by the factor to rank
  o <- o[order(o$col, decreasing = decreasing),]
  # order(o$col, decreasing = decreasing): returns row indices that would sort o by score descending.
  # o[...]: reorders the overlaps data frame so the highest-scoring overlap appears first for each query peak.

  #Deduplicate
  o <- o[!duplicated(o$queryHits),]
  # duplicated(o$queryHits): TRUE for all but the first occurrence of each queryHits value.
  # !duplicated(...): keeps only the first (highest-scoring) overlap for each query peak.
  # o[...]: retains one row per query peak — the row with the best subject score.

  #Initialize
  val <- rep(0, length(query))
  # rep(0, length(query)): creates a numeric vector of zeros, one element per query peak.
  # Query peaks with no overlapping subject peak will remain 0 after the fill step below.

  #Fill Values
  val[o[,1]] <- o$col
  # o[,1]: the queryHits column — integer indices of query peaks that had at least one overlap.
  # o$col: the best subject score for each of those query peaks.
  # val[...] <- o$col: fills in the score for overlapping peaks; non-overlapping peaks remain 0.

  return(val)
  # Returns the numeric vector of per-query-peak scores — zero for peaks absent from this replicate.
}

convergeClusterGRanges <- function(gr, by = "score", decreasing = TRUE, verbose = FALSE){
  # convergeClusterGRanges: the core iterative overlap resolution algorithm.
  # Repeatedly calls clusterGRanges() to select the best peak from each cluster of overlapping peaks,
  # removes those selected peaks from the pool, then repeats on the remaining overlapping peaks.
  # Continues until no overlapping peaks remain — hence "converge".
  # param gr: GRanges — input peaks, potentially overlapping.
  # param by: character scalar — metadata column to rank peaks by within each cluster.
  # param decreasing: logical — if TRUE, the highest value wins.
  # param verbose: logical — if TRUE, prints progress messages during iteration.
  # returns: a non-overlapping GRanges containing the best peak from each cluster.

  stopifnot(by %in% colnames(mcols(gr)))
  # Ensures the ranking column (e.g. "score") exists in the metadata of the input GRanges.

  i = 0
  # i: iteration counter — tracks how many rounds of clustering have been performed.

  gr_initial <- gr #initial gr i
  # gr_initial: the working set of peaks that still need to be resolved in this iteration.
  # Starts as the full input GRanges and shrinks each iteration as resolved peaks are removed.

  if(verbose){
    message("Converging", appendLF = FALSE)
    # appendLF = FALSE: appends to the current line rather than starting a new line — used to print dots below.
  }

  while(length(gr_initial) > 0){
    # while loop: continues as long as there are still peaks left to resolve.
    # Each iteration processes one round of clustering on whatever peaks remain.

    if(verbose){
      message(".", appendLF = FALSE)
      # Prints a dot for each iteration when verbose=TRUE — a simple progress indicator.
    }

    i = i + 1
    # Increments the iteration counter.

    gr_clustered <- clusterGRanges(gr = gr_initial, filter = TRUE, by = by, decreasing = decreasing, verbose = verbose) #initial gr i
    # clusterGRanges(): groups overlapping peaks into clusters and selects the best peak from each.
    # filter = TRUE: activates the deduplication step inside clusterGRanges.
    # Returns a non-overlapping GRanges with one representative peak per cluster.

    gr_initial <- subsetByOverlaps(gr_initial ,gr_clustered, invert=TRUE) #blacklist called cluster
    # subsetByOverlaps() with invert=TRUE: removes from gr_initial all peaks that overlap any already-selected peak.
    # This "blacklists" the neighbourhood around each selected summit so remaining peaks can be re-clustered.
    # The comment "blacklist called cluster" refers to this exclusion-by-overlap logic.

    if(i == 1){ #if i=1 then set gr_all to clustered
      gr_all <- gr_clustered
      # On the first iteration, initialise gr_all with the results of the first clustering round.
    }else{
      gr_all <- c(gr_all, gr_clustered)
      # On subsequent iterations, append the newly selected peaks to the growing result set.
    }
  }

  return(gr_all)
  # Returns the final non-overlapping GRanges — the union of all best peaks selected across all iterations.
}

clusterGRanges <- function(gr, filter = TRUE, by = "score", decreasing = TRUE, verbose = TRUE){
  # clusterGRanges: groups overlapping ranges into clusters and optionally selects one representative per cluster.
  # param gr: GRanges — input peaks, may contain overlapping ranges.
  # param filter: logical — if TRUE, deduplicates to one peak per cluster ranked by the "by" column.
  # param by: character scalar — metadata column used to rank peaks within each cluster.
  # param decreasing: logical — if TRUE, the highest value in the "by" column is selected.
  # param verbose: logical — if TRUE, prints messages about cluster sizes and filtering.
  # returns: a GRanges where each cluster is represented by at most one peak (if filter=TRUE).

  #reduce first
  gr <- sort(sortSeqlevels(gr))
  # sortSeqlevels(): sorts chromosome names in standard genomic order.
  # sort(): sorts ranges by coordinate within each chromosome.
  # Both steps are required before reduce() to ensure consistent results.

  r <- GenomicRanges::reduce(gr, min.gapwidth=0L, ignore.strand=TRUE)
  # reduce(): merges all overlapping or adjacent ranges into non-overlapping union intervals (clusters).
  # min.gapwidth=0L: ranges with a gap of 0 bp (i.e. immediately adjacent) are merged.
  # ignore.strand=TRUE: overlaps are detected regardless of strand.
  # r: a GRanges of merged intervals — one interval per cluster of overlapping input peaks.

  o <- findOverlaps(gr,r)
  # findOverlaps(): finds which input peaks (gr) overlap which merged cluster intervals (r).
  # o: a Hits object mapping each input peak to the cluster it belongs to.

  mcols(gr)$cluster <- subjectHits(o)
  # subjectHits(o): the cluster index (row in r) that each input peak overlaps.
  # mcols(gr)$cluster: assigns the cluster membership integer as a new metadata column on each peak.

  if(verbose){
    message(sprintf("found %s overlaps...",length(gr) - max(subjectHits(o))))
    # length(gr) - max(subjectHits(o)): rough count of "extra" peaks that will be removed (total peaks minus cluster count).
    # sprintf(): formats the count into a human-readable message string.
  }

  #filter by
  if(filter){
    # We enter this block only when filter=TRUE — the deduplication step.

    if(any(toupper(colnames(mcols(gr))) %in% toupper(by))){
      # toupper(): converts column names and the "by" string to uppercase for case-insensitive matching.
      # any(...): TRUE if the ranking column exists in the metadata under any capitalisation.

      if(verbose){
        message(sprintf("filtering overlaps by %s...",by))
        # Confirms which column is being used to rank peaks within clusters.
      }

      gr <- gr[order(mcols(gr)[,by], decreasing = decreasing),]
      # order(mcols(gr)[,by], decreasing = decreasing): sorts peaks within each cluster by their score.
      # gr[...]: reorders the GRanges so the best peak in each cluster appears first.

      grn <- gr[!duplicated(mcols(gr)$cluster),]
      # duplicated(mcols(gr)$cluster): TRUE for all but the first (best-scoring) occurrence of each cluster ID.
      # !duplicated(...): logical vector selecting only the first (best) peak from each cluster.
      # grn: a GRanges with exactly one representative peak per cluster.

      gr <- sort(sortSeqlevels(grn))
      # Sorts the deduplicated peak set back into standard genomic coordinate order.

    }else{
      if(verbose){
        message(sprintf("filtering by order..."))
        # The ranking column was not found — falling back to order of appearance in the GRanges.
      }

      gr <- gr[!duplicated(mcols(gr)$cluster),]
      # Without a scoring column, we simply keep the first peak encountered in each cluster.
    }

    mcols(gr)$cluster <- NULL
    # Removes the temporary cluster assignment column — it was only needed internally for deduplication.
  }

  return(gr)
  # Returns the filtered GRanges with one representative peak per cluster.
}

getChromSizes <- function (BSgenome, filter = TRUE) {
  # getChromSizes: retrieves the chromosome name and length information from a BSgenome object.
  # param BSgenome: either a BSgenome object or a character string (e.g. "hg38") to be loaded via getBSgenome().
  # param filter: logical — if TRUE, removes non-standard chromosomes (patches, alternates, mitochondrial).
  # returns: a GRanges object where each range spans one full chromosome from position 1 to its length.

  stopifnot(!is.null(BSgenome))
  # Ensures a genome was provided before attempting any genome-related operations.

  if (inherits(BSgenome, "BSgenome")) {
    # inherits(): checks if BSgenome is already a BSgenome class object.

    BSgenome <- BSgenome
    # If already a BSgenome object, use it as-is — no loading required.
  }
  else if (is.character(BSgenome)) {
    # If a character string was provided (e.g. "hg38"), load the corresponding BSgenome package.

    BSgenome <- BSgenome::getBSgenome(BSgenome, masked = FALSE)
    # getBSgenome(): loads the installed BSgenome package for the specified genome.
    # masked = FALSE: loads the unmasked genome sequence — we want actual bases, not repeat-masked N's.
  }
  else {
    stop("Error cannot validate BSgenome options are a valid BSgenome or character for getBSgenome")
    # stop(): halts with an error if BSgenome is neither a BSgenome object nor a character string.
  }

  grCS <- GRanges(seqlevels(BSgenome), IRanges(1, seqlengths(BSgenome)))
  # seqlevels(BSgenome): chromosome names (e.g. "chr1", "chr2", ...).
  # seqlengths(BSgenome): corresponding chromosome lengths in base pairs.
  # IRanges(1, seqlengths(BSgenome)): creates one interval per chromosome from position 1 to its full length.
  # GRanges(...): combines chromosome names and intervals into a GRanges — one range per chromosome.

  if (filter) {
    grCS <- keepFilteredChromosomes(grCS)
    # keepFilteredChromosomes(): a custom function below that removes non-standard chromosomes.
    # Applied here to ensure downstream operations only consider main chromosomes.
  }

  seqlengths(grCS) <- end(grCS)
  # end(grCS): the end position of each chromosome range — equal to the chromosome length.
  # seqlengths(grCS) <- ...: stores the chromosome lengths in the GRanges seqlengths slot.
  # Required so that downstream operations (e.g. subsetByOverlaps type="within") have length info available.

  return(grCS)
  # Returns a GRanges with one range per standard chromosome, spanning the full chromosome length.
}

keepFilteredChromosomes <- function (x, remove = c("chrM"), underscore = TRUE, standard = TRUE, pruning.mode = "coarse") {
  # keepFilteredChromosomes: filters a GRanges to retain only standard, non-problematic chromosomes.
  # param x: GRanges — the object to filter.
  # param remove: character vector — specific chromosome names to always remove (default: mitochondrial "chrM").
  # param underscore: logical — if TRUE, also remove any chromosome whose name contains an underscore
  #   (e.g. "chr1_random", "chr1_KI270706v1_alt" — these are patches and alternate sequences).
  # param standard: logical — if TRUE, first apply GenomeInfoDb::keepStandardChromosomes() to remove non-canonical chroms.
  # param pruning.mode: character — how to handle ranges on removed chromosomes ("coarse" drops entire seqlevels).
  # returns: the input GRanges with non-standard chromosomes removed.

  if (standard) {
    x <- GenomeInfoDb::keepStandardChromosomes(x, pruning.mode = pruning.mode)
    # keepStandardChromosomes(): removes non-standard sequences (unlocalized, unplaced, alt loci, etc.).
    # pruning.mode = "coarse": removes entire seqlevels (chromosomes) rather than individual ranges.
  }

  seq_names <- seqlevels(x)
  # seqlevels(): returns all chromosome names currently present in the GRanges after standard filtering.

  chr_remove <- c()
  # Initialises an empty vector to collect the indices of chromosomes to remove.

  if (underscore) {
    chr_remove <- c(chr_remove, which(grepl("_", seq_names)))
    # grepl("_", seq_names): TRUE for chromosome names containing an underscore.
    # which(): integer indices of those chromosome names.
    # c(chr_remove, ...): appends these indices to the removal list.
    # Removes alternate contigs and patches (e.g. "chr1_KI270706v1_alt").
  }

  chr_remove <- c(chr_remove, which(seq_names %in% remove))
  # seq_names %in% remove: TRUE for chromosome names explicitly listed in the remove argument (e.g. "chrM").
  # which(): integer indices of those chromosome names.
  # c(...): appends these indices to the removal list.

  if (length(chr_remove) > 0) {
    # If there are any chromosomes to remove, compute the set to keep.

    chr_keep <- seq_names[-chr_remove]
    # seq_names[-chr_remove]: removes the indexed chromosomes from the full list, keeping the rest.
  }
  else {
    chr_keep <- seq_names
    # If nothing needs removing, keep all current chromosome names.
  }

  seqlevels(x, pruning.mode = pruning.mode) <- chr_keep
  # seqlevels(...) <- chr_keep: updates the GRanges to only include the retained chromosomes.
  # pruning.mode = "coarse": also drops all ranges on the removed chromosomes.

  return(x)
  # Returns the GRanges with non-standard chromosomes removed.
}

removeCliffedPeaks <- function(gr, BSgenome) {
  # removeCliffedPeaks: removes peaks that extend past the end of a chromosome.
  # "Cliffed" peaks are those whose end coordinate exceeds the chromosome length —
  # they arise when summits near chromosome ends are extended beyond the boundary.
  # param gr: GRanges — the peak set to filter.
  # param BSgenome: BSgenome object or character string — used to get chromosome sizes.
  # returns: a GRanges with all peaks that extend past chromosome ends removed.

  chromSizes <- getChromSizes(BSgenome = BSgenome)
  # getChromSizes(): retrieves a GRanges of full chromosome intervals for the reference genome.

  return(subsetByOverlaps(gr, chromSizes, type = "within"))
  # subsetByOverlaps() with type="within": retains only peaks that lie entirely within a chromosome interval.
  # Peaks whose end exceeds the chromosome length fail the "within" test and are discarded.
}

removeSpecificChromosome <- function(gr, remove = "chrY"){
  # removeSpecificChromosome: removes all peaks mapping to a specified chromosome.
  # Used here to remove chrY peaks, which are excluded from the standard output.
  # param gr: GRanges — the peak set to filter.
  # param remove: character scalar — the chromosome name to remove (default "chrY").
  # returns: the input GRanges with all ranges on the specified chromosome removed.

  seq_names <- seqlevels(gr)
  # seqlevels(): returns all chromosome names present in the GRanges.

  if(!(remove %in% seq_names)) {
    # Checks whether the chromosome to remove actually exists in the GRanges.

    print(paste0("Warning - ",remove," does not exist in provided GRange"))
    # Prints a warning message if the specified chromosome is not present — useful for sex chromosome handling.

    return(gr)
    # Returns the GRanges unchanged if the chromosome to remove was not found.
  }
  else {
    gr <- gr[which(!(as.vector(seqnames(gr)) == remove))]
    # seqnames(gr): the chromosome name for every range in the GRanges as a Rle vector.
    # as.vector(): converts to a plain character vector for direct comparison.
    # != remove: TRUE for ranges NOT on the chromosome to remove.
    # which(): integer indices of ranges to keep.
    # gr[...]: subsets to only the ranges not on the removed chromosome.

    return(gr)
    # Returns the filtered GRanges with the specified chromosome removed.
  }
}

removeNbasePeaks <- function(gr, BSgenome, percent = 0){
  # removeNbasePeaks: removes peaks that span any region where the reference genome has unknown ("N") bases.
  # N bases indicate gaps or unresolved sequence in the reference assembly — peaks there are unreliable.
  # param gr: GRanges — the peak set to filter.
  # param BSgenome: BSgenome object or character string — used to retrieve genome sequence under each peak.
  # param percent: numeric — maximum allowed fraction of N bases in a peak (default 0 = no N bases allowed).
  # returns: a GRanges with peaks containing more than "percent" N bases removed.

  BSgenome <- BSgenome::getBSgenome(BSgenome, masked = FALSE)
  # getBSgenome(): loads the unmasked BSgenome package for the specified genome.
  # masked = FALSE: loads actual sequence including N characters — required to count them accurately.

  seqs <- getSeq(BSgenome, gr)
  # getSeq(): extracts the DNA sequence under each peak range from the reference genome.
  # Returns a DNAStringSet — one sequence per peak, of length equal to the peak width.

  nuc_freqs <- as.data.frame(letterFrequency(seqs, c("A","C","G","T","N")))
  # letterFrequency(): counts the occurrences of each specified nucleotide in each sequence.
  # c("A","C","G","T","N"): counts all four standard bases plus N (unknown).
  # as.data.frame(): converts the frequency matrix to a data frame with one row per peak and one column per nucleotide.

  return(gr[which(nuc_freqs$N <= percent)])
  # nuc_freqs$N: the count of N bases in each peak's sequence.
  # <= percent: when percent=0, keeps only peaks with zero N bases; higher values allow some Ns.
  # which(): integer indices of peaks passing the N-base filter.
  # gr[...]: subsets the GRanges to only the peaks without disqualifying N content.
}

################################################################################################################

#MAIN
# We now call the functions defined above using the parameters parsed from the command line.

#--------------

# Read Inputs
#--------------

# metadata_df <- readMetadata(metadata)
# This alternative metadata reading function (readMetadata) is commented out — read.table() is used instead.

metadata_df <- read.table(metadata, header = TRUE, row.names = 1, sep = "\t", stringsAsFactors = FALSE)
# read.table(): reads the metadata TSV file into a data frame.
# header = TRUE: the first row is treated as column names.
# row.names = 1: the first column (sample names) is used as row names.
# sep = "\t": tab-delimited format matching the expected metadata file structure.
# stringsAsFactors = FALSE: keeps group labels as character strings rather than factors.

df <- data.frame(samples = rownames(metadata_df), groups = metadata_df$Group,
                 summits = paste0(macs2_dir,rownames(metadata_df),end))
# rownames(metadata_df): the sample name for each row (first column of the metadata file).
# metadata_df$Group: the group label for each sample.
# paste0(macs2_dir, rownames(metadata_df), end): constructs the full file path to each summit BED file.
# data.frame(): assembles the three vectors into a data frame with columns "samples", "groups", "summits".
# This df is the primary input to extendedPeakSet().

blacklist <- import.bed(blacklist_bed)
# import.bed(): reads the blacklist BED file from its path into a GRanges object.
# This GRanges is passed directly to extendedPeakSet() for overlap filtering.

peakCalls <- extendedPeakSet(df = df,
                             # df: the sample metadata data frame constructed above.

                             BSgenome = genome,
                             # BSgenome: the genome short name string (e.g. "hg38") from the command line.

                             selectionRules = selectionRules,
                             # selectionRules: the rule string (e.g. "(n+1)/2") from the command line.

                             blacklist = blacklist,
                             # blacklist: the imported blacklist GRanges.

                             scorePerMillion = spm,
                             # scorePerMillion: the CPM threshold from the command line.

                             extend = extend)
                             # extend: the summit extension size in bp from the command line.
# peakCalls: the returned list containing groupSE (per-group SummarizedExperiments) and finalGR (merged GRanges).

#Save output
message("Filter peaks and saving output...")
# Progress message indicating the script has finished peak calling and is now writing output files.

#Save Bed formatted files with the following suffix
end_bed <- ".fwp.filter.non_overlapping.bed"
# end_bed: the filename suffix appended to each output BED file.
# "fwp" stands for "fixed-width peak" — all peaks are the same width (2 * extend + 1 bp).

#Save Summarized Experiment as rds files with the following suffix
end_rds <- ".fwp.filter.non_overlapping.rds"
# end_rds: the filename suffix appended to each output RDS file storing the SummarizedExperiment object.

for(i in seq_along(peakCalls[[1]])){
  # seq_along(peakCalls[[1]]): generates integer indices 1 through the number of groups.
  # peakCalls[[1]]: the groupSE list — one SummarizedExperiment per group.
  # for loop: iterates over each group to save its per-group output files.

  se_i <- peakCalls[[1]][[i]]
  # peakCalls[[1]][[i]]: the SummarizedExperiment for group i.

  gr_i <- rowRanges(se_i)
  # rowRanges(): extracts the GRanges from the SummarizedExperiment — the genomic intervals for this group's peaks.

  group_i <- names(peakCalls[[1]])[i]
  # names(...)[i]: the name of group i (e.g. "CellTypeA") — used to name the output subdirectory and files.

  dir.create(file.path(out_dir, group_i),recursive=TRUE,showWarnings=FALSE)
  # file.path(): constructs the path to the output subdirectory for this group.
  # dir.create(): creates that subdirectory.
  # recursive=TRUE: creates any missing parent directories.
  # showWarnings=FALSE: suppresses the warning if the directory already exists.

  bed_out <- file.path(out_dir, group_i, paste0(group_i, end_bed))
  # Constructs the full output path for this group's BED file.

  rds_out <- file.path(out_dir, group_i, paste0(group_i, end_rds))
  # Constructs the full output path for this group's RDS file.

  message(paste0("Processing ",group_i,"..."))
  # Progress message showing which group is currently being saved.

  orig_length <- length(gr_i)
  # Stores the peak count before any post-processing filters are applied — used to report how many peaks were removed.

  #remove peaks that extend past chromosome ends
  gr_i <- removeCliffedPeaks(gr_i, BSgenome = genome)
  # removeCliffedPeaks(): removes peaks whose coordinates exceed the chromosome length.

  cliffed <- orig_length - length(gr_i)
  # Computes how many peaks were removed by the cliff filter for reporting.

  message(paste0("Cliffed - ",cliffed))
  # Prints the number of peaks removed because they extended past chromosome ends.

  #remove peaks that map to chrY
  gr_i <- removeSpecificChromosome(gr_i, remove = "chrY")
  # removeSpecificChromosome(): removes all peaks on chrY from this group's peak set.

  chrY <- orig_length - cliffed - length(gr_i)
  # Computes how many peaks were on chrY, accounting for already-removed cliffed peaks.

  message(paste0("chrY - ",chrY))
  # Prints the number of peaks removed because they mapped to chrY.

  #remove peaks that span a region containing any unknown "N" bases in the genome sequence
  gr_i <- removeNbasePeaks(gr_i, BSgenome = genome, percent = 0)
  # removeNbasePeaks(): removes peaks that overlap any N base in the reference genome sequence.
  # percent = 0: zero tolerance — any N base causes the peak to be removed.

  Nbase <- orig_length - cliffed - chrY - length(gr_i)
  # Computes how many peaks were removed due to N bases, accounting for previously removed peaks.

  message(paste0("Nbase - ",Nbase))
  # Prints the number of peaks removed due to N bases.

  message(paste0("Total Peaks - ",length(gr_i),"\n"))
  # Prints the final number of peaks retained for this group after all filters.

  export.bed(gr_i, bed_out)
  # export.bed(): writes the filtered GRanges to a BED file at the specified path.

  saveRDS(se_i, rds_out)
  # saveRDS(): serialises the SummarizedExperiment object to an RDS file for later loading in R.
  # Note: se_i is the unfiltered (pre-cliff/chrY/Nbase) SummarizedExperiment — the BED file reflects further filtering.
}

message("Processing merged peak set...")
# Progress message indicating the script is now processing the all-samples merged peak set.

gr_merge <- peakCalls[[2]]
# peakCalls[[2]]: the finalGR element — the merged non-overlapping peak set across all groups.

orig_length <- length(gr_merge)
# Stores the peak count before post-processing filters — used to compute how many are removed at each step.

#remove peaks that extend past chromosome ends
gr_merge <- removeCliffedPeaks(gr_merge, BSgenome = genome)
# removeCliffedPeaks(): removes peaks that extend past chromosome ends from the merged set.

cliffed <- orig_length - length(gr_merge)
# Computes the number of cliffed peaks removed from the merged set.

#remove peaks that map to chrY
gr_merge <- removeSpecificChromosome(gr_merge, remove = "chrY")
# removeSpecificChromosome(): removes chrY peaks from the merged set.

chrY <- orig_length - cliffed - length(gr_merge)
# Computes the number of chrY peaks removed from the merged set.

#remove peaks that span a region containing any unknown "N" bases in the genome sequence
gr_merge <- removeNbasePeaks(gr_merge, BSgenome = genome, percent = 0)
# removeNbasePeaks(): removes peaks overlapping N bases from the merged set.

Nbase <- orig_length - cliffed - chrY - length(gr_merge)
# Computes the number of peaks removed due to N bases from the merged set.

message(paste0("Cliffed - ",cliffed))
# Prints the number of cliffed peaks removed from the all-samples merged set.

message(paste0("chrY - ",chrY))
# Prints the number of chrY peaks removed from the all-samples merged set.

message(paste0("Nbase - ",Nbase))
# Prints the number of N-base peaks removed from the all-samples merged set.

message(paste0("Total Peaks - ",length(gr_merge),"\n"))
# Prints the final number of peaks in the all-samples merged peak set after all filters.

# 3. Save bed and RDS containing Genomic Ranges
export.bed(gr_merge, file.path(out_dir, paste0("All_Samples", end_bed)))
# export.bed(): writes the final merged peak set to a BED file named "All_Samples.fwp.filter.non_overlapping.bed".
# file.path(): constructs the full output path in the user-specified output directory.

saveRDS(gr_merge, file.path(out_dir, paste0("All_Samples", end_rds)))
# saveRDS(): serialises the final merged GRanges to an RDS file for later loading in R.
# file.path(): constructs the full output path named "All_Samples.fwp.filter.non_overlapping.rds".
