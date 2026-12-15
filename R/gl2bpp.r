#' @name gl2bpp
#' @title Writes the sequence and Imap files for BPP from a genlight object
#' @family linker
#'
#' @description
#' Writes the two input files that BPP (and HHSD, which runs BPP) reads: a
#' multi-locus sequence file with one locus per DArT sequence tag, and an
#' Imap file that assigns each individual to its population. The control
#' file is written by the user.
#'
#' @details
#' \strong{One locus per tag.} DArT calls each SNP from the reads that match
#' two exact tag sequences: the reference tag and the SNP tag. A genotype of
#' 0, 1 or 2 therefore says whether an individual carries the reference tag,
#' both tags, or the SNP tag. Newer reports give both sequences
#' (TrimmedSequenceRef and TrimmedSequenceSnp), which can differ at more
#' positions than the reported SNP; both are written as they are. Older
#' reports give only the reference tag (TrimmedSequence), and the SNP tag is
#' built by placing the alternative allele at SnpPosition; so is a SNP whose
#' two sequences are identical in the report. Each tag (the clone ID, the
#' part of AlleleID before the first '|') is written as one locus. When a
#' tag carries several SNPs, their rows are combined to rebuild the
#' individual's two haplotypes; when no pair of haplotypes reproduces all
#' its calls, the individual is written as N at that locus. Do not remove
#' secondaries (gl.filter.secondaries()) before running this function.
#'
#' With TrimmedSequence alone, the bases at SNP positions come from the
#' alleles in loc.all and all other bases from the TrimmedSequence. When the
#' two tags of a SNP differ in length, the shorter is completed with N. A
#' SNP whose call is missing is written as N at its position, and an
#' individual missing at every SNP of a tag is written as a sequence of N
#' (BPP treats N as missing data). Every individual is written at every
#' locus, so the number of sequences per species in the species&tree line
#' of the control file is the number of individuals of each population.
#'
#' \strong{Methods.} method = 1 (recommended) writes heterozygous sites as
#' IUPAC ambiguity codes. Set phase = 1 for every species in the control
#' file, so that BPP treats each sequence as an unphased diploid and
#' averages over its phase resolutions (Gronau et al. 2011; Flouri et al.
#' 2018). method = 2 writes one of the individual's two haplotypes, chosen
#' at random, as in Ellegren et al. (2012); set phase = 0. It discards one
#' allele at every heterozygous site; call set.seed() first for
#' reproducible output.
#'
#' \strong{Checks.} Loci whose SNP falls outside a tag sequence are
#' removed, as in gl.filter.overshoot(). Loci whose sequences do not carry
#' the alleles in loc.all at SnpPosition (0-based) are removed with the
#' other SNPs of their tag: allele 1 in TrimmedSequenceRef and allele 2 in
#' TrimmedSequenceSnp, or either allele in TrimmedSequence when only that
#' column is given. Such a sequence cannot be the tag of that SNP,
#' which shows that the sequence metadata of the object are inconsistent
#' (for example after objects are merged), so the loci that remain may be
#' wrong as well. A tag is not written when BPP could not read it, because
#' BPP stops at a locus without two sequences: a tag where no individual has
#' a call and, with method = 2, a tag where only one individual has a call
#' (with phase = 1, one diploid sequence counts as two). This happens after
#' populations are dropped, so the loci written can differ between subsets
#' of the same data. Whitespace in individual and population names is
#' replaced by '_', because BPP ends a sequence name at the first space and
#' splits Imap lines on whitespace.
#'
#' \strong{Interpretation.} Loci that are monomorphic in the analysed
#' individuals are informative for BPP and need not be removed. A DArT SNP
#' report contains only tags with at least one SNP; tags without variation
#' are absent, which can bias estimates of the population size parameters
#' (theta) upwards.
#'
#' @param x Name of the genlight object containing the SNP data, with
#' 'SnpPosition' and the tag sequences ('TrimmedSequenceRef' and
#' 'TrimmedSequenceSnp', or 'TrimmedSequence') in the locus metrics and the
#' alleles in loc.all [required].
#' @param method 1, heterozygous sites as IUPAC ambiguity codes; 2, one
#' haplotype chosen at random, see details [default 1].
#' @param merge.secondaries Deprecated. The SNPs of a tag are always written
#' as one locus; FALSE is ignored with a warning [default TRUE].
#' @param outfile Name of the sequence file [default 'output_bpp.txt'].
#' @param imap Name of the Imap file [default 'Imap.txt'].
#' @param outpath Path where to save the output files [default global
#' working directory or if not specified, tempdir()].
#' @param verbose Verbosity: 0, silent or fatal errors; 1, begin and end; 2,
#' brief progress messages; 3, progress and results summary; 5, full report
#' [default 2, unless specified using gl.set.verbosity].
#'
#' @return NULL, invisibly. The sequence file and the Imap file are written
#' to outpath.
#'
#' @author Author(s): Luis Mijangos. Custodian: Luis Mijangos -- Post to
#' \url{https://groups.google.com/d/forum/dartr}
#'
#' @references
#' \itemize{
#' \item Ellegren, H., et al. (2012) The genomic landscape of species
#' divergence in Ficedula flycatchers. Nature 491:756-760.
#' \item Flouri, T., Jiao, X., Rannala, B., Yang, Z. (2018) Species tree
#' inference with BPP using genomic sequences and the multispecies
#' coalescent. Molecular Biology and Evolution 35:2585-2593.
#' doi:10.1093/molbev/msy147
#' \item Gronau, I., Hubisz, M.J., Gulko, B., Danko, C.G., Siepel, A. (2011)
#' Bayesian inference of ancient human demography from individual genome
#' sequences. Nature Genetics 43:1031-1034. doi:10.1038/ng.937
#' }
#'
#' @examples
#' require(dartR.data)
#' if (isTRUE(getOption("dartR_fbm"))) platypus.gl <- gl.gen2fbm(platypus.gl)
#' gl2bpp(platypus.gl, outpath = tempdir())
#'
#' @export

gl2bpp <- function(x,
                   method = 1,
                   merge.secondaries = TRUE,
                   outfile = "output_bpp.txt",
                   imap = "Imap.txt",
                   outpath = NULL,
                   verbose = NULL) {

  # SET VERBOSITY
  verbose <- gl.check.verbosity(verbose)

  # SET WORKING DIRECTORY
  outpath <- gl.check.wd(outpath, verbose = 0)
  outfilespec <- file.path(outpath, outfile)
  outfilespec_imap <- file.path(outpath, imap)

  # FLAG SCRIPT START
  funname <- match.call()[[1]]
  funname <- utils.flag.start(func = funname, verbose = verbose)

  # CHECK DATATYPE
  datatype <- utils.check.datatype(x, accept = "SNP", verbose = verbose)

  # FUNCTION SPECIFIC ERROR CHECKING

  if (!method %in% c(1, 2)) {
    stop(error(
      "Fatal Error: method must be 1 (ambiguity codes) or 2 (random",
      "assignment of heterozygotes to homozygous state)\n"
    ))
  }

  # merge.secondaries is kept so that existing calls (e.g. the dartR app)
  # still run; the SNPs of a tag are always combined
  if (isFALSE(as.logical(merge.secondaries)) && verbose >= 1) {
    cat(warn(
      "  Warning: merge.secondaries is deprecated and FALSE is ignored: the",
      "SNPs of a sequence tag are always written as one locus\n"
    ))
  }

  # [[ ]], not $: $ on a data frame matches a partial name, so
  # $TrimmedSequence would return TrimmedSequenceRef when it is alone
  lmc <- x@other$loc.metrics
  has_pair <- length(lmc[["TrimmedSequenceRef"]]) == nLoc(x) &&
    length(lmc[["TrimmedSequenceSnp"]]) == nLoc(x)
  if (length(lmc[["TrimmedSequence"]]) != nLoc(x) && !has_pair) {
    stop(error(
      "Fatal Error: Data must include the sequence of each locus in",
      "@other$loc.metrics: a column called 'TrimmedSequence', or the columns",
      "'TrimmedSequenceRef' and 'TrimmedSequenceSnp'.\n"
    ))
  }
  if (length(x@other$loc.metrics$SnpPosition) != nLoc(x)) {
    stop(error(
      "Fatal Error: Data must include position information for each loci in",
      "x@other$loc.metrics$SnpPosition.\n"
    ))
  }
  if (length(x@loc.all) != nLoc(x)) {
    stop(error(
      "Fatal Error: Data must include type of alleles in the @loc.all slot.\n"
    ))
  }

  if (verbose >= 2) {
    if (!isTRUE(x@other$loc.metrics.flags$monomorphs)) {
      cat(report(
        "  Monomorphic loci, if present, are written: they are informative",
        "for BPP\n"
      ))
    }
    if (method == 1) {
      cat(report(
        "  Writing heterozygous sites as IUPAC ambiguity codes (set phase = 1",
        "in the BPP control file)\n"
      ))
    } else {
      cat(report(
        "  Writing one haplotype per individual, chosen at random where it is",
        "heterozygous (set phase = 0 in the BPP control file)\n"
      ))
    }
  }

  # DO THE JOB

  lm <- x@other$loc.metrics
  n_loc <- nLoc(x)
  seq_col <- function(v) {
    if (length(v) != n_loc) {
      return(rep(NA_character_, n_loc))
    }
    toupper(as.character(v))
  }
  trimmed <- seq_col(lm[["TrimmedSequence"]])
  # Reference and SNP tag of each row. Newer reports give both tags, which
  # can differ at more positions than the reported SNP (gl.read.dart() then
  # copies TrimmedSequenceSnp into TrimmedSequence); older reports give the
  # reference tag only, and the SNP tag is built from it
  seq_ref <- seq_col(lm[["TrimmedSequenceRef"]])
  seq_snp <- seq_col(lm[["TrimmedSequenceSnp"]])
  # Identical sequences give no SNP tag (seen where the SNP removes the
  # restriction site); the SNP tag is then built from the reference tag
  pair <- !is.na(seq_ref) & !is.na(seq_snp) & nzchar(seq_ref) &
    nzchar(seq_snp) & seq_ref != seq_snp
  has_ref <- !is.na(seq_ref) & nzchar(seq_ref)
  base_seq <- ifelse(has_ref, seq_ref, trimmed)
  ref_seq <- ifelse(pair, seq_ref, base_seq)
  alt_seq <- ifelse(pair, seq_snp, base_seq)
  # 1-based position of the SNP in the tag
  snppos <- suppressWarnings(as.numeric(as.character(lm$SnpPosition))) + 1
  alleles <- strsplit(as.character(x@loc.all), "/", fixed = TRUE)
  allele1 <- toupper(vapply(alleles, `[`, "", 1))
  allele2 <- toupper(vapply(alleles, `[`, "", 2))

  # Tag of each SNP row: the clone ID (AlleleID before the first '|');
  # without it, each locus is its own tag
  if (!is.null(lm$AlleleID)) {
    tag <- sub("\\|.*$", "", as.character(lm$AlleleID))
  } else if (!is.null(lm$CloneID)) {
    tag <- sub("\\|.*$", "", as.character(lm$CloneID))
  } else {
    tag <- locNames(x)
  }
  no_tag <- is.na(tag) | tag == ""
  tag[no_tag] <- locNames(x)[no_tag]

  if (verbose >= 2) {
    if (any(pair)) {
      cat(report(
        "  Using the reference and SNP tag sequences of each locus",
        "(TrimmedSequenceRef and TrimmedSequenceSnp)\n"
      ))
    }
    cat(report(
      "  Removing loci for which SNP position is outside the length of the",
      "trimmed sequences\n"
    ))
  }
  # Same criterion as gl.filter.overshoot(), applied to both tags; only the
  # row is removed
  overshoot <- !is.na(snppos) & !is.na(ref_seq) & !is.na(alt_seq) &
    (snppos > nchar(ref_seq) | snppos > nchar(alt_seq))

  # The reference tag must carry allele 1 and the SNP tag allele 2 at
  # SnpPosition (a single TrimmedSequence, either allele); otherwise the
  # sequence belongs to another locus and the whole tag is removed
  nucleotides <- c("A", "C", "G", "T")
  base_ref <- substr(ref_seq, snppos, snppos)
  base_alt <- substr(alt_seq, snppos, snppos)
  matches <- ifelse(pair, base_ref == allele1 & base_alt == allele2,
                    base_ref == allele1 | base_ref == allele2)
  matches <- !is.na(matches) & matches & allele1 %in% nucleotides &
    allele2 %in% nucleotides
  unusable <- !overshoot & !matches
  in_bad_tag <- !overshoot & tag %in% unique(tag[unusable])
  n_unusable <- sum(in_bad_tag)
  if (n_unusable > 0 && verbose >= 1) {
    cat(warn(
      "  Warning:", n_unusable, "loci removed: at", sum(unusable), "of them",
      "the tag sequences do not carry the alleles in loc.all at SnpPosition,",
      "and the others share a tag with one of these. The sequence metadata",
      "of this object are inconsistent, so the loci that remain may be wrong",
      "as well: check the sequences and SnpPosition in @other$loc.metrics",
      "against loc.all\n"
    ))
  }

  keep <- which(!overshoot & !in_bad_tag)
  if (length(keep) == 0) {
    stop(error(
      "Fatal Error: no loci remain after removing loci whose SNP falls",
      "outside the tag sequences or whose sequences do not carry the alleles",
      "at SnpPosition\n"
    ))
  }
  # Loci in order of SNP position (order() keeps ties in input order); each
  # tag is written where its first SNP falls in this order
  keep <- keep[order(snppos[keep])]
  rows_by_tag <- split(keep, factor(tag[keep], levels = unique(tag[keep])))

  # Names: BPP ends a sequence name at the first space and splits Imap lines
  # on whitespace
  ind <- indNames(x)
  ind_clean <- gsub("[[:space:]]+", "_", ind)
  pops <- as.character(pop(x))
  pop_clean <- gsub("[[:space:]]+", "_", pops)
  if (length(unique(ind_clean)) < length(unique(ind))) {
    stop(error(
      "Fatal Error: replacing whitespace with '_' makes some individual",
      "names identical; rename the individuals first\n"
    ))
  }
  if (length(unique(pop_clean)) < length(unique(pops))) {
    stop(error(
      "Fatal Error: replacing whitespace with '_' makes some population",
      "names identical; rename the populations first\n"
    ))
  }
  n_ind_ws <- sum(ind_clean != ind)
  n_pop_ws <- length(unique(pops[pop_clean != pops]))
  if ((n_ind_ws > 0 || n_pop_ws > 0) && verbose >= 1) {
    cat(warn(
      "  Warning: whitespace replaced by '_' in", n_ind_ws, "individual",
      "names and", n_pop_ws, "population names, because BPP cannot read",
      "names with whitespace\n"
    ))
  }

  if (verbose >= 2) {
    cat(report("  Generating haplotypes ... This may take some time\n"))
  }
  geno <- utils.fbm.decode(x, what = funname, bytes = 8, verbose = verbose)
  n_ind <- nInd(x)

  iupac <- c(AC = "M", AG = "R", AT = "W", CG = "S", CT = "Y", GT = "K")
  # Unphased diploid sequence of two haplotypes: IUPAC code where they
  # differ, N where either is N
  merge_pair <- function(s, t) {
    s <- strsplit(s, "", fixed = TRUE)[[1]]
    t <- strsplit(t, "", fixed = TRUE)[[1]]
    d <- s != t
    unknown <- d & (s == "N" | t == "N")
    s[d] <- iupac[paste0(pmin(s[d], t[d]), pmax(s[d], t[d]))]
    s[unknown] <- "N"
    paste(s, collapse = "")
  }

  con <- file(outfilespec, open = "w")
  on.exit(close(con), add = TRUE)

  n_merged <- 0L
  n_missing <- 0L
  n_inconsistent <- 0L
  n_written <- 0L
  # BPP stops at a locus without two sequences; with phase = 1 (method 1)
  # one diploid sequence counts as two, with phase = 0 (method 2) it is one
  min_called <- if (method == 1) 1L else 2L
  n_drop_none <- 0L
  n_drop_one <- 0L

  for (rows in rows_by_tag) {
    # Reference and SNP tag of each row, padded with N to the tag length
    # (a SNP tag is longer when the SNP removes the restriction site that
    # ends the reference tag)
    ref <- ref_seq[rows]
    alt <- alt_seq[rows]
    len <- max(nchar(c(ref, alt)))
    pad <- function(s) {
      short <- nchar(s) < len
      s[short] <- paste0(s[short], strrep("N", len - nchar(s[short])))
      s
    }
    ref <- pad(ref)
    alt <- pad(alt)
    # Single TrimmedSequence: the two tags differ only at SnpPosition
    swap <- !pair[rows]
    if (any(swap)) {
      at <- snppos[rows][swap]
      r <- ref[swap]
      a <- alt[swap]
      substr(r, at, at) <- allele1[rows][swap]
      substr(a, at, at) <- allele2[rows][swap]
      ref[swap] <- r
      alt[swap] <- a
    }
    g <- geno[, rows, drop = FALSE]

    if (length(rows) == 1) {
      label <- locNames(x)[rows]
      g1 <- g[, 1]
      seqs <- rep(ref, n_ind)
      seqs[!is.na(g1) & g1 == 2] <- alt
      het <- which(!is.na(g1) & g1 == 1)
      if (length(het) > 0) {
        if (method == 1) {
          seqs[het] <- merge_pair(ref, alt)
        } else {
          pick <- sample.int(2, length(het), replace = TRUE)
          seqs[het] <- c(ref, alt)[pick]
        }
      }
      seqs[is.na(g1)] <- strrep("N", len)
      has_data <- !is.na(g1)
      tag_missing <- sum(is.na(g1))
      tag_inconsistent <- 0L
    } else {
      # Several SNPs: each call places the individual on the row's
      # reference tag (0), SNP tag (2) or both (1); the union of these tags
      # is accepted when it has one or two members and reproduces every call
      label <- paste0("sec-", locNames(x)[rows[1]])
      haps <- unique(c(ref, alt))
      iref <- match(ref, haps)
      ialt <- match(alt, haps)
      carried <- matrix(FALSE, n_ind, length(haps))
      for (k in seq_along(rows)) {
        gk <- g[, k]
        carried[, iref[k]] <- carried[, iref[k]] | (!is.na(gk) & gk <= 1)
        carried[, ialt[k]] <- carried[, ialt[k]] | (!is.na(gk) & gk >= 1)
      }
      n_hap <- rowSums(carried)
      consistent <- n_hap >= 1 & n_hap <= 2
      for (k in seq_along(rows)) {
        on_ref <- carried[, iref[k]]
        on_alt <- carried[, ialt[k]]
        predicted <- ifelse(on_ref & on_alt, 1,
                            ifelse(on_ref, 0, ifelse(on_alt, 2, NA)))
        called <- !is.na(g[, k])
        consistent <- consistent &
          (!called | (!is.na(predicted) & predicted == g[, k]))
      }
      has_data <- consistent
      tag_missing <- sum(n_hap == 0)
      tag_inconsistent <- sum(n_hap > 0 & !consistent)

      seqs <- rep(strrep("N", len), n_ind)
      ok <- which(consistent)
      if (length(ok) > 0) {
        first <- max.col(carried[ok, , drop = FALSE], ties.method = "first")
        last <- max.col(carried[ok, , drop = FALSE], ties.method = "last")
        het <- first != last
        if (method == 1) {
          s <- haps[first]
          if (any(het)) {
            pairs <- unique(cbind(first[het], last[het]))
            merged <- apply(pairs, 1, function(p) merge_pair(haps[p[1]],
                                                             haps[p[2]]))
            s[het] <- merged[match(paste(first[het], last[het]),
                                   paste(pairs[, 1], pairs[, 2]))]
          }
        } else {
          pick <- first
          if (any(het)) {
            draw <- sample.int(2, sum(het), replace = TRUE)
            pick[het] <- ifelse(draw == 1, first[het], last[het])
          }
          s <- haps[pick]
        }
        # A SNP whose call is missing is written as N at its position
        for (k in seq_along(rows)) {
          na_k <- is.na(g[ok, k])
          if (any(na_k)) {
            substr(s[na_k], snppos[rows[k]], snppos[rows[k]]) <- "N"
          }
        }
        seqs[ok] <- s
      }
    }

    # A tag BPP cannot read is not written
    n_called <- sum(has_data)
    if (n_called < min_called) {
      if (n_called == 0) {
        n_drop_none <- n_drop_none + 1L
      } else {
        n_drop_one <- n_drop_one + 1L
      }
      next
    }
    n_written <- n_written + 1L
    n_merged <- n_merged + as.integer(length(rows) > 1)
    n_missing <- n_missing + tag_missing
    n_inconsistent <- n_inconsistent + tag_inconsistent
    writeLines(c(paste(n_ind, len),
                 paste0(label, "^", ind_clean, " ", seqs)), con)
  }

  n_drop <- n_drop_none + n_drop_one
  if (n_written == 0) {
    stop(error(
      "Fatal Error: no sequence tag has enough individuals with a call for",
      "BPP (at least one with method = 1, two with method = 2)\n"
    ))
  }
  if (n_drop > 0 && verbose >= 1) {
    cat(warn(
      "  Warning:", n_drop, "sequence tags not written, because BPP stops",
      "at a locus without two sequences:", n_drop_none, "with no individual",
      "called",
      if (method == 2) {
        paste("and", n_drop_one, "with one (with method = 2 each individual",
              "is one sequence)")
      },
      "\n"
    ))
  }

  # Imap file
  writeLines(paste(ind_clean, pop_clean), outfilespec_imap)

  if (verbose >= 3) {
    cat(report("  Loci (SNPs) in the input:", nLoc(x), "\n"))
    cat(report("  Loci removed, SNP outside the trimmed sequence:",
               sum(overshoot), "\n"))
    cat(report("  Loci removed, sequences do not carry the alleles:",
               n_unusable, "\n"))
    cat(report("  Loci with both tag sequences in the report:",
               sum(pair[keep]), "; with the SNP tag built at SnpPosition:",
               sum(!pair[keep]), "\n"))
    cat(report("  Sequence tags not written, too few individuals called for",
               "BPP:", n_drop, "\n"))
    cat(report("  Sequence tags written as loci:", n_written,
               "; tags combined from more than one SNP row:", n_merged,
               "\n"))
    cat(report("  Sequences written as N: missing data", n_missing,
               "; calls that no pair of haplotypes reproduces",
               n_inconsistent, "\n"))
    cat(report("  Sequence file:", outfilespec, "\n"))
    cat(report("  Imap file:", outfilespec_imap, "\n"))
  }

  # FLAG SCRIPT END

  if (verbose >= 1) {
    cat(report("Completed:", funname, "\n"))
  }

  return(invisible(NULL))

}
