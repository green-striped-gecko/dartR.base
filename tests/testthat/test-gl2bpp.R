# Slow file: skipped on CRAN to keep the check time under 10 minutes; runs
# with devtools::test() and on GitHub Actions.
skip_on_cran()

# Tests for gl2bpp. Expectations marked [approved F<n>] come from the first
# review (gl2bpp.md); [approved v2 change <n>] from the second review
# (gl2bpp-v2.md), which replaced the per-SNP writer with one locus per tag.

# Deterministic input used across tests: testset2.gl, call rate 1, no
# monomorphs, 50 loci drawn with replacement (gl.subsample.loc default)
bpp_test_object <- function() {
  set.seed(42)
  test <- gl.filter.callrate(testset2.gl, threshold = 1, verbose = 0)
  test <- gl.filter.monomorphs(test, verbose = 0)
  gl.subsample.loc(test, n = 50, verbose = 0)
}

# Read a written file as a list of loci: each a named vector of sequences
# (names = individual IDs after the caret)
bpp_blocks <- function(f) {
  L <- trimws(readLines(f))
  h <- grep("^[0-9]+ [0-9]+$", L)
  lapply(h, function(i) {
    n <- as.integer(strsplit(L[i], " ")[[1]][1])
    s <- L[(i + 1):(i + n)]
    stats::setNames(sub("^\\S+ ", "", s), sub("^\\S*\\^(\\S+) .*$", "\\1", s))
  })
}
bpp_locus <- function(f, pattern) {
  L <- trimws(readLines(f))
  s <- grep(pattern, L, value = TRUE)
  stats::setNames(sub("^\\S+ ", "", s), sub("^\\S*\\^(\\S+) .*$", "\\1", s))
}

# Seven individuals, two tags. Tag t1 (40 bases) carries two SNPs: position
# 6 C/T and position 21 A/G (the sequence carries C and A). Tag t2 carries
# one SNP at position 11 T/C. The calls cover every case of the haplotype
# rule (one locus per tag, approved v2 change 1).
bpp_two_snp_fixture <- function() {
  x <- platypus.gl[1:7, 1:3]
  m <- cbind(c(0, 1, 0, NA, 1, 2, NA),   # t1, SNP at 6
             c(0, 0, 1, 2, 1, 2, NA),    # t1, SNP at 21
             c(0, 1, 2, NA, 0, 0, 0))    # t2, SNP at 11
  x@gen <- new("genlight", m, ploidy = ploidy(x))@gen
  locNames(x) <- c("t1-5-C/T", "t1-20-A/G", "t2-10-T/C")
  x@loc.all <- c("C/T", "A/G", "T/C")
  lm <- x@other$loc.metrics
  lm$AlleleID <- c("900000001|F|0-5:C>T-5:C>T", "900000001|F|0-20:A>G-20:A>G",
                   "900000002|F|0-10:T>C-10:T>C")
  t1 <- paste(rep("ACGT", 10), collapse = "")
  t2 <- paste(rep("TTTTGGGG", 5), collapse = "")
  lm$TrimmedSequence <- c(t1, t1, t2)
  lm$SnpPosition <- c(5, 20, 10)
  x@other$loc.metrics <- lm
  x
}
at <- function(s, p, b) {
  substr(s, p, p) <- b
  s
}

test_that("gl2bpp method 1 writes phylip-style locus blocks and an Imap", {
  od <- file.path(tempdir(), "bpp_m1")
  dir.create(od, showWarnings = FALSE)
  test <- bpp_test_object()

  ret <- gl2bpp(test, outpath = od, verbose = 0)
  expect_null(ret)

  bp <- readLines(file.path(od, "output_bpp.txt"))
  # 50 loci in: 5 have the SNP outside the trimmed sequence, 7 a sequence
  # base that is neither allele ([approved v2 change 3]); the 38 left are
  # 30 tags, because loci drawn twice share a tag and are written once
  # ([approved v2 change 2])
  expect_length(bp, 30 * (nInd(test) + 1))
  expect_equal(bp[1], "274 69")
  expect_equal(
    bp[2],
    paste0("sec-SIM021-0-A/T^AA010915 ",
           "AAAAGGTTTTCATTGTACACCTCTGAATGAGACTCACCACGCACTCCGAGTGTCCTTAACCGTCCCTCT"))
  # [approved F6] no leading space on sequence lines
  expect_false(any(startsWith(bp, " ")))

  im <- readLines(file.path(od, "Imap.txt"))
  expect_length(im, nInd(test))
  expect_equal(im[1], "AA010915 EmmacMDBForb")
})

test_that("gl2bpp method 2 writes a file of the same shape (seeded)", {
  od <- file.path(tempdir(), "bpp_m2")
  dir.create(od, showWarnings = FALSE)
  test <- bpp_test_object()
  set.seed(42)
  gl2bpp(test, method = 2, outfile = "m2.txt", outpath = od, verbose = 0)
  b2 <- readLines(file.path(od, "m2.txt"))
  expect_length(b2, 30 * (nInd(test) + 1))
  expect_equal(b2[1], "274 69")
  # [approved v2 change 4] method 2 lines no longer carry stray spaces
  expect_false(any(startsWith(b2, " ") | endsWith(b2, " ")))
})

test_that("gl2bpp does not write tags that BPP cannot read", {
  # [approved v2 change 10] BPP stops at a locus without two sequences: a
  # tag with no individual called is not written; with method 2 (phase = 0)
  # neither is a tag with one individual called. Missing individuals in a
  # written tag are still all-N sequences.
  od <- file.path(tempdir(), "bpp_n")
  dir.create(od, showWarnings = FALSE)
  x <- platypus.gl[1:6, 1:3]
  m <- as.matrix(x)
  m[, 2] <- NA                     # no individual called
  m[, 3] <- c(0, NA, NA, NA, NA, NA)   # one individual called
  m[, 1] <- c(0, NA, 0, 1, 2, 0)       # one individual missing
  x@gen <- new("genlight", m, ploidy = ploidy(x))@gen
  out <- capture.output(gl2bpp(x, outfile = "n.txt", outpath = od,
                               verbose = 1))
  expect_true(any(grepl("1 sequence tags not written", out)))
  L <- readLines(file.path(od, "n.txt"))
  expect_false(any(startsWith(L, paste0(locNames(x)[2], "^"))))
  expect_length(bpp_blocks(file.path(od, "n.txt")), 2)
  expect_match(bpp_locus(file.path(od, "n.txt"),
                         paste0("^", locNames(x)[1], "\\^",
                                indNames(x)[2], " ")), "^N+$")

  set.seed(1)
  out <- capture.output(gl2bpp(x, method = 2, outfile = "n2.txt",
                               outpath = od, verbose = 1))
  expect_true(any(grepl("2 sequence tags not written", out)))
  expect_true(any(grepl("1 with no individual called and 1 with one", out)))
  expect_length(bpp_blocks(file.path(od, "n2.txt")), 1)

  # nothing left to write
  m[] <- NA
  x@gen <- new("genlight", m, ploidy = ploidy(x))@gen
  expect_error(gl2bpp(x, outfile = "n3.txt", outpath = od, verbose = 0),
               "no sequence tag has enough individuals")
})

test_that("gl2bpp rejects SilicoDArT data", {
  expect_error(gl2bpp(testset2.gs, outpath = tempdir(), verbose = 0),
               "SilicoDArT")
})

test_that("gl2bpp rejects an invalid method with a fatal error", {
  # [approved F3] method is validated at entry
  od <- file.path(tempdir(), "bpp_m3")
  dir.create(od, showWarnings = FALSE)
  test <- bpp_test_object()
  expect_error(gl2bpp(test, method = 3, outfile = "m3.txt", outpath = od,
                      verbose = 0),
               "method must be")
  expect_false(file.exists(file.path(od, "m3.txt")))
})

test_that("gl2bpp runs when loc.metrics.flags is absent", {
  # [approved F4] absent flags are treated as monomorphs not confirmed
  test <- bpp_test_object()
  test@other$loc.metrics.flags <- NULL
  expect_no_error(gl2bpp(test, outfile = "nf.txt", outpath = tempdir(),
                         verbose = 0))
})

test_that("gl2bpp output is identical for dartR-class and plain genlight input", {
  # [approved F1] locus metrics stay paired with their loci for plain
  # genlight input
  od <- file.path(tempdir(), "bpp_cls")
  dir.create(od, showWarnings = FALSE)
  test <- bpp_test_object()
  gl2bpp(test, outfile = "dartR.txt", outpath = od, verbose = 0)
  pg <- test
  class(pg) <- "genlight"
  gl2bpp(pg, outfile = "genlight.txt", outpath = od, verbose = 0)
  d1 <- readLines(file.path(od, "dartR.txt"))
  d2 <- readLines(file.path(od, "genlight.txt"))
  expect_true(identical(d1, d2))
})

test_that("gl2bpp writes a tag with two SNPs as one locus of rebuilt haplotypes", {
  # [approved v2 change 1] each call places the individual on the row's
  # reference tag (0), SNP tag (2) or both (1); the union is accepted when
  # it has one or two tags and reproduces every call
  od <- file.path(tempdir(), "bpp_two")
  dir.create(od, showWarnings = FALSE)
  x <- bpp_two_snp_fixture()
  gl2bpp(x, outfile = "two.txt", outpath = od, verbose = 0)
  bl <- bpp_blocks(file.path(od, "two.txt"))
  expect_length(bl, 2)
  L <- readLines(file.path(od, "two.txt"))
  expect_equal(L[1], "7 40")
  expect_true(all(startsWith(L[2:8], "sec-t1-5-C/T^")))

  t1 <- paste(rep("ACGT", 10), collapse = "")
  t2 <- paste(rep("TTTTGGGG", 5), collapse = "")
  n40 <- strrep("N", 40)
  ids <- indNames(x)
  expected_t1 <- c(
    t1,                              # 0,0: reference tag twice
    at(t1, 6, "Y"),                  # 1,0: heterozygous at the first SNP
    at(t1, 21, "R"),                 # 0,1: heterozygous at the second SNP
    at(at(t1, 6, "N"), 21, "G"),     # NA,2: SNP tag of the second SNP; the
                                     #   uncalled SNP is N
    n40,                             # 1,1: three tags, written as N
    at(at(t1, 6, "Y"), 21, "R"),     # 2,2: the two SNP tags, heterozygous at
                                     #   both sites
    n40)                             # NA,NA: missing
  expect_equal(unname(bl[[1]][ids]), expected_t1)
  expected_t2 <- c(t2, at(t2, 11, "Y"), at(t2, 11, "C"), n40, t2, t2, t2)
  expect_equal(unname(bl[[2]][ids]), expected_t2)

  # method 2 writes one of the individual's own tags, never a mixture
  s1 <- at(t1, 6, "T")
  s2 <- at(t1, 21, "G")
  for (seed in 1:20) {
    set.seed(seed)
    gl2bpp(x, method = 2, outfile = "two2.txt", outpath = od, verbose = 0)
    b2 <- bpp_blocks(file.path(od, "two2.txt"))
    expect_true(b2[[1]][ids[6]] %in% c(s1, s2))
    expect_true(b2[[1]][ids[2]] %in% c(t1, s1))
  }
})

test_that("merge.secondaries = FALSE is deprecated and ignored", {
  # [approved v2 change 2]
  od <- file.path(tempdir(), "bpp_dep")
  dir.create(od, showWarnings = FALSE)
  x <- bpp_two_snp_fixture()
  out <- capture.output(gl2bpp(x, merge.secondaries = FALSE,
                               outfile = "f.txt", outpath = od, verbose = 1))
  expect_true(any(grepl("merge.secondaries is deprecated", out)))
  gl2bpp(x, outfile = "t.txt", outpath = od, verbose = 0)
  expect_identical(readLines(file.path(od, "f.txt")),
                   readLines(file.path(od, "t.txt")))
})

test_that("gl2bpp is silent at verbose = 0", {
  od <- file.path(tempdir(), "bpp_sil")
  dir.create(od, showWarnings = FALSE)
  test <- bpp_test_object()
  out <- capture.output(
    invisible(gl2bpp(test, outfile = "sil.txt", outpath = od, verbose = 0)))
  expect_length(out, 0)
})

test_that("platypus.gl tags with two SNPs", {
  # [approved v2 changes 1 and 2] platypus.gl has 9 tags with two SNPs
  od <- file.path(tempdir(), "bpp_v2_sec")
  dir.create(od, showWarnings = FALSE)
  x <- platypus.gl
  gl2bpp(x, outfile = "off.txt", merge.secondaries = FALSE, outpath = od,
         verbose = 0)
  gl2bpp(x, outfile = "on.txt", outpath = od, verbose = 0)
  # 991 tags, 6 of them with no individual called and not written
  # ([approved v2 change 10])
  expect_length(bpp_blocks(file.path(od, "on.txt")), 985)
  expect_identical(readLines(file.path(od, "off.txt")),
                   readLines(file.path(od, "on.txt")))
  on <- trimws(readLines(file.path(od, "on.txt")))
  # 5325 missing sequences, plus 2 whose calls no pair of tags reproduces
  expect_equal(sum(grepl("^\\S+ N+$", on)), 5327)

  pos <- as.numeric(x@other$loc.metrics$SnpPosition) + 1
  cid <- as.character(x@other$loc.metrics$CloneID)
  # SDS6 is called 2 and 0 at tag 45065082: it carries two different tags
  # (A..G and C..C), so it is heterozygous at both SNPs (was written A, C)
  j <- which(cid == "45065082")
  s <- bpp_locus(file.path(od, "on.txt"), "^sec-45065082-.*\\^SDS6 ")
  expect_equal(unname(substring(s, pos[j], pos[j])), c("M", "S"))
  # SDS5 is missing at the first SNP of tag 45064837: only that position
  # is N (39 bases were N before)
  j <- which(cid == "45064837")
  s <- bpp_locus(file.path(od, "on.txt"), "^sec-45064837-.*\\^SDS5 ")
  expect_equal(unname(nchar(gsub("[^N]", "", s))), 1L)
  expect_equal(unname(substring(s, pos[j], pos[j])), c("N", "C"))
  # SDS8 (1,1) and T11 (0,0) have calls that no pair of tags reproduces
  expect_match(bpp_locus(file.path(od, "on.txt"),
                         "^sec-45065082-.*\\^SDS8 "), "^N+$")
  expect_match(bpp_locus(file.path(od, "on.txt"),
                         "^sec-45068438-.*\\^T11 "), "^N+$")
})

test_that("both methods take the alleles from loc.all", {
  # [approved v2 change 1] method 2 used to take the reference base from
  # TrimmedSequence and wrote every homozygous call with the other allele
  # where the sequence carries allele 2
  od <- file.path(tempdir(), "bpp_v2_m2")
  dir.create(od, showWarnings = FALSE)
  x <- gl.filter.callrate(testset2.gl, threshold = 1, verbose = 0)
  lm <- x@other$loc.metrics
  tr <- as.character(lm$TrimmedSequence)
  p <- as.numeric(lm$SnpPosition) + 1
  a1 <- sub("/.*", "", as.character(x@loc.all))
  a2 <- sub(".*/", "", as.character(x@loc.all))
  b <- substr(tr, p, p)
  j <- which(p <= nchar(tr) & b == a2 & a1 != a2)[1:5]
  xs <- x[, j]
  xs@other$loc.metrics <- lm[j, , drop = FALSE]
  G <- as.matrix(xs)
  wrong <- function(f) {
    bl <- bpp_blocks(file.path(od, f))
    L <- trimws(readLines(file.path(od, f)))
    hdr <- grep("^[0-9]+ [0-9]+$", L)
    blk_loc <- match(sub("\\^.*$", "", L[hdr + 1]), locNames(xs))
    sum(vapply(seq_along(bl), function(k) {
      jj <- blk_loc[k]
      g <- G[names(bl[[k]]), jj]
      hom <- !is.na(g) & g != 1
      base <- substr(bl[[k]], p[j][jj], p[j][jj])
      sum(base[hom] != ifelse(g[hom] == 0, a1[j][jj], a2[j][jj]))
    }, numeric(1)))
  }
  gl2bpp(xs, method = 1, outfile = "m1.txt", outpath = od, verbose = 0)
  set.seed(1)
  gl2bpp(xs, method = 2, outfile = "m2.txt", outpath = od, verbose = 0)
  expect_equal(wrong("m1.txt"), 0)
  expect_equal(wrong("m2.txt"), 0)
})

test_that("loci whose sequence carries neither allele are removed with a warning", {
  # [approved v2 change 3]
  od <- file.path(tempdir(), "bpp_v2_c3")
  dir.create(od, showWarnings = FALSE)
  x <- gl.filter.callrate(testset2.gl, threshold = 1, verbose = 0)
  out <- capture.output(gl2bpp(x, outfile = "c3.txt", outpath = od,
                               verbose = 3))
  expect_true(any(grepl("34 loci removed", out)))
  expect_true(any(grepl("may be wrong as well", out)))
  expect_length(bpp_blocks(file.path(od, "c3.txt")), 102)
  # silent at verbose = 0
  expect_length(capture.output(gl2bpp(x, outfile = "c3.txt", outpath = od,
                                      verbose = 0)), 0)
})

test_that("gl2bpp leaves no sink or connection open", {
  # [approved v2 change 4] files are written through a connection closed on
  # exit, not through sink(); an allele that is not a nucleotide removes the
  # locus ([approved v2 change 3]) instead of stopping mid-write
  y <- platypus.gl[1:5, 1:3]
  y@loc.all[2] <- "X/Y"
  s0 <- sink.number()
  c0 <- nrow(showConnections())
  out <- capture.output(gl2bpp(y, outfile = "err.txt", outpath = tempdir(),
                               verbose = 1))
  expect_true(any(grepl("1 loci removed", out)))
  expect_equal(sink.number(), s0)
  expect_equal(nrow(showConnections()), c0)
  # an error stops the function before any file is opened
  y@loc.all[] <- "X/Y"
  expect_error(gl2bpp(y, outfile = "err.txt", outpath = tempdir(),
                      verbose = 0), "no loci remain")
  expect_equal(sink.number(), s0)
  expect_equal(nrow(showConnections()), c0)
})

test_that("whitespace in names is replaced by '_'", {
  # [approved v2 change 5]
  od <- file.path(tempdir(), "bpp_v2_ws")
  dir.create(od, showWarnings = FALSE)
  y <- platypus.gl[1:4, 1:2]
  indNames(y)[1] <- "T 27"
  pop(y) <- rep("Severn above", 4)
  out <- capture.output(gl2bpp(y, outfile = "ws.txt", imap = "ws_imap.txt",
                               outpath = od, verbose = 1))
  expect_true(any(grepl("whitespace replaced", out)))
  expect_true(any(grepl("\\^T_27 ", readLines(file.path(od, "ws.txt")))))
  expect_equal(readLines(file.path(od, "ws_imap.txt"))[1],
               "T_27 Severn_above")
  indNames(y)[2] <- "T_27"
  expect_error(gl2bpp(y, outfile = "ws.txt", outpath = od, verbose = 0),
               "individual names identical")
})

fbm_pair_bpp <- function() {
  x <- gl.compliance.check(platypus.gl[1:30, 1:60], verbose = 0)
  m <- as.matrix(x)
  m[, 5] <- NA                               # an all-NA locus
  m[, 6] <- 0L                               # a monomorphic locus
  m[pop(x) == levels(pop(x))[1], 7] <- NA    # all-NA in one population
  m[2, 20:40] <- NA                          # a poorly scored individual
  x@gen <- new("genlight", m, ploidy = ploidy(x))@gen
  x <- gl.recalc.metrics(x, verbose = 0)
  list(x = x, f = suppressWarnings(gl.gen2fbm(x, verbose = 0)))
}

test_that("gl2bpp gives identical files for gen and FBM objects", {
  skip_if_not_installed("bigstatsr")
  old <- options(bigstatsr.block.sizeGB = getOption("bigstatsr.block.sizeGB"))
  on.exit(options(old), add = TRUE)
  od <- file.path(tempdir(), "bpp_v2_fbm")
  dir.create(od, showWarnings = FALSE)
  xs <- fbm_pair_bpp()
  for (bs in c(1, 1e-6)) {
    options(bigstatsr.block.sizeGB = bs)
    for (m in 1:2) {
      set.seed(3)
      g_out <- utils::capture.output(
        gl2bpp(xs$x, method = m, outfile = "g.txt", outpath = od, verbose = 3))
      set.seed(3)
      f_out <- utils::capture.output(
        gl2bpp(xs$f, method = m, outfile = "f.txt", outpath = od, verbose = 3))
      expect_identical(readLines(file.path(od, "f.txt")),
                       readLines(file.path(od, "g.txt")))
      # [approved v2 change 6] the FBM call states the decode
      f_out <- f_out[!grepl("needs the whole genotype matrix", f_out)]
      # the two calls write to different file names
      expect_identical(sub(" file: .*$", " file:", f_out),
                       sub(" file: .*$", " file:", g_out))
    }
  }
})

test_that("gl2bpp stops above the decode limit for FBM objects", {
  # [approved v2 change 6]
  skip_if_not_installed("bigstatsr")
  old <- options(dartR_fbm_max_decode_gb = 1e-9)
  on.exit(options(old), add = TRUE)
  xs <- fbm_pair_bpp()
  expect_error(gl2bpp(xs$f, outfile = "lim.txt", outpath = tempdir(),
                      verbose = 0),
               "needs the whole genotype matrix")
})

# Newer DArT reports give both tag sequences (TrimmedSequenceRef and
# TrimmedSequenceSnp), which can differ beyond the reported SNP; gl.read.dart()
# copies TrimmedSequenceSnp into TrimmedSequence. Tag p1: one SNP at position
# 6 (C/T) whose SNP tag also differs at position 30 (C -> A). Tag p2: two SNPs
# sharing one reference tag, at 11 (T/C, SNP tag also differs at 35, T -> A)
# and at 21 (G/A, SNP tag 4 bases longer because the SNP removes the
# restriction site).
bpp_pair_fixture <- function() {
  x <- platypus.gl[1:5, 1:3]
  m <- cbind(c(0, 1, 2, NA, 0),    # p1
             c(0, 2, NA, 2, 1),    # p2, SNP at 11
             c(0, NA, 2, 2, 1))    # p2, SNP at 21
  x@gen <- new("genlight", m, ploidy = ploidy(x))@gen
  locNames(x) <- c("p1-5-C/T", "p2-10-T/C", "p2-20-G/A")
  x@loc.all <- c("C/T", "T/C", "G/A")
  r1 <- paste(rep("ACGT", 10), collapse = "")
  r2 <- paste(rep("TTTTGGGG", 5), collapse = "")
  lm <- x@other$loc.metrics
  lm$AlleleID <- c("900000011|F|0-5:C>T-5:C>T", "900000012|F|0-10:T>C-10:T>C",
                   "900000012|F|0-20:G>A-20:G>A")
  lm$TrimmedSequenceRef <- c(r1, r2, r2)
  lm$TrimmedSequenceSnp <- c(at(at(r1, 6, "T"), 30, "A"),
                             at(at(r2, 11, "C"), 35, "A"),
                             paste0(at(r2, 21, "A"), "CATG"))
  lm$TrimmedSequence <- lm$TrimmedSequenceSnp
  lm$SnpPosition <- c(5, 10, 20)
  x@other$loc.metrics <- lm
  x
}

test_that("gl2bpp writes both tag sequences of newer reports as they are", {
  # [approved v2 change 9]
  od <- file.path(tempdir(), "bpp_v2_pair")
  dir.create(od, showWarnings = FALSE)
  x <- bpp_pair_fixture()
  ids <- indNames(x)
  r1 <- paste(rep("ACGT", 10), collapse = "")
  r2 <- paste(rep("TTTTGGGG", 5), collapse = "")
  s1 <- at(at(r1, 6, "T"), 30, "A")
  out <- capture.output(gl2bpp(x, outfile = "pair.txt", outpath = od,
                               verbose = 3))
  expect_true(any(grepl("both tag sequences in the report: 3", out)))
  L <- readLines(file.path(od, "pair.txt"))
  expect_equal(L[c(1, 7)], c("5 40", "5 44"))
  bl <- bpp_blocks(file.path(od, "pair.txt"))
  # p1: the heterozygote is ambiguous at both positions where the tags differ
  expect_equal(unname(bl[[1]][ids]),
               c(r1, at(at(r1, 6, "Y"), 30, "M"), s1, strrep("N", 40), r1))
  # p2: the shorter tags are completed with N
  n4 <- "NNNN"
  r2p <- paste0(r2, n4)
  sa <- paste0(at(at(r2, 11, "C"), 35, "A"), n4)
  sb <- paste0(at(r2, 21, "A"), "CATG")
  expect_equal(unname(bl[[2]][ids]),
               c(r2p,
                 at(sa, 21, "N"),                    # 2, NA: SNP tag of 11
                 at(sb, 11, "N"),                    # NA, 2: SNP tag of 21
                 paste0(at(at(at(r2, 11, "Y"), 21, "R"), 35, "W"),
                        n4),                         # 2, 2: both SNP tags
                 strrep("N", 44)))                   # 1, 1: three tags

  # TrimmedSequence is not used when both tag sequences are given
  y <- x
  y@other$loc.metrics$TrimmedSequence <- NULL
  gl2bpp(y, outfile = "pair2.txt", outpath = od, verbose = 0)
  expect_identical(readLines(file.path(od, "pair2.txt")), L)
})

test_that("gl2bpp builds the SNP tag when a report gives no distinct one", {
  # [approved v2 change 9] a missing SNP sequence, or one identical to the
  # reference tag, is built by placing allele 2 at SnpPosition
  od <- file.path(tempdir(), "bpp_v2_pair_fb")
  dir.create(od, showWarnings = FALSE)
  x <- bpp_pair_fixture()
  ids <- indNames(x)
  r1 <- paste(rep("ACGT", 10), collapse = "")
  x@other$loc.metrics$TrimmedSequenceSnp[1] <- r1
  out <- capture.output(gl2bpp(x, outfile = "fb.txt", outpath = od,
                               verbose = 3))
  expect_true(any(grepl("SNP tag built at SnpPosition: 1", out)))
  expect_false(any(grepl("loci removed", out)))
  bl <- bpp_blocks(file.path(od, "fb.txt"))
  expect_equal(unname(bl[[1]][ids[2:3]]), c(at(r1, 6, "Y"), at(r1, 6, "T")))

  # a reference tag that does not carry allele 1 removes the tag
  x <- bpp_pair_fixture()
  x@loc.all[1] <- "T/C"
  out <- capture.output(gl2bpp(x, outfile = "bad.txt", outpath = od,
                               verbose = 1))
  expect_true(any(grepl("1 loci removed", out)))
  expect_length(bpp_blocks(file.path(od, "bad.txt")), 1)

  # without any sequence column the function stops
  x <- bpp_pair_fixture()
  x@other$loc.metrics$TrimmedSequence <- NULL
  x@other$loc.metrics$TrimmedSequenceSnp <- NULL
  expect_error(gl2bpp(x, outpath = od, verbose = 0),
               "must include the sequence of each locus")
})
