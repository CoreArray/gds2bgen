#############################################################################
#
# DESCRIPTION: test the format conversion between BGEN and GDS
#

library(RUnit)
library(SeqArray)
library(gds2bgen)


#############################################################################
# Internal functions
#

.bgen.fn <- function()
    system.file("extdata", "example.8bits.bgen", package="gds2bgen")

.node <- function(gds.fn, nm)
{
    f <- openfn.gds(gds.fn)
    on.exit(closefn.gds(f))
    read.gdsn(index.gdsn(f, nm))
}

# write a bi-allelic bgen file without the bgen library (layout v1.2, 8 bits, no
# compression or zlib); 'prob' is a list of variants, each is a matrix (2 x # of
# samples) with integers (0..255), NA for missing; 'ploidy' (1 or 2) is a list of
# the ploidy of each sample, the second row of 'prob' is not used if haploid
.write_bgen <- function(fn, prob, phased,
    ploidy=lapply(prob, function(p) rep(2L, ncol(p))), zlib=FALSE,
    chr=rep("1", length(prob)))
{
    u <- function(x, n) as.raw(x %/% 256^(seq_len(n) - 1L) %% 256)
    s <- function(x, n) c(u(nchar(x), n), charToRaw(x))
    ns <- ncol(prob[[1L]])
    r <- c(u(20, 4L), u(20, 4L), u(length(prob), 4L), u(ns, 4L),
        charToRaw("bgen"), u(8 + zlib, 4L))
    for (i in seq_along(prob))
    {
        p <- prob[[i]]
        z <- ploidy[[i]]
        miss <- is.na(p[1L, ])
        p[is.na(p)] <- 0L
        b <- c(u(ns, 4L), u(2, 2L), u(min(z), 1L), u(max(z), 1L),
            as.raw(z + 128L*miss), as.raw(phased[i]), as.raw(8L),
            as.raw(p[rbind(TRUE, z == 2L)]))
        if (zlib)
            b <- c(u(length(b), 4L), memCompress(b, "gzip"))
        r <- c(r, s("", 2L), s(paste0("rs", i), 2L), s(chr[i], 2L), u(i, 4L),
            u(2, 2L), s("A", 4L), s("G", 4L), u(length(b), 4L), b)
    }
    writeBin(r, fn)
}

# write a bgen file with any number of alleles and ploidy (layout v1.2, 8 bits, no
# compression), without the bgen library; 'vars' is a list of variants, each is a
# list of 'alleles', 'ploidy' (one for each sample), 'phased', 'prob' (a list of
# all stored integers for each sample) and the indices of missing samples 'miss'
.write_bgen_any <- function(fn, vars)
{
    u <- function(x, n) as.raw(x %/% 256^(seq_len(n) - 1L) %% 256)
    s <- function(x, n) c(u(nchar(x), n), charToRaw(x))
    ns <- length(vars[[1L]]$ploidy)
    r <- c(u(20, 4L), u(20, 4L), u(length(vars), 4L), u(ns, 4L),
        charToRaw("bgen"), u(8, 4L))
    for (i in seq_along(vars))
    {
        v <- vars[[i]]
        z <- as.integer(v$ploidy)
        b <- c(u(ns, 4L), u(length(v$alleles), 2L), u(min(z), 1L), u(max(z), 1L),
            as.raw(z + 128L*(seq_len(ns) %in% v$miss)), as.raw(v$phased),
            as.raw(8L), as.raw(unlist(v$prob)))
        r <- c(r, s("", 2L), s(paste0("rs", i), 2L), s("1", 2L), u(i, 4L),
            u(length(v$alleles), 2L), unlist(lapply(v$alleles, s, n=4L)),
            u(length(b), 4L), b)
    }
    writeBin(r, fn)
}

# read a SeqArray variable with a variant filter
.seqget <- function(gds.fn, nm, variant.sel=NULL)
{
    f <- seqOpen(gds.fn)
    on.exit(seqClose(f))
    if (!is.null(variant.sel))
        seqSetFilter(f, variant.sel=variant.sel, verbose=FALSE)
    seqGetData(f, nm)
}

.to_gds <- function(bgen.fn, ...)
{
    fn <- tempfile(fileext=".gds")
    seqBGEN2GDS(bgen.fn, fn, storage.option="ZIP_RA", ..., verbose=FALSE)
    fn
}

# the error message, or "" if no error
.error <- function(x) tryCatch({ x; "" }, error=conditionMessage)

.to_bgen <- function(gds, ...)
{
    fn <- tempfile(fileext=".bgen")
    seqGDS2BGEN(gds, fn, ..., verbose=FALSE)
    fn
}

# all variant-level data in a GDS file
.content <- function(gds.fn)
{
    nm <- c("variant.id", "position", "chromosome", "allele", "annotation/id",
        "annotation/format/DS/data", "annotation/format/DS/@data",
        "annotation/format/GP/data", "annotation/format/GP/@data")
    sapply(nm, function(s) .node(gds.fn, s), simplify=FALSE)
}

.int <- function(raw) sum(as.integer(raw) * 256^(seq_along(raw) - 1L))

# decode a bgen file without the bgen library, as the reference in the tests
# (layout v1.2, zlib, 8 bits, unphased, bi-allelic and diploid only)
.decode_bgen <- function(fn)
{
    r <- readBin(fn, "raw", file.size(fn))
    pos <- .int(r[1:4]) + 4        # the first variant data block
    nvar <- .int(r[9:12])
    nsamp <- .int(r[13:16])
    get <- function(n)
    {
        force(n)                   # 'n' may call get() as well
        v <- r[pos + seq_len(n)]
        pos <<- pos + n
        v
    }
    str <- function(n) rawToChar(get(.int(get(n))))
    ans <- list(id=character(nvar), chr=character(nvar), pos=integer(nvar),
        allele=character(nvar), het=matrix(NA_real_, nsamp, nvar),
        hom=matrix(NA_real_, nsamp, nvar))
    for (i in seq_len(nvar))
    {
        str(2L)                    # variant identifier, not used
        ans$id[i] <- str(2L)
        ans$chr[i] <- str(2L)
        ans$pos[i] <- as.integer(.int(get(4L)))
        stopifnot(.int(get(2L)) == 2L)
        a <- str(4L)
        ans$allele[i] <- paste(a, str(4L), sep=",")
        size <- .int(get(4L))
        get(4L)                    # uncompressed size, not used
        z <- as.integer(memDecompress(get(size - 4L), "gzip"))
        stopifnot(z[7:8] == 2L, z[nsamp + 9:10] == c(0L, 8L))
        miss <- z[8L + seq_len(nsamp)] >= 128L
        p <- matrix(z[-seq_len(nsamp + 10L)], nrow=2L) / 255
        p[, miss] <- NA
        ans$het[, i] <- p[2L, ]
        ans$hom[, i] <- 1 - p[1L, ] - p[2L, ]
    }
    stopifnot(pos == length(r))
    ans$dosage <- ans$het + 2*ans$hom
    # GP stored in GDS: het and hom of each variant in the adjacent columns
    ans$GP <- matrix(rbind(as.vector(t(ans$het)), as.vector(t(ans$hom))),
        ncol=nsamp)
    ans$GP <- t(ans$GP)
    ans
}

.check_equal <- function(target, current, tolerance=1e-7, msg="")
{
    target <- as.vector(target); current <- as.vector(current)
    checkIdentical(length(target), length(current), msg)
    checkIdentical(is.na(target), is.na(current), paste(msg, "(missing values)"))
    checkTrue(max(0, abs(target - current), na.rm=TRUE) <= tolerance, msg)
}

# a SeqArray file with three genotype probabilities (ref-hom, het, alt-hom)
.vcf_gds <- function(rows=NULL)
{
    vcf.fn <- tempfile(fileext=".vcf")
    on.exit(unlink(vcf.fn))
    s <- c("#CHROM POS ID REF ALT QUAL FILTER INFO FORMAT s1 s2",
        "1 10 r1 A G . . . GT:GP 0/0:1,0,0 0/1:0,1,0",
        "1 15 r2 A G . . . GT 0/0 0/1",              # no GP
        "1 20 r3 C T . . . GT:GP 1/1:0,0,1 0/0:1,0,0",
        "1 30 r4 C T . . . GT:GP 0/1:0.2,0.6,0.2 ./.:.,.,.")
    if (!is.null(rows)) s <- c(s[1L], rows)
    writeLines(c("##fileformat=VCFv4.2",
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
        '##FORMAT=<ID=GP,Number=G,Type=Float,Description="Probabilities">',
        gsub(" ", "\t", s, fixed=TRUE)), vcf.fn)
    fn <- tempfile(fileext=".gds")
    seqVCF2GDS(vcf.fn, fn, verbose=FALSE)
    fn
}


#############################################################################
# Test functions
#

test.registration <- function()
{
    # the numbers of arguments in .Call() should match the registration
    reg <- getDLLRegisteredRoutines("gds2bgen")$.Call
    num <- list()
    walk <- function(e)
    {
        if (is.call(e))
        {
            if (identical(e[[1L]], as.name(".Call")))
                num[[length(num)+1L]] <<- list(as.character(e[[2L]]), length(e)-2L)
            for (i in as.list(e)) if (!missing(i)) walk(i)
        }
    }
    for (fn in c("seqBGEN_Info", "seqBGEN2GDS", "seqGDS2BGEN"))
        walk(body(getExportedValue("gds2bgen", fn)))
    checkTrue(all(names(reg) %in% vapply(num, `[[`, "", 1L)))
    for (v in num)
        checkEquals(reg[[v[[1L]]]]$numParameters, v[[2L]], v[[1L]])
}


test.info <- function()
{
    v <- seqBGEN_Info(.bgen.fn(), verbose=FALSE)
    checkEquals(v$num.sample, 500L)
    checkEquals(v$num.variant, 199L)
    checkEquals(v$compression, "zlib")
    checkEquals(v$layout, "v1.2")
    checkEquals(v$unphased, TRUE)
    checkEquals(v$bits, 8L)
    checkEquals(c(v$ploidy.min, v$ploidy.max), c(2L, 2L))
    checkEquals(length(v$sample.id), 500L)
}


test.info.scan_ploidy <- function()
{
    # diploid only, the other components are not changed
    v0 <- seqBGEN_Info(.bgen.fn(), verbose=FALSE)
    v <- seqBGEN_Info(.bgen.fn(), scan.ploidy=TRUE, verbose=FALSE)
    checkIdentical(v[names(v) != "ploidy"], v0)
    checkEquals(v$ploidy, data.frame(min=2L, max=2L, num.variant=199L))
    checkTrue(is.null(v0[["ploidy"]]))

    # zstd and no compression
    fn <- .to_gds(.bgen.fn())
    for (s in c("zstd", "none"))
    {
        b <- .to_bgen(fn, prob.source="DS", compression=s)
        v <- seqBGEN_Info(b, scan.ploidy=TRUE, verbose=FALSE)
        checkEquals(v$ploidy, data.frame(min=2L, max=2L, num.variant=199L), s)
        unlink(b)
    }
    unlink(fn)

    # chromosome X: PAR1, non-PAR (haploid males), only males, PAR2
    p <- matrix(0L, nrow=2L, ncol=6L)
    f <- rep(2L, 6L); m <- c(1L, 1L, 1L, 2L, 2L, 2L); h <- rep(1L, 6L)
    fn <- tempfile(fileext=".bgen")
    for (z in c(FALSE, TRUE))
    {
        .write_bgen(fn, rep(list(p), 7L), phased=logical(7L),
            ploidy=list(f, f, m, m, m, h, f), zlib=z)
        v <- seqBGEN_Info(fn, verbose=FALSE)
        checkEquals(c(v$ploidy.min, v$ploidy.max), c(2L, 2L), "the first variant")
        v <- seqBGEN_Info(fn, scan.ploidy=TRUE, verbose=FALSE)
        checkEquals(c(v$ploidy.min, v$ploidy.max), c(1L, 2L), "all variants")
        checkEquals(v$ploidy, data.frame(min=c(1L, 1L, 2L), max=c(1L, 2L, 2L),
            num.variant=c(1L, 3L, 3L)))
        # a truncated file, the first variant is complete
        r <- readBin(fn, "raw", file.size(fn))
        for (n in length(r) - c(1L, 30L, 60L))
        {
            writeBin(r[seq_len(n)], fn)
            e <- .error(seqBGEN_Info(fn, scan.ploidy=TRUE, verbose=FALSE))
            checkTrue(grepl("truncated", e), "truncated")
        }
    }

    # layout v1.1: always diploid
    u <- function(x) writeBin(as.integer(x), raw(), endian="little")
    writeBin(c(u(c(20, 20, 3, 5)), charToRaw("bgen"), u(4)), fn)
    v <- seqBGEN_Info(fn, scan.ploidy=TRUE, verbose=FALSE)
    checkEquals(v$layout, "v1.1")
    checkEquals(v$ploidy, data.frame(min=2L, max=2L, num.variant=3L))
    unlink(fn)
}


test.padded_data_block <- function()
{
    # unused space between the header and the first variant data block
    fn <- .bgen.fn()
    r <- readBin(fn, "raw", file.size(fn))
    off <- .int(r[1:4])
    pad.fn <- tempfile(fileext=".bgen")
    writeBin(c(writeBin(as.integer(off + 100L), raw(), endian="little"),
        r[5:(off+4)], raw(100L), r[(off+5):length(r)]), pad.fn)
    checkIdentical(seqBGEN_Info(pad.fn, verbose=FALSE), seqBGEN_Info(fn, verbose=FALSE))
    g1 <- .to_gds(fn, prob=TRUE); g2 <- .to_gds(pad.fn, prob=TRUE)
    checkIdentical(.content(g1), .content(g2))
    unlink(c(pad.fn, g1, g2))
}


test.corrupted_file <- function()
{
    # an error instead of terminating the R session or importing wrong data
    gds.fn <- .to_gds(.bgen.fn(), prob=TRUE)
    out.fn <- tempfile(fileext=".bgen")
    on.exit(unlink(c(gds.fn, out.fn)))
    for (z in c("zlib", "zstd", "none"))
    {
        fn <- .to_bgen(gds.fn, compression=z)
        r <- readBin(fn, "raw", file.size(fn))
        unlink(fn)
        n <- length(r)
        # truncated in the last variant & in the middle
        x <- list(r[seq_len(n-1L)], r[seq_len(n-100L)], r[seq_len(n %/% 2L)])
        # overwritten bytes, not detectable without compression
        if (z != "none")
        {
            v <- r; v[seq.int(n %/% 2L, length.out=400L)] <- as.raw(0L)
            x <- c(x, list(v))
        }
        for (i in seq_along(x))
        {
            writeBin(x[[i]], out.fn)
            msg <- sprintf("compression: %s, %d", z, i)
            e <- .error(.to_gds(out.fn))
            # the file name and the variant are shown
            checkTrue(grepl(out.fn, e, fixed=TRUE), msg)
            checkTrue(grepl("at variant [0-9]+", e), msg)
            # truncated files, skip the variants before 'start'
            if (i <= 3L)
            {
                checkTrue(grepl("unexpected end of file", e), msg)
                if (i <= 2L) checkTrue(grepl("at variant 199", e), msg)
                checkIdentical(.error(.to_gds(out.fn, start=199L)), e, msg)
            }
        }
    }
}


test.invalid_file <- function()
{
    fn <- tempfile(fileext=".bgen")
    on.exit(unlink(fn, recursive=TRUE))
    check <- function(pattern, nm=fn)
    {
        for (e in c(.error(seqBGEN_Info(nm, verbose=FALSE)),
            .error(seqBGEN_Info(nm, scan.ploidy=TRUE, verbose=FALSE)),
            .error(.to_gds(nm))))
        {
            checkTrue(grepl(pattern, e), paste(pattern, "<>", e))
            checkTrue(grepl(nm, e, fixed=TRUE), "file name")
        }
    }
    check("^Can't open the file")
    file.create(fn)
    check("is empty")
    # not a bgen file
    check("is not a bgen file", seqExampleFileName("vcf"))
    check("is not a bgen file", seqExampleFileName("gds"))
    writeLines(c("##fileformat=VCFv4.2", "#CHROM"), fn)
    check("is not a bgen file")
    writeBin(raw(100L), fn)
    check("is not a bgen file")

    # truncated in the header and the sample identifiers
    r <- readBin(.bgen.fn(), "raw", file.size(.bgen.fn()))
    writeBin(r[1:10], fn)
    check("is not a bgen file")
    for (n in c(20L, 22L, 24L, 30L, 60L))
    {
        writeBin(r[seq_len(n)], fn)
        check("unexpected end of file before the first variant")
    }
    # truncated in the first variant
    writeBin(r[seq_len(.int(r[1:4]) + 4L + 10L)], fn)
    check("unexpected end of file at variant 1\\.")
    # wrong header size, and unknown layout
    v <- r; v[5:8] <- as.raw(c(1L, 0L, 0L, 0L))
    writeBin(v, fn)
    check("its header is corrupted")
    v <- r; i <- .int(r[5:8]) + 1L; v[i] <- v[i] | as.raw(0x10)
    writeBin(v, fn)
    check("^Unsupported layout version")

    # a directory
    unlink(fn); dir.create(fn)
    check("is a directory")
}


test.import <- function()
{
    ref <- .decode_bgen(.bgen.fn())
    checkTrue(anyNA(ref$dosage), "the example should have missing genotypes")

    fn <- .to_gds(.bgen.fn(), float.type="double", geno=TRUE, prob=TRUE)
    checkIdentical(.node(fn, "annotation/id"), ref$id)
    checkIdentical(.node(fn, "position"), ref$pos)
    checkIdentical(.node(fn, "allele"), ref$allele)
    checkIdentical(.node(fn, "chromosome"), sub("^0", "", ref$chr))
    .check_equal(ref$dosage, .seqget(fn, "annotation/format/DS"), msg="DS")

    # the most likely genotype, except the ties
    g <- .seqget(fn, "genotype")
    g <- g[1L,,] + g[2L,,]
    p <- list(1 - ref$het - ref$hom, ref$het, ref$hom)
    m <- pmax(p[[1L]], p[[2L]], p[[3L]])
    checkIdentical(as.vector(is.na(g)), as.vector(is.na(m)), "GT, missing values")
    for (i in 0:2)
        checkTrue(all((m - p[[i+1L]])[which(g == i)] < 1e-7), "GT")
    unlink(fn)

    # rounding errors according to the storage type
    err <- c(packed8=1/254, packed16=1/65534, single=1e-6, sp.real32=1e-6,
        sp.real64=1e-7)
    for (s in names(err))
    {
        fn <- .to_gds(.bgen.fn(), float.type=s, prob=TRUE)
        .check_equal(ref$dosage, .node(fn, "annotation/format/DS/data"),
            err[[s]] + 1e-7, paste("DS", s))
        .check_equal(ref$GP, .node(fn, "annotation/format/GP/data"),
            err[[s]] + 1e-7, paste("GP", s))
        unlink(fn)
    }
}


test.import.phased <- function()
{
    # probabilities of the reference allele on each haplotype:
    # 0|0, 0|1, 1|0, 1|1, missing, uncertain
    p1 <- cbind(c(255L, 255L), c(255L, 0L), c(0L, 255L), c(0L, 0L), c(NA, NA),
        c(204L, 51L))
    p2 <- p1[, 6:1]
    # an unphased variant: prob. of 0/0 and 0/1
    p3 <- cbind(c(255L, 0L), c(0L, 255L), c(0L, 0L), c(NA, NA), c(51L, 102L),
        c(0L, 255L))
    bgen.fn <- tempfile(fileext=".bgen")
    .write_bgen(bgen.fn, list(p1, p3, p2), phased=c(TRUE, FALSE, TRUE))
    checkIdentical(seqBGEN_Info(bgen.fn, verbose=FALSE)$unphased, FALSE)

    # expected values
    a1 <- cbind(p1[1L, ], p2[1L, ]) / 255    # P(ref) on the first haplotype
    a2 <- cbind(p1[2L, ], p2[2L, ]) / 255    # P(ref) on the second haplotype
    u <- p3 / 255
    ds <- (1 - a1) + (1 - a2)
    ds <- cbind(ds[, 1L], u[2L, ] + 2*(1 - u[1L, ] - u[2L, ]), ds[, 2L])
    het <- a1*(1 - a2) + (1 - a1)*a2
    hom <- (1 - a1)*(1 - a2)
    gp <- cbind(het[, 1L], hom[, 1L], u[2L, ], 1 - u[1L, ] - u[2L, ],
        het[, 2L], hom[, 2L])
    gt <- rbind(c(0L, 0L, 1L, 1L, NA, 0L), c(0L, 1L, 0L, 1L, NA, 1L))

    fn <- .to_gds(bgen.fn, float.type="double", geno=TRUE, prob=TRUE)
    .check_equal(ds, .node(fn, "annotation/format/DS/data"), 1e-12, "DS")
    .check_equal(gp, .node(fn, "annotation/format/GP/data"), 1e-12, "GP")
    checkEquals(as.vector(.node(fn, "annotation/format/GP/@data")), rep(2, 3L))
    g <- .seqget(fn, "genotype")
    checkEquals(as.vector(g[,,1L]), as.vector(gt), "genotype")
    checkEquals(as.vector(g[,,3L]), as.vector(gt[, 6:1]), "genotype")
    checkEquals(as.vector(colSums(g[,,2L])), c(0, 1, 2, NA, 2, 1), "genotype")
    checkEquals(as.vector(.node(fn, "phase/data")), rep(c(1, 0, 1), each=6L),
        "phase")

    # export to an unphased bgen file, and import again
    out.fn <- .to_bgen(fn, prob.source="GP", bits=24L)
    checkIdentical(seqBGEN_Info(out.fn, verbose=FALSE)$unphased, TRUE)
    fn2 <- .to_gds(out.fn, float.type="double", prob=TRUE)
    .check_equal(ds, .node(fn2, "annotation/format/DS/data"), 1e-6, "DS, export")
    .check_equal(gp, .node(fn2, "annotation/format/GP/data"), 1e-6, "GP, export")
    unlink(c(bgen.fn, fn, out.fn, fn2))
}


test.import.haploid <- function()
{
    # the first three samples are haploid: P(ref) = 1, 0, 0.2; and one missing
    p <- cbind(c(255L, 0L), c(0L, 0L), c(51L, 0L), c(NA, NA), c(0L, 255L),
        c(0L, 0L))
    z <- c(1L, 1L, 1L, 1L, 2L, 2L)
    bgen.fn <- tempfile(fileext=".bgen")
    # unphased, phased, and all samples are haploid
    .write_bgen(bgen.fn, list(p, p, p), phased=c(FALSE, TRUE, FALSE),
        ploidy=list(z, z, rep(1L, 6L)))
    ds <- cbind(c(0, 1, 0.8, NA, 1, 2), c(0, 1, 0.8, NA, 1, 2),
        c(0, 1, 0.8, NA, 1, 1))
    fn <- .to_gds(bgen.fn, float.type="double")
    .check_equal(ds, .node(fn, "annotation/format/DS/data"), 1e-12, "DS")
    unlink(fn)

    # integer genotypes: the second allele is missing, and no phase for haploid
    fn <- .to_gds(bgen.fn, geno=TRUE)
    g1 <- c(0L, 1L, 1L, NA)
    checkEquals(.seqget(fn, "genotype"), array(c(rbind(g1, NA), 0L, 1L, 1L, 1L,
        # phased: the probabilities of REF on two haplotypes are (0, 1), (0, 0)
        rbind(g1, NA), 1L, 0L, 1L, 1L,
        rbind(c(g1, 1L, 1L), NA)), dim=c(2L, 6L, 3L)), check.attributes=FALSE)
    checkEquals(as.vector(.node(fn, "phase/data")), c(rep(0, 10), 1, 1, rep(0, 6)))
    checkEquals(.seqget(fn, "$dosage_alt2"), cbind(c(g1, 1L, 2L), c(g1, 1L, 2L),
        c(g1, 1L, 1L)), check.attributes=FALSE)
    unlink(c(bgen.fn, fn))
}


test.import.multi_allelic <- function()
{
    # diploid (in the order of 00, 01, 11, 02, 12, 22), the last one is omitted
    v1 <- list(alleles=c("A", "C", "T"), ploidy=rep(2L, 5L), phased=FALSE, miss=5L,
        prob=list(c(0, 0, 0, 0, 255), c(0, 0, 0, 0, 0), c(51, 102, 0, 51, 51),
            c(0, 0, 0, 255, 0), rep(0, 5L)))
    d1 <- cbind(c(1, 0, 0.6, 0, NA), c(1, 2, 0.4, 1, NA))
    g1 <- c(1, 2, 2, 2, 0, 1, 0, 2, NA, NA)
    # haploid and diploid
    v2 <- list(alleles=c("A", "C", "T"), ploidy=c(1L, 1L, 1L, 2L, 2L), phased=FALSE,
        miss=3L, prob=list(c(0, 0), c(51, 153), c(0, 0), c(255, 0, 0, 0, 0),
            c(0, 0, 255, 0, 0)))
    d2 <- cbind(c(0, 0.6, NA, 0, 2), c(1, 0.2, NA, 0, 0))
    g2 <- c(2, NA, 1, NA, NA, NA, 0, 0, 1, 1)
    # phased, the last allele of each haplotype is omitted
    v3 <- list(alleles=c("A", "C", "T"), ploidy=c(2L, 2L, 2L, 2L, 1L), phased=TRUE,
        miss=4L, prob=list(c(0, 0, 0, 255), c(0, 255, 255, 0), c(51, 153, 204, 51),
            rep(0, 4L), c(0, 255)))
    d3 <- cbind(c(1, 1, 0.8, NA, 1), c(1, 0, 0.2, NA, 0))
    g3 <- c(2, 1, 1, 0, 1, 0, NA, NA, 1, NA)
    # five alleles, requiring 4 bits for each integer genotype; 14 of 15 values
    p <- function(i) { x <- integer(14L); x[i] <- 255L; x }
    v4 <- list(alleles=c("A", "C", "G", "T", "AT"), ploidy=rep(2L, 5L),
        phased=FALSE, miss=2L, prob=list(p(14L), p(0L), p(0L), p(11L), p(8L)))
    d4 <- rbind(c(0, 0, 1, 1), NA, c(0, 0, 0, 2), c(0, 0, 0, 1), c(1, 0, 1, 0))
    g4 <- c(3, 4, NA, NA, 4, 4, 0, 4, 1, 3)
    # bi-allelic, and no alternative allele
    v5 <- list(alleles=c("A", "G"), ploidy=rep(2L, 5L), phased=FALSE, miss=1L,
        prob=list(c(0, 0), c(255, 0), c(0, 255), c(0, 0), c(51, 153)))
    d5 <- c(NA, 0, 1, 2, 1)
    g5 <- c(NA, NA, 0, 0, 0, 1, 1, 1, 0, 1)
    v6 <- list(alleles="A", ploidy=rep(2L, 5L), phased=FALSE, miss=1L, prob=NULL)
    d6 <- c(NA, 0, 0, 0, 0)
    g6 <- c(NA, NA, rep(0, 8L))

    bgen.fn <- tempfile(fileext=".bgen")
    .write_bgen_any(bgen.fn, list(v1, v2, v3, v4, v5, v6))
    fn <- .to_gds(bgen.fn, float.type="double", geno=TRUE, prob=TRUE)
    # the same layout as the GDS file from VCF: one dosage for each ALT
    x <- .seqget(fn, "annotation/format/DS")
    checkEquals(x$length, c(2L, 2L, 2L, 4L, 1L, 1L))
    .check_equal(cbind(d1, d2, d3, d4, d5, d6), x$data, 1e-12, "DS")
    checkEquals(as.vector(.node(fn, "genotype/@data")), c(1, 1, 1, 2, 1, 1))
    g <- .seqget(fn, "genotype")
    checkEquals(as.vector(g), c(g1, g2, g3, g4, g5, g6), "genotype")
    checkEquals(as.vector(.node(fn, "phase/data")),
        c(rep(0, 10L), 1, 1, 1, 1, 0, rep(0, 15L)), "phase")
    checkEquals(.seqget(fn, "$num_allele"), c(3L, 3L, 3L, 5L, 2L, 1L))

    # export to VCF and import again
    vcf.fn <- tempfile(fileext=".vcf")
    seqGDS2VCF(fn, vcf.fn, fmt.var=character(), verbose=FALSE)
    fn2 <- tempfile(fileext=".gds")
    seqVCF2GDS(vcf.fn, fn2, verbose=FALSE)
    checkIdentical(.seqget(fn2, "allele"), .seqget(fn, "allele"), "allele")
    checkEquals(.seqget(fn2, "genotype"), g, "genotype", check.attributes=FALSE)
    checkEquals(.node(fn2, "phase/data"), .node(fn, "phase/data"), "phase")

    # in parallel
    fn3 <- .to_gds(bgen.fn, float.type="double", geno=TRUE, prob=TRUE, parallel=2L)
    for (nm in c("genotype/data", "genotype/@data", "phase/data"))
        checkIdentical(.node(fn3, nm), .node(fn, nm), nm)
    checkIdentical(.seqget(fn3, "annotation/format/DS"), x)
    unlink(c(bgen.fn, vcf.fn, fn, fn2, fn3))
}


test.import.high_ploidy <- function()
{
    # triploid: no dosage with a warning, and no integer genotype
    v1 <- list(alleles=c("A", "G"), ploidy=c(2L, 2L), phased=FALSE,
        prob=list(c(255, 0), c(0, 255)))
    v2 <- list(alleles=c("A", "G"), ploidy=c(3L, 2L), phased=FALSE,
        prob=list(c(255, 0, 0), c(0, 255)))
    bgen.fn <- tempfile(fileext=".bgen")
    .write_bgen_any(bgen.fn, list(v1, v2, v1, v2))
    for (p in c(1L, 2L))
    {
        w <- NULL
        fn <- withCallingHandlers(.to_gds(bgen.fn, float.type="double", parallel=p),
            warning=function(x) {
                w <<- c(w, conditionMessage(x)); invokeRestart("muffleWarning")
            })
        checkIdentical(length(w), 1L)
        checkTrue(grepl("ploidy > 2 in 2 variant(s)", w, fixed=TRUE), w)
        .check_equal(cbind(c(0, 1), c(NA, 1), c(0, 1), c(NA, 1)),
            .node(fn, "annotation/format/DS/data"), 1e-12, "DS")
        unlink(fn)
    }
    e <- .error(.to_gds(bgen.fn, geno=TRUE))
    checkTrue(grepl("the ploidy is 3 at variant 2 in the bgen file", e), e)
    unlink(bgen.fn)
}


test.import.layout_v1_1 <- function()
{
    # layout v1.1: 16-bit integers with a factor of 32768, zeros for missing
    u <- function(x, n) as.raw(x %/% 256^(seq_len(n) - 1L) %% 256)
    s <- function(x, n) c(u(nchar(x), n), charToRaw(x))
    p <- rbind(c(1, 0, 0), c(0, 0, 0), c(0, 1, 0), c(0, 0, 1), c(0.25, 0.5, 0.25))
    ds <- c(0, NA, 1, 2, 1)
    gt <- c(0L, 0L, 3L, 3L, 0L, 1L, 1L, 1L, 0L, 1L)    # 3 for missing in 'bit2'
    gp <- p[, -1L]; gp[2L, ] <- NA
    b <- as.raw(vapply(as.vector(t(p)) * 32768, function(x) as.integer(u(x, 2L)),
        integer(2L)))
    fn <- tempfile(fileext=".bgen")
    for (zlib in c(FALSE, TRUE))
    {
        z <- if (zlib) memCompress(b, "gzip")
        v <- function(i) c(u(5, 4L), s("", 2L), s(paste0("rs", i), 2L), s("1", 2L),
            u(i, 4L), s("A", 4L), s("G", 4L), if (zlib) c(u(length(z), 4L), z) else b)
        writeBin(c(u(20, 4L), u(20, 4L), u(2, 4L), u(5, 4L), charToRaw("bgen"),
            u(4 + zlib, 4L), v(1L), v(2L)), fn)
        g <- .to_gds(fn, float.type="double", prob=TRUE, geno=TRUE)
        .check_equal(c(ds, ds), .node(g, "annotation/format/DS/data"), 1e-7, "DS")
        .check_equal(cbind(gp, gp), .node(g, "annotation/format/GP/data"), 1e-7, "GP")
        checkEquals(as.vector(.node(g, "genotype/data")), c(gt, gt))
        unlink(g)
    }
    unlink(fn)
}


test.import.GP <- function()
{
    # seqGetData() depends on the lengths in 'GP/@data'
    ref <- .decode_bgen(.bgen.fn())
    fn <- .to_gds(.bgen.fn(), float.type="double", prob=TRUE)
    checkTrue(all(.node(fn, "annotation/format/GP/@data") == 2L))
    n <- length(ref$id)
    for (i in list(seq_len(n), 1L, 2L, 1:10, 100L, n))
    {
        v <- .seqget(fn, "annotation/format/GP", i)
        checkTrue(all(v$length == 2L))
        .check_equal(ref$GP[, rbind(2L*i - 1L, 2L*i)], v$data,
            msg=paste("GP of variants from", i[1L]))
    }
    unlink(fn)
}


test.export.GP <- function()
{
    fn <- .to_gds(.bgen.fn(), float.type="double", prob=TRUE)
    ref <- .content(fn)

    # BGEN => GDS => BGEN => GDS
    for (s in c("zlib", "zstd", "none"))
    {
        b <- .to_bgen(fn, prob.source="GP", compression=s)
        g <- .to_gds(b, float.type="double", prob=TRUE)
        v <- .content(g)
        for (nm in names(ref)[1:5]) checkIdentical(v[[nm]], ref[[nm]], paste(s, nm))
        .check_equal(ref[["annotation/format/GP/data"]],
            v[["annotation/format/GP/data"]], msg=paste("GP", s))
        unlink(c(b, g))
    }

    # GDS files from gds2bgen (<= v0.9.6): 'GP/@data' is 3 instead of 2
    f <- openfn.gds(fn, readonly=FALSE)
    n <- index.gdsn(f, "annotation/format/GP/@data")
    add.gdsn(index.gdsn(f, "annotation/format/GP"), "@data", read.gdsn(n) + 1L,
        storage="int32", replace=TRUE, visible=FALSE)
    closefn.gds(f)
    checkTrue(all(.node(fn, "annotation/format/GP/@data") == 3L))
    b <- .to_bgen(fn, prob.source="GP")
    g <- .to_gds(b, float.type="double", prob=TRUE)
    .check_equal(ref[["annotation/format/GP/data"]],
        .node(g, "annotation/format/GP/data"), msg="GP with the old lengths")
    unlink(c(fn, b, g))
}


test.export.GP_block <- function()
{
    # GP is read block by block, with the sample and variant filters
    fn <- .to_gds(.bgen.fn(), float.type="double", prob=TRUE)
    ref <- .node(fn, "annotation/format/GP/data")
    for (i in list(1:199, 50:60, c(1L, 3L, 4L, 5L, 90L, 198L, 199L), 199L))
    {
        for (j in list(1:500, c(2L, 7L, 400L), 500L))
        {
            for (n in c(1L, 3L, 1024L))
            {
                f <- seqOpen(fn)
                seqSetFilter(f, sample.sel=j, variant.sel=i, verbose=FALSE)
                b <- .to_bgen(f, prob.source="GP", block.size=n)
                seqClose(f)
                g <- .to_gds(b, float.type="double", prob=TRUE)
                .check_equal(ref[j, rbind(2L*i - 1L, 2L*i)],
                    .node(g, "annotation/format/GP/data"),
                    msg=sprintf("GP, block.size=%d", n))
                unlink(c(b, g))
            }
        }
    }
    unlink(fn)
}


test.export.compression_level <- function()
{
    gds <- .to_gds(.bgen.fn(), float.type="double", prob=TRUE)
    ref <- .content(gds)
    md5 <- function(...)
    {
        b <- .to_bgen(gds, prob.source="GP", ...)
        on.exit(unlink(b))
        unname(tools::md5sum(b))
    }
    for (v in list(list("zlib", c(1L, 6L, 9L)), list("zstd", c(1L, 17L, 22L))))
    {
        s <- NULL
        for (i in v[[2L]])
        {
            b <- .to_bgen(gds, prob.source="GP", compression=v[[1L]],
                compression.level=i)
            checkEquals(seqBGEN_Info(b, verbose=FALSE)$compression, v[[1L]])
            s <- c(s, unname(tools::md5sum(b)))
            g <- .to_gds(b, float.type="double", prob=TRUE)
            checkEquals(.content(g), ref, paste(v[[1L]], i))
            unlink(c(b, g))
        }
        # the level is used (a higher level may not be smaller for tiny blocks)
        checkTrue(s[1L] != s[3L], v[[1L]])
    }
    # default level
    checkIdentical(md5(), md5(compression.level=6))
    checkIdentical(md5(compression="zstd"),
        md5(compression="zstd", compression.level=17))
    checkIdentical(md5(compression="none"),
        md5(compression="none", compression.level=9))
    # invalid level
    for (i in list(0L, 10L, 1.5, NA_integer_, "6", 1:2))
        checkException(md5(compression.level=i), silent=TRUE)
    checkException(md5(compression="zstd", compression.level=23L), silent=TRUE)
    unlink(gds)
}


test.export.GP_with_3_prob <- function()
{
    ds <- cbind(c(0, 1), NA, c(2, 0), c(1, NA))
    fn <- .vcf_gds()
    b <- .to_bgen(fn)              # "auto" uses GP
    g <- .to_gds(b, float.type="double")
    .check_equal(ds, .node(g, "annotation/format/DS/data"))
    unlink(c(b, g))

    # with a sample and variant filter
    f <- seqOpen(fn)
    seqSetFilter(f, sample.sel=2L, variant.sel=c(1L, 3L), verbose=FALSE)
    b <- .to_bgen(f)
    seqClose(f)
    g <- .to_gds(b, float.type="double")
    .check_equal(ds[2L, c(1L, 3L)], .node(g, "annotation/format/DS/data"))
    unlink(c(fn, b, g))
}


test.export.GP_zero <- function()
{
    # three zeros for missing, but not for other GP with zeros
    row <- function(i, s) paste("1", i, paste0("r", i), "A G . . . GT:GP",
        paste0("0/0:", s[1L]), paste0("0/1:", s[2L]))
    gds <- .vcf_gds(c(row(1L, c("0,0,0", "1,0,0")), row(2L, c("0,1,0", "0,0,0")),
        "1 3 r3 A G . . . GT 0/0 0/1", row(4L, c(".,0,0", "0,0,1")),
        row(5L, c("0,0,0", "0,0,0")), row(6L, c("0,.,0", "0.5,0.5,0"))))
    ds <- cbind(c(NA, 0), c(1, NA), NA, c(0, 2), NA, c(NA, 0.5))
    for (bs in c(1L, 1024L))
    {
        b <- .to_bgen(gds, bits=16L, block.size=bs)
        g <- .to_gds(b, float.type="double")
        .check_equal(ds, .node(g, "annotation/format/DS/data"), 1e-4, "GP")
        unlink(c(b, g))
    }
    # with a sample filter
    f <- seqOpen(gds)
    seqSetFilter(f, sample.sel=2L, verbose=FALSE)
    b <- .to_bgen(f, bits=16L)
    seqClose(f)
    g <- .to_gds(b, float.type="double")
    .check_equal(ds[2L, ], .node(g, "annotation/format/DS/data"), 1e-4, "filter")
    unlink(c(gds, b, g))
}


test.export.no_alt <- function()
{
    # ALT is "." in the VCF file, i.e., only REF is stored in the GDS file
    gds <- .vcf_gds(c(
        "1 1 r1 A G . . . GT:GP 0/1:0,1,0 1/1:0,0,1",
        "1 2 r2 C . . . . GT:GP 0/0:1 ./.:.",     # one genotype only
        "1 3 r3 T . . . . GT 0/0 0/0",            # no GP
        "1 4 r4 TA T . . . GT:GP 1/1:0,0,1 0/0:1,0,0",
        "1 5 r5 G . . . . GT:GP ./.:0 0/0:1"))
    checkIdentical(.seqget(gds, "allele"), c("A,G", "C", "T", "TA,T", "G"))
    alt <- c("A,G", "C,.", "T,.", "TA,T", "G,.")
    ds <- cbind(c(1, 2), c(0, NA), c(0, 0), c(2, 0), c(NA, 0))
    check <- function(ds, alt, gds, ...)
    {
        b <- .to_bgen(gds, ...)
        g <- .to_gds(b, float.type="double")
        checkIdentical(.seqget(g, "allele"), alt)
        .check_equal(ds, .node(g, "annotation/format/DS/data"), 1e-7, "DS")
        # export again
        b2 <- .to_bgen(g, prob.source="DS")
        checkIdentical(readBin(b2, "raw", 1e5), readBin(b, "raw", 1e5))
        unlink(c(b, b2, g))
    }
    check(ds, alt, gds, prob.source="GT")
    ds[, 3L] <- NA
    for (bs in c(1L, 1024L)) check(ds, alt, gds, prob.source="GP", block.size=bs)
    # with a filter
    f <- seqOpen(gds)
    seqSetFilter(f, variant.sel=c(2L, 4L, 5L), sample.sel=2L, verbose=FALSE)
    check(ds[2L, c(2L, 4L, 5L), drop=FALSE], alt[c(2L, 4L, 5L)], f, prob.source="GP")
    seqClose(f)
    unlink(gds)

    # phred-scaled GP
    gds <- .vcf_gds(c("1 1 r1 A G . . . GT:GP 0/1:99,0,99 1/1:99,99,0",
        "1 2 r2 C . . . . GT:GP 0/0:0 ./.:."))
    check(cbind(c(1, 2), c(0, NA)), alt[1:2], gds, prob.source="GP", gp.scale="phred")
    unlink(gds)

    # multi-allelic sites are not supported
    gds <- .vcf_gds(c("1 1 r1 A . . . . GT 0/0 0/0", "1 2 r2 A G . . . GT 0/0 0/0",
        "1 3 r3 A C,T . . . GT 0/1 1/2", "1 4 r4 A C,T,G . . . GT 0/1 1/2"))
    e <- .error(.to_bgen(gds, prob.source="GT"))
    checkTrue(grepl("2 variant\\(s\\) have more than two alleles, e.g., variant.id: 3;", e))
    unlink(gds)
}


test.export.haploid <- function()
{
    # export, and get the ploidy, genotypes and dosages of the bgen file
    ex <- function(gds, ...)
    {
        b <- .to_bgen(gds, ...)
        i <- seqBGEN_Info(b, scan.ploidy=TRUE, verbose=FALSE)
        checkTrue(i$unphased)
        g <- .to_gds(b, geno=TRUE, float.type="double")
        x <- .seqget(g, "genotype"); dimnames(x) <- NULL
        d <- .node(g, "annotation/format/DS/data")
        unlink(c(b, g))
        list(ploidy=i$ploidy, geno=x, ds=d)
    }
    check <- function(geno, ds, x, tol=1e-7)
    {
        checkEquals(x$geno, geno)
        .check_equal(ds, x$ds, tol)
    }

    # from bgen: haploid and diploid, only haploid
    p <- cbind(c(255L, 0L), c(0L, 0L), c(51L, 0L), c(NA, NA), c(0L, 255L), c(0L, 0L))
    z <- c(1L, 1L, 1L, 2L, 2L, 2L)
    bgen.fn <- tempfile(fileext=".bgen")
    .write_bgen(bgen.fn, list(p, p), phased=c(FALSE, FALSE),
        ploidy=list(z, rep(1L, 6L)))
    gds <- .to_gds(bgen.fn, float.type="double", geno=TRUE, prob=TRUE)
    v <- .seqget(gds, "genotype"); dimnames(v) <- NULL
    hard <- cbind(c(0, 1, 1, NA, 1, 2), c(0, 1, 1, NA, 1, 1))
    ploidy <- data.frame(min=c(1L, 1L), max=c(1L, 2L), num.variant=c(1L, 1L))
    x <- ex(gds, prob.source="GP")
    check(v, .node(gds, "annotation/format/DS/data"), x)
    checkEquals(x$ploidy, ploidy)
    x <- ex(gds, prob.source="GT")
    check(v, hard, x)
    checkEquals(x$ploidy, ploidy)
    # haploid is unknown from dosages
    x <- ex(gds, prob.source="DS")
    checkEquals(x$ploidy, data.frame(min=2L, max=2L, num.variant=2L))
    unlink(c(bgen.fn, gds))

    # from VCF, the second sample is haploid; and three zeros for missing
    gds <- .vcf_gds(c("X 1 r1 A G . . . GT:GP 0/1:0,1,0 1:0.2,0.8",
        "X 2 r2 A G . . . GT:GP 1/1:0,0,1 0:1,0", "X 3 r3 A G . . . GT:GP 0/0:1,0,0 .:0,0",
        "X 4 r4 A . . . . GT:GP 0/0:1 0:1"))
    v <- array(c(0, 1, 1, NA, 1, 1, 0, NA, 0, 0, NA, NA, 0, 0, 0, NA), dim=c(2L, 2L, 4L))
    check(v, cbind(c(1, 1), c(2, 0), c(0, NA), c(0, 0)), ex(gds, prob.source="GT"))
    v[2L, 2L, 4L] <- 0    # unknown from GP if no ALT
    check(v, cbind(c(1, 0.8), c(2, 0), c(0, NA), c(0, 0)), ex(gds, prob.source="GP"))
    # only the haploid sample
    f <- seqOpen(gds)
    seqSetFilter(f, sample.sel=2L, variant.sel=1:2, verbose=FALSE)
    for (s in c("GP", "GT"))
        check(v[, 2L, 1:2, drop=FALSE], cbind(if (s=="GP") 0.8 else 1, 0), ex(f, prob.source=s))
    seqClose(f)
    unlink(gds)

    # from VCF, all samples are haploid: 'genotype/data' has one allele, and GP has
    # the probabilities of ref and alt
    v <- array(c(1, NA, 0, NA, 0, NA, NA, NA), dim=c(2L, 2L, 2L))
    gds <- .vcf_gds(c("Y 1 r1 A G . . . GT:GP 1:0.2,0.8 0:1,0",
        "Y 2 r2 A G . . . GT:GP 0:1,0 .:.,."))
    for (s in c("GP", "GT"))
    {
        x <- ex(gds, prob.source=s)
        check(v, cbind(c(if (s=="GP") 0.8 else 1, 0), c(0, NA)), x)
        checkEquals(x$ploidy, data.frame(min=1L, max=1L, num.variant=2L))
    }
    unlink(gds)
    # phred-scaled
    gds <- .vcf_gds(c("X 1 r1 A G . . . GT:GP 0/1:99,0,99 1:99,0",
        "Y 2 r2 A G . . . GT:GP 0:0,99 1:3.0103,3.0103"))
    x <- ex(gds, prob.source="GP", gp.scale="phred", bits=16L)
    .check_equal(cbind(c(1, 1), c(0, 0.5)), x$ds, 1e-4, "phred")
    checkEquals(x$ploidy, ploidy)
    unlink(gds)
}


test.export.phased <- function()
{
    row <- function(i, ...) paste("1", i, paste0("r", i), "A G . . . GT", ...)
    gds <- .vcf_gds(c(row(1L, "0|1", "1|0"), row(2L, "1|1", ".|."),
        row(3L, "0/1", "1|0"),        # unphased
        row(4L, "0/0", "0|1"),        # no need to phase a homozygous genotype
        row(5L, "1|0", "1"),          # haploid
        row(6L, "0/0", "1/1")))
    v <- .seqget(gds, "genotype"); dimnames(v) <- NULL
    v[, 2L, 3L] <- 0:1    # no order of the alleles if unphased
    w <- NULL
    for (bs in c(1L, 4L, 1024L))
    {
        b <- withCallingHandlers(.to_bgen(gds, phased=TRUE, bits=1L, block.size=bs),
            warning=function(x) {
                w <<- conditionMessage(x); invokeRestart("muffleWarning")
            })
        checkTrue(grepl("^1 of 6 variant", w), w)
        checkIdentical(seqBGEN_Info(b, verbose=FALSE)$unphased, FALSE)
        g <- .to_gds(b, geno=TRUE)
        x <- .seqget(g, "genotype"); dimnames(x) <- NULL
        checkEquals(x, v, "genotype")
        checkEquals(.node(g, "phase/data"), cbind(1, 1, 0, 1, c(1, 0), 1), "phase")
        # export again
        f <- seqOpen(g)
        seqSetFilter(f, variant.sel=c(1L, 2L, 4L, 5L), verbose=FALSE)
        b2 <- .to_bgen(f, phased=TRUE, prob.source="GT")
        seqClose(f)
        g2 <- .to_gds(b2, geno=TRUE)
        x <- .seqget(g2, "genotype"); dimnames(x) <- NULL
        checkEquals(x, v[,, c(1L, 2L, 4L, 5L)], "genotype")
        unlink(c(b, g, b2, g2))
    }

    # unphased by default
    b <- .to_bgen(gds, prob.source="GT")
    checkIdentical(seqBGEN_Info(b, verbose=FALSE)$unphased, TRUE)
    g <- .to_gds(b, geno=TRUE)
    checkEquals(sum(.node(g, "phase/data")), 0)
    checkEquals(colSums(.seqget(g, "genotype")), colSums(v), check.attributes=FALSE)
    unlink(c(b, g))

    # the phase is not available
    checkTrue(grepl("requires prob.source=\"GT\"",
        .error(.to_bgen(gds, prob.source="GP", phased=TRUE)), fixed=TRUE))
    unlink(gds)
    gds <- .to_gds(.bgen.fn())
    checkException(.to_bgen(gds, phased=TRUE), silent=TRUE)
    unlink(gds)

    # all samples are haploid
    gds <- .vcf_gds(c("Y 1 r1 A G . . . GT 0 1", "Y 2 r2 A G . . . GT 1 ."))
    b <- .to_bgen(gds, phased=TRUE)
    g <- .to_gds(b, geno=TRUE)
    checkEquals(as.vector(.seqget(g, "genotype")), c(0, NA, 1, NA, 1, NA, NA, NA))
    unlink(c(gds, b, g))
}


test.export.high_ploidy <- function()
{
    # GP of triploid samples is written as missing with a warning
    v1 <- list(alleles=c("A", "G"), ploidy=c(2L, 1L, 2L), phased=FALSE,
        prob=list(c(255, 0), 0, c(0, 255)))
    v2 <- list(alleles=c("A", "G"), ploidy=c(3L, 1L, 2L), phased=FALSE,
        prob=list(c(0, 255, 0), 0, c(0, 0)))
    bgen.fn <- tempfile(fileext=".bgen")
    .write_bgen_any(bgen.fn, list(v1, v2))
    gds <- suppressWarnings(.to_gds(bgen.fn, prob=TRUE, float.type="double"))
    w <- NULL
    b <- withCallingHandlers(.to_bgen(gds, prob.source="GP"), warning=function(x) {
        w <<- c(w, conditionMessage(x)); invokeRestart("muffleWarning")
    })
    checkTrue(length(w)==1L && grepl("in 1 variant(s)", w, fixed=TRUE), w)
    g <- .to_gds(b, float.type="double")
    .check_equal(cbind(c(0, 1, 1), c(NA, 1, 2)), .node(g, "annotation/format/DS/data"))
    unlink(c(bgen.fn, gds, b, g))

    # alleles not in 'genotype/data'
    gds <- .vcf_gds(c("1 1 r1 A G . . . GT 0/1 0/0", "1 2 r2 A G . . . GT 0/1/1 0/0"))
    e <- .error(.to_bgen(gds, prob.source="GT"))
    checkTrue(grepl("^1 genotype\\(s\\) have more than 2 allele.*variant.id: 2;", e), e)
    # not selected
    f <- seqOpen(gds)
    seqSetFilter(f, variant.sel=1L, verbose=FALSE)
    b <- .to_bgen(f, prob.source="GT")
    seqSetFilter(f, sample.sel=2L, variant.sel=1:2, verbose=FALSE)
    b <- c(b, .to_bgen(f, prob.source="GT"))
    seqClose(f)
    unlink(c(gds, b))
    # haploid followed by diploid
    gds <- .vcf_gds(c("X 1 r1 A G . . . GT 0 1", "X 2 r2 A G . . . GT 0/1 0"))
    e <- .error(.to_bgen(gds, prob.source="GT"))
    checkTrue(grepl("have more than 1 allele", e), e)
    unlink(gds)
}


test.export.GP_phred <- function()
{
    x <- cbind(c(0, 20, 40), c(30, 0, 30), c(50, 20, 0), c(0, 0, 0),
        c(0, 0.5, 0.9), c(12, 10, 400))    # 3 x 6, two samples per variant
    p <- apply(10^(-x/10), 2L, function(v) v / sum(v))
    ds <- matrix(p[2L, ] + 2*p[3L, ], nrow=2L)
    s <- apply(x, 2L, paste, collapse=",")
    row <- function(i, s) paste("1", i, paste0("r", i), "A G . . . GT:GP",
        paste0("0/0:", s[1L]), paste0("0/1:", s[2L]))
    err <- function(...) tryCatch(seqGDS2BGEN(..., verbose=FALSE),
        error=conditionMessage)

    # the second variant has no GP, the last one has a missing value
    gds <- .vcf_gds(c(row(1L, s[1:2]), "1 2 r2 A G . . . GT 0/0 0/1",
        row(3L, s[3:4]), row(4L, s[5:6]), row(5L, c(s[1L], ".,.,."))))
    v <- cbind(ds[, 1L], NA, ds[, 2:3], c(ds[1L], NA))
    for (bs in c(1L, 2L, 1024L))
    {
        b <- .to_bgen(gds, gp.scale="phred", bits=16L, block.size=bs)
        g <- .to_gds(b, float.type="double")
        .check_equal(v, .node(g, "annotation/format/DS/data"), 1e-4, "phred")
        unlink(c(b, g))
    }
    # with a sample and variant filter
    f <- seqOpen(gds)
    seqSetFilter(f, sample.sel=2L, variant.sel=c(3L, 5L), verbose=FALSE)
    b <- .to_bgen(f, gp.scale="phred", bits=16L)
    g <- .to_gds(b, float.type="double")
    .check_equal(v[2L, c(3L, 5L)], .node(g, "annotation/format/DS/data"), 1e-4)
    seqClose(f)
    unlink(c(b, g))
    # show the scale of GP
    b <- tempfile(fileext=".bgen")
    s <- capture.output(seqGDS2BGEN(gds, b, gp.scale="phred"))
    checkTrue(any(grepl("GP scale: phred", s, fixed=TRUE)))
    unlink(b)
    # an error by default, no output file
    m <- err(gds, b)
    checkTrue(grepl("variant.id: 1. .*gp.scale=\"phred\"", m), m)
    checkTrue(!file.exists(b))
    unlink(gds)

    # only the ref-hom value is out of range, and in the second variant
    gds <- .vcf_gds(c(row(1L, c("1,0,0", "0,1,0")), row(2L, c("0,1,0", "30,0,1"))))
    m <- err(gds, b)
    checkTrue(grepl("variant.id: 2.", m, fixed=TRUE), m)
    unlink(c(gds, b))
    # negative values, e.g., log10-scaled
    gds <- .vcf_gds(row(1L, c("-0.01,-1.5,-3", "-2,-0.01,-2")))
    checkTrue(grepl("between 0 and 1", err(gds, b)))
    checkTrue(grepl("negative", err(gds, b, gp.scale="phred")))
    unlink(gds)
    # two values per sample from seqBGEN2GDS()
    gds <- .to_gds(.bgen.fn(), prob=TRUE)
    m <- err(gds, b, gp.scale="phred")
    checkTrue(grepl("three values", m), m)
    checkTrue(!file.exists(b))
    unlink(gds)
}


test.export.DS_GT <- function()
{
    fn <- .to_gds(.bgen.fn(), float.type="double", geno=TRUE)
    ds <- .node(fn, "annotation/format/DS/data")
    gt <- .seqget(fn, "genotype")
    for (s in c("DS", "GT"))
    {
        b <- .to_bgen(fn, prob.source=s, bits=16L)
        g <- .to_gds(b, float.type="double")
        v <- if (s == "DS") ds else gt[1L,,] + gt[2L,,]
        .check_equal(v, .node(g, "annotation/format/DS/data"), 1e-4, s)
        unlink(c(b, g))
    }
    unlink(fn)
}


test.export.DS_absent <- function()
{
    # GDS from VCF, no DS in some variants
    vcf <- function(ds, number="A")
    {
        fn <- tempfile(fileext=".vcf"); on.exit(unlink(fn))
        n <- length(ds)
        writeLines(c("##fileformat=VCFv4.2",
            "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">",
            paste0("##FORMAT=<ID=DS,Number=", number, ",Type=Float,Description=\"DS\">"),
            paste(c("#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO",
                "FORMAT", "s1", "s2", "s3"), collapse="\t"),
            vapply(seq_len(n), function(i) {
                v <- ds[[i]]
                paste(c("1", i, paste0("rs", i), "A", "G", ".", ".", ".",
                    if (is.null(v)) c("GT", rep("0/1", 3L))
                    else c("GT:DS", paste0("0/1:", v))), collapse="\t")
            }, "")), fn)
        gds <- tempfile(fileext=".gds")
        seqVCF2GDS(fn, gds, verbose=FALSE)
        gds
    }
    ds <- list(NULL, c("0", "1", "2"), NULL, NULL, c("0.5", ".", "1.5"), NULL)
    v <- cbind(NA, c(0, 1, 2), NA, NA, c(0.5, NA, 1.5), NA)
    msg <- function(expr)
    {
        m <- NULL
        withCallingHandlers(expr, warning=function(w) {
            m <<- c(m, conditionMessage(w)); invokeRestart("muffleWarning") })
        m
    }
    chk <- function(gds, dosage, n.absent, ...)
    {
        b <- tempfile(fileext=".bgen")
        m <- msg(seqGDS2BGEN(gds, b, prob.source="DS", bits=16L, ..., verbose=FALSE))
        checkEquals(length(m), as.integer(n.absent > 0L), "the number of warnings")
        if (n.absent > 0L)
            checkTrue(grepl(paste(n.absent, "of", ncol(dosage), "variant"), m), m)
        fn <- .to_gds(b, float.type="double")
        .check_equal(dosage, .node(fn, "annotation/format/DS/data"), 1e-4, "DS")
        unlink(c(b, fn))
    }

    g <- vcf(ds)
    for (bs in c(1L, 2L, 4L, 1024L)) chk(g, v, 4L, block.size=bs)
    # with filters
    f <- seqOpen(g)
    seqSetFilter(f, variant.sel=c(2L, 3L, 5L), sample.sel=c(1L, 3L), verbose=FALSE)
    chk(f, v[c(1L, 3L), c(2L, 3L, 5L)], 1L)
    seqSetFilter(f, variant.sel=1:3, sample.sel=2L, verbose=FALSE)
    chk(f, v[2L, 1:3, drop=FALSE], 2L)
    seqSetFilter(f, variant.sel=c(2L, 5L), sample.sel=1:3, verbose=FALSE)
    chk(f, v[, c(2L, 5L)], 0L)
    seqClose(f)
    unlink(g)
    # no DS in all variants
    g <- vcf(list(NULL, NULL))
    b <- tempfile(fileext=".bgen")
    m <- msg(seqGDS2BGEN(g, b, prob.source="DS", verbose=FALSE))
    checkTrue(length(m)==1L && grepl("2 of 2 variant", m), m)
    fn <- .to_gds(b)
    checkTrue(all(is.na(.node(fn, "annotation/format/DS/data"))))
    unlink(c(g, b, fn))

    # more than one dosage, no output file
    g <- vcf(list(c("0", "1", "2"), c("0,1", "1", "2")), number=".")
    b <- tempfile(fileext=".bgen")
    m <- tryCatch(seqGDS2BGEN(g, b, prob.source="DS", verbose=FALSE),
        error=conditionMessage)
    checkTrue(grepl("variant.id: 2", m, fixed=TRUE), m)
    checkTrue(!file.exists(b))
    unlink(g)
}


test.export.auto <- function()
{
    # GDS from VCF with GP and DS in the header; NULL for no data
    vcf <- function(gp, ds)
    {
        fn <- tempfile(fileext=".vcf"); on.exit(unlink(fn))
        writeLines(c("##fileformat=VCFv4.3",
            "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">",
            "##FORMAT=<ID=GP,Number=G,Type=Float,Description=\"GP\">",
            "##FORMAT=<ID=DS,Number=A,Type=Float,Description=\"DS\">",
            paste(c("#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO",
                "FORMAT", "s1", "s2"), collapse="\t"),
            vapply(seq_along(gp), function(i) {
                g <- c("0/1", "1/1")
                if (!is.null(gp[[i]])) g <- paste(g, gp[[i]], sep=":")
                if (!is.null(ds[[i]])) g <- paste(g, ds[[i]], sep=":")
                paste(c("1", i, paste0("rs", i), "A", "G", ".", ".", ".",
                    paste(c("GT", if (!is.null(gp[[i]])) "GP",
                        if (!is.null(ds[[i]])) "DS"), collapse=":"), g), collapse="\t")
            }, "")), fn)
        gds <- tempfile(fileext=".gds")
        seqVCF2GDS(fn, gds, verbose=FALSE)
        gds
    }
    # the source shown in the output, the dosages in the bgen file, and warnings
    check <- function(gds, source, ds, warn=NULL, ...)
    {
        b <- tempfile(fileext=".bgen")
        w <- NULL
        s <- capture.output(withCallingHandlers(seqGDS2BGEN(gds, b, bits=16L, ...),
            warning=function(x) {
                w <<- c(w, conditionMessage(x)); invokeRestart("muffleWarning")
            }))
        checkTrue(any(grepl(paste0("probability source: ", source, " "), s)), source)
        g <- .to_gds(b, float.type="double")
        .check_equal(ds, .node(g, "annotation/format/DS/data"), 1e-4, source)
        checkIdentical(length(w), length(warn), "warning")
        if (!is.null(warn)) checkTrue(grepl(warn, w, fixed=TRUE), w)
        unlink(c(b, g))
    }
    gp <- c("0.2,0.8,0", "0,0,1"); ds <- c("0.6", "1.9")
    no <- list(NULL, NULL); gt <- cbind(c(1, 2), c(1, 2))

    # only defined in the header, or all values are missing
    for (v in list(NULL, c(".", "."), c(".,.,.", ".,.,.")))
    {
        g <- vcf(list(v, v), no)
        check(g, "GT", gt)
        unlink(g)
        g <- vcf(list(v, v), list(ds, ds))
        check(g, "DS", cbind(c(0.6, 1.9), c(0.6, 1.9)))
        unlink(g)
    }
    g <- vcf(no, list(c(".", "."), NULL))
    check(g, "GT", gt)
    # GP is used if it is specified
    check(g, "GP", matrix(NA_real_, 2L, 2L), "GP' for 2 of 2 variant", prob.source="GP")
    unlink(g)

    # GP in some variants, and with a filter
    g <- vcf(list(NULL, gp, c(".,.,.", "0,0,1")), list(ds, NULL, NULL))
    check(g, "GP", cbind(NA, c(0.8, 2), c(NA, 2)), "GP' for 1 of 3 variant")
    f <- seqOpen(g)
    seqSetFilter(f, variant.sel=2:3, verbose=FALSE)
    check(f, "GP", cbind(c(0.8, 2), c(NA, 2)))
    seqSetFilter(f, variant.sel=1L, verbose=FALSE)
    check(f, "DS", cbind(c(0.6, 1.9)))
    seqSetFilter(f, variant.sel=3L, sample.sel=1L, verbose=FALSE)
    check(f, "GT", matrix(1))
    seqClose(f)
    unlink(g)

    # the first one is used if all values are missing in GP and DS without GT
    b <- tempfile(fileext=".bgen")
    .write_bgen(b, list(matrix(NA_integer_, 2L, 3L)), phased=FALSE)
    g <- .to_gds(b, prob=TRUE)
    check(g, "GP", matrix(NA_real_, 3L, 1L))
    unlink(c(b, g))
}


test.export.DS_GT_block <- function()
{
    # DS and GT are processed block by block, with the sample and variant filters
    fn <- .to_gds(.bgen.fn(), float.type="double", geno=TRUE)
    gt <- .seqget(fn, "genotype")
    ref <- list(DS=.node(fn, "annotation/format/DS/data"), GT=gt[1L,,] + gt[2L,,])
    for (s in names(ref))
    {
        for (i in list(1:199, c(1L, 3L, 4L, 5L, 90L, 198L, 199L), 199L))
        {
            for (j in list(1:500, c(2L, 7L, 400L)))
            {
                for (n in c(1L, 3L, 1024L))
                {
                    f <- seqOpen(fn)
                    seqSetFilter(f, sample.sel=j, variant.sel=i, verbose=FALSE)
                    b <- .to_bgen(f, prob.source=s, bits=16L, block.size=n)
                    seqClose(f)
                    g <- .to_gds(b, float.type="double")
                    .check_equal(ref[[s]][j, i], .node(g,
                        "annotation/format/DS/data"), 1e-4,
                        sprintf("%s, block.size=%d", s, n))
                    unlink(c(b, g))
                }
            }
        }
    }
    unlink(fn)
}


test.start_count <- function()
{
    # the skipped variants, for each type of data block
    fn <- .to_gds(.bgen.fn(), float.type="double", prob=TRUE)
    for (s in c("zlib", "zstd", "none"))
    {
        b <- .to_bgen(fn, compression=s)
        g <- .to_gds(b, prob=TRUE)
        ref <- .content(g)
        for (st in c(2L, 100L, 197L))
        {
            g2 <- .to_gds(b, prob=TRUE, start=st, count=3L)
            v <- .content(g2)
            i <- st:(st+2L)
            msg <- paste(s, "start =", st)
            for (nm in names(ref)[1:5])
                checkIdentical(as.vector(v[[nm]]), as.vector(ref[[nm]][i]), msg)
            checkIdentical(v[["annotation/format/DS/data"]],
                ref[["annotation/format/DS/data"]][, i], msg)
            checkIdentical(v[["annotation/format/GP/data"]],
                ref[["annotation/format/GP/data"]][, rbind(2L*i - 1L, 2L*i)], msg)
            unlink(g2)
        }
        unlink(c(b, g))
    }
    unlink(fn)
}


test.start_count.range <- function()
{
    # 199 variants in the example
    np <- if (.Platform$OS.type == "windows") 1L else 1:2
    fn <- tempfile(fileext=".gds")
    run <- function(...)
    {
        tryCatch({
            seqBGEN2GDS(.bgen.fn(), fn, storage.option="ZIP_RA", ..., verbose=FALSE)
            .node(fn, "variant.id")
        }, error=conditionMessage)
    }
    for (n in np)
    {
        # out of range: a clear message without creating the output file
        for (st in c(-1L, 0L, 200L))
            checkTrue(grepl("^'start' .* between 1 and", run(start=st, parallel=n)))
        checkTrue(grepl("^'count' \\(200\\)", run(count=200L, parallel=n)))
        checkTrue(grepl("^'count' \\(6\\)", run(start=195L, count=6L, parallel=n)))
        checkTrue(!file.exists(fn))
        # the last variants
        checkIdentical(run(start=195L, count=5L, parallel=n), 195:199)
        checkIdentical(run(start=195L, parallel=n), 195:199)
        checkIdentical(run(start=199L, count=1L), 199L)
        checkIdentical(run(count=199L, parallel=n), 1:199)
        unlink(fn)
    }
}


test.parallel <- function()
{
    # no forking on Windows
    if (.Platform$OS.type == "windows") return(invisible())
    fn <- .to_gds(.bgen.fn(), float.type="double", prob=TRUE)
    b <- .to_bgen(fn, compression="none")
    for (s in c(.bgen.fn(), b))
    {
        g1 <- .to_gds(s, prob=TRUE)
        g2 <- .to_gds(s, prob=TRUE, parallel=2L)
        checkIdentical(.content(g1), .content(g2), basename(s))
        unlink(c(g1, g2))
    }
    unlink(c(fn, b))
}


test.parallel.split <- function()
{
    # each variant should be assigned to exactly one process
    for (n in c(2:60, 199L, 1000L, 4097L))
    {
        for (p in 2:min(n, 16L))
        {
            for (st in c(1L, 7L, 1000L, 200001L))
            {
                v <- gds2bgen:::.split_variant(n, p, st)
                i <- unlist(mapply(function(s, k) s + seq_len(k) - 1, v[[1L]],
                    v[[2L]], SIMPLIFY=FALSE))
                msg <- sprintf("count=%d, pnum=%d, start=%d", n, p, st)
                checkEquals(i, seq.int(st, length.out=n), msg)
                checkTrue(all(v[[1L]] >= st & v[[1L]] < st + n), msg)
            }
        }
    }
}


test.ignore_chr_prefix <- function()
{
    # the chromosome is "01" in the example
    np <- if (.Platform$OS.type == "windows") 1L else 1:2
    for (n in np)
    {
        for (v in list(list("XX", "01"), list("0", "1"), list(c("chr", "0"), "1")))
        {
            fn <- .to_gds(.bgen.fn(), ignore.chr.prefix=v[[1L]], parallel=n)
            checkIdentical(unique(.node(fn, "chromosome")), v[[2L]],
                sprintf("prefix: %s, parallel: %d", v[[1L]][1L], n))
            unlink(fn)
        }
    }

    # remove all prefixes, but the chromosome should not be empty
    p <- matrix(0L, nrow=2L, ncol=3L)
    bgen.fn <- tempfile(fileext=".bgen")
    chr <- c("chr01", "CHR0", "0", "00", "chrX", "chr", "10", "001", "chr10_alt")
    .write_bgen(bgen.fn, rep(list(p), length(chr)), phased=logical(length(chr)),
        chr=chr)
    v <- c("1", "0", "0", "0", "X", "chr", "10", "1", "10_alt")
    for (s in list(c("chr", "0"), c("0", "chr"), c("", "0", "chr")))
    {
        fn <- .to_gds(bgen.fn, ignore.chr.prefix=s)
        checkIdentical(.node(fn, "chromosome"), v, paste(s, collapse=","))
        unlink(fn)
    }
    fn <- .to_gds(bgen.fn, ignore.chr.prefix="")
    checkIdentical(.node(fn, "chromosome"), chr, "no prefix")
    unlink(c(bgen.fn, fn))
}


test.path_expand <- function()
{
    # the path of the temporary folder relative to the home directory, without
    # writing any file to the home directory
    if (.Platform$OS.type == "windows" || !dir.exists("~")) return(invisible())
    d <- strsplit(normalizePath("~"), "/", fixed=TRUE)[[1L]]
    tmp <- function(ext) paste0("~/", strrep("../", sum(d != "")),
        sub("^/", "", tempfile(tmpdir=normalizePath(tempdir()), fileext=ext)))
    b <- tmp(".bgen"); g <- tmp(".gds"); b2 <- tmp(".bgen")
    file.copy(.bgen.fn(), b)
    checkIdentical(seqBGEN_Info(b, scan.ploidy=TRUE, verbose=FALSE),
        seqBGEN_Info(.bgen.fn(), scan.ploidy=TRUE, verbose=FALSE))
    ref <- .to_gds(.bgen.fn())
    for (n in 1:2)
    {
        seqBGEN2GDS(b, g, storage.option="ZIP_RA", parallel=n, verbose=FALSE)
        checkIdentical(.node(g, "annotation/format/DS/data"),
            .node(ref, "annotation/format/DS/data"))
        unlink(g)
    }
    seqGDS2BGEN(ref, b2, verbose=FALSE)
    checkEquals(seqBGEN_Info(b2, verbose=FALSE)$num.variant, 199L)
    unlink(c(b, b2, ref))
}
