# ===========================================================================
#
# gds2bgen.r: format conversion between GDS and BGEN
#
# Copyright (C) 2018-2025    Xiuwen Zheng (zhengxwen@gmail.com)
#
# This is free software: you can redistribute it and/or modify it
# under the terms of the GNU General Public License Version 3 as
# published by the Free Software Foundation.
#
# gds2bgen is distributed in the hope that it will be useful, but
# WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License along
# with gds2bgen.
# If not, see <http://www.gnu.org/licenses/>.

#############################################################
# Internal functions
#

.cat <- function(...) cat(..., "\n", sep="")

tm <- function() strftime(Sys.time(), "%Y-%m-%d %H:%M:%S")

# whether the installed gdsfmt supports the storage type, by creating a node in
# a temporary file (the version number of gdsfmt is not sufficient)
.support_storage <- function(storage, ...)
{
    fn <- tempfile(fileext=".gds")
    f <- createfn.gds(fn)
    on.exit({ closefn.gds(f); unlink(fn, force=TRUE) })
    tryCatch({
        add.gdsn(f, "x", c(0, 1), storage=storage, ...)
        TRUE
    }, error=function(e) FALSE)
}

# split the variants into 'pnum' parts, in multiples of 8 except the end; each
# part begins where the previous one ends, so no variant is lost or duplicated;
# the start of an empty part is still within the range
.split_variant <- function(count, pnum, start)
{
    end <- pmin(ceiling(count * seq_len(pnum) / pnum / 8) * 8, count)
    end[pnum] <- count
    st <- c(0, end[-pnum])
    list(start + pmin(st, count - 1), end - st)
}


# show the ploidy or the range of ploidy
.ploidy_text <- function(p.min, p.max)
{
    if (p.min == p.max) p.min else paste0("[", p.min, ", ", p.max, "]")
}

# the note for the ploidy if other variants are not checked
.ploidy_note <- function(info)
{
    if (info$layout=="v1.2" && info$num.variant>1L) " (first variant only)" else ""
}


#############################################################
# Get bgen file information
#
seqBGEN_Info <- function(bgen.fn=NULL, scan.ploidy=FALSE, verbose=TRUE)
{
    # check
    stopifnot(is.null(bgen.fn) | is.character(bgen.fn))
    stopifnot(is.logical(scan.ploidy), length(scan.ploidy)==1L, !is.na(scan.ploidy))
    if (is.null(bgen.fn))
        return(.Call(SEQ_BGEN_Info, NULL))

    stopifnot(length(bgen.fn)==1L, !is.na(bgen.fn))
    bgen.fn <- path.expand(bgen.fn)
    if (dir.exists(bgen.fn)) stop("'", bgen.fn, "' is a directory.")
    rv <- .Call(SEQ_BGEN_Info, bgen.fn)
    names(rv) <- c("num.sample", "num.variant", "compression", "layout",
        "unphased", "bits", "ploidy.min", "ploidy.max", "sample.id")
    if (verbose)
    {
        .cat("File: ", normalizePath(bgen.fn))
        .cat("# of samples: ", rv$num.sample)
        .cat("# of variants: ", rv$num.variant)
        .cat("Compression method: ", rv$compression)
        .cat("Layout version: ", rv$layout)
        .cat("Unphased: ", rv$unphased)
        .cat("# of bits: ", rv$bits)
        if (scan.ploidy) .cat("Scanning the ploidy of variants:")
    }
    if (scan.ploidy)
    {
        p <- .Call(SEQ_BGEN_Ploidy, bgen.fn, verbose)
        names(p) <- c("min", "max", "num.variant")
        rv$ploidy <- p <- as.data.frame(p)
        if (nrow(p) > 0L)
        {
            # all variants instead of the first one
            rv$ploidy.min <- min(p$min)
            rv$ploidy.max <- max(p$max)
        }
    }
    if (verbose)
    {
        .cat("Ploidy: ", .ploidy_text(rv$ploidy.min, rv$ploidy.max),
            if (!scan.ploidy) .ploidy_note(rv))
        if (scan.ploidy)
        {
            for (i in seq_len(nrow(p)))
            {
                .cat("    ", .ploidy_text(p$min[i], p$max[i]), ": ",
                    p$num.variant[i], " variant", if (p$num.variant[i] > 1L) "s")
            }
        }
       	cat("Sample id: ")
        if (is.null(rv$sample.id))
        {
            cat("<anonymized>\n")
        } else {
            if (length(rv$sample.id) > 4L)
                cat(c(rv$sample.id[seq_len(4L)], "..."), sep=", ")
            else
                cat(rv$sample.id, sep=", ")
            cat("\n")
        }
    }
    invisible(rv)
}



#############################################################
# Format conversion from BGEN to GDS
#
seqBGEN2GDS <- function(bgen.fn, out.fn, storage.option="LZMA_RA", float.type=
    c("packed8", "packed16", "single", "double", "sp.real8u", "sp.real16u",
    "sp.real32", "sp.real64"),
    geno=FALSE, dosage=TRUE, prob=FALSE, ignore.chr.prefix=c("chr", "0"),
    start=1L, count=-1L, sample.id=NULL, optimize=TRUE, digest=TRUE, parallel=FALSE,
    verbose=TRUE)
{
    # check
    stopifnot(is.character(bgen.fn), length(bgen.fn)==1L)
    stopifnot(is.character(out.fn), length(out.fn)==1L)
    bgen.fn[1L] <- path.expand(bgen.fn)    # keep the attribute 'progress'
    out.fn <- path.expand(out.fn)
    float.type <- match.arg(float.type)
    if (float.type %in% c("sp.real8u", "sp.real16u"))
    {
        if (!.support_storage(float.type, scale=1/127))
        {
            stop("float.type='", float.type, "' is not supported by the installed ",
                "gdsfmt (v", packageVersion("gdsfmt"), "), please use another ",
                "'float.type', e.g., 'packed8'.")
        }
    }
    if (is.character(storage.option))
    {
        storage.option <- seqStorageOption(storage.option)
        s1 <- switch(float.type,
            packed8  = "packedreal8u:offset=0,scale=1/127",
            packed16 = "packedreal16u:offset=0,scale=1/32767",
            single   = "float32",
            double   = "float64",
            sp.real8u  = "sp.real8u:scale=1/127",
            sp.real16u = "sp.real16u:scale=1/32767",
            sp.real32  = "sp.real32",
            sp.real64  = "sp.real64")
        s2 <- switch(float.type,
            packed8  = "packedreal8u:offset=0,scale=1/254",
            packed16 = "packedreal16u:offset=0,scale=1/65534",
            single   = "float32",
            double   = "float64",
            sp.real8u  = "sp.real8u:scale=1/254",
            sp.real16u = "sp.real16u:scale=1/65534",
            sp.real32  = "sp.real32",
            sp.real64  = "sp.real64")
		storage.option$mode <- c(
			`annotation/format/DS`=s1,
			`annotation/format/GP`=s2
		)
    }
    stopifnot(inherits(storage.option, "SeqGDSStorageClass"))
    stopifnot(is.logical(geno), length(geno)==1L)
    stopifnot(is.logical(dosage), length(dosage)==1L)
    stopifnot(is.logical(prob), length(prob)==1L)
    stopifnot(is.character(ignore.chr.prefix), length(ignore.chr.prefix)>0L)
    stopifnot(is.numeric(start), length(start)==1L, !is.na(start))
    stopifnot(is.numeric(count), length(count)==1L, !is.na(count))

    # get bgen info
    info <- seqBGEN_Info(bgen.fn, verbose=FALSE)
    if (verbose)
    {
        .cat("##< ", tm())
        # bgen information
        cat("BGEN Import:\n")
        .cat("    file (", SeqArray:::.pretty_size(file.size(bgen.fn)), "):")
        .cat("        ", bgen.fn)
        .cat("    # of samples: ", info$num.sample)
        .cat("    # of variants: ", info$num.variant)
        .cat("    bgen compression method: ", info$compression)
        .cat("    layout version: ", info$layout)
        .cat("    unphased: ", info$unphased)
        .cat("    # of bits: ", info$bits)
        .cat("    ploidy: ", .ploidy_text(info$ploidy.min, info$ploidy.max),
            .ploidy_note(info))
       	cat("    sample id: ")
        if (is.null(info$sample.id))
        {
            cat("<anonymized>\n")
        } else {
            if (length(info$sample.id) > 4L)
                cat(c(info$sample.id[seq_len(4L)], "..."), sep=", ")
            else
                cat(info$sample.id, sep=", ")
            cat("\n")
        }
        # gds information
        .cat("Output:\n    ", out.fn)
        .cat("    saving genotypes [GT]: ", geno)
        .cat("    saving dosages [annotation/format/DS]: ", dosage)
        .cat("    saving probabilities [annotation/format/GP]: ", prob)
        flush.console()
    }

    # the number of samples and variants
    nSamp <- info$num.sample
    nVariant <- info$num.variant
    if (nSamp <= 0L)
        stop("No sample in the bgen file.")

    # check the range of variants
    if (start < 1L || start > max(nVariant, 1L))
    {
        stop("'start' (", SeqArray:::.pretty(start), ") should be between 1 and ",
            "the total number of variants (", SeqArray:::.pretty(nVariant), ").")
    }
    nAvail <- nVariant - start + 1L
    if (count < 0L) count <- nAvail
    if (count > nAvail)
    {
        stop("'count' (", SeqArray:::.pretty(count), ") should not be greater than ",
            "the number of variants from 'start' to the end (",
            SeqArray:::.pretty(nAvail), "), or use -1 to import to the end.")
    }

    if (!is.null(sample.id))
    {
        stopifnot(is.vector(sample.id))
        if (length(sample.id) != nSamp)
        {
            stop(sprintf(
                "'sample.id' should have the same length as the bgen file (# %d).",
                nSamp))
        }
        info$sample.id <- sample.id
        if (verbose)
        {
            cat("    user-defined sample id: ")
            if (length(info$sample.id) > 4L)
                cat(c(info$sample.id[seq_len(4L)], "..."), sep=", ")
            else
                cat(info$sample.id, sep=", ")
            cat("\n")
        }
    }

    # the number of parallel tasks
    pnum <- SeqArray:::.NumParallel(parallel)
    if (pnum > 1L)
    {
        if (count >= pnum)
        {
            fn <- sub("^([^.]*).*", "\\1", basename(out.fn))
            psplit <- .split_variant(count, pnum, start)

            # need unique temporary file names
            ptmpfn <- character()
            while (length(ptmpfn) < pnum)
            {
                s <- tempfile(pattern=sprintf("%s_tmp%02d_",
                    fn, length(ptmpfn)+1L), tmpdir=dirname(out.fn))
                file.create(s)
                if (!(s %in% ptmpfn)) ptmpfn <- c(ptmpfn, s)
            }
            if (verbose)
            {
                cat("    output to path: ", file.path(dirname(out.fn), ""), "\n", sep="")
                cat(sprintf("    writing to %d files:\n", pnum))
                cat(sprintf("        %s [%s..%s]\n", basename(ptmpfn),
                    SeqArray:::.pretty(psplit[[1L]]),
                    SeqArray:::.pretty(psplit[[1L]] + psplit[[2L]] - 1L)),
                    sep="")
                flush.console()
            }

            # conversion in parallel
            seqParallel(parallel, NULL,
                FUN = function(bgen.fn, storage.option, float.type,
                    dosage, geno, prob, ignore.chr.prefix, optim, ptmpfn, psplit,
                    verbose)
                {
                    # the process id, starting from one
                    i <- SeqArray:::process_index
                    attr(bgen.fn, "progress") <- TRUE
                    gds2bgen::seqBGEN2GDS(bgen.fn, ptmpfn[i],
                        storage.option = storage.option,
                        float.type = float.type, dosage = dosage, geno = geno, prob = prob,
                        ignore.chr.prefix = ignore.chr.prefix,
                        start = psplit[[1L]][i], count = psplit[[2L]][i],
                        optimize = optim, digest = FALSE, parallel = FALSE,
                        verbose = FALSE
                    )
                    invisible()
                }, split = "none",
                bgen.fn = bgen.fn, storage.option = storage.option,
                float.type = float.type, dosage = dosage, geno = geno, prob = prob,
                ignore.chr.prefix = ignore.chr.prefix,
                optim = optimize, ptmpfn = ptmpfn, psplit = psplit, verbose = verbose
            )

            if (verbose)
                cat("    Done (", date(), ").\n", sep="")

        } else {
            pnum <- 1L
            message("No use of parallel environment!")
        }
    }


    # create a GDS file
    gfile <- createfn.gds(out.fn)
    on.exit({ if (!is.null(gfile)) closefn.gds(gfile) })

    put.attr.gdsn(gfile$root, "FileFormat", "SEQ_ARRAY")
    put.attr.gdsn(gfile$root, "FileVersion", "v1.0")

    n <- addfolder.gdsn(gfile, "description")
    put.attr.gdsn(n, "bgen.version", info$layout)

    # add sample.id
    if (is.null(info$sample.id))
        info$sample.id <- seq_len(nSamp)
    SeqArray:::.AddVar(storage.option, gfile, "sample.id", info$sample.id,
        closezip=TRUE)

    # add variant.id
    SeqArray:::.AddVar(storage.option, gfile, "variant.id", storage="int32")

    # add position
    SeqArray:::.AddVar(storage.option, gfile, "position", storage="int32")

    # add chromosome
    SeqArray:::.AddVar(storage.option, gfile, "chromosome", storage="string")

    # add allele
    SeqArray:::.AddVar(storage.option, gfile, "allele", storage="string")

    # add a folder for genotypes
    varGeno <- addfolder.gdsn(gfile, "genotype")
    put.attr.gdsn(varGeno, "VariableName", "GT")
    put.attr.gdsn(varGeno, "Description", "Genotype")
    if (geno)
    {
        SeqArray:::.AddVar(storage.option, varGeno, "data", storage="bit2",
            valdim=c(2L, nSamp, 0L))
        SeqArray:::.AddVar(storage.option, varGeno, "@data", storage="uint8",
            visible=FALSE)
        node <- SeqArray:::.AddVar(storage.option, varGeno, "extra.index",
            storage="int32", valdim=c(3L,0L))
        put.attr.gdsn(node, "R.colnames", c("sample.index", "variant.index", "length"))
        SeqArray:::.AddVar(storage.option, varGeno, "extra", storage="int16")
    }

    # add phase folder
    varPhase <- addfolder.gdsn(gfile, "phase")
    if (geno)
    {
        SeqArray:::.AddVar(storage.option, varPhase, "data", storage="bit1",
            valdim=c(nSamp, 0L))
        node <- SeqArray:::.AddVar(storage.option, varPhase, "extra.index",
            storage="int32", valdim=c(3L,0L))
        put.attr.gdsn(node, "R.colnames", c("sample.index", "variant.index", "length"))
        SeqArray:::.AddVar(storage.option, varPhase, "extra", storage="bit1")
    }

    # add annotation folder
    varAnnot <- addfolder.gdsn(gfile, "annotation")

    # add id
    SeqArray:::.AddVar(storage.option, varAnnot, "id", storage="string")
    # add qual
    SeqArray:::.AddVar(storage.option, varAnnot, "qual", storage="float")
    # add filter
    varFilter <- SeqArray:::.AddVar(storage.option, varAnnot, "filter",
        storage="int32")

    # VCF INFO
    varInfo <- addfolder.gdsn(varAnnot, "info")

    # add the FORMAT field
    varFormat <- addfolder.gdsn(varAnnot, "format")
    if (dosage)
    {
        DS <- addfolder.gdsn(varFormat, "DS")
        put.attr.gdsn(DS, "Number", ".")
        put.attr.gdsn(DS, "Type", "Float")
        put.attr.gdsn(DS, "Description", "Estimated alternate allele dosage")
        SeqArray:::.AddVar(storage.option, DS, "data", storage="float",
            valdim=c(nSamp, 0L))
        SeqArray:::.AddVar(storage.option, DS, "@data", storage="int32",
            visible=FALSE)
        if (verbose)
            cat("    (writing to 'annotation/format/DS')\n")
    }
    if (prob)
    {
        GP <- addfolder.gdsn(varFormat, "GP")
        put.attr.gdsn(GP, "Number", ".")
        put.attr.gdsn(GP, "Type", "Float")
        put.attr.gdsn(GP, "Description",
            "Genotype probabilities (no prob of ref homozygous geno)")
        SeqArray:::.AddVar(storage.option, GP, "data", storage="float",
            valdim=c(nSamp, 0L))
        SeqArray:::.AddVar(storage.option, GP, "@data", storage="int32",
            visible=FALSE)
        if (verbose)
            cat("    (writing to 'annotation/format/GP')\n")
    }

    if (pnum <= 1L)
    {
        if (isTRUE(attr(bgen.fn, "progress")))
        {
            progfile <- file(paste0(out.fn, ".progress.txt"), "wt")
            on.exit({
                close(progfile)
                unlink(paste0(out.fn, ".progress.txt"), force=TRUE)
            }, add=TRUE)
        } else {
            progfile <- NULL
        }
        # call C function, return the number of variants with ploidy > 2
        nHighPloidy <- .Call(SEQ_BGEN_Import, bgen.fn, gfile$root,
            ignore.chr.prefix, start, count, progfile, verbose)
        if (!is.null(progfile))
        {
            # a temporary file in the parallel conversion, see below
            put.attr.gdsn(gfile$root, "num.high.ploidy", nHighPloidy)
            nHighPloidy <- 0L
        }
    } else {
        ## merge all temporary files
        varnm <- c("variant.id", "position", "chromosome", "allele",
            "annotation/id", "annotation/qual", "annotation/filter")
        if (dosage)
        {
            varnm <- c(varnm, c("annotation/format/DS/data",
                "annotation/format/DS/@data"))
        }
        if (prob)
        {
            varnm <- c(varnm, c("annotation/format/GP/data",
                "annotation/format/GP/@data"))
        }
        if (geno) {
            varnm <- c(varnm, c(
                "genotype/data", "genotype/@data",
                "genotype/extra.index", "genotype/extra",
                "phase/data",
                "phase/extra.index", "phase/extra" ))
        }

        nHighPloidy <- 0L
        if (verbose) cat("Merging:\n")

        # open all temporary files
        for (fn in ptmpfn)
        {
            if (verbose)
                cat("    adding", sQuote(basename(fn)))
            # open the gds file
            tmpgds <- openfn.gds(fn)
            # merge variables
            for (nm in varnm)
                append.gdsn(index.gdsn(gfile, nm), index.gdsn(tmpgds, nm))
            nHighPloidy <- nHighPloidy +
                get.attr.gdsn(tmpgds$root)[["num.high.ploidy"]]
            # close the file
            closefn.gds(tmpgds)
            if (verbose) .cat(" [", tm(), " done]")
        }

        # remove temporary files
        unlink(ptmpfn, force=TRUE)
    }


    # add annotation folder
    addfolder.gdsn(gfile, "sample.annotation")

    # RLE-coded chromosome
    SeqArray:::.optim_chrom(gfile)
    # create hash
    SeqArray:::.DigestFile(gfile, digest, verbose)

    # close the GDS file
    closefn.gds(gfile)
    gfile <- NULL

    if (verbose)
        if (optimize) .cat("Done.  # ", tm()) else cat("Done.\n")
    if (optimize)
    {
        if (verbose)
            cat("Optimize the access efficiency ...\n")
        cleanup.gds(out.fn, verbose=verbose)
    }
    if (verbose) .cat("##> ", tm())

    if (dosage && nHighPloidy > 0L)
    {
        warning("No dosage for the samples with ploidy > 2 in ", nHighPloidy,
            " variant(s), written as missing.", call.=FALSE)
    }

    # output
    invisible(normalizePath(out.fn))
}



#############################################################
# Format conversion from GDS to BGEN
#

seqGDS2BGEN <- function(gdsfn, out.fn, prob.source=c("auto", "GP", "DS", "GT"),
    bits=8L, compression=c("zlib", "zstd", "none"), compression.level=NULL,
    sample.id=NULL, gp.scale=c("linear", "phred"), phased=FALSE, block.size=1024L,
    verbose=TRUE)
{
    # check
    stopifnot(is.character(out.fn), length(out.fn)==1L, !is.na(out.fn))
    out.fn <- path.expand(out.fn)
    prob.source <- match.arg(prob.source)
    compression <- match.arg(compression)
    if (is.null(compression.level))
        compression.level <- switch(compression, zlib=6L, zstd=17L, none=0L)
    stopifnot(is.numeric(compression.level), length(compression.level)==1L,
        !is.na(compression.level))
    n <- switch(compression, zlib=9L, zstd=22L, none=NA)
    if (!is.na(n) && !(compression.level %in% seq_len(n)))
    {
        stop("'compression.level' should be an integer between 1 and ", n,
            " for ", compression, ".")
    }
    gp.scale <- match.arg(gp.scale)
    stopifnot(is.logical(phased), length(phased)==1L, !is.na(phased))
    if (phased)
    {
        if (!(prob.source %in% c("auto", "GT")))
        {
            stop("phased=TRUE requires prob.source=\"GT\", since the phase is ",
                "available for the integer genotypes only.")
        }
        prob.source <- "GT"
    }
    stopifnot(is.numeric(bits), length(bits)==1L, bits>=1L, bits<=32L)
    bits <- as.integer(bits)
    stopifnot(is.numeric(block.size), length(block.size)==1L, block.size>=1L)
    block.size <- as.integer(block.size)
    stopifnot(is.logical(verbose), length(verbose)==1L)

    # open the GDS file
    if (is.character(gdsfn))
    {
        stopifnot(length(gdsfn)==1L, !is.na(gdsfn))
        f <- SeqArray::seqOpen(gdsfn)
        on.exit(SeqArray::seqClose(f))
    } else {
        stopifnot(inherits(gdsfn, "SeqVarGDSClass"))
        f <- gdsfn
    }

    # dimension (respecting the current sample/variant filter)
    sid <- SeqArray::seqGetData(f, "sample.id")
    nSamp <- length(sid)
    nVar <- length(SeqArray::seqGetData(f, "variant.id"))
    if (nSamp <= 0L) stop("No selected sample in the GDS file.")
    if (nVar <= 0L) stop("No selected variant in the GDS file.")

    # variant identifying data
    chr <- as.character(SeqArray::seqGetData(f, "chromosome"))
    pos <- as.integer(SeqArray::seqGetData(f, "position"))
    rsid <- as.character(SeqArray::seqGetData(f, "annotation/id"))
    rsid[is.na(rsid)] <- ""
    allele <- SeqArray::seqGetData(f, "allele")
    i <- regexpr(",", allele, fixed=TRUE)
    # only REF is stored in the GDS file, if ALT is "." in the VCF file
    no.alt <- i < 0L
    ref <- ifelse(no.alt, allele, substr(allele, 1L, i - 1L))
    alt <- ifelse(no.alt, ".", substring(allele, i + 1L))
    i <- grep(",", alt, fixed=TRUE)
    if (length(i))
    {
        stop("Only bi-allelic variants are supported, but ", length(i),
            " variant(s) have more than two alleles, e.g., variant.id: ",
            SeqArray::seqGetData(f, "variant.id")[i[1L]],
            "; please split the multi-allelic sites first.")
    }

    # sample id written into the bgen file
    if (is.null(sample.id))
    {
        bgen.sid <- as.character(sid)
    } else if (isFALSE(sample.id)) {
        bgen.sid <- NULL   # anonymized output
    } else {
        stopifnot(is.vector(sample.id), length(sample.id)==nSamp)
        bgen.sid <- as.character(sample.id)
    }

    .has <- function(p) !is.null(index.gdsn(f, p, silent=TRUE))
    flt <- SeqArray::seqGetFilter(f)
    # the number of rows in the FORMAT field stored for each variant (all variants)
    .num_row <- function(p)
    {
        nRow <- prod(objdesp.gdsn(index.gdsn(f, paste0(p, "/data")))$dim) /
            length(flt$sample.sel)
        n <- read.gdsn(index.gdsn(f, paste0(p, "/@data")))
        if (sum(n) != nRow)
        {
            # earlier seqBGEN2GDS also counted the omitted ref-hom probability in GP
            n <- ifelse(n >= 2L, n - 1L, n)
            if (sum(n) != nRow) stop("Invalid '", p, "/@data'.")
        }
        n
    }
    # whether there is any non-missing value for the selected samples and variants
    .has_value <- function(p)
    {
        node <- index.gdsn(f, paste0(p, "/data"), silent=TRUE)
        if (is.null(node) || !.has(paste0(p, "/@data"))) return(FALSE)
        n <- .num_row(p)
        st <- cumsum(n) - n + 1L
        # usually return at the first variant
        for (i in which(flt$variant.sel & n > 0L))
        {
            x <- as.matrix(read.gdsn(node, start=c(1L, st[i]), count=c(-1L, n[i])))
            dim(x) <- c(length(flt$sample.sel), n[i])
            if (!all(is.na(x[flt$sample.sel, ]))) return(TRUE)
        }
        FALSE
    }

    # resolve "auto": prefer GP (lossless), then DS, then GT; GP and DS could have no
    # data, e.g., only defined in the header of the VCF file
    if (prob.source == "auto")
    {
        s <- c(GP="annotation/format/GP", DS="annotation/format/DS",
            GT="genotype/data")
        s <- s[vapply(s, .has, NA)]
        if (length(s) <= 0L)
            stop("None of 'GP', 'DS' or 'GT' is available in the GDS file.")
        prob.source <- names(s)[1L]
        for (nm in names(s))
        {
            if (nm == "GT" || .has_value(s[[nm]]))
            {
                prob.source <- nm
                break
            }
        }
    }

    # the FORMAT/genotype field to read
    varnm <- switch(prob.source,
        GP = "annotation/format/GP",
        DS = "annotation/format/DS",
        GT = "genotype")
    chk <- switch(prob.source, GT="genotype/data", varnm)
    if (!.has(chk))
        stop(sprintf("'%s' is not available; choose another 'prob.source'.", varnm))

    # a variant could have no dosage at all, e.g., no DS in the VCF file
    if (prob.source == "DS" && .has("annotation/format/DS/@data"))
    {
        n <- read.gdsn(index.gdsn(f, "annotation/format/DS/@data"))
        n <- n[flt$variant.sel]
        if (any(n > 1L))
        {
            i <- which(n > 1L)
            stop("'annotation/format/DS' should have one dosage per sample, but ",
                length(i), " variant(s) have more than one, e.g., variant.id: ",
                SeqArray::seqGetData(f, "variant.id")[i[1L]], ".")
        }
        if (any(n < 1L))
        {
            warning("No dosage in 'annotation/format/DS' for ", sum(n < 1L),
                " of ", nVar, " variant(s), written as missing.", call.=FALSE)
        }
    }

    # genotypes: haploid or diploid
    if (prob.source == "GT")
    {
        gt.ploidy <- objdesp.gdsn(index.gdsn(f, "genotype/data"))$dim[1L]
        if (gt.ploidy > 2L)
        {
            stop("The ploidy of 'genotype/data' is ", gt.ploidy,
                ", but only haploid and diploid are supported.")
        }
        # no phase if all samples are haploid
        if (phased && gt.ploidy > 1L && !.has("phase/data"))
            stop("'phase/data' is not available for phased=TRUE.")
        # the alleles exceeding the ploidy are not stored in 'genotype/data'
        n <- index.gdsn(f, "genotype/extra.index", silent=TRUE)
        if (!is.null(n) && prod(objdesp.gdsn(n)$dim) > 0)
        {
            n <- matrix(read.gdsn(n), nrow=3L)    # sample, variant, # of alleles
            i <- which(flt$sample.sel[n[1L, ]] & flt$variant.sel[n[2L, ]])
            if (length(i))
            {
                stop(length(i), " genotype(s) have more than ", gt.ploidy,
                    " allele(s) (stored in 'genotype/extra'), e.g., variant.id: ",
                    read.gdsn(index.gdsn(f, "variant.id"), start=n[2L, i[1L]],
                    count=1L), "; please exclude these variants, use another ",
                    "'prob.source'", if (gt.ploidy == 1L)
                    ", or specify 'ploidy=2' in seqVCF2GDS()", ".")
            }
        }
    }

    if (prob.source == "GP")
    {
        # read the raw nodes directly, since the GDS files created by earlier
        # versions of seqBGEN2GDS have an '@data' length that does not match the
        # stored rows, and SeqArray's decoder cannot read them.
        gp_node <- index.gdsn(f, "annotation/format/GP/data")   # nSampAll x totalRows
        nSampAll <- length(flt$sample.sel)
        # stored rows per variant: 2 (het, alt-hom; from seqBGEN2GDS) or
        # 3 (ref-hom, het, alt-hom; e.g., from seqVCF2GDS); for haploid samples,
        # NaN is after alt (from seqBGEN2GDS), or after ref and alt
        rows_v <- .num_row("annotation/format/GP")
        col_beg <- cumsum(rows_v) - rows_v + 1L
        # whether the probability of ref is not stored; if it is stored, there are
        # 2 rows (ref, alt) when all samples are haploid
        n <- get.attr.gdsn(index.gdsn(f, "annotation/format/GP"))
        gp.no.ref <- grepl("(no prob of ref|not storing prob. of ref)",
            paste(n$Description, collapse="")) ||
            !(identical(n$Number, "G") || any(rows_v == 3L))
        # raw indices of the selected samples & variants (in the output order)
        ssel <- which(flt$sample.sel)
        sel <- which(flt$variant.sel)
        if (length(sel) != nVar)
            stop("Internal: variant selection does not match the GP data.")
        # a variant could have no GP at all as DS
        if (any(rows_v[sel] < 1L))
        {
            warning("No probability in 'annotation/format/GP' for ",
                sum(rows_v[sel] < 1L), " of ", nVar,
                " variant(s), written as missing.", call.=FALSE)
        }

        # an example of the variants for the error message
        .eg <- function(i)
            paste0("e.g., variant.id: ", read.gdsn(index.gdsn(f, "variant.id"),
                start=i, count=1L), ".")
        if (gp.scale == "phred")
        {
            # one value per sample is valid only if there is no ALT, and two values
            # are valid only if all samples are haploid
            i <- sel[!(rows_v[sel] %in% c(0L, if (!gp.no.ref) 2:3) |
                (no.alt & rows_v[sel] == 1L))]
            if (length(i))
            {
                stop("gp.scale=\"phred\" requires three values per sample (or two ",
                    "values if haploid) in 'annotation/format/GP', ", .eg(i[1L]))
            }
        }

        # read GP of consecutive variants (nSamp x # of rows), and check the range
        .read_gp <- function(run)
        {
            n <- sum(rows_v[run])
            gp <- if (n > 0L)
                read.gdsn(gp_node, start=c(1L, col_beg[run[1L]]), count=c(-1L, n))
            else
                numeric()
            gp <- as.matrix(gp)    # could be a sparse matrix
            dim(gp) <- c(nSampAll, n)
            # the raw node ignores the sample filter
            if (length(ssel) != nSampAll) gp <- gp[ssel, , drop=FALSE]
            # allow for rounding errors
            bad <- gp < -0.01
            if (gp.scale == "linear") bad <- bad | gp > 1.01
            if (any(bad, na.rm=TRUE))
            {
                i <- which(colSums(bad, na.rm=TRUE) > 0)[1L]
                i <- .eg(rep(run, rows_v[run])[i])
                if (gp.scale == "linear")
                {
                    stop("'annotation/format/GP' should be between 0 and 1, ", i,
                        " If GP is phred-scaled (e.g., VCF v4.2), please use ",
                        "gp.scale=\"phred\"; or use another 'prob.source'.",
                        call.=FALSE)
                } else {
                    stop("Phred-scaled 'annotation/format/GP' should not be ",
                        "negative, ", i, call.=FALSE)
                }
            }
            gp
        }

        # get the probabilities (3 x nSamp) of a variant from GP (nSamp x L), all
        # NaN if missing, and the third row is NaN if haploid (ref, alt)
        .gp2prob <- function(x, no.alt)
        {
            L <- ncol(x)
            prob <- matrix(NaN, 3L, nSamp)
            if (L == 1L && no.alt)
            {
                # ref-hom is the only genotype
                ok <- !is.na(x[, 1L])
                # zero probability for missing, as three zeros below
                if (gp.scale == "linear") ok <- ok & x[, 1L] > 0
                prob[, ok] <- c(1, 0, 0)
                return(prob)
            }
            if (gp.no.ref)
            {
                if (L < 1L) return(prob)
                # het (or alt if haploid) and alt-hom
                p2 <- x[, 1L]; p3 <- if (L > 1L) x[, 2L] else rep(NaN, nSamp)
                hap <- !is.na(p2) & is.na(p3)
                dip <- !is.na(p2) & !is.na(p3)
            } else {
                if (L < 2L) return(prob)
                if (gp.scale == "phred")
                {
                    # -10*log10(p) up to a constant for each sample
                    m <- pmin(x[, 1L], x[, 2L], na.rm=TRUE)
                    if (L > 2L) m <- pmin(m, x[, 3L], na.rm=TRUE)
                    x <- 10^((m - x) / 10)
                    x <- x / rowSums(x, na.rm=TRUE)
                }
                p2 <- x[, 2L]; p3 <- if (L > 2L) x[, 3L] else rep(NaN, nSamp)
                hap <- !is.na(x[, 1L]) & !is.na(p2) & is.na(p3)
                dip <- !is.na(p2) & !is.na(p3)
                if (gp.scale == "phred")
                {
                    dip <- dip & !is.na(x[, 1L])
                } else {
                    # all zero probabilities for missing, e.g., from VCF
                    z <- x[, 1L] %in% 0 & p2 == 0
                    hap <- hap & !z
                    dip <- dip & !(z & p3 == 0)
                }
            }
            # more probabilities if ploidy > 2
            n <- if (gp.no.ref) 2L else 3L
            if (L > n)
            {
                high <- dip & !is.na(x[, n+1L])
                dip <- dip & !high
                if (any(high)) env$n.high <- env$n.high + 1L
            }
            prob[1L, dip] <- 1 - p2[dip] - p3[dip]
            prob[2L, dip] <- p2[dip]
            prob[3L, dip] <- p3[dip]
            prob[1L, hap] <- 1 - p2[hap]
            prob[2L, hap] <- p2[hap]
            prob
        }

        # check the first variant with GP before creating the output file
        i <- sel[rows_v[sel] > 0L]
        if (length(i)) .read_gp(i[1L])
    }

    if (verbose)
    {
        .cat("##< ", tm())
        cat("GDS Import:\n")
        .cat("    file: ", f$filename)
        .cat("    # of samples: ", nSamp)
        .cat("    # of variants: ", nVar)
        .cat("    probability source: ", prob.source, " (",
            switch(prob.source,
                GP=if (gp.scale == "phred") "converted to probabilities" else "lossless",
                DS="dosage-derived, lossy", GT="hard-call"), ")")
        if (prob.source == "GP")
        {
            .cat("    GP scale: ", switch(gp.scale,
                linear="linear (between 0 and 1)", phred="phred (-10*log10)"))
        }
        cat("BGEN Output:\n")
        .cat("    file: ", out.fn)
        .cat("    layout version: v1.2")
        .cat("    compression: ", compression,
            if (compression != "none") paste0(" (level ", compression.level, ")"))
        .cat("    # of bits: ", bits)
        .cat("    phased: ", if (phased) "yes" else "no")
        .cat("    sample id: ", if (is.null(bgen.sid)) "<anonymized>" else "yes")
        flush.console()
    }

    # create the bgen writer (writes the header & sample-id blocks)
    ptr <- .Call(SEQ_BGEN_ExportBegin, out.fn, nSamp, nVar, bgen.sid, bits,
        compression, as.integer(compression.level))

    # running variant offset, shared with the block callback
    env <- new.env()
    env$off <- 0L
    env$n.high <- 0L    # the number of variants with ploidy > 2
    env$n.unphased <- 0L    # the number of variants not phased when phased=TRUE

    # get the dosages (nSamp x k) of a block; SeqArray returns a list of 'length'
    # and 'data' instead of a matrix, if any variant in the block has no dosage
    .ds_matrix <- function(x)
    {
        if (!is.list(x)) return(as.matrix(x))
        d <- matrix(NaN, nSamp, length(x$length))
        d[, x$length > 0L] <- as.matrix(x$data)
        d
    }
    # convert dosage -> (3 x nSamp) genotype probabilities, lossy
    .ds2prob <- function(d, k)
    {
        na <- is.na(d)
        p1 <- p2 <- p3 <- matrix(0, nSamp, k)
        lo <- !na & (d <= 1); hi <- !na & (d > 1)
        p1[lo] <- 1 - d[lo]; p2[lo] <- d[lo]
        p2[hi] <- 2 - d[hi]; p3[hi] <- d[hi] - 1
        p1[na] <- NaN; p2[na] <- NaN; p3[na] <- NaN
        array(rbind(as.vector(p1), as.vector(p2), as.vector(p3)),
            dim=c(3L, nSamp, k))
    }
    # convert alt-allele counts -> (3 x nSamp) one-hot probabilities
    .cnt2prob <- function(cnt, k)
    {
        na <- is.na(cnt)
        p1 <- p2 <- p3 <- matrix(0, nSamp, k)
        p1[cnt==0L] <- 1; p2[cnt==1L] <- 1; p3[cnt==2L] <- 1
        p1[na] <- NaN; p2[na] <- NaN; p3[na] <- NaN
        array(rbind(as.vector(p1), as.vector(p2), as.vector(p3)),
            dim=c(3L, nSamp, k))
    }

    # the number of variants in a block, limited by 'block.size' and no more than
    # 256MB for the matrix with n rows per variant
    .bsize <- function(n) max(as.integer(min(block.size, 2^28 / (8*n))), 1L)

    # flush a block of variants to the bgen file
    .flush <- function(prob, k, phased=logical(k))
    {
        idx <- env$off + seq_len(k)
        .Call(SEQ_BGEN_ExportData, ptr, chr[idx], pos[idx], rsid[idx],
            ref[idx], alt[idx], prob, phased)
        env$off <- env$off + k
        invisible()
    }

    if (prob.source == "DS")
    {
        SeqArray::seqBlockApply(f, varnm, function(x) {
            x <- .ds_matrix(x)           # nSamp x k
            k <- ncol(x)
            .flush(.ds2prob(x, k), k)
        }, margin="by.variant", as.is="none", bsize=.bsize(3*nSamp))

    } else if (prob.source == "GT") {
        nm <- c(gt=varnm, if (phased && gt.ploidy > 1L) c(phase="phase"))
        SeqArray::seqBlockApply(f, nm, function(x) {
            if (is.list(x)) { phase <- x$phase; x <- x$gt }
            # x: array of dim c(ploidy, nSamp, k); 0=ref, 1=alt, NA=missing
            k <- dim(x)[3L]
            a <- x[1L,,]
            b <- if (gt.ploidy > 1L) x[2L,,] else rep(NA_integer_, nSamp*k)
            cnt <- a + b
            dim(a) <- dim(b) <- dim(cnt) <- c(nSamp, k)
            prob <- .cnt2prob(cnt, k)
            # haploid (ref, alt): the second allele is missing
            i <- which(!is.na(a) & is.na(b))
            if (length(i))
            {
                prob[3*i - 2] <- as.double(a[i] == 0L)
                prob[3*i - 1] <- as.double(a[i] == 1L)
            }
            ph <- logical(k)
            if (phased)
            {
                # a bgen variant is either phased or unphased for all samples, and
                # the phase matters for heterozygous genotypes only
                ph <- if (gt.ploidy > 1L)
                    colSums((a != b) & (phase == 0L), na.rm=TRUE) == 0
                else
                    rep(TRUE, k)
                env$n.unphased <- env$n.unphased + sum(!ph)
                # alt on each haplotype, NA for missing
                prob[1L,,ph] <- a[, ph]
                prob[2L,,ph] <- b[, ph]
            }
            .flush(prob, k, ph)
        }, margin="by.variant", as.is="none", bsize=.bsize(3*nSamp))

    } else {  # GP, reconstruct full genotype probabilities, lossless if linear
        bsize <- .bsize(nSampAll * max(rows_v, 1L))
        for (st in seq.int(1L, nVar, by=bsize))
        {
            ii <- sel[seq.int(st, min(st + bsize - 1L, nVar))]
            # read each run of consecutive variants
            for (run in split(ii, cumsum(c(1L, diff(ii) != 1L))))
            {
                gp <- .read_gp(run)
                for (r in run)
                {
                    k <- col_beg[r] - col_beg[run[1L]]   # columns before the variant
                    prob <- .gp2prob(gp[, k + seq_len(rows_v[r]), drop=FALSE],
                        no.alt[env$off + 1L])
                    .flush(array(prob, dim=c(3L, nSamp, 1L)), 1L)
                }
            }
        }
    }

    # close the bgen file (verifies the variant count)
    .Call(SEQ_BGEN_ExportEnd, ptr)

    if (verbose)
        .cat("Done.  ##> ", tm())

    if (env$n.unphased > 0L)
    {
        warning(env$n.unphased, " of ", nVar, " variant(s) have unphased ",
            "heterozygous genotypes, written as unphased.", call.=FALSE)
    }
    if (env$n.high > 0L)
    {
        warning("Ploidy > 2 is not supported in ", env$n.high,
            " variant(s), written as missing.", call.=FALSE)
    }

    invisible(normalizePath(out.fn))
}
