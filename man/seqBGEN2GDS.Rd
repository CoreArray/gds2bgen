\name{seqBGEN2GDS}
\alias{seqBGEN2GDS}
\title{Reformat BGEN Files}
\description{
    Reformats bgen files to GDS format.
}

\usage{
seqBGEN2GDS(bgen.fn, out.fn, storage.option="LZMA_RA", float.type=
    c("packed8", "packed16", "single", "double", "sp.real8u", "sp.real16u",
    "sp.real32", "sp.real64"),
    geno=FALSE, dosage=TRUE, prob=FALSE, ignore.chr.prefix=c("chr", "0"),
    start=1L, count=-1L, sample.id=NULL, optimize=TRUE, digest=TRUE,
    parallel=FALSE, verbose=TRUE)
}

\arguments{
    \item{bgen.fn}{the file name of a bgen file}
    \item{out.fn}{the file name of output GDS file}
    \item{storage.option}{specify the storage and compression option,
        "ZIP_RA" (\code{\link{seqStorageOption}("ZIP_RA")}); or
        "LZMA_RA" to use LZMA compression algorithm with higher compression
        ratio by default; or "LZ4_RA" to use an extremely fast compression and
        decompression algorithm. "ZIP_RA.max", "LZMA_RA.max" and "LZ4_RA.max"
        correspond to the algorithms with a maximum compression level; the
        suffix "_RA" indicates that fine-level random access is available; see
        more details at \code{\link{seqStorageOption}}}
    \item{float.type}{"packed8": use packedreal8u to store real numbers (dense
        matrix), "packed16": use packedreal16u for dense matrix; "single":
        single-precision floating-point numbers (dense matrix);
        "double": double-precision floating-point numbers (dense matrix);
        "sp.real8u": use sp.real8u for sparse matrix (8-bit unsigned packed
        real numbers, an error if not supported by the installed gdsfmt);
        "sp.real16u": use sp.real16u for sparse matrix (16-bit unsigned packed
        real numbers, an error if not supported by the installed gdsfmt);
        "sp.real32": single-precision sparse matrix;
        "sp.real64": double-precision sparse matrix}
    \item{geno}{if TRUE, store integer genotypes, i.e., the most likely genotypes}
    \item{dosage}{if TRUE, store floating-point dosages in "annotation/format/DS",
        i.e., alternative allele dosages, one for each alternative allele}
    \item{prob}{if TRUE, store floating-point probabilities in "annotation/format/GP",
        i.e., prob of heterozygous geno, prob of homozygous alternative allele}
    \item{ignore.chr.prefix}{a vector of character, indicating the prefix of
        chromosome which should be ignored, e.g., \code{"chr"}; it is not
        case-sensitive. The prefixes are removed until none of them matches,
        e.g., "chr01" is converted to "1" by default, but the chromosome is never
        empty, e.g., "0" is not changed; use \code{""} to keep the original
        chromosome}
    \item{start}{the starting variant if importing part of the bgen file, between
        1 and the total number of variants}
    \item{count}{the number of variants if importing part of the bgen file, -1
        indicates importing to the end; an error if it exceeds the number of
        variants from \code{start} to the end}
    \item{sample.id}{specify the sample IDs}
    \item{optimize}{if \code{TRUE}, optimize the access efficiency by calling
        \code{\link{cleanup.gds}}}
    \item{digest}{a logical value (TRUE/FALSE) or a character ("md5", "sha1",
        "sha256", "sha384" or "sha512"); add md5 hash codes to the GDS file
        if TRUE or a digest algorithm is specified}
    \item{parallel}{\code{FALSE} (serial processing), \code{TRUE} (parallel
        processing), a numeric value indicating the number of cores, or a
        cluster object for parallel processing; \code{parallel} is passed to
        the argument \code{cl} in \code{\link{seqParallel}}, see
        \code{\link{seqParallel}} for more details}
    \item{verbose}{if \code{TRUE}, show information}
}

\details{
    If the bgen file is phased (see \code{unphased} returned from
    \code{\link{seqBGEN_Info}}), the haplotype probabilities of a diploid sample
    are converted to the genotype probabilities by assuming that the two
    haplotypes are independent. The dosage in "annotation/format/DS" is the sum
    of the alternative allele probabilities of the two haplotypes. The phase is
    not kept in "annotation/format/DS" and "annotation/format/GP"; when
    \code{geno=TRUE}, the phased genotypes consist of the most likely allele of
    each haplotype, and the phase is stored in "phase/data".

    The dosage of a sample stored as haploid (ploidy = 1) in the bgen file is
    the probability of the alternative allele, ranging from 0 to 1 instead of 0
    to 2. Males on chromosome X can be stored as haploid or diploid, depending on
    the software creating the bgen file, so their dosages have different scales.

    Multi-allelic variants are stored in the same way as
    \code{\link[SeqArray]{seqVCF2GDS}}: there is one dosage for each alternative
    allele, so \code{seqGetData(, "annotation/format/DS")} returns a list of
    \code{length} and \code{data} instead of a matrix if any of the selected
    variants is multi-allelic. The dosage is zero if a variant has no alternative
    allele.

    When \code{geno=TRUE}, the integer genotype of a haploid sample consists of
    the most likely allele and a missing allele, e.g., "1/.", as
    \code{\link[SeqArray]{seqVCF2GDS}} does; its dosage is available from
    \code{seqGetData(, "$dosage_alt2")}.

    Dosages and integer genotypes are available for haploid and diploid samples
    only. If the ploidy is greater than 2, the dosage is missing with a warning,
    and it is an error when \code{geno=TRUE}.
}

\value{
    Return the file name of SeqArray GDS file with an absolute path.
}

\references{
    \url{https://bitbucket.org/gavinband/bgen},
    \url{http://www.bgenformat.org}
}
\author{Xiuwen Zheng}
\seealso{
    \code{\link{seqBGEN_Info}}
}

\examples{
bgen.fn <- system.file("extdata", "example.8bits.bgen", package="gds2bgen")

seqBGEN2GDS(bgen.fn, "test.gds")

# delete the temporary file
unlink("test.gds", force=TRUE)
}

\keyword{GDS}
\keyword{BGEN}
\keyword{utilities}
