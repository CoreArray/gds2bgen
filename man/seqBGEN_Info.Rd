\name{seqBGEN_Info}
\alias{seqBGEN_Info}
\title{BGEN File Information}
\description{
    Gets the information of a bgen file.
}

\usage{
seqBGEN_Info(bgen.fn=NULL, scan.ploidy=FALSE, verbose=TRUE)
}

\arguments{
    \item{bgen.fn}{the file name of a bgen file, or NULL for the bgen library
        version}
    \item{scan.ploidy}{if \code{TRUE}, scan all variants for their ploidy; by
        default, only the first variant is checked. See details}
    \item{verbose}{if \code{TRUE}, show information}
}

\details{
    In the bgen files of layout v1.2, the ploidy is stored for each sample at
    each variant, together with the minimum and maximum ploidy of the variant.
    For example, the variants on chromosome X can have a ploidy of 2 in the
    pseudoautosomal regions (PAR), and a ploidy between 1 and 2 in the non-PAR
    region if males are stored as haploid. Since the first variant is often in
    PAR, \code{scan.ploidy=TRUE} is needed to know whether there is any haploid
    sample in the file. It reads the beginning of the data block of each variant
    only, instead of the whole file.

    In the bgen files of layout v1.1, all samples are stored as diploid.
}

\value{
    Return a list with the following components:
    \code{num.sample}: the total number of samples;
    \code{num.variant}: the total number of variants;
    \code{compression}: the compression algorithm, e.g., zlib, zstd;
    \code{layout}: the version of layout;
    \code{unphased}: whether the first variant is unphased;
    \code{bits}: the number of bits storing each probability in the first
    variant;
    \code{ploidy.min}, \code{ploidy.max}: the minimum and maximum ploidy of the
    first variant, or of all variants if \code{scan.ploidy=TRUE};
    \code{sample.id}: NULL (anonymized) or a vector of sample IDs;
    \code{ploidy}: available only if \code{scan.ploidy=TRUE}, a data frame with
    the columns \code{min} and \code{max} (the minimum and maximum ploidy among
    samples) and \code{num.variant} (the number of variants with such ploidy).
}

\references{
    \url{https://bitbucket.org/gavinband/bgen},
    \url{http://www.bgenformat.org},
    \url{https://github.com/CoreArray/gds2bgen}
}
\author{Xiuwen Zheng}
\seealso{
    \code{\link{seqBGEN2GDS}}
}

\examples{
# bgen lib version
seqBGEN_Info()

# information of the bgen file
bgen.fn <- system.file("extdata", "example.8bits.bgen", package="gds2bgen")
seqBGEN_Info(bgen.fn)

# scan all variants for the ploidy
seqBGEN_Info(bgen.fn, scan.ploidy=TRUE)$ploidy
}

\keyword{GDS}
\keyword{BGEN}
\keyword{utilities}
