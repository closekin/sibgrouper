\name{kin_symbols}
\alias{kin_symbols}
\alias{default_kin_symbols}
\title{Display of pairwise kinship matrices}
\description{
Controls what symbols to use in \code{\link{familize}} for the four kinships UP, HSP, FSP, and DUP (self). It's hard to past " " and "+" for the first two. For FSPs and DUPs, the defaults (available via \code{default_kin_symbols}) use UTF8 characters and work very well visually IMO. But they are non-ASCII and RCMD CHECK (up to at least R{} 4.6) moans about their use in

the demo file of this package. And I suppose there might be other situations where the defaults aren't nice--- sigh. So you can change them for all future calls to \code{\link{familize}} by calling \code{kin_symbols}.
}
\usage{
kin_symbols( syms = NULL,
    UP = ksenv$kinsymbols["UP"], HSP = ksenv$kinsymbols["HSP"],
    FSP = ksenv$kinsymbols["FSP"], DUP = ksenv$kinsymbols["DUP"])
default_kin_symbols()
}
\arguments{
\item{ syms}{optional named character vector with at most four entries, each a length-1 string (according to \code{nchar}). Names should be a subset of "UP", "HSP", "FSP", "DUP".}
\item{ UP, HSP, FSP, DUP}{optional names of individual elements to change to length-1 strings. Ignored if \code{syms} is set. Don't try to understand the defaults; the point is, they default to whatever's already been set.}
}
\value{The old value of \code{kin_symbols}.
}
\seealso{familize
}
\examples{
default_kin_symbols() # has non-UTF8 characters so I can't show output here FFS :/
ks <- kin_symbols() # shows current values. See previous comment
kin_symbols( c( UP=' ', HSP='+', FSP='#', DUP='o'))
# Same as
kin_symbols( FSP='#', DUP='o')
}
\keyword{misc}
