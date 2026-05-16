\name{resib}
\alias{resib}
\title{Manually change classification of some sib-pairs}
\description{That's it, really. \code{resib} also sets the \code{$manual} entries to TRUE.
}
\usage{resib(plodij, I, J, sibness, get_from=NULL)
}
\arguments{
\item{ plodij, i, j, sibness}{see \code{package?sibgrouper} or \code{\link{andij}}. Will be recycled if necessary. As per package doc, \code{sibness} should be one of the letters "BFHOX " (upper or lower case; NB the space as one option for "unrelated") or the empty string, but this (deliberately) isnt' checked.}
\item{ get_from}{non-NULL means to look up any unfound I/J pairs in the (presumably larger) sib-pair dataframe \code{get_from}, and add them. Occasionally needed if you overtightened the selection for \code{plodij} and left out some "severe lower tail" 2nd-order pairs; this way, you can copy their actual PLODs back into your working set.}
}
\value{A new dataframe with modified rows (and \emph{occasionally} added ones, if \code{get_from} is needed).
}
\examples{
# Not compulsory to have an EXAMPLES -- you can put examples into other sections.
# Here's how to make a "don't run" example:
\dontrun{
reformat.my.hard.drive()
}
}
\keyword{misc}
