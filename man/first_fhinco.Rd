\name{first_fhinco}
\alias{first_fhinco}
\alias{first_hinco}
\title{Maybe help untangle sib mess}
\description{
If \code{\link{sibgrouper}} complains at the \code{fhinco} or \code{hinco} stage, you can use this to pull out all \code{fhinco/hinco}s which overlap with the first one--- cos you might wanna fix all associated miscalls together. However, I've recently been avoiding it cos it does lead to more complicated (albeit more complete) putative family-clusters; instead I've preferred to stick with \code{X@fhinco[[1]]} and \code{X@hinco[[1]]} (after \code{library(atease)}). You can always expand the family set

As a reminder, \code{fhinco} looks at each Full-Sib Group (fgroup), and checks that its members have identical HS patterns. \code{hinco} (the chequerboard version, anyway) looks at boiled-down set after each fgroup have been replaced by one representative, and checks that the two half-sibsets for each sample (there should be exactly two) are each internally complete (ie all HSP to each other) and not overlapping at all.
}
\usage{
first_fhinco( X, which=c( 'fhinco', 'hinco'))
first_hinco( X)
}
\arguments{
\item{ X}{result of a call to \code{sibgrouper}, presumbably one that warned about "Inconsistent H's for some F-groups".}
\item{ which}{leave it alone...}
}
\value{Numeric vector of indices to check via \code{\link{familize}}, \code{\link{andij}}, etc.
}
\section{Example}{
## Don't run

# At least not til there's some data

X <- sibgrouper( pairset)

# warning about fhinco or hinco

familize( pairset, X@hinco[[1]])

familize( pairset, first_hinco( X)) # similar but maybe bigger

## End Don't run
}
\keyword{misc}
