\name{find_odd_short_loops}
\alias{find_odd_short_loops}
\alias{plot_oddloop}
\title{Diagnostics for ernity failure}
\description{
Ernity failures are harder to narrow down than "local" DPG problems with HSPs and FSPs. If overall ernity fails inside \code{\link{sibgrouper}}, then it runs \code{find_odd_short_loops} to find the \emph{smallest} sets of DPGs within which ernity has definitely gone wrong, and returns that in the \code{$erninco} element. It doesn't return \emph{all} such sets because longer ones might overlap with shorter ones, and thus be artefacts of simpler problems. Note that the DPGs appearing in an odd-length loop \emph{cannot} all be correct; something needs fixing!

You can plot the alleged connections within a loop via eg \code{plot_oddloop( <X>, <X>$erninco[[1]])}. This requires that you have the \pkg{igraph} package installed; it's not compulsory for \code{\link{sibgrouper}}, so you'll have to install it manually.

You can also run \code{find_odd_short_loops} and then \code{plot_oddloop} separately from \code{\link{sibgrouper}}. The former expects either the entire output from \code{\link{sibgrouper}} (which must have at least gotten past all \code{finco/fhinco/hinco} checks) or just the \code{$shadow_dpg} element, which shows which other DPGs each sample in a DPG is connected to.

Ultimately you're probably gonna need mtDNA to sort out \code{ernity}--- and of course you will need mtDNA for \emph{some} samples to establish \emph{absolute} ernity of some DPGs, rather than just the relative ernities between DPGs. (The rest could then \emph{perhaps} be filled in using relative ernities.) And NB that passing \code{erninco} checks is a necessary but not sufficient condition for correct DPGs; mtDNA may yet contradict even an apparently-successful ernity resolution.
}
\usage{
# plot_oddloop( <X>, <X>$erninco) is usual
find_odd_short_loops( sdpg)
plot_oddloop( sdpg, oddloop, cex= 2, color= 'LightGrey', border= NA, ...)
}
\arguments{
\item{ sdpg}{\code{sibgrouper} output, or its \code{$shadow_dpg} component.}
\item{ oddloop}{result of a call to \code{find_odd_short_loops}, or the \code{$erninco} component of a failed \code{sibgrouper} run (which would have come from a call to \code{find_odd_short_loops}).}
\item{ cex, color, border, ...}{passed to the \code{plot} method for the \code{igraph::make_undirected_graph} object, as \code{vertex.label.cex}, \code{vertex.color}, \code{vertex.frame.color}, and \code{...} respectively.}
}
\value{\code{find_odd_short_loops} returns a list of odd-length loops. They will all have the same length, which is the \emph{shortest} encountered. Thus, there may be longer odd-length loops too, but they aren't returned; this is deliberate, since they might just be symptoms of overlap/confusion/whatnot caused by the shorter ones. Fix the simplest ones before proceeding!
}
\seealso{\code{\link{sibgrouper}}
}
\examples{
# Not compulsory to have an EXAMPLES -- you can put examples into other sections.
# Here's how to make a "don't run" example:
\dontrun{
reformat.my.hard.drive()
}
}
\keyword{misc
}
