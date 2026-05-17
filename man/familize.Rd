\name{familize}
\alias{familize}
\alias{andij}
\alias{orij}
\alias{notij}
\alias{ijunique}
\alias{ijexpandF}
\title{Sibgrouper diagnostic aids}
\description{
Helper functions for subsetting pairwise sib collections and visualizing potential "families" within it. \code{familize} is for visual display, the others are tools for looking at subsets.

\code{andij}, \code{orij}, and \code{notij} extract subsets, as per their names. \code{orij} returns all kin of \code{ij}, ie all pairs where at least one member is in \code{ij}; \code{andij} returns the sib-pattern of \code{ij}, ie only the pairs with both members in \code{ij}; \code{notij} returns all pairs \emph{not} containing a member of \code{ij}.

\code{ijunique} returns a vector of unique samples, sorted (useful since many samples will appear multiple times in a pairwise collection).

\code{ijexpandF} produces an augmented version of \code{ij}, also containing any Full-sibs of \code{ij} that occur in \code{siblist}.

\code{familize} presents matrices showing all pairwise sib classifications and PLODs, for a subset of potential sib-pairs (i.e. for all samples mentioned in that subset). The subset is meant to be \emph{one} set of "extended kin", so try to make it reasonably small! The aim is to help you spot mis-classifications (eg clear HSP called FSP, etc). It tries to improve visual clarity layout by re-ordering rows and columns, using clustering; treat the order as arbitrary. Basically if there's one full-sib group with two "wings" (one wing for each of the two kinds of half-sibs that members of that full-sib group can have) then the full-sib group should be a block in the middle, one wing should come before it, and one wing after it. Of course, you probably wouldn't be using \code{familize} unless there was a problem with the "family", and in that case clustering may struggle to make the order sensible. But you should \emph{see} the results without it...
}
\usage{
familize( siblist,
  want_numeric= FALSE,
  order= NULL,
  symbols= kin_symbols(),
  compact= FALSE,
  whatever_you_say_boss= FALSE)
andij( siblist, ij)
orij( siblist, ij)
notij( siblist, ij)
ijunique( siblist)
ijexpandF( siblist, ij)
}
\arguments{
\item{ siblist}{dataframe with columns \code{i}, \code{j}, \code{PLOD}, \code{sibness}; presumably once from \code{kinference::find_HSPs}, augmented by manual \code{sibness}. For \code{familize}, \emph{don't} make this too big; it's meant to capture one group of "extended kin", and the ancient base-R clustering code it uses is uninterruptable and takes a long time for more than a few hundred entries...}
\item{ ij}{vector of sample references to look up in the \code{i} and \code{j} columns of \code{siblist}--- usually numbers.}
\item{ want_numeric}{do ya? Prolly not. See \bold{Value}.}
\item{ order}{normally NULL to let \code{hclust} try to deduce a nice layout. But you can force a particular order by setting it explicitly (eg to compare results from two versions of a dataset). Elements must exactly correspond to all in \code{$i} and \code{$j} of \code{siblist}, or the same preceded by a period "." (which is how they appear as dimnames in \code{familize} output).}
\item{ symbols}{symbols to use for "UP", HSP, FSP, and DUP (self) respectively; see \code{kin_symbols}. BTW I tried heavy-plus "\\u2795" instead of "+" but R{} thinks it has width 2 (which it doesn't, at least in Consolas; \code{?nchar} does say "approximation").}
\item{ compact}{if TRUE, give the \code{kinmat} component an S3 class "compacto", so it prints as densely as possible; see \code{mvbutils::compacto} for more info if you must. This only affects printing.}
\item{ whatever_you_say_boss}{R{}'s built-in clustering code takes \emph{forever} if there's a huge number of samples, locking up my computer impressively, and it can't be interrupted much with <ESC> or whatever. By default, \code{familize} therefore quits if you give it more than 100 samples (you wouldn't be able to decipher the output anyway). If you want to force it, set this argument to TRUE.}
}
\value{\code{andij} and friends return a subset of \code{siblist}. \code{ijunique} returns a vector, presumably numeric (if \code{siblist$i} is). \code{familize} returns a list of two matrices: \code{kinmat} holds the \code{sibness} assignments from \code{siblist}, and \code{PLODmat} holds the \code{PLOD} values. These are both character objects, for optimal display purposes; if you want the actual values instead, set \code{want_numeric=TRUE} (whereupon \code{kinmat} will contain 0/1/2/3 for UP/HSP/FSP/Self).
}
\seealso{\code{\link{sibgrouper}}, \code{\link{kin_symbols}}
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
