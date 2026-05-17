\name{sibgrouper}
\alias{sibgrouper}
\title{Sibgroup ernity}
\description{
Sift full- and half-sibs into maternal/paternal Distinct-Parent-Groups \emph{without} mtDNA. Each DPG comprises all sampled offspring of one particular adult. You won't know the "ernity" of each half-sibgroup, i.e. whether it's via mat-ernity or pat-ernity, but it's definitely all-one or all-the-other. Also, links the half-sibgroups into "chains" s.t. for any sample in a chain, it is linked by some sequence of half-sib relationships to all other samples in that chain, and not to any outside that chain.

One practical outcome is that, if your data are really sib-dense, then you can reduce the amount of mtDNA genotyping needed (if you are rather brave). In principle, you only need to check mtDNA from 2 individuals within each half-sib-group, because if their mtDNA is the same then that whole group is Mat-Ernal, or Pat-Ernal if not (assuming highly variable mtDNA). But in fact you can do better: you only need check 2 animals from each \emph{chain}, making sure they are from the same half-sibgroup. In practice, though, once you need to mtDNA-genotype more than say 10\% of your larvae anyway, it's probably simpler to do \emph{all} of them; this will also save you trouble (years) later, when you find XHSPs and need to establish \emph{their} Ernity.

Full-sibs must of course have identical kinship patterns. So the first step is to boil down all full-sib-groups into a single Representative, and only that Rep is used in determining the half-sib-groups. (The full-groups are returned as attributes, so you can decode the output).

The algorithm assumes that the input pairwise sibship data is completely accurate--- no false-neg and no false-pos. However, that \emph{won't} be true when there are 100s or 1000s of pairs. \code{sibgrouper} includes a series of consistency checks (which means that the real algorithm is more complicated than shown here), and reports any failures so that you can go back and adjust the inputs until things work. There are other functions in the \pkg{sibgrouper} package to help you with that; see \code{package?sibgrouper}.

The basic algorithm is quite simple, \emph{if} all checks pass (except perhaps ernity, which is the last one applied and which operates on DPGs rather than individuals):

\itemize{
\item Reduce each full-sib-group to a single Representative, and only compare Representatives thereafter
\item For each animal Alex with any \emph{half}-sibs:
}

 -- Colour Alex's first half-sib, Betty, Blue

 -- For each subsequent half-sib of Alex:

 --- if it is a half-sib of Betty, then colour it Blue, else colour it Red

 -- Add Alex to both the Blue and Red groups

 -- The Blues and the Reds are the two half-sib-groups of Alex (there may be no Reds other than Alex)

\itemize{
\item Once you have all the half-sibgroups, build the chains by connecting each half-sibgroup to any other half-sibgroups that contain any of its members, and repeating until that chain stops.
}

NB this only works for non-hermaphrodite species. I think the chains are just the "equivalence classes" of any single sample in that chain, where "equivalence" is defined by "is linked by half-sib steps" and not all equivalences are directly noted in the data (which only shows "direct" HSPs).

The return value is a list with many wonderful things; read the rest of this for details.
}
\usage{
sibgrouper(
  pairs,
  sibless= NULL,
  nsibless= length( sibless),
  want= c( "all", "fgroup", "ndpg"),
  dpg_format= c( "individual", "string", "both"),
  overlook_ernity= FALSE,
  fhinco_count_type= c( "tight", "loose")
)
}
\arguments{
\item{ pairs}{dataframe with columns \code{i}, \code{j}, \code{sibness}, and perhaps more; see \code{package?sibgrouper}. You can use character \code{i} & \code{j} for clarity to tie back to specific samples, though numbers ("sample rows" in some other dataset) are probably the default.}
\item{ sibless, nsibless}{if you want it to tabulate the DPGs, you need to tell it how many samples have no sibs at all--- hence \code{nsibless}. Each will contribute 2 DPGs of size 1. If you actually want to generate DPGs that include the labels/numbers of those specific sibless ("only-children") individuals, then supply those as a vector via \code{sibless}; they should be the same mode as \code{pairs$i}.}
\item{ dpg_format}{Hmmm, not sure if this is used...}
\item{ want}{The default of "all" returns all information about DPGs (see \bold{Value}), but \emph{only} if all steps run thru without inconsistencies. "fgroup" will return immediately after the \code{finco} (full-sib-only) check, with one component called \code{fgroup} if the check succeeded, or \code{finco} if it failed. Otherwise, if [almost] all checks pass (see next arg) then \code{want="ndpg"} will return the tabulation of DPG sizes, which is succinct and the first thing you wanna look at really.}
\item{ overlook_ernity}{Provided that the \code{finco}, \code{fhinco}, and \code{hinco} checks all pass, it is possible to produce DPGs. Those DPGs may however imply inconsistent ernities, in which case \code{sibgrouper} will normally abort with a warning and an \code{erninco} attribute (see also \code{find_odd_short_loops}). You can force it to produce the DPGs anyway by setting \code{overlook_ernity=TRUE}; it still does the checks, and you'll still get the warning, but it will proceed to the end.}
\item{ fhinco_count_type}{How many comparisons "count" during the \code{fhinco} check? For a given Full-sib group, \code{tight} means only against samples that are Half-sib to at least one member of the Fgroup, whereas \code{loose} means every single comparison against another sample. You could argue for ages about which one is best. Let's not.}
}
\value{
A list with potentially lots of things. You can get rid of most of them by setting \code{want="ndpg"} or even \code{want="fgroup"} (but the latter was really just meant for testing).
If any check fails, there'll be one element named \code{<X>inco} where \code{<X>} is one of \code{f}, \code{h}, \code{fh}, or \code{ern}-- see \bold{Inconsistencies}. And that'll be almost all you get, except perhaps with ernity checks); the other return-values don't make sense if the sibships are internally inconsistent, and as soon as one check fails, there's no meaningful way to proceed to the next.
If all checks pass, or if the only failure is ernity (so there is an \code{erninco} element) but you have set \code{overlook_ernity=TRUE}, then there will be these elements, which are \emph{really} what you want:
\item{ ndpg}{tabulation of number of DPGs of each size. See also \code{nsibless} arg. Ernity is not used (wouldn't make sense to). Sneaky tip:the clearest way to see the actual sizes, is \code{matrix(<result>$ndpg,1)}.}
\item{ fgroup}{List of all the full-sib-groups; each element consists only of a bunch of mutual full-sibs.}
\item{ dpg}{List of the DPGs; each element contains the sample IDs in that DPG, including full-sibs.}
\item{ shadow_dpg}{List with the same structure as \code{dpg}, but each element of each element now shows the \emph{other} DPG that the sample-in-question is in. You could reconstruct this from \code{$dpg} and \code{$samp_dpg} but this saves you effort--- noice!}
\item{ ernity}{A vector of positive and negative integers, one element per DPG. Any two DPGs with the same value have the same ernity; any two with the same \emph{absolute} value but opposite signs have the opposing ernity.}
\item{ chainid}{DPGs can be grouped into chains connected by "degrees of sibaration"; which chain is each DPG in? No ernity checks are made for \code{chainid}; however, if the ernity check succeeds, the chains should correspond to the absolute values of \code{$ernity}.}
\item{ samp_dpg}{2-col matrix of DPG names, one row per sample. Full-sibs are included, not just the Rep of each \code{fgroup}.}
\item{ check_count}{how many comparisons were made in each check. This is the least important thing really, but it does let you report what proportion of tweaks were necessary (and thus infer roughly how many undetectable errors there might still be). There are two ways you could count the comps for \code{fhinco}; see arg \code{fhinco_count_type}.}
Most of these are long and their contents are not interesting except as grist to the data-mill; try \code{want="ndpg"} for a digestible summary (but you'll need more than just that to actually do supersibby CKMR).
\subsection{Inconsistencies}{
Inconsistencies are currently listed (sort of) as attributes \code{finco}, \code{fhinco}, \code{hinco}, or \code{erninco}. Only one of these can be non-NULL, since \code{sibgrouper} aborts after the first inco failure. I will eventually \emph{change} things so that these are regular list elements, but for now, just do \code{library(atease)} and then you can work easily via eg \code{myresult@finco}. You can use \code{\link{familize}} and other tools to help diagnose the underlying problems, which you can adjust with \code{\link{resib}}; see the demo too (or vignette, if I've made one--- but the demo is pretty comprehensive).

\code{finco} is a list of 2-col matrices, each row showing a pair who ought to be FSP in terms of their other alleged FS. Each list element refers to one "fgroup" (chain of samples linked thru FSPs).

\code{fhinco} is (I think) a list of vectors of alleged full-and-half-sibs that are fhinconsistent. Check the demo.

\code{hinco} is similar.

\code{erninco} is a list of the shortest odd-length loops between DPGs; a true set of DPGs will not contain any odd-length loops (think about it... hard!). There might also be \emph{longer} odd-length loops present, but because loops can overlap and you'll have to fix them up one-at-a-time anyway, the longer ones aren't reliable (and thus not worth reporting) until the shorter ones get fixed. You can plot any one such loop via \code{\link{plot_oddloop}} (qv).
}
}
\examples{
## sim_sibgrouper call should go here...
}
\keyword{misc}
