\name{sibgrouper-package}
\alias{sibgrouper-package}
\docType{package}
\title{How to use the sibgrouper package}
\description{
Package \pkg{sibgrouper} is meant for sorting a collection of sib-pairs (full and half) into Distinct-Parent-Groups, which are the raw ingredients for "sib-robust CKMR" (instead of individual samples). The workhorse is the eponymous function \code{\link{sibgrouper}}. You will need this iff you have within-cohort sib-rich samples, eg from larvae. If you don't need this, don't use it!

Some pairwise classifications may be wrong (eg full misclassed as half, or non-sib misclassed as half, or vice versas, or whatever). Sometimes but not always, the misclassifications will manifest as inconsistencies during \code{\link{sibgrouper}}, which will complain about them. If so, you will need to diagnose and fix the classifications manually before \code{\link{sibgrouper}} can succeed, and there are tools to help you do that: \code{\link{familize}}, \code{\link{andij}}, etc.
\subsection{Distinct parent groups}{
A DPG comprises all offspring of one single (unknown) adult that appear in the sample. Each sample is a member of exactly two DPGs, one for its Mother and one for its Father (assuming no hermaphroditism... oh yes, BTW that's a pre-condition of all of this). That's true even for a pair of full-sibs who are not sibbed with anyone else; they are both the members of one Maternal DPG and of one Paternal DPG.

You can think of the DP(G) either as the linked set of offspring, or as the (unknown) parent that bred them; if the latter, then a "link" between any two DP(G)s means that they have one or more joint offspring.

Generally we do not know the "ernity" of any particular DPG, ie whether it's linked via shared maternity or shared paternity. You can figga that out with mtDNA haplotypes, and you'll have to in the end because ernity \emph{does} matter for CKMR. \code{\link{sibgrouper}} does check for "ernal consistency" (ie that no sample is alleged to have either two mummies or two daddies), and will give the ernity of each DPG if the check succeeds. In principle, you should fix any ernity problems before proceeding to CKMR, but you can ask \code{\link{sibgrouper}} to return the DPGs anyway.

If you are a tightwad and really trust the results[*], then you could use the chains to decide the minimum reasonable set of samples to mtDNAtype. The ernities of linked DPGs must alternate (think about it... hard!) so in principle you don't need the mtDNA of \emph{every} sib-pair to deduce the full set of ernities. But that "saving" might very well be much more trouble than it's worth.

Even if ernities are inconsistent--- ie if there is ernal inconsistency :) --- \code{\link{sibgrouper}} will show how the DPGs are linked into chains. Within each chain, you could get from any DPG to any other by following links.

[*] and sometimes I would fit that description myself
}
\subsection{Genealogical pedantry}{
Yes, Half-Sib Pairs are indeed functionally identical PLOD-wise to Grandparent-Grandchild Pairs and to Full-Thiatic Pairs (eg aunt/nephew)-- the more exact term would be "2nd order kin". However, if you're sibgrouping, you're not gonna be too worried about GGPs or FTPs, which is lucky cos they obviously don't have the same (in)consistency properties and wouldn't work with \code{\link{sibgrouper}}. (But, they can happen--- and if so will likely be a source of inconsistency. Sometimes you can diagnose that.) So here I'll keep referring to "HSPs" rather than "2nd order kin", even though in other aspects of CKMR (e.g. cross-cohort sib-oriented comparisons) it's often better to do the opposite.

\code{\link{sibgrouper}} is easy when there are no inconsistencies. The more sibs you have, though, the more chance of inconsistencies. They need to be fixed \emph{manually} (automatic is impossible), and fixing a lot of them is a \emph{gruelling} miserable process. Here are some reasons why it's hard:

\itemize{
\item long tails to PLOD distros (especially lower tails?)
\item 3rd-order kin are a real thing
\item correlated PLODs from FS to their HS
\item occasional FTPs (lookalikes to HSPs, but completely different kinsequences)
\item very occasional inbreeding?
}

INPUT AND WORKFLOW

The input is a dataframe of putative sib-pairs first produced by \code{kinference::find_HSPs} (qv) or equivalent, then augmented and tweaked by You. It must have two columns \code{i} and \code{j} referencing sample-pairs (either by number, or by some character code that you understand), a numeric column \code{PLOD}, and a mandatory character column \code{sibness} to show the classification of each pair. You will create \code{sibness} yourself, and you may then need to manually tweak some classifications later if \code{\link{sibgrouper}} finds inconsistencies. The dataframe is \emph{not} supposed to contain \emph{all} pairwise comparisons, just those that surely are or might just be sib-pairs.

There are 3 classifications allowed in \code{sibness}, which is case-insensitive:

\itemize{
\item Full-sibs are \code{F} or \code{B} (for "Both parents shared")
\item Half-sibs are \code{H} or \code{O} (for "One parent shared")
\item Non-sibs are "X" or "" or " ".
}

Although \code{\link{sibgrouper}} ignores the non-sibs, it's perhaps useful to include them so that you can check whether they are misclassed, and fix them more easily.

As an example, you'd start with something from \code{kinference::find_HSPs} (qv), with a generous \code{keep.thresh} (so that you're pretty sure no HSPs will be left out), eg

\preformatted{
  allsibsplus <- kinference::find_HSPs( ..., keep_thresh=<blah>)
}

Have a look at a histo to see where the dips are that most cleanly separate HSPs from non-sibs, and also where you can probably set a safe threshold that avoids carrying a vast number of obvious non-sibs along. (\emph{Don't} use these exact numbers--- do I really need to say that?!) Then make \emph{provisional} classification in a \code{sibness} column, eg:

\preformatted{
  siblist <- allsibsplus \%where\% (PLOD > -10))
  isibord <- findInterval( siblist$PLOD, c( 20, 130) # 0, 1, or 2
  siblist$sibness <- c( '', 'h', 'F')[ 1+isibord]
}

Now try \code{\link{sibgrouper}}. If it runs thru without warnings, then all your classifications are plausible, and you can go on to the more important task of using the DPGs (or one representative of each) in CK comparisons with \bold{other} sets of samples, and analysing the outcomes via CKMR.
}
\subsection{Oh dear inconsistencies}{
But you're still reading, so I guess it didn't just run thru :(

There are four levels of checks in \code{\link{sibgrouper}}. They are checked in order, and as soon as one level of check fails, \code{\link{sibgrouper}} returns with information on the failures. IE, it does not try to run the other checks, nor to produce the DPGs. Failing a check means that a specific attribute will be set, and there will be a warning. (Still \bold{to do}: change these attributes into regular elements of the list, that can be accessed with \code{$}. There's no point in keeping the distinction.)

The first basic idea are that a pair of Full-sibs must have the same \emph{ancestral} kinship as each other to any other sample (since they had the same mum and the same dad). The second idea is that Half-sibs must share either a mum, or a dad, but not both; so the half-sibs of any sample must fall into at most two sets, one linked via maternity and one paternity, and all those in each set must be half (or full) sib to each other. The third idea is that not only does each sample have exactly two parents, but it has one female one and one male one--- not two mummies nor two daddies.

The checks are as follows, with the first two being concerned with Full-sib mutual consistency, the third with Half-sib consistency, and the fourth with

mummy-vs-daddy stuff.

1. For each Full-sibset of samples (ie where a chain of pairwise full-sibness connects every two members), all members should be Full-sib to each other. Attribute of failure is \code{finco}.

2. For each Full-sibset: any animal that is Half-sib to at least one member of the Full-sibset, should be Half-sib to all of them. Attribute of failure is \code{fhinco}.

Now we can reduce each Full-sibset to a single representative (since the Full-sibset members are now known to have identical kinships to any other sample). Those, plus all samples that don't have any Full-sibs, can now only be related to each other thru at most one parent; ie, they are Half-sibs or "unrelated". Since Full-sibs are out of the picture, the next check is:

3. For each remaining sample, do its Half-sibs fall into exactly two subsets, each subset being entirely Half-sib to itself and itself only? (One or both subsets can be empty.). Attribute of failure is \code{hinco}.

If those three checks all pass, it is possible to produce DPGs (and you can force \code{\link{sibgrouper}} to do so)--- but they may not imply consistent sexes for the parents. The final check is:

4. Can the DPGs (two for each sample) be linked so that each sample has one DPG (and thus one parent) of each "ernity"?
}
\subsection{Oh dear workflow}{
The rest of the workflow is about manually adjusting some entries in \code{sibness} until you get sensible, or at least consistent, results. It's always a good idea to keep track of "manual" adjustments to datasets, so let's first add a column for that:

\preformatted{
  siblist$manual <- FALSE
}

(Even if you don't do so, \code{\link{resib}} will add it for you automatically.)

The dataframes used in all this are pretty simple so you \emph{can} do adjustments and inspections purely by hand--- but the pairwise \code{i} and \code{j} (which are not necessarily in order) make it pretty tedious. It's easier to use the function \code{\link{resib}}, as shown below.

Anyway, you could start your adjustment process by using \code{kinference::split_FSPs_from_HSPs} (qv) to help improve decisions near the HSP/FSP "boundary". I won't show that here in detail, but say you thereby decided that the pair (1055, 2741) should actually be FSP not HSP even though their PLOD was below 120. Then you can do

\preformatted{
  siblist <- resib( siblist, 1055, 2741, 'F')
}

You can inspect what's happened via either via some ugly handwritten code:

\preformatted{
  siblist \%where\% (((i==1055) & (j==2741)) | (i==2741) & (j==1055)))
}

or more simply via \code{andij( siblist, c( 1055, 2741))}). Note that \code{\link{andij}} and its mates \code{\link{orij}} and \code{\link{notij}} can handle more than two samples, but here we only want to see a single pair.
}
\subsection{Ernity failure}{
The first three checks are \emph{relatively} easy to resolve because they are "local" to each sample, only involving one or two degrees of separation in kinspace and therefore not too many samples. However, ernity checks are global, and may involve hundreds or thousands of samples. They might be really hard to diagnose just from PLOD stuff...

By far the easiest and best way to check, is with mtDNA data for every sample. In principle you might be able get away with many fewer samples via the ernity-chains; but if ernity has failed, that's not gonna work, is it?! Of course, if the number of haplotypes is limited, you will still have to \emph{think} slightly even with mtDNA data, but at least you should not need a quantum computer to figga it out.
}
\subsection{Diagnosing ernal inconsistencies}{
There are two further tools which might help narrow down the search for ernal inconsistencies (it is a bit overwhelming to discover merely that there's an ernity problem somewhere in a linked set of 1013 larvae...). The first, \code{\link{find_odd_short_loops}}, finds the smallest set(s) within which there must be ernal inconsistency somewhere, within some set of samples; this works "bottom-up" to find shortest self-loops from a sample back to itself, and if that loop has an odd number of steps, then there's ernal inconsistency within it.

The second tool, \code{loopagroopa}, isn't coded (yet) but apparently I have worked out an algorithm and written in up on my Remarkable... It breaks up chains into singly-connected parts that cannot loop back to themselves; any ernity failure must occur only within such a part, not between them, so this can break the problem up in a "top-down" way. The algorithm is apparently a bit similar to \code{\link{find_odd_short_loops}}...
}
\subsection{Mtdna and ernity}{At some point you'll need mtDNA, and that should help a huge amount with diagnosing ernity woes. There's no code for that yet, but I guess I will add some when I've tried it for real. The first place to start is with estimating haplotype frequency (obviuosly) and then error rates based on full-sib groups, and then on half-sib groups that appear "likely" to be Mat-ernal (ie to possess Mat-ernity). Then I think it will be pairwise comps between linked DP(g)s, looking for links that appear to be between two Maternal or two Paternal DPGs.
}
}
\section{Faq}{
\itemize{
\item Can't I just call an \code{autofix} to sort out the inconsistencies?
}

 -- Ha! Young people these days... Absolutely no chance. Your data, your problem. AFAICS it's impossible to autofix anything except the ones that are so simple that you can do them manually.

\itemize{
\item What advice would you give on working with sibby larval datasets?
}

 -- Try to avoid larvae if you can (but you can't always)

 -- Don't sample too many of the bloody things.

\itemize{
\item I have ernity failure in a dataset of thousands of larvae. I don't want to wait for mtDNA (though I promise that the mtDNA data is coming). What should I do meanwhile?
}

 -- Well, my \emph{guess} is that ernity failures are most likely thru samples that have just two "Half-sibs" of different ernity (ie not HS to each other)--- but one of those "HSPs" is actually a misclassed UP (or weaker kin), so that two chains have been linked up that shouldn't be. Just get that mtDNA...
}
\details{Dataframe that normally comes originally from \code{kinference::find_HSPs} (qv) but has been augmented.
}
\keyword{misc}
