# This is package sibgrouper 

"%n%" <-
function( i, j) { 
  jtheni <- i > j
  first <- i
  second <- j
  first[ jtheni] <- j[ jtheni]
  second[ jtheni] <- i[ jtheni]
  paste( first, second, sep='\001')
}


".onLoad" <-
function( libname, pkgname){
  ns <- asNamespace( pkgname)
  ksenv <- assign( 'ksenv', new.env( parent=ns), ns)
  ksenv$kinsymbols <- default_kin_symbols()
}


"andij" <-
function( siblist, ij) siblist %where% ((i %in% ij) & (j %in% ij))


"check_ernity" <-
function( nlocal=sys.parent()) mlocal({
  nd <- length( dpg) # ndpg is the tabulation
  # At this point there's just one fgroup rep in each DPG
  
  # Direct links between DPGs, ie a shared child
  s1 <- matrix( FALSE, nd, nd, dimnames=rep( list( names( dpg)), 2))
  xx <- cbind( dpgnam, shadow_dpgnam)
  s1[ xx] <- 1
  s1[ xx[,2:1]] <- 1
  # arguably not needed cos shadow_dpg is right, but why not...
  
  ernity <- rep( 0, nd) # empty to start
  RED <- BLUE <- 0
  all_ernity_fails <- list()
  i <- 1 # a good place to start
  
  while( !is.na( i)){
    # Process several i's within this 
    # Allow chains to be distinguished by "shade" (ie abs ernity)
    RED <- RED + 1
    BLUE <- BLUE - 1
    COLOUR <- RED
    
    ernity_fail <- list() # from this i

    repeat{
      ernity[ i] <- COLOUR
      
      # Direct links:
      j <- which( colSums( s1[ i,,drop=FALSE])>0)

      # Do any already have the WRONG colour? ie same as current i's?
      uhoh <- j[ ernity[ j] == COLOUR]
      if( length( uhoh)){
        ernity_fail <- c( ernity_fail, list( 
            names( dpg)[ unique( c( which( abs( ernity)==abs( COLOUR)), uhoh))]
          ))
      }
      
      # Set ernity of new links, to opposite
      COLOUR <- (-COLOUR)
      i <- j[ ernity[ j]==0]
      if( !length( i)){
    break
      }
    } # links from i
     
    if( length( ernity_fail)){
      all_ernity_fails <- c( all_ernity_fails, list( ernity_fail))
    }
    
    i <- match( 0, ernity, NA)    
  } # while chain

  chainid <- abs( ernity) # store this, regardless of ernity success
  OK <- !length( all_ernity_fails)
 
  if( !OK){
    warning( 
        "Ernity fails; see 'erninco' attrib for _minimal_ deffo problems",
        call.=FALSE)
    result@chainid <- chainid
    result@erninco <- find_odd_short_loops( shadow_dpg)
  }

OK # return
})


"check_fhinco" <-
function( nlocal=sys.parent()) mlocal({
  # New check: H-consistency of F-groups
  # This is ugly cos it replicates later code re 'is_HSP', but without excluding FSPs...
  count <- 0 # number of failable checks
  fhinco <- with( pairs, { # Avoid pollution with 
    ij <- sort( unique( c( i, j))) # ALL of them including all fgroup members, not just rep
    n <- length( ij)
    i <- match( i, ij)
    j <- match( j, ij)
    is_HSP <- matrix( FALSE, n, n)
    is_HSP[ cbind( i, j)] <- TRUE
    is_HSP[ cbind( j, i)] <- TRUE
    diag( is_HSP) <- FALSE
    
    fhinco <- list()
    for( fg in fgroup){
      ifg <- match( fg, ij)
      halfies <- is_HSP[ , ifg]
      rsh <- rowSums( halfies)
      
      # H-sets must match entirely
      
      # How many checks are we doing? Arguable!
      # Generous defn is: _every_ samp compared against this fgroup
      # must have same H-status
      # Tight-arse defn is: only amongst samps that are H to at least 1
      # member of fgroup
      
      if( fhinco_count_type=='tight'){
        n_halfies_to_some <- sum( colSums( halfies)>0)
        count <<- count + n_halfies_to_some * (length( fg)-1)
      } else {
        count <<- count + n * (length( fg)-1) # outside with()
      }
      
      some <- which( rsh>0) %except% ifg # all HALF-sibs of any of this FG
      all <- which( rsh==length( fg))
      baddies <- some %except% all
      if( length( baddies)){
        fhinco <- c( fhinco, list( c( fg, ij[ baddies]))) # ready for familize()
      }
    } # for fgroup
  return( fhinco)
  })
  
  OK <- !length( fhinco)
  if( !OK){
    warning( "Inconistent H's for some F-groups; see 'fhinco' attrib",
        call.=FALSE)
    result@fhinco <- fhinco
  }
  
  result@check_count <- c( result@check_count, fhinco=count)
  OK
# return( local.return( OK))
})


"check_finco" <-
function( nlocal=sys.parent()) mlocal({
  # Sanity-check fgroups: each one, all members should appear as each other
  # Keep track of overall 
  count <- 0 # number of failable checks
  
  # got bitten by goddamn stringsAsFactors here :///
  get_combos <- function( x){
      result <- with( 
          expand.grid( i=x, j=x, stringsAsFactors=FALSE) %where% (i<j), 
          i %n% j)
      count <<- count + length( result)
    return( result)
    }
    
  fsp_merged <- with( fsp, i %n% j)
  implied_combos_actually_in_fsp <- FOR( fgroup,
    match( get_combos( .), fsp_merged, 0) > 0)

  all_icaif <- sapply( implied_combos_actually_in_fsp, all)
  OK <- all( all_icaif)
  if( !OK) {
    warning( "Implied FSPs not actually present; check 'finco' attribute",
        call.=FALSE)
    # Repeating the code here since usually no
    result@finco <- FOR( which( !all_icaif), {
        combos <- get_combos( fgroup[[ .]])
        uncombine( combos[ !implied_combos_actually_in_fsp[[ .]] ]) # 2col matrix
      })
  }
  
  result@check_count <- c( result@check_count, finco=count)
return( local.return( OK))  
})


"check_hinco" <-
function( nlocal=sys.parent()) mlocal({
warning( "check_hinco(): prolly otiose thx2 new findncheck_hsibsets()")

  hinco <- list()
  for( thisi in 1 %upto% n) {
    hsibsets_with_me <- which( in_hsibset[, thisi])
    my_hsibsets <- hsibsets[ hsibsets_with_me]
    umy_hsibsets <- unique( my_hsibsets)
    if( length( umy_hsibsets) < 2) {
  next # OK; just one hsibset
    }

    if( length( umy_hsibsets)==2) { # check there's no overlap between these
      mm <- match( umy_hsibsets, my_hsibsets)
      sin <- in_hsibset[ hsibsets_with_me[ mm], ] # 2 rows
      sin[,thisi] <- FALSE
      if( !any( sin[1,] & sin[2,])) {
  next # OK; no overlap
      }
    }

    # >2 hsibsets, or 2 hsibsets that overlap
    ## better name 'em
    hinco <- append( hinco, umy_hsibsets)
  } # for thisi

  OK <- !length( hinco)
  if( !OK){
    warning( "Half-hsibsets are inconsistent; check 'hinco' attrib")
    hinco <- unique( unlist( hinco))
    result@hinco <- hinco
  }
return( local.return( OK))
})


"default_kin_symbols" <-
function() c( UP=' ', HSP='+', FSP='\u2588', DUP='\u00B7')


"enumerate_nonlooperoos" <-
function( dpgu, shadow_dpgu){
### wants unlisted versions of dpg and shadow_dpg
### so length==2*n_samps_remaining
scatn( 'Loop agg NYI')
return()

  dpgs <- unique( dpgu)
  nd <- length( dpgs)
  s1 <- matrix( FALSE, nd, nd, dimnames=rep( list( dpgs), 2))
  xx <- cbind( dpgnam, shadow_dpgnam)
  s1[ xx] <- 1
  s1[ xx[,2:1]] <- 1

  slist <- list( s1)
  has_self <- rep( FALSE, nd)
  repeat{
    snext <- 0*s1
    n <- 1+length( slist)
    for( l in 1 %upto% ((n-1) %% 2)){
      snext <- snext + slist[[l]] %**% slist[[n-l]] 
    }
    snext[ snext>0] <- 1
    has_self <- has_self | (diag( snext) > 0)
    diag( snext) <- 0
    slist[[n]] <- snext
    if( slist)...
  }
}


"familize" <-
function( 
  siblist, 
  want_numeric= FALSE,
  order= NULL,
  symbols= kin_symbols(),
  compact= FALSE,
  whatever_you_say_boss= FALSE
){
  siblist$sibness <- toupper( siblist$sibness)
stopifnot(
    all( unique( siblist$sibness) %in% cq( F, B, H, O, X, '', ' ')),
    length( symbols)==4,
    is.character( symbols),
    all( nchar( symbols, type='width')==1)
  )
  
  siblist <- within( siblist, {
      sibness <- c( F='F', B='F', H='H', O='H')[ sibness]
      sibness[ is.na( sibness)] <- 'U'
    })
  # siblist <- siblist %where% (sibness %in% c( 'F', 'H'))
  
  extract.named( siblist)   # i j PLOD all now directly accessible

  # Check no symmetric ones. Should never be...
  `%n%` <- function( i, j) NULL
  body( `%n%`) <- if( is.numeric( i)){
      quote( i+1/j) 
    } else {
      quote( paste( i, j, collapse='\001'))
    }
  
  if( any( duplicated( c( i %n% j, j %n% i)))){
stop( 'YOU HAVE FUCKED UP, WORM! (ie duplicated pairs)')
  }

  orig_ij <- unique( c( i, j))
  i <- match( i, orig_ij)
  j <- match( j, orig_ij)
  n <- length( orig_ij)
  cbij <- cbind( i, j)

  if( n>100 && !whatever_you_say_boss){
    scatn( "Stopping cos big n (%i); if you reeeally want this" %&% 
        "set whatever_you_say_boss=TRUE", n)
stop()
  }

  PLODmat <- kinmat <- matrix( 0, n, n, 
      dimnames=rep( list( '.' %&% orig_ij), 2))
  PLODmat[ cbij] <- PLOD
  PLODmat <- PLODmat + t( PLODmat)
  # Now the ones that weren't included (incl diag) need PLOD set to NA
  # Anything _exactly_ zero... too lazy, perhaps
  in_cbij <- matrix( FALSE, n, n)
  in_cbij[ cbij] <- TRUE
  in_cbij <- in_cbij | t( in_cbij)
  PLODmat[ !c( in_cbij)] <- NA

  # Numeric kinship order, from 0 ("UP") to 3 (myself)
  kinmat[ cbij] <- c( F=2, H=1, U=0)[ sibness]
  kinmat <- kinmat + t( kinmat)
  diag( kinmat) <- 3 # cos it's not 0, it's not 1, and it's not 2...

  if( is.null( order)){
    dissim <- dist( kinmat)
    order <- hclust( dissim)$order
  } else {
    if( !is.character( order) || !all( substring( order,1, 1)=='.')){
      order <- '.' %&% order # to match dimnames    
    }
stopifnot( my.all.equal( sort( order), sort( rownames( kinmat))))
  }

  PLODmat <- PLODmat[ order, order]
  kinmat <- kinmat[ order, order]

  # Let's get a char
  if( !want_numeric){
    kinmat[] <- symbols[ kinmat+1]
    oldClass( kinmat) <- c('noquote', 'right') # right-justified too
    
    PLODmat <- format( round( PLODmat)) # character
    PLODmat <- sub( 'NA', ' -', PLODmat)
    diag( PLODmat) <- sub( '-', '+', diag( PLODmat), fixed=TRUE) # to keep width
    oldClass( PLODmat) <- 'noquote'
  }

  if( compact){
    # Remove initial dot from dimnames--- this is just for display
    dimnames( kinmat) <- lapply( dimnames( kinmat), substring, 2)
    kinmat <- compacto( kinmat, gap=0L, extra='|')
  }
returnList( kinmat, PLODmat)
}


"fill_out_dpgs" <-
function( nlocal=sys.parent()) mlocal({
  # Organize DPGs, each with all offspring from exactly one adult.
  # Merge FS back in, and add only-children
  # Main work already done by earlier funs; this is tidy-up
  # return_hss is list, each elt one DPG (character vector)
  # All this is done on the original-names/numbers scale...
  # ... for better or worse! Hence as.character() in places
  # cos return_hss always is character0
  
  dpg <- return_hss
  
  # Ready to add fgroups
  # Each hss can match several fgroups...
  # ... but each fgroup rep should match either 0 or 2 hss
  rhssu <- unlist( return_hss)
  hssnum <- rep( 1:nhss, lengths( return_hss))
  # table( table( rhssu)) will be all 2's

  # ihss has 1 rowper samp, showing 
  rownames( ihss) <- ij
  ifgroup <- match( ij, names( fgroup), 0)
  oihss <- ihss

  # Add remaining elts of fgroups whose fgroup rrep is in return_hss  
  effers <- as.character( unlist( fgroup)) # should be unique
  xij <- c( ij, effers %except% names( fgroup)) # same as except(ij)
  
  fgroupnum <- rep( seq_along( fgroup), lengths( fgroup))
  mfgrep <- match( names( fgroup), ij, NA)
  effers_ihss <- ihss[ mfgrep,,drop=FALSE][ fgroupnum,,drop=FALSE]
  rownames( effers_ihss) <- effers
  effers_ihss <- effers_ihss[ !is.na( effers_ihss[,1]), ]
  ihss <- rbind( ihss, 
      effers_ihss[ rownames( effers_ihss) %except% names( fgroup),, drop=FALSE])

  # ... Also, any fgroups WITHOUT any members that are also HSPs---  
  # *twice* cos 2 parents!
  # Do named only-children at the same time; same as
  # ... fgroup with 1 member and no HSPs
  fsonly <- names( fgroup)[ is.na( mfgrep)]
  if( length( sibless)){
    temp_fgroup <- c( fgroup, named( as.list( sibless)))
    fsonly <- c( fsonly, sibless)
  } else {
    temp_fgroup <- fgroup
  }

  if( length( fsonly)){
    # Duplicated DPGs, but with different codes
    halfless_fgroup <- temp_fgroup[ fsonly]
    fsonly_ihss2 <- nhss + 2*rep( seq_along( fsonly), 
        times=lengths( halfless_fgroup))
    fsonly_ihss <- cbind( fsonly_ihss2-1, fsonly_ihss2)
    rownames( fsonly_ihss) <- unlist( halfless_fgroup, use.names=FALSE)
    ihss <- rbind( ihss, fsonly_ihss)
  }  

  # ... and turn into *complete* list of DPGs
  # Vector of dpgs by sample "name" (which will be duplicated, and rightly so)
  dpg <- split( rep( rownames( ihss), 2), ihss)
  names( dpg) <- 'DPG_' %&% seq_along( dpg)

  # ... have I ****ed up yet?
  # table( table( unlist( dpg)))

  # Check that ihss enumerates the same elements (ie order hasn't been switched)
  checko <- mapply( function( x, y) all( x %in% y), 
      return_hss, dpg[ seq_along( return_hss)])
  if( !all( checko)){
stop( "split() has buggered up the order, in fill_out_dpgs()... :/")
  }

  # Get "shadow" DPGs--- these are also the links, for ernitize()
  # Each samp is in 2 DPGs, so pick the one that doesn't match
  # the DPG you're currently looking at
  dpgnam <- shadow_dpgnam <- rep( names( dpg), lengths( dpg))
  udpg <- unlist( dpg, use.names=FALSE)  
  for( i in 1:2){
    dpglookup <- names( dpg)[ ihss[ udpg,i]]
    same <- dpglookup==dpgnam
    shadow_dpgnam[ same] <- names( dpg)[ ihss[ udpg,3-i][ same]]
  }
  shadow_dpg <- split( shadow_dpgnam, dpgnam)[ names(dpg)] # get order right

  # Tabulate DPGs, adding in any sibless samples
  ndpg <- tabulate( lengths( dpg))
  if( !length( sibless) && (nsibless>0)){
    # ie only-children do exist, but were not "named" in sibless
    ndpg[1] <- ndpg[1] + 2*nsibless #  2 parents of each only-child
  }
})


"find_bodysnatchers" <-
function(
    hsp,
    fgroup= NULL,
    ppn_hlost
){
## Experimental detection of oversibby Bodysnatchers
## who wanna be everyone's HS but the everyones aren't each others' HSes enough.
## Uses some ideas from sibgrouper(), but ignores FSPs...
## so make sure you use sibgrouper() first to get the fgroup
## then pass the @fgroup attrib into here

  # Force supply of hlost
  stopifnot(
    is.numeric( ppn_hlost),
    length( ppn_hlost)==1,
    ppn_hlost * (1-ppn_hlost) >= 0
  )

  # Each full-sib group gets replaced by its first member
  fgrep <- sapply( fgroup, '[', i=1) # as.vector( full_groups)

  # Only check one Representative from each Full group
  for( ifg in seq_along( fgrep)) {
    hsp$i[ hsp$i %in% fgroup[[ ifg]]] <- fgrep[ ifg]
    hsp$j[ hsp$j %in% fgroup[[ ifg]]] <- fgrep[ ifg]
  }

  swappo <- hsp$j < hsp$i
  hsp[ swappo, cq( i, j)] <- hsp[ swappo, cq( j, i)]
  hsp <- hsp[ !duplicated( hsp[,cq( i, j)]),]

  extract.named( hsp)
  ij <- sort( unique( c( i, j)))
  n <- length( ij)

  # Remap i & j into the n "relevant" samples
  i <- match( i, ij)
  j <- match( j, ij)
  is_HSP <- matrix( FALSE, n, n)
  is_HSP[ cbind( i, j)] <- TRUE
  is_HSP[ cbind( j, i)] <- TRUE
  diag( is_HSP) <- FALSE # unlike sibgrouper

  # Construct the two half-sib-groups of each sample

  resulto <- data.frame(
      i= 1:n,
      h= colSums( is_HSP) # num HSes of this one
    )

  hinter <- rep( 0, n) # num HSPs among HSs of this one
  evalq({ # for debugging speed
    for( thisi in which( rowSums( is_HSP)>1)) {
      hsibs <- which( is_HSP[ ,thisi])
      eg <- as.matrix( expand.grid( ii=hsibs, jj=hsibs) %where% (ii<jj))
      hinter[ thisi] <- sum( is_HSP[ eg])
    }
  })

  resulto$hinter <- hinter
  resulto <- within( resulto, {
    i <- ij[ i] # back to original code
    m <- h %/% 2
    # There is a neater formula here
    # gotta handle odd & even tho
    min_hinter <- m*(m-1)/2 + (h-m)*(h-m-1)/2
    signif <- pbinom( hinter, size=min_hinter, prob=1-ppn_hlost)
  })

  resulto <- resulto %without.name% 'm'
  resulto <- resulto[ order( resulto$signif),]

return( resulto)
}


"find_fgroups" <-
function( nlocal=sys.parent()) mlocal({
  fsp <- pairs %where% (sibness=='F')

  if( nrow( fsp)) {
    full_groups <- kinference::drop_dups_pairwise_equiv( 
        fsp[,cq(i,j)], want_groups=TRUE)
    fgroup <- full_groups@groups
    names( fgroup) <- do.on( fgroup, .[1])
  } else {
    fgroup <- list()
  }
  
  result@fgroup <- fgroup
})


"find_odd_short_loops" <-
function( sdpg){
### wants shadow_dpg; can supply entire sibgrouper() output instead
  if( 'shadow_dpg' %in% names( sdpg)){
    sdpg <- sdpg$shadow_dpg
  }
  
  nambo <- rep( names( sdpg), lengths( sdpg))
  sdpg <- unlist( sdpg, use.names=FALSE)
  names( sdpg) <- nambo

  dpgs <- sort( unique( sdpg))
stopifnot( my.all.equal( dpgs, sort( unique( names( sdpg)))))
  nd <- length( dpgs)
  d1 <- match( names( sdpg), dpgs)
  d2 <- match( sdpg, dpgs)
  # if( sparse && require( 'Matrix', quietly=TRUE))...
  # Just gonna assume Matrix--- it *is* a lot faster cos this is super-sparse

  s1 <- sparseMatrix( c( d1, d2), c( d2, d1), x=1, dims=c( nd, nd))
  s1 <- as( s1, 'nsparseMatrix') # 0s and 1s, why not eh
  # ... don't bother to record symmetry
  
  if( FALSE){ # non-Matrix
    s1 <- matrix( 0, nd, nd)
    s1[ cbind( d1, d2)] <- 1
    s1[ cbind( d2, d1)] <- 1
  }
 
  # COLUMNS of slist[[n]] are linkees from that colnum in n steps
  sloops <- list()
  slist <- list( s1)
  sn <- s1
  has_self <- rep( FALSE, nd)
  repeat{
    n <- 1+length( slist)
    so <- sn # "old" s, from PoV of this iteration... 

    # sn <- t( s1) %*% so, ie...
    sn <- (crossprod( s1, so) > 0) + 0
    # sn <- as( sn, 'nsparseMatrix') # 0s and 1s, why not eh    
    
    if( n==2){
      diag( sn) <- 0 # no to-and-fro!
    } else {
      # Elim end-links that are duplicates of an *even* number of steps back
      for( l in seq( n-2, 1, by= -2)){
        # sn <- sn * (1-slist[[l]]) ie sn := sn AND NOT slist[[l]]
        sn <- sn - sn * slist[[l]]  # sparsity-preserving version
      }
    }
    
    selfy <- diag( sn) > 0
    problemo <- (n %% 2 == 1) & selfy
    
    sloops[[ n]] <- which( selfy)
    has_self <- has_self | selfy

    #### diag( sn) <- 0 # Don't restart a loop from yourself
    slist[[n]] <- sn
    if( any( problemo) || !sum( sn)){ # latter if we have run out of loops
  break
    }
  }

  # Look at each OSL and figga out its constituents. Still works if all good.
  odsholo <- FOR( which( problemo), 
      find_sloop( ., slist)) 

  odsholo <- odsholo[ !duplicated( odsholo)]
  odsholo <- FOR( odsholo, dpgs[ .])
  names( odsholo) <- NULL
return( odsholo)
}


"find_sloop" <-
function( i, slist, n=length( slist)){
  # Start from the end...
  tos <- all <- i
  s1 <- slist[[1]]
  if( s1 %is.a% 'sparseMatrix'){
    rowSums <- Matrix::rowSums
  }
  
  r"--{
  By defn, in an loop of odd length n, if eg s^k[i,j]>0 and j leads to i in the remaining n-k steps, then s^(n-k)[i,j] > 0. Thus we only need to check the 2nd "half" of the chain.
  }--"
 
  for( l in (n-1) %downto% ((n+1) %/% 2)){
    candis <- which( slist[[l]][,i] > 0) 
    froms <- candis[ rowSums( s1[ candis, tos, drop=FALSE]) > 0]
    all <- c( all, froms)
    tos <- froms
  }
return( sort( all))
}


"findncheck_hsibsets" <-
function( nlocal=sys.parent()) mlocal({
  is_HSP <- matrix( FALSE, n, n)
  is_HSP[ cbind( i, j)] <- TRUE
  is_HSP[ cbind( j, i)] <- TRUE
  diag( is_HSP) <- TRUE # required for alg below

  hsibsets <- character( 2*n)

  in_hsibset <- matrix( FALSE, 2*n, n)

  # Construct the two half-hsib-groups of each sample
  count <- 0
  chequerfail <- list()
  for( thisi in 1 %upto% n){ # copes with n==0 !
    colour <- rep( 0, n)
    hsibs <- c( j[ i==thisi], i[ j==thisi])
    if( length( hsibs)<2){
      # Assume none at all...
      in_hsibset[ 2*thisi-(0:1), thisi] <- TRUE
      hsibsets[ 2*thisi-(0:1)] <- as.character( ij[ thisi])
      if( length( hsibs)==1){ # add it to one hsibset
        hsibsets[ 2*thisi-1] <- 
            paste( ij[ sort( c( thisi, hsibs))], collapse=',')
        in_hsibset[ 2*thisi-1, hsibs] <- TRUE
      }
  next
    }
    
    if( any( duplicated( hsibs))) {
      # Shoulda been picked up by sanity-check at start, but JIC...
stop( sprintf( "Duplicated hsib for %s", as.character( ij[ thisi])))
    }

    hsib1 <- hsibs[1]
    colour[ hsibs] <- ifelse( is_HSP[ hsibs, hsib1], 1, 2)
    
    # Check "chequerboard"
    inset1 <- which( colour==1)
    inset2 <- which( colour==2)
    # All set1 are mutual HSPs?
    OK <- sum( is_HSP[ inset1, inset1]) == sqr( length( inset1))
    if( OK && length( inset2)){
      # All set2 are mutual HSPs?
      OK <- sum( is_HSP[ inset2, inset2]) == sqr( length( inset2))
      # No intersection between set1 & set2
      OK <- OK && (sum( is_HSP[ inset1, inset2])==0)
    }
    count <- count + 
        length( inset1) * (length( inset1)-1) +
        length( inset2) * (length( inset2)-1) +
        length( inset1) * length( inset2)
        
    if( !OK){
      chequerfail <- c( chequerfail, list( 
        ij[ c( thisi, hsibs)] ))
    }

    type1set <- sort( c( thisi, inset1))
    type2set <- sort( c( thisi, inset2))

    in_hsibset[ cbind( 2*thisi-1, type1set)] <- TRUE
    in_hsibset[ cbind( 2*thisi, type2set)] <- TRUE

    # Use original i,j instead of remapped
    type1str <- paste( ij[ type1set], collapse=',')
    type2str <- paste( ij[ type2set], collapse=',')

    hsibsets[ 2*thisi-1] <- type1str
    hsibsets[ 2*thisi] <- type2str
  }
  
  OK <- length( chequerfail)==0
  if( !OK){
    warning( "Chequerboard fail for some Hhsibsets; see 'hinco' attrib",
        call.=FALSE)
    dupfails <- duplicated( lapply( chequerfail, sort))
    result@hinco <- unique( chequerfail[ !dupfails])
  } else {
    # hsibsets (technically a vector) is really 2-row matrix per sample
    # Also, entries in hsibsets refer to orig sampnames ie NOT to recoded ij
    uhss <- unique( hsibsets) # including singletons

    # Which sibset-number is each sample (i) in?
    ihss <- matrix( match( hsibsets, uhss), n, byrow=TRUE)

    nhss <- length( uhss)
    return_hss <- strsplit( uhss, ',', fixed=TRUE) # orig sampnames
    
    # Recoded version using indices into ij, not orig sampnames
    hss <- lapply( return_hss, 
        match, table=ij) # now using internal ij (for non-fulls only)
    lhss <- lengths( hss)
  }  
  
  result@check_count <- c( result@check_count, hinco=count)  
  
  # Trying to debug debug of local.return in R4.1...
#  scatn( 'Parent:')
#  print( parent.frame())
#  print( lsall( parent.frame()))
# return( local.return( OK))
OK # return
})


"first_fhinco" <-
function( X, which=c( 'fhinco', 'hinco')){
  which <- match.arg( which)
  X <- attr( X, which)
  if( is.null( X)){
return( integer()) # whatever you say boss
  }
  
  fh1 <- X[[1]]
  overlap <- do.on( X, any( . %in% fh1))
return( unique( unlist( X[ overlap]))) # unsorted better
}


"first_hinco" <-
function( X) first_fhinco( X, which='hinco')


"FOSL" <-
function( sbgout){
stop( "NYI!")
  # Find odd-numbered short loops
}


"foslno" <-
function( dpgu, shadow_dpgu){
### wants unlisted versions of dpg and shadow_dpg
### so length==2*n_samps_remaining
  dpgs <- unique( c( dpgu, shadow_dpgu))
  nd <- length( dpgs)
  s1 <- matrix( FALSE, nd, nd, dimnames=rep( list( dpgs), 2))
  xx <- cbind( dpgu, shadow_dpgu)
  s1[ xx] <- 1
  s1[ xx[,2:1]] <- 1

  sloops <- list()
  slist <- list( s1)
  has_self <- rep( FALSE, nd)
  repeat{
    snext <- 0*s1
    n <- 1+length( slist)
    
    

    for( l in 1 %upto% (n %/% 2)){
      # Should be x %**% t(y) but y is symm
      m <- slist[[l]] %**% slist[[n-l]]
      snext <- snext + m # (m+t(m)) / 2
    }
    # Some kinda symm patch-up needed???
stopifnot( all( snext==t(snext)))

    r"--{ 
    Ensure snext is *shortest* path. If there's two OSLs to i involving DPG j and one is odd but one even, then I think there's no loss because there will already be a shorter OSL involving j
    }--"
    
    for( l in 1 %upto% (n-1)){
      snext <- snext * (1-slist[[l]])
    }

    if( n %% 2== 0){
      # Elim empty sloops, ie returns along same path!
      diag( snext) <- diag( snext) - rowSums( slist[[ n %/% 2]])
    }
    
    snext[ snext>0] <- 1 # mebbe multiple paths of this length; who cares?
    selfy <- diag( snext) > 0
    problemo <- (n %% 2 == 1) & selfy
    
    sloops[[ n]] <- which( selfy)
    has_self <- has_self | selfy

    diag( snext) <- 0 # Don't restart a loop from yourself
    slist[[n]] <- snext
    if( any( problemo) || !sum( snext)){ # latter if we have run out of loops
  break
    }
  }

  odsholo <- vector( 'list', sum( problemo))  
  if( problemo){
    # Look at each OSL and figga out its constituents
    for( baddi in which( problemo)){
      odsholo[[ baddi]] <- find_sloop( baddi, slist) # n=length( slist) 
    }
  }
}


"ijexpandF" <-
function( siblist, ij){
  fulls <- siblist %where% (toupper( sibness) %in% cq( B, F))
return( unique( c( ij, ijunique( orij( fulls, ij)))))
}


"ijunique" <-
function( siblist) sort( unique( c( siblist$i, siblist$j)))


"kin_symbols" <-
function( syms=NULL,
  UP= ksenv$kinsymbols[ 'UP'],
  HSP= ksenv$kinsymbols[ 'HSP'],
  FSP= ksenv$kinsymbols[ 'FSP'],
  DUP= ksenv$kinsymbols[ 'DUP']
){ 
  legit_names <- c( 'UP', 'HSP', 'FSP', 'DUP')
  ks <- ksenv$kinsymbols
  
  if( !identical( names( ks), legit_names)){
stop( "WTF? kinsymbols somehow has illegal names")
  }

  if( is.null( syms)){
    for( isym in legit_names){
      ksenv$kinsymbols[ isym] <- get( isym)
    }
  } else { # ignore UP etc
stopifnot( 
      length( syms) <= 4,
      is.character( syms),
      all( nchar( syms)==1),
      !is.null( names( syms)),
      all( names( syms) %in% legit_names),
      !any( duplicated( names( syms)))
    ) 
    ksenv$kinsymbols[ names( syms)] <- syms
  }
  
return( ks)
}


"loopagroopa" <-
function( sbgout){
stop( "NYI!")
  # Break up chains into "metaDPGs" containing loops;
  # ernity can only fail _within_ a metaDPG, not _between_
}


"notij" <-
function( siblist, ij) siblist %where% ((i %not.in% ij) & (j %not.in% ij))


"orij" <-
function( siblist, ij) siblist %where% ((i %in% ij) | (j %in% ij))


"plot_oddloop" <-
function( 
  sdpg,
  oddloop,
  cex= 2,
  color= 'LightGrey',
  border= NA,
  ...
){
stopifnot( requireNamespace( 'igraph', quietly=TRUE))
  if( oddloop %is.a% 'list'){
    oddloop <- oddloop[[1]]
  }
  
  if( 'shadow_dpg' %in% names( sdpg)){
    sdpg <- sdpg$shadow_dpg
  }
  ADPG <- sdpg[ oddloop]
  ADPG <- FOR( ADPG, . %that.are.in% oddloop)
  dpgs <- unique( unlist( ADPG))
  
  links <- rbind( 
      rep( oddloop, lengths( ADPG)),  # from
      unlist( ADPG, use.names=FALSE)  # to
    )
  # Elim reverse links
  links <- links[, links[1,] < links[2,]]
  
  # Shorten names a bit
  links <- sub( 'PG_', '', links)
  
  graffo <- igraph::make_undirected_graph( links)
  
  plot(
      graffo,
      vertex.color= color,
      vertex.frame.color= border,
      vertex.label.cex= cex,
      ...
    )
}


"remove_redundant_fullsibs" <-
function( nlocal=sys.parent()) mlocal({
  # Only check one Representative from each fgroup
  # so, replace all i's & j's that are fgroup members but not reps
  # by the reps. NB this code overwrites reps with themselves.
  freps <- rep( names( fgroup), times= lengths( fgroup))
  allf <- unlist( fgroup, use.names=FALSE)
  for( iorj in cq( i, j)){
    m <- match( hsp[[ iorj]], allf, 0)
    hsp[[ iorj]][ m>0] <- freps[ m[ m>0]]
  }
  
  # May need to swap again...
  swappo <- hsp$j < hsp$i
  hsp[ swappo, cq( i, j)] <- hsp[ swappo, cq( j, i)]
  hsp <- hsp[ !duplicated( hsp[,cq( i, j)]),]

  extract.named( hsp)
  ij <- unique( c( i, j))
  # Want to sort, but carefully...
  if( ij_numeric){
    o <- order( as.numeric( substring( ij, 2)))
    ij <- ij[ o]
  } else {
    ij <- sort( ij)
  }
  
  n <- length( ij)
  
  # Remap i & j into the n "relevant" samples
  i <- match( i, ij)
  j <- match( j, ij)
})


"resib" <-
function( siblist, I, J, sibness, get_from=NULL) {
  # Make sure lengths match
  # Easy peasy sneaky weaky... tho it does recycle divisibles
  # whereas stricter "tidy"verse rule (in vctrs) is better
  extract.named( do.call( 'data.frame', mget( 
      cq( I, J, sibness)
    )))

  if( 'manual' %not.in% names( siblist)){
    siblist$manual <- FALSE
  }

  # Now takes char as well as int i & j
  # so you can use eg sample "names"
  `%n%` <- function( i, j) NULL
  body( `%n%`) <- if( is.numeric( I)){
      quote( i+1/j) 
    } else {
      quote( paste( i, j, collapse='\001'))
    }
  repeat{ # should work 1st time, unless I/J not found
    tarij <- with( siblist, i %n% j)

    mm1 <- match( I %n% J, tarij, 0)
    mm2 <- match( J %n% I, tarij, 0)
    if( any( mm1*mm2>0)){
stop( "Duplicates (symms)")
    }
    
    mm <- mm1 + mm2
    present <- mm>0
    if( all( present)){
  break # found em, usually 1st time
    }

    # See if missing ones are in get_from
    if( !is.null( get_from)){
      xtarij <- with( get_from, i %n% j)

      xmm1 <- match( I %n% J, xtarij, 0)
      xmm2 <- match( J %n% I, xtarij, 0)
      xmm <- xmm1 + xmm2
  stopifnot( all( xmm[ !present] > 0))

      addo <- get_from[ xmm[ !present],]
      addo$manual <- TRUE # mighta been missing
      # Hopefully no other missing fields...
      siblist <- rbind( siblist, addo)
      get_from <- NULL # don't try a 3rd time!
  next
    } 

stop( "Could not find pairs: " %&% paste( 
      sprintf( '[%i:%i]', I[ !present], J[ !present]),
      collapse=',')
    )
  } # repeat
  
  siblist$sibness[ mm] <- sibness
  siblist$manual[ mm] <- TRUE # $manual will be created with NAs if not there

return( siblist)
}


"sibgrouper" <-
function( 
  pairs,
  sibless= NULL,
  nsibless= length( sibless),
  want=c( 'all', 'fgroup', 'ndpg'),
  dpg_format= c( 'individual', 'string', 'both'),
  overlook_ernity= FALSE,
  fhinco_count_type= c( 'tight', 'loose')
){
  want <- match.arg( want) # what do we want? when do we want it?
  fhinco_count_type <- match.arg( fhinco_count_type) # can't do inside mlocal
  result <- NA # placeholder

  ## Enforce character i & j (but be ready to change back at output, according as ij_numeric)
  # To combine a pair; ordered in-place 
  # uncombine() used in check_finco()
  ij_numeric <- is.numeric( pairs$i)
  if( length( sibless)>0){
stopifnot( !xor( is_numeric( sibless), ij_numeric))
  }
  
  if( ij_numeric){
    # Make character. Lower-case is more readable with digiss
    pairs$i <- 's' %&% pairs$i
    pairs$j <- 's' %&% pairs$j
    if( length( sibless)>0){
      sibless <- 's' %&% sibless
    }
  }

  ## Sanity checks & housekeeping
stopifnot(
    all( cq( i, j, sibness, PLOD) %in% names( pairs)), # ... tho strictly speaking PLOD is not needed here
    !any( duplicated( pairs$i %n% pairs$j)) # no dups pls
  )

  # Non-sibs give NA; zap em
  swappo <- pairs$j < pairs$i
  pairs[ swappo, cq( i, j)] <- pairs[ swappo, cq( j, i)]
  allij <- ijunique( pairs) # including NON sibs
  pairs$sibness <- toupper( pairs$sibness)
stopifnot( all( unique( pairs$sibness) %in% cq( F, B, H, O, X, '', ' ')))
  pairs$sibness <- c( F='F', B='F', H='H', O='H')[ pairs$sibness]
  pairs <- pairs %where% !is.na(sibness)
  allsibij <- ijunique( pairs) # without non sibs

  # Usually, just one of nsibless and nsibless; if not, at least be consistent...
stopifnot(   
    (length( sibless) == 0) || (nsibless == length( sibless)),
    length( sibless %that.are.in% allij) == 0 # works correctly with NULL
  )


## Full-sibs
  find_fgroups()
  if( !check_finco()){
return( result) # with warning, and non-null @finco
  }

  if( want=='fgroup'){
return( result) # just NA, but with @fgroup, and maybe @finco
  }

  if( !check_fhinco()){
return( result) # with warning, and non-null @fhinco
  }
  
  ## HSP-only checks from now on
  hsp <- pairs %where% (sibness == 'H')
  remove_redundant_fullsibs() # just keep 1 rep from each fgroup

  # Next also checks "chequerboard" for each i's hsibset
  if( !findncheck_hsibsets()){
return( result) # with warning, and non-null @hinco
  }

  fill_out_dpgs() # incorporate non-rep Full-sibs, and Onlies

  ernok <- check_ernity() # TRUE if colours-in nicely
    
  if( !overlook_ernity && !ernok){     
return( result) # with warning, and non-null @erninco & @chainid
  }
  
  summarize()
return( result)
}


"summarize" <-
function( nlocal=sys.parent()) mlocal({
## Slightly messy, cos tidies up where stuff got randomly put
  ihss[] <- names( dpg)[ c( ihss)]
  samp_dpg <- ihss

  if( ij_numeric){
    dpg <- FOR( dpg, as.integer( substring( ., 2)))
    rownames( samp_dpg) <- NULL
    fgroup <- FOR( fgroup, as.integer( substring( ., 2)))
    names( fgroup) <- NULL # doesn't make sense to name them with numbers...
  }
  
  if( want=='ndpg'){ 
    stuff <- 'ndpg'
  } else { # want=='all'
    stuff <- cq( ndpg, fgroup, dpg, shadow_dpg,
        chainid, ernity, samp_dpg, check_count)
  }
  
  resulty <- mget( stuff %that.are.in% ls( environment()))
  incos <- atts( result) %that.match% '(inco|check_count)$'
  resulty <- c( resulty, attributes( result)[ incos])
  result <- resulty
})


"uncombine" <-
function( ij) do.call( 'rbind', strsplit( ij, '\001', fixed=TRUE))

