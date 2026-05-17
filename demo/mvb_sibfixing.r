print( load( system.file( 'topplods.rda', package='sibgrouper')))
mostkin <- topplods %where% (PLOD > -10)
nrow( mostkin) # 5734


# Initial thresholding
hist( mostkin$PLOD, breaks=100)
# locator( 2) to get lo points, rounded to 5
fi <- findInterval( mostkin$PLOD, c( 5, 115))
mostkin$sibness <- c( '', 'h', 'F')[ 1+fi] 

library( atease) # so that x@y works for attr( x, "y")
library( sibgrouper) # now a package
# The default kin_symbols are better (block and centre-dot for these two)
# but (at least up to R 4.6) R CMD CHECK whines about non-ASCII chars here :/
# so, for the sake of a quiet life:
kin_symbols( FSP='#', DUP='.')

r"--{
Make local copy of sibgrouper(), with more succinct default return; it will be a looong time before it returns DPGs worth having...
}--"
formals( sibgrouper)$want <- 'ndpg'

# does it work?
X <- sibgrouper( mostkin)  

# HA!!! Nope. Will need to adjust some 'sibness' entries...
# To keep track:
mostkin$manual <- FALSE # tho I think resib() now autodoes this if you don't

r"--{
My workflow evolved as I went thru this. By the end, after each "failure" of sibgrouper()--- ie an unwanted '<something>inco'--- I simply looked at the first element of that inco attribute, eg 'X@fhinco[[1]]', and used the familize/orij/andij/ijunique combinations, and tested my proposed mods on mini-runs of sibgrouper using just a small subset of samples and a resib() or so. Earlier steps are much more exploratory and manual, plus I used 'first_<something>inco(X)' instead of 'X@<something>inco[[1]]'. Although I thought that might make things easier by avoiding too narrow a problem-search (because 'first_<>inco()' includes more samples), in practice the narrower focus on 'X@<>inco[[1]]' seemed easier.

Note also that some of my early fixes, eg at the 'finco' stage, turned out later to be _wrong_ at the 'hinco' stage, and I had to undo/change them! I've tried to note those but may have missed some.

Note also that I started using "checkpoints" more towards the end, to avoid having to re-run huge numbers of steps if I accidentally overwrote 'mostkin' wrongly during a 'resib' call (easily done...).

If you are trying to run this on basically the same dataset but perhaps with different PLODs and/or with sample names instead of numbers in 'topplods$i/j' (which should work, BTW) then you may not get exactly the same sequence of inconsistencies. The simplest way to get clues out of _this_ run that you can use in yours, might be to look at which elements of 'goodish_mostkin' have 'manual==TRUE', plus any that are missing from your dataset (I had to just zap one sample with 'notij()', so it's not in 'goodish_mostkin'), and figure out which sample-codes they correspond to in _your_ dataset. Then, whenever you get a 'X@<>inco' that contains one of those sample codes, if you can't figure it out immediately yourself then you can search this document for the corresponding sample number here, and see what I reckoned.

The ernity 

Good luck :) !
}--"


## first look at a restricted set of samples, to see if we can get fgroups to behave
HSPhi <- 120
FSPlo <- 100
ambigs <- ijunique( mostkin %where% (PLOD %in.range% c(FSPlo, HSPhi)))

notambigs <- notij( mostkin, ambigs)
X <- sibgrouper( notambigs, want='fgroups') # ie stop after finco check

# Yep no probs (for internal consistency of 'fgroups', that is...

# What about full data?
X <- sibgrouper( mostkin, want='fgroups')
# Warnings...
X@finco
#  $`197`
#       [,1] [,2]
#  [1,]  285  558
#
#  $`263`
#       [,1] [,2]
#  [1,] 1802 1877
#  [2,] 1877 2501
#
#  $`461`
#       [,1] [,2]
#  [1,]  789  818
#
#  $`508`
#       [,1] [,2]
#  [1,]  791 2186
#  [2,] 2135 2186
#
#  $`650`
#       [,1] [,2]
#  [1,] 1658 1868
#
r"--{ Pleasingly brief, and clustered into just 5 fgroups, with "names" being some member of that group. First let's look at 285/558. Get their immediate kin, and then look at that "family" alone...
}--"

kin1 <- ijunique( orij( mostkin, c( 285, 558)))
#  [1]   54  285  487  558  997 1077 1427 1438 1448 2625
familize( andij( mostkin, kin1))
#   $xkinmat
#         .285 .558 .54 .487 .2625 .997 .1438 .1427 .1448 .1077
#   .285  /    +    8   8    8     8    +     +     +     +    
#   .558  +    /    8   8    8     8    +     +     +     +    
#   .54   8    8    /   8    8     8    +     +     +     +    
#   .487  8    8    8   /    8     8    +     +     +     +    
#   .2625 8    8    8   8    /     8    +     +     +     +    
#   .997  8    8    8   8    8     /    +     +     +     +    
#   .1438 +    +    +   +    +     +    /     8     +     +    
#   .1427 +    +    +   +    +     +    8     /     +     +    
#   .1448 +    +    +   +    +     +    +     +     /     +    
#   .1077 +    +    +   +    +     +    +     +     +     /    
# 
r"--{ Can clearly see that 285 & 558 look like misclassed FSP. What's their PLOD? From the $PLODmat, it's 106, which is totally plausible FSP. So let's fix it... 
"--}
# Test the fix first...
sibgrouper( resib( andij( mostkin, kin1), 285, 558, 'F')) # OK
mostkin <- resib( mostkin, 285, 558, 'F')

#... NB I'm not sure whehter the rest of that $xkinmat really is consistent, but this is just @finco check

# Next case: three samples from two rows of X@finco[[2]]
familize( andij( mostkin, ijunique( orij( mostkin, X@finco[[2]]))))
#   $xkinmat
#         .714 .428 .1877 .1802 .2501 .189 .1470 .2022 .1825 .1846
#   .714  /    +    +     +     +     +    +     +     -     -    
#   .428  +    /    +     +     +     +    +     +     -     -    
#   .1877 +    +    /     +     +     8    8     8     -     -    
#   .1802 +    +    +     /     8     8    8     8     +     +    
#   .2501 +    +    +     8     /     8    8     8     -     -    
#   .189  +    +    8     8     8     /    8     8     -     -    
#   .1470 +    +    8     8     8     8    /     8     -     -    
#   .2022 +    +    8     8     8     8    8     /     -     -    
#   .1825 -    -    -     +     -     -    -     -     /     -    
#   .1846 -    -    -     +     -     -    -     -     -     /    
#   attr(,"class")
#   [1] right
# 
#   $PLODmat
#         .714 .428 .1877 .1802 .2501 .189 .1470 .2022 .1825 .1846
#   .714     0   58    44    92    31   59    44    64     0     0
#   .428    58    0    58    84    50   65    35    54     0     0
#   .1877   44   58     0   112   108  175   152   166     0     0
#   .1802   92   84   112     0   150  144   149   159    -8    -6
#   .2501   31   50   108   150     0  187   184   152     0     0
#   .189    59   65   175   144   187    0   183   141     0     0
#   .1470   44   35   152   149   184  183     0   164     0     0
#   .2022   64   54   166   159   152  141   164     0     0     0
#   .1825    0    0     0    -8     0    0     0     0     0     0
#   .1846    0    0     0    -6     0    0     0     0     0     0
# 
r"--{ Does look like 2 misclassed F's; 2 is unexpected, but both those PLODs (108 & 112) are plausible. Fix both at once, with one I but two J's
}--"


mostkin <- resib( mostkin, 1877, c( 1802, 2501), 'F')
#   2631 "1802" "1877"
#   2632 "1877" "2501"

# Can see effect (note $manual) via: 
# orij( mostkin, c( 1877, 2501, 1802))

# Check:
familize( resib( andij( mostkin, ijunique( orij( mostkin, X@finco[[2]]))), 1877, c( 1802, 2501), 'F'))
# ... looks OK F-wise, but NB TRHC... 
#   $xkinmat
#         .1802 .189 .2022 .1877 .2501 .1470 .714 .428 .1825 .1846
#   .1802 /     8    8     8     8     8     +    +    +     +    
#   .189  8     /    8     8     8     8     +    +    -     -    
#   .2022 8     8    /     8     8     8     +    +    -     -    
#   .1877 8     8    8     /     8     8     +    +    -     -    
#   .2501 8     8    8     8     /     8     +    +    -     -    
#   .1470 8     8    8     8     8     /     +    +    -     -    
#   .714  +     +    +     +     +     +     /    +    -     -    
#   .428  +     +    +     +     +     +     +    /    -     -    
#   .1825 +     -    -     -     -     -     -    -    /     -    
#   .1846 +     -    -     -     -     -     -    -    -     /    
# Pure check...
sibgrouper( resib( andij( mostkin, ijunique( orij( mostkin, X@finco[[2]]))), 1877, c( 1802, 2501), 'F'))
# yep now fhinco. Let's just fix fulls for now...
mostkin <- resib( mostkin, 1877, c( 1802, 2501), 'F')
r"--{ Yep re FSPs, but TRHC looks wrong. But those PLODs are -8 & -6 so they are likely _not_ real HSPs... Get them later
}--"

# Next from X@finco: 789 & 818
X <- sibgrouper( mostkin) # old previous first two fincos now missing, of course
familize( andij( mostkin, ijunique( orij( mostkin, X@finco[[1]]))))
# ... yep, obvious
mostkin <- resib( mostkin, 789, 818, 'F')

# Next from X@finco:
familize( andij( mostkin, ijunique( orij( mostkin, c( 791, 2186, 2135)))))
# Well, it looks very much like an FSP at 80 which is extreeeeme (plus one at 105). Oh well...
mostkin <- resib( mostkin, 2186, c( 791, 2135), 'F')

# Finally from X@finco: "1658" "1868"
familize( andij( mostkin, ijunique( orij( mostkin, c( 1658, 1868)))))
# ... yep obvious (PLOD 111)
mostkin <- resib( mostkin, 1658, 1868, 'F')
X <- sibgrouper( mostkin, want='fgroups')
# ... @finco is OK! But now @fhinco...

X <- sibgrouper( mostkin)
X@fhinco[[1]]
familize( andij( mostkin, ijunique( orij( mostkin, X@fhinco[[1]]))))
familize( andij( mostkin, X@fhinco[[1]]))
#   $xkinmat
#         .2597 .1494 .2246 .1974
#   .2597 .     +                
#   .1494 +     .     #     #    
#   .2246       #     .     #    
#   .1974       #     #     .    
# 2597/1494 looks weak: PLOD=11
# Bigger picture, but not necessarily clearer..!
familize( andij( mostkin, ijunique( orij( mostkin, X@fhinco[[1]]))))
# $xkinmat
#       .2373 .1494 .2246 .1974 .1566 .1053 .44 .2597 .113 .1529 .2071 ...
# .2373 .     +     +     +                                            
# .1494 +     .     #     #                     +                      
# .2246 +     #     .     #                                            
# .1974 +     #     #     .                                            
# .1566                         .     +     +   +                      
# .1053                         +     .     #   +                      
# .44                           +     #     .   +                      
# .2597       +                 +     +     +   .     +    +     +     
# .113                                          +     .    +     +     
# .1529                                         +     +    .     +     
# .2071                                         +     +    +     .     
# .2165                                         +     +    +     +     
# .2583                                         +     +    +     +     
# Again, 2597/1494 looks like weak link
# Check (using same set as in "bigger picture"):
sibgrouper( resib( andij( mostkin, ijunique( orij( mostkin, X@fhinco[[1]]))),
  2597, 1494, ''))
# yep! Do it...
mostkin <- resib( mostkin, 2597, 1494, '')


X <- sibgrouper( mostkin)
X@fhinco[[1]] # 1132 1248 1322 1612
familize( andij( mostkin, X@fhinco[[1]]))
# Fgroup looks solid. 1612/1322 has PLOD 42, surely HSP? 
# 1612/1248 and 1612/1132 have -4 and +5, so prolly true HSP
sibgrouper( resib( andij( mostkin, ijunique( orij( mostkin, X@fhinco[[1]]))), 
    1612, c( 1132, 1248), 'H') )
# yep that fixes it
mostkin <- resib( mostkin, 1612, c( 1132, 1248), 'H')

X <- sibgrouper( mostkin)
familize( andij( mostkin, X@fhinco[[1]])) 
# WARNING: I got this wrong!
# 2485/1464 @ -6 prolly should be HSP
# No it's the "other way" 1464/2648 and 1464/2508 should both be 3rd
sibgrouper( resib( andij( mostkin, ijunique( orij( mostkin, X@fhinco[[1]]))), 
  2485, 1464, 'H'))
# yep (fhinco anyway) BUT SEE LATER

mostkin <- resib( mostkin,   2485, 1464, 'H')
X <- sibgrouper( mostkin)
# 2511/2180 @ +4should be HSP?
familize( resib( andij( mostkin, ijunique( orij( mostkin, X@fhinco[[1]]))), 
  2511, 2180, 'H'))
# ...mmm
sibgrouper( resib( andij( mostkin, ijunique( orij( mostkin, X@fhinco[[1]]))), 
  2511, 2180, 'H'))
# well, it fixes fhinco...
mostkin <- resib( mostkin, 2511, 2180, 'H')

X <- sibgrouper( mostkin)
# Just in case there's overlapping fhincos--- should fix all such togther
sum( duplicated( unlist( X@fhinco))) # 5
# ... ooops, shoulda done that earleir
FH1 <- first_fhinco( X) # new function does that! 106, 1373, 1377
familize( andij( mostkin, FH1)) # looks like 106/1377 @ -4 => HSP
familize( andij( mostkin, ijunique( orij( mostkin, FH1))))

familize( resib( andij( mostkin, ijunique( orij( mostkin, FH1))), 106, 1377, 'H'))
sibgrouper( resib( andij( mostkin, ijunique( orij( mostkin, FH1))), 106, 1377, 'H'))
# OK thru fhinco (only)
mostkin <- resib( mostkin, 106, 1377, 'H')

X <- sibgrouper( mostkin)
X@fhinco[[1]]
FH1 <- first_fhinco( X) # adds one: 9, 1351, 1353, 1573
# I think 9/1353 is really UP; 
sibgrouper( resib( andij( mostkin, ijunique( orij( mostkin, FH1))), 9, 1353, ''))
# ... yep
mostkin <- resib( mostkin, 9, 1353, '')

X <- sibgrouper( mostkin)
FH1 <- first_fhinco( X) # 71, 740, 2127
familize( andij( mostkin, FH1))
# Mmmm. 71/740 is +58 ie H, 740/2127 is 148 ie F, but 71/2127 < -40 ie U
# Mebbe that 148 is really H...
sibgrouper( resib( andij( mostkin, ijunique( orij( mostkin, FH1))), 740, 2127, 'H'))
# Well that "fixes" it, soooo...
mostkin <- resib( mostkin, 740, 2127, 'H')

X <- sibgrouper( mostkin)
FH1 <- first_fhinco( X) # 946 2402 2483
familize( andij( mostkin, FH1)) # looks like 2402/946 @ +2 should be H
familize( andij( mostkin, ijunique( orij( mostkin, FH1)))) # yeh big pic
sibgrouper( resib( andij( mostkin, ijunique( orij( mostkin, FH1))), 2402, 946, 'H'))
# yep
mostkin <- resib( mostkin, 2402, 946, 'H')

X <- sibgrouper( mostkin)
FH1 <- first_fhinco( X) # 681, 1509, 2414
familize( andij( mostkin, FH1)) # looks like 2414/681 @ +4
familize( andij( mostkin, ijunique( orij( mostkin, FH1)))) # yeh big pic
sibgrouper( resib( andij( mostkin, ijunique( orij( mostkin, FH1))), 2414, 681, 'H'))
# yep
mostkin <- resib( mostkin, 2414, 681, 'H')

X <- sibgrouper( mostkin)
FH1 <- first_fhinco( X) # 300 2021 2462
familize( andij( mostkin, FH1)) # looks like 300/2021 @ +7 shoudl be UP
familize( andij( mostkin, ijunique( orij( mostkin, FH1)))) # yeh big pic
sibgrouper( resib( andij( mostkin, ijunique( orij( mostkin, FH1))), 300, 2021, ''))
# yep
mostkin <- resib( mostkin, 300, 2021, '')

X <- sibgrouper( mostkin)
FH1 <- first_fhinco( X) # 983 1127 2198 2218
familize( andij( mostkin, FH1)) 
# 1127 is marginal; /982 @ +5 for H; with topplods confirms -20 and -3 for others
# Dont believe em...
sibgrouper( resib( andij( mostkin, ijunique( orij( mostkin, FH1))), 1127, 983, ''))
# yep
mostkin <- resib( mostkin, 1127, 983, '')

X <- sibgrouper( mostkin)
# Got this one wrong! Fixed later during @hinco
FH1 <- first_fhinco( X) # 720 1441 2189
familize( andij( mostkin, FH1)) # 1441 has 10 & -1 vs other F-pair; prolly yes
familize( andij( mostkin, ijunique( orij( mostkin, FH1)))) # yeh big pic
sibgrouper( resib( andij( mostkin, ijunique( orij( mostkin, FH1))), 
    1441, 720, 'H'))
# yep (fhinco anyway)...
mostkin <- resib( mostkin, 1441, 720, 'H')
# ... but nope (hinco). 1441 is 3P to three others

X <- sibgrouper( mostkin)
FH1 <- first_fhinco( X) #  533  762  809 2137 2270 2319
familize( andij( mostkin, FH1))  # Messy... let's try making 2270 more H-y
sibgrouper( resib( andij( mostkin, ijunique( orij( mostkin, FH1))), 
    2270, c( 2319, 2137, 533), 'H'))
# Mmm no. Not thorough enough? 
# Anwya 2270/809 @ 174 is F, clearly . Let's look:
familize( andij( mostkin, ijunique( orij( mostkin, c( 809, 2270)))))
#   $xkinmat
#         .2270 .809 .2137 .762 .533 .2319 .2158
#   .2270 .     #          +               +    
#   .809  #     .          +    +    +     +    
#   .2137            .     #    #    +     +    
#   .762  +     +    #     .    #    +     +    
#   .533        +    #     #    .    +     +    
#   .2319       +    +     +    +    .     +    
#   .2158 +     +    +     +    +    +     .    
#   attr(,"class")
#   [1] right
# 
#   $PLODmat
#         .2270 .809 .2137 .762 .533 .2319 .2158
#   .2270     0  174     2    7   -2    -5    12
#   .809    174    0     0    7   10    15     7
#   .2137     2    0     0  180  173    76    57
#   .762      7    7   180    0  147    36    27
#   .533     -2   10   173  147    0    52    78
#   .2319    -5   15    76   36   52     0    82
#   .2158    12    7    57   27   78    82     0
# 
# Really weak stuff going on, between -5 & +15...
# Mebbe real 3rd-ordr between the two F-groups?
# Gotta make those top 2 rwos from 2137 onwwards all the same
# I don't think they're all very-low-scoring HSPs
# so, zap em all
sibgrouper( resib( andij( mostkin, ijunique( orij( mostkin, FH1))), 
  rep( c( 2270, 809), each=5), rep( c( 2137, 762, 533, 2319, 2158), 2), ''))
# ... fails, cos eg  809/2137 is too low PLOD (-11) to get into mostkin!
# sigh
temp <- expand.grid( I=c( 2270, 809), J=c( 2137, 762, 533, 2319, 2158))
mm1 <- with( temp, match( I+1/J, with( mostkin, i+1/j), 0) + 
    match( J+1/I, with( mostkin, i+1/j), 0))
temp <- temp[ mm1>0,]
sibgrouper( resib( andij( mostkin, ijunique( orij( mostkin, FH1))), 
  temp$I, temp$J, ''))
# yep
mostkin <- resib( mostkin, temp$I, temp$J, '')

X <- sibgrouper( mostkin)
FH1 <- first_fhinco( X) #  1038 1934 738
familize( andij( mostkin, FH1))  # clearly 1934/1038 @ +3 should be HSP
sibgrouper( resib( andij( mostkin, ijunique( orij( mostkin, FH1))), 
    1934, 1038, 'H'))
# yep
mostkin <- resib( mostkin, 1934, 1038, 'H')

X <- sibgrouper( mostkin)
FH1 <- first_fhinco( X) #  575 1073 2172
familize( andij( mostkin, FH1))  # clearly 2172/1073 @ +5 should be HSP
sibgrouper( resib( andij( mostkin, ijunique( orij( mostkin, FH1))), 
    2172, 1073, 'H'))
# yep
mostkin <- resib( mostkin, 2172, 1073, 'H')

X <- sibgrouper( mostkin)
FH1 <- first_fhinco( X) # 988 2406 2436
familize( andij( mostkin, FH1)) # clearly 2436/988 @ +3 should be HSP
sibgrouper( resib( andij( mostkin, ijunique( orij( mostkin, FH1))), 
    2436, 988, 'H'))
# yep
mostkin <- resib( mostkin, 2436, 988, 'H')

X <- sibgrouper( mostkin)
FH1 <- first_fhinco( X) # EMPTY !!!! @fhinco is DONE !!!

## But @hinco is not :(
lengths( X@hinco) # about 50 of em, but...
sum( duplicated( X@hinco)) # ... 108 duplicates!
H1 <- first_hinco( X) # 106  251  585 1106 1295 1373
familize( andij( mostkin, H1)) # hmmm. Try big pic:
familize( andij( mostkin, ijunique( orij( mostkin, H1))))
# 251/106 sneaks in as HSP; looks dodgy
sibgrouper( resib( andij( mostkin, ijunique( orij( mostkin, H1))), 
    251, 106, ''))
# yep fixed it, phew. Psychic!
mostkin <- resib( mostkin, 251, 106, '')

X <- sibgrouper( mostkin)
H1 <- first_hinco( X) # 187  300 1498 2021; 187 the pivot
familize( andij( mostkin, H1)) # 2021/300 @ 7 could be HSP?
# That should give 2 hsibsets for 187
sibgrouper( resib( andij( mostkin, ijunique( orij( mostkin, H1))), 
    2021, 300, 'H'))
# ... oops now @fhinco woe! Well, try to fix that...
temp <- resib( andij( mostkin, ijunique( orij( mostkin, H1))), 
    2021, 300, 'H')
XX <- sibgrouper( temp)
FH1 <- first_fhinco( XX)
familize( andij( mostkin, ijunique( orij( mostkin, H1))))
# Confusing. Try just adding FS of all in H1... which from last line is
# just 300 & 2462
familize( andij( mostkin, c( H1, 2462)))
# Clearly 2462/300 is F but 2462/2021 is < -10 (it's -26, from topplods)
# so that was wrong
# OK the weakest link is 2021/187...
sibgrouper( resib( andij( mostkin, ijunique( orij( mostkin, H1))), 
    2021, 187, ''))
# bingo!
mostkin <- resib( mostkin, 2021, 187, '')

X <- sibgrouper( mostkin)
H1 <- first_hinco( X) #  244  289  689  715  763 1520 1522 1606 1678 2347 2354 2408 2598 2622
familize( andij( mostkin, H1))
# OK the problem seems to be 2598 and 2408 being unkinny to each other, as well as the other mob
# I accuse 2408! Not HS to 244...
sibgrouper( resib( andij( mostkin, ijunique( orij( mostkin, H1))), 
    2408, 244, ''))
# It helps, but there's more going on here...   
temp <- resib( andij( mostkin, ijunique( orij( mostkin, H1))), 
    2408, 244, '')
XX <- sibgrouper( temp)
H1 <- first_hinco( XX) # 689  715  763 1522 1678 2347 2354 2408
familize( andij( mostkin, H1)) # 2347 is not a worthy HSP...
sibgrouper( resib( andij( temp, ijunique( orij( temp, H1))), 
    2347, 689, ''))
# yep...
mostkin <- resib( mostkin, c( 2408, 2347), c( 244, 689), '')

X <- sibgrouper( mostkin)
H1 <- first_hinco( X) #  123  277  742  791 1374 1491 2209 2565
familize( andij( mostkin, H1)) # 1374/123 @ -1 is clear HS
sibgrouper( resib( andij( mostkin, ijunique( orij( mostkin, H1))), 
    1374, 123, 'H')) # yep
mostkin <- resib( mostkin, 1374, 123, 'H')

X <- sibgrouper( mostkin)
H1 <- first_hinco( X) #  278  578  620  677  775 1462 2036 2180
# This one is the M*therf*cker From Hell
# I was starting to suspect FTPs at work 
# so don't trust any of the H's, even with good PLODs...
# But that all didn't work, so tried again below (look for comment)
familize( andij( mostkin, H1)) # Hmmm...
familize( andij( mostkin, ijunique( orij( mostkin, H1))))
# ... Mebbe 278 is _not_ H to 1462,2511 who are F
sibgrouper( resib( andij( mostkin, ijunique( orij( mostkin, H1))), 
    278, c( 1462, 2511), ''))
# Hmmm    
familize( andij( mostkin, H1))
# Mebbe 2180/1462 shouldn't be there (+9)
sibgrouper( resib( andij( mostkin, ijunique( orij( mostkin, H1))), 
    2180, 1462, ''))
sibgrouper( resib( andij( mostkin, ijunique( orij( mostkin, H1))), 
    2180, c( 1462, 2511), ''))
# I'm thinking 1462 & 2511 have several dicey 3rd order ish...
temp <- expand.grid( I=c( 1462, 2511), J=c( 278, 2180, 578))
mm1 <- with( temp, match( I+1/J, with( mostkin, i+1/j), 0) + 
    match( J+1/I, with( mostkin, i+1/j), 0))
temp <- temp[ mm1>0,]
temp1 <- resib( andij( mostkin, ijunique( orij( mostkin, H1))), temp$I, temp$J, '')
XX <- sibgrouper( temp1) # nope
# Subset...
familize( andij( temp1, first_hinco( XX)))
# Kerrist. 677/278 @ 36 is weakest...
sibgrouper( resib( temp1, 677, 278, '')) # OK :/
# ... but there's other problems

# Try the MFH again
X <- sibgrouper( mostkin)
H1 <- first_hinco( X) #  278  578  620  677  775 1462 2036 2180
nicely <- c( 677, 1462, 2180,  278,  578,  620) # via mtrace()
familize( andij( mostkin, nicely)) # yikes... But...
familize( andij( topplods, nicely)) # all OK, if we accept H @ -17 and -6 
#   $xkinmat
#         .620 .278 .578 .2180 .677 .1462
#   .620  .    +                         
#   .278  +    .    +    +     +    +    
#   .578       +    .    +     +    +    
#   .2180      +    +    .     +    +    
#   .677       +    +    +     .    +    
#   .1462      +    +    +     +    .    
#   attr(,"class")
#   [1] right
# 
#   $PLODmat
#         .620 .278 .578 .2180 .677 .1462
#   .620     0   60    0     0    0     0
#   .278    60    0   62    62   36    17
#   .578     0   62    0    80  -17    -6
#   .2180    0   62   80     0   -6     9
#   .677     0   36  -17    -6    0    68
#   .1462    0   17   -6     9   68     0
# 
# ... so, let's! Check it first...
# NB 677/578 isn't in mostkin, cos PLOD < -10
# Copy it in from topplods
sibgrouper( resib( mostkin, c( 677, 1462, 677), c( 578, 578, 2180), 'H', 
    get_from=topplods))
# But @fhinco problem: 1462, 2511, 578
# Seems 1462 & 2511 are F. Add 2511 after 1462 (which at pos 2), and try again
nicely <- multinsert( nicely, 2, 2511) # 677 1462 2511 2180  278  578  620
# ... also change 2511/578 @ -5 and 2511/2180 @ -4 to H
first_hinco( sibgrouper( resib( mostkin, 
  c( 677, 1462, 677, 2511, 2511), c( 578, 578, 2180, 2180, 578), 'H', 
    get_from=topplods)))
# Yep (ie new DIFFERENT problem)
mostkin <- resib( mostkin, 
  c( 677, 1462, 677, 2511, 2511), c( 578, 578, 2180, 2180, 578), 'H',
  get_from=topplods)
 
X <- sibgrouper( mostkin)
H1 <- first_hinco( X) #  213  281  450  495 2418
familize( andij( mostkin, H1)) # looks like 281/2418 is lucky 3rd
sibgrouper( andij( resib( mostkin, 281, 2418, ''), H1)) # yep
mostkin <- resib( mostkin, 281, 2418, '')

X <- sibgrouper( mostkin) # length( X@hinco) still 40 :/
H1 <- first_hinco( X) #  314  535  691 1503 1796 2068
familize( andij( mostkin, H1)) #  ooer
#   $xkinmat
#         .2068 .535 .1503 .691 .1796 .314
#   .2068 .                     +     +   
#   .535        .    +     +    +     +   
#   .1503       +    .     +    +     +   
#   .691        +    +     .    +     +   
#   .1796 +     +    +     +    .     +   
#   .314  +     +    +     +    +     .   
#   attr(,"class")
#   [1] right
# 
#   $PLODmat
#         .2068 .535 .1503 .691 .1796 .314
#   .2068     0    0     0    0    51   31
#   .535      0    0    41   43    41   65
#   .1503     0   41     0   62    55   39
#   .691      0   43    62    0    99   52
#   .1796    51   41    55   99     0  112
#   .314     31   65    39   52   112    0
# I reckon 314 & 1796 are FSP @ 112...
sibgrouper( resib( andij( mostkin, H1), 314, 1796, 'F')) #  yep
mostkin <- resib( mostkin, 314, 1796, 'F')

X <- sibgrouper( mostkin)
H1 <- first_hinco( X) # 56  366  898 1811 1860 1883 2035 2394 2547 2569
familize( andij( mostkin, H1))
# 1883/2394 should be H
sibgrouper( resib( andij( mostkin, H1), 1883, 2394, 'H')) # yay!
mostkin <- resib( mostkin, 1883, 2394, 'H')

X <- sibgrouper( mostkin)
H1 <- first_hinco( X) # 254  373  375  965 1608 1724 2123
# Actually that's merged two hincos. Fair play, but might be clearer via...
# X@hinco[[1]]--- 375 2123 1608 375--- whereby it seems 
# 375/2123 @ +6 should be UP. Check...
sibgrouper( resib( andij( mostkin, H1), 375, 2123, '')) # yep
mostkin <- resib( mostkin, 375, 2123, '')

X <- sibgrouper( mostkin)
H1 <- first_hinco( X) # OMG 30 of em!
X@hinco[[1]] # 456 2015 1038 1740  738 1982  966 1815  288
# I'm getting better at this... spot the -1
sibgrouper( resib( andij( mostkin, X@hinco[[1]]), 2015, 1740, 'H')) # yep!
mostkin <- resib( mostkin, 2015, 1740, 'H')

X <- sibgrouper( mostkin)
H1 <- first_hinco( X) # 485  744 1890 1972 2582
familize( andij( mostkin, H1))
# Easy! 1890 & 744 @ 3 shoudl be H
sibgrouper( resib( andij( mostkin, H1), 744, 1890, 'H')) # yep
mostkin <- resib( mostkin, 744, 1890, 'H')

X <- sibgrouper( mostkin)
H1 <- first_hinco( X) # 559 1363 2163 2327
familize( andij( mostkin, H1))
# 2163/559 @ 100 should be F
sibgrouper( resib( andij( mostkin, H1), 2163, 559, 'F')) # yep
mostkin <- resib( mostkin, 2163, 559, 'F')

X <- sibgrouper( mostkin)
H1 <- first_hinco( X) # too big...
H1 <- X@hinco[[1]] # 666 2243  812  740 2070 2127   71   73
familize( andij( mostkin, H1)) # WTF?? 2127/740 @ 148 should be F, surely?
# Turns out we "fixed" this one previously, at fhinco 71, 740, 2127
# If we "unfix" that...
sibgrouper( resib( andij( mostkin, ijunique( orij( mostkin, H1))), 
   740, 2127, 'F'))
# ... then the fhinco error is back. And on reflection, we have 740/71 @ +58 but 2127/71 @ -40... so 740/2127 is really not FSP. OK I was right first time (?).
# I note in passing that the pivotal sample here is 666... just sayin
familize( andij( topplods, H1)) # looks fine, apart from obvs 71/73 and 71/2070
# @ -30s clearly UP, and the FSP is wrong
sibgrouper( resib( resib( andij( topplods, H1), 2127, 740, 'H'), 
    71, c( 73, 2070), '')) # yep, and familize looks fine
# So I think something's been mis-fixed in andij( mostkin, H1)..!
temp <- familize( resib( resib( andij( topplods, H1), 2127, 740, 'H'), 
    71, c( 73, 2070), '')) 
familize( andij( mostkin, H1), order=rownames( temp[[1]])) 
# Oh wait. What's "missing" is 2127/71 but that has PLOD < -40
# 2127 is weird, cozza its links to 740 and to 71
sibgrouper( andij( mostkin, H1 %except% 2127)) # OK
sibgrouper( notij( mostkin, 2127))@hinco[[1]] # yeah that fixed this problem...
# Reluctantly, I vote we just kill it
# No other voters
# I win
mostkin <- notij( mostkin, 2127)
nrow( mostkin) # 5727

X <- sibgrouper( mostkin)
H1 <- first_hinco( X) #  675 1993  824 2577  465   80
familize( andij( mostkin, H1))
# The problem is 2577, who is marginal to 1993/456/824 (PLOD -10 TO +9)
# 2577/824 @ +9 should be UP (3rd)
sibgrouper( resib( andij( mostkin, H1), 2577, 824, '')) # yep
mostkin <- resib( mostkin, 2577, 824, '')

X <- sibgrouper( mostkin)
H1 <- first_hinco( X) # 697 1247  956 1059
familize( andij( mostkin, H1))
# 1247/956 has PLOD=0.4217 (showing as 0--- in earlier 'familize' versions, that was a problem!)
sibgrouper( resib( andij( mostkin, H1), 1247, 956, 'H')) # yep
mostkin <- resib( mostkin, 1247, 956, 'H')

X <- sibgrouper( mostkin)
H1 <- first_hinco( X) # 720 1441 2202 2046 1752 1075 2197
familize( andij( mostkin, H1)) # 1441 the "culprit" in that
sibgrouper( andij( mostkin, H1 %except% 1441)) # ... is OK
# We have already done some here, with fhinco 720 1441 2189
# where we did resib( mostkin, 1441, 720, 'H') @ -1
# But 1441's 3 PLODs here are +10, +10, -1 so maybe *all* wrong (ie 3rd)...
# Include 2189 here, which is FS to 720
sibgrouper( resib( andij( mostkin, c( H1, 2189)), 
    1441, c( 2189, 720, 2202), '')) # yep
mostkin <- resib( mostkin, 1441, c( 2189, 720, 2202), '')

X <- sibgrouper( mostkin)
H1 <- first_hinco( X) #  724 1813 2039 1989 1980 2610 2578  712 1054  288  459
# yikes. Slightly smaller is X@hinco[[1]]:
#  724 1813 2039 1989 1980 2610 2578  712 1054  288  459
# 2578/724 @ 112 should be FSP
# That fixes first_hinco too, so might as well
sibgrouper( resib( andij( mostkin, H1), 2578, 724, 'F')) # yep
mostkin <- resib( mostkin, 2578, 724, 'F')

X <- sibgrouper( mostkin) # BTW 20 hinco's left...
H1 <- first_hinco( X) #  732 1108 2639 2172  719
familize( andij( mostkin, H1)) 
# clear @ +9 should be 3P
sibgrouper( resib( andij( mostkin, H1), 1108, 732, '')) # yep
mostkin <- resib( mostkin, 1108, 732, '')

X <- sibgrouper( mostkin)
H1 <- first_hinco( X) # 456  488  860  865  966 1023 1553 1593 1632 1740 1815 1826 1962 1979 1982 2015 2043 2233 2359 2363 2382 2457 2473 2482
# yikes. X@hinco[[1]] maybe more tractable...
H1 <- X@hinco[[1]]
familize( andij( mostkin, H1))  # 1826 is clearly dodgerooooo
sibgrouper( andij( mostkin, H1 %except% 1826)) # ...yep
# BTW that doesn't magically solve all of first_hinco(X). Baby steps...
# 1826/1982 and 1826/966 (the pivot) are the only ones that got an H but shouldna
sibgrouper( resib( andij( mostkin, H1), 1826, c( 1982, 966), '')) # yep
mostkin <- resib( mostkin, 1826, c( 1982, 966), '')

X <- sibgrouper( mostkin) 
H1 <- first_hinco( X) # 388 903  988 1021 1040 1855 2407 2422 2634
familize( andij( mostkin, H1)) # confusing
# Actually X@hinco[[1]] is shorter, and mebbe clearer...
H1 <- X@hinco[[1]]
familize( andij( mostkin, H1)) # mmm try this... 388/2407 @ -8 => H
familize( resib( andij( mostkin, H1), 388, 2407, 'H'))
sibgrouper( resib( andij( mostkin, H1), 388, 2407, 'H')) # yep
mostkin <- resib( mostkin, 388, 2407, 'H')

X <- sibgrouper( mostkin) 
H1 <- X@hinco[[1]] # maybe better than first_hinco(); 1054 2610  288  459
familize( andij( mostkin, H1)) # classic. 2610/459 @ -5 => H
sibgrouper( resib( andij( mostkin, H1), 2610, 459, 'H')) # yep
mostkin <- resib( mostkin, 2610, 459, 'H')

X <- sibgrouper( mostkin)
H1 <- X@hinco[[1]] # 1077 1427 1448 2024  226  285
familize( andij( mostkin, H1)) 
# At a guess, 226/1077 @ +17 => 3P ? 
# Check bigger picture, though...
familize( resib( andij( mostkin, ijunique( orij( mostkin, H1))), 226, 1077, ''))
# Dunno. Try it...
temp <- sibgrouper( resib( mostkin, 226, 1077, ''))
# @fhinco problem...
FH1 <- first_fhinco( temp) # 226 236 1077
# Add 236 & look again:
familize( andij( mostkin, c( H1, 236))) 
# OK yep. 236/1077 @ +8 is also dodgio
sibgrouper( resib( andij( mostkin, c( H1, 236)), c( 226, 236), 1077, '')) # consistent, at least...
mostkin <- resib( mostkin, c( 226, 236), 1077, '')

X <- sibgrouper( mostkin)
H1 <- X@hinco[[1]] # 1124 2037  475 1033
familize( andij( mostkin, H1)) # 2037/475 @ -4 => H
sibgrouper( resib( andij( mostkin, H1), 2037, 475, 'H')) # yep (but ONLY on this little group...)
mostkin <- resib( mostkin, 2037, 475, 'H')

X <- sibgrouper( mostkin)
# Oh bum. Now @fhinco... forgot about F's
FH1 <- X@fhinco[[1]] # 475 2460 2037 (475 was in previous hinco)
familize( andij( mostkin, FH1))
# Undo previous change...
mostkin <- resib( mostkin, 2037, 475, '')
H1 <- X@hinco[[1]] # 1124 2037  475 1033, as we know
# Look at bigger pic...
familize( andij( mostkin, ijunique( orij( mostkin, H1))))
abit <- andij( mostkin, ijunique( orij( mostkin, H1)))
sibgrouper( abit)
familize( andij( abit, H1)) # Aha--- also do 2037/2460 (FS to 475) @ +3 => H
sibgrouper( resib( abit, 2037, c( 2460, 475), 'H')) # yep
mostkin <- resib( mostkin, 2037, c( 2460, 475), 'H')

X <- sibgrouper( mostkin) # hinco length 12 now...
H1 <- X@hinco[[1]] # 1193 2371 1596   29
familize( andij( mostkin, H1)) # Interesting. 2371 @ -6, +8, +9... Bigger pic?
familize( andij( mostkin, ijunique( orij( mostkin, H1))))
# 2371/258 @ 43 is solid H, but its other ones are iffy... look 3rd ish?
abit <- andij( mostkin, ijunique( orij( mostkin, H1)))
sibgrouper( resib( abit, 2371, H1 %except% 2371, '')) # yep
mostkin <- resib( mostkin, 2371, H1 %except% 2371, '')

X <- sibgrouper( mostkin) 
H1 <- X@hinco[[1]] # 1227 1632 1290 2176  223 1161
familize( andij( mostkin, H1)) # Coupla weak ones vs 1227. Big pic?
familize( andij( mostkin, ijunique( orij( mostkin, H1))))
# Dunno really
abit <- andij( mostkin, ijunique( orij( mostkin, H1)))
sibgrouper( resib( abit, 1227, c( 1161, 223), '')) # yep, actually
mostkin <- resib( mostkin, 1227, c( 1161, 223), '')

checkpoint_mostkin <- mostkin

X <- sibgrouper( mostkin) 
H1 <- X@hinco[[1]] # 1301 2519 1381 2440 1881  532
familize( andij( mostkin, H1)) # 2440 looks suss
sibgrouper( andij( mostkin, H1 %except% 2440)) # well, that sorta works... Big pic check?
abit <- andij( mostkin, ijunique( orij( mostkin, H1)))
# I'm confused... it's not 2440 cos that doesn't help with the bigger pic
# Let's look at original PLODs
familize( andij( topplods, H1))$PLODmat
#        .1881 .2519 .1301 .532 .2440 .1381
#  .1881   +    31    70   -33    -     -  
#  .2519  31     +    16     -    -     -  
#  .1301  70    16     +    18   62    22  
#  .532  -33     -    18     +   -5    57  
#  .2440   -     -    62    -5    +   -11  
#  .1381   -     -    22    57  -11     +  
# The flakiest values are -11, -5, +16, +18, +22
# Any FSPs to help?
H1 <- ijexpandF( mostkin, H1) # adds 2534 (F of 2440)
familize( andij( mostkin, H1)) 
# Either that 18 & 22 are both false-pos 3rds--- very unlikely? or...
# ... there's weird shit
# I'm going with weird shit; ie that 2440 & 2534 are actually FTP to 1301
# Let's see if that at least works...
sibgrouper( resib( andij( mostkin, H1), 1301, c( 2440, 2534), '')) # yep
mostkin <- resib( mostkin, 1301, c( 2440, 2534), '')

X <- sibgrouper( mostkin) # 8 f*ckas left
H1 <- X@hinco[[1]] # 1402 1424 1646 2295  629  918
familize( andij( mostkin, H1)) # 1424/629 @ +5 should be H
# Check on Fullsib-expanded:
sibgrouper( resib( andij( mostkin, ijexpandF( mostkin, H1)), 
    1424, 629, 'H')) # yep
mostkin <- resib( mostkin, 1424, 629, 'H')

X <- sibgrouper( mostkin)
H1 <- X@hinco[[1]] # 1464 2485 2585 1061
familize( andij( mostkin, H1)) # Interesting! 1464/2485 @ -6 says H...
# ... a previous "fix"
H1 <- ijexpandF( mostkin, H1)
familize( andij( mostkin, H1))$PLODmat
#         .1464 .2648 .2485 .2508 .2585 .1061
#   .1464   +    14    -6    11    48    56  
#   .2648  14     +   178   212     -     -  
#   .2485  -6   178     +   195     -     -  
#   .2508  11   212   195     +     -     -  
#   .2585  48     -     -     -     +     -  
#   .1061  56     -     -     -     -     +  
# But all those  1464 vs 2648,2485,2508 are weak
# whereas 1464/2585 and 1464/1061 are solid (and those two aren't H)
# If 2648,2485,2508 were all 3rd not H, would we be OK?
sibgrouper( resib( andij( mostkin, H1), 
    1464, c( 2648, 2485, 2508), '')) # yes we would. Okey dokey...
mostkin <- resib( mostkin, 1464, c( 2648, 2485, 2508), '')    

X <- sibgrouper( mostkin)
H1 <- X@hinco[[1]] #  1982 2457 2015 2233 1023 1815 1740  966 1632  860  456 1553
familize( andij( mostkin, H1)) # 1982/2457 @ +15 should be 3rd...
sibgrouper( resib( andij( mostkin, H1), 1982, 2457, '')) # yep
mostkin <- resib( mostkin, 1982, 2457, '')

checkpoint_mostkin <- mostkin

X <- sibgrouper( mostkin)
H1 <- X@hinco[[1]] # [1] 2015 2382 2457 1740  966 1815  456 1982
familize( andij( mostkin, H1)) # what is it with soddin 2457..?
H1X <- ijexpandF( mostkin, H1)
temp <- ijexpandF( mostkin,ijunique( orij( mostkin, 2457)))
familize( andij( mostkin, temp))
# 2015/1826 @ -3 => H might sort out 2457...
sibgrouper( resib( andij( mostkin, temp), 1826, 2015, 'H')) # yep
# Does that affect the immediate problem?
familize( resib( andij( mostkin, H1X), 1826, 2015, 'H')) 
# ... no, in the sense that 1826 is not in H1X :/
# Alright, let's look again...
familize( andij( mostkin, H1X))
#   $kinmat
#         .2592 .2382 .2457 .2015 .456 .966 .1815 .1982 .1740
#   .2592 .     #           +                                
#   .2382 #     .           +                                
#   .2457             .     +                                
#   .2015 +     +     +     .     +    +    +     +     +    
#   .456                    +     .    +    +     +     +    
#   .966                    +     +    .    +     +     +    
#   .1815                   +     +    +    .     +     +    
#   .1982                   +     +    +    +     .     +    
#   .1740                   +     +    +    +     +     .    
#   attr(,"class")
#   [1] right
# 
#   $PLODmat
#         .2592 .2382 .2457 .2015 .456 .966 .1815 .1982 .1740
#   .2592   +   189     -    40     -    -    -     -     -  
#   .2382 189     +     -    59     -    -    -     -     -  
#   .2457   -     -     +    78     -    4    5    15     -  
#   .2015  40    59    78     +    25   17   23    33    -1  
#   .456    -     -     -    25     +   60   62    54    46  
#   .966    -     -     4    17    60    +   68    44    63  
#   .1815   -     -     5    23    62   68    +    39    50  
#   .1982   -     -    15    33    54   44   39     +    42  
#   .1740   -     -     -    -1    46   63   50    42     +  
# Looks like 3 clear 2nd-order sibsets for 2015
# I think 2457/2015 @ 78 might be FTP (and 2457 also has a lotta HTP-ish scores
# with others--- which I already decided were prolly not HSPs)
# What if we un-HSP that one?
sibgrouper( resib( andij( mostkin, H1X), 2015, 2457, '')) # bingo pingo!
mostkin <- resib( mostkin, 2015, 2457, '')

X <- sibgrouper( mostkin)
H1 <- X@hinco[[1]] # 2355 2328 1832  711 1171 1015
familize( andij( mostkin, H1)) # same with ijexpandF version
# 2328/2355 @ +14 looks like escaped HTP...
# Check (with much reduced output, via 'want'--- shoulda dun this all along)
sibgrouper( resib( andij( mostkin, H1), 2355, 2328, ''), want='ndpg') # yep
mostkin <- resib( mostkin, 2355, 2328, '')

X <- sibgrouper( mostkin, want='ndpg')
H1 <- X@hinco[[1]] # 2453 2541  407 2016  978
familize( andij( mostkin, H1)) 
# Aha! 2453 & 2541 @ 105 should be F! Check...
sibgrouper( resib( andij( mostkin, H1), 2453, 2541, 'F'), want='ndpg') # yep
mostkin <- resib( mostkin, 2453, 2541, 'F')

X <- sibgrouper( mostkin, want='ndpg')
# NO FINCO FHINCO HINCO YAAAY!

# But, ernity fails...
bad_ernity_2018 <- X

# Proceed anyway for now
# According to table( ABT23i$info$STRATA) there's 2649 GOML2018 larvae
NONLIES <- 2649 - length( ijunique( mostkin))
X <- sibgrouper( mostkin, nsibless=NONLIES, want='all', overlook_ernity=TRUE)
X$ndpg
#   [1] 1269  569  288  168   83   56   28   10    8    6    3    4    1
#   attr(,"check_count")
#    finco fhinco  hinco 
#      639   1278  16847 
 

X # bit unclear; clearer is...
matrix( X$ndpg, 1)
#      [,1] [,2] [,3] [,4] [,5] [,6] [,7] [,8] [,9] [,10] [,11] [,12] [,13]
# [1,] 1269  569  288  168   83   56   28   10    8     6     3     4     1

# so, DPGs up to size 13

sum( mostkin$manual) # 75; a slight overestimate cos I "unfixed" a couple
sum( X@check_count) # conservative (ie low)
sum( X$check_count) # in case previous line doesn't work!

goodish_mostkin <- mostkin # barring ernity
save( goodish_mostkin, file='goodish_mostkin_bad_ernity.rda')

# Ernity...
plot_oddloop( X, X$erninco, cex=2) # now "just fix it" ;)
familize( andij( goodish_mostkin, unlist( X$dpg[ X$erninco[[1]] ])))
X$dpg[ X$erninco[[1]] ]

familize( andij( goodish_mostkin, unlist( X$dpg[ X$erninco[[1]] ])))
# A bit big...
familize( andij( goodish_mostkin, unlist( X$dpg[ X$erninco[[1]] ])), 
    compact=TRUE)



#######################

