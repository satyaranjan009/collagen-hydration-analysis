#Residence time and distribution:
# (a) Residence time (in frames) of the closest particle from a selection (sel) 
# on a given atomic site (atom) that hosts a single particle at a time
# replacement of a residing particle for a single frame is ignored
# output is a list atoms and their residence times, "$index $res"
# (b) The residence time distribution in the interval [0, res_max], binned into N_d bins, where for |---|---| N_d = 2
#  When averaging over several trajectories, te script should be executed with the same res-Max and N_d values.
# sample input: 
# residence-d "resid 6 and name O" "water and name OW and within 3.5 of resid 6" "res.out" "res_max" "N_d" "dist.out"
# Based on distance.tcl in VMD tutorial.pdf
# Noam Agmon, HUJI, March 2022, November 2022


proc residence-d {atom sel output1 res_max N_d output2} {
#main loop over frames
      set nf [molinfo top get numframes]
# Part (a) getting the residence time array and its average 
	 set outfile [open $output1 w]
	 puts $outfile "atom = $atom , sel = $sel\n"
	#setting the stage at frame 1 of the loop, skipping frame 0
	 set s1 [atomselect top "$atom" frame 1]
     set s2 [atomselect top "$sel" frame 1]
	 set mindex [mind1 $s1 $s2]
	 set res 1
	 set total 0
	# An empty array to hold the residence time vector:
	array set resvec {}
	# The initial length of the array
	set nres 0
	# loop over frames, checking at each step whether 
	#     the index of the closest particle has changed
    for {set i 2} {$i < $nf} {incr i} {  				
     set s1 [atomselect top "$atom" frame $i]
     set s2 [atomselect top "$sel" frame $i]
	 # saving the previous index and getting a new one
	 set index $mindex
	 set mindex [mind1 $s1 $s2]
	 if {$mindex == $index} {
	 #increase the residence time by one unit frame and continues with the next for iteration
	 incr res 
	 continue
	 }
	 # we get here only if the index changed in frame i
	 #	 we check if it reverts in next frame, i+1 
		set i1 [expr {$i + 1}]
	    set s1 [atomselect top "$atom" frame $i1]
		set s2 [atomselect top "$sel" frame $i1]
		set mindex1 [mind1 $s1 $s2]
			if {$mindex1 == $index} {
			incr res
			set mindex $index
			# so a single frame change in index of the resident particle is ignored
			# else write "$index $res"  and restart the count for a new residence event
		   } else {
		puts $outfile "$index $res"	
		set total [expr {$total + $res }]
		incr nres
		set resvec($nres) $res
		puts "$nres $index $res $total"	
		set res 1 
			 }
	}
	set meanres [expr 1.0 * $total / $nres]
	puts $outfile "total = $total meanrestime = $meanres number restimes = $nres"	
   close $outfile
   #################
# Part (b) calculate the restime distribution, in a new file
	 set outfile [open $output2 w]
	 #determine binsize, dr
	 set dr [expr {1.0 * $res_max / $N_d }]
	 puts $outfile "atom = $atom , sel = $sel , res_max = $res_max , N_d = $N_d, dr = $dr"
	 puts "dr $dr"
	 # set elements of the distribution array to zero
	for {set k 0} {$k < $N_d} {incr k} {
	   set distribution($k) 0
	}
	# The distribution is obtained by looping over previously read frames
	# 	adding 1 to bin k if resvec(k) is within the k'th bin
	   for {set i 1} {$i <= $nres} {incr i} {  
	   set k [expr int($resvec($i) / $dr)]
	   incr distribution($k)
	   }
	# Write the distribution to file
	for {set k 0} {$k < $N_d} {incr k} {
		puts $outfile "[expr ($k + 0.5) * $dr] $distribution($k)"
	}
	close $outfile
	parray distribution
	puts "done"
}

# A procedure for obtaining the index (mindex) of the closest particle  
# (from a selection, sel) to a given atom	   
proc mind1 {atom sel} {
#Get the atom's coordinates
set ax [$atom get x]
set ay [$atom get y]
set az [$atom get z]
#Get the selection's list of coordinates
set sx [$sel get x]
set sy [$sel get y]
set sz [$sel get z]
set si [$sel get index]
#Set the minimal distance to the 1st atom in the selection
set minx [lindex $sx 0]
set miny [lindex $sy 0]
set minz [lindex $sz 0]
set mindex [lindex $si 0]
set mind [expr {sqrt (($ax - $minx) ** 2 + ($ay - $miny) ** 2 + ($az - $minz) ** 2)}]
#Iterate over the selection's list of coordinates
foreach x $sx y $sy z $sz index $si {
set distance [expr {sqrt (($ax - $x) ** 2 + ($ay - $y) ** 2 + ($az - $z) ** 2)}]
if {$distance < $mind} {
set mind $distance
set mindex $index } 
}
# Output the selection index achieving minimal distance from atom
return $mindex 
}