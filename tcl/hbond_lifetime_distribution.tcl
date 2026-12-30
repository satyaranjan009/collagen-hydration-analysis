#Input details:-
#sel: the selection of atoms in the second residue, in the form of its selection string in VMD
#output1: the name of the file where the hydrogen bond lifetime values will be written
#hbond_max: the maximum time for a hydrogen bond, in units of frames
#N_d: the number of bins for the hydrogen bond lifetime distribution
#output2: the name of the file where the hydrogen bond lifetime distribution will be written

#example input hbond-d "same residue as resname SOL and within 3 of (resid 3 and name O)" "same residue as resname SOL and within 3 of (resid 4 and name O)" "output1.dat" 200 20 "output2.dat"

proc hbond-d {atom sel output1 hbond_max N_d output2} {
    #main loop over frames
    set nf [molinfo top get numframes]
    # Part (a) getting the hydrogen bond lifetime array and its average 
    set outfile [open $output1 w]
    puts $outfile "atom = $atom , sel = $sel\n"
    #setting the stage at frame 1 of the loop, skipping frame 0
    set s1 [atomselect top "$atom" frame 1]
    set s2 [atomselect top "$sel" frame 1]
    set hbond 0
    set total 0
    # An empty array to hold the hydrogen bond lifetime vector:
    array set hbondvec {}
    # The initial length of the array
    set nhbond 0
    # loop over frames, checking at each step whether 
    #     the atom is in hydrogen bond with any atom in sel
    for {set i 2} {$i < $nf} {incr i} {  				
        set s1 [atomselect top "$atom" frame $i]
        set s2 [atomselect top "$sel" frame $i]
        # check if the atom is in hydrogen bond with any atom in sel
        if {[hbond1 $s1 $s2]} {
            # increase the hydrogen bond lifetime by one unit frame and continues with the next for iteration
            incr hbond 
            continue
        }
        # we get here only if the atom is not in hydrogen bond with any atom in sel
        #	 we check if it reverts in next frame, i+1 
        set i1 [expr {$i + 1}]
        set s1 [atomselect top "$atom" frame $i1]
        set s2 [atomselect top "$sel" frame $i1]
        if {[hbond1 $s1 $s2]} {
            incr hbond
            # so a single frame change in hbond of the atom is ignored
            # else write "$hbond"  and restart the count for a new hbond event
        } else {
            puts $outfile "$hbond"	
            set total [expr {$total + $hbond }]
            incr nhbond
            set hbondvec($nhbond) $hbond
            puts "$nhbond $hbond $total"	
            set hbond 0 
        }
    }
    set meanhbond [expr 1.0 * $total / $nhbond]
    puts $outfile "total = $total meanhbondtime = $meanhbond number hbondtimes = $nhbond"	
    close $outfile
    #################
	
   # Part (b) calculate the hbond lifetime distribution, in a new file
	 set outfile [open $output2 w]
	 #determine binsize, dr
	 set dr [expr {1.0 * $hbond_max / $N_d }]
	 puts $outfile "atom = $atom , sel = $sel , hbond_max = $hbond_max , N_d = $N_d, dr = $dr"
	 puts "dr $dr"
	 # set elements of the distribution array to zero
	for {set k 0} {$k < $N_d} {incr k} {
	   set distribution($k) 0
	}
	# The distribution is obtained by looping over previously read frames
	# 	adding 1 to bin k if hbondvec(k) is within the k'th bin
	   for {set i 1} {$i <= $nhbond} {incr i} {  
	   set k [expr int($hbondvec($i) / $dr)]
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


# Helper used by hbond-d above: a hydrogen bond is counted when any pair
# in the two selections is closer than 3.5 Angstroms.
proc hbond1 {s1 s2} {
    #calculate distance matrix between sel1 and sel2
    set distmat [measure distance $s1 $s2]
    #loop over elements of the distance matrix
    for {set i 0} {$i < [llength $distmat]} {incr i} {
        set d [lindex $distmat $i]
        if {$d < 3.5} {
            #if distance is less than 3.5 Angstroms, it's considered a hydrogen bond
            return 1
        }
    }
    return 0
}
