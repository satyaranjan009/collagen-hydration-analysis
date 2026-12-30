
#For 2nd shell water molecule around the selection.
#input_example : neighbors "protein and name O" "2ND_shell_300k.out"
#Satya@huji OCT 2022


proc neighbors {select output} {
    set outfile [open $output w]
    puts $outfile "index ave-neighbors2"	
    set sel [atomselect top $select frame 0]
    set selist [$sel list]
    # get the atomindex from the list and calc its ave number of 2nd shell neighbors	 
    foreach atomindex $selist {
        set neb [neighbor $atomindex]
        puts $outfile "$atomindex $neb"
        puts stdout "$atomindex $neb"
    }
    close $outfile
}




proc neighbor {atomindex} {
# Number of water neighbors within r_min2 of an atom of given index, averaged over all frames

#input: minimum in g(r) for TIP4P water
	set r_min2 4.225
#main loop over frames
     set nf [molinfo top get numframes]
	 set neighbor 0
		# loop over frames
   for {set i 0} {$i < $nf} {incr i} {
# saving the previous index and getting a new one
	 set oldneighbor $neighbor
	 set s3 [atomselect top "(water and oxygen) and within $r_min2 of index $atomindex" frame $i]
	 set neighbor [$s3 num]
# This gets the number of water O atoms within r_min2 of selected atom
	 set neighbor [expr {$oldneighbor + $neighbor}]
   }
   set neighbor [expr {($neighbor + 0.0) / $nf}]
   return $neighbor
}


