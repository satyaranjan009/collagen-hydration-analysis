#Example input file: name OW and within 3.3 of (resid 3 and name O) "outfile.txt"
#It will write output file nearest carbonyl atom to given input first shell water molecules,frame number (if it find).
#(only outputs the index numbers of the protein oxygen atoms that are within 
#3.5 Angstroms of the given atom index and are not the same as the given atom index)
#if it print only same atom index number,then there is no intra chain bridge between carbonyl and carbonyl atom.
#Satya@huji Nov 2022



proc neighbors {select output} {
    set outfile [open $output w]
    puts $outfile "atom-index frame-no protein-oxygen-index"    
    set sel [atomselect top $select frame 0]
    set selist [$sel list]
    # get the atomindex from the list and calc its ave number of neighbors    
    foreach atomindex $selist {
        set neb [neighbor $atomindex]
        puts $outfile "$neb"
        puts stdout "$neb"
    }
    close $outfile
}

proc neighbor {atomindex} {
    # Number of protein oxygen atoms within r_min of an atom of given index, averaged over all frames

    #input: minimum in g(r) for protein oxygen atoms
    set r_min 3.5
    #main loop over frames
    set nf [molinfo top get numframes]

    # loop over frames
    for {set i 0} {$i < $nf} {incr i} {
        set s2 [atomselect top "(protein and oxygen) and within $r_min of index $atomindex" frame $i]
        set protein_oxygen_list [$s2 list]
        foreach protein_oxygen $protein_oxygen_list {
            if {$protein_oxygen != $atomindex} {
                set out_string "$atomindex $i $protein_oxygen"
                return $out_string
            }
        }
    }
}
