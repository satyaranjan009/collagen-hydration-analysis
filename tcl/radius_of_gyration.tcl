#Tcl script: S10 radius_of_gyration_MD_trajectory (without atomic distance is scaled by its mass )
#example gyration “protein”
#Satya@huji feb 2022
proc gyration {} {
    # Open the output file for writing
    set outfile [open "gyration.out" w]

    # Get the number of frames in the top molecule
    set nf [molinfo top get numframes]

    # Initialize variables
    set total_Rg 0
    set Rg_list {}

    # Select protein atoms for calculating radius of gyration
    set sel [atomselect top "protein"]

    # Cycle through every other frame
    for {set i 0} {$i < $nf} {incr i 2} {
        # Set the current frame of the selection
        $sel frame $i

        # Calculate the radius of gyration for the current frame
        set Rg [measure rgyr $sel]

        # Print the frame number and radius of gyration to the output file
        puts $outfile "$i,$Rg"

        # Add the radius of gyration to the list for later use
        lappend Rg_list $Rg

        # Accumulate the radius of gyration values for calculating the average radius of gyration
        set total_Rg [expr {$total_Rg + $Rg}]
    }

    # Calculate the average radius of gyration
    set avg_Rg [expr {$total_Rg / ($nf / 2)}]

    # Calculate the standard deviation of the radius of gyration values
    set sum_of_sq_diffs 0
    foreach Rg $Rg_list {
        set diff [expr {$Rg - $avg_Rg}]
        set sum_of_sq_diffs [expr {$sum_of_sq_diffs + $diff*$diff}]
    }
    set std_Rg [expr {sqrt($sum_of_sq_diffs / ($nf/2 - 1))}]

    # Print the average radius of gyration, standard deviation, and closing messages to the output file and console
    puts $outfile "Average radius of gyration: $avg_Rg"
    puts $outfile "Standard deviation: $std_Rg"
    puts "Data has been saved to gyration.out."
    # Close the output file
    close $outfile
}
