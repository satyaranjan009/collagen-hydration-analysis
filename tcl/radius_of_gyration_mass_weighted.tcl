#Tcl script: S9 radius_of_gyration_MD_trajectory (atomic distance is scaled by its mass )
#Write output in frame\radius_of_gyration
#satya@March_2023

# Procedure to calculate the radius of gyration
proc radius_of_gyration {selection output_file} {
    # Get the molecule ID of the top molecule
    set molid [molinfo top]

    # Select the atom group for which the radius of gyration will be calculated
    set sel [atomselect $molid $selection]

    # Initialize variables
    set nframes [molinfo $molid get numframes]

    # Open output file
    set outfile [open $output_file w]
    puts $outfile "Frame\tRadius of gyration"

    # Calculate the radius of gyration for each frame
    for {set frame 0} {$frame < $nframes} {incr frame} {
        $sel frame $frame
        $sel update

        set sum_mass 0.0
        set sum_mass_coords [list 0.0 0.0 0.0]

        set atom_list [$sel list]
        set coords_list [$sel get {x y z}]
        set mass_list [$sel get mass]

        for {set i 0} {$i < [llength $atom_list]} {incr i} {
            set mass [lindex $mass_list $i]
            set coords [lindex $coords_list $i]
            set sum_mass [expr {$sum_mass + $mass}]
            set sum_mass_coords [vecadd $sum_mass_coords [vecscale $mass $coords]]
        }

        set com [vecscale [expr {1.0 / $sum_mass}] $sum_mass_coords]

        set sum_sq_distance 0.0
        set coords_list [$sel get {x y z}]
        set mass_list [$sel get mass]

        for {set i 0} {$i < [llength $atom_list]} {incr i} {
            set coords [lindex $coords_list $i]
            set mass [lindex $mass_list $i]
            set distance [veclength [vecsub $coords $com]]
            set sum_sq_distance [expr {$sum_sq_distance + $mass * $distance * $distance}]
        }

        set radius_of_gyration [expr {sqrt($sum_sq_distance / $sum_mass)}]

        # Write the radius of gyration for the current frame to the output file
        puts $outfile "$frame\t$radius_of_gyration"
    }

    # Close output file
    close $outfile

    # Clean up
    $sel delete
}

# Example usage
set selection "Protein"
####set selection "backbone"
set output_file "radius_of_gyration_frames_$selection.txt"

radius_of_gyration $selection $output_file
