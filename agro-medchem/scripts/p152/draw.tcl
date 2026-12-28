# Run from a fresh VMD session. File and vertex order follows Multiwfn.
proc agro_esp {dir mode} {
    source [file join $dir config.tcl]
    color scale method BWR
    color scale midpoint 0.5
    color Display Background white
    set mat [material add copy Transparent]
    material change opacity $mat 0.70
    material change specular $mat 0.09
    material change ambient $mat 0.14
    material change diffuse $mat 0.62
    axes location Off
    display projection Orthographic
    display depthcue off
    display shadows off
    color scale min 0.0
    color scale max 1.0
    if {$mode eq "points"} {
        set id [mol new [file join $dir mol.pdb] type pdb waitfor all]
        set pt [mol new [file join $dir vtx.pdb] type pdb autobonds off waitfor all]
        set fd [open [file join $dir point-values.txt] r]
        set values [read $fd]
        close $fd
        set sel [atomselect $pt all]
        if {[$sel num] != [llength $values]} {error "ESP point count mismatch"}
        $sel set user $values
        $sel delete
        mol modstyle 0 $pt Points 4
        mol modcolor 0 $pt User
        mol scaleminmax $pt 0 $lo $hi
    } else {
        set id [mol new [file join $dir density.cub] type cube waitfor all]
        mol addfile [file join $dir ESP.cub] type cube waitfor all molid $id
        if {[molinfo $id get numvolumedata] != 2} {error "Missing ESP volume"}
        mol addrep $id
        mol modstyle 1 $id Isosurface 0.001 0 0 0 1 1
        mol modmaterial 1 $id $mat
        mol modcolor 1 $id Volume 1
        mol scaleminmax $id 1 $lo $hi
    }
    mol modstyle 0 $id CPK 0.76 0.28 26 24
    mol modcolor 0 $id Name
    mol top $id
    mol rename $id "ESP ($unit)"
    foreach item $marks {
        foreach {shade x y z value} $item break
        graphics $id color $shade
        graphics $id sphere [list $x $y $z] radius 0.135 resolution 28
    }
    if {$mode eq "extrema"} {
        foreach item $locals {
            foreach {shade x y z value} $item break
            graphics $id color $shade
            graphics $id sphere [list $x $y $z] radius 0.09 resolution 20
            graphics $id text [list $x $y $z] [format "  %.5g" $value] size 0.65 thickness 1.5
        }
    }
    display resetview
    scale by 0.68
    # Fixed legend. Use the same VMD scale lookup as the volume and vertex reps.
    set bar [mol new]
    mol rename $bar "ESP legend ($unit)"
    foreach matrix {center_matrix rotate_matrix scale_matrix global_matrix} {
        molinfo $bar set $matrix [list [transidentity]]
    }
    mol fix $bar
    set flat [material add copy Opaque]
    material change ambient $flat 1.0
    material change diffuse $flat 0.0
    material change specular $flat 0.0
    graphics $bar material $flat
    graphics $bar materials on
    foreach item $marks prefix {Min Max} x {-1.18 0.25} {
        graphics $bar color [lindex $item 0]
        graphics $bar text "$x 1.24 0" [format "%s   %.6g %s" $prefix [lindex $item 4] $unit] size 0.80 thickness 1.8
    }
    set count [colorinfo num]
    set width [expr {[colorinfo max] - $count}]
    for {set i 0} {$i<128} {incr i} {
        set x [expr {-.86+1.72*$i/128.}]
        set y [expr {-.86+1.72*($i+1)/128.}]
        graphics $bar color [expr {$count + int(($width-1)*$i/127.)}]
        graphics $bar triangle "$x -1.12 0" "$y -1.12 0" "$y -1.045 0"
        graphics $bar triangle "$x -1.12 0" "$y -1.045 0" "$x -1.045 0"
    }
    graphics $bar color black
    for {set i 0} {$i<=4} {incr i} {
        set x [expr {-.86+1.72*$i/4.}]
        set val [format %.4g [expr {$lo+($hi-$lo)*$i/4.}]]
        graphics $bar line "$x -1.12 0" "$x -1.145 0" width 2
        graphics $bar text "[expr {$x-.014*[string length $val]}] -1.22 0" $val size 0.72 thickness 1.7
    }
    graphics $bar text "-.17 -1.33 0" "ESP ($unit)" size 0.8 thickness 1.7
    mol top $id
    display update
    puts "AGRO_ESP_OK $mode $lo $hi $unit [molinfo $id get numatoms]"
}
