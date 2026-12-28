# Run via "source {.../vmd/view.vmd}" in a fresh VMD console.
# agro_show gas/HOMO 0.04 #2042af #df492b
# agro_show gas/ow/DD
namespace eval agro153 {
    variable owner -1
    variable root [file dirname [file normalize [info script]]]
    variable fields
    variable camera
    unset -nocomplain fields camera
    source [file join $root settings.tcl]
}

proc agro153::setcolor {id value} {
    if {![regexp {^#[0-9A-Fa-f]{6}$} $value]} {error "Use #RRGGBB colors"}
    scan $value "#%2x%2x%2x" r g b
    color change rgb $id [expr {$r/255.0}] [expr {$g/255.0}] [expr {$b/255.0}]
}

proc agro_show {key {iso ""} {positive ""} {negative ""}} {
    upvar #0 agro153::fields fields agro153::camera camera agro153::owner owner
    if {![info exists fields($key)]} {error "Available views: [array names fields]"}
    lassign $fields($key) path phase level pos neg signed lower upper
    if {$iso ne ""} {set level $iso}
    if {$positive ne ""} {set pos $positive}
    if {$negative ne ""} {set neg $negative}
    if {![string is double -strict $level] || $level<=0 || ($level>=$upper && (!$signed || -$level<=$lower))} {
        error "No isosurface for $key at $level a.u."
    }
    if {[lsearch -exact [molinfo list] $owner]>=0} {mol delete $owner}
    set owner -1
    set m [mol new [file join $agro153::root $path] type cube waitfor all]
    set owner $m
    if {[molinfo $m get numvolumedata]!=1} {error "Missing volume in $path"}
    mol delrep 0 $m
    mol representation CPK 0.77 0.28 28 26
    mol selection all
    mol color Element
    mol material Opaque
    mol addrep $m
    color Element C gray
    color Element H white
    color Element O red
    color Element N blue
    color Element F green
    agro153::setcolor 28 $pos
    agro153::setcolor 29 $neg
    foreach {sign color} {1 28 -1 29} {
        if {$sign<0 && !$signed} {continue}
        set v [expr {$sign*$level}]
        if {$v<=$lower || $v>=$upper} {continue}
        mol representation Isosurface $v 0 0 0 1 1
        mol color ColorID $color
        mol material $agro153::material
        mol addrep $m
    }
    if {[molinfo $m get numreps]<2} {error "Empty view $key"}
    mol rename $m "$key  |  $level a.u."
    display projection Orthographic
    display height 6
    display depthcue off
    axes location Off
    color Display Background white
    lassign $camera($phase) center rotation scale
    molinfo $m set center_matrix [list [transoffset [vecscale -1 $center]]]
    molinfo $m set rotate_matrix [list $rotation]
    set sm [transidentity]
    foreach i {0 1 2} {lset sm $i $i $scale}
    molinfo $m set scale_matrix [list $sm]
    molinfo $m set global_matrix [list [transidentity]]
    display update
    return $m
}

proc agro153::record {m key out} {
    lassign [molinfo $m get {center_matrix rotate_matrix scale_matrix global_matrix}] c r s g
    set transform [transmult $g $s $r $c]
    set sel [atomselect $m all]
    puts $out "view $key [lindex $s 0 0] [display get height] [molinfo $m get numreps]"
    foreach matrix [list $c $r $s $g] {
        puts $out "matrix [join [concat {*}$matrix] { }]"
    }
    foreach xyz [$sel get {x y z}] {
        puts $out "atom [join [vectrans $transform $xyz] { }]"
    }
    $sel delete
    flush $out
}

namespace eval agro153 {
    variable material [material add copy Transparent]
    material change opacity $material $opacity
    material change ambient $material 0.18
    material change diffuse $material 0.62
    material change specular $material 0.25
    material change shininess $material 0.75
}
