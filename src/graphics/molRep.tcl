# VMD representations for one molecule or every open molecule.
#
#   Rep help
#   Rep add -sel "resname LI" -style Licorice -color red
#   Rep delete -sel "resname LI"
#   Mol off
#   Mol on

proc Rep {args} {
    if {[llength $args] == 0 || [lindex $args 0] in {help -h --help}} {
        _repHelp
        return
    }
    set cmd [lindex $args 0]
    set rest [lrange $args 1 end]
    switch -exact -- $cmd {
        add    { _repAdd $rest }
        delete { _repDelete $rest }
        hide   { _repShowHide $rest off }
        show   { _repShowHide $rest on }
        default {
            puts "Rep: unknown command '$cmd'. Type: Rep help"
        }
    }
}

proc Mol {args} {
    if {[llength $args] == 0 || [lindex $args 0] in {help -h --help}} {
        _molHelp
        return
    }
    set cmd [lindex $args 0]
    set rest [lrange $args 1 end]
    switch -exact -- $cmd {
        on  { _molSet $rest on }
        off { _molSet $rest off }
        default {
            puts "Mol: unknown command '$cmd'. Type: Mol help"
        }
    }
}

proc _repHelp {} {
    puts {
Rep — add, delete, show, or hide representations

  Rep add    -sel <text> -style <name> -color <name|id> [-mol all|top|id]
  Rep delete -sel <text> [-style <name>] [-color <name|id>] [-mol all|top|id]
  Rep delete -all 1 [-mol all|top|id]
  Rep hide   [-mol all|top|id]
  Rep show   [-mol all|top|id]
  Rep help

-mol defaults to all open molecules.
-style examples: Licorice, NewCartoon, VDW, Lines, CPK
-color examples: red, green, cyan, or a ColorID number, or a method such as Name

Examples:
  Rep add -sel "resname LI" -style Licorice -color red
  Rep delete -sel "resname LI" -style Licorice -color red
  Rep hide
  Rep show -mol top
}
}

proc _molHelp {} {
    puts {
Mol — turn molecules on or off

  Mol on  [-mol all|top|id]
  Mol off [-mol all|top|id]
  Mol help

-mol defaults to all open molecules.

Examples:
  Mol off
  Mol on -mol top
  Mol on -mol 2
}
}

proc _repArgs {argv allowed defaults} {
    array set opt $defaults
    set n [llength $argv]
    for {set i 0} {$i < $n} {incr i} {
        set tok [lindex $argv $i]
        if {![string match -* $tok]} {
            error "Rep: unexpected '$tok'. Type: Rep help"
        }
        set name [string range $tok 1 end]
        if {$name in {h help -help}} {
            _repHelp
            set opt(_help) 1
            return [array get opt]
        }
        if {[lsearch -exact $allowed $name] < 0} {
            error "Rep: unknown option -$name"
        }
        incr i
        if {$i >= $n} {
            error "Rep: -$name needs a value"
        }
        set opt($name) [lindex $argv $i]
    }
    return [array get opt]
}

proc _repMolList {mol} {
    if {$mol eq "all"} {
        return [molinfo list]
    }
    if {$mol eq "top"} {
        set molid [molinfo top]
        if {$molid < 0} {
            return {}
        }
        return [list $molid]
    }
    if {[catch {molinfo $mol get id}]} {
        error "Rep: no molecule $mol"
    }
    return [list $mol]
}

proc _repStyle {style} {
    set key [string tolower [string trim $style]]
    array set known {
        licorice Licorice
        newcartoon NewCartoon
        cartoon Cartoon
        vdw VDW
        cpk CPK
        lines Lines
        points Points
        tube Tube
        trace Trace
        ribbon Ribbon
        beads Beads
        quicksurf QuickSurf
    }
    if {[info exists known($key)]} {
        return $known($key)
    }
    return $style
}

proc _repColor {color} {
    if {[string is integer -strict $color]} {
        return [list ColorID $color]
    }
    set key [string tolower [string trim $color]]
    array set named {
        blue 0 red 1 gray 2 grey 2 orange 3 yellow 4 tan 5 silver 6
        green 7 white 8 pink 9 cyan 10 purple 11 lime 12 black 16
    }
    if {[info exists named($key)]} {
        return [list ColorID $named($key)]
    }
    return [list $color]
}

proc _repAdd {argv} {
    array set opt [_repArgs $argv {sel style color mol} {
        sel {}
        style Licorice
        color red
        mol all
    }]
    if {[info exists opt(_help)]} { return }
    if {$opt(sel) eq ""} {
        error "Rep add: -sel is required. Type: Rep help"
    }
    set style [_repStyle $opt(style)]
    set color [_repColor $opt(color)]
    set mols [_repMolList $opt(mol)]
    if {[llength $mols] == 0} {
        puts "Rep: no molecules loaded"
        return
    }
    foreach molid $mols {
        mol addrep $molid
        set rep [expr {[molinfo $molid get numreps] - 1}]
        mol modselect $rep $molid $opt(sel)
        mol modstyle $rep $molid $style
        mol modcolor $rep $molid {*}$color
        puts "Rep: molecule $molid rep $rep  $opt(sel)  $style  [join $color]"
    }
}

proc _repMatches {molid index sel style color} {
    set curSel [string trim [lindex [molinfo $molid get selection] $index]]
    if {$sel ne "" && $curSel ne [string trim $sel]} {
        return 0
    }
    if {$style ne ""} {
        set curRep [lindex [molinfo $molid get rep] $index]
        if {![string match -nocase "[_repStyle $style]*" $curRep]} {
            return 0
        }
    }
    if {$color ne ""} {
        set curColor [lindex [molinfo $molid get color] $index]
        if {![string equal -nocase $curColor [join [_repColor $color]]]} {
            return 0
        }
    }
    return 1
}

proc _repDelete {argv} {
    array set opt [_repArgs $argv {sel style color mol all} {
        sel {}
        style {}
        color {}
        mol all
        all 0
    }]
    if {[info exists opt(_help)]} { return }
    if {$opt(sel) eq "" && !$opt(all)} {
        error "Rep delete: give -sel, or -all 1. Type: Rep help"
    }
    set mols [_repMolList $opt(mol)]
    set removed 0
    foreach molid $mols {
        set nrep [molinfo $molid get numreps]
        for {set i [expr {$nrep - 1}]} {$i >= 0} {incr i -1} {
            if {$opt(all) || [_repMatches $molid $i $opt(sel) $opt(style) $opt(color)]} {
                mol delrep $i $molid
                incr removed
            }
        }
    }
    puts "Rep: deleted $removed representation(s)"
}

proc _repShowHide {argv state} {
    array set opt [_repArgs $argv {mol} {mol all}]
    if {[info exists opt(_help)]} { return }
    set mols [_repMolList $opt(mol)]
    foreach molid $mols {
        set nrep [molinfo $molid get numreps]
        for {set i 0} {$i < $nrep} {incr i} {
            mol showrep $molid $i $state
        }
    }
    puts "Rep: representations $state for [llength $mols] molecule(s)"
}

proc _molSet {argv state} {
    array set opt [_repArgs $argv {mol} {mol all}]
    if {[info exists opt(_help)]} { return }
    set mols [_repMolList $opt(mol)]
    if {[llength $mols] == 0} {
        puts "Mol: no molecules loaded"
        return
    }
    foreach molid $mols {
        mol $state $molid
    }
    puts "Mol: $state [llength $mols] molecule(s)"
}

proc DrawCom {args} {
    if {[llength $args] == 0 || [lindex $args 0] in {help -h --help}} {
        puts {
DrawCom — draw a sphere at the center of mass

  DrawCom -sel <text> [-mol top|id] [-color red] [-radius 1.0]
}
        return
    }
    array set opt [_repArgs $args {sel mol color radius} {
        sel {}
        mol top
        color red
        radius 1.0
    }]
    if {[info exists opt(_help)]} { return }
    if {$opt(sel) eq ""} {
        error "DrawCom: -sel is required"
    }
    set molid [lindex [_repMolList $opt(mol)] 0]
    set sel [atomselect $molid $opt(sel)]
    set com [measure center $sel weight mass]
    $sel delete
    set color [_repColor $opt(color)]
    graphics $molid color [lindex $color end]
    graphics $molid sphere $com radius $opt(radius)
    puts "DrawCom: molecule $molid  $com"
}

puts "Rep loaded. Type: Rep help    (molecules: Mol help)"
if {[llength [info commands ::myscripts::Register]]} {
    ::myscripts::Register Rep "Add or delete a representation on open molecules"
    ::myscripts::Register Mol "Turn molecules on or off"
    ::myscripts::Register DrawCom "Draw a sphere at the center of mass"
}
