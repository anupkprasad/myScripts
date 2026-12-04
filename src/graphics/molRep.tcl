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
        list   { _repList $rest }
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
        d - display - drawn { _molDisplay $rest }
        a - active { _molActive $rest }
        f - fixed { _molFixed $rest }
        t - top { _molTop $rest }
        play { _molPlay $rest }
        status - list { _molStatus $rest }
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
  Rep delete -style <name> [-mol all|top|id]
  Rep delete -rep <index> [-mol all|top|id]
  Rep delete -empty 1 [-mol all|top|id]
  Rep delete -all 1 [-mol all|top|id]
  Rep list   [-mol all|top|id]
  Rep hide   [-mol all|top|id] [-rep <index>]
  Rep show   [-mol all|top|id] [-rep <index>]
  Rep help

-mol defaults to all open molecules.
-style examples: Licorice, NewCartoon, VDW, Lines, CPK
-color examples: red, green, cyan, or a ColorID number, or a method such as Name
-rep is the 0-based representation row shown by Rep list / the VMD GUI
-empty 1 deletes reps whose style/selection text VMD reports as blank
  (common when the GUI still shows Licorice but molinfo is empty)

Examples:
  Rep add -sel "resname LI" -style Licorice -color red
  Rep delete -sel "not protein" -style Licorice
  Rep delete -style Licorice -mol all
  Rep delete -rep 1 -mol all
  Rep delete -empty 1 -mol all
  Rep hide -rep 1 -mol all
  Rep list -mol all
  Rep hide
  Rep show -mol top

Rep show/hide affects representation rows only.
For molecule-level VMD toggles (A, D, F, T), use Mol.
}
}

proc _molHelp {} {
    puts {
Mol — molecule-level controls (VMD T/A/D/F)

  Mol on  [-mol all|top|id]
  Mol off [-mol all|top|id]
  Mol d on|off [-mol all|top|id]     ;# D column: displayed
  Mol a on|off [-mol all|top|id]     ;# A column: active for analysis
  Mol f on|off [-mol all|top|id]     ;# F column: fixed during mouse moves
  Mol t -mol <id|top>                ;# T column: set top molecule
  Mol play on [-dwell <ms>] [-frames 0|1] [-framems <ms>] [-mol all|id|{list}]
  Mol play off
  Mol status [-mol all|top|id]       ;# print T/A/D/F per molecule
  Mol help

-mol defaults to all open molecules.

Examples:
  Mol off
  Mol on -mol top
  Mol on -mol 2
  Mol d off -mol all
  Mol a on -mol 2
  Mol f on -mol top
  Mol t -mol 2
  Mol play on -dwell 1500 -mol {0 2 5}
  Mol play off
  Mol status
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

proc _molBool {value} {
    set key [string tolower [string trim $value]]
    if {$key in {1 on yes true}} {
        return 1
    }
    if {$key in {0 off no false}} {
        return 0
    }
    error "Mol: expected on/off, got '$value'"
}

proc _molStateLabel {value} {
    return [expr {$value ? "on" : "off"}]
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

proc _repInfo {molid} {
    # Read rep/selection/color together. VMD can flatten multi-word styles
    # (Licorice 0.3 10 10) into a flat token list; rebuild by known style names.
    set nrep 0
    if {[catch {set nrep [molinfo $molid get numreps]}] || $nrep < 1} {
        return {}
    }
    set rawReps {}
    set rawSels {}
    set rawCols {}
    # Prefer one combined query; fall back if VMD errors on a corrupt rep slot.
    if {[catch {lassign [molinfo $molid get {rep selection color}] rawReps rawSels rawCols}]} {
        catch {set rawReps [molinfo $molid get rep]}
        catch {set rawSels [molinfo $molid get selection]}
        catch {set rawCols [molinfo $molid get color]}
    }
    set styles [_repSplitStyles $rawReps $nrep]
    set sels [_repSplitSelections $rawSels $nrep]
    set cols [_repSplitColors $rawCols $nrep]
    set rows {}
    for {set i 0} {$i < $nrep} {incr i} {
        lappend rows [list $i [lindex $styles $i] [lindex $cols $i] [lindex $sels $i]]
    }
    return $rows
}

proc _repDelOne {molid i} {
    # VMD can report numreps=2 while delrep 1 fails ("rep out of range").
    if {[catch {mol delrep $i $molid}]} {
        return 0
    }
    return 1
}

proc _repStyleNames {} {
    return {
        Licorice NewCartoon Cartoon VDW CPK Lines Points Tube Trace
        Ribbon Beads QuickSurf MSMS Surf IsoSurface VolumeSlice
        FieldLines Orbital DynamicBonds HBonds PaperChain Twister
        Rings Polyhedra Dot
    }
}

proc _repSplitStyles {raw nrep} {
    if {[llength $raw] == $nrep} {
        return $raw
    }
    # Flat token stream: NewCartoon 0.3 10 4.1 Licorice 0.3 10 10 ...
    set names {}
    foreach name [_repStyleNames] {
        lappend names [string tolower $name]
    }
    set out {}
    set cur {}
    foreach tok $raw {
        set key [string tolower $tok]
        if {$key in $names} {
            if {[llength $cur]} {
                lappend out [join $cur]
            }
            set cur [list $tok]
        } else {
            if {[llength $cur] == 0} {
                set cur [list $tok]
            } else {
                lappend cur $tok
            }
        }
    }
    if {[llength $cur]} {
        lappend out [join $cur]
    }
    while {[llength $out] < $nrep} {
        lappend out {}
    }
    return [lrange $out 0 [expr {$nrep - 1}]]
}

proc _repSplitSelections {raw nrep} {
    if {[llength $raw] == $nrep} {
        return $raw
    }
    # Common flat case: protein not protein  ->  {protein} {not protein}
    if {$nrep == 2 && [llength $raw] == 3 \
            && [string tolower [lindex $raw 1]] eq "not"} {
        return [list [lindex $raw 0] "[lindex $raw 1] [lindex $raw 2]"]
    }
    if {[llength $raw] > $nrep} {
        # Last rep gets the leftover words (best-effort).
        set out [lrange $raw 0 [expr {$nrep - 2}]]
        lappend out [join [lrange $raw [expr {$nrep - 1}] end]]
        return $out
    }
    while {[llength $raw] < $nrep} {
        lappend raw {}
    }
    return $raw
}

proc _repSplitColors {raw nrep} {
    if {[llength $raw] == $nrep} {
        return $raw
    }
    set out {}
    set i 0
    set n [llength $raw]
    while {$i < $n && [llength $out] < $nrep} {
        set tok [lindex $raw $i]
        if {[string equal -nocase $tok ColorID] && ($i + 1) < $n} {
            lappend out "ColorID [lindex $raw [expr {$i + 1}]]"
            incr i 2
        } else {
            lappend out $tok
            incr i
        }
    }
    while {[llength $out] < $nrep} {
        lappend out {}
    }
    return [lrange $out 0 [expr {$nrep - 1}]]
}

proc _repStyleName {styleText} {
    return [lindex [string trim $styleText] 0]
}

proc _repMatches {molid index sel style color} {
    set info [_repInfo $molid]
    if {$index < 0 || $index >= [llength $info]} {
        return 0
    }
    lassign [lindex $info $index] _ curRep curColor curSel
    set curSel [string trim $curSel]
    if {$sel ne ""} {
        set wantSel [string trim $sel]
        if {$curSel eq ""} {
            # Empty VMD selection string means "all"
            set curSel all
        }
        if {$curSel ne $wantSel && ![_repSameSelection $molid $curSel $wantSel]} {
            return 0
        }
    }
    if {$style ne ""} {
        set want [_repStyle $style]
        set have [_repStyleName $curRep]
        if {$have eq ""} {
            return 0
        }
        if {![string equal -nocase $want $have] \
                && ![string match -nocase "${want}*" [string trim $curRep]]} {
            return 0
        }
    }
    if {$color ne ""} {
        set wantColor [join [_repColor $color]]
        if {![string equal -nocase [string trim $curColor] $wantColor]} {
            return 0
        }
    }
    return 1
}

proc _repSameSelection {molid selA selB} {
    if {$selA eq ""} { set selA all }
    if {$selB eq ""} { set selB all }
    if {[catch {atomselect $molid $selA} aSel]} {
        return 0
    }
    if {[catch {atomselect $molid $selB} bSel]} {
        $aSel delete
        return 0
    }
    set aIdx [lsort -integer -unique [$aSel get index]]
    set bIdx [lsort -integer -unique [$bSel get index]]
    $aSel delete
    $bSel delete
    return [expr {$aIdx eq $bIdx}]
}

proc _repDelete {argv} {
    array set opt [_repArgs $argv {sel style color mol all rep empty} {
        sel {}
        style {}
        color {}
        mol all
        all 0
        rep {}
        empty 0
    }]
    if {[info exists opt(_help)]} { return }
    if {$opt(sel) eq "" && $opt(style) eq "" && $opt(rep) eq "" \
            && !$opt(all) && !$opt(empty)} {
        error "Rep delete: give -sel, -style, -rep, -empty 1, or -all 1. Type: Rep help"
    }
    if {$opt(rep) ne "" && ![string is integer -strict $opt(rep)]} {
        error "Rep delete: -rep must be an integer index"
    }
    set mols [_repMolList $opt(mol)]
    set removed 0
    set failed 0
    foreach molid $mols {
        set nrep 0
        if {[catch {set nrep [molinfo $molid get numreps]}]} {
            incr failed
            continue
        }
        for {set i [expr {$nrep - 1}]} {$i >= 0} {incr i -1} {
            set hit 0
            if {$opt(all)} {
                set hit 1
            } elseif {$opt(rep) ne ""} {
                set hit [expr {$i == int($opt(rep))}]
            } elseif {$opt(empty)} {
                set info [_repInfo $molid]
                if {$i < [llength $info]} {
                    lassign [lindex $info $i] _ style _color sel
                    set hit [expr {$style eq "" || $sel eq ""}]
                }
            } else {
                if {[catch {set hit [_repMatches $molid $i $opt(sel) $opt(style) $opt(color)]}]} {
                    set hit 0
                }
            }
            if {$hit} {
                if {[_repDelOne $molid $i]} {
                    incr removed
                } else {
                    # Ghost rep slot: hide it so it disappears from the display.
                    catch {mol showrep $molid $i off}
                    incr failed
                }
            }
        }
    }
    puts "Rep: deleted $removed representation(s)"
    if {$failed} {
        puts "Rep: $failed delete(s) failed or were hidden only (VMD rep out of range)."
        puts "Rep: for blank second rows try:  Rep delete -empty 1 -mol all"
        puts "Rep: or hide them with:         Rep hide -rep 1 -mol all"
    }
    if {$removed == 0 && !$opt(all) && !$failed} {
        puts "Rep: no match found. Inspect with: Rep list -mol $opt(mol)"
        puts "Rep: your list shows empty style/sel for rep 1, so try:"
        puts "  Rep delete -empty 1 -mol all"
        puts "  Rep delete -rep 1 -mol all"
        puts "  Rep hide -rep 1 -mol all"
    }
}

proc _repList {argv} {
    array set opt [_repArgs $argv {mol} {mol all}]
    if {[info exists opt(_help)]} { return }
    set mols [_repMolList $opt(mol)]
    if {[llength $mols] == 0} {
        puts "Rep: no molecules loaded"
        return
    }
    foreach molid $mols {
        set name "?"
        catch {set name [molinfo $molid get name]}
        set rows [_repInfo $molid]
        puts "Rep: molecule $molid  $name  ([llength $rows] rep(s))"
        foreach row $rows {
            lassign $row i style color sel
            if {$style eq ""} { set style "(empty)" }
            if {$color eq ""} { set color "(empty)" }
            if {$sel eq ""} { set sel "(empty/all)" }
            puts [format "  rep %-3d  style=%-28s color=%-12s sel=%s" \
                $i $style $color $sel]
        }
    }
}

proc _repShowHide {argv state} {
    array set opt [_repArgs $argv {mol rep} {mol all rep {}}]
    if {[info exists opt(_help)]} { return }
    if {$opt(rep) ne "" && ![string is integer -strict $opt(rep)]} {
        error "Rep: -rep must be an integer index"
    }
    set mols [_repMolList $opt(mol)]
    set n 0
    foreach molid $mols {
        set nrep 0
        if {[catch {set nrep [molinfo $molid get numreps]}]} {
            continue
        }
        for {set i 0} {$i < $nrep} {incr i} {
            if {$opt(rep) ne "" && $i != int($opt(rep))} {
                continue
            }
            if {[catch {mol showrep $molid $i $state}]} {
                continue
            }
            incr n
        }
    }
    puts "Rep: representations $state ($n rep slot(s))"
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

proc _molDisplay {argv} {
    if {[llength $argv] == 0} {
        error "Mol d: use on|off. Type: Mol help"
    }
    set state [_molBool [lindex $argv 0]]
    set rest [lrange $argv 1 end]
    array set opt [_repArgs $rest {mol} {mol all}]
    set mols [_repMolList $opt(mol)]
    foreach molid $mols {
        molinfo $molid set drawn $state
    }
    puts "Mol: display [_molStateLabel $state] for [llength $mols] molecule(s)"
}

proc _molActive {argv} {
    if {[llength $argv] == 0} {
        error "Mol a: use on|off. Type: Mol help"
    }
    set state [_molBool [lindex $argv 0]]
    set rest [lrange $argv 1 end]
    array set opt [_repArgs $rest {mol} {mol all}]
    set mols [_repMolList $opt(mol)]
    foreach molid $mols {
        molinfo $molid set active $state
    }
    puts "Mol: active [_molStateLabel $state] for [llength $mols] molecule(s)"
}

proc _molFixed {argv} {
    if {[llength $argv] == 0} {
        error "Mol f: use on|off. Type: Mol help"
    }
    set state [_molBool [lindex $argv 0]]
    set rest [lrange $argv 1 end]
    array set opt [_repArgs $rest {mol} {mol all}]
    set mols [_repMolList $opt(mol)]
    foreach molid $mols {
        molinfo $molid set fixed $state
    }
    puts "Mol: fixed [_molStateLabel $state] for [llength $mols] molecule(s)"
}

proc _molTop {argv} {
    array set opt [_repArgs $argv {mol} {mol top}]
    if {[info exists opt(_help)]} { return }
    set mols [_repMolList $opt(mol)]
    if {[llength $mols] != 1} {
        error "Mol t: set one molecule at a time, e.g. Mol t -mol 2"
    }
    set molid [lindex $mols 0]
    mol top $molid
    puts "Mol: top molecule is $molid"
}

proc _molStatus {argv} {
    array set opt [_repArgs $argv {mol} {mol all}]
    if {[info exists opt(_help)]} { return }
    set mols [_repMolList $opt(mol)]
    if {[llength $mols] == 0} {
        puts "Mol: no molecules loaded"
        return
    }
    set top [molinfo top]
    puts "Mol status  (T top, A active, D displayed, F fixed)"
    foreach molid $mols {
        set t [expr {$molid == $top ? "T" : "-"}]
        set a [expr {[molinfo $molid get active] ? "A" : "-"}]
        set d [expr {[molinfo $molid get drawn] ? "D" : "-"}]
        set f [expr {[molinfo $molid get fixed] ? "F" : "-"}]
        set name [molinfo $molid get name]
        puts [format "  mol %-4s  %s%s%s%s  %s" $molid $t $a $d $f $name]
    }
}

proc _molPlay {argv} {
    if {[llength $argv] == 0 || [lindex $argv 0] in {help -h --help}} {
        _molPlayHelp
        return
    }
    set cmd [lindex $argv 0]
    set rest [lrange $argv 1 end]
    switch -exact -- $cmd {
        on {
            _molPlayStart $rest
        }
        off -
        stop {
            _molPlayCancel
            puts "Mol play: off"
        }
        default {
            puts "Mol play: unknown command '$cmd'. Use: Mol play on|off"
        }
    }
}

proc _molPlayHelp {} {
    puts {
Mol play — show one molecule at a time. All others are off.

  Mol play on [-dwell <ms>] [-frames 0|1] [-framems <ms>] [-mol all|<id>|<list>]
  Mol play off

-dwell   milliseconds to hold a still molecule (default 800)
-frames  1 = step through trajectory frames before the next molecule
-framems milliseconds between frames (default 120)
-mol     all (default), one id, or a list such as {0 2 5}
}
}

proc _molPlayArgs {argv} {
    array set opt {
        dwell 800
        frames 0
        framems 120
        mol all
    }
    set n [llength $argv]
    for {set i 0} {$i < $n} {incr i} {
        set tok [lindex $argv $i]
        if {![string match -* $tok]} {
            error "Mol play: unexpected '$tok'. Type: Mol help"
        }
        set name [string range $tok 1 end]
        if {$name in {h help -help}} {
            _molPlayHelp
            set opt(_help) 1
            return [array get opt]
        }
        if {$name ni {dwell frames framems mol}} {
            error "Mol play: unknown option -$name"
        }
        incr i
        if {$i >= $n} {
            error "Mol play: -$name needs a value"
        }
        set opt($name) [lindex $argv $i]
    }
    return [array get opt]
}

proc _molPlayMolList {mol} {
    if {$mol eq "all"} {
        return [molinfo list]
    }
    if {[llength $mol] > 1} {
        return $mol
    }
    if {[catch {molinfo $mol get id}]} {
        error "Mol play: no molecule $mol"
    }
    return [list $mol]
}

proc _molPlayCancel {} {
    set ::_molPlayStop 1
    after cancel _molPlayNextMol
    after cancel _molPlayNextFrame
}

proc _molPlayStart {argv} {
    _molPlayCancel
    array set opt [_molPlayArgs $argv]
    if {[info exists opt(_help)]} { return }
    set mols [_molPlayMolList $opt(mol)]
    if {[llength $mols] == 0} {
        puts "Mol play: no molecules loaded"
        return
    }
    set ::_molPlayStop 0
    set ::_molPlayMols $mols
    set ::_molPlayIndex 0
    set ::_molPlayDwell $opt(dwell)
    set ::_molPlayFrames $opt(frames)
    set ::_molPlayFrameMs $opt(framems)
    foreach molid [molinfo list] {
        mol off $molid
    }
    puts "Mol play: [llength $mols] molecule(s), one at a time"
    _molPlayNextMol
}

proc _molPlayNextMol {} {
    if {$::_molPlayStop} { return }
    if {$::_molPlayIndex >= [llength $::_molPlayMols]} {
        puts "Mol play: done"
        return
    }
    foreach molid $::_molPlayMols {
        mol off $molid
    }
    set molid [lindex $::_molPlayMols $::_molPlayIndex]
    incr ::_molPlayIndex
    mol on $molid
    mol top $molid
    set name [molinfo $molid get name]
    set nframes [molinfo $molid get numframes]
    puts "Mol play: molecule $molid  $name  ($nframes frame(s))"
    if {$::_molPlayFrames && $nframes > 1} {
        set ::_molPlayFrame 0
        set ::_molPlayFrameCount $nframes
        set ::_molPlayFrameMol $molid
        animate goto 0
        after $::_molPlayFrameMs _molPlayNextFrame
    } else {
        after $::_molPlayDwell _molPlayNextMol
    }
}

proc _molPlayNextFrame {} {
    if {$::_molPlayStop} { return }
    incr ::_molPlayFrame
    if {$::_molPlayFrame >= $::_molPlayFrameCount} {
        after $::_molPlayDwell _molPlayNextMol
        return
    }
    animate goto $::_molPlayFrame
    after $::_molPlayFrameMs _molPlayNextFrame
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
