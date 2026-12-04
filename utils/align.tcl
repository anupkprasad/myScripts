# align.tcl — fit a trajectory in VMD (utils/)
#
# Public entry: Align
#   Align help
#   Align frame
#   Align average -sel "protein and name CA"
#   Align mol -mol 1 -refmol 0
#
# Same job as utils/align.py (MDAnalysis).
# Autoloaded from ~/myScripts/utils via src/md/vmd_autoload.tcl

proc Align {args} {
    if {[llength $args] == 0 || [lindex $args 0] in {help -h --help}} {
        _alignHelp
        return
    }
    set cmd [lindex $args 0]
    set rest [lrange $args 1 end]
    switch -exact -- $cmd {
        frame   { _alignRun frame $rest }
        average { _alignRun average $rest }
        mol     { _alignRun mol $rest }
        default {
            if {[string match -* $cmd]} {
                _alignRun "" $args
            } else {
                puts "Align: unknown command '$cmd'. Type: Align help"
            }
        }
    }
}

proc _alignHelp {} {
    puts {
Align — fit a trajectory onto a frame, an average, or another molecule

The fit uses -sel. The whole molecule is moved.
Typing Align alone prints this help and does not move anything.

  Align frame   [-sel <text>] [-frame <n>] [-mol top|id]
  Align average [-sel <text>] [-frame <n>] [-mol top|id]
  Align mol     -refmol <id|top> [-mol top|id] [-sel <text>] [-refsel <text>]
                [-ref frame|average] [-frame <n>] [-mode each|once]
  Align help

-sel     atoms used for the fit (default: protein)
-frame   reference frame (default: 0, the first frame)
-refmol  the molecule that stays in place
-refsel  atoms on -refmol (default: the same text as -sel)
-ref     frame or average, used with Align mol (default: frame)
-mode    each = every frame fitted to the reference (default)
         once = place frame 0 on the reference, then fit later frames
         onto that placed frame. Two molecules only.
-mol     molecule to move (default: top)

Options can also be given without the word frame, average, or mol:
  Align -frame 50 -sel "protein and name CA"

Examples:
  Align frame
  Align frame -frame 50
  Align average -sel "protein and name CA"
  Align mol -mol 1 -refmol 0
  Align mol -mol 1 -refmol 0 -sel "protein and name CA" -mode once
}
}

proc _alignArgs {argv allowed defaults} {
    array set opt $defaults
    set n [llength $argv]
    for {set i 0} {$i < $n} {incr i} {
        set tok [lindex $argv $i]
        if {![string match -* $tok]} {
            error "Align: unexpected '$tok'. Type: Align help"
        }
        set name [string range $tok 1 end]
        if {$name in {h help -help}} {
            _alignHelp
            set opt(_help) 1
            return [array get opt]
        }
        if {[lsearch -exact $allowed $name] < 0} {
            error "Align: unknown option -$name"
        }
        incr i
        if {$i >= $n} {
            error "Align: -$name needs a value"
        }
        set opt($name) [lindex $argv $i]
    }
    return [array get opt]
}

proc _alignMol {mol} {
    if {$mol eq "top"} {
        if {[molinfo num] < 1} {
            error "Align: no molecule is loaded"
        }
        return [molinfo top]
    }
    if {![string is integer -strict $mol]} {
        error "Align: -mol must be top or a molecule id, not '$mol'"
    }
    if {[lsearch -exact [molinfo list] $mol] < 0} {
        error "Align: molecule $mol is not open"
    }
    return $mol
}

proc _alignFitCheck {fit refSel} {
    set nFit [$fit num]
    set nRef [$refSel num]
    if {$nFit == 0 || $nRef == 0} {
        error "Align: the selection is empty. Check -sel (and -refsel)."
    }
    if {$nFit != $nRef} {
        error "Align: fit selection has $nFit atoms and the reference has $nRef. Use the same atoms on both, for example \"protein and name CA\"."
    }
}

proc _alignFitFrames {mol seltext refSel} {
    set fit [atomselect $mol $seltext]
    set moved [atomselect $mol all]
    if {[catch {_alignFitCheck $fit $refSel} err]} {
        $fit delete
        $moved delete
        error $err
    }
    set n [molinfo $mol get numframes]
    for {set i 0} {$i < $n} {incr i} {
        $fit frame $i
        $moved frame $i
        if {[catch {set matrix [measure fit $fit $refSel]} err]} {
            $fit delete
            $moved delete
            error "Align: fit failed ($err). The selections must be the same atoms in the same order. Try -sel \"protein and name CA\"."
        }
        $moved move $matrix
    }
    $fit delete
    $moved delete
    return $n
}

proc _alignAverageCoords {mol seltext frame} {
    set n [molinfo $mol get numframes]
    set last [expr {$n - 1}]
    if {$frame < 0 || $frame > $last} {
        error "Align: -frame $frame is outside 0-$last"
    }
    set ref [atomselect $mol $seltext frame $frame]
    if {[catch {_alignFitFrames $mol $seltext $ref} err]} {
        $ref delete
        error $err
    }
    $ref delete
    set fit [atomselect $mol $seltext]
    if {[$fit num] == 0} {
        $fit delete
        error "Align: the selection is empty. Check -sel (and -refsel)."
    }
    set average [measure avpos $fit]
    $fit delete
    return $average
}

# Store coordinates on a new last frame. VMD deletes every atom selection
# when a molecule is created, so the average stays inside this trajectory.
proc _alignHoldCoords {mol seltext coords} {
    set n [molinfo $mol get numframes]
    set probe [atomselect $mol "index 0" frame 0]
    set firstMark [$probe get {x y z}]
    $probe frame [expr {$n - 1}]
    set lastMark [$probe get {x y z}]
    $probe delete

    animate dup frame 0 $mol
    set nNow [molinfo $mol get numframes]
    set refIndex $n
    if {$nNow != $n + 1} {
        error "Align: could not store the average structure"
    }
    set probe [atomselect $mol "index 0" frame 0]
    set firstNow [$probe get {x y z}]
    $probe frame [expr {$n - 1}]
    set lastNow [$probe get {x y z}]
    $probe frame $refIndex
    set dupMark [$probe get {x y z}]
    $probe delete
    if {$firstNow ne $firstMark || $lastNow ne $lastMark || $dupMark ne $firstMark} {
        catch {animate delete beg $refIndex end $refIndex $mol}
        error "Align: could not store the average structure without changing the trajectory"
    }
    set held [atomselect $mol $seltext frame $refIndex]
    set nHeld [$held num]
    if {$nHeld != [llength $coords]} {
        $held delete
        animate delete beg $refIndex end $refIndex $mol
        error "Align: the average has [llength $coords] atoms and the reference frame has $nHeld"
    }
    $held set {x y z} $coords
    $held delete
    return $refIndex
}

proc _alignDropFrame {mol index} {
    animate delete beg $index end $index $mol
}

proc _alignFitFrameList {mol seltext refSel frames} {
    set fit [atomselect $mol $seltext]
    set moved [atomselect $mol all]
    if {[catch {_alignFitCheck $fit $refSel} err]} {
        $fit delete
        $moved delete
        error $err
    }
    foreach i $frames {
        $fit frame $i
        $moved frame $i
        if {[catch {set matrix [measure fit $fit $refSel]} err]} {
            $fit delete
            $moved delete
            error "Align: fit failed ($err). The selections must be the same atoms in the same order. Try -sel \"protein and name CA\"."
        }
        $moved move $matrix
    }
    $fit delete
    $moved delete
    return [llength $frames]
}

proc _alignRun {kind argv} {
    array set opt [_alignArgs $argv {mol sel ref frame refmol refsel mode} {
        mol top
        sel protein
        ref {}
        frame 0
        refmol {}
        refsel {}
        mode each
    }]
    if {[info exists opt(_help)]} { return }
    if {$kind ne "" && $kind ne "mol"} {
        set opt(ref) $kind
    }
    if {$opt(ref) eq ""} {
        set opt(ref) frame
    }
    if {$opt(ref) ni {frame average}} {
        error "Align: -ref must be frame or average"
    }
    if {$opt(mode) ni {each once}} {
        error "Align: -mode must be each or once"
    }
    if {![string is integer -strict $opt(frame)] || $opt(frame) < 0} {
        error "Align: -frame must be a frame index >= 0"
    }
    if {$kind eq "mol" && $opt(refmol) eq ""} {
        error "Align mol: -refmol is required. Type: Align help"
    }
    set mol [_alignMol $opt(mol)]
    set seltext $opt(sel)
    if {$opt(refsel) eq ""} {
        set refseltext $seltext
    } else {
        set refseltext $opt(refsel)
    }

    if {$opt(refmol) eq ""} {
        if {$opt(mode) eq "once"} {
            error "Align: -mode once needs -refmol. On one molecule use Align frame or Align average."
        }
        set last [expr {[molinfo $mol get numframes] - 1}]
        if {$opt(frame) > $last} {
            error "Align: -frame $opt(frame) is outside 0-$last"
        }
        if {$opt(ref) eq "frame"} {
            set ref [atomselect $mol $seltext frame $opt(frame)]
            set n [_alignFitFrames $mol $seltext $ref]
            $ref delete
            puts "Align: mol $mol fitted to frame $opt(frame) ($n frames, \"$seltext\")"
            return
        }
        set coords [_alignAverageCoords $mol $seltext $opt(frame)]
        set refIndex [_alignHoldCoords $mol $seltext $coords]
        set frames {}
        for {set i 0} {$i < $refIndex} {incr i} { lappend frames $i }
        set ref [atomselect $mol $seltext frame $refIndex]
        if {[catch {set n [_alignFitFrameList $mol $seltext $ref $frames]} err]} {
            catch {$ref delete}
            _alignDropFrame $mol $refIndex
            error $err
        }
        $ref delete
        _alignDropFrame $mol $refIndex
        puts "Align: mol $mol fitted to its average structure ($n frames, \"$seltext\")"
        return
    }

    set refmol [_alignMol $opt(refmol)]
    set refIndex -1
    if {$opt(ref) eq "average"} {
        set coords [_alignAverageCoords $refmol $refseltext $opt(frame)]
        set refIndex [_alignHoldCoords $refmol $refseltext $coords]
        set ref [atomselect $refmol $refseltext frame $refIndex]
        set refLabel "the average of mol $refmol"
    } else {
        set last [expr {[molinfo $refmol get numframes] - 1}]
        if {$opt(frame) > $last} {
            error "Align: -frame $opt(frame) is outside 0-$last on molecule $refmol"
        }
        set ref [atomselect $refmol $refseltext frame $opt(frame)]
        set refLabel "frame $opt(frame) of mol $refmol"
    }

    if {[catch {
        if {$opt(mode) eq "each"} {
            set n [_alignFitFrames $mol $seltext $ref]
        } else {
            set fit0 [atomselect $mol $seltext frame 0]
            set moved0 [atomselect $mol all frame 0]
            if {[catch {_alignFitCheck $fit0 $ref} err]} {
                $fit0 delete
                $moved0 delete
                error $err
            }
            if {[catch {set matrix [measure fit $fit0 $ref]} err]} {
                $fit0 delete
                $moved0 delete
                error "Align: fit failed ($err). Try -sel \"protein and name CA\"."
            }
            $moved0 move $matrix
            $moved0 delete
            set n [molinfo $mol get numframes]
            for {set i 1} {$i < $n} {incr i} {
                set fit [atomselect $mol $seltext frame $i]
                set moved [atomselect $mol all frame $i]
                if {[catch {set matrix [measure fit $fit $fit0]} err]} {
                    $fit delete
                    $moved delete
                    $fit0 delete
                    error "Align: fit failed on frame $i ($err)."
                }
                $moved move $matrix
                $fit delete
                $moved delete
            }
            $fit0 delete
        }
    } err]} {
        catch {$ref delete}
        if {$refIndex >= 0} { catch {_alignDropFrame $refmol $refIndex} }
        error $err
    }
    $ref delete
    if {$refIndex >= 0} { _alignDropFrame $refmol $refIndex }
    puts "Align: mol $mol fitted to $refLabel ($n frames, -mode $opt(mode), \"$seltext\")"
}

puts "Align loaded. Type: Align help"
if {[llength [info commands ::myscripts::Register]]} {
    ::myscripts::Register Align "Fit a trajectory to a frame, an average, or another molecule"
}
