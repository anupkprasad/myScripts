# trajFunctions.tcl — edit a trajectory already loaded in VMD (utils/)
#
# Public entry: Traj
#   Traj help
#
# Autoloaded from ~/myScripts/utils via src/md/vmd_autoload.tcl

proc Traj {args} {
    if {[llength $args] == 0} {
        _trajHelp
        return
    }
    set cmd [lindex $args 0]
    set rest [lrange $args 1 end]
    if {$cmd in {help --help -help -h}} {
        _trajHelp
        return
    }
    switch -exact -- $cmd {
        align { _trajAlign $rest }
        save  { _trajSave $rest }
        wrap  { _trajWrap $rest }
        ss    { _trajSs $rest }
        default {
            puts "Traj: unknown command '$cmd'"
            _trajHelp
        }
    }
}

proc _trajHelp {} {
    puts {
Traj — align, save, wrap, or update secondary structure

Usage:
  Traj <command> [options]
  Traj help

Commands:
  align   Fit a trajectory onto a frame, an average structure, or another molecule
  save    Write a frame range as PDB files, or as one DCD / XTC / TRR
  wrap    Put each frame back in the box (PBC visualization)
  ss      Update protein secondary structure as the frame changes

align options:
  -mol <id|top>     molecule to move (default: top)
  -sel <text>       atoms used for the fit (default: protein).
                    The whole molecule is moved.
  -ref frame|average
                    frame = one frame (default). average = mean structure.
  -frame <n>        reference frame (default: 0, the first frame)
  -refmol <id|top>  fit -mol onto this other molecule
  -refsel <text>    atoms on -refmol (default: the same text as -sel)
  -mode each|once   each = every frame fitted to the reference (default)
                    once = place frame 0 on the reference, then fit later
                    frames onto that placed frame. Two molecules only.

save options:
  -fmt pdb|dcd|xtc|trr
  -mol <id|top>     default: top
  -sel <text>       atoms to write (default: all)
  -beg <n>          first frame (default: 0)
  -end <n>          last frame, inclusive. -1 = last frame (default: -1)
  -skip <n>         keep every n-th frame (default: 1)
  -out <name>       PDB prefix, or the trajectory file name

wrap options:
  -mol <id|top>     default: top
  -sel <text>       atoms to center on (default: protein)
  -center com|bb    default: com
  -compound fragment|residue|chain
                    default: fragment

ss options:
  -mol <id|top>     default: top
  -on 1|0           1 = update structure with the frame (default)
  -fill 1|0         1 = walk every frame now and store the structure

Examples:
  Traj align
  Traj align -frame 50
  Traj align -ref average -sel "protein and name CA"
  Traj align -mol 1 -refmol 0
  Traj align -mol 1 -refmol 0 -sel "protein and name CA" -mode once
  Traj save -fmt pdb -beg 0 -end 10 -sel protein -out frame
  Traj save -fmt dcd -out traj.dcd
  Traj save -fmt xtc -skip 10 -out traj.xtc
  Traj wrap
  Traj ss
  Traj ss -fill 1
  Traj ss -on 0
}
}

proc _trajArgs {argv allowed defaults} {
    array set opt $defaults
    set n [llength $argv]
    for {set i 0} {$i < $n} {incr i} {
        set tok [lindex $argv $i]
        if {![string match -* $tok]} {
            error "Traj: unexpected '$tok'. Type: Traj help"
        }
        set name [string range $tok 1 end]
        if {$name in {h help -help}} {
            _trajHelp
            set opt(_help) 1
            return [array get opt]
        }
        if {[lsearch -exact $allowed $name] < 0} {
            error "Traj: unknown option -$name"
        }
        incr i
        if {$i >= $n} {
            error "Traj: -$name needs a value"
        }
        set opt($name) [lindex $argv $i]
    }
    return [array get opt]
}

proc _trajMol {mol} {
    if {$mol eq "top"} {
        if {[molinfo num] < 1} {
            error "Traj: no molecule is loaded"
        }
        return [molinfo top]
    }
    if {![string is integer -strict $mol]} {
        error "Traj: -mol must be top or a molecule id, not '$mol'"
    }
    if {[lsearch -exact [molinfo list] $mol] < 0} {
        error "Traj: molecule $mol is not open"
    }
    return $mol
}

proc _trajFrames {mol beg end skip} {
    set n [molinfo $mol get numframes]
    if {$n < 1} {
        error "Traj: molecule $mol has no frames"
    }
    if {![string is integer -strict $beg] || $beg < 0} {
        error "Traj: -beg must be a frame index >= 0"
    }
    if {![string is integer -strict $end]} {
        error "Traj: -end must be a frame index, or -1 for the last frame"
    }
    if {$end == -1} {
        set end [expr {$n - 1}]
    }
    if {![string is integer -strict $skip] || $skip < 1} {
        error "Traj: -skip must be an integer >= 1"
    }
    set last [expr {$n - 1}]
    if {$beg > $end || $end > $last} {
        error "Traj: frame range $beg-$end is outside 0-$last"
    }
    set frames {}
    for {set i $beg} {$i <= $end} {incr i $skip} {
        lappend frames $i
    }
    return $frames
}

proc _trajFitCheck {fit refSel} {
    set nFit [$fit num]
    set nRef [$refSel num]
    if {$nFit == 0 || $nRef == 0} {
        error "Traj align: the selection is empty. Check -sel (and -refsel)."
    }
    if {$nFit != $nRef} {
        error "Traj align: fit selection has $nFit atoms and the reference has $nRef. Use the same atoms on both, for example \"protein and name CA\"."
    }
}

proc _trajFitFrames {mol seltext refSel} {
    set fit [atomselect $mol $seltext]
    set moved [atomselect $mol all]
    if {[catch {_trajFitCheck $fit $refSel} err]} {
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
            error "Traj align: fit failed ($err). The selections must be the same atoms in the same order. Try -sel \"protein and name CA\"."
        }
        $moved move $matrix
    }
    $fit delete
    $moved delete
    return $n
}

proc _trajAverageRef {mol seltext frame} {
    set n [molinfo $mol get numframes]
    set last [expr {$n - 1}]
    if {$frame < 0 || $frame > $last} {
        error "Traj align: -frame $frame is outside 0-$last"
    }
    set ref [atomselect $mol $seltext frame $frame]
    if {[catch {_trajFitFrames $mol $seltext $ref} err]} {
        $ref delete
        error $err
    }
    $ref delete
    set fit [atomselect $mol $seltext]
    set average [measure avpos $fit]
    $fit frame 0
    set handle [file tempfile tmpPath]
    close $handle
    set pdbPath ${tmpPath}.pdb
    $fit writepdb $pdbPath
    $fit delete
    set prevTop [molinfo top]
    set refmol [mol new $pdbPath type pdb waitfor all]
    file delete -force $pdbPath $tmpPath
    mol off $refmol
    mol top $prevTop
    set refSel [atomselect $refmol all]
    $refSel set {x y z} $average
    return [list $refmol $refSel]
}

proc _trajAlign {argv} {
    array set opt [_trajArgs $argv {mol sel ref frame refmol refsel mode} {
        mol top
        sel protein
        ref frame
        frame 0
        refmol {}
        refsel {}
        mode each
    }]
    if {[info exists opt(_help)]} { return }
    if {$opt(ref) ni {frame average}} {
        error "Traj align: -ref must be frame or average"
    }
    if {$opt(mode) ni {each once}} {
        error "Traj align: -mode must be each or once"
    }
    if {![string is integer -strict $opt(frame)] || $opt(frame) < 0} {
        error "Traj align: -frame must be a frame index >= 0"
    }
    set mol [_trajMol $opt(mol)]
    set seltext $opt(sel)
    if {$opt(refsel) eq ""} {
        set refseltext $seltext
    } else {
        set refseltext $opt(refsel)
    }

    if {$opt(refmol) eq ""} {
        if {$opt(mode) eq "once"} {
            error "Traj align: -mode once needs -refmol. On one molecule use -ref frame or -ref average."
        }
        set last [expr {[molinfo $mol get numframes] - 1}]
        if {$opt(frame) > $last} {
            error "Traj align: -frame $opt(frame) is outside 0-$last"
        }
        if {$opt(ref) eq "frame"} {
            set ref [atomselect $mol $seltext frame $opt(frame)]
            set n [_trajFitFrames $mol $seltext $ref]
            $ref delete
            puts "Traj align: mol $mol fitted to frame $opt(frame) ($n frames, \"$seltext\")"
            return
        }
        set built [_trajAverageRef $mol $seltext $opt(frame)]
        set refmol [lindex $built 0]
        set ref [lindex $built 1]
        set n [_trajFitFrames $mol $seltext $ref]
        $ref delete
        mol delete $refmol
        puts "Traj align: mol $mol fitted to its average structure ($n frames, \"$seltext\")"
        return
    }

    set refmol [_trajMol $opt(refmol)]
    set refHolder ""
    if {$opt(ref) eq "average"} {
        set built [_trajAverageRef $refmol $refseltext $opt(frame)]
        set refHolder [lindex $built 0]
        set ref [lindex $built 1]
        set refLabel "the average of mol $refmol"
    } else {
        set last [expr {[molinfo $refmol get numframes] - 1}]
        if {$opt(frame) > $last} {
            error "Traj align: -frame $opt(frame) is outside 0-$last on molecule $refmol"
        }
        set ref [atomselect $refmol $refseltext frame $opt(frame)]
        set refLabel "frame $opt(frame) of mol $refmol"
    }

    if {[catch {
        if {$opt(mode) eq "each"} {
            set n [_trajFitFrames $mol $seltext $ref]
        } else {
            set fit0 [atomselect $mol $seltext frame 0]
            set moved0 [atomselect $mol all frame 0]
            if {[catch {_trajFitCheck $fit0 $ref} err]} {
                $fit0 delete
                $moved0 delete
                error $err
            }
            if {[catch {set matrix [measure fit $fit0 $ref]} err]} {
                $fit0 delete
                $moved0 delete
                error "Traj align: fit failed ($err). Try -sel \"protein and name CA\"."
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
                    error "Traj align: fit failed on frame $i ($err)."
                }
                $moved move $matrix
                $fit delete
                $moved delete
            }
            $fit0 delete
        }
    } err]} {
        catch {$ref delete}
        if {$refHolder ne ""} { catch {mol delete $refHolder} }
        error $err
    }
    $ref delete
    if {$refHolder ne ""} { mol delete $refHolder }
    puts "Traj align: mol $mol fitted to $refLabel ($n frames, -mode $opt(mode), \"$seltext\")"
}

proc _trajSave {argv} {
    array set opt [_trajArgs $argv {fmt mol sel beg end skip out} {
        fmt pdb
        mol top
        sel all
        beg 0
        end -1
        skip 1
        out {}
    }]
    if {[info exists opt(_help)]} { return }
    set fmt [string tolower $opt(fmt)]
    if {$fmt ni {pdb dcd xtc trr}} {
        error "Traj save: -fmt must be pdb, dcd, xtc, or trr"
    }
    set mol [_trajMol $opt(mol)]
    set frames [_trajFrames $mol $opt(beg) $opt(end) $opt(skip)]
    set atomSel [atomselect $mol $opt(sel)]
    if {[$atomSel num] == 0} {
        $atomSel delete
        error "Traj save: selection \"$opt(sel)\" is empty"
    }

    if {$fmt eq "pdb"} {
        set out $opt(out)
        if {$out eq ""} { set out frame }
        foreach frame $frames {
            $atomSel frame $frame
            if {[llength $frames] == 1 && [string match -nocase *.pdb $out]} {
                set path $out
            } else {
                set prefix $out
                if {[string match -nocase *.pdb $prefix]} {
                    set prefix [file rootname $prefix]
                }
                set path [format "%s_%04d.pdb" $prefix $frame]
            }
            $atomSel writepdb $path
        }
        $atomSel delete
        puts "Traj save: wrote [llength $frames] PDB file(s) for \"$opt(sel)\""
        return
    }

    set out $opt(out)
    if {$out eq ""} {
        set out traj.$fmt
    } elseif {![string match -nocase *.$fmt $out]} {
        append out .$fmt
    }
    set beg [lindex $frames 0]
    set end [lindex $frames end]
    animate write $fmt $out beg $beg end $end skip $opt(skip) waitfor all sel $atomSel $mol
    set topPath [file rootname $out]_frame0.pdb
    $atomSel frame $beg
    $atomSel writepdb $topPath
    $atomSel delete
    puts "Traj save: wrote $out and $topPath ([llength $frames] frames, \"$opt(sel)\")"
}

proc _trajWrap {argv} {
    array set opt [_trajArgs $argv {mol sel center compound} {
        mol top
        sel protein
        center com
        compound fragment
    }]
    if {[info exists opt(_help)]} { return }
    if {$opt(center) ni {com bb}} {
        error "Traj wrap: -center must be com or bb"
    }
    if {$opt(compound) ni {fragment residue chain}} {
        error "Traj wrap: -compound must be fragment, residue, or chain"
    }
    set mol [_trajMol $opt(mol)]
    if {[catch {package require pbctools} err]} {
        error "Traj wrap: pbctools is not available ($err)"
    }
    pbc wrap -molid $mol -center $opt(center) -centersel $opt(sel) \
        -compound $opt(compound) -all
    puts "Traj wrap: mol $mol centered on \"$opt(sel)\" ($opt(center), $opt(compound))"
}

proc _trajEnsureSs {} {
    if {[llength [info commands start_sscache]] > 0} { return }
    set path [file join $::myscripts::ANALYSIS sscache.tcl]
    if {![file exists $path]} {
        error "Traj ss: sscache.tcl was not found at $path"
    }
    source $path
}

proc _trajSs {argv} {
    array set opt [_trajArgs $argv {mol on fill} {
        mol top
        on 1
        fill 0
    }]
    if {[info exists opt(_help)]} { return }
    if {$opt(on) ni {0 1}} {
        error "Traj ss: -on must be 1 or 0"
    }
    if {$opt(fill) ni {0 1}} {
        error "Traj ss: -fill must be 1 or 0"
    }
    set mol [_trajMol $opt(mol)]
    _trajEnsureSs
    if {!$opt(on)} {
        stop_sscache $mol
        puts "Traj ss: off for mol $mol"
        return
    }
    start_sscache $mol
    if {$opt(fill)} {
        set frames [_trajFrames $mol 0 -1 1]
        set current [molinfo $mol get frame]
        foreach frame $frames {
            animate goto $frame
        }
        animate goto $current
        puts "Traj ss: cached [llength $frames] frames for mol $mol"
        return
    }
    puts "Traj ss: mol $mol updates secondary structure when the frame changes"
}

puts "Traj loaded. Type: Traj help"
if {[llength [info commands ::myscripts::Register]]} {
    ::myscripts::Register Traj "Align, save, wrap, or update secondary structure"
}
