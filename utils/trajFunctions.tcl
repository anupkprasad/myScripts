# trajFunctions.tcl — save, wrap, or update secondary structure in VMD (utils/)
# Alignment is utils/align.tcl (Align).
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
        align {
            puts "Traj align has moved. Type: Align help"
        }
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
Traj — save, wrap, or update secondary structure

Alignment is a separate command. Type: Align help

Usage:
  Traj <command> [options]
  Traj help

Commands:
  save    Write a frame range as PDB files, or as one DCD / XTC / TRR
  wrap    Put each frame back in the box (PBC visualization)
  ss      Update protein secondary structure as the frame changes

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
    ::myscripts::Register Traj "Save frames, wrap a trajectory, or update secondary structure"
}
