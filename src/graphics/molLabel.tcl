# Atom labels and a trajectory time label.
#
#   Label help
#   Label atom -sel "resid 10 and name CA" -text "K10"
#   Label time -on 1 -ns 1
#   Label clear

proc Label {args} {
    if {[llength $args] == 0 || [lindex $args 0] in {help -h --help}} {
        _labelHelp
        return
    }
    set cmd [lindex $args 0]
    set rest [lrange $args 1 end]
    switch -exact -- $cmd {
        atom  { _labelAtom $rest }
        time  { _labelTime $rest }
        clear { _labelClear }
        default {
            puts "Label: unknown command '$cmd'. Type: Label help"
        }
    }
}

proc _labelHelp {} {
    puts {
Label — draw atom text, or a time label that follows the frame

  Label atom -sel <one atom> -text <string> [-color red] [-size 3] [-mol top|id]
  Label time -on 0|1 [-ns 1] [-offset 0] [-color red] [-size 0.7]
  Label clear
  Label help

Label time clears drawings at each new frame, then redraws the time and any
atom labels stored by Label atom.

Examples:
  Label atom -sel "resid 42 and name CA" -text "D42"
  Label time -on 1 -ns 0.1
  Label time -on 0
  Label clear
}
}

proc _labelArgs {argv allowed defaults} {
    array set opt $defaults
    set n [llength $argv]
    for {set i 0} {$i < $n} {incr i} {
        set tok [lindex $argv $i]
        if {![string match -* $tok]} {
            error "Label: unexpected '$tok'. Type: Label help"
        }
        set name [string range $tok 1 end]
        if {$name in {h help -help}} {
            _labelHelp
            set opt(_help) 1
            return [array get opt]
        }
        if {[lsearch -exact $allowed $name] < 0} {
            error "Label: unknown option -$name"
        }
        incr i
        if {$i >= $n} {
            error "Label: -$name needs a value"
        }
        set opt($name) [lindex $argv $i]
    }
    return [array get opt]
}

proc _labelRedraw {} {
    draw delete all
    if {[info exists ::_labelShowTime] && $::_labelShowTime} {
        set molid [molinfo top]
        if {$molid >= 0} {
            global vmd_frame
            set frame 0
            if {[info exists vmd_frame($molid)]} {
                set frame $vmd_frame($molid)
            }
            set time [expr {$frame * $::_labelNs + $::_labelOffset}]
            draw color $::_labelColor
            draw text {0 0 0} [format "Time = %g ns" $time] size $::_labelSize
        }
    }
    if {[info exists ::_labelAtoms]} {
        foreach item $::_labelAtoms {
            lassign $item x y z text color size
            draw color $color
            draw text [list $x $y $z] $text size $size
        }
    }
}

proc _labelOnFrame {name element op} {
    _labelRedraw
}

proc _labelAtom {argv} {
    array set opt [_labelArgs $argv {sel text color size mol} {
        sel {}
        text {}
        color red
        size 3
        mol top
    }]
    if {[info exists opt(_help)]} { return }
    if {$opt(sel) eq "" || $opt(text) eq ""} {
        error "Label atom: -sel and -text are required"
    }
    if {$opt(mol) eq "top"} {
        set molid [molinfo top]
    } else {
        set molid $opt(mol)
    }
    if {$molid < 0} {
        error "Label atom: no molecule"
    }
    set sel [atomselect $molid $opt(sel)]
    if {[$sel num] != 1} {
        set n [$sel num]
        $sel delete
        error "Label atom: -sel must match one atom, matched $n"
    }
    lassign [$sel get {x y z}] coord
    $sel delete
    lassign $coord x y z
    if {![info exists ::_labelAtoms]} {
        set ::_labelAtoms {}
    }
    lappend ::_labelAtoms [list $x $y $z $opt(text) $opt(color) $opt(size)]
    draw color $opt(color)
    draw text [list $x $y $z] $opt(text) size $opt(size)
    puts "Label: $opt(text) at $x $y $z"
}

proc _labelTime {argv} {
    array set opt [_labelArgs $argv {on ns offset color size} {
        on 1
        ns 1
        offset 0
        color red
        size 0.7
    }]
    if {[info exists opt(_help)]} { return }
    set ::_labelNs $opt(ns)
    set ::_labelOffset $opt(offset)
    set ::_labelColor $opt(color)
    set ::_labelSize $opt(size)
    set molid [molinfo top]
    if {$molid < 0} {
        error "Label time: no molecule"
    }
    global vmd_frame
    set ::_labelShowTime [expr {$opt(on) ? 1 : 0}]
    catch {trace vdelete vmd_frame($molid) w _labelOnFrame}
    if {$::_labelShowTime} {
        trace variable vmd_frame($molid) w _labelOnFrame
        _labelRedraw
        puts "Label: time on for molecule $molid ($opt(ns) ns/frame)"
    } else {
        _labelRedraw
        puts "Label: time off"
    }
}

proc _labelClear {} {
    set molid [molinfo top]
    if {$molid >= 0} {
        global vmd_frame
        catch {trace vdelete vmd_frame($molid) w _labelOnFrame}
    }
    set ::_labelShowTime 0
    set ::_labelAtoms {}
    draw delete all
    puts "Label: cleared"
}

puts "Label loaded. Type: Label help"
if {[llength [info commands ::myscripts::Register]]} {
    ::myscripts::Register Label "Atom labels and a time label that follows the frame"
}
