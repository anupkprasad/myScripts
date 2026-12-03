# Show open molecules one at a time. Other molecules are turned off.
#
#   PlayMol help
#   PlayMol on
#   PlayMol on -dwell 800
#   PlayMol on -frames 1
#   PlayMol off

proc PlayMol {args} {
    if {[llength $args] == 0 || [lindex $args 0] in {help -h --help}} {
        _playHelp
        return
    }
    set cmd [lindex $args 0]
    set rest [lrange $args 1 end]
    switch -exact -- $cmd {
        on { _playStart $rest }
        off -
        stop {
            _playCancel
            puts "PlayMol: off"
        }
        default {
            puts "PlayMol: unknown command '$cmd'. Type: PlayMol help"
        }
    }
}

proc _playHelp {} {
    puts {
PlayMol — show one molecule at a time. All others are off.

  PlayMol
  PlayMol on [-dwell <ms>] [-frames 0|1] [-framems <ms>] [-mol all|<id>|<list>]
  PlayMol off
  PlayMol help

-dwell   milliseconds to hold a still molecule (default 800)
-frames  1 = step through trajectory frames before the next molecule
-framems milliseconds between frames (default 120)
-mol     all (default), one id, or a list such as {0 2 5}

A molecule with one frame is shown, then the next molecule is shown.
Use -frames 1 only when you also want to play a trajectory.

Examples:
  PlayMol on
  PlayMol on -dwell 1500
  PlayMol on -frames 1 -framems 80
  PlayMol off
}
}

proc _playArgs {argv} {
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
            error "PlayMol: unexpected '$tok'. Type: PlayMol help"
        }
        set name [string range $tok 1 end]
        if {$name in {h help -help}} {
            _playHelp
            set opt(_help) 1
            return [array get opt]
        }
        if {$name ni {dwell frames framems mol}} {
            error "PlayMol: unknown option -$name"
        }
        incr i
        if {$i >= $n} {
            error "PlayMol: -$name needs a value"
        }
        set opt($name) [lindex $argv $i]
    }
    return [array get opt]
}

proc _playMolList {mol} {
    if {$mol eq "all"} {
        return [molinfo list]
    }
    if {[llength $mol] > 1} {
        return $mol
    }
    if {[catch {molinfo $mol get id}]} {
        error "PlayMol: no molecule $mol"
    }
    return [list $mol]
}

proc _playCancel {} {
    set ::_playStop 1
    after cancel _playNextMol
    after cancel _playNextFrame
}

proc _playStart {argv} {
    _playCancel
    array set opt [_playArgs $argv]
    if {[info exists opt(_help)]} { return }
    set mols [_playMolList $opt(mol)]
    if {[llength $mols] == 0} {
        puts "PlayMol: no molecules loaded"
        return
    }
    set ::_playStop 0
    set ::_playMols $mols
    set ::_playIndex 0
    set ::_playDwell $opt(dwell)
    set ::_playFrames $opt(frames)
    set ::_playFrameMs $opt(framems)
    foreach molid [molinfo list] {
        mol off $molid
    }
    puts "PlayMol: [llength $mols] molecule(s), one at a time"
    _playNextMol
}

proc _playNextMol {} {
    if {$::_playStop} { return }
    if {$::_playIndex >= [llength $::_playMols]} {
        puts "PlayMol: done"
        return
    }
    foreach molid $::_playMols {
        mol off $molid
    }
    set molid [lindex $::_playMols $::_playIndex]
    incr ::_playIndex
    mol on $molid
    mol top $molid
    set name [molinfo $molid get name]
    set nframes [molinfo $molid get numframes]
    puts "PlayMol: molecule $molid  $name  ($nframes frame(s))"
    if {$::_playFrames && $nframes > 1} {
        set ::_playFrame 0
        set ::_playFrameCount $nframes
        set ::_playFrameMol $molid
        animate goto 0
        after $::_playFrameMs _playNextFrame
    } else {
        after $::_playDwell _playNextMol
    }
}

proc _playNextFrame {} {
    if {$::_playStop} { return }
    incr ::_playFrame
    if {$::_playFrame >= $::_playFrameCount} {
        after $::_playDwell _playNextMol
        return
    }
    animate goto $::_playFrame
    after $::_playFrameMs _playNextFrame
}

puts "PlayMol loaded. Type: PlayMol help"
if {[llength [info commands ::myscripts::Register]]} {
    ::myscripts::Register PlayMol "Show one molecule at a time"
}
