# tools.tcl — list the custom VMD commands (utils/)
#
#   Tools
#
# A command file registers itself:
#   ::myscripts::Register PlayMol "Show one molecule at a time"

namespace eval ::myscripts {
    variable _tools
    if {![info exists _tools]} {
        set _tools [dict create]
    }
}

proc ::myscripts::Register {name summary} {
    variable _tools
    dict set _tools $name $summary
}

proc Tools {args} {
    if {[llength $args] > 0 && [lindex $args 0] ni {help -h --help}} {
        puts "Tools: unknown command '[lindex $args 0]'. Type: Tools"
        return
    }
    puts "Custom commands. Type <Name> help for options."
    puts ""
    set names [lsort -dictionary [dict keys $::myscripts::_tools]]
    if {[llength $names] == 0} {
        puts "  (none registered)"
        return
    }
    set width 0
    foreach name $names {
        set n [string length $name]
        if {$n > $width} { set width $n }
    }
    foreach name $names {
        puts [format "  %-*s  %s" $width $name [dict get $::myscripts::_tools $name]]
    }
}

::myscripts::Register Tools "List these custom commands"
puts "Tools loaded. Type: Tools"
