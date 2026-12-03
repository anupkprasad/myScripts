# parseFiles.tcl — structure and trajectory loaders for VMD (utils/)
#
# Public entry: LoadStruct
#   LoadStruct help
#
# Autoloaded from ~/myScripts/utils via src/md/vmd_autoload.tcl

proc LoadStruct {args} {
    if {[llength $args] == 0} {
        _lsHelp
        return
    }
    set cmd [lindex $args 0]
    set rest [lrange $args 1 end]
    if {$cmd in {help --help -help -h}} {
        _lsHelp
        return
    }
    switch -exact -- $cmd {
        pdb { _lsCmdStruct pdb $rest }
        cif { _lsCmdStruct cif $rest }
        dcd { _lsCmdDcd $rest }
        xtc { _lsCmdXtc $rest }
        default {
            puts "LoadStruct: unknown command '$cmd'"
            _lsHelp
        }
    }
}

proc _lsHelp {} {
    puts {
LoadStruct — load structures / trajectories into VMD

Usage:
  LoadStruct <command> [options]
  LoadStruct help

Commands:
  pdb    Load PDB files
  cif    Load CIF files
  dcd    Load ionized.psf + prod*/*.dcd
  xtc    Load a GRO/PDB topology + an XTC trajectory

pdb / cif options:
  -dir <path>      directory to search (default: current directory)
  -prefix <text>   if set, take files from subdirectories whose names start
                   with this text. If omitted, take files in -dir itself.
  -files <list>    explicit file list. Skips the directory search.
  -multimol 0|1    0 = every file is a frame of one molecule (default)
                   1 = each file is a new molecule

dcd options:
  -dir <path>      directory with ionized.psf and prod* subdirectories
  -pattern <text>  subdirectory filter (default: prod/Prod)
  -stride <n>      frame stride (default: 10)

xtc options:
  -top <file>      topology GRO/PDB (default: ../equilibration/min.gro)
  -traj <file>     XTC path (default: mdWrap1ns.xtc)
  -stride <n>      frame stride (default: 1)

Examples:
  LoadStruct pdb
  LoadStruct cif -dir ./models
  LoadStruct cif -prefix seed
  LoadStruct cif -prefix seed -multimol 1
  LoadStruct pdb -dir ./ensemble -prefix model -multimol 1
  LoadStruct dcd -dir /path/to/sim -stride 5
  LoadStruct xtc -top ../equilibration/min.gro -traj md.xtc
}
}

proc _lsArgs {argv allowed defaults} {
    array set opt $defaults
    set n [llength $argv]
    for {set i 0} {$i < $n} {incr i} {
        set tok [lindex $argv $i]
        if {![string match -* $tok]} {
            error "LoadStruct: unexpected '$tok'. Type: LoadStruct help"
        }
        set name [string range $tok 1 end]
        if {$name in {h help -help}} {
            _lsHelp
            set opt(_help) 1
            return [array get opt]
        }
        if {[lsearch -exact $allowed $name] < 0} {
            error "LoadStruct: unknown option -$name"
        }
        incr i
        if {$i >= $n} {
            error "LoadStruct: -$name needs a value"
        }
        set opt($name) [lindex $argv $i]
    }
    return [array get opt]
}

# ---------- PDB / CIF ----------
proc _lsCmdStruct {ext argv} {
    array set opt [_lsArgs $argv {dir prefix files multimol} {
        dir .
        prefix {}
        files {}
        multimol 0
    }]
    if {[info exists opt(_help)]} { return }
    if {$opt(files) eq ""} {
        set opt(files) [_lsCollectFiles $ext $opt(dir) $opt(prefix)]
    }
    _lsLoadFiles $opt(files) $opt(multimol)
}

proc _lsCollectFiles {ext dir prefix} {
    set dir [file normalize $dir]
    if {![file isdirectory $dir]} {
        error "LoadStruct: not a directory: $dir"
    }
    set files {}
    if {$prefix eq ""} {
        set files [lsort -dictionary [glob -nocomplain -directory $dir *.$ext]]
        if {[llength $files] == 0} {
            error "LoadStruct: no .$ext files in $dir"
        }
    } else {
        set subdirs [lsort -dictionary \
            [glob -nocomplain -directory $dir -types d ${prefix}*]]
        if {[llength $subdirs] == 0} {
            error "LoadStruct: no subdirectories matching '${prefix}*' under $dir"
        }
        foreach sub $subdirs {
            foreach f [lsort -dictionary [glob -nocomplain -directory $sub *.$ext]] {
                lappend files $f
            }
        }
        if {[llength $files] == 0} {
            error "LoadStruct: no .$ext files in subdirectories '${prefix}*' under $dir"
        }
    }
    return $files
}

proc _lsLoadFiles {files multimol} {
    set n [llength $files]
    if {$n == 0} {
        error "LoadStruct: no files to load"
    }
    set i 0
    foreach f $files {
        incr i
        puts "LoadStruct: \[$i/$n\] $f"
        if {$multimol || $i == 1} {
            mol new $f waitfor all
        } else {
            mol addfile $f waitfor all
        }
    }
    if {$multimol} {
        puts "LoadStruct: loaded $n molecules"
    } else {
        puts "LoadStruct: molecule [molinfo top] has [molinfo top get numframes] frames"
    }
}

# ---------- DCD / XTC ----------
proc _lsCmdDcd {argv} {
    array set opt [_lsArgs $argv {dir pattern stride} {
        dir .
        pattern None
        stride 10
    }]
    if {[info exists opt(_help)]} { return }
    set datapath [file normalize $opt(dir)]
    set psfList [glob -nocomplain -directory $datapath ionized.psf]
    if {[llength $psfList] == 0} {
        error "LoadStruct dcd: ionized.psf not found under $datapath"
    }
    set psfName [lindex $psfList 0]
    puts "LoadStruct: $psfName"
    mol new $psfName waitfor all
    if {$opt(pattern) eq "None"} {
        set prodList [glob -nocomplain -directory $datapath -types d *{prod,Prod}*]
    } else {
        set prodList [glob -nocomplain -directory $datapath -types d *$opt(pattern)*]
    }
    set prodList [lsort -dictionary $prodList]
    if {[llength $prodList] == 0} {
        error "LoadStruct dcd: no prod* directories under $datapath"
    }
    foreach prod $prodList {
        set dcds [glob -nocomplain -directory $prod *.dcd]
        if {[llength $dcds] == 0} { continue }
        set filename [lindex [lsort -dictionary $dcds] 0]
        puts "LoadStruct: $filename"
        mol addfile $filename first 0 last -1 step $opt(stride) waitfor all
    }
    puts "LoadStruct: DCD trajectory loaded ([molinfo top get numframes] frames)"
}

proc _lsCmdXtc {argv} {
    array set opt [_lsArgs $argv {top traj stride} {
        top ../equilibration/min.gro
        traj mdWrap1ns.xtc
        stride 1
    }]
    if {[info exists opt(_help)]} { return }
    if {![file exists $opt(top)]} {
        error "LoadStruct xtc: topology not found: $opt(top)"
    }
    if {![file exists $opt(traj)]} {
        error "LoadStruct xtc: trajectory not found: $opt(traj)"
    }
    mol new $opt(top) waitfor all
    puts "LoadStruct: topology $opt(top)"
    mol addfile $opt(traj) first 0 last -1 step $opt(stride) waitfor all
    puts "LoadStruct: XTC $opt(traj) ([molinfo top get numframes] frames)"
}

proc readFileAsList {filename} {
    set fp [open $filename r]
    set lines {}
    while {[gets $fp line] >= 0} {
        lappend lines $line
    }
    close $fp
    return $lines
}

puts "LoadStruct loaded. Type: LoadStruct help"
if {[llength [info commands ::myscripts::Register]]} {
    ::myscripts::Register LoadStruct "Load PDB, CIF, DCD, or XTC"
}
