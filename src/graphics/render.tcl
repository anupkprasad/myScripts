#!/usr/bin/tclsh
# Anup K. Prasad
# anupkprasad121@gmail.com
# Ph.D @IITB-Monash Research Academy
# get image of each frames for movie formations
# get the frames in the movie
proc Snapshot {{fileName ""} {dim 2000}} {
	display depthcue off
	if {$fileName eq ""} {
		set frm [molinfo top get frame]
		set f_name [lindex [split [molinfo top get name] "."] 0]
		set fileName ${f_name}_${frm}
	}
	puts $fileName
	render POV3 $fileName \
    povray +W$dim +H$dim -I%s -O%s.tga \
    +A0.3 +R2 +UA +FT +WT12
	exec convert $fileName.tga $fileName.png
	exec rm -f $fileName $fileName.tga
	puts "rendering finished"
}


# take a snapshot of the trajectory at given frames
proc TrajSnapshot {start step stop {dim 2000}} {
    for {set i $start} {$i <= $stop} {incr i $step} {
        puts "Processing frame: $i"
        animate goto $i
        display update ui
        Snapshot "" $dim
    }
}


proc SnapRotate {{angleIncrement 3} {dim 2000}} {
	set frm [molinfo top get frame]
	set f_name [lindex [split [molinfo top get name] "."] 0]

	for {set i 0} {$i < 360} {incr i $angleIncrement} {
		set angle $i
		set fileName ${f_name}_${frm}_${angle}
		puts "Taking snapshot at angle $angle"
		Snapshot $fileName $dim
		rotate y by $angleIncrement
	}
}

proc RockingMovie {nFrames amplitude period} {
	## If amplitude = 10 → the molecule will swing +10° to one side and -10° to the other side.
	## 50 → period (frames per full swing)
    display resetview
    axes location off
    display projection orthographic

    for {set frame 0} {$frame < $nFrames} {incr frame} {
        # Calculate sinusoidal rocking angle
        set angle [expr {$amplitude * sin(2.0 * 3.1415926 * $frame / $period)}]

        # Reset and apply rotation
        display resetview
        rotate y by $angle

        # Render to file
        set filename [format "frame_%04d.tga" $frame]
        render TachyonInternal $filename
    }
    puts "Rocking movie frames saved. Use ffmpeg to compile into a video."
}

puts "Render loaded: Snapshot, TrajSnapshot, SnapRotate, RockingMovie"
if {[llength [info commands ::myscripts::Register]]} {
    ::myscripts::Register Snapshot "Render the current view"
    ::myscripts::Register TrajSnapshot "Render selected trajectory frames"
    ::myscripts::Register SnapRotate "Render the view while it rotates"
    ::myscripts::Register RockingMovie "Render a rocking movie"
}

