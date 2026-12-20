# VMD script for vesicle + condensate production movie
# Usage: vmd -e render_movie_prod.tcl
# Or from VMD console: source render_movie_prod.tcl

# ── Load structure and trajectory ────────────────────────────
mol new prod_nowater.gro type gro waitfor all
mol addfile prod_nowater.xtc type xtc waitfor all

# ── Delete default representation ────────────────────────────
mol delrep 0 top

# ── Representation 0: POPC vesicle cross-section ─────────────
mol representation VDW
mol color Name
mol selection {resname POPC and z < 400}
mol material Opaque
mol addrep top

# ── Representation 1: polyAsp (red) ─────────────────────────
mol representation VDW
mol color ColorID 1
mol selection {resname ASP}
mol material Opaque
mol addrep top

# ── Representation 2: polyLys (yellow) ──────────────────────
mol representation VDW
mol color ColorID 4
mol selection {resname LYS}
mol material Opaque
mol addrep top

# ── Display settings ─────────────────────────────────────────
display projection Orthographic
display depthcue on
display nearclip set 0.01
axes location Off
color Display Background black

# ── Center and orient ────────────────────────────────────────
# Reset view
display resetview
# Zoom to fit
after 500

# ── Render movie frames ─────────────────────────────────────
# Set output directory
set outdir "polyAsp_polyLys_ves_prod_movie_frames"
file mkdir $outdir

# Get number of frames
set nframes [molinfo top get numframes]
puts "Total frames: $nframes"

# Loop through frames and render
for {set i 0} {$i < $nframes} {incr i} {
    animate goto $i
    display update

    # Render frame as TGA image
    set framenum [format "%04d" $i]
    render TachyonInternal ${outdir}/frame_${framenum}.tga

    puts "Rendered frame $i of $nframes"
}

puts "========================================"
puts "Movie frames saved to: $outdir/"
puts "Total frames rendered: $nframes"
puts ""
puts "To assemble into a movie, run:"
puts "  ffmpeg -framerate 15 -i ${outdir}/frame_%04d.tga -vf \"pad=ceil(iw/2)*2:ceil(ih/2)*2\" -c:v libx264 -pix_fmt yuv420p -crf 18 polyAsp_polyLys_ves_prod_movie.mp4"
puts "========================================"
