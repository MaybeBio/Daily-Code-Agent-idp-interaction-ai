# =============================================================================
# Parameters of the TRACE example: Y34S116 host condensate + G10 guest chains.
# Sourced by 01_setup_equilibration.sh and 02_setup_production.sh.
# Edit this file to set up your own host/guest system.
# =============================================================================

# --- Host condensate (pre-equilibrated, with an empty cavity) ----------------
HOST="Y34S116"
NHOST=388                                   # number of host chains in the template
HOST_DIR="input/empty_cavity_HOST_${HOST}_NHOST_${NHOST}"
HOST_CONFIG="${HOST_DIR}/host_config.dat"           # LAMMPS data file (bonds)
HOST_TRAJ="${HOST_DIR}/host_last_frame.lammpstrj"   # LAMMPS dump (coordinates)

# --- Simulation box and cavity (Angstrom) ------------------------------------
BOX="0 200 0 200 0 2000"                    # xlo xhi ylo yhi zlo zhi
CAVITY_WIDTH=100                            # distance between the two cavity walls
CAVITY_BOUNDS="950.0 1050.0"                # z-range of the cavity in the box

# --- Guest chains ------------------------------------------------------------
GUEST="G10"
GUEST_SEQ="GGGGGGGGGG"
NGUESTS=100                                 # chains placed in the cavity before equilibration
TARGET_CAVITY_GUESTS=25                     # minimum number of guests in the cavity at the start of production

# --- Run lengths (timestep = 10 fs) -------------------------------------------
TEMPERATURE=310                             # K
EQUIL_STEPS=4000000                         # 40 ns
SEGMENT_STEPS=2000000                       # 20 ns per production segment
N_SEGMENTS=50                               # 50 x 20 ns = 1 us

# --- Where the simulations are run --------------------------------------------
RUN_DIR="runs/host_${HOST}/guest_${GUEST}"
