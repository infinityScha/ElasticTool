const MAIN_PATH = "results/initial_structure/"

# set ploting range here for easier control
const PLOTTING_MAX_R = 70.0
const PLOTTING_MIN_R = 0.0 
const PLOTTING_MAX_Z = 60.0
const PLOTTING_MIN_Z = -120.0
const Φ_MAX = 0.65
const Φ_MIN = 0.35

# is the system unstable? then setting it to yes will improve stability
const IS_UNSTABLE = false # false or true
# is the system PLANAR?
const IS_PLANAR = false
# is the system consists of domains (i.e. Lo/Ld)?
const DOMAINS = false # false or true
const DOMAINS_WIDTH = 4.0 #  in nm
const DOMAINS_ENF_STR = 1.0e3 # in pN
const ADD_LINE_TENSION = false # false or true
const LINE_TENSION = 1.0 # in pN
# interaction of membrane in the Z-axis
const IS_Z_SELF_INTERACTION = false # false or true
const ϵ_Z_SELF_INTERACTION = 0.0 #39 * 1.65954 * 0.5 # = 32.36, estimated energy (kJ/mol) per R9 * conversion to pN * nm * R9 surface density
const σ_Z_SELF_INTERACTION = 1.5 # in nm
# mixing interaction paramter
const CHI = 0.0
# smooth line parameter
const Kₗᵢₙₑ = 0.2 * 0.639 # in kT / nm, this gives a penalty of 0.2 kT / nm for a naive linear interface with width of 0.8 nm
# for energy report
const ENERGY_FACTOR = 1.0
## cholesterol related parameters
const HAS_CHOL = false
const CHOL_MOL_VOL = 630.0 # +- 10 Å³
const CHOL_APL = 0.41 # nm², chosen based https://pmc.ncbi.nlm.nih.gov/articles/PMC2896428/
const LIPID_MOL_VOL = 1260.0 # Å³, about right for POPC 
const LIPID_APL = 0.639 # nm², POPC from nanodisc paper.

include("../ElasticTool.jl")

# the main part of the run
# check if there is a done.txt file
if isfile(MAIN_PATH * "done.txt")
    # if done.txt exists, then exit
    println("Run already completed. Exiting.")
    exit()
end
# else, continue with the run
# check if the states folder exists, if not create it
if !isdir(MAIN_PATH * "states/")
    mkdir(MAIN_PATH * "states/")
end
# check the maximal index of the saved states, get all *.coords files
state_files = readdir(MAIN_PATH * "states/")
max_index = 0
for file in state_files
    global max_index
    if endswith(file, ".coords")
        # get the index number
        index_str = replace(file, ".coords" => "")
        if occursin("final_", index_str)
            # end run and make a done.txt file
            open(MAIN_PATH * "done.txt", "w") do file
                write(file, "done")
            end
            println("Run already completed. Exiting.")
            exit()
        end
        index_num = parse(Int, index_str)
        if index_num > max_index
            global max_index
            max_index = index_num
        end
    end
end
println("Max index found: ", max_index)
if max_index == 0
    # STEP 1: MINIMIZE EDGES
    coords, indep_coords, vol_patches, rem_patches = two_hemifused_vesicle_p_coord(νₗᵥ=1.0, νₛᵥ=0.8, Rₙ=10.0, p₀=0.4, m₀ₛᵥ_4π=1.0, Rₗᵥ=50.0, Rₛᵥ=15.0)

    coords, indep_coords, vol_patches, rem_patches = relaxation(rem_patches, remesh_steps=500, steps_per_remesh=100, μᵥ=5.0e5)
    save_state(coords, vol_patches, rem_patches, MAIN_PATH * "initial.coords", MAIN_PATH * "initial.vol_patches", MAIN_PATH * "initial.rem_patches")
    coords, indep_coords, vol_patches, rem_patches = load_state(MAIN_PATH * "initial.coords", MAIN_PATH * "initial.vol_patches", MAIN_PATH * "initial.rem_patches")
else
    # update the volumes of the patches
    vol_patches_open = two_hemifused_vesicle_p_coord(
    νₗᵥ=1.0,
    νₛᵥ=0.8,
    Rₙ=10.0,
    p₀=0.4,
    m₀ₛᵥ_4π=1.0, Rₗᵥ=50.0, Rₛᵥ=15.0, Jₛ_ₛᵥ=0.0
    )[end-1]
    for vol_patch in vol_patches_open
        change_patch_property(MAIN_PATH * "states/" * string(max_index) * ".vol_patches", vol_patch.idx, "V0", vol_patch.v₀)
    end
    # load the last saved state
    coords, indep_coords, vol_patches, rem_patches = load_state(MAIN_PATH * "states/" * string(max_index) * ".coords", MAIN_PATH * "states/" * string(max_index) * ".vol_patches", MAIN_PATH * "states/" * string(max_index) * ".rem_patches")
end
which_to_adjust = [1,2,3,1,2,3,1,2,3,1,2,3]#,1,2,3,1,2,3]
when_to_adjust = [1000,1000,1000,10000,10000,10000,14000,14000,14000]#,18000,18000,18000,20000,20000,20000,21000,21000,21000]
adjust_resolution_to = [1.6,1.6,1.6,1.25,1.25,1.25,1.0,1.0,1.0]#,0.8,0.8,0.8,0.6,0.6,0.6,0.5,0.5,0.5]
coords, indep_coords, vol_patches, rem_patches = minimize(coords, indep_coords, vol_patches, rem_patches, which_to_adjust, when_to_adjust, adjust_resolution_to, μᵥ=5.0e4, μᵩ=5.0e6, remesh_spacing=1, mult_val=0.999, first_step_idx=max_index)

# make a file called done.txt to indicate the run is done
open(MAIN_PATH * "done.txt", "w") do file
    write(file, "done")
end