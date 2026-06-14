# get from args 
ν_PREV, ν_CURR, p₀_PREV, p₀_CURR = ARGS[1], ARGS[2], ARGS[3], ARGS[4]

const MAIN_PATH = "results/phase_space/$ν_CURR/$p₀_CURR/"

# set ploting range here for easier control
const PLOTTING_MAX_R = 70.0
const PLOTTING_MIN_R = 0.0 
const PLOTTING_MAX_Z = 70.0
const PLOTTING_MIN_Z = -140.0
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

# check if the run was already done (final.coords in states folder), if so, don't rerun
# the main part of the run
# if there is a final.coords file, write done.txt
if isfile(MAIN_PATH * "states/final.coords")
    # make done.txt file
    open(MAIN_PATH * "done.txt", "w") do file
        write(file, "done")
    end
    println("Run already completed. Exiting.")
    exit()
end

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

max_index = 0

if !isfile(MAIN_PATH * "states/final_rough.coords")
    # the main part of the run
    # check if there is a higher state index to continue from
    state_files = readdir(MAIN_PATH * "states/")
    for file in state_files
        if endswith(file, ".coords")&&!occursin("final", file)
            # get the index number
            index_str = replace(file, ".coords" => "")
            index_num = parse(Int, index_str)
            if index_num > max_index
                global max_index
                max_index = index_num
            end
        end
    end
    println("Max index found: ", max_index, " setting as initial state")
    if max_index > 0
        cp(MAIN_PATH*"states/"*string(max_index)*".coords", MAIN_PATH*"initial.coords", force=true)
        cp(MAIN_PATH*"states/"*string(max_index)*".vol_patches", MAIN_PATH*"initial.vol_patches", force=true)
        cp(MAIN_PATH*"states/"*string(max_index)*".rem_patches", MAIN_PATH*"initial.rem_patches", force=true)
    else
        # copy the previous state to the current state folder
        PREV_PATH = "results/phase_space/$ν_PREV/$p₀_PREV/"
        cp(PREV_PATH*"states/final.coords", MAIN_PATH*"initial_.coords", force=true)
        cp(PREV_PATH*"states/final.vol_patches", MAIN_PATH*"initial_.vol_patches", force=true)
        cp(PREV_PATH*"states/final.rem_patches", MAIN_PATH*"initial_.rem_patches", force=true)
        # change previous state resolution to 1.0 nm
        change_patch_property(MAIN_PATH*"initial_.rem_patches", 1, "RESOLUTION", 1.0)
        change_patch_property(MAIN_PATH*"initial_.rem_patches", 2, "RESOLUTION", 1.0)
        change_patch_property(MAIN_PATH*"initial_.rem_patches", 3, "RESOLUTION", 1.0)
        # make an initial configuration of the ADE model
        vol_patches_open = two_hemifused_vesicle_p_coord(
            νₗᵥ=parse(Float64, ν_CURR),
            νₛᵥ=0.75,
            Rₙ=10.0,
            p₀=parse(Float64, p₀_CURR),
            m₀ₛᵥ_4π=1.0, Rₗᵥ=50.0, Rₛᵥ=15.0, Jₛ_ₛᵥ=0.0
        )[end-1]
        for vol_patch in vol_patches_open
            change_patch_property(MAIN_PATH*"initial_.vol_patches", vol_patch.idx, "V0", vol_patch.v₀)
        end
        # copy the initial files to normal names
        cp(MAIN_PATH*"initial_.coords", MAIN_PATH*"initial.coords", force=true)
        cp(MAIN_PATH*"initial_.vol_patches", MAIN_PATH*"initial.vol_patches", force=true)
        cp(MAIN_PATH*"initial_.rem_patches", MAIN_PATH*"initial.rem_patches", force=true)
    end
    # load the previous state
    coords, indep_coords, vol_patches, rem_patches = load_state(MAIN_PATH*"initial.coords", MAIN_PATH*"initial.vol_patches", MAIN_PATH*"initial.rem_patches")
    # run the minimization
    coords, indep_coords, vol_patches, rem_patches = minimize(coords, indep_coords, vol_patches, rem_patches, μᵥ=5.0e4, μᵩ=1.0e4, remesh_spacing=1, mult_val=0.999, final_ΔEₘₐₓ=2.5e-4, initial_ΔEₘₐₓ=1.0, first_step_idx=max_index)

    # change the name of the final files to indicate rough minimization
    mv(MAIN_PATH*"states/final.coords", MAIN_PATH*"states/final_rough.coords", force=true)
    mv(MAIN_PATH*"states/final.vol_patches", MAIN_PATH*"states/final_rough.vol_patches", force=true)
    mv(MAIN_PATH*"states/final.rem_patches", MAIN_PATH*"states/final_rough.rem_patches", force=true)

    # remove all the other states files
    for file in readdir(MAIN_PATH*"states/")
        if !occursin("final", file)
            rm(MAIN_PATH*"states/"*file)
        end
    end
end

# remove the fig folder if it exists
if isdir(MAIN_PATH*"figs")
    rm(MAIN_PATH*"figs", recursive=true)
end
# create the fig folder
mkdir(MAIN_PATH*"figs")
# main analysis of results

# change previous state resolution to 0.5 nm
change_patch_property(MAIN_PATH*"states/final_rough.rem_patches", 1, "RESOLUTION", 0.5)
change_patch_property(MAIN_PATH*"states/final_rough.rem_patches", 2, "RESOLUTION", 0.5)
change_patch_property(MAIN_PATH*"states/final_rough.rem_patches", 3, "RESOLUTION", 0.5)

# load the state or a state with a max index if exists
max_index = 0
for file in readdir(MAIN_PATH * "states/")
    if endswith(file, ".coords")&&!occursin("final", file)
        # get the index number
        index_str = replace(file, ".coords" => "")
        index_num = parse(Int, index_str)
        if index_num > max_index
            global max_index
            max_index = index_num
        end
    end
end
println("Max index found for final run: ", max_index, " setting as initial state")
if max_index > 0
    cp(MAIN_PATH*"states/"*string(max_index)*".coords", MAIN_PATH*"states/final_rough.coords", force=true)
    cp(MAIN_PATH*"states/"*string(max_index)*".vol_patches", MAIN_PATH*"states/final_rough.vol_patches", force=true)
    cp(MAIN_PATH*"states/"*string(max_index)*".rem_patches", MAIN_PATH*"states/final_rough.rem_patches", force=true)
end
# change previous state resolution to 0.5 nm
change_patch_property(MAIN_PATH*"states/final_rough.rem_patches", 1, "RESOLUTION", 0.5)
change_patch_property(MAIN_PATH*"states/final_rough.rem_patches", 2, "RESOLUTION", 0.5)
change_patch_property(MAIN_PATH*"states/final_rough.rem_patches", 3, "RESOLUTION", 0.5)

coords, indep_coords, vol_patches, rem_patches = load_state(MAIN_PATH*"states/final_rough.coords", MAIN_PATH*"states/final_rough.vol_patches", MAIN_PATH*"states/final_rough.rem_patches")
# run the minimization
coords, indep_coords, vol_patches, rem_patches = minimize(coords, indep_coords, vol_patches, rem_patches, μᵥ=5.0e4, μᵩ=1.0e4, remesh_spacing=1, mult_val=0.999, final_ΔEₘₐₓ=2.5e-4, initial_ΔEₘₐₓ=1.0e-3, first_step_idx=max_index)

# make the done.txt file
open(MAIN_PATH * "done.txt", "w") do file
    write(file, "done")
end