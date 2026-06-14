const AGGRESSIVE = ARGS[2] == "aggressive" ? true : false

const MAIN_PATH = "results/path/"

# set ploting range here for easier control
const PLOTTING_MAX_R = 65.0
const PLOTTING_MIN_R = 0.0 
const PLOTTING_MAX_Z = 30.0
const PLOTTING_MIN_Z = -110.0
const Φ_MAX = 0.65
const Φ_MIN = 0.35

# is the system unstable? then setting it to yes will improve stability
const IS_UNSTABLE = false # false or true
# is the system PLANAR?
const IS_PLANAR = false
# is the system consists of domains (i.e. Lo/Ld)?
const DOMAINS = false # false or true
const DOMAINS_WIDTH = 4.0 #  in nm
const DOMAINS_ENF_STR = 0.0 # in pN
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

const M=7

# the main part of the run
# check if there is a done.txt file
if isfile(MAIN_PATH * "done.txt")
    # if done.txt exists, then exit
    println("Run already completed. Exiting.")
    exit()
end

# else, continue with the run
# check if the final_path folder exists, if yes, then exit
if isdir(MAIN_PATH * "final_path/")
    # make done.txt file
    open(MAIN_PATH * "done.txt", "w") do file
        write(file, "done")
    end
    println("Final path already exists. Exiting.")
    exit()
end

max_index = 0

# main NEB loop
neb_coords_place_arr = [NEBCoordinatePlace(2, false), NEBCoordinatePlace(1, false), NEBCoordinatePlace(4, false)]

# remove the fig folder if it exists
if isdir(MAIN_PATH*"figs")
    rm(MAIN_PATH*"figs", recursive=true)
end
# create the fig folder
mkdir(MAIN_PATH*"figs")

RETURN_POINT = MAIN_PATH * "states/return_point/"

# check if return point doesnt exists
if !isdir(RETURN_POINT)
    global coords_arr, indep_coords_arr, vol_patches_arr, rem_patches_arr
    # load the minimized end states
    coords0, indep_coords0, vol_patches0, rem_patches0 = load_state("A.coords", "A.vol_patches", "A.rem_patches")
    coords1, indep_coords1, vol_patches1, rem_patches1 = load_state("B.coords", "B.vol_patches", "B.rem_patches")
    # shift the coords so that they are aligned at the biforcation point w.r.t. Z axis
    z_shift0 = rem_patches0[1].mid_coords[end].z
    z_shift1 = rem_patches1[1].mid_coords[end].z
    for coord in coords0
        coord.z -= z_shift0
    end
    for coord in coords1
        coord.z -= z_shift1
    end
    # save the shifted states
    save_state(coords0, vol_patches0, rem_patches0, "A.coords", "A.vol_patches", "A.rem_patches")
    save_state(coords1, vol_patches1, rem_patches1, "B.coords", "B.vol_patches", "B.rem_patches")
    # change resolution to low res
    change_patch_property("A.rem_patches", 1, "RESOLUTION", 1.0)
    change_patch_property("A.rem_patches", 2, "RESOLUTION", 1.0)
    change_patch_property("A.rem_patches", 3, "RESOLUTION", 1.0)
    change_patch_property("B.rem_patches", 1, "RESOLUTION", 1.0)
    change_patch_property("B.rem_patches", 2, "RESOLUTION", 1.0)
    change_patch_property("B.rem_patches", 3, "RESOLUTION", 1.0)
    # unanchor the lowest coord in coords0 and coords1
    lowest_midcoord0_idx = get_coords_idx_from_rem_patch("A.rem_patches", 2, "mid")[end]
    lowest_midcoord1_idx = get_coords_idx_from_rem_patch("B.rem_patches", 2, "mid")[end]
    change_coord_property("A.coords", lowest_midcoord0_idx, "fixed_z", 0)
    change_coord_property("B.coords", lowest_midcoord1_idx, "fixed_z", 0)
    # anchor the biforcation point in coords0 and coords1
    biforcation_midcoord0_idx = get_coords_idx_from_rem_patch("A.rem_patches", 1, "mid")[end]
    biforcation_midcoord1_idx = get_coords_idx_from_rem_patch("B.rem_patches", 1, "mid")[end]
    change_coord_property("A.coords", biforcation_midcoord0_idx, "fixed_z", 1)
    change_coord_property("B.coords", biforcation_midcoord1_idx, "fixed_z", 1)
    # reload the states after changing coord properties
    coords0, indep_coords0, vol_patches0, rem_patches0 = load_state("A.coords", "A.vol_patches", "A.rem_patches")
    coords1, indep_coords1, vol_patches1, rem_patches1 = load_state("B.coords", "B.vol_patches", "B.rem_patches")

    # interpolate between the initial and final configurations
    coords_arr, indep_coords_arr, vol_patches_arr, rem_patches_arr = interpolate(rem_patches1, rem_patches0, M, 2, 1.0/M, keep_edges=true)
    # reverse the order so that it goes from A to B
    coords_arr, indep_coords_arr, vol_patches_arr, rem_patches_arr = coords_arr[end:-1:1], indep_coords_arr[end:-1:1], vol_patches_arr[end:-1:1], rem_patches_arr[end:-1:1]
    # save the initial path
    save_string(coords_arr, vol_patches_arr, rem_patches_arr, MAIN_PATH * "initial_path/")
    # load the initial path
    coords_arr, indep_coords_arr, vol_patches_arr, rem_patches_arr = load_string(MAIN_PATH * "initial_path/", M)
    
    function split_domain_at_middle()
        final_domain1 = rem_patches_arr[end][1]
        ds_arr1 = ds_arr_over_coords(final_domain1)
        area_half1 = 0.5*ds_arr1[end]
        new_area_patch1 = AreaPatch(area_half1)
        final_domain2 = rem_patches_arr[end][3]
        ds_arr2 = ds_arr_over_coords(final_domain2)
        area_half2 = 0.5*ds_arr2[end]
        new_area_patch2 = AreaPatch(area_half2)
        new_rem_patches_arr = Vector{RemeshingPatch}[]
        for rem_patches in rem_patches_arr
            ds_arr = ds_arr_over_coords(rem_patches[1])
            required_area1 = ds_arr[end] - area_half1
            split_idx = argmin(abs.(ds_arr .- required_area1))
            new_rem_patches = split_rem_patch(rem_patches, 1, split_idx)
            new_rem_patches[2] = change_rem_patch_area_patch(new_rem_patches[2], new_area_patch1)

            ds_arr = ds_arr_over_coords(new_rem_patches[4])
            required_area2 = ds_arr[end] - area_half2
            split_idx = argmin(abs.(ds_arr .- required_area2))
            new_rem_patches = split_rem_patch(new_rem_patches, 4, split_idx)
            new_rem_patches[5] = change_rem_patch_area_patch(new_rem_patches[5], new_area_patch2)

            push!(new_rem_patches_arr, new_rem_patches)
        end

        # plot each rem_patch of the endpoint
        new_rem_patches_end = new_rem_patches_arr[end]
        for (i, new_rem_patch) in zip(1:length(new_rem_patches_end), new_rem_patches_end)
            mid_coords = new_rem_patch.mid_coords
            r_arr = [coord.r for coord in mid_coords]
            z_arr = [coord.z for coord in mid_coords]
            if new_rem_patch.upper_area_patch == nothing                
                plt.plot(r_arr, z_arr, label="$i")
            else
                plt.plot(r_arr, z_arr, label="$i", linewidth=3.0)
            end
        end
        plt.legend()
        # save fig
        plt.savefig(MAIN_PATH * "split_domain_at_middle.png")
        plt.close("all")

        temp_coords_arr = Vector{Coordinate{VolumePatch,VolumeElement{VolumePatch}}}[]
        temp_indep_coords_arr = Vector{Vector{Coordinate{VolumePatch,VolumeElement{VolumePatch}}}}[]
        temp_vol_patches_arr = Vector{VolumePatch}[]
        temp_rem_patches_arr = Vector{RemeshingPatch}[]
        
        for rem_patches in new_rem_patches_arr
            coords, indep_coords, vol_patches, rem_patches = remesh(rem_patches)
            push!(temp_coords_arr, coords)
            push!(temp_indep_coords_arr, indep_coords)
            push!(temp_vol_patches_arr, vol_patches)
            push!(temp_rem_patches_arr, rem_patches)
        end

        return temp_coords_arr, temp_indep_coords_arr, temp_vol_patches_arr, temp_rem_patches_arr
    end

    coords_arr, indep_coords_arr, vol_patches_arr, rem_patches_arr = split_domain_at_middle()
    save_string(coords_arr, vol_patches_arr, rem_patches_arr, RETURN_POINT)
else
    global max_index
    # check which saved string in states has the largest index
    # go through MAIN_PATH * "states/"
    for entry in readdir(MAIN_PATH * "states/")
        if entry == "return_point"
            continue
        end
        # the states are called by index
        index = parse(Int, entry)
        if index > max_index
            global max_index
            max_index = index
        end
    end
    if max_index == 0
        global coords_arr, indep_coords_arr, vol_patches_arr, rem_patches_arr
        coords_arr, indep_coords_arr, vol_patches_arr, rem_patches_arr = load_string(RETURN_POINT, M)
    else
        global coords_arr, indep_coords_arr, vol_patches_arr, rem_patches_arr
        coords_arr, indep_coords_arr, vol_patches_arr, rem_patches_arr = load_string(MAIN_PATH * "states/" * string(max_index) * "/", M)
    end
end
# minimize the path
coords_arr, indep_coords_arr, vol_patches_arr, rem_patches_arr = neb_method(coords_arr, indep_coords_arr, vol_patches_arr, rem_patches_arr, neb_coords_place_arr, initial_ΔEₘₐₓ=2.5e-4, final_ΔEₘₐₓ=2.5e-4, remesh_spacing=5, μᵥ=2.5e4, mult_val=0.999, aggressive_start=AGGRESSIVE ? 3000 : 0, initial_step_num=max_index)

# save the final path
save_string(coords_arr, vol_patches_arr, rem_patches_arr, MAIN_PATH * "final_path/")

# make a file called done.txt to indicate the run is done
open(MAIN_PATH * "done.txt", "w") do file
    write(file, "done")
end
