using PyCall
using DataFrames
import Plots:Animation, buildanimation  

ENV["MPLBACKEND"] = "Agg"

@pyimport matplotlib
@pyimport matplotlib.pyplot as plt
@pyimport numpy as np
@pyimport mpl_toolkits.axes_grid1 as axes_grid1
@pyimport matplotlib.collections as mcoll
LineCollection = mcoll.LineCollection
make_axes_locatable = axes_grid1.make_axes_locatable
plt.rcParams["svg.fonttype"] = "none"
matplotlib.use("Agg")

counter_image = 0

# Unified plotting style for vector-safe high-res output
function setup_figure(aspect_ratio=1.0)
    base_size = 8.0  # in inches (good starting point for SVG)
    fig_w = base_size
    fig_h = base_size * aspect_ratio
    fig, ax = plt.subplots(figsize=(fig_w, fig_h))
    ax.set_aspect("equal")
    ax.tick_params(labelsize=14, width=2, length=6, pad=6)
    for spine in ax.spines.values()
        spine.set_linewidth(2)
    end
    plt.rcParams["axes.linewidth"] = 2
    plt.rcParams["axes.labelsize"] = 16
    plt.rcParams["font.size"] = 14
    plt.rcParams["lines.linewidth"] = 2
    return fig, ax
end

function finalize_figure(fig::PyObject, ax::PyObject, fname::String)
    fig.tight_layout()
    fig.savefig(fname, format="svg", bbox_inches="tight", pad_inches=0.05)
    plt.close(fig)
end

function plot_coords(vol_patches::Array{VolumePatch,1})
    GC.gc()
    global counter_image
    counter_image += 1

    # Filter out water patches (assumed to have only 2 coordinates)
    vol_patches_not_water = [
        v for v in vol_patches if length(v.vol_elems[1].coords) != 2
    ]

    # Colormap setup (viridis)
    cmap = plt.cm.get_cmap("viridis")
    norm = matplotlib.colors.Normalize(Φ_MIN, Φ_MAX)
    color_map = plt.cm.ScalarMappable(cmap=cmap, norm=norm)

    # Proper figure setup — no artificial zoom, but scaled aesthetics
    fig, ax = setup_figure((PLOTTING_MAX_Z - PLOTTING_MIN_Z) / (2PLOTTING_MAX_R))

    ANY_Φ = false
    for vol_patch in vol_patches_not_water
        Φ₀ = vol_patch.Φ₀
        for vol_elem in vol_patch.vol_elems
            x = [coord_.r for coord_ in vol_elem.coords[1:4]]
            y = [coord_.z for coord_ in vol_elem.coords[1:4]]

            # Field color
            field = vol_elem.vol_patch.use_Φ ? mean([Φ(coord_.Φ₊) for coord_ in vol_elem.coords[1:2]]) : 0.0
            ax.fill(x, y, color=color_map.to_rgba(field))

            if vol_elem.vol_patch.use_Φ
                ANY_Φ = true
                ax.text(
                    mean(x), mean(y),
                    string(round(field * 100, digits=2)),
                    ha="center", va="center",
                    fontsize=10  # scaled up for readability in SVG
                )
            end

            # Borders (thicker to match zoomed-in look)
            push!(x, x[1]); push!(y, y[1])
            ax.plot(x, y, color="indigo", linewidth=1.5)
            ax.plot(x[1:2], y[1:2], color="indigo", linewidth=3)
            ax.plot(x[3:4], y[3:4], color="indigo", linewidth=3)
        end
    end

    # Axes and appearance
    plt.xlim([PLOTTING_MIN_R, PLOTTING_MAX_R])
    plt.ylim([PLOTTING_MIN_Z, PLOTTING_MAX_Z])
    ax.set_aspect("equal", adjustable="box")

    ax.tick_params(labelsize=16, width=2, length=8, pad=6)
    for spine in ax.spines.values()
        spine.set_linewidth(2)
    end

    plt.xlabel("r [nm]", fontsize=18)
    plt.ylabel("z [nm]", fontsize=18)

    finalize_figure(fig, ax, FIG_DIR * "/conf" * string(counter_image) * ".svg")
    GC.gc()
end

function plot_coords_with_directions(vol_patches::Array{VolumePatch,1}; scale=0.2)
    GC.gc()
    global counter_image
    counter_image += 1

    # Filter out water patches (2-node ones)
    vol_patches_not_water = [
        v for v in vol_patches if length(v.vol_elems[1].coords) != 2
    ]

    # Viridis colormap
    cmap = plt.cm.get_cmap("viridis")
    norm = matplotlib.colors.Normalize(Φ_MIN, Φ_MAX)
    color_map = plt.cm.ScalarMappable(cmap=cmap, norm=norm)

    # Proper figure setup — no zoom hack, just higher visual scaling
    fig, ax = setup_figure((PLOTTING_MAX_Z - PLOTTING_MIN_Z) / (2PLOTTING_MAX_R))

    for vol_patch in vol_patches_not_water
        for vol_elem in vol_patch.vol_elems
            x = [coord_.r for coord_ in vol_elem.coords[1:4]]
            y = [coord_.z for coord_ in vol_elem.coords[1:4]]
            field = vol_elem.vol_patch.use_Φ ?
                     mean([Φ(coord_.Φ₊) for coord_ in vol_elem.coords[1:2]]) : 0.0

            ax.fill(x, y, color=color_map.to_rgba(field))

            # Element center
            x_center, y_center = mean(x), mean(y)

            # r-direction vector
            dr = [x[2] - x[1], y[2] - y[1]]
            norm_dr = sqrt(sum(d^2 for d in dr))
            dr = norm_dr > 0 ? [d / norm_dr for d in dr] : dr

            # z-direction vector
            dz = [x[4] - x[1], y[4] - y[1]]
            norm_dz = sqrt(sum(d^2 for d in dz))
            dz = norm_dz > 0 ? [d / norm_dz for d in dz] : dz

            # Plot direction arrows (scaled up for SVG visibility)
            arrow_scale = scale * 3
            ax.arrow(x_center, y_center, arrow_scale * dr[1], arrow_scale * dr[2],
                     head_width=0.25 * scale, head_length=0.5 * scale,
                     fc="red", ec="red", linewidth=1.5)
            ax.arrow(x_center, y_center, arrow_scale * dz[1], arrow_scale * dz[2],
                     head_width=0.25 * scale, head_length=0.5 * scale,
                     fc="blue", ec="blue", linewidth=1.5)

            # Borders
            push!(x, x[1]); push!(y, y[1])
            ax.plot(x, y, "indigo", linewidth=1.5)
            ax.plot(x[1:2], y[1:2], "indigo", linewidth=3)
            ax.plot(x[3:4], y[3:4], "indigo", linewidth=3)
        end
    end

    # Axes, ticks, and labels
    plt.xlim([PLOTTING_MIN_R, PLOTTING_MAX_R])
    plt.ylim([PLOTTING_MIN_Z, PLOTTING_MAX_Z])
    ax.set_aspect("equal", adjustable="box")

    ax.tick_params(labelsize=16, width=2, length=8, pad=6)
    for spine in ax.spines.values()
        spine.set_linewidth(2)
    end

    plt.xlabel("r [nm]", fontsize=18)
    plt.ylabel("z [nm]", fontsize=18)

    # Colorbar
    divider = make_axes_locatable(ax)
    cax = divider.append_axes("right", size="5%", pad=0.5)
    plt.colorbar(color_map, cax=cax)

    finalize_figure(fig, ax, FIG_DIR * "/conf_dirs" * string(counter_image) * ".svg")
    GC.gc()
end


function plot_energy_density(vol_patches::Array{VolumePatch,1}, which::String)
    GC.gc()
    global counter_image
    counter_image += 1

    which_dict = Dict(
        "total"      => [ENERGY_MAP["bending"], ENERGY_MAP["tilting"], ENERGY_MAP["stretching"], ENERGY_MAP["Φing"], ENERGY_MAP["selfing"]],
        "bending"    => [ENERGY_MAP["bending"]],
        "tilting"    => [ENERGY_MAP["tilting"]],
        "stretching" => [ENERGY_MAP["stretching"]],
        "Φing"       => [ENERGY_MAP["Φing"]],
        "selfing"    => [ENERGY_MAP["selfing"]],
    )

    # Skip water patches
    vol_patches_not_water = [
        v for v in vol_patches if length(v.vol_elems[1].coords) != 2
    ]

    # Collect energy values
    en_arr = Float64[]
    for vol_patch in vol_patches_not_water
        for vol_elem in vol_patch.vol_elems
            en = sum(vol_elem.energy[which_dict[which]])
            push!(en_arr, en)
        end
    end

    blim, ulim = minimum(en_arr), maximum(en_arr)
    cmap = matplotlib.colors.LinearSegmentedColormap.from_list(
        "custom_colormap", ["thistle", "rebeccapurple"]
    )
    norm = matplotlib.colors.Normalize(blim, ulim)
    color_map = plt.cm.ScalarMappable(cmap=cmap, norm=norm)

    # Proper figure setup (no zoom hack)
    fig, ax = setup_figure((PLOTTING_MAX_Z - PLOTTING_MIN_Z) / (2PLOTTING_MAX_R))

    for vol_patch in vol_patches_not_water
        for vol_elem in vol_patch.vol_elems
            en = sum(vol_elem.energy[which_dict[which]])
            x = [coord_.r for coord_ in vol_elem.coords[1:4]]
            y = [coord_.z for coord_ in vol_elem.coords[1:4]]

            ax.fill(x, y, color=color_map.to_rgba(en))
            push!(x, x[1]); push!(y, y[1])
            ax.plot(x, y, color="indigo", linewidth=1.5)
            ax.plot(x[1:2], y[1:2], color="indigo", linewidth=3)
            ax.plot(x[3:4], y[3:4], color="indigo", linewidth=3)
        end
    end

    # Axes and style scaling
    plt.xlim([PLOTTING_MIN_R, PLOTTING_MAX_R])
    plt.ylim([PLOTTING_MIN_Z, PLOTTING_MAX_Z])
    ax.set_aspect("equal", adjustable="box")

    ax.tick_params(labelsize=16, width=2, length=8, pad=6)
    for spine in ax.spines.values()
        spine.set_linewidth(2)
    end

    plt.xlabel("r [nm]", fontsize=18)
    plt.ylabel("z [nm]", fontsize=18)

    # Colorbar
    divider = make_axes_locatable(ax)
    cax = divider.append_axes("right", size="5%", pad=0.5)
    cbar = plt.colorbar(color_map, cax=cax)
    cbar.ax.tick_params(labelsize=16, width=2, length=8, pad=6)
    cbar.ax.set_ylabel("Energy density [pN/nm]", fontsize=18, labelpad=10)
    for spine in cbar.ax.spines.values()
        spine.set_linewidth(2)
    end

    finalize_figure(fig, ax, FIG_DIR * "/en_dens_" * which * string(counter_image) * ".svg")
    GC.gc()
end


function plot_thickness(vol_patches::Array{VolumePatch,1})
    GC.gc()
    global counter_image
    counter_image += 1

    # Skip water patches
    vol_patches_not_water = [
        v for v in vol_patches if length(v.vol_elems[1].coords) != 2
    ]

    # Compute thickness values
    thickness_arr = Float64[]
    for vol_patch in vol_patches_not_water
        for vol_elem in vol_patch.vol_elems
            x = [coord_.r for coord_ in vol_elem.coords[1:4]]
            y = [coord_.z for coord_ in vol_elem.coords[1:4]]
            t1 = sqrt((x[1]-x[4])^2 + (y[1]-y[4])^2)
            t2 = sqrt((x[2]-x[3])^2 + (y[2]-y[3])^2)
            push!(thickness_arr, 0.5 * (t1 + t2))
        end
    end

    blim, ulim = minimum(thickness_arr), maximum(thickness_arr)
    cmap = matplotlib.colors.LinearSegmentedColormap.from_list(
        "custom_colormap", ["thistle", "rebeccapurple"]
    )
    norm = matplotlib.colors.Normalize(blim, ulim)
    color_map = plt.cm.ScalarMappable(cmap=cmap, norm=norm)

    # Use proper figure setup — scaled like your previous zoom=20 look
    fig, ax = setup_figure((PLOTTING_MAX_Z - PLOTTING_MIN_Z) / (2PLOTTING_MAX_R))

    for vol_patch in vol_patches_not_water
        for vol_elem in vol_patch.vol_elems
            x = [coord_.r for coord_ in vol_elem.coords[1:4]]
            y = [coord_.z for coord_ in vol_elem.coords[1:4]]
            t1 = sqrt((x[1]-x[4])^2 + (y[1]-y[4])^2)
            t2 = sqrt((x[2]-x[3])^2 + (y[2]-y[3])^2)
            thickness = 0.5 * (t1 + t2)

            ax.fill(x, y, color=color_map.to_rgba(thickness))
            push!(x, x[1]); push!(y, y[1])
            ax.plot(x, y, color="indigo", linewidth=1.5)
            ax.plot(x[1:2], y[1:2], color="indigo", linewidth=3)
            ax.plot(x[3:4], y[3:4], color="indigo", linewidth=3)

            # Optional: field label at center
            ax.text(mean(x), mean(y),
                    string(round(thickness, digits=3)),
                    ha="center", va="center",
                    fontsize=6)
        end
    end

    plt.xlim([PLOTTING_MIN_R, PLOTTING_MAX_R])
    plt.ylim([PLOTTING_MIN_Z, PLOTTING_MAX_Z])
    ax.set_aspect("equal", adjustable="box")

    # Style scaling similar to your old zoom=20 output
    ax.tick_params(labelsize=16, width=2, length=8, pad=6)
    for spine in ax.spines.values()
        spine.set_linewidth(2)
    end
    plt.xlabel("r [nm]", fontsize=18)
    plt.ylabel("z [nm]", fontsize=18)

    # Colorbar
    divider = make_axes_locatable(ax)
    cax = divider.append_axes("right", size="5%", pad=0.5)
    cbar = plt.colorbar(color_map, cax=cax)
    cbar.ax.tick_params(labelsize=16, width=2, length=8, pad=6)
    cbar.ax.set_ylabel("Length [nm]", fontsize=18, labelpad=10)
    for spine in cbar.ax.spines.values()
        spine.set_linewidth(2)
    end

    finalize_figure(fig, ax, FIG_DIR * "/length_" * string(counter_image) * ".svg")
    GC.gc()
end

function plot_energy(vol_patches::Array{VolumePatch,1}, which::String)
    GC.gc()
    global counter_image
    counter_image += 1

    which_dict = Dict(
        "total"      => [ENERGY_MAP["bending"], ENERGY_MAP["tilting"], ENERGY_MAP["stretching"], ENERGY_MAP["Φing"], ENERGY_MAP["selfing"]],
        "bending"    => [ENERGY_MAP["bending"]],
        "g_curving"  => [ENERGY_MAP["g_curving"]],
        "tilting"    => [ENERGY_MAP["tilting"]],
        "stretching" => [ENERGY_MAP["stretching"]],
        "Φing"       => [ENERGY_MAP["Φing"]],
        "selfing"    => [ENERGY_MAP["selfing"]],
        "dsing"      => [ENERGY_MAP["dsing"]]
    )

    # Filter out water patches
    vol_patches_not_water = [vp for vp in vol_patches if length(vp.vol_elems[1].coords) != 2]

    # Collect all energies
    en_arr = Float64[]
    for vp in vol_patches_not_water
        for ve in vp.vol_elems
            en = sum(ve.energy[which_dict[which]]) * ve.energy[ENERGY_MAP["dS"]]
            push!(en_arr, en)
        end
    end

    # Handle flat case (avoid identical min/max)
    blim, ulim = extrema(en_arr)
    if blim == ulim
        blim -= 1e-12
        ulim += 1e-12
    end

    # Define color map
    cmap = matplotlib.colors.LinearSegmentedColormap.from_list("custom_colormap", ["thistle", "rebeccapurple"])
    norm = matplotlib.colors.Normalize(blim, ulim)
    new_cmap = plt.cm.ScalarMappable(cmap=cmap, norm=norm)

    fig, ax = plt.subplots(figsize=(12, 8), dpi=200)

    for vp in vol_patches_not_water
        for ve in vp.vol_elems
            en = sum(ve.energy[which_dict[which]]) * ve.energy[ENERGY_MAP["dS"]]
            x = [c.r for c in ve.coords[1:4]]
            y = [c.z for c in ve.coords[1:4]]
            ax.fill(x, y, color=new_cmap.to_rgba(en))
            ax.plot(x, y, "indigo", linewidth=2)
            ax.plot(x[1:2], y[1:2], "indigo", linewidth=4)
            ax.plot(x[3:4], y[3:4], "indigo", linewidth=4)
        end
    end

    plt.xlim([PLOTTING_MIN_R, PLOTTING_MAX_R])
    plt.ylim([PLOTTING_MIN_Z, PLOTTING_MAX_Z])
    ax.tick_params(labelsize=14, width=1.5, length=6, pad=5)
    ax.set_aspect("equal")

    plt.xlabel("r [nm]", fontsize=18)
    plt.ylabel("z [nm]", fontsize=18)

    # Colorbar
    divider = make_axes_locatable(ax)
    cax = divider.append_axes("right", size="5%", pad=0.1)
    cbar = plt.colorbar(new_cmap, cax=cax)
    cbar.ax.set_ylabel("Energy [pN·nm]", fontsize=14, labelpad=10)
    cbar.ax.tick_params(labelsize=12)

    # Save figure
    plt.savefig(FIG_DIR * "/en_" * which * string(counter_image) * ".svg", bbox_inches="tight", pad_inches=0.1)
    plt.close("all")
    GC.gc()
end

function plot_energy_dsing(vol_patches::Array{VolumePatch,1})
    GC.gc()
    global counter_image
    counter_image += 1
    # dont plot the water patch 
    vol_patches_not_water = []
    for vol_patch in vol_patches
        if length(vol_patch.vol_elems[1].coords) != 2
            push!(vol_patches_not_water, vol_patch)
        end
    end
    en_arr = Float64[]
    for vol_patch in vol_patches_not_water
        for vol_elem in vol_patch.vol_elems
            push!(en_arr, vol_elem.energy[ENERGY_MAP["dsing"]])
        end
    end
    blim = minimum(en_arr)
    ulim = maximum(en_arr)
    autumn_cmap = matplotlib.colors.LinearSegmentedColormap.from_list("custom_colormap", ["thistle", "rebeccapurple"])
    norm = matplotlib.colors.Normalize(blim, ulim)
    new_cmap = plt.cm.ScalarMappable(cmap=autumn_cmap, norm=norm)

    fig, ax = plt.subplots()
    count = 0
    for vol_patch in vol_patches_not_water
        for vol_elem in vol_patch.vol_elems
            en = vol_elem.energy[ENERGY_MAP["dsing"]]
            x = [coord_.r for coord_ in vol_elem.coords[1:4]]
            y = [coord_.z for coord_ in vol_elem.coords[1:4]]
            ax.fill(x, y, color=new_cmap.to_rgba(en))
            ax.plot(x, y, "indigo", linewidth=4)
            ax.plot(x[1:2], y[1:2], "indigo", linewidth=8)
            ax.plot(x[3:4], y[3:4], "indigo", linewidth=8)
            count += 1
        end
    end
    ax.tick_params(labelsize=120, width=12, length=50, pad=20)
    ax.set_aspect("equal")
    for spine in ax.spines.values()
        spine.set_linewidth(12)
    end
    plt.xlabel("r [nm]", fontsize=150)
    plt.ylabel("z [nm]", fontsize=150)

    w, h = fig.get_size_inches()
    zoom = 20
    fig.set_size_inches(w * zoom, h * zoom)
    divider = make_axes_locatable(ax)
    cax = divider.append_axes("right", size="5%", pad=0.5)
    cbar = plt.colorbar(new_cmap, cax=cax)
    cbar.ax.tick_params(labelsize=120, width=12, length=50, pad=20)
    cbar.ax.set_ylabel("Energy [pN nm]", fontsize=120, labelpad=20)
    for spine in cbar.ax.spines.values()
        spine.set_linewidth(12)
    end
    plt.savefig(FIG_DIR * "/dsing" * string(counter_image) * ".svg", bbox_inches="tight", pad_inches=1.0)
    plt.close("all")
    GC.gc()
end

function plot_reaction(rem_patches_arr::Vector{Vector{RemeshingPatch}})
    GC.gc()
    global counter_image
    counter_image += 1

    # Check if colorbar is needed
    need_colorbar = any(rem_patch.upper_coords ≠ nothing && rem_patch.upper_vol_patch.use_Φ || 
                        rem_patch.lower_coords ≠ nothing && rem_patch.lower_vol_patch.use_Φ for rem_patch in rem_patches_arr[1])

    norm = matplotlib.colors.Normalize(Φ_MIN, Φ_MAX)
    temp_files = String[]

    for (i, rem_patches) in enumerate(rem_patches_arr)
        fig, ax = plt.subplots(figsize=(8, 8*(PLOTTING_MAX_Z-PLOTTING_MIN_Z)/(2*PLOTTING_MAX_R)), dpi=150)

        for rem_patch in rem_patches
            r_mid = [coord.r for coord in rem_patch.mid_coords]
            z_mid = [coord.z for coord in rem_patch.mid_coords]
            ax.plot(r_mid, z_mid, "grey", linestyle="dotted")
            ax.plot(-r_mid, z_mid, "grey", linestyle="dotted")

            for (coords, vol_patch) in zip([rem_patch.upper_coords, rem_patch.lower_coords],
                                           [rem_patch.upper_vol_patch, rem_patch.lower_vol_patch])
                if coords ≠ nothing
                    r = [coord.r for coord in coords]
                    z = [coord.z for coord in coords]

                    if need_colorbar
                        # original LineCollection for colored Φ
                        Φ_ = [vol_patch.use_Φ ? Φ(coord.Φ₊) : 0.0 for coord in coords]
                        for sign_ in [-1.0, 1.0]
                            points = np.array([sign_*r, z])'
                            points = np.reshape(points, (-1, 1, 2))
                            segments = np.concatenate([points[1:end-1, :, :], points[2:end, :, :]], axis=1)
                            lc = LineCollection(segments, cmap="viridis", norm=norm)
                            lc.set_array(Φ_)
                            ax.add_collection(lc)
                        end
                    else
                        # simpler plot for memory efficiency
                        for sign_ in [-1.0, 1.0]
                            ax.plot(sign_ .* r, z, color="black", linewidth=1)
                        end
                    end
                end
            end
        end

        ax.set_xlim([-PLOTTING_MAX_R, PLOTTING_MAX_R])
        ax.set_ylim([PLOTTING_MIN_Z, PLOTTING_MAX_Z])
        ax.set_aspect("equal")
        for spine in ax.spines.values()
            spine.set_visible(false)
        end
        ax.set_xticks([])
        ax.set_yticks([])

        if need_colorbar
            divider = make_axes_locatable(ax)
            cax = divider.append_axes("right", size="3%", pad=0.05)
            cbar = plt.colorbar(plt.cm.ScalarMappable(cmap="viridis", norm=norm), cax=cax)
            cbar.ax.tick_params(labelsize=14)
            cbar.ax.set_ylabel("Φ", fontsize=16)
        end

        temp_file = @sprintf("%06d.png", i)
        plt.savefig(FIG_DIR * "/" * temp_file, dpi=150, transparent=false, bbox_inches="tight")
        push!(temp_files, temp_file)
        plt.close(fig)
    end

    anim = Animation(FIG_DIR, temp_files)
    buildanimation(anim, FIG_DIR * "/path" * string(counter_image) * ".gif", fps=5, show_msg=false, loop=0)

    # remove temporary files
    for temp_file in temp_files
        rm(FIG_DIR * "/" * temp_file)
    end
    if isfile(FIG_DIR * "/" * "palette.bmp")
        rm(FIG_DIR * "/" * "palette.bmp")
    end
    GC.gc()
end

function plot_reaction_overlay(rem_patches_arr::Vector{Vector{RemeshingPatch}}, progress)
    GC.gc()
    global counter_image
    counter_image += 1

    nframes = length(rem_patches_arr)
    if nframes == 0
        return
    end

    # Create side-by-side subplots (1 row, nframes cols)
    aspect = (PLOTTING_MAX_Z - PLOTTING_MIN_Z) / (2 * PLOTTING_MAX_R)
    fig_w = max(4.0 * nframes, 8.0)
    fig_h = 8.0 * aspect
    fig, axs = plt.subplots(1, nframes, figsize=(fig_w, fig_h), dpi=150)

    # Ensure axs is iterable
    if nframes == 1
        axs = [axs]
    end

    for (i, (rem_patches, ax)) in enumerate(zip(rem_patches_arr, axs))
        # Plot each frame in the simple black style used in plot_reaction
        for rem_patch in rem_patches
            r_mid = [coord.r for coord in rem_patch.mid_coords]
            z_mid = [coord.z for coord in rem_patch.mid_coords]
            ax.plot(r_mid, z_mid, "grey", linestyle="dashed", linewidth=2)
            ax.plot(-r_mid, z_mid, "grey", linestyle="dashed", linewidth=2)

            for (coords, vol_patch) in zip([rem_patch.upper_coords, rem_patch.lower_coords],
                                           [rem_patch.upper_vol_patch, rem_patch.lower_vol_patch])
                if coords ≠ nothing
                    r = [coord.r for coord in coords]
                    z = [coord.z for coord in coords]
                    for sign_ in [-1.0, 1.0]
                        ax.plot(sign_ .* r, z, color="black", linewidth=3)
                    end
                end
            end
        end

        # Set axes limits and remove decorations
        ax.set_xlim([-PLOTTING_MAX_R, PLOTTING_MAX_R])
        ax.set_ylim([PLOTTING_MIN_Z, PLOTTING_MAX_Z])
        ax.set_aspect("equal")
        for spine in ax.spines.values()
            spine.set_visible(false)
        end
        ax.set_xticks([])
        ax.set_yticks([])

        # Add text at top-left with the p0 progress value (use axis-relative coords)
        #label = "p\$_0\$=" * string(progress[i])
        #ax.text(0.02, 0.98, label, transform=ax.transAxes, fontsize=25, ha="left", va="top")
    end

    finalize_figure(fig, axs[1], FIG_DIR * "/path_side_by_side" * string(counter_image) * ".svg")
    GC.gc()
end

function plot_energy_path(energy_arr::Vector{Float64}, coords_arr, indep_coords_arr, neb_coords_placement_in_grad)
    GC.gc()
    global counter_image
    counter_image += 1
    # shift the energy array to have zero energy at the beginning
    energy_arr = copy(energy_arr) .- energy_arr[1]
    # get the forces on the NEB coordinates
    temp = [gradient_parallel(indep_coords) for indep_coords in indep_coords_arr]
    grad_arr = [temp_[neb_coords_placement_in_grad_] for (temp_, neb_coords_placement_in_grad_) in zip(temp, neb_coords_placement_in_grad)]
    # keep only the part of the gradient which is tangential to the path and get the coefficients for the cubic spline interpolation
    pos_arr = [pos(coords)[neb_coords_placement_in_grad_] for (coords, neb_coords_placement_in_grad_) in zip(coords_arr, neb_coords_placement_in_grad)]
    r, a, b, c, d = Float64[], Float64[], Float64[], Float64[], Float64[]
    for (pos_i, pos_i_1, grad_i, grad_i_1, energy_i, energy_i_1) in zip(pos_arr[1:end-1], pos_arr[2:end], grad_arr[1:end-1], grad_arr[2:end], energy_arr[1:end-1], energy_arr[2:end])
        τ = pos_i_1 .- pos_i
        R = norm(τ)
        τ = τ ./ R
        force_i, force_i_1 = -dot(grad_i, τ), -dot(grad_i_1, τ)
        push!(r, R)
        push!(a, -2.0*(energy_i_1-energy_i)/R/R/R-(force_i+force_i_1)/R/R)
        push!(b, 3.0*(energy_i_1-energy_i)/R/R+(2.0*force_i+force_i_1)/R)
        push!(c, -force_i)
        push!(d, energy_i)
    end

    pushfirst!(r, 0.0)
    r = cumsum(r)

    function cubic_interpolation(x)
        i = findlast(r .< x)
        x -= r[i]
        return a[i]*x*x*x + b[i]*x*x + c[i]*x + d[i]
    end

    # plot the energy with the cubic interpolation
    fig, ax = plt.subplots()
    x = range(0.001, stop=r[end]-0.001, length=1000)
    y = cubic_interpolation.(x)./4.114
    energy_arr /= 4.114
    ax.plot(x./r[end], y, color="black")
    ax.set_xlim(0.0, 1.0)
    
    # plot the energy as scatter
    ax.plot(r./r[end], energy_arr, "o", color="black")
    ax.set_xlabel("ξ", fontsize=20)
    ax.set_ylabel("F [kT]", fontsize=20)
    ax.tick_params(labelsize=20)
    ax.set_title("Energy path", fontsize=20)
    #add subtitle with the barrier energy
    ax.text(0.5, 0.02, "Barrier: "*string(round(maximum(y)-y[1], digits=2))*" kT", horizontalalignment="center", verticalalignment="center", transform=ax.transAxes, fontsize=10)
    plt.savefig(FIG_DIR * "/energy_path" * string(counter_image) * ".svg", bbox_inches="tight", pad_inches=0.5)
    plt.close("all")
    # Print the initial energy, the final energy the maximum energy and the barrier up to 2 decimals
    println("Initial energy: ", round(y[1], digits=2), " kT Final energy: ", round(y[end], digits=2), " kT Maximum energy: ", round(maximum(y), digits=2), " kT Barrier: ", round(maximum(y)-y[1], digits=2), " kT")
    # save the information to a csv
    CSV.write(FIG_DIR * "/energy_path" * string(counter_image) * ".csv", DataFrame(ξ=r./r[end], F=energy_arr))
    # also the interpolated energy
    CSV.write(FIG_DIR * "/energy_path_interpolated" * string(counter_image) * ".csv", DataFrame(ξ=x./r[end], F=y))
    GC.gc()
end