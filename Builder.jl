"""
    Builder module

    This module provides functions for constructing initial configuration with the geometrical elements used in FEM scheme.

"""

function circle_points(R::Float64, N::Int, h::Float64)
    theta = acos(h/R)
    dtheta = theta / (N - 1)
    return [R * sin(i * dtheta) for i in 0:N-1], [R * cos(i * dtheta) for i in 0:N-1]
end

function circle_points(R::Float64, N::Int, h_start::Float64, h_end::Float64, shift::Float64=0.0)
    theta_start = acos(h_start/R)
    theta_end = acos(h_end/R)
    dtheta = (theta_end - theta_start) / (N - 1)
    return [R * sin(theta_start + i * dtheta) for i in 0:N-1], [R * cos(theta_start + i * dtheta) + shift for i in 0:N-1]
end

function linear(r0::Float64, z0::Float64, r1::Float64, z1::Float64, N::Int)
    rs = collect(range(r0, r1, N))
    zs = collect(range(z0, z1, N))
    return rs, zs
end

function two_hemifused_vesicle_p_coord(;νₗᵥ=1.0, p₀=0.0, Rₗᵥ=50.0, νₛᵥ=1.0, m₀ₛᵥ_4π=1.0, Rₛᵥ=15.0, Rₙ=5.0, Jₛ_ₗᵥ=0.0, Jₛ_ₛᵥ=0.0)
    global counter_coordinate, counter_volume_element, counter_volume_patch

    counter_coordinate = 1
    counter_volume_element = 1
    counter_volume_patch = 1

    # elastic parameters
    κ = 14.49*4.114
    kₜ = 9.5*4.114
    Kₐ = 28.93*4.114
    h₀ = 1.51 
    # resolution control
    ds_mid = 2.0 # nm

    D = 2*h₀
    ΔA₀ₛᵥ = (2*D*Rₛᵥ)*m₀ₛᵥ_4π*4*π
    A₀ₛᵥ = 4*π*Rₛᵥ^2

    Vo_at_p1 = 4.0*π/3.0*((Rₗᵥ + h₀)^3 - Rₗᵥ^3 + (Rₛᵥ + h₀)^3 - Rₛᵥ^3)
    Vi_at_p1 = 4.0*π/3.0*(Rₗᵥ^3 - (Rₗᵥ - h₀)^3)
    
    Vo_at_m1 = 4.0*π/3.0*((Rₗᵥ + h₀)^3 - Rₗᵥ^3)
    Vi_at_m1 = 4.0*π/3.0*(Rₗᵥ^3 - (Rₗᵥ - h₀)^3 + (Rₛᵥ + h₀)^3 - Rₛᵥ^3)

    v₀_membrane_upper = (1.0+p₀)/2.0*Vo_at_p1 + (1.0 - p₀)/2.0*Vo_at_m1
    v₀ₗᵥ_membrane_lower = (1.0+p₀)/2.0*Vi_at_p1 + (1.0 - p₀)/2.0*Vi_at_m1
    v₀ₛᵥ_membrane_lower = h₀*(A₀ₛᵥ - ΔA₀ₛᵥ/4)

    v₀ₗᵥ_water = 4.0*π*(Rₗᵥ-h₀)*(Rₗᵥ-h₀)*(Rₗᵥ-h₀)/3.0*νₗᵥ
    v₀ₛᵥ_water = 4.0*π*(Rₛᵥ-h₀)*(Rₛᵥ-h₀)*(Rₛᵥ-h₀)/3.0*νₛᵥ

    # midplanes
    rmₗᵥ, zmₗᵥ = circle_points(Rₗᵥ, 30, -Rₗᵥ, sqrt(Rₗᵥ^2 - Rₙ^2), -sqrt(Rₗᵥ^2 - Rₙ^2))
    rmₛᵥ, zmₛᵥ = circle_points(Rₛᵥ, 30, Rₛᵥ, -sqrt(Rₛᵥ^2 - Rₙ^2), sqrt(Rₛᵥ^2 - Rₙ^2))
    rmₛᵥ[end], zmₛᵥ[end] = rmₗᵥ[end], zmₗᵥ[end] # connect the two vesicles

    # outer leaflets
    ruₗᵥ, zuₗᵥ = circle_points(Rₗᵥ + h₀, 31, -Rₗᵥ - h₀, sqrt(Rₗᵥ^2 - Rₙ^2) + h₀, -sqrt(Rₗᵥ^2 - Rₙ^2))
    ruₛᵥ, zuₛᵥ = circle_points(Rₛᵥ + h₀, 31, Rₛᵥ + h₀, -sqrt(Rₛᵥ^2 - Rₙ^2) + h₀, sqrt(Rₛᵥ^2 - Rₙ^2))
    ruₗᵥ, zuₗᵥ = ruₗᵥ[1:end-1], zuₗᵥ[1:end-1]
    ruₛᵥ, zuₛᵥ = ruₛᵥ[1:end-1], zuₛᵥ[1:end-1]
    ruₛᵥ[end], zuₛᵥ[end] = ruₗᵥ[end], zuₗᵥ[end] # connect the two vesicles


    # inner leaflets
    rlₗᵥ, zlₗᵥ =  circle_points(Rₗᵥ - h₀, 30, -Rₗᵥ + h₀, sqrt(Rₗᵥ^2 - Rₙ^2) - 2.0, -sqrt(Rₗᵥ^2 - Rₙ^2))
    rlₛᵥ, zlₛᵥ = circle_points(Rₛᵥ - h₀, 30, Rₛᵥ - h₀, -sqrt(Rₛᵥ^2 - Rₙ^2) + 2.0, sqrt(Rₛᵥ^2 - Rₙ^2))
    rlₗᵥ[end], zlₗᵥ[end] = Rₙ, -h₀
    rlₛᵥ[end], zlₛᵥ[end] = Rₙ, h₀

    # hemifusion
    rhm, zhm = linear(0.0, 0.0, Rₙ, 0.0, 10)
    rhu, zhu = linear(0.0, h₀, Rₙ, h₀, 10)
    rhl, zhl = linear(0.0, -h₀, Rₙ, -h₀, 10)

    plt.plot(rmₗᵥ, zmₗᵥ, "r--")
    plt.plot(rmₛᵥ, zmₛᵥ, "b--")
    plt.plot(ruₗᵥ, zuₗᵥ, "r")
    plt.plot(ruₛᵥ, zuₛᵥ, "b")
    plt.plot(rlₗᵥ, zlₗᵥ, "r")
    plt.plot(rlₛᵥ, zlₛᵥ, "b")
    plt.plot(rhm, zhm, "g--")
    plt.plot(rhu, zhu, "g")
    plt.plot(rhl, zhl, "g")
    plt.axis("equal")
    plt.savefig("check.png", dpi=300)
    plt.close("all")

    # reverse the order of the coordinates of the larger vesicle 
    rmₗᵥ, zmₗᵥ = reverse(rmₗᵥ), reverse(zmₗᵥ)
    ruₗᵥ, zuₗᵥ = reverse(ruₗᵥ), reverse(zuₗᵥ)
    rlₗᵥ, zlₗᵥ = reverse(rlₗᵥ), reverse(zlₗᵥ)

    # create the actual coordinates
    # create the actual coordinates
    coords_ml = [MidplaneCoordinate(rmₗᵥ[i], zmₗᵥ[i]) for i in 1:length(rmₗᵥ)-1]
    push!(coords_ml, MidplaneCoordinate(rmₗᵥ[end], zmₗᵥ[end], fixed_r=true))
    coords_ul = [SurfaceCoordinate(ruₗᵥ[i], zuₗᵥ[i]) for i in 1:length(ruₗᵥ)-1]
    push!(coords_ul, SurfaceCoordinate(ruₗᵥ[end], zuₗᵥ[end], fixed_r=true))
    coords_ll = [SurfaceCoordinate(rlₗᵥ[i], zlₗᵥ[i]) for i in 1:length(rlₗᵥ)-1]
    push!(coords_ll, SurfaceCoordinate(rlₗᵥ[end], zlₗᵥ[end], fixed_r=true))
    coords_ms = [MidplaneCoordinate(rmₛᵥ[i], zmₛᵥ[i]) for i in 2:length(rmₛᵥ)-1]
    push!(coords_ms, coords_ml[1]) # connect the two vesicles
    pushfirst!(coords_ms, MidplaneCoordinate(rmₛᵥ[1], zmₛᵥ[1], fixed_r=true))
    coords_us = [SurfaceCoordinate(ruₛᵥ[i], zuₛᵥ[i]) for i in 2:length(ruₛᵥ)-1]
    push!(coords_us, coords_ul[1]) # connect the two vesicles
    pushfirst!(coords_us, SurfaceCoordinate(ruₛᵥ[1], zuₛᵥ[1], fixed_r=true))
    coords_ls = [SurfaceCoordinate(rlₛᵥ[i], zlₛᵥ[i]) for i in 2:length(rlₛᵥ)]
    pushfirst!(coords_ls, SurfaceCoordinate(rlₛᵥ[1], zlₛᵥ[1], fixed_r=true))
    coords_hm = [MidplaneCoordinate(rhm[i], zhm[i]) for i in 2:length(rhm)-1]
    push!(coords_hm, coords_ml[1])
    pushfirst!(coords_hm, MidplaneCoordinate(rhm[1], zhm[1], fixed_r=true))
    coords_hu = [SurfaceCoordinate(rhu[i], zhu[i]) for i in 2:length(rhu)-1]
    push!(coords_hu, coords_ls[end])
    pushfirst!(coords_hu, SurfaceCoordinate(rhu[1], zhu[1], fixed_r=true))
    coords_hl = [SurfaceCoordinate(rhl[i], zhl[i]) for i in 2:length(rhl)-1]
    push!(coords_hl, coords_ll[1])
    pushfirst!(coords_hl, SurfaceCoordinate(rhl[1], zhl[1], fixed_r=true))

    # create the patches
    patch_u = LeafletPatch(κ, 0.0, 0.0, kₜ, Kₐ, h₀, constrain_v = true, v₀=v₀_membrane_upper)
    patch_ll = LeafletPatch(κ, 0.0, Jₛ_ₗᵥ, kₜ, Kₐ, h₀, constrain_v = true, v₀=v₀ₗᵥ_membrane_lower)
    patch_ls = LeafletPatch(κ, 0.0, Jₛ_ₛᵥ, kₜ, Kₐ, h₀, constrain_v = true, v₀=v₀ₛᵥ_membrane_lower)
    #patch_hf_area = AreaPatch(Rₙ)
    patch_water_l = WaterPatch(v₀ₗᵥ_water)
    patch_water_s = WaterPatch(v₀ₛᵥ_water)

    # make the remeshing patches
    s_vesicle_rem_patch = RemeshingPatch(coords_us, coords_ms, coords_ls, ds_mid, patch_u, patch_ls, nothing, patch_water_s, fixed_midplane_z=false)
    l_vesicle_rem_patch = RemeshingPatch(coords_ul, coords_ml, coords_ll, ds_mid, patch_u, patch_ll, nothing, patch_water_l, fixed_midplane_z=false)
    hemifusion_rem_patch = RemeshingPatch(coords_hu, coords_hm, coords_hl, 1.0, patch_ls, patch_ll, patch_water_s, patch_water_l, fixed_midplane_z=false)

    return remesh([s_vesicle_rem_patch, l_vesicle_rem_patch, hemifusion_rem_patch])
end
