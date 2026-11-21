using Cosmology
import GadgetIO.AbstractGadgetHeader
using GadgetUnits
using Unitful

"""
    angle_in_rad(θ::Real)
    angle_in_rad(θ::Unitful.AbstractQuantity)

Converts an angle to radians. Plain numbers are interpreted as ``arcmin``.
"""
angle_in_rad(θ::Real) = θ * π / 10800
angle_in_rad(θ::Unitful.AbstractQuantity) = ustrip(u"rad", θ)

"""
    beam_in_kpc(θ_beam::Vector{Union{Real, Unitful.AbstractQuantity}},
                c::Cosmology.AbstractCosmology, z::Real)

Converts the beam FWHM from arcmin to kpc and returns half of it, i.e. the half width at half maximum in kpc.
"""
function beam_in_kpc(θ_beam::Vector{<:Union{<:Real, <:Unitful.AbstractQuantity}},
                     c::Cosmology.AbstractCosmology, z::Real)

    smooth_size = zeros(2)
    for i = 1:2
        smooth_size[i] = 0.5 * ustrip(arcmin_to_kpc(c, θ_beam[i], z))
    end

    smooth_size
end

"""
    beam_solid_angle(θ_beam::Union{T, Vector{T}}) where T<:Union{Real, Unitful.AbstractQuantity}

Solid angle in ``sr`` of a Gaussian beam with FWHM `θ_beam` (``arcmin`` if no unit is given):
``Ω_\\mathrm{beam} = π θ_\\mathrm{maj} θ_\\mathrm{min} / (4 \\ln 2)``.
A scalar `θ_beam` defines a circular beam.
"""
beam_solid_angle(θ_beam::Union{<:Real, <:Unitful.AbstractQuantity}) =
    beam_solid_angle([θ_beam, θ_beam])

function beam_solid_angle(θ_beam::Vector{<:Union{<:Real, <:Unitful.AbstractQuantity}})
    return π * angle_in_rad(θ_beam[1]) * angle_in_rad(θ_beam[2]) / (4log(2))
end


"""
    convert_Pnu_map_to_mJy_beam(map::Matrix{<:Real},
                                d_pixel::Real,
                                beam::Vector{Union{Real, Unitful.AbstractQuantity}},
                                c::Cosmology.AbstractCosmology,
                                z::Real)

Converts a map from units [W / Hz] to [mJy / beam].
The map has to be computed at the rest-frame frequency ``ν_\\mathrm{obs} (1+z)``; the flux density per pixel is
``S_ν = (1+z) P_ν / (4π D_L^2)``, scaled by the ratio of Gaussian beam to pixel solid angle.
The map is not convolved with the beam; use [`mock_radio_observation`](@ref) for that.

## Parameters:
- `map`: original map in [W / Hz].
- `d_pixel`: physical size of a pixel in ``kpc``.
- `beam`: FWHM of the beam in ``arcmin``.
- `c`: Cosmology used for conversion.
- `z`: Redshift of the image.
"""
function convert_Pnu_map_to_mJy_beam(map::Matrix{<:Real},
                                     d_pixel::Real,
                                     beam::Vector{<:Union{<:Real, <:Unitful.AbstractQuantity}},
                                     c::Cosmology.AbstractCosmology,
                                     z::Real)

    if iszero(z)
        error("Conversion does not work for redshift zero!")
    end

    # solid angles of the beam and of a pixel at the angular diameter distance
    Ω_beam = beam_solid_angle(beam)
    D_A = ustrip(u"cm", angular_diameter_dist(c, z)) / kpc
    Ω_pixel = (d_pixel / D_A)^2

    # K-corrected flux density per pixel in mJy, converted to mJy per beam
    mJy_map = map .* ((1 + z) / mJy_to_W(c, 1.0, z) * Ω_beam / Ω_pixel)

    return mJy_map
end

"""
    convert_Pnu_map_to_mJy_beam(map::Matrix{<:Real},
                                d_pixel::Real,
                                beam::Union{Real, Unitful.AbstractQuantity},
                                c::Cosmology.AbstractCosmology,
                                z::Real)

Converts a map from units [W / Hz] to [mJy / beam] for a circular beam.

## Parameters:
- `map`: original map in [W / Hz].
- `d_pixel`: physical size of a pixel in ``kpc``.
- `beam`: FWHM of the beam in ``arcmin``.
- `c`: Cosmology used for conversion.
- `z`: Redshift of the image.
"""
function convert_Pnu_map_to_mJy_beam(map::Matrix{<:Real},
                                     d_pixel::Real,
                                     beam::Union{<:Real, <:Unitful.AbstractQuantity},
                                     c::Cosmology.AbstractCosmology,
                                     z::Real)

    beam_arr = [beam, beam]
    convert_Pnu_map_to_mJy_beam(map, d_pixel, beam_arr, c, z)
end

"""
    convert_Pnu_map_to_mJy_beam(map::Matrix{<:Real},
                                d_pixel::Real,
                                beam::Union{T, Vector{T}},
                                h::AbstractGadgetHeader) where T::Union{Real, Unitful.AbstractQuantity}

Converts a map from units [W / Hz] to [mJy / beam] by using a Gadget header.

## Parameters:
- `map`: original map in [W / Hz].
- `d_pixel`: physical size of a pixel in ``kpc``.
- `beam`: FWHM of the beam in ``arcmin``.
- `h`: Gadget header of simulation
"""
function convert_Pnu_map_to_mJy_beam(map::Matrix{<:Real},
                                     d_pixel::Real,
                                     beam::Union{T, Vector{T}},
                                     h::AbstractGadgetHeader) where T<:Union{<:Real, <:Unitful.AbstractQuantity}

    convert_Pnu_map_to_mJy_beam(map, d_pixel, beam, cosmology(h), h.z)
end


"""
    synchrotron_SB_to_mJy_beam(map::Matrix{<:Real},
                               beam::Union{T, Vector{T}},
                               z::Real) where T<:Union{Real, Unitful.AbstractQuantity}

Converts a synchrotron surface brightness map `[erg/s/Hz/cm^2]` to `[mJy/beam]` for a Gaussian beam with FWHM
`beam` (``arcmin`` if no unit is given). The map has to be computed at the rest-frame frequency ``ν_\\mathrm{obs} (1+z)``.
Uses the observed intensity ``I_ν = \\int j_ν dl / (4π (1+z)^3)``, so no distance is required.
The map is not convolved with the beam; use [`mock_radio_observation`](@ref) for that.
"""
function synchrotron_SB_to_mJy_beam(map::Matrix{<:Real},
                                    beam::Union{T, Vector{T}},
                                    z::Real) where T<:Union{<:Real, <:Unitful.AbstractQuantity}

    return map .* (beam_solid_angle(beam) / (4π * (1 + z)^3) * mJy_factor)
end
