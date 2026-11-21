"""
    largest_angular_scale(ν::Real, D_min::Real; prefactor::Real=0.6)

Maximum recoverable scale ``θ_\\mathrm{MRS} ≈ 0.6 λ / D_\\mathrm{min}`` in ``arcmin`` of an interferometer
with shortest baseline `D_min` in ``m``, observing at frequency `ν` in ``Hz``
(Remijan et al. 2019, ALMA Technical Handbook, Eq. 3.28).
"""
function largest_angular_scale(ν::Real, D_min::Real; prefactor::Real=0.6)
    λ = c_light * 1.e-2 / ν
    return prefactor * λ / D_min * 10800 / π
end

"""
    baseline_transfer(k::Real, θ_MRS::Real, filter::Symbol)

Fraction of a Fourier mode with wavenumber `k` (cycles per pixel) recovered by an interferometer
with maximum recoverable scale `θ_MRS` (pixels).
- `:gaussian`: ``1 - \\exp(-2π^2 σ^2 k^2)`` with ``σ = θ_\\mathrm{MRS}/2``, i.e. ``I - I'`` for
  ``I'`` the image smoothed with a Gaussian of diameter ``θ_\\mathrm{MRS}`` (Böss et al. 2024, Sect. 6.5).
- `:sharp`: removes all modes shorter than the shortest baseline, ``k < D_\\mathrm{min}/λ = 0.6 / θ_\\mathrm{MRS}``.
- `:none`: keeps all modes.
"""
function baseline_transfer(k::Real, θ_MRS::Real, filter::Symbol)
    if filter == :gaussian
        return 1.0 - exp(-0.5π^2 * (θ_MRS * k)^2)
    elseif filter == :sharp
        return k >= 0.6 / θ_MRS ? 1.0 : 0.0
    elseif filter == :none
        return 1.0
    else
        error("Unknown baseline filter $filter. Use :gaussian, :sharp or :none.")
    end
end

"""
    baseline_filter_padding(θ_MRS::Real, filter::Symbol, image_size)

Padding in pixels that keeps the periodic FFT convolution of the baseline filter from wrapping around the map.
"""
function baseline_filter_padding(θ_MRS::Real, filter::Symbol, image_size)
    if filter == :gaussian
        return ceil(Int, 4θ_MRS)
    elseif filter == :sharp
        return maximum(image_size)
    else
        return 0
    end
end

"""
    missing_baseline_filter(image::AbstractMatrix{<:Real}, θ_MRS::Real;
                            filter::Symbol=:gaussian, border::Symbol=:zero)

Removes the large-scale emission an interferometer cannot recover because of missing short baselines.
`θ_MRS` is the maximum recoverable scale in pixels, see [`largest_angular_scale`](@ref) and [`baseline_transfer`](@ref).
For `filter=:gaussian` this returns ``I - I'``, with ``I'`` the image smoothed by a Gaussian with ``σ = θ_\\mathrm{MRS}/2``.
`border` sets how the map is padded before filtering, see [`pad_image`](@ref).
"""
function missing_baseline_filter(image::AbstractMatrix{<:Real}, θ_MRS::Real;
                                 filter::Symbol=:gaussian, border::Symbol=:zero)

    pad = baseline_filter_padding(θ_MRS, filter, size(image))

    return fourier_filter(image, (kx, ky) -> baseline_transfer(√(kx^2 + ky^2), θ_MRS, filter); pad, border)
end

"""
    missing_baseline_filter(image::AbstractMatrix{<:Real}, par::mappingParameters,
                            θ_MRS::Union{Real, Unitful.AbstractQuantity},
                            c::Cosmology.AbstractCosmology, z::Real;
                            filter::Symbol=:gaussian, border::Symbol=:zero)

Same as above, with the maximum recoverable scale `θ_MRS` given as an angle (``arcmin`` if no unit is given)
for an image placed at redshift `z`.
"""
function missing_baseline_filter(image::AbstractMatrix{<:Real}, par::mappingParameters,
                                 θ_MRS::Union{Real, Unitful.AbstractQuantity},
                                 c::Cosmology.AbstractCosmology, z::Real;
                                 filter::Symbol=:gaussian, border::Symbol=:zero)

    θ_MRS_pix = arcmin_to_kpc(c, angle_in_rad(θ_MRS) * 10800 / π, z) / par.pixelSideLength

    return missing_baseline_filter(image, θ_MRS_pix; filter, border)
end

"""
    missing_baseline_contribution(image::AbstractMatrix{<:Real}, θ_MRS::Real;
                                  filter::Symbol=:gaussian, border::Symbol=:zero)

Relative contribution ``(I - I')/I`` of the emission an interferometer recovers, per pixel.
`θ_MRS` is the maximum recoverable scale in pixels, see [`missing_baseline_filter`](@ref).
"""
function missing_baseline_contribution(image::AbstractMatrix{<:Real}, θ_MRS::Real;
                                       filter::Symbol=:gaussian, border::Symbol=:zero)

    return missing_baseline_filter(image, θ_MRS; filter, border) ./ image
end
