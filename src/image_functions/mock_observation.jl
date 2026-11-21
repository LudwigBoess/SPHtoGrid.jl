"""
    RadioTelescope

Interferometer setup for [`mock_radio_observation`](@ref).

## Fields
- `name`: telescope, band and data product.
- `ν`: observing frequency in ``Hz``.
- `D_min`: shortest baseline used for imaging in ``m``. Sets the largest recoverable scale.
- `D_max`: longest baseline used for imaging in ``m``. Sets the finest possible resolution.
- `θ_beam`: FWHM of the restoring beam in ``arcmin``.
- `σ_rms`: rms noise in ``mJy/beam`` at resolution `θ_beam`.
- `θ_PB`: FWHM of the primary beam at `ν` in ``arcmin``.
- `reference`: source of the numbers.
"""
struct RadioTelescope
    name::String
    ν::Float64
    D_min::Float64
    D_max::Float64
    θ_beam::Float64
    σ_rms::Float64
    θ_PB::Float64
    reference::String
end

"""
    RadioTelescope(; name::String, ν, D_min, D_max, θ_beam, σ_rms::Real, θ_PB=Inf, reference::String="")

Keyword constructor. Quantities can carry `Unitful` units; plain numbers are in
``Hz``, ``m`` and ``arcmin`` (for `θ_beam` and `θ_PB`).
"""
function RadioTelescope(; name::String, ν, D_min, D_max, θ_beam, σ_rms::Real, θ_PB=Inf, reference::String="")
    to_Hz(x) = x isa Unitful.AbstractQuantity ? ustrip(u"Hz", x) : Float64(x)
    to_m(x) = x isa Unitful.AbstractQuantity ? ustrip(u"m", x) : Float64(x)
    to_arcmin(x) = angle_in_rad(x) * 10800 / π
    return RadioTelescope(name, to_Hz(ν), to_m(D_min), to_m(D_max), to_arcmin(θ_beam),
                          Float64(σ_rms), to_arcmin(θ_PB), reference)
end

function Base.show(io::IO, t::RadioTelescope)
    @printf(io, "%s: ν = %.1f MHz, D = %.0f m - %.1f km, θ_beam = %.1f\", σ_rms = %.3g mJy/beam, θ_PB = %.1f', θ_MRS = %.1f'",
            t.name, t.ν * 1.e-6, t.D_min, t.D_max * 1.e-3, 60t.θ_beam, t.σ_rms, t.θ_PB, largest_angular_scale(t))
end

"""
    largest_angular_scale(t::RadioTelescope; prefactor::Real=0.6)

Maximum recoverable scale in ``arcmin`` of telescope setup `t`.
"""
largest_angular_scale(t::RadioTelescope; prefactor::Real=0.6) =
    largest_angular_scale(t.ν, t.D_min; prefactor)


"""
    beam_axes(θ_beam::Union{T, Vector{T}}) where T<:Union{Real, Unitful.AbstractQuantity}

Returns the beam FWHM along x and y in ``arcmin``.
"""
beam_axes(θ_beam::Union{<:Real, <:Unitful.AbstractQuantity}) = beam_axes([θ_beam, θ_beam])
beam_axes(θ_beam::Vector{<:Union{<:Real, <:Unitful.AbstractQuantity}}) =
    (angle_in_rad(θ_beam[1]) * 10800 / π, angle_in_rad(θ_beam[2]) * 10800 / π)

"""
    beam_pixel_size(θ_beam::Union{T, Vector{T}}, c::Cosmology.AbstractCosmology, z::Real;
                    pixels_per_beam::Real=3) where T<:Union{Real, Unitful.AbstractQuantity}

Physical pixel size in ``kpc`` that samples the minor axis of a beam with FWHM `θ_beam`
(``arcmin`` if no unit is given) with `pixels_per_beam` pixels, for an image at redshift `z`.
Use it as `pixelSideLength` in [`mappingParameters`](@ref) for maps passed to [`mock_radio_observation`](@ref).
"""
function beam_pixel_size(θ_beam::Union{T, Vector{T}}, c::Cosmology.AbstractCosmology, z::Real;
                         pixels_per_beam::Real=3) where T<:Union{<:Real, <:Unitful.AbstractQuantity}
    return arcmin_to_kpc(c, minimum(beam_axes(θ_beam)), z) / pixels_per_beam
end

"""
    beam_pixel_size(telescope::RadioTelescope, c::Cosmology.AbstractCosmology, z::Real; pixels_per_beam::Real=3)

Physical pixel size in ``kpc`` that samples the restoring beam of `telescope` with `pixels_per_beam` pixels.
"""
beam_pixel_size(telescope::RadioTelescope, c::Cosmology.AbstractCosmology, z::Real; pixels_per_beam::Real=3) =
    beam_pixel_size(telescope.θ_beam, c, z; pixels_per_beam)

"""
    primary_beam_pattern(image_size, Δθ_pixel::Real, θ_PB::Real, pointing)

Gaussian primary-beam response with FWHM `θ_PB` for a pointing at pixel position `pointing`.
`Δθ_pixel` and `θ_PB` are in ``arcmin``.
"""
function primary_beam_pattern(image_size, Δθ_pixel::Real, θ_PB::Real, pointing)
    nx, ny = image_size
    x0, y0 = isnothing(pointing) ? (0.5(nx + 1), 0.5(ny + 1)) : pointing
    return [exp(-4log(2) * ((i - x0)^2 + (j - y0)^2) * Δθ_pixel^2 / θ_PB^2) for i = 1:nx, j = 1:ny]
end

"""
    radio_noise(image_size, σ_rms::Real, transfer::Function; rng=nothing)

Gaussian noise map with rms `σ_rms` whose power spectrum follows `transfer(kx, ky)`,
so that it is correlated like the image itself.
`rng` is any random number generator accepted by `randn`, e.g. `Random.Xoshiro(seed)`.
"""
function radio_noise(image_size, σ_rms::Real, transfer::Function; rng=nothing)

    nx, ny = image_size
    white = isnothing(rng) ? randn(nx, ny) : randn(rng, Float64, nx, ny)

    noise = fourier_filter(white, (kx, ky) -> √(transfer(kx, ky)); border=:periodic)

    # variance of filtered unit white noise: mean of the filter power over all Fourier modes
    kx = fftfreq(nx)
    ky = fftfreq(ny)
    variance = sum(transfer(kx[i], ky[j]) for i = 1:nx, j = 1:ny) / (nx * ny)

    return noise .* (σ_rms / √variance)
end

"""
    mock_radio_observation(map::AbstractMatrix{<:Real}, Δθ_pixel::Real,
                           telescope::RadioTelescope, z::Real;
                           θ_beam=telescope.θ_beam, σ_rms::Real=telescope.σ_rms,
                           D_min::Real=telescope.D_min, ν::Real=telescope.ν,
                           baseline_filter::Symbol=:gaussian,
                           add_noise::Bool=true, rng=nothing,
                           primary_beam::Bool=false, pointing=nothing,
                           border::Symbol=:zero, min_pixels_per_beam::Real=3)

Mock interferometric image in ``mJy/beam`` from a synchrotron surface brightness `map` in ``erg/s/Hz/cm^2``.
The map has to be computed at the rest-frame frequency ``ν (1+z)``. `Δθ_pixel` is the pixel size in ``arcmin``.
The map has to resolve the restoring beam with at least `min_pixels_per_beam` pixels per FWHM, 
otherwise neither the beam nor the noise correlation is represented on the grid; see [`beam_pixel_size`](@ref).

1. Converts the surface brightness to flux density per beam, see [`synchrotron_SB_to_mJy_beam`](@ref).
2. Optionally attenuates the sky by a single-pointing Gaussian primary beam centred on pixel `pointing`
   (default: map centre). Without it, the image corresponds to a mosaic with uniform sensitivity.
3. Applies the interferometer response in Fourier space: the Gaussian restoring beam `θ_beam` times the loss
   of large scales from missing short baselines, see [`baseline_transfer`](@ref).
4. Adds Gaussian thermal noise with rms `σ_rms`, correlated with the same response.

## Keyword arguments
- `θ_beam`: restoring beam FWHM in ``arcmin``, or a 2-element vector for an elliptical beam along x and y.
- `σ_rms`: noise rms in ``mJy/beam``. Does not rescale with `θ_beam`.
- `D_min`, `ν`: shortest baseline in ``m`` and observing frequency in ``Hz``, set the maximum recoverable scale.
- `baseline_filter`: `:gaussian`, `:sharp` or `:none`, see [`baseline_transfer`](@ref).
- `add_noise`, `rng`: switch for the thermal noise and its random number generator.
- `border`: padding of the map before the FFT, see [`pad_image`](@ref).
- `min_pixels_per_beam`: minimum number of pixels per beam FWHM. Coarser maps raise an error.
"""
function mock_radio_observation(map::AbstractMatrix{<:Real}, Δθ_pixel::Real,
                                telescope::RadioTelescope, z::Real;
                                θ_beam=telescope.θ_beam, σ_rms::Real=telescope.σ_rms,
                                D_min::Real=telescope.D_min, ν::Real=telescope.ν,
                                baseline_filter::Symbol=:gaussian,
                                add_noise::Bool=true, rng=nothing,
                                primary_beam::Bool=false, pointing=nothing,
                                border::Symbol=:zero, min_pixels_per_beam::Real=3)

    θx, θy = beam_axes(θ_beam)

    # relative tolerance for pixel sizes taken from beam_pixel_size
    if min(θx, θy) < min_pixels_per_beam * Δθ_pixel * (1 - 1e-8)
        error(@sprintf("Restoring beam of %.1f\" spans %.2f pixels of %.2f\", needs at least %g. Map with pixels of at most %.2f\", see beam_pixel_size.",
                       60min(θx, θy), min(θx, θy) / Δθ_pixel, 60Δθ_pixel, min_pixels_per_beam, 60min(θx, θy) / min_pixels_per_beam))
    end
    θ_min_array = c_light * 1.e-2 / ν / telescope.D_max * 10800 / π
    if min(θx, θy) < θ_min_array
        @warn "Restoring beam ($(60min(θx, θy))\") is smaller than λ/D_max = $(60θ_min_array)\"." maxlog=1
    end

    # flux density per beam of the sky
    sky = synchrotron_SB_to_mJy_beam(map, [θx, θy], z)

    if primary_beam
        sky .*= primary_beam_pattern(size(map), Δθ_pixel, telescope.θ_PB, pointing)
    end

    # interferometer response: restoring beam times short-baseline filter, all in pixel units
    σx = θx / Δθ_pixel / √(8log(2))
    σy = θy / Δθ_pixel / √(8log(2))
    θ_MRS = largest_angular_scale(ν, D_min) / Δθ_pixel
    response(kx, ky) = gaussian_transfer(kx, ky, σx, σy) * baseline_transfer(√(kx^2 + ky^2), θ_MRS, baseline_filter)

    pad = max(ceil(Int, 8max(σx, σy)), baseline_filter_padding(θ_MRS, baseline_filter, size(map)))
    image = fourier_filter(sky, response; pad, border)

    if add_noise
        image .+= radio_noise(size(map), σ_rms, response; rng)
    end

    return image
end

"""
    mock_radio_observation(map::AbstractMatrix{<:Real}, par::mappingParameters,
                           telescope::RadioTelescope, c::Cosmology.AbstractCosmology, z::Real; kwargs...)

Mock interferometric image in ``mJy/beam`` for a map with mapping parameters `par` (physical ``kpc``),
placed at redshift `z` in cosmology `c`. See the method above for the keyword arguments.
"""
function mock_radio_observation(map::AbstractMatrix{<:Real}, par::mappingParameters,
                                telescope::RadioTelescope, c::Cosmology.AbstractCosmology, z::Real; kwargs...)

    if iszero(z)
        error("Mock observations need a redshift larger than zero to define the angular pixel size!")
    end

    # same angle-to-length conversion as beam_pixel_size
    Δθ_pixel = par.pixelSideLength / arcmin_to_kpc(c, 1.0, z)

    return mock_radio_observation(map, Δθ_pixel, telescope, z; kwargs...)
end

"""
    write_mock_radio_observation(filename_out::String, filename_in::String,
                                 telescope::RadioTelescope, c::Cosmology.AbstractCosmology, z::Real;
                                 rescale::Real=1.0, kwargs...)

Reads a synchrotron surface brightness image in ``erg/s/Hz/cm^2``, computes a mock observation with
[`mock_radio_observation`](@ref) and writes it to `filename_out` in ``mJy/beam``.
`rescale` multiplies the surface brightness before the noise is added. Returns the mock image.
"""
function write_mock_radio_observation(filename_out::String, filename_in::String,
                                      telescope::RadioTelescope, c::Cosmology.AbstractCosmology, z::Real;
                                      rescale::Real=1.0, kwargs...)

    image, par, snap, units = read_fits_image(filename_in)

    if units != "erg/s/Hz/cm^2"
        @warn "Input image has units $units, expected erg/s/Hz/cm^2."
    end

    mock = mock_radio_observation(rescale .* image, par, telescope, c, z; kwargs...)

    write_fits_image(filename_out, mock, par; units="mJy/beam", snap)

    return mock
end
