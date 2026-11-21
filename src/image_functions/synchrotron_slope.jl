"""
    synchrotron_slope(im_ν1::AbstractMatrix{<:Real}, im_ν2::AbstractMatrix{<:Real},
                      ν1::Real, ν2::Real;
                      cutoff::Union{Real, Tuple{<:Real, <:Real}}=0.0,
                      α_min::Real=-Inf, α_max::Real=Inf,
                      fill_value::Real=NaN)

Computes the synchrotron spectral index per pixel between two images at frequencies `ν1` and `ν2`,
for ``S_ν ∝ ν^α``:

``α = \\log_{10}(I_{ν_1} / I_{ν_2}) / \\log_{10}(ν_1 / ν_2)``

Both images need the same resolution and units, so that unit conversions cancel.
Pixels with ``I ≤`` `cutoff` in either image, or with a slope outside `[α_min, α_max]`, are set to `fill_value`.
A tuple `cutoff` sets separate thresholds for the two images.
"""
function synchrotron_slope(im_ν1::AbstractMatrix{<:Real}, im_ν2::AbstractMatrix{<:Real},
                           ν1::Real, ν2::Real;
                           cutoff::Union{Real, Tuple{<:Real, <:Real}}=0.0,
                           α_min::Real=-Inf, α_max::Real=Inf,
                           fill_value::Real=NaN)

    if size(im_ν1) != size(im_ν2)
        error("Images have different sizes: $(size(im_ν1)) and $(size(im_ν2))")
    end

    cut_ν1, cut_ν2 = cutoff isa Tuple ? cutoff : (cutoff, cutoff)
    log_ν = log10(ν1 / ν2)

    α = Matrix{Float64}(undef, size(im_ν1))

    @inbounds for i ∈ eachindex(α)
        if im_ν1[i] > cut_ν1 && im_ν2[i] > cut_ν2
            α_pix = log10(im_ν1[i] / im_ν2[i]) / log_ν
            α[i] = α_min <= α_pix <= α_max ? α_pix : fill_value
        else
            α[i] = fill_value
        end
    end

    return α
end

"""
    write_synchrotron_slope_image(filename_out::String,
                                  filename_ν1::String, filename_ν2::String,
                                  ν1::Real, ν2::Real;
                                  cutoff::Union{Real, Tuple{<:Real, <:Real}}=0.0,
                                  α_min::Real=-Inf, α_max::Real=Inf,
                                  fill_value::Real=NaN)

Reads two synchrotron images at frequencies `ν1` and `ν2`, computes the spectral index map with
[`synchrotron_slope`](@ref) and writes it to `filename_out`. Returns the slope map.
"""
function write_synchrotron_slope_image(filename_out::String,
                                       filename_ν1::String, filename_ν2::String,
                                       ν1::Real, ν2::Real;
                                       cutoff::Union{Real, Tuple{<:Real, <:Real}}=0.0,
                                       α_min::Real=-Inf, α_max::Real=Inf,
                                       fill_value::Real=NaN)

    im_ν1, par, snap, units_ν1 = read_fits_image(filename_ν1)
    im_ν2, par_ν2, _, units_ν2 = read_fits_image(filename_ν2)

    if units_ν1 != units_ν2
        error("Images have different units: $units_ν1 and $units_ν2")
    end
    if par.pixelSideLength != par_ν2.pixelSideLength
        error("Images have different pixel sizes: $(par.pixelSideLength) and $(par_ν2.pixelSideLength)")
    end

    α = synchrotron_slope(im_ν1, im_ν2, ν1, ν2; cutoff, α_min, α_max, fill_value)

    write_fits_image(filename_out, α, par; units="[]", snap)

    return α
end
