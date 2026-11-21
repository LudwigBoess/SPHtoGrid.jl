"""
    pad_image(image::AbstractMatrix{<:Real}, pad::Integer, border::Symbol)

Pads `image` by `pad` pixels on every side.
`border` selects the fill: `:zero` (empty sky outside the map), `:replicate` (edge values repeated)
or `:periodic` (no padding, the map is treated as periodic).
"""
function pad_image(image::AbstractMatrix{<:Real}, pad::Integer, border::Symbol)

    if border == :periodic || pad == 0
        return Float64.(image), 0
    end

    nx, ny = size(image)
    padded = zeros(Float64, nx + 2pad, ny + 2pad)

    if border == :zero
        padded[pad+1:pad+nx, pad+1:pad+ny] .= image
    elseif border == :replicate
        @inbounds for j = 1:ny+2pad, i = 1:nx+2pad
            padded[i, j] = image[clamp(i - pad, 1, nx), clamp(j - pad, 1, ny)]
        end
    else
        error("Unknown border mode $border. Use :zero, :replicate or :periodic.")
    end

    return padded, pad
end

"""
    fourier_filter(image::AbstractMatrix{<:Real}, transfer::Function;
                   pad::Integer=0, border::Symbol=:zero)

Multiplies the Fourier transform of `image` with `transfer(kx, ky)` and transforms back.
`kx` and `ky` are wavenumbers in cycles per pixel.
The image is padded by `pad` pixels with fill mode `border` (see [`pad_image`](@ref)) and cropped afterwards.
"""
function fourier_filter(image::AbstractMatrix{<:Real}, transfer::Function;
                        pad::Integer=0, border::Symbol=:zero)

    padded, pad = pad_image(image, pad, border)
    nx, ny = size(padded)

    f = rfft(padded)
    kx = rfftfreq(nx)
    ky = fftfreq(ny)

    @inbounds for j = 1:ny, i = 1:length(kx)
        f[i, j] *= transfer(kx[i], ky[j])
    end

    filtered = irfft(f, nx)

    return filtered[pad+1:pad+size(image, 1), pad+1:pad+size(image, 2)]
end

"""
    gaussian_transfer(kx, ky, σx, σy)

Fourier transform of a unit-integral Gaussian with standard deviations `σx`, `σy` in pixels,
at wavenumbers `kx`, `ky` in cycles per pixel.
"""
gaussian_transfer(kx, ky, σx, σy) = exp(-2π^2 * ((σx * kx)^2 + (σy * ky)^2))

"""
    gaussian_smooth(image::AbstractMatrix{<:Real}, σ::Union{Real, Vector{<:Real}};
                    border::Symbol=:zero, truncate::Real=8.0)

Convolves `image` with a unit-integral Gaussian with standard deviation `σ` in pixels.
A vector `σ` gives separate widths along x and y.
The map is padded by `truncate * σ` pixels with fill mode `border` (see [`pad_image`](@ref)).
"""
function gaussian_smooth(image::AbstractMatrix{<:Real}, σ::Union{Real, Vector{<:Real}};
                         border::Symbol=:zero, truncate::Real=8.0)

    σx, σy = length(σ) == 1 ? (σ[1], σ[1]) : (σ[1], σ[2])
    pad = ceil(Int, truncate * max(σx, σy))

    return fourier_filter(image, (kx, ky) -> gaussian_transfer(kx, ky, σx, σy); pad, border)
end
