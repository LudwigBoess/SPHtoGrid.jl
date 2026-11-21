"""
    mass_density(pos::Matrix{<:Real}, mass::Vector{<:Real};
                 kernel::AbstractSPHKernel=Cubic(Float64, 3),
                 Nneighbors::Integer=32,
                 boxsize::Vector{<:Real}=zeros(3),
                 verbose::Bool=false)

Compute the density of an arbitrary particle distribution using the SPH method.
Neighbor searches run multithreaded on a KDTree. Periodic boundaries are handled by adding the
periodic images of the particles within a margin of the box faces; the margin grows until the
neighbor sphere of every particle lies inside the imaged region. Particles whose neighbor sphere
reaches half the box size are computed with a periodic BallTree instead.
The density is computed in input units, so additional unit conversion to cgs units is required, if input units are not cgs.

## Arguments:
- `pos`: particle position in physical code units.
- `mass`: particle mass in physical code units.

## Keyword Arguments
- `kernel::AbstractSPHKernel=Cubic(Float64, 3)`: SPH kernel to use for the density estimate. Works with any kernel from [SPHKernels.jl](https://github.com/LudwigBoess/SPHKernels.jl).
- `Nneighbors::Integer=32`: Number of neighboring particles to use for the density estimate.
- `boxsize::Vector{<:Real}=zeros(3)`: Boxsize in each dimension. Dimensions with `boxsize > 0` are periodic, dimensions with zero (or missing) entries are not. All zeros means non-periodic boundary conditions.
- `verbose::Bool=false`: If set to true gives progress reports and progress bar.

## Returns
- `rho`:  mass density at particle position in input units.
- `hsml`: smoothing length of each particle in input units.

## Mapping settings
- weight function: [`part_weight_physical`](@ref)
- reduce image: `false`
"""
function mass_density(pos::Matrix{<:Real}, mass::Vector{<:Real};
                      kernel::AbstractSPHKernel=SPHKernels.Cubic(Float64, 3),
                      Nneighbors::Integer=32,
                      boxsize::Vector{<:Real}=zeros(3),
                      verbose::Bool=false)

    D, N = size(pos)
    Nneighbors + 1 <= N || throw(ArgumentError("Nneighbors + 1 = $(Nneighbors+1) exceeds the number of particles $N"))

    box = [d <= length(boxsize) ? Float64(boxsize[d]) : 0.0 for d = 1:D]

    if all(iszero, box)
        println("Non-periodic box")
    else
        println("Periodic box")
    end

    return mass_density_kdtree(Val(D), pos, mass, kernel, Nneighbors, box, verbose)
end

"""
    wrap_periodic(x, L)

Position `x` mapped into `[0, L)`.
"""
@inline function wrap_periodic(x::T, L::T) where {T}
    y = mod(x, L)
    return y < L ? y : zero(T)
end

"""
    periodic_images(x, L, periodic, margin, ::Val{D})

Positions `x` (`D × N`, inside the box) followed by all periodic images that land within `margin`
of the box faces, shifting only along the `periodic` dimensions. Returns the source particle of
every image and the extended position matrix.
"""
function periodic_images(x::Matrix{T}, L, periodic, margin, ::Val{D}) where {T, D}

    N = size(x, 2)

    shifts = vec(collect(Iterators.product(ntuple(_ -> -1:1, Val(D))...)))
    filter!(s -> any(!iszero, s) && all(d -> s[d] == 0 || periodic[d], 1:D), shifts)

    # a shift of +1 moves particles near the lower face beyond the upper face and vice versa
    has_image(i, s) = all(d -> s[d] == 0 || (s[d] == 1 ? x[d, i] < margin : x[d, i] > L[d] - margin), 1:D)

    counts = zeros(Int, N)
    @threads for i = 1:N
        for s in shifts
            counts[i] += has_image(i, s)
        end
    end
    offsets = cumsum(counts) .- counts

    Nimg = sum(counts)
    src = Vector{Int}(undef, Nimg)
    x_img = Matrix{T}(undef, D, N + Nimg)
    x_img[:, 1:N] .= x

    @threads for i = 1:N
        k = offsets[i]
        for s in shifts
            has_image(i, s) || continue
            k += 1
            src[k] = i
            for d = 1:D
                x_img[d, N+k] = x[d, i] + s[d] * L[d]
            end
        end
    end

    return src, x_img
end

"""
    knn_density!(rho, hsml, todo, x, mass, tree, src, kernel, Nneighbors, ::Val{D}, verbose)

Smoothing length and density of the particles in `todo`, querying `tree` at the positions `x`.
Tree indices beyond the number of particles are periodic images of particle `src[idx - N]`.
"""
function knn_density!(rho, hsml, todo, x, mass, tree, src, kernel, Nneighbors, ::Val{D}, verbose) where {D}

    N = size(x, 2)
    k = Nneighbors + 1

    # point and distance types of the tree, so queries stay static and type stable
    V = eltype(tree.data)
    point(i) = V(ntuple(d -> x[d, i], Val(D)))
    R = eltype(knn(tree, point(first(todo)), 1)[2])

    chunks = collect(Iterators.partition(todo, max(1, cld(length(todo), 16nthreads()))))

    if verbose
        println("Running SPH density loop on $(nthreads()) threads")
        p = Progress(length(todo))
        p_lock = ReentrantLock()
    end

    @sync for chunk in chunks
        Threads.@spawn begin
            idxs = Vector{Int}(undef, k)
            rᵢⱼ = Vector{R}(undef, k)

            for i in chunk
                knn!(idxs, rᵢⱼ, tree, point(i), k)

                # the distance to the Nneighbors-th neighbor is the smoothing length
                hᵢ = Float64(maximum(rᵢⱼ))
                h_inv = 1 / hᵢ

                ρᵢ = 0.0
                @inbounds for j = 1:k
                    jsrc = idxs[j] <= N ? idxs[j] : src[idxs[j]-N]
                    ρᵢ += mass[jsrc] * 𝒲(kernel, rᵢⱼ[j] * h_inv, h_inv)
                end

                hsml[i] = hᵢ

                # Corrects the density estimate for the kernel bias
                # See Dehnen&Aly 2012, eq. 18+19
                rho[i] = bias_correction(kernel, ρᵢ, mass[i], h_inv, Nneighbors)
            end

            if verbose
                lock(p_lock) do
                    next!(p, step=length(chunk))
                end
            end
        end
    end
end

"""
    mass_density_kdtree(::Val{D}, pos, mass, kernel, Nneighbors, box, verbose)

KDTree implementation of [`mass_density`](@ref) for `D`-dimensional positions.
"""
function mass_density_kdtree(::Val{D}, pos, mass, kernel, Nneighbors, box, verbose) where {D}

    T = float(eltype(pos))
    N = size(pos, 2)
    periodic = ntuple(d -> box[d] > 0, Val(D))
    L = ntuple(d -> T(box[d]), Val(D))

    # positions inside the box along periodic dimensions
    x = Matrix{T}(undef, D, N)
    @threads for i = 1:N
        for d = 1:D
            x[d, i] = periodic[d] ? wrap_periodic(T(pos[d, i]), L[d]) : T(pos[d, i])
        end
    end

    rho = Vector{Float64}(undef, N)
    hsml = Vector{Float64}(undef, N)

    if !any(periodic)
        verbose && println("Building KDTree")
        tree = KDTree(x)
        knn_density!(rho, hsml, 1:N, x, mass, tree, Int[], kernel, Nneighbors, Val(D), verbose)
        return rho, hsml
    end

    L_min = minimum(Float64(L[d]) for d = 1:D if periodic[d])

    # image margins: four mean neighbor-sphere sizes, doubled up to half the box
    extent = [periodic[d] ? Float64(L[d]) : max(Float64(maximum(view(x, d, :)) - minimum(view(x, d, :))), eps()) for d = 1:D]
    margins = [min(4 * (Nneighbors * prod(extent) / N)^(1 / D), L_min / 2)]
    while margins[end] < L_min / 2
        push!(margins, min(2margins[end], L_min / 2))
    end

    todo = collect(1:N)
    for margin in margins
        verbose && println("Building KDTree with periodic images within $margin of the box faces")
        src, x_img = periodic_images(x, L, periodic, T(margin), Val(D))
        tree = KDTree(x_img)
        x_img = nothing

        knn_density!(rho, hsml, todo, x, mass, tree, src, kernel, Nneighbors, Val(D), verbose)
        tree = nothing

        filter!(i -> !covered_by_images(x, i, hsml[i], L, periodic, margin, L_min), todo)
        isempty(todo) && return rho, hsml
    end

    verbose && println("Computing $(length(todo)) particles with a periodic BallTree")
    periods = [periodic[d] ? Float64(L[d]) : Inf for d = 1:D]
    tree = BallTree(x, PeriodicEuclidean(periods))
    knn_density!(rho, hsml, todo, x, mass, tree, Int[], kernel, Nneighbors, Val(D), verbose)

    return rho, hsml
end

"""
    covered_by_images(x, i, h, L, periodic, margin, L_min)

True if the neighbor sphere of radius `h` around particle `i` lies inside the region imaged with
`margin` and is smaller than half the box, so no particle appears twice in it. The neighbor
search for such a particle is exact.
"""
@inline function covered_by_images(x, i, h, L, periodic, margin, L_min)
    h < L_min / 2 || return false
    for d in eachindex(periodic)
        periodic[d] || continue
        h < margin + min(x[d, i], L[d] - x[d, i]) || return false
    end
    return true
end
