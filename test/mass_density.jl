"""
    mass_density_bruteforce(pos, mass, kernel, Nneighbors, boxsize, query=1:size(pos, 2))

O(N²) reference for `mass_density` at the particles `query`: smoothing length = distance to the
`Nneighbors`-th neighbour (self excluded), minimum-image distances in every dimension with
`boxsize[d] > 0`.
"""
function mass_density_bruteforce(pos, mass, kernel, Nneighbors, boxsize, query=1:size(pos, 2))
    D, N = size(pos)
    rho = zeros(length(query))
    hsml = zeros(length(query))
    r = zeros(N)
    for (q, i) in enumerate(query)
        for j = 1:N
            d2 = 0.0
            for d = 1:D
                dx = abs(Float64(pos[d, i]) - Float64(pos[d, j]))
                if d <= length(boxsize) && boxsize[d] > 0
                    dx = mod(dx, boxsize[d])
                    dx = min(dx, boxsize[d] - dx)
                end
                d2 += dx^2
            end
            r[j] = sqrt(d2)
        end
        ngb = partialsortperm(r, 1:Nneighbors+1)
        h = r[ngb[end]]
        ρ = sum(mass[j] * 𝒲(kernel, r[j] / h, 1 / h) for j in ngb)
        hsml[q] = h
        rho[q] = bias_correction(kernel, ρ, mass[i], 1 / h, Nneighbors)
    end
    return rho, hsml
end

@testset "Mass Density vs brute force" begin

    k3 = Cubic(Float64, 3)

    # clump wrapped across the corner of a unit box on top of a uniform background
    N = 3000
    clump = mod.(0.08 .* randn(3, N ÷ 2), 1.0)
    pos_clump = hcat(clump, rand(3, N - N ÷ 2))
    mass = 1.0 .+ rand(N)

    @testset "uniform, periodic" begin
        pos = rand(3, N)
        rho, hsml = mass_density(pos, mass, kernel=k3, Nneighbors=32, boxsize=ones(3))
        rho_ref, hsml_ref = mass_density_bruteforce(pos, mass, k3, 32, ones(3))
        @test hsml ≈ hsml_ref rtol = 1e-10
        @test rho ≈ rho_ref rtol = 1e-10
    end

    @testset "clump across the corner, periodic" begin
        rho, hsml = mass_density(pos_clump, mass, kernel=k3, Nneighbors=32, boxsize=ones(3))
        rho_ref, hsml_ref = mass_density_bruteforce(pos_clump, mass, k3, 32, ones(3))
        @test hsml ≈ hsml_ref rtol = 1e-10
        @test rho ≈ rho_ref rtol = 1e-10

        # coordinates outside [0, L) describe the same periodic distribution
        rho_s, hsml_s = mass_density(pos_clump .- 0.5, mass, kernel=k3, Nneighbors=32, boxsize=ones(3))
        @test hsml_s ≈ hsml_ref rtol = 1e-10
        @test rho_s ≈ rho_ref rtol = 1e-10
    end

    @testset "clump, non-periodic" begin
        rho, hsml = mass_density(pos_clump, mass, kernel=k3, Nneighbors=32)
        rho_ref, hsml_ref = mass_density_bruteforce(pos_clump, mass, k3, 32, zeros(3))
        @test hsml ≈ hsml_ref rtol = 1e-10
        @test rho ≈ rho_ref rtol = 1e-10
    end

    @testset "Float32 positions, periodic" begin
        pos32 = Float32.(pos_clump)
        rho, hsml = mass_density(pos32, Float32.(mass), kernel=k3, Nneighbors=32, boxsize=ones(3))
        rho_ref, hsml_ref = mass_density_bruteforce(pos32, Float32.(mass), k3, 32, ones(3))
        @test hsml ≈ hsml_ref rtol = 1e-5
        @test rho ≈ rho_ref rtol = 1e-5
    end

    @testset "2D, periodic" begin
        k2 = Cubic(Float64, 2)
        pos2 = rand(2, 2000)
        m2 = ones(2000)
        rho, hsml = mass_density(pos2, m2, kernel=k2, Nneighbors=16, boxsize=ones(2))
        rho_ref, hsml_ref = mass_density_bruteforce(pos2, m2, k2, 16, ones(2))
        @test hsml ≈ hsml_ref rtol = 1e-10
        @test rho ≈ rho_ref rtol = 1e-10
    end

    @testset "neighbour spheres larger than half the box" begin
        pos = rand(3, 200)
        m = ones(200)
        rho, hsml = mass_density(pos, m, kernel=k3, Nneighbors=128, boxsize=ones(3))
        rho_ref, hsml_ref = mass_density_bruteforce(pos, m, k3, 128, ones(3))
        @test maximum(hsml_ref) > 0.5
        @test hsml ≈ hsml_ref rtol = 1e-10
        @test rho ≈ rho_ref rtol = 1e-10
    end

    @testset "voids wider than the initial image margin" begin
        # dense clump in a sparse background: background particles near the faces need
        # neighbours from further across the boundary than the first image margin provides
        Nc, Nb = 199_700, 300
        pos = hcat(mod.(0.5 .+ 0.05 .* randn(3, Nc), 1.0), rand(3, Nb))
        m = ones(Nc + Nb)
        query = vcat(Nc+1:Nc+Nb, 1:200)
        rho, hsml = mass_density(pos, m, kernel=k3, Nneighbors=32, boxsize=ones(3))
        rho_ref, hsml_ref = mass_density_bruteforce(pos, m, k3, 32, ones(3), query)

        margin0 = 4 * (32 / (Nc + Nb))^(1 / 3)
        dist_face = [minimum(min.(pos[:, i], 1.0 .- pos[:, i])) for i in query]
        @test any(hsml_ref .>= margin0 .+ dist_face)
        @test hsml[query] ≈ hsml_ref rtol = 1e-10
        @test rho[query] ≈ rho_ref rtol = 1e-10
    end

    @testset "default kernel" begin
        pos = rand(3, 500)
        m = ones(500)
        rho_d, hsml_d = mass_density(pos, m, boxsize=ones(3))
        rho_c, hsml_c = mass_density(pos, m, kernel=Cubic(Float64, 3), boxsize=ones(3))
        @test rho_d == rho_c
        @test hsml_d == hsml_c
    end
end
