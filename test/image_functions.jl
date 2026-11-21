using Cosmology, Unitful

@testset "Image functions" begin

    z = 0.0231
    c = cosmology(h=0.6777, OmegaM=0.307)
    kpc_cgs = 3.085678e21
    D_A = ustrip(u"cm", angular_diameter_dist(c, z)) / kpc_cgs
    D_L = ustrip(u"cm", luminosity_dist(c, z))

    @testset "Beam conversion" begin
        # Gaussian beam solid angle
        @test SPHtoGrid.beam_solid_angle(1.0) ≈ π * (π / 10800)^2 / (4log(2)) rtol = 1e-14
        @test SPHtoGrid.beam_solid_angle([1.0, 0.5]) ≈ 0.5 * SPHtoGrid.beam_solid_angle(1.0) rtol = 1e-14

        # luminosity-distance path equals intensity path
        SB = fill(1.0e-30, 3, 3)
        d_pix = 10.0
        P = synchrotron_SB_to_luminosity(SB, d_pix)
        @test convert_Pnu_map_to_mJy_beam(P, d_pix, 1.0, c, z) ≈ synchrotron_SB_to_mJy_beam(SB, 1.0, z) rtol = 1e-12
    end

    @testset "Gaussian smoothing" begin
        N = 128
        σ = 4.0
        im = zeros(N, N)
        im[N÷2, N÷2] = 1.0
        sm = SPHtoGrid.gaussian_smooth(im, σ)
        @test sum(sm) ≈ 1.0 rtol = 1e-10
        @test sm[N÷2, N÷2] ≈ 1 / (2π * σ^2) rtol = 1e-3
    end

    @testset "Missing baselines" begin
        @test SPHtoGrid.largest_angular_scale(144.0e6, 100.0) ≈ 0.6 * 2.9979e8 / 144.0e6 / 100.0 * 10800 / π rtol = 1e-12

        N = 512
        θ_MRS = 40.0
        σ_M = 0.5θ_MRS
        σ_s = 8.0
        src = [exp(-((i - N / 2)^2 + (j - N / 2)^2) / (2σ_s^2)) for i = 1:N, j = 1:N]
        f = missing_baseline_filter(src, θ_MRS)
        # I - I' of a Gaussian source keeps σ_M² / (σ_s² + σ_M²) of the peak and no total flux
        @test f[N÷2, N÷2] ≈ σ_M^2 / (σ_s^2 + σ_M^2) rtol = 1e-6
        @test abs(sum(f)) < 1e-10 * sum(src)
        # a sharp cut at k_min = 0.6 / θ_MRS keeps exp(-2π² σ_s² k_min²) of the peak
        @test missing_baseline_filter(src, θ_MRS, filter=:sharp)[N÷2, N÷2] ≈ exp(-2π^2 * σ_s^2 * (0.6 / θ_MRS)^2) rtol = 1e-3
        @test missing_baseline_contribution(src, θ_MRS)[N÷2, N÷2] ≈ f[N÷2, N÷2] rtol = 1e-12
    end

    @testset "Synchrotron slope" begin
        α = -1.2
        I1 = [10.0^(-i / 10) for i = 1:10, j = 1:10]
        I2 = I1 .* (1.4e9 / 144.0e6)^α
        slope = synchrotron_slope(I1, I2, 144.0e6, 1.4e9)
        @test all(slope .≈ α)
        # cutoff on the second image and slope window
        slope = synchrotron_slope(I1, I2, 144.0e6, 1.4e9, cutoff=(0.0, I2[5, 1]))
        @test all(isnan, slope[5:end, :]) && all(isfinite, slope[1:4, :])
        @test all(isnan, synchrotron_slope(I1, I2, 144.0e6, 1.4e9, α_min=-1.0))
    end

    @testset "Mock radio observation" begin
        tel = RadioTelescope(name="test", ν=144.0e6, D_min=100.0, D_max=1.e6, θ_beam=1.0, σ_rms=0.5)
        N = 256
        Δθ = 0.2
        A_pix = (Δθ * π / 10800 * D_A * kpc_cgs)^2
        L = 1.0e30
        point = zeros(N, N)
        point[N÷2, N÷2] = L / A_pix
        S = (1 + z) * L / (4π * D_L^2) * 1.e26
        im = mock_radio_observation(point, Δθ, tel, z, baseline_filter=:none, add_noise=false)
        # a point source peaks at its flux density in mJy/beam
        @test maximum(im) ≈ S rtol = 1e-3

        noise = mock_radio_observation(zeros(N, N), Δθ, tel, z)
        @test std(noise) ≈ 0.5 rtol = 0.03
        @test abs(mean(noise)) < 1e-10

        par = mappingParameters(center=[0.0, 0.0, 0.0], x_size=N * Δθ * SPHtoGrid.arcmin_to_kpc(c, 1.0, z),
                                y_size=N * Δθ * SPHtoGrid.arcmin_to_kpc(c, 1.0, z), z_size=1.0, Npixels=N)
        im_par = mock_radio_observation(point, par, tel, c, z, baseline_filter=:none, add_noise=false)
        @test im_par ≈ im rtol = 1e-10

        # maps have to resolve the beam
        @test SPHtoGrid.beam_pixel_size(tel, c, z) ≈ SPHtoGrid.arcmin_to_kpc(c, 1.0, z) / 3 rtol = 1e-12
        @test_throws ErrorException mock_radio_observation(zeros(16, 16), 0.5, tel, z)
        @test size(mock_radio_observation(zeros(16, 16), 0.3, tel, z)) == (16, 16)
        pix = SPHtoGrid.beam_pixel_size(tel, c, z)
        par_beam = mappingParameters(center=[0.0, 0.0, 0.0], x_size=16pix, y_size=16pix, z_size=1.0, pixelSideLength=pix)
        @test size(mock_radio_observation(zeros(16, 16), par_beam, tel, c, z)) == (16, 16)
    end
end
