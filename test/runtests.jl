using Downloads
using Statistics

@info "downloading test data..."
Downloads.download("http://www.usm.uni-muenchen.de/~lboess/SPHtoGrid/snap_sedov", "./snap_sedov")
Downloads.download("http://www.usm.uni-muenchen.de/~lboess/SPHtoGrid/snap_cutout_072", "./snap_cutout_072")

@info "done"

using Distributed
addprocs(2)

@everywhere using SPHtoGrid, Test, DelimitedFiles, SPHKernels, GadgetIO, GadgetUnits, DiffusiveShockAccelerationModels

@testset "SPHtoGrid" begin

    @testset "Smac utility" begin

        @test_nowarn write_smac1_par("./")

        filename = joinpath(dirname(@__FILE__), "Smac1.pix")
        info = read_smac1_binary_info(filename)

        @test info.snap == 140

        image = read_smac1_binary_image(filename)
        @test length(image[:, 1]) == 128
        @test image[1, 1] ≈ 0.000120693

        @test_nowarn write_smac1_par("./")


        @test_nowarn write_smac2_par(1.0, 1.0, 1.0, 1.0, 1.0, 1.0,
            1.0, 1.0, 1024,
            "", "", "")
    end

    @testset "SPH mappingParameters" begin

        @test_throws ErrorException("Giving a center position requires extent in x, y and z direction.") mappingParameters()

        @test_throws ErrorException("Please specify pixelSideLength or number of pixels!") mappingParameters(center = [0.0, 0.0, 0.0],
            x_lim = [-1.0, 1.0],
            y_lim = [-1.0, 1.0],
            z_lim = [-1.0, 1.0])

        @test_nowarn mappingParameters(center = [0.0, 0.0, 0.0],
            x_lim = [-1.0, 1.0],
            y_lim = [-1.0, 1.0],
            z_lim = [-1.0, 1.0],
            Npixels = 100)

        @test_nowarn mappingParameters(center = [0.0, 0.0, 0.0],
            x_lim = [-1.0, 1.0],
            y_lim = [-1.0, 1.0],
            z_lim = [-1.0, 1.0],
            pixelSideLength = 0.2)
    end

    @testset "Filter particles" begin

        par = mappingParameters(center = [3.0, 3.0, 3.0],
            x_size = 6.0, y_size = 6.0, z_size = 6.0,
            Npixels = 500)

        x = zeros(3, 2)
        x[:, 1] = [1.0, 1.0, 1.0]
        x[:, 2] = [-5.0, -1.0, 1.0]

        hsml = [0.5, 0.5]

        p_in_image = filter_particles_in_image(x, par)

        @test p_in_image[1] == true
        @test p_in_image[2] == false

    end

    @testset "Shift particles" begin

        par = mappingParameters(center = [1.0, 1.0, 1.0],
            x_size = 6.0, y_size = 6.0, z_size = 6.0,
            Npixels = 500)

        x = zeros(3, 2)
        x[:, 1] = [1.0, 1.0, 1.0]
        x[:, 2] = [-3.0, -1.0, 1.0]

        hsml = [0.5, 0.5]

        x, par2 = SPHtoGrid.center_particles(x, par)

        @test x[:, 1] ≈ [0.0, 0.0, 0.0]
        @test x[:, 2] ≈ [-4.0, -2.0, 0.0]

        @test par.center == [1.0, 1.0, 1.0]
        @test par2.center == [0.0, 0.0, 0.0]

    end

    @testset "Rotate particles" begin

        # matrix no rotation
        x_rand = rand(3, 10)
        x_out = rotate_3D(x_rand, 0.0, 0.0, 0.0)
        @test x_out ≈ x_rand

        # inplace
        rotate_3D!(x_out, 0.0, 0.0, 0.0)
        @test x_out ≈ x_rand

        # inplace with a real (non-identity) rotation must mutate the
        # passed array in place (Correctness issue C8)
        x_buf = copy(x_rand)
        ref   = rotate_3D(x_rand, 30.0, 45.0, 60.0)
        ret   = rotate_3D!(x_buf, 30.0, 45.0, 60.0)
        @test x_buf ≈ ref          # the caller's buffer was mutated
        @test ret  === x_buf       # returns the same array

        # project along axis 1 (yz-plane) must process all particles,
        # not only the first 3 columns (Correctness issue C9)
        x_in1 = Float64[1 2 3 4 5
                        6 7 8 9 10
                        11 12 13 14 15]
        x_out1 = project_along_axis(x_in1, 1)
        @test x_out1 ≈ [6.0 7.0 8.0 9.0 10.0
                        11.0 12.0 13.0 14.0 15.0
                        1.0 2.0 3.0 4.0 5.0]

        # project along axis
        x_in = [1.0 1.0
                1.0 1.0
                0.0 0.0]

        # along z-axis should not change anything
        x_out = project_along_axis(x_in, 3)

        @test x_out ≈ x_in

        # along y-axis
        x_out = project_along_axis(x_in, 2)

        # @test x_out ≈ copy(transpose([ 1.0 0.0 1.0
        #                                 1.0 0.0 1.0 ]))

        @test x_out ≈ [1.0 1.0
            0.0 0.0
            1.0 1.0]

        # along x-axis
        x_out = project_along_axis(x_in, 2)

        @test x_out ≈ copy(transpose([1.0 0.0 1.0
            1.0 0.0 1.0]))
    end

    @testset "Indices" begin 

        Npixels = 128

        @testset "2D" begin
            indices = Vector{Int64}(undef, Npixels^2)
            count = 1
            for i = 0:Npixels-1, j = 0:Npixels-1
                idx = SPHtoGrid.calculate_index(i, j, Npixels)
                indices[idx] = count
                count += 1
            end

            @test indices == collect(1:Npixels^2)
        end

        @testset "3D" begin
            indices = Vector{Int64}(undef, Npixels^3)
            count = 1
            for i = 0:Npixels-1, j = 0:Npixels-1, k = 0:Npixels-1
                idx = SPHtoGrid.calculate_index(i, j, k, Npixels, Npixels)
                indices[idx] = count
                count += 1
            end
            
            @test indices == collect(1:Npixels^3)
        end
    end

    @testset "Non-square maps" begin

        @testset "mappingParameters per-axis Npixels" begin
            # non-square in the x/y plane; pixels stay square
            par = mappingParameters(x_lim=[-4.0, 4.0],   # Lx = 8
                                    y_lim=[-2.0, 2.0],   # Ly = 4
                                    z_lim=[-1.0, 1.0],   # Lz = 2
                                    pixelSideLength=0.1)
            @test par.Npixels == [80, 40, 20]
            @test par.pixelSideLength ≈ 0.1

            # Npixels sets resolution along the largest in-plane extent
            par2 = mappingParameters(x_lim=[-4.0, 4.0],  # Lx = 8 (largest)
                                     y_lim=[-2.0, 2.0],  # Ly = 4
                                     z_lim=[-2.0, 2.0],  # Lz = 4
                                     Npixels=80)
            @test par2.pixelSideLength ≈ 8.0 / 80
            @test par2.Npixels == [80, 40, 40]

            # square case unchanged
            par3 = mappingParameters(center=[0.0, 0.0, 0.0],
                                     x_size=6.0, y_size=6.0, z_size=6.0, Npixels=100)
            @test par3.Npixels == [100, 100, 100]

            # non-square must no longer warn
            @test_nowarn mappingParameters(x_lim=[-4.0, 4.0], y_lim=[-2.0, 2.0],
                                           z_lim=[-2.0, 2.0], Npixels=80)
        end

        @testset "Index bijection" begin
            Nx, Ny = 5, 8
            seen = falses(Nx * Ny)
            for i = 0:Nx-1, j = 0:Ny-1
                idx = SPHtoGrid.calculate_index(i, j, Ny)   # stride = Ny (inner axis)
                @test 1 <= idx <= Nx * Ny
                @test !seen[idx]
                seen[idx] = true
            end
            @test all(seen)

            Nx, Ny, Nz = 4, 5, 7
            seen3 = falses(Nx * Ny * Nz)
            for i = 0:Nx-1, j = 0:Ny-1, k = 0:Nz-1
                idx = SPHtoGrid.calculate_index(i, j, k, Ny, Nz)  # strides = (Ny, Nz)
                @test 1 <= idx <= Nx * Ny * Nz
                @test !seen3[idx]
                seen3[idx] = true
            end
            @test all(seen3)
        end

        # asymmetric particles used by the symmetry checks below
        pos_ns  = [ 1.3 -2.1  0.4  2.9 -3.0
                    0.7 -1.2  1.5 -0.3  0.9
                    0.0  0.0  0.0  0.0  0.0 ]
        hsml_ns = [0.6, 0.9, 0.4, 0.7, 0.5]
        mass_ns = [1.0, 2.0, 0.5, 1.5, 0.8]
        rho_ns  = ones(5)
        binq_ns = [3.0, 1.0, 2.0, 4.0, 0.5]

        @testset "2D transpose symmetry" begin
            k = Cubic(2)

            parA = mappingParameters(x_lim=[-4.0, 4.0], y_lim=[-2.0, 2.0], z_lim=[-4.0, 4.0],
                                     pixelSideLength=0.1)
            @test parA.Npixels[1] == 80 && parA.Npixels[2] == 40

            imgA = sphMapping(pos_ns, hsml_ns, mass_ns, rho_ns, binq_ns, rho_ns;
                              param=parA, kernel=k, show_progress=false,
                              parallel=false, calc_mean=true)
            @test size(imgA) == (80, 40, 1)
            @test !any(isnan, imgA)

            # swap x <-> y in both the geometry and the particle coordinates:
            # the output must transpose exactly
            posT = copy(pos_ns)
            posT[1, :] .= pos_ns[2, :]
            posT[2, :] .= pos_ns[1, :]
            parB = mappingParameters(x_lim=[-2.0, 2.0], y_lim=[-4.0, 4.0], z_lim=[-4.0, 4.0],
                                     pixelSideLength=0.1)
            @test parB.Npixels[1] == 40 && parB.Npixels[2] == 80

            imgB = sphMapping(posT, hsml_ns, mass_ns, rho_ns, binq_ns, rho_ns;
                              param=parB, kernel=k, show_progress=false,
                              parallel=false, calc_mean=true)
            @test size(imgB) == (40, 80, 1)
            @test imgB[:, :, 1] ≈ permutedims(imgA[:, :, 1], (2, 1))
        end

        @testset "2D threaded == serial" begin
            k   = Cubic(2)
            par = mappingParameters(x_lim=[-4.0, 4.0], y_lim=[-2.0, 2.0], z_lim=[-4.0, 4.0],
                                    pixelSideLength=0.1)
            s = sphMapping(pos_ns, hsml_ns, mass_ns, rho_ns, binq_ns, rho_ns; param=par,
                           kernel=k, show_progress=false, parallel=false, threaded=false)
            t = sphMapping(pos_ns, hsml_ns, mass_ns, rho_ns, binq_ns, rho_ns; param=par,
                           kernel=k, show_progress=false, parallel=false, threaded=true)
            @test s ≈ t
        end

        @testset "3D non-cube mass conservation" begin
            k   = Cubic(3)
            par = mappingParameters(x_lim=[-64.0, 64.0],   # Lx = 128
                                    y_lim=[-32.0, 32.0],   # Ly = 64
                                    z_lim=[-96.0, 96.0],   # Lz = 192
                                    pixelSideLength=0.64)
            @test par.Npixels == [200, 100, 300]

            pos  = reshape([0.0101, -0.001, 0.001], 3, 1)
            hsml = [5.0]
            mass = [3.0]
            rho  = [1.0]
            w    = part_weight_physical(1, par, 1)

            mp = sphMapping(pos, hsml, mass, rho, rho, w; param=par, kernel=k,
                            dimensions=3, reduce_image=false, show_progress=false,
                            parallel=false)
            @test size(mp) == (200, 100, 300)

            Vpix = par.pixelSideLength^3
            @test sum(mass) ≈ Vpix * sum(mp)
        end

        @testset "3D transpose symmetry" begin
            k = Cubic(3)
            pos  = [ 2.0 -3.0
                     1.0  0.5
                    -1.0  2.0 ]
            hsml = [2.0, 1.5]
            mass = [1.0, 2.0]
            rho  = ones(2)
            binq = [1.0, 1.0]

            parA = mappingParameters(x_lim=[-8.0, 8.0], y_lim=[-4.0, 4.0], z_lim=[-6.0, 6.0],
                                     pixelSideLength=0.5)
            parB = mappingParameters(x_lim=[-4.0, 4.0], y_lim=[-8.0, 8.0], z_lim=[-6.0, 6.0],
                                     pixelSideLength=0.5)
            posT = copy(pos)
            posT[1, :] .= pos[2, :]
            posT[2, :] .= pos[1, :]

            A = sphMapping(pos,  hsml, mass, rho, binq, rho; param=parA, kernel=k,
                           dimensions=3, show_progress=false, parallel=false)
            B = sphMapping(posT, hsml, mass, rho, binq, rho; param=parB, kernel=k,
                           dimensions=3, show_progress=false, parallel=false)
            @test size(A) == (32, 16, 24)
            @test size(B) == (16, 32, 24)
            @test B ≈ permutedims(A, (2, 1, 3))
        end
    end

    @testset "SPH Mapping" begin

        @info "SPH Mapping tests take a while..."

        @info "Data read-in."

        # reference images
        T_ref, par, snap, units   = read_fits_image("sedov_T_reference.fits")
        rho_ref, par, snap, units = read_fits_image("sedov_rho_reference.fits")

        # sedov reference snapshot
        fi = "snap_sedov"

        # kernel definition
        k = WendlandC4(2)

        # read header and find units
        h = read_header(fi)
        GU = GadgetPhysical(xH=0.752)

        blocks = ["POS", "MASS", "HSML", "RHO", "U"]
        data = Dict(block => read_block(fi, block, parttype=0) for block ∈ blocks)

        # convert to physical code units for mapping
        pos  = data["POS"]  .* GU.x_physical
        hsml = data["HSML"] .* GU.x_physical
        rho  = data["RHO"]  .* GU.rho_physical
        mass = data["MASS"] .* GU.m_physical

        rho_gcm3 = data["RHO"]  .* GU.rho_cgs
        m_cgs    = data["MASS"] .* GU.m_cgs
        T = data["U"] .* GU.T_K


        Npart = length(m_cgs)

        center = ones(3) .* 0.5h.boxsize * GU.x_physical
        xy_size = 0.9h.boxsize * GU.x_physical
        z_size = 0.9h.boxsize * GU.x_physical

        # define mapping parameters
        par = mappingParameters(center=center .* GU.x_physical,
            x_size=xy_size,
            y_size=xy_size,
            z_size=z_size,
            Npixels=256,
            boxsize=h.boxsize * GU.x_physical)

        snap = 50

        @testset "2D" begin
            
            kernel = WendlandC6(2)

            @testset "Single core" begin
                @testset "rho" begin 
                    image_prefix = "sedov_rho"
                    weights = part_weight_physical(length(hsml), par, GU.x_cgs)
                    map_it(pos, hsml, mass, rho, rho_gcm3, weights, kernel=k, units="g/cm^2", param=par,
                        reduce_image=false, parallel=false;
                        snap, image_prefix)

                    image, par, snap, units = read_fits_image("sedov_rho.xy.fits")

                    @test image ≈ rho_ref
                end

                @testset "T" begin
                    image_prefix = "sedov_T"
                    map_it(pos, hsml, mass, rho, T, rho, kernel=k, units="K", param=par,
                        reduce_image=true, parallel=false;
                        snap, image_prefix)

                    image, par, snap, units = read_fits_image("sedov_T.xy.fits")

                    @test image ≈ T_ref
                end
            end


            @testset "Multi core" begin
            
                @testset "rho" begin
                    image_prefix = "sedov_rho"
                    weights = part_weight_physical(length(hsml), par, GU.x_cgs)
                    map_it(pos, hsml, mass, rho, rho_gcm3, weights, kernel=k, units="g/cm^2", param=par,
                        reduce_image=false, parallel=true;
                        snap, image_prefix)

                    image, par, snap, units = read_fits_image("sedov_rho.xy.fits")

                    @test image ≈ rho_ref
                end

                @testset "T" begin
                    image_prefix = "sedov_T"
                    map_it(pos, hsml, mass, rho, T, rho, kernel=k, units="K", param=par,
                        reduce_image=true, parallel=true;
                        snap, image_prefix)

                    image, par, snap, units = read_fits_image("sedov_T.xy.fits")

                    @test image ≈ T_ref
                end

            end

        end

        @testset "3D" begin

            # sedov reference snapshot
            fi = "snap_sedov"

            # read header and find units
            h = read_header(fi)
            GU = GadgetPhysical()

            blocks = ["POS", "MASS", "HSML", "RHO", "U"]
            data = Dict(block => read_block(fi, block, parttype=0) for block ∈ blocks)

            pos = data["POS"] .* GU.x_physical
            hsml = data["HSML"] .* GU.x_physical
            rho = data["RHO"] .* GU.rho_physical
            mass = data["MASS"] .* GU.m_physical

            kernel = WendlandC6(3)

            par = mappingParameters(center = [3.0, 3.0, 3.0],
                            x_size = 6.0, y_size = 6.0, z_size = 6.0,
                            Npixels = 10)
            
            @testset "Single core" begin
                d = sphMapping(pos, hsml, mass, rho, rho, ones(length(rho)),
                                    param=par, kernel=kernel,
                                    parallel = false,
                                    show_progress=true,
                                    dimensions=3)

                @test !isnan(d[1,1,1])
                @test d[1, 1, 1] ≈ 0.002470815089339027
            end

            pos = data["POS"] .* GU.x_physical

            @testset "Multi core" begin
                d = sphMapping(pos, hsml, mass, rho, rho, ones(length(rho)),
                                    param=par, kernel=kernel,
                                    parallel = true,
                                    show_progress=false,
                                    dimensions=3)

                @test !isnan(d[1, 1, 1])
                @test d[1, 1, 1] ≈ 0.002470815089339027
            end

            @testset "Mass conservation" begin
                kernel = Cubic()
                npix = 200
                r = 64
                param = mappingParameters(; x_lim=[-r, r], y_lim=[-r, r], z_lim=[-r, r], Npixels=npix)
                pos = [0.0101; -0.001; 0.001;;]
                hsms = [5]
                mass = [3]
                rho = ones(length(mass))
                w = part_weight_physical(length(rho), param, 1)
                map = sphMapping(pos, hsms, mass, rho, rho, w; param, dimensions=3, kernel, reduce_image=false)

                # check mass conservation
                mtot = sum(mass)

                Vpix = (param.x_lim[2] - param.x_lim[1])^3 / npix^3
                mmaptot = Vpix * sum(map)
                @test mtot ≈ mmaptot
            end

        end # 3D

    end

    # @testset "TSC Mapping" begin

    #     fi = joinpath(dirname(@__FILE__), "x.txt")
    #     x = Float32.(copy(transpose(readdlm(fi))))

    #     fi = joinpath(dirname(@__FILE__), "bin_q.txt")
    #     bin_quantity = Float32.(readdlm(fi))


    #     par = mappingParameters(center = [3.0, 3.0, 3.0],
    #         x_size = 6.0, y_size = 6.0, z_size = 6.0,
    #         Npixels = 200,
    #         boxsize = 6.0)


    #     @testset "2D" begin 
    #         # d = sphMapping( x, bin_quantity, 
    #         #             param=par, show_progress=true)

    #         # @test !isnan(d[1,1])

    #         # @test_nowarn sphMapping( x, bin_quantity, 
    #         #                 param=par, show_progress=false)
    #     end

    #     @testset "3D" begin
    #         # @test_nowarn sphMapping( x, bin_quantity, 
    #         #                 param=par, show_progress=false,
    #         #                 dimensions=3)
    #     end

    # end

    @testset "HealPix mapping" begin
        
        snap_base = "snap_cutout_072"

        kernel = WendlandC4(2)

        h  = GadgetIO.read_header(snap_base)
        GU = GadgetPhysical(h, xH=0.752)

        Nside = 128
        center = 0.5h.boxsize .* ones(3) .* GU.x_physical

        hsml = read_block(snap_base, "HSML", parttype=0) .* GU.x_physical
        rho  = read_block(snap_base, "RHO", parttype=0)  .* GU.rho_physical
        mass = read_block(snap_base, "MASS", parttype=0) .* GU.m_physical

        T_K   = read_block(snap_base, "U", parttype=0) .* GU.T_K

        pos  = read_block(snap_base, "POS", parttype=0) .* GU.x_physical

        allsky_map, weight_map = healpix_map(pos, hsml, mass, rho, T_K, rho,
                            output_from_all_workers=true;
                            center, kernel, Nside)

        @inbounds for i ∈ eachindex(allsky_map)
            if !isnan(weight_map[i]) && !iszero(weight_map[i]) && !isinf(weight_map[i])
                allsky_map[i]  /= weight_map[i]
            end
        end

        # check if all pixels are filled
        @test length(findall(iszero.(allsky_map))) == 0

        # check min and max of map 
        @test minimum(allsky_map) ≈ 5312.211023105265
        @test maximum(allsky_map) ≈ 7.478005891665593e7

        # check sum of all pixels
        @test sum(allsky_map[:]) ≈ 3.877477851438817e11

    end

    @testset "HealPix shell filtering" begin

        # Directly exercise the particle filter/sort used by `healpix_map`.
        # The default all-sky test above always keeps every particle
        # (radius_limits = [0, Inf]), so it cannot catch bugs in the shell
        # selection. Here we request a genuine radial shell.
        #
        # Six particles on the +x axis at radii 10,20,...,60. We tag each with
        # bin_q = radius so we can identify which particles survive filtering.
        N = 6
        Pos = zeros(3, N)
        for i in 1:N
            Pos[1, i] = 10.0 * i
        end
        Hsml    = fill(1.0, N)
        M       = fill(1.0, N)
        Rho     = fill(1.0, N)
        Bin_q   = [10.0 * i for i in 1:N]   # tag == radius
        Weights = fill(1.0, N)
        center  = [0.0, 0.0, 0.0]

        # keep radii in [25, 55] -> particles at r = 30,40,50.
        # filter_sort_particles returns them far->near, i.e. [50,40,30].
        # The previous `sorted[sel]` indexing mixed index spaces and would
        # return [40,30,20] here (dropping the in-shell r=50 particle and
        # wrongly including the out-of-shell r=20 particle).
        pos, hsml, m, rho, bin_q, weights =
            SPHtoGrid.filter_sort_particles(copy(Pos), copy(Hsml), copy(M), copy(Rho),
                                            copy(Bin_q), copy(Weights),
                                            copy(center), [25.0, 55.0], true)

        @test length(hsml) == 3
        @test bin_q == [50.0, 40.0, 30.0]
        @test vec(pos[1, :]) == [50.0, 40.0, 30.0]

        # calc_mean = false additionally drops bin_q == 0 particles. The old
        # `sel = sel[Bin_q[sel] .> 0.0]` threw a BoundsError whenever the shell
        # cut removed any particle; the fixed element-wise mask must not.
        Bin_q0 = copy(Bin_q)
        Bin_q0[4] = 0.0   # zero out the r = 40 particle
        pos2, hsml2, m2, rho2, bin_q2, weights2 =
            SPHtoGrid.filter_sort_particles(copy(Pos), copy(Hsml), copy(M), copy(Rho),
                                            Bin_q0, copy(Weights),
                                            copy(center), [25.0, 55.0], false)

        # in-shell AND bin_q > 0, far->near: r = 50, 30 (r = 40 was zeroed)
        @test length(hsml2) == 2
        @test bin_q2 == [50.0, 30.0]
    end

    include("image_functions.jl")

    @testset "FITS io" begin

        # sedov reference snapshot
        fi = "snap_sedov"

        # kernel definition
        k = WendlandC4(2)

        # read header and find units
        h = read_header(fi)
        GU = GadgetPhysical(xH=0.752)

        blocks = ["POS", "MASS", "HSML", "RHO", "U"]
        data = Dict(block => read_block(fi, block, parttype=0) for block ∈ blocks)

        # convert to physical code units for mapping
        pos = data["POS"] .* GU.x_physical
        hsml = data["HSML"] .* GU.x_physical
        rho = data["RHO"] .* GU.rho_physical
        mass = data["MASS"] .* GU.m_physical

        T = data["U"] .* GU.T_K

        Npart = length(T)

        center = ones(3) .* 0.5h.boxsize * GU.x_physical
        xy_size = 0.9h.boxsize * GU.x_physical
        z_size = 0.9h.boxsize * GU.x_physical

        # define mapping parameters
        par = mappingParameters(center=center .* GU.x_physical,
            x_size=xy_size,
            y_size=xy_size,
            z_size=z_size,
            Npixels=256,
            boxsize=h.boxsize * GU.x_physical)

        d = sphMapping(pos, hsml, mass, rho, T, rho,
            param = par, kernel = k,
            parallel = false,
            show_progress = false)

        # store image in a file
        fits_file = joinpath(dirname(@__FILE__), "image.fits")

        @test_nowarn write_fits_image(fits_file, d, par)

        # read image back into memory and compare
        image, fits_par, snap = read_fits_image(fits_file)

        @test image ≈ d 
        @test par.boxsize == fits_par.boxsize
        @test par.center == fits_par.center
    end

    @testset "Reconstructing Grid" begin
        par = mappingParameters(center = [3.0, 3.0, 3.0],
            x_size = 6.0, y_size = 6.0, z_size = 6.0,
            Npixels = 200,
            boxsize = 6.0)

        @test_nowarn get_map_grid_2D(par)
        @test_nowarn get_map_grid_3D(par)

        # C1: the z grid must be built from z_lim, not y_lim. Use a
        # parameter set whose z range differs from the y range.
        par_z = mappingParameters(x_lim = [-3.0, 3.0],
            y_lim = [-3.0, 3.0],
            z_lim = [10.0, 16.0],
            Npixels = 8)
        x_grid, y_grid, z_grid = get_map_grid_3D(par_z)
        @test z_grid[1] ≈ par_z.z_lim[1] + 0.5 * par_z.pixelSideLength
        @test z_grid[end] ≈ par_z.z_lim[2] - 0.5 * par_z.pixelSideLength
        @test minimum(z_grid) > maximum(y_grid)   # z clearly offset from y
    end

    @testset "Weight functions" begin

        weight = part_weight_one(1)
        @test weight[1] == 1.0

        par = mappingParameters(center = [3.0, 3.0, 3.0],
                                x_size = 6.0, y_size = 6.0, z_size = 6.0,
                                Npixels = 200,
                                boxsize = 6.0)

        weight = part_weight_physical(1, par)
        @test weight[1] ≈ par.pixelSideLength * 3.085678e21

        weight = part_weight_physical(1)
        @test weight[1] ≈ 3.085678e21

        weight = part_weight_emission([0.5, 0.5], [0.5, 0.5])
        @test weight[1] ≈ 0.1767766952966369

        weight = part_weight_spectroscopic([0.5, 0.5], [0.5, 0.5])
        @test weight[1] ≈ 0.4204482076268573

        weight = part_weight_XrayBand([0.5, 0.5], 0.5, 1.5)
        @test weight[1] ≈ 0.0


    end

    @testset "Effect functions" begin

        @testset "Density" begin
            @test density_2D(1.0, 1.0) ≈ 6.769911178294544e-22
        end

        @testset "SZ-effect" begin
            @test SPHtoGrid.Tcmb(0.0) ≈ 2.728
            @test SPHtoGrid.Tcmb(10.0) ≈ 30.008000000000003

            @test kinetic_SZ([1.0], [1.0])[1] ≈ -2.2190366589946296e-35

            @test thermal_SZ([1.0], [1.0])[1] ≈ 3.876947202614958e-34
        end

        @testset "X-Ray" begin
            T_keV = [10.0]
            rho_cgs = [1.e-28]
            metalicity = [0.3]

            # in spectral range
            @test x_ray_emissivity(T_keV, rho_cgs, metalicity, E0=0.0, E1=Inf)[1] ≈ 3.092778619918078e-31
            # in spectral range
            @test x_ray_emissivity(T_keV, rho_cgs, metalicity)[1] ≈ 6.291391279343498e-32
            # cooling function without metals
            @test x_ray_emissivity(T_keV, rho_cgs, cooling_function=true)[1] ≈ 1.8440514708842878e-32
            # cooling function with metals
            @test x_ray_emissivity(T_keV, rho_cgs, metalicity, cooling_function=true)[1] ≈ 1.877220382159635e-32
            # cooling function with metals bolometric
            @test x_ray_emissivity(T_keV, rho_cgs, metalicity, cooling_function=true, E0=0.0, E1=Inf)[1] ≈ 5.741669221015086e-32
        end

        @testset "gamma" begin
            # set up reference values
            rho = 1.e-28
            T_K = 1.e7
            α_p = 2.235
            m_cgs = 1.989e40
            Mpc = 3.085678e24

            @test λγ_PE04(rho, T_K, α_p) ≈ 2.0962584497769528e-31
            @test jγ_PE04(rho, T_K, α_p, 1.0) ≈ 3.610788768607327e-32
            @test gamma_luminosity_pions_PE04(rho, m_cgs, T_K, α_p) ≈ 3.549481187521353e37
            @test gamma_flux_pions_PE04(rho, m_cgs, T_K, α_p, Mpc) ≈ 3.484725208525935e-13
        end

        @testset "Synchrotron" begin

            @testset "DSA model selection" begin
                # integer based selection
                @test SPHtoGrid.select_dsa_model(0) == Kang07()
                @test SPHtoGrid.select_dsa_model(1) == KR13()
                @test SPHtoGrid.select_dsa_model(2) == Ryu19()
                @test SPHtoGrid.select_dsa_model(3) == CS14()
                @test SPHtoGrid.select_dsa_model(4) == P16()
                # pass-through
                @test SPHtoGrid.select_dsa_model(Kang07()) == Kang07()
                # error handling 
                @test_throws ErrorException("Invalid DSA model selection!") SPHtoGrid.select_dsa_model(10)
            end

            @testset "Default" begin
                @test analytic_synchrotron([2.e-20], [5.0e-6], [3.0], dsa_model=1)[1] ≈ 6.606912895256343e-51
                @test analytic_synchrotron([2.e-20], [5.0e-6], [3.0], [π / 4], dsa_model=1)[1] ≈ 3.3069307682942575e-51
                @test analytic_synchrotron([2.e-20], [5.0e-6], [3.0], dsa_model=1, integrate_pitch_angle=false)[1] ≈ 9.556961692634717e-51
                @test analytic_synchrotron([2.e-20], [5.0e-6], [3.0], dsa_model=1, polarisation=true)[1] ≈ 4.784316234516861e-51
            end

            @testset "Ginzburg & Syrovatskii (1965)" begin
                @test analytic_synchrotron_GS([1.e-28], [5.0e-6], [1.0e8], [3.0], dsa_model=1)[1] ≈ 1.1397808537425788e-54
                @test analytic_synchrotron_GS([1.e-28], [5.0e-6], [1.0e8], [3.0], [π / 4], dsa_model=1)[1] ≈ 5.698904268712894e-55
            end

            @testset "Longair (2011)" begin
                @test analytic_synchrotron_Longair([1.e-28], [5.0e-6], [1.0e8], [3.0], dsa_model=1)[1] ≈ 1.4322908627279946e-53
                @test analytic_synchrotron_Longair([1.e-28], [5.0e-6], [1.0e8], [3.0], [π / 4], dsa_model=1)[1] ≈ 7.161454313639973e-54
            end

            @testset "Hoeft&Brüggen (2007)" begin

                # default Hoeft&Brüggen model
                @test analytic_synchrotron_HB07([1.e-28], [1.9890000000000002e39], [6.171355999999999e22],
                    [5.0e-6], [8.618352059925092], [3.0])[1] ≈ 2.834797769822628e-41

                # include magnetic field angle
                @test analytic_synchrotron_HB07([1.e-28], [1.9890000000000002e39], [6.171355999999999e22],
                    [5.0e-6], [8.618352059925092], [3.0], [π / 4])[1] ≈ 1.417398884911314e-41

                # test dsa models
                @test analytic_synchrotron_HB07([1.e-28], [1.9890000000000002e39], [6.171355999999999e22],
                    [5.0e-6], [8.618352059925092], [3.0], dsa_model=0)[1] ≈ 8.710630889115244e-41

                @test analytic_synchrotron_HB07([1.e-28], [1.9890000000000002e39], [6.171355999999999e22],
                    [5.0e-6], [8.618352059925092], [3.0], dsa_model=1)[1] ≈ 4.689152206590568e-42

                @test analytic_synchrotron_HB07([1.e-28], [1.9890000000000002e39], [6.171355999999999e22],
                    [5.0e-6], [8.618352059925092], [3.0], dsa_model=2)[1] ≈ 5.5546191879304865e-42

                @test analytic_synchrotron_HB07([1.e-28], [1.9890000000000002e39], [6.171355999999999e22],
                    [5.0e-6], [8.618352059925092], [3.0], dsa_model=3)[1] ≈ 2.344576103295284e-42

                @test analytic_synchrotron_HB07([1.e-28], [1.9890000000000002e39], [6.171355999999999e22],
                    [5.0e-6], [8.618352059925092], [3.0], dsa_model=4)[1] ≈ 3.9076268388255135e-40
            end

    
        end

        @testset "Mass Density" begin
            fi = "snap_sedov"
            pos = read_block(fi, "POS")
            mass = read_block(fi, "MASS")
            rho_gadget = read_block(fi, "RHO")

            k = WendlandC4(Float64, 3)

            rho, hsml = mass_density(pos, mass,
                                    kernel=k,
                                    Nneighbors=195,
                                    boxsize=6.0 .* ones(3),
                                    verbose=true)

            # compute L1 erros of density compared to Gadget
            L1 = @. abs(rho - rho_gadget) / rho_gadget

            # check if the median density error is within 0.1% of the Gadget density
            @test median(L1) < 0.001
            # check if the mean density error is within 0.2% of the Gadget density
            @test mean(L1) < 0.002
            # check if the maximum density error is within 20% of the Gadget density
            @test maximum(L1) < 0.2
        end

        include("mass_density.jl")

        @testset "Faraday Rotation" begin 
            @test rotation_measure(1.0, 1.0) ≈ SPHtoGrid.faraday_prefac * 1.e4

            @test rotation_measure(1.0, 1.e-6, SPHtoGrid.kpc, 1.4e9) ≈ 2.6705855715515447
        end
    end

    @testset "Image Functions" begin

        @testset "Surface Brightness to Luminosity" begin
            par = mappingParameters(center=[0.0, 0.0, 0.0],
                x_size=1.0,
                y_size=1.0,
                z_size=1.0,
                Npixels=10)

            jnu_image = 1.e-20 .* ones(10, 10)

            @test surface_brightness_to_luminosity(jnu_image, par)[1] ≈ 9.521408719683998e20
            @test surface_brightness_to_luminosity(jnu_image, par.pixelSideLength)[1] ≈ 9.521408719683998e20
        end

        @testset "Synchrotron Surface Brightness to Luminosity" begin
            par = mappingParameters(center=[0.0, 0.0, 0.0],
                x_size=1.0,
                y_size=1.0,
                z_size=1.0,
                Npixels=10)

            jnu_image = 1.e-20 .* ones(10, 10)

            @test synchrotron_SB_to_luminosity(jnu_image, par)[1] ≈ 9.521408719683998e13
            @test synchrotron_SB_to_luminosity(jnu_image, par.pixelSideLength)[1] ≈ 9.521408719683998e13
        end

        @testset "Total Synchrotron Luminosity" begin
            par = mappingParameters(center=[0.0, 0.0, 0.0],
                x_size=1.0,
                y_size=1.0,
                z_size=1.0,
                Npixels=10)

            jnu_image = 1.e-20 .* ones(10, 10)

            @test total_synch_luminosity_from_SB(jnu_image, par) ≈ 9.521408719683998e15

        end

        @testset "Synchrotron Polarisation" begin
            # set up reference images 
            Npixels = 128
            Q_image = zeros(Npixels, Npixels)
            U_image = Matrix{Float64}(undef, Npixels, Npixels)
            U_image .= 3.964929157902007e-28
            Iν_image = Matrix{Float64}(undef, Npixels, Npixels)
            Iν_image .= 5.4753081210232675e-28

            @testset "Fraction" begin
                Π = polarisation_fraction(Q_image, U_image, Iν_image)
                @test Π[1] .≈ 0.7241472206245468
            end

            @testset "Angle" begin
                ψ = polarisation_angle(Q_image, U_image, Iν_image)
                @test ψ[1] .≈ 45.0
            end
        end
    end

    @testset "Bug fixes" begin
        @testset "Particle not overlapping with centers in 2D" begin
            kernel = Cubic()
            npix = 4
            r = 10
            param = mappingParameters(; x_lim=[-r, r], y_lim=[-r, r], z_lim=[-r, r], Npixels=npix)
            pos = Float64[0.5; 0; 0;;]
            hsms = Float64[1]
            mass = Float64[1]
            rho = ones(length(mass))
            w = part_weight_physical(length(mass), param, 1)
            map = sphMapping(pos, hsms, mass, rho, rho, w; param=param, kernel, reduce_image=false)

            # check mass conservation
            mtot = sum(mass)

            Apix = (param.x_lim[2] - param.x_lim[1])^2 / npix^2
            mmaptot = Apix * sum(map)
            @test isapprox(mtot, mmaptot; rtol=1e-10)
        end

        @testset "CIC mass conservation" begin

            # Invariant: with reduce_image=false, rho=1 and
            # w = part_weight_physical(N,param,1), the deposited mass
            #   Vpix * sum(map)   (3D)   /   Apix * sum(map)   (2D)
            # must equal sum(mass) for every kept particle, regardless of
            # resolution or boundary (eq. (5) of the mass-conservation
            # analysis). Verified to machine precision.

            function cons2D(pos, hsms, mass, kernel, npix, r; boxsize=-1.0)
                param = boxsize > 0 ?
                    mappingParameters(; x_lim=[-r,r], y_lim=[-r,r], z_lim=[-r,r],
                                        Npixels=npix, boxsize=boxsize) :
                    mappingParameters(; x_lim=[-r,r], y_lim=[-r,r], z_lim=[-r,r],
                                        Npixels=npix)
                rho = ones(length(mass))
                w   = part_weight_physical(length(mass), param, 1)
                map = sphMapping(pos, hsms, mass, rho, rho, w; param,
                                 dimensions=2, kernel, reduce_image=false,
                                 show_progress=false)
                Apix = (param.x_lim[2]-param.x_lim[1])^2 / npix^2
                return sum(mass), Apix*sum(map), map
            end

            function cons3D(pos, hsms, mass, kernel, npix, r; boxsize=-1.0)
                param = boxsize > 0 ?
                    mappingParameters(; x_lim=[-r,r], y_lim=[-r,r], z_lim=[-r,r],
                                        Npixels=npix, boxsize=boxsize) :
                    mappingParameters(; x_lim=[-r,r], y_lim=[-r,r], z_lim=[-r,r],
                                        Npixels=npix)
                rho = ones(length(mass))
                w   = part_weight_physical(length(mass), param, 1)
                map = sphMapping(pos, hsms, mass, rho, rho, w; param,
                                 dimensions=3, kernel, reduce_image=false,
                                 show_progress=false)
                Vpix = (param.x_lim[2]-param.x_lim[1])^3 / npix^3
                return sum(mass), Vpix*sum(map), map
            end

            @testset "Interior, well-resolved" begin
                for k in (Cubic(2), WendlandC4(2), WendlandC6(2))
                    mtot, mmap, _ = cons2D(Float64[0.3;-0.2;0.0;;], [3.0], [3.0],
                                           k, 50, 10.0)
                    @test isapprox(mtot, mmap; rtol=1e-10)
                end
                for k in (Cubic(3), WendlandC4(3), WendlandC6(3))
                    mtot, mmap, _ = cons3D(Float64[0.3;-0.2;0.1;;], [3.0], [3.0],
                                           k, 30, 10.0)
                    @test isapprox(mtot, mmap; rtol=1e-10)
                end
            end

            @testset "Under-resolved (hsml << pixel)" begin
                # particle on a pixel boundary, no pixel center in kernel
                mtot, mmap, _ = cons3D(Float64[0.0;0.0;0.0;;], [0.05], [3.0],
                                       Cubic(3), 10, 5.0)
                @test isapprox(mtot, mmap; rtol=1e-10)
                mtot, mmap, _ = cons2D(Float64[0.0;0.0;0.0;;], [0.05], [3.0],
                                       Cubic(2), 10, 5.0)
                @test isapprox(mtot, mmap; rtol=1e-10)
            end

            @testset "Edge straddler, non-periodic" begin
                # center inside the grid, kernel reaches past the edge:
                # the visible (renormalised) mass equals the full f_p
                mtot, mmap, map = cons3D(Float64[4.7;0.0;0.0;;], [1.0], [3.0],
                                         WendlandC4(3), 20, 5.0)
                @test isapprox(mtot, mmap; rtol=1e-10)
                @test all(isfinite, map)
            end

            @testset "Periodic straddler" begin
                # full-box periodic map, particle within hsml of the edge:
                # mass must be conserved (regression for C3 / B3, in
                # particular the boxsize (not boxsize/2) wrap fix)
                mtot, mmap, map = cons3D(Float64[4.7;0.0;0.0;;], [1.0], [3.0],
                                         WendlandC4(3), 20, 5.0; boxsize=10.0)
                @test isapprox(mtot, mmap; rtol=1e-10)
                @test all(isfinite, map)
            end

            @testset "3D reduce divide path is finite (C6/B4)" begin
                # signed quantity that sums to ~0 weight in some cells must
                # not produce Inf/NaN after the reduce (divide by weight,
                # not by value) — regression for the 3D reduce guard.
                kernel = WendlandC4(3)
                npix = 16
                r = 5.0
                param = mappingParameters(; x_lim=[-r,r], y_lim=[-r,r],
                                            z_lim=[-r,r], Npixels=npix)
                pos  = Float64[0.0 0.05; 0.0 -0.03; 0.0 0.02]
                hsms = Float64[2.0, 2.0]
                mass = Float64[1.0, 1.0]
                rho  = ones(2)
                bin  = Float64[1.0, -1.0]   # cancels -> ~0 weighted sum
                cube = sphMapping(pos, hsms, mass, rho, bin, rho; param,
                                  dimensions=3, kernel, reduce_image=true,
                                  show_progress=false)
                @test all(isfinite, cube)
            end
        end

        @testset "part_weight_XrayBand realistic (C7)" begin
            # cgs2eV must resolve and yield a sensible, monotonically
            # increasing band fraction in (0, 1) for realistic temperatures.
            w1 = part_weight_XrayBand([1.0e7], 5.0e4, 1.0e10)[1]
            w2 = part_weight_XrayBand([1.0e8], 5.0e4, 1.0e10)[1]
            @test isfinite(w1) && isfinite(w2)
            @test 0.0 < w1 < 1.0
            @test 0.0 < w2 < 1.0
            @test w2 > w1
        end
    end
end


rm("snap_sedov")
rm("snap_cutout_072")
rm("image.fits")
rm("sedov_rho.xy.fits")
rm("sedov_T.xy.fits")
