using SyntheticMassSpectrum
using Test
using Plots
using DataFrames


@testset "SyntheticMassSpectrum.jl" begin

    @testset "Spectrum Generation" begin

        M = 200
        N = 5
        N_comp = 3

        spectra, total_spectrum, mz_bins, peaks_pos, peaks_amp =
            get_spectrum(seed=42, M=M, N=N, N_comp=N_comp)

        # Test dimensions
        @test size(spectra) == (N, M)
        @test size(total_spectrum) == (1, M)
        @test length(mz_bins) == M
        @test size(peaks_pos) == (N, N_comp)
        @test size(peaks_amp) == (N, N_comp)

        # Test parameter ranges
        @test all(20 .<= peaks_pos .<= 200)
        @test all(0 .<= peaks_amp .<= 100)

        # Test total spectrum
        @test total_spectrum ≈ sum(spectra, dims=1) # ≈ because of numerical errors

        # Test reproducibility
        @test get_spectrum(seed=42) == get_spectrum(seed=42)

        # Test invalid parameters
        @test_throws ArgumentError get_spectrum(M=1)
        @test_throws ArgumentError get_spectrum(N=0)
        @test_throws ArgumentError get_spectrum(N_comp=0)
        @test_throws ArgumentError get_spectrum(sigma=0)
        @test_throws ArgumentError get_spectrum(sigma_noise=-1)
        @test_throws ArgumentError get_spectrum(P_min=200, P_max=100)
        @test_throws ArgumentError get_spectrum(Amp_max=0)

    end

    @testset "Gaussian Basis Matrix" begin

        mz_bins = [0, 1, 2, 3, 4]
        peaks_pos = [1, 3]
        sigma = 1.0

        G_matrix = G(mz_bins, peaks_pos, sigma)

        # Test dimensions
        @test size(G_matrix) == (5, 2)

        # Test value range
        @test all(0 .<= G_matrix .<= 1)

        # Test analytical result
        expected = [
            exp(-0.5)  exp(-4.5)
            1.0        exp(-2.0)
            exp(-0.5)  exp(-0.5)
            exp(-2.0)  1.0
            exp(-4.5)  exp(-0.5)
        ]

        @test G_matrix ≈ expected

    end

        @testset "Spectrum Smoothing" begin

        spectrum = [0.0, 0.0, 9.0, 0.0, 0.0]

        # Test smoothing
        @test smooth_spectrum(spectrum; k=1) ≈
            [0.0, 3.0, 3.0, 3.0, 0.0]

        # Test without smoothing
        @test smooth_spectrum(spectrum; k=0) == spectrum

        # Test boundary handling
        @test smooth_spectrum([2.0, 4.0, 6.0]; k=1) ≈
            [3.0, 4.0, 5.0]

        # Test matrix input
        @test smooth_spectrum(reshape(spectrum, 1, :); k=1) ≈
            [0.0, 3.0, 3.0, 3.0, 0.0]

    end

    @testset "Peak Detection" begin

        mz_bins = 1:9
        spectrum = [0.0, 5.0, 20.0, 5.0, 0.0,
                    5.0, 30.0, 5.0, 0.0]

        # Test detection of both peaks
        @test find_peaks(mz_bins, spectrum;
                        threshold=10.0, k=0) == [3, 7]

        # Test threshold
        @test find_peaks(mz_bins, spectrum;
                        threshold=25.0, k=0) == [7]

        # Test threshold above all peaks
        @test isempty(find_peaks(mz_bins, spectrum;
                                threshold=40.0, k=0))

        # Test constant spectrum
        @test isempty(find_peaks(mz_bins, ones(9);
                                threshold=0.0, k=0))

        # Test detection with smoothing
        @test find_peaks(mz_bins, spectrum;
                        threshold=8.0, k=1) == [3, 7]

    end

    @testset "Spectrum Plotting" begin

        spectra, total_spectrum, mz_bins, peaks_pos, peaks_amp =
            get_spectrum(seed=42, N=5)

        p_comp = plot_compounds(mz_bins, spectra)

        p_tot = plot_total(
            mz_bins,
            total_spectrum,
            "Total Spectrum",
            "Total"
        )

        # Test return types
        @test p_comp isa Plots.Plot
        @test p_tot isa Plots.Plot

        # Test number of plotted series
        @test length(p_comp.series_list) == 5
        @test length(p_tot.series_list) == 1

    end

    @testset "HDF5 Data Storage" begin

        spectra, total_spectrum, mz_bins, peaks_pos, peaks_amp =
            get_spectrum(seed = 42)

        mktempdir() do dir #mktemdir() löscht daten wieder
            filename = joinpath(dir, "test_spectrum.h5")

            save_spectrum(
                filename,
                mz_bins,
                total_spectrum,
                peaks_pos,
                peaks_amp
            )

            @test isfile(filename)

            mz_loaded, spectrum_loaded, pos_loaded, amp_loaded =
                load_spectrum(filename)

            @test mz_loaded == collect(mz_bins)
            @test spectrum_loaded == total_spectrum
            @test pos_loaded == peaks_pos
            @test amp_loaded == peaks_amp
        end
    end

    @testset "CSV Data Storage" begin

        N = 5
        N_comp = 3

        spectra, total_spectrum, mz_bins, peaks_pos, peaks_amp = get_spectrum(seed=42, N=N, N_comp=N_comp)
        df = create_peak_dataframe(peaks_pos, peaks_amp)

        @test nrow(df) == N * N_comp

        @test names(df) == ["peak_position", "amplitude"]

        mktempdir() do dir
            filename = joinpath(dir, "test_peaks.csv")
            save_csv(filename, df)

            @test isfile(filename)

            df_loaded = load_csv(filename)

            @test df_loaded == df
        end
    end

end