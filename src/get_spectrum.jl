using Random



"""
    get_spectrum(; seed=nothing, rng=..., M=200, N=5, N_comp=3,
                   sigma=4.0, sigma_noise=1.0, P_min=20, P_max=200,
                   Amp_max=100)

Generate synthetic compound mass spectra with Gaussian peaks and additive
Gaussian noise, and calculate their total spectrum.

# Keyword arguments
- `seed::Union{Integer, Nothing}=nothing`: Seed for reproducible generation.
- `rng`: Random number generator. Defaults to `Xoshiro(seed)` if a seed is
  supplied, otherwise `Random.default_rng()`. An explicit RNG takes precedence.
- `M::Integer=200`: Number of m/z bins.
- `N::Integer=5`: Number of compounds.
- `N_comp::Integer=3`: Number of peaks per compound.
- `sigma::Real=4.0`: Standard deviation of the Gaussian peaks.
- `sigma_noise::Real=1.0`: Standard deviation of independent, zero-mean noise.
- `P_min::Real=20`: Lower bound for uniformly sampled peak positions.
- `P_max::Real=200`: Upper bound for uniformly sampled peak positions.
- `Amp_max::Real=100`: Upper bound for uniformly sampled peak amplitudes.

# Returns
A tuple `(spectra, total_spectrum, mz_bins, peaks_pos, peaks_amp)`:
- `spectra`: N × M matrix, one noisy spectrum per row.
- `total_spectrum`: 1 × M matrix containing the sum of all compound spectra.
- `mz_bins`: Range of M bin centers from `P_min - 5*sigma` to `P_max + 5*sigma`.
- `peaks_pos`: N × N_comp matrix of true peak positions.
- `peaks_amp`: N × N_comp matrix of true peak amplitudes.

# Throws
- `ArgumentError`: If `M <= 1`, `N <= 0`, `N_comp <= 0`, `sigma <= 0`,
  `sigma_noise < 0`, `P_max <= P_min`, or `Amp_max <= 0`.

# Examples
```julia
spectra, total, mz, positions, amplitudes = get_spectrum(seed=42)
```
"""
function get_spectrum(;
    seed::Union{Integer, Nothing} = nothing, #seed auswahl für tests
    rng = isnothing(seed) ? Random.default_rng() : Xoshiro(seed),
    M::Integer = 200, #Anzahl mz_bins
    N::Integer = 5, #Anzahl Compounds
    N_comp::Integer = 3, #Anzahl Peaks pro Compound
    sigma::Real = 4.0, #Standartabweichung Gaußpeaks
    sigma_noise::Real = 1.0, #Standartabweichung noise
    P_min::Real = 20, #Bereichabgrenzung der Peaks
    P_max::Real = 200, 
    Amp_max::Real = 100 #Maximale Amplitude der Peak
)

    M > 1 || throw(ArgumentError("M must be greater than 1"))
    N > 0 || throw(ArgumentError("N must be positive"))
    N_comp > 0 || throw(ArgumentError("N_comp must be positive"))
    sigma > 0 || throw(ArgumentError("sigma must be positive"))
    sigma_noise >= 0 || throw(ArgumentError("sigma_noise must be non-negative"))
    P_max > P_min || throw(ArgumentError("P_max must be greater than P_min"))
    Amp_max > 0 || throw(ArgumentError("Amp_max must be positive"))

    mz_bins = range(P_min-5*sigma, P_max+5*sigma, length=M)

    peaks_pos = P_min .+ (P_max - P_min) .* rand(rng, N, N_comp)  # (N, N_comp)
    peaks_amp = Amp_max .* rand(rng, N, N_comp)  # (N, N_comp)
    noise = sigma_noise .* randn(rng, N, M)  # (N, M)

    # Arrays für Broadcasting vorbereiten
    x = reshape(mz_bins, 1, 1, M)  #(1, 1, M)
    mu = reshape(peaks_pos, N, N_comp, 1) #(N, N_comp, 1)
    A = reshape(peaks_amp, N, N_comp, 1)  #(N, N_comp, 1)

    # Broadcasting: Berechnung jeder Gauß-Funktion in jedem m/z-Bin
    gaussians = A .* exp.(-((x .- mu).^2) ./ (2*sigma^2)) # (N, N_comp, M) 
    
    # über alle gaussians summieren und Dimension der Länge 1 entfernen
    spectra = dropdims(sum(gaussians, dims=2), dims=2) # (N, M)

    # Rauschen hinzufügen
    spectra .+= noise # (N, M)

    # Gesammtspektrum berechnen (Matrixmultiplikation: (1, N) * (N, M) -> (1, M))
    total_spectrum = ones(1,N) * spectra

    return spectra, total_spectrum, mz_bins, peaks_pos, peaks_amp
end





"""
    G(mz_bins, peaks_pos, sigma=4.0)

Construct a Gaussian basis matrix for spectrum reconstruction.

# Arguments
- `mz_bins`: Mass-to-charge bin centers.
- `peaks_pos`: Array of peak positions, flattened in column-major order.
- `sigma::Real=4.0`: Common Gaussian standard deviation (positive).

# Returns
A matrix of size `length(mz_bins) × length(peaks_pos)`, with one
unit-height Gaussian per column. Multiplying it by a matching amplitude
vector yields the reconstructed spectrum.

# Examples
```julia
basis = G(0:4, [1, 3], 1.0)
spectrum = basis * [10.0, 20.0]
```
"""
function G(mz_bins, peaks_pos, sigma::Real = 4.0)
    # Arrays für Broadcasting vorbereiten
    x = reshape(mz_bins, :, 1)  #(lenght(mz_bins),1)
    mu = reshape(peaks_pos, 1, :)  #(1,lenght(peaks_pos))

    # Broadcasting: Berechnung jeder Gauß-Funktion an jedem m/z-Bin
    # Jede Spalte repräsentiert einen Gauß-Peak mit Einheitsamplitude
    return exp.(-((x .- mu).^2) ./ (2*sigma^2)) # (lenght(mz_bins), length(peaks_pos))

end

