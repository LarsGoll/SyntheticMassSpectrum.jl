using Statistics

"""
    smooth_spectrum(spectrum; k=2)

Smooth a spectrum using a centered moving average.

# Arguments
- `spectrum`: Intensity array, flattened into a vector.
- `k::Integer=2`: Number of neighboring bins on each side (non-negative).

# Returns
A vector of smoothed intensities. At the boundaries, only available bins
are included in the average. Setting `k=0` disables smoothing.

# Examples
```julia
smooth_spectrum([2.0, 4.0, 6.0]; k=1)
# [3.0, 4.0, 5.0]
```
"""
function smooth_spectrum(spectrum; k::Integer = 2)
    y = vec(spectrum)
    M = length(y)

    y_smooth = [
        mean(y[max(1, i-k):min(M, i+k)])
        for i in 1:M
    ]

    return y_smooth
end



"""
    find_peaks(mz_bins, total_spectrum; threshold=10.0, k=2)

Detect peaks as strict local maxima in a smoothed mass spectrum.

# Arguments
- `mz_bins`: Mass-to-charge bin centers.
- `total_spectrum`: Intensities corresponding to the bin centers.
- `threshold=10.0`: Intensity threshold (exclusive).
- `k::Integer=2`: Moving-average half-window size (non-negative).

# Returns
The m/z positions of detected peaks. Boundary bins and flat maxima are
not detected. Overlapping peaks may not be resolved.

# Examples
```julia
find_peaks(1:5, [0, 5, 20, 5, 0]; threshold=10, k=0)
# [3]
```
"""
function find_peaks(mz_bins, total_spectrum;
                    threshold = 10.0, k::Integer = 2)

    y = smooth_spectrum(total_spectrum; k=k)
    peak_indices = Int[]

    for i in 2:(length(y)-1)
        if y[i] > y[i-1] &&
           y[i] > y[i+1] &&
           y[i] > threshold

            push!(peak_indices, i)
        end
    end

    return mz_bins[peak_indices]
end