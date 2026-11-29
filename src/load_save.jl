using HDF5
using DataFrames
using CSV



"""
    save_spectrum(filename, mz_bins, total_spectrum, peaks_pos, peaks_amp)

Save mass spectrum data to an HDF5 file, overwriting an existing file.

# Arguments
- `filename`: Destination file path; its parent directory must exist.
- `mz_bins`: Mass-to-charge bin centers, stored as an array.
- `total_spectrum`: Total spectrum intensities.
- `peaks_pos`: Peak positions.
- `peaks_amp`: Corresponding peak amplitudes.

The datasets are named `mz_bins`, `total_spectrum`, `peak_positions`,
and `peak_intensities`. The file is closed automatically.
"""
function save_spectrum(filename, mz_bins, total_spectrum, peaks_pos, peaks_amp)
    h5open(filename, "w") do file #mit do wird der file automatisch wieder geschlossen und man braucht nicht close()
        file["mz_bins"] = collect(mz_bins)
        file["total_spectrum"] = total_spectrum
        file["peak_positions"] = peaks_pos
        file["peak_intensities"] = peaks_amp
    end
end

"""
    load_spectrum(filename)

Read mass spectrum data from an HDF5 file created by `save_spectrum`.

# Arguments
- `filename`: Path to the HDF5 file.

# Returns
A tuple `(mz_bins, total_spectrum, peaks_pos, peaks_amp)` containing
the four stored datasets. The file is closed automatically.
"""
function load_spectrum(filename)
    h5open(filename, "r") do file
        return (
            read(file["mz_bins"]),
            read(file["total_spectrum"]),
            read(file["peak_positions"]),
            read(file["peak_intensities"])
        )
    end
end

"""
    create_peak_dataframe(peaks_pos, peaks_amp)

Create a DataFrame containing corresponding peak positions and amplitudes.

# Arguments
- `peaks_pos`: Array of peak positions.
- `peaks_amp`: Array of corresponding amplitudes, in the same order and
  with the same number of elements.

# Returns
A `DataFrame` with columns `peak_position` and `amplitude`.
Both inputs are flattened in column-major order.

# Examples
```julia
df = create_peak_dataframe([20.0, 40.0], [5.0, 10.0])
```
"""
function create_peak_dataframe(peaks_pos, peaks_amp)
    df = DataFrame(
        peak_position = vec(peaks_pos),
        amplitude = vec(peaks_amp)
    )

    return df
end


"""
    save_csv(filename, df)

Write a peak DataFrame to a CSV file with a descriptive comment line
followed by the column headers and data. An existing file is overwritten.

# Arguments
- `filename`: Destination file path; its parent directory must exist.
- `df`: DataFrame containing the data to export.
"""
function save_csv(filename, df)
    open(filename, "w") do file
        println(file, "# Simulated mass spectrum: peak positions and amplitudes")
        CSV.write(file, df)
    end
end

"""
    load_csv(filename)

Read a CSV file into a DataFrame, ignoring lines beginning with `#`.

# Arguments
- `filename`: Path to the CSV file.

# Returns
A `DataFrame` containing the CSV data.
"""
function load_csv(filename)
    return CSV.read(filename, DataFrame; comment="#")
end