using Plots

"""
    plot_compounds(mz_bins, spectra)

Create a plot of the individual compound mass spectra.

# Arguments
- `mz_bins`: Mass-to-charge bin centers.
- `spectra`: Matrix with one compound spectrum per row and one column per bin.

# Returns
A `Plots.Plot` object with one labeled data series per compound.
The plot is not explicitly displayed by this function.
"""
function plot_compounds(mz_bins, spectra)
    p = plot(
        mz_bins,
        spectra',
        xlabel = "m/z",
        ylabel = "Intensity",
        title = "Individual Compound Spectra",
        label = permutedims(["Compound $i" for i in axes(spectra, 1)])
    )
    return p
end

"""
    plot_total(mz_bins, total_spectrum, title, label)

Create a plot of a total or reconstructed mass spectrum.

# Arguments
- `mz_bins`: Mass-to-charge bin centers.
- `total_spectrum`: Intensity array with one value per bin.
- `title::String`: Plot title.
- `label::String`: Label of the plotted data series.

# Returns
A `Plots.Plot` object containing one data series.
The plot is not explicitly displayed by this function.
"""
function plot_total(mz_bins, total_spectrum,title::String, label::String)
    p = plot(
        mz_bins,
        vec(total_spectrum),
        xlabel = "m/z",
        ylabel = "Intensity",
        title = title,
        label = label
    )
    return p
end