module SyntheticMassSpectrum

export get_spectrum, G, plot_compounds, plot_total, find_peaks, smooth_spectrum, save_spectrum, load_spectrum, create_peak_dataframe, save_csv, load_csv

include("get_spectrum.jl")
include("plots_spectrum.jl")
include("find_peaks.jl")
include("load_save.jl")

end
