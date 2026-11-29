using SyntheticMassSpectrum
using Plots

spectra, total_spectrum, mz_bins, peaks_pos, peaks_amp = get_spectrum()

G_matrix_cheat = G(mz_bins,peaks_pos)
Amplitudes_cheat = G_matrix_cheat \ vec(total_spectrum)
reconstruction_cheat = G_matrix_cheat * Amplitudes_cheat

peaks_pos_rec = find_peaks(mz_bins, total_spectrum; k=1)
G_matrix = G(mz_bins,peaks_pos_rec)
Amplitudes = G_matrix \ vec(total_spectrum)
reconstruction = G_matrix * Amplitudes

save_spectrum("data/spectrum.h5",mz_bins,total_spectrum,peaks_pos,peaks_amp)

df = create_peak_dataframe(peaks_pos, peaks_amp)
save_csv("data/peaks.csv", df)




p_comp = plot_compounds(mz_bins, spectra)
p_tot = plot_total(mz_bins, total_spectrum, "total spectrum", "total")
p_rec = plot_total(mz_bins, reconstruction_cheat, "reconstructed Spectrum (known peak-postions)","total reconstructed")
p_rec_2 = plot_total(mz_bins, reconstruction, "reconstructed Spectrum","total reconstructed")

vline!(
    p_tot,
    peaks_pos_rec,
    color = :red,
    linestyle = :dash,
    label = "Detected peaks"
)

p = plot(p_comp,p_tot,p_rec,p_rec_2, layout=(4,1), size=(1200,800), left_margin = 5*Plots.mm)
display(df)
display(p)
savefig(p, "plots/example_plot.png")
