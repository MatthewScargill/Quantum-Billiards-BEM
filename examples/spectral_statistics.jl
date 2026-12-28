using QuantumBilliards, Plots

xs, ns, w, geometry = cardioid_info(100)
spectrum = resonant_modes(1.0, 15.0, 600, xs, ns, w)
savefig(plot_weylcomp(spectrum, geometry), "weyl.png")
savefig(plot_unfolded_spacings(spectrum, geometry; overlay=true), "spacings.png")
