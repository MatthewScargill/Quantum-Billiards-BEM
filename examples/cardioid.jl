using QuantumBilliards, Plots

xs, ns, w, _ = cardioid_info(100)
tab = tabulate_hankel(xs, 1.0, 15.0)
spectrum = resonant_modes(1.0, 15.0, 300, xs, ns, w; tab)
p = plot_billiard(xs, ns, w, first(spectrum); tab)
savefig(p, "cardioid.png")
