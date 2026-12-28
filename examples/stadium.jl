using QuantumBilliards

xs, ns, w, _ = stadium_info(200)
spectrum = resonant_modes(1.0, 15.0, 5000, xs, ns, w)
println("Found ", length(spectrum), " resonances")
println(first(spectrum, 10))
