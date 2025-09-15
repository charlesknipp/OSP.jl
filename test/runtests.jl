using OSP
using DSP.Filters: _freq
using Test

# transfer function implied by (Harvey-Trimbur, 2004) and (Gomez, 2001)
function bpf(q, n, λc)
    return λ -> begin
        num = 4 * (cos(λ) - cos(λc))^2
        den = (1 + cos(λc) ^ 2 - 2 * cos(λ) * cos(λc))
        inv(1 + inv(q) * (num / den) ^ n)
    end
end

@testset "OSP.jl" begin
    # compare digital filters
    for spec in [Lowpass(π/4), Bandpass(π/32, π/6)]
        # define IIR filters
        hendfilt = digital(spec, Henderson(3), 2π)
        buttfilt = digital(spec, Butterworth(3), 2π)

        # compare at fitler cutoffs to ensure equality
        ω = OSP.dcgain(spec, 2π)
        @test abs2(_freq(hendfilt, ω)) ≈ abs2(_freq(buttfilt, ω))
    end
end

@testset "Harvey Trimbur" begin
    # select frequency at random
    ωs = rand(LinRange(eps(), π-eps(), 200), 10)

    # define gomez filter
    gomezfilt = bpf(0.006, 3, 0.225)
    H1 = gomezfilt.(ωs)

    # define the Henderson filter
    hendfilt = digital(Bandpass(π/32, π/6), Henderson(3), 2π)
    H2 = abs2.(freqresp(hendfilt, ωs))
end