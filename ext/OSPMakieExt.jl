function freqresp!(ax::Axis, filt::FilterCoefficients; kwargs...)
	xs = LinRange(eps(), π-eps(), 200)
	ys = abs2.(freqresp(filt, xs))
	lines!(ax, xs, ys; kwargs...)
	return ax
end

function poles!(ax::Axis, filt::FilterCoefficients; kwargs...)
	xs = LinRange(-2, 2, 500)
	ys = LinRange(-2, 2, 500)
	zs = abs.(DSP.Filters._freq(filt).([complex(x, y) for x in xs, y in ys]))
	surface!(ax, xs, ys, zeros(size(zs)), color=zs; kwargs...)
	arc!(ax, Point2f(0), 1, -π, π, color=:black, linewidth=1, linestyle=:dash)
	vlines!(ax, [0], color=:black, linewidth=1)
    hlines!(ax, [0], color=:black, linewidth=1)
	return ax
end

function ideal!(ax::Axis, ftype::Lowpass; kwargs...)
    ω = ftype.w
    lines!(ax, [0, ω, ω, π], [1, 1, 0, 0]; kwargs...)
end

function ideal!(ax::Axis, ftype::Highpass; kwargs...)
    ω = ftype.w
    lines!(ax, [0, ω, ω, π], [0, 0, 1, 1]; kwargs...)
end

function ideal!(ax::Axis, ftype::Bandpass; kwargs...)
    ω1, ω2 = ftype.w1, ftype.w2
    lines!(ax, [0, ω1, ω1, ω2, ω2, π], [0, 0, 1, 1, 0, 0]; kwargs...)
end

function ideal!(ax::Axis, ftype::Bandstop; kwargs...)
    ω1, ω2 = ftype.w1, ftype.w2
    lines!(ax, [0, ω1, ω1, ω2, ω2, π], [1, 1, 0, 0, 1, 1]; kwargs...)
end

function compare_specs(ftype::FilterType, n::Integer, fs::Real)
	fig = Figure()
	ax = Axis(fig[1, 1], limits=((0, π), nothing))
    bf = digital(ftype, Butterworth(n), fs)
    hf = digital(ftype, Henderson(n), fs)
    freqresp!(ax, bf; color=:red, label="Butterworth")
	freqresp!(ax, hf; color=:blue, label="Henderson")
	ideal!(ax, ftype; color=:black, linestyle=:dot)
    axislegend(ax, merge=true, unique=true)
	return fig
end
