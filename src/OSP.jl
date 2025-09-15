module OSP

using DSP.Filters:
    normalize_freq,
    transform_prototype,
    freqresp,
    ZeroPoleGain,
    PolynomialRatio,
    SecondOrderSections,
    FilterCoefficients,
    FilterType,
    Lowpass,
    Highpass,
    Bandpass,
    Bandstop

export
    # filter construction exports
    prototype,
    digital,
    # filter type exports
    FilterSpec,
    Butterworth,
    Henderson,
    # DSP exports
    FilterType,
    Lowpass,
    Highpass,
    Bandpass,
    Bandstop,
    freqresp,
    ZeroPoleGain,
    SecondOrderSections,
    PolynomialRatio,
    FilterCoefficients

## PROTOTYPE FILTERS #######################################################################

function prototype(::Type{T}, n::Integer) where {T<:Real}
    n > 0 || error("n must be positive")
    poles = zeros(Complex{T}, n)

    for i in 1:div(n, 2)
        θ = convert(T, 2 * i - 1) / (2 * n)
        sinpiθ, cospiθ = sincospi(θ)
        pole = complex(-sinpiθ, cospiθ)
        poles[2 * i - 1] = pole
        poles[2 * i] = conj(pole)
    end

    # for odd order numbers, set the trailing pole to -1
    if isodd(n)
        poles[end] = -1
    end

    return ZeroPoleGain{:s}(Complex{T}[], poles, one(T))
end

prototype(n::Integer) = prototype(Float64, n)

## DIGITAL FILTER DESIGN ###################################################################

abstract type FilterSpec end

function dcgain(::FilterType, ::Real) end
function prewarp(::Real, ::FilterSpec) end

dcgain(ftype::Lowpass, fs::Real) = cispi(-normalize_freq(ftype.w, fs))
prewarp(ftype::Lowpass, spec::FilterSpec, fs::Real) = Lowpass(
    prewarp(normalize_freq(ftype.w, fs), spec)
)

dcgain(ftype::Highpass, fs::Real) = cispi(-normalize_freq(ftype.w, fs))
prewarp(ftype::Highpass, spec::FilterSpec, fs::Real) = Highpass(
    prewarp(normalize_freq(ftype.w, fs), spec)
)

dcgain(ftype::Bandpass, fs::Real) = cispi(-normalize_freq(ftype.w2, fs))
prewarp(ftype::Bandpass, spec::FilterSpec, fs::Real) = Bandpass(
    prewarp(normalize_freq(ftype.w1, fs), spec),
    prewarp(normalize_freq(ftype.w2, fs), spec)
)

dcgain(ftype::Bandstop, fs::Real) = cispi(-normalize_freq(ftype.w2, fs))
prewarp(ftype::Bandstop, spec::FilterSpec) = Bandstop(
    prewarp(normalize_freq(ftype.w1, fs), spec),
    prewarp(normalize_freq(ftype.w2, fs), spec)
)

function unwarp!(y::AbstractVector, x::AbstractVector, spec::FilterSpec)
    for i in eachindex(x)
        y[i] = cis(unwarp(-im * x[i], spec))
    end
    return y
end

function unity_gain(
    filt::ZeroPoleGain{:s,Z,P,K}, spec::FilterSpec, x::Number
) where {Z,P,K}
    z = unwarp!(zeros(filt, spec), filt.z, spec)
    p = unwarp!(Vector{P}(undef, length(filt.p)), filt.p, spec)
    k = abs(prod(x .- p)) / abs(prod(x .- z))
    return ZeroPoleGain{:z}(z, p, k / sqrt(2))
end

function digital(ftype::FilterType, spec::FilterSpec, fs::Real)
    fnorm = prewarp(ftype, spec, fs)
    filt = transform_prototype(fnorm, prototype(spec.n))
    return unity_gain(filt, spec, dcgain(ftype, fs))
end

## FILTER SPECIFICATIONS ###################################################################

struct Butterworth <: FilterSpec
    n::Int
end

prewarp(ω::Real, ::Butterworth) = tanpi(ω / 2)
unwarp(Ω::Number, ::Butterworth) = 2 * atan(Ω)

function Base.zeros(filt::ZeroPoleGain{:s,Z,P,K}, ::Butterworth) where {Z,P,K}
    return fill(convert(Z, -1), max(length(filt.p), length(filt.z)))
end

struct Henderson <: FilterSpec
    n::Int
end

prewarp(ω::Real, ::Henderson) = sinpi(ω / 2)
unwarp(Ω::Number, ::Henderson) = 2 * asin(Ω)

function Base.zeros(filt::ZeroPoleGain{:s,Z,P,K}, ::Henderson) where {Z,P,K}
    return zeros(Z, max(length(filt.p), length(filt.z)))
end

end
