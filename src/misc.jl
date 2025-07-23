function upperpart_as_vec(mat::AbstractMatrix{T}) where T
    N, M = size(mat)
    @argcheck N==M "Expected square matrix. Instead size $(size(mat))"
    vals = Vector{Float64}(undef, Int(N*(N-1)/2))
    k = 1
    for j in 1:N, i in (j+1):N
        vals[k] = mat[i,j]
        k += 1
    end

    return vals
end


sat_exponential(t, y0, τ) = y0 * (1 - exp(-t/τ))
sat_exponential(t, p::NamedTuple) = sat_exponential(t, p.y0, p.τ)

function _fit_sat_exponential(t, y; p0 = [0.75, 100.0], kwargs...)
    @. model(t, p) = sat_exponential(t, p[1], p[2])
    fit = curve_fit(model, t, y, p0)
    return (y0=fit.param[1], τ=fit.param[2], fit=fit)
end

function _fit_sat_exponential_time(t, y, y0; τ0 = 100.0, kwargs...)
    @. model(t, p) = sat_exponential(t, y0, p[1])
    fit = curve_fit(model, t, y, [τ0])
    return (; y0, τ=fit.param[1], fit=fit)
end

"""
    fit_sat_exponential(t, y; y0=nothing)

Try to fit `y` with function `t -> y0 * (1 - exp(-t/τ))`.
`y0` can be set in advance, or is fitted if set to `nothing`.
"""
function fit_sat_exponential(t, y; y0=nothing, kwargs...)
    return if isnothing(y0)
        _fit_sat_exponential(t, y; kwargs...)
    else
        _fit_sat_exponential_time(t, y, y0; kwargs...)
    end
end

"""
    fit_poisson_distribution(n, w)

Fit parameters `Z` and `λ` so that
```math
f(n) = Z^{-1}\\frac{\\lambda^n}{n!}e^{-\\lambda} \\simeq w[n]
```
I think `Z` is necessary because `w` is not necessarily normalized accordingly.
"""
function fit_poisson_distribution(n, w)
    # @. model(n, p) = 1/p.Z *
end

#==============================#
########### Plotting ###########
#==============================#

function histogram(H, binwidth = auto_bindwidth(H); kwargs...)
    # edges
    low, high = extrema(H)
    low = low - binwidth/2
    high = high + binwidth/2
    edges = collect(range(low, high, step=Float64(binwidth)))
    xvals = (edges[1:end-1] + edges[2:end])/2

    return histogram!(H, edges, xvals; kwargs...)
end
function histogram!(H, edges, xvals; remove_zeros=false)
    # histogram
    w = fit(Histogram, H, edges).weights
    w = w / sum(w)

    !remove_zeros && return xvals, w

    # remove bins with zero observations
    idx_to_remove = findall(==(0), w)
    deleteat!(w, idx_to_remove)
    deleteat!(xvals, idx_to_remove)
    return xvals, w
end

function shared_histogram(H1, H2, binwidth=auto_bindwidth(H1, H2))
    hmin = min(minimum(H1), minimum(H2))
    hmax = max(maximum(H1), maximum(H2))
    hedges = collect(range(hmin, hmax, step=Float64(binwidth)))
    hvals = (hedges[1:end-1] + hedges[2:end])/2

    w1 = fit(Histogram, H1, hedges).weights
    # w1 = w1 / sum(w1)
    w1 = convert(Vector{Union{Float64, Missing}}, w1)

    w2 = fit(Histogram, H2, hedges).weights
    # w2 = w2 / sum(w2)
    w2 = convert(Vector{Union{Float64, Missing}}, w2)

    for i in 1:length(hvals)
        w1[i] = (w1[i] == 0 ? missing : w1[i])
        w2[i] = (w2[i] == 0 ? missing : w2[i])
    end

    return hvals, w1, w2
end

function auto_bindwidth(X::AbstractVector, Y::AbstractVector, n=50)
    low, high = (min(minimum(X), minimum(Y)), max(maximum(X), maximum(Y)))
    return (high - low) / n
end
auto_bindwidth(X, n=50) = (maximum(X) - minimum(X))/n

function hist_smooth(x, y; nbins=100, kwargs...)
    xmin, xmax = extrema(x)
    edges = range(xmin, xmax, length=nbins+1)
    return hist_smooth(x, y, edges)
end
function hist_smooth(x, y, edges; outliers_left=0., outliers_right=0.)
    idx = exclude_outliers_perm(x; left=outliers_left, right=outliers_right)
    xs = x[idx]
    ys = y[idx]

    summed_weights = fit(Histogram, xs, edges).weights |> cumsum
    nbins = length(edges)-1

    y_av = map(1:nbins) do i
        ilow = i == 1 ? 1 : summed_weights[i-1]
        mean(ys[ilow:summed_weights[i]])
    end
    y_std = map(1:nbins) do i
        ilow = i == 1 ? 1 : summed_weights[i-1]
        std(ys[ilow:summed_weights[i]])
    end
    nsamples = map(1:nbins) do i
        ilow = i == 1 ? 1 : summed_weights[i-1]
        length(ys[ilow:summed_weights[i]])
    end

    bin_centers = (edges[1:end-1] .+ edges[2:end])/2
    return bin_centers, y_av, y_std, nsamples
end

function exclude_outliers_perm(x; left = 0., right = 0.)
    idx = sortperm(x)
    L = length(x)
    rb = L - Int(floor(right * L))
    lb = 1+Int(floor(left * L))
    return idx[lb:rb]
end

function _movavg_smooth(
    x::Vector{Float64}, y::Vector{Float64}; window=Int(ceil(length(y)/50))
)
    @argcheck length(x) == length(y)
    @argcheck issorted(x)

    X = rollmean(x, window)
    Y = rollmean(y, window)
    σY = rollstd(y, window)

    return X, Y, σY
end

function movavg_smooth(x::Vector{Float64}, y::Vector{Float64}; kwargs...)
    X, Y = if !issorted(x)
        idx = sortperm(x)
        x[idx], y[idx]
    else
        x, y
    end
    return _movavg_smooth(X, Y; kwargs...)
end
function movavg_smooth(x, y; kwargs...)
    return movavg_smooth(
        convert(Vector{Float64}, x), convert(Vector{Float64}, y); kwargs...
    )
end



#=====================#
######## Other ########
#=====================#

"""
    extract_integers(s)

Extract all integers found in s and return them as a vector.
"""
function extract_integers(s::AbstractString)
    matches = eachmatch(r"\d+", s)
    integers = map(matches) do m
        tryparse(Int, m.match)
    end

    return integers
end
