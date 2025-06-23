"""
    maximum_likelihood_distance(
        init_sequences, final_sequences, profile::PottsGraph, step_type
    )

For each pair of root/leaf sequences in `zip(init_sequences, final_sequences)`,
estimate the maximum likelihood distance between using a profile model.
"""
function maximum_likelihood_distance(
    init_sequences, final_sequences, profile::PottsGraph, step_type;
    subsequence=nothing, progress=false
)
    if step_type == :gibbs
        return maximum_likelihood_distance_gibbs(
            init_sequences, final_sequences, profile; subsequence, progress
        )
    end

    M = length(init_sequences)
    @argcheck length(final_sequences) == M

    # pre-diagonalized rate matrices for all sites
    Qs = transition_rates(profile, step_type)
    diagonalized_Qs = map(Qs) do Q
        λ, P = eigen(Q)
        P = real.(P)
        λ = real.(λ)
        P, λ, inv(P)
    end

    #
    (; L) = size(profile)
    if isnothing(subsequence)
        subsequence = collect(1:L)
    end
    subsequence = convert(Vector{Int}, subsequence)

    # inference
    inferred_distances = zeros(Float64, M)
    optstates = Vector{Any}(undef, M)
    progress = Progress(length(init_sequences); enabled=progress)
    for (i, (s0, s1)) in enumerate(zip(init_sequences, final_sequences))
        optstates[i] = _maximum_likelihood_distance(s0, s1, diagonalized_Qs, subsequence)
        inferred_distances[i] = optstates[i].u[1] # the time
        next!(progress)
    end
    return inferred_distances, optstates
end

function _maximum_likelihood_distance(
    S1::AbstractSequence,
    S2::AbstractSequence,
    diagonalized_Qs::Vector{Tuple{Matrix{Float64}, Vector{Float64}, Matrix{Float64}}},
    subsequence::Vector{Int}=collect(1:length(S1))
)
    p = (S1, S2, diagonalized_Qs, subsequence)
    t0 = [.1]
    lb = [1/length(S1)]
    ub = [5]
    optf = OptimizationFunction(_objective, AutoForwardDiff())
    prob = OptimizationProblem(optf, t0, p; lb, ub, sense = Optimization.MaxSense)
    return sol = solve(prob, Optimization.LBFGS())
end

function _objective(t, p)
    L = length(p[1]) # starting sequence
    llk = 0.
    for i in p[4] # the subsequence, usually 1:L
        a = p[1][i]
        b = p[2][i]
        P, λ, iP = p[3][i]
        Pab = 0.
        for c in 1:length(λ)
            Pab += P[a,c]*exp(t[1]*λ[c])*iP[c,b]
        end
        if !isreal(Pab) && imag(Pab) > 1e-10
            @warn "Imaginary part $(imag(Pab))"
        end
        llk += log(max(0, real(Pab)))
    end
    return -llk
end

#=============================================#
################ Gibbs version ################
#=============================================#
function maximum_likelihood_distance_gibbs(
    init_sequences, final_sequences, profile::PottsGraph;
    subsequence=nothing, progress=false
)
    M = length(init_sequences)
    @argcheck length(final_sequences) == M

    # normalization for the mutation rate
    (;L, q) = size(profile)
    p = softmax(profile.h) # eq. distribution
    Gav = sum(x -> x^2, p)/L
    μ = 1/(1-Gav) # this should multiply time in all optimizations

    #
    if isnothing(subsequence)
        L = size(profile).L
        subsequence = collect(1:L)
    end
    subsequence = convert(Vector{Int}, subsequence)

    # inference
    inferred_distances = zeros(Float64, M)
    optstates = Vector{Any}(undef, M)
    progress = Progress(length(init_sequences); enabled=progress)
    for (i, (s0, s1)) in enumerate(zip(init_sequences, final_sequences))
        optstates[i] = _maximum_likelihood_distance_gibbs(s0, s1, p, μ, subsequence)
        inferred_distances[i] = optstates[i].u[1] # the time
        next!(progress)
    end
    return inferred_distances, optstates
end

function _maximum_likelihood_distance_gibbs(
    S1::AbstractSequence,
    S2::AbstractSequence,
    π::Matrix{Float64},
    μ::Float64,
    subsequence::Vector{Int}=collect(1:length(S1)),
)
    p = (S1, S2, π, μ, subsequence)
    t0 = [.1]
    lb = [1/length(S1)]
    ub = [5]
    optf = OptimizationFunction(_objective_gibbs, AutoForwardDiff())
    prob = OptimizationProblem(optf, t0, p; lb, ub, sense = Optimization.MaxSense)
    return sol = solve(prob, Optimization.LBFGS())
end

function _objective_gibbs(t, p)
    L = length(p[1]) # starting sequence
    llk = 0.
    π = p[3]
    μ = p[4]
    for i in p[5] # p[5] is subsequence, defaults to 1:L
        a = p[1][i]
        b = p[2][i]
        ν = exp(-μ*t[1])
        lk = (1-ν)*π[b, i]
        lk += a == b ? ν : 0
        llk += log(lk)
    end
    return -llk
end

#==============================================================================#
########################### Profile transition rates ###########################
#==============================================================================#

"""
    transition_rates(profile, step_type)

Compute the site-specific transition rate matrices for a profile model and the given step type.
The resulting Q matrices are normalized "globally":
- the average rate μ_i is computed for matrix Q_i by doing
  the scalar product between the equilibrium probability and the diagonal elements of Q_i
- the total rate μ = sum(μ_i) is computed, and matrices are scaled by μ
"""
function transition_rates(profile, step_type)
    (;L) = size(profile)
    Qs = map(i -> transition_rate(profile, i, step_type), 1:L)
    normalize_transition_rates!(Qs, profile)
    return Qs
end
function transition_rate(profile, i, step_type)
    return if step_type == :gibbs
        transition_rate_gibbs(profile, i)
    elseif step_type == :glauber
        transition_rate_glauber(profile, i)
    elseif step_type == :metropolis
        error(":metropolis step type not implemented")
    elseif step_type == :sqrt
        error(":sqrt step type not implemented")
    else
        error("Unrecognized `step_type`.")
    end
end

function transition_rate_gibbs(profile, i)
    (; q) = size(profile)
    Q = zeros(Float64, q, q)
    p = softmax(profile.h[:, i])
    for b in 1:q
        Q[:, b] .= p[b]
        Q[b, b] = p[b] - 1
    end
    return Q
end
function transition_rate_glauber(profile, i)
    (; q) = size(profile)
    Q = zeros(Float64, q, q)
    for a in 1:q, b in Iterators.filter(!=(a), 1:q)
        Q[a, b] = 1/(1+exp(profile.h[a,i] - profile.h[b,i]))
    end
    for a in 1:q
        Q[a,a] = -sum(Q[a,:])
    end
    return Q
end

function normalize_transition_rates!(Q::Vector{<:AbstractMatrix}, profile)
    (;L) = size(profile)
    μ = mean(1:L) do i
        p = softmax(profile.h[:, i])
        -sum(a -> p[a]*Q[i][a,a], 1:length(p))
    end
    Q .= Q/μ
    return nothing
end

function softmax(x::AbstractVector{<:AbstractFloat})
    # Subtract the max value for numerical stability
    max_val = maximum(x)
    exp_x = exp.(x .- max_val)
    return exp_x / sum(exp_x)
end
function softmax(matrix::AbstractMatrix{<:AbstractFloat})
    # Subtract the maximum for numerical stability
    max_vals = maximum(matrix, dims=1)
    exp_matrix = exp.(matrix .- max_vals)

    # Compute the sum along each column
    sum_exp = sum(exp_matrix, dims=1)

    # Compute the softmax
    softmax_matrix = exp_matrix ./ sum_exp

    return softmax_matrix
end
