function permutation_score(p::AbstractVector, K::Int, C; Cbuffer=similar(C))
    Cbuffer .= @view C[p,p]
    S = 0.
    for j in 1:K, i in (j+1):K
        S += Cbuffer[i,j]
    end
    S *= 2
    for i in 1:K
        S += Cbuffer[i,i]
    end
    return S
end


function permutation_score(p::AbstractVector, C; Cbuffer=similar(C))
    # nb test, this works
    L = length(p)
    Cbuffer .= @view C[p,p]
    S = 0.
    for j in 1:L, i in (j+1):L
        S += (L-i+1) * Cbuffer[i,j]
    end
    S *= 2
    for i in 1:L
        S += (L-i+1) * Cbuffer[i,i]
    end
    return S
end

function Δ_permutation_score(i, j, p::AbstractVector, C)
    # assume that C is already permuted
    # nb test: this works!!
    @argcheck i < j
    L = length(p)
    S = 0.
    for l in 1:(i-1)
        S += (C[j, l] - C[i, l])
    end
    S *= (j-i)

    for l in (i+1):(j-1)
        S += (j-l)*(C[j, l] - C[i, l])
    end
    S *= 2

    S += (j-i)*(C[j,j] - C[i,i])
    return S
end

@kwdef mutable struct SAState
    # schedule
    Tmax ::Float64 = 10
    Tmin ::Float64 = 1e-3
    schedule_length :: Int = 100
    T_schedule :: Vector{Float64} = reverse(logrange(Tmin, Tmax, length=schedule_length))
    steps_per_T :: Int = 100

    # # current state
    # t :: Int = 1 # where we are in the schedule
    # T :: Float64 = T_schedule[t]

    # history
    score :: Vector{Float64} = []
    acceptance_rate :: Vector{Float64} = []
end

function anneal(C::Matrix{Float64}, state::SAState = SAState())
    L = size(C, 1)
    conf = randperm(L)
    Cperm = copy(C[conf, conf])

    push!(state.score, permutation_score(conf, C))
    configurations = [copy(conf)]
    @showprogress for (t, T) in enumerate(state.T_schedule)
        acceptance_rate, Δscore = mcmc_chain!(conf, Cperm, 1/T, state.steps_per_T)

        push!(state.score, state.score[end] + Δscore)
        push!(state.acceptance_rate, acceptance_rate)
        push!(configurations, copy(conf))
    end
    return configurations, state
end

function mcmc_chain!(conf, C, β, n_steps)
    # C should be permuted
    n_accepted = 0
    Δscore = 0.
    for _ in 1:n_steps
        accepted, δ_score, _ = metro_step!(conf, C, β)
        Δscore += δ_score
        accepted && (n_accepted += 1)
    end
    acceptance_rate = n_accepted / n_steps
    return acceptance_rate, Δscore
end


function metro_step!(p::Vector{Int}, C::Matrix{Float64}, β::Float64)
    # C should be permuted
    # Picking sites to flip
    L = length(p)
    i = rand(1:L)
    j = rand(1:L)
    while j == i
        j = rand(1:L)
    end
    i, j = min(i, j), max(i, j) # need i < j

    # flip or not
    Δscore = Δ_permutation_score(i, j, p, C)
    if Δscore > 0 || rand() < exp(β*Δscore)
        p[i], p[j] = p[j], p[i]
        C[[i, j], :] .= C[[j, i], :]
        C[:, [i, j]] .= C[:, [j, i]]
        return true, Δscore, i, j
    else
        return false, 0., i, j
    end
end

#=====================#
######## Utils ########
#=====================#

linear_schedule(Tmin, Tmax, n) = range(Tmin, Tmax, length=n)

