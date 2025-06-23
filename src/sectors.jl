#=====================================================================#
######################## PCA at sequence level ########################
#=====================================================================#
function compute_sectors_pca_seq(
    sample::AbstractVector{<:AbstractSequence},
    potts::PottsGraph,
    n_sectors=1;
    step_type=:glauber,
    threshold=0.15
)
    (; L, q) = size(potts)

    Ri_context_matrix = mapreduce(hcat, sample) do sequence
        Ri_context(sequence, potts, step_type)
    end
    pca = fit(PCA, Ri_context_matrix; maxoutdim=n_sectors)
    projmat = projection(pca)

    # All sites having a |component| > threshold on each PC
    sectors = map(eachcol(projmat)) do pc
        findall(>(threshold), abs.(pc))
    end
    # Making sure they do not overlap
    ticked = []
    for (i, sec) in enumerate(sectors)
        filter!(x -> !in(x, ticked), sec)
        append!(ticked, sec)
    end

    return collect(zip(sectors, eachcol(projmat))) # return sectors and the corresponding PC
end

"""
    compute_context_dependence_pca_seq(
        sample::AbstractVector{<:AbstractSequence},
        potts::PottsGraph;
        step_type=:glauber,
        eigcomponents=1:3,
    )
"""
function compute_context_dependence_pca_seq(
    sample::AbstractVector{<:AbstractSequence},
    potts::PottsGraph;
    step_type=:glauber,
    eigcomponents=1:3,
)
    (; L, q) = size(potts)

    Ri_context_matrix = mapreduce(hcat, sample) do sequence
        Ri_context(sequence, potts, step_type)
    end
    # Use n_eigvals + 1 components
    # the first component mainly correlates with the mean Ri of the site, which is not interesting
    pca = fit(PCA, Ri_context_matrix; maxoutdim=maximum(eigcomponents))
    projmat = projection(pca)
    return Matrix(projmat[:, eigcomponents]')
end

function project_sequence(sequence, sector_pc, potts, step_type)
    R = Ri_context(sequence, potts, step_type)
    return reshape(sector_pc, length(R))' * R
end

#=====================================================================#
######################## PCA at position level ########################
#=====================================================================#

function compute_sectors_pca_sites(
    sample::AbstractVector{<:AbstractSequence},
    potts::PottsGraph,
    n_components=2; # a negative and a positive one
    step_type=:glauber,
    σ_factor=1.5
)

    projection = compute_context_dependence_pca_sites(
        sample, potts;
        step_type, eigcomponents=1 .+ (1:n_components),
    )
    sectors = map(1:n_components) do s
        pc_proj = projection[s,:]
        μ, σ = mean_and_std(pc_proj)
        if abs(μ) > 1e-10
            @warn "Expected mean equal to 0, instead $(μ)"
        end

        sec1 = findall(x -> x - μ > σ_factor*σ, pc_proj) # high values
        sort!(sec1, by=i -> pc_proj[i], rev=true) # highest projections first

        sec2 = findall(x -> μ - x > σ_factor*σ, pc_proj) # low values
        sort!(sec2, by=i -> pc_proj[i]) # lowest projections first

        sec1, sec2
    end
    sectors = collect(Iterators.flatten(sectors)) # flatten all sectors found

    return sectors, projection
end
"""
    compute_context_dependence_pca_sites(
        sample::AbstractVector{<:AbstractSequence},
        potts::PottsGraph,
        step_type=:glauber,
    )

Return a score of context dependence evolution for each site.
    The score is the projection of the rate of evolution of the site for all sequences
    in `sample` against the principal component `eigcomponent` of the site evolution rate.

Positive and negative values indicate strong context dependence, values close to 0 indicate
context independence.
"""
function compute_context_dependence_pca_sites(
    sample::AbstractVector{<:AbstractSequence},
    potts::PottsGraph;
    step_type=:glauber,
    eigcomponents=2:3,
)
    (; L, q) = size(potts)

    Ri_context_matrix = mapreduce(hcat, sample) do sequence
        Ri_context(sequence, potts, step_type)
    end
    # Use n_eigvals + 1 components
    # the first component mainly correlates with the mean Ri of the site, which is not interesting
    pca = fit(PCA, Ri_context_matrix'; maxoutdim=maximum(eigcomponents))
    projection = predict(pca, Ri_context_matrix')
    return projection[eigcomponents,:]
end


#===========================================================================#
########################## Covariance contribution ##########################
#===========================================================================#

function compute_rate_covariance_matrix(
    sample, potts; step_type=:glauber, normalize=true, Rnorm=nothing
)
    (; L, q) = size(potts)
    M = length(sample)

    Ri_context_matrix = mapreduce(hcat, sample) do sequence # LxM matrix
        Ri_context(sequence, potts, step_type)
    end
    if normalize
        if isnothing(Rnorm)
            @info """Normalizing the site rates using the provided sample\
             - make sure it's at equilibrium
            """
            Z = mean(sum(Ri_context_matrix, dims=1)) # the av of sum_a Ri(a) should be L
            Ri_context_matrix .= Ri_context_matrix / Z * L
        else
            Ri_context_matrix /= Rnorm
        end
    end

    _R = (Ri_context_matrix .- mean(Ri_context_matrix, dims=2))
    return _R * _R' / (M-1) # LxL covariance matrix
end
"""
    variance_contribution_scores(sample, potts; kwargs...)
    variance_contribution_scores(covariance_matrix; step_type=:glauber, kwargs...)

Compute an ordering `r` of sites so that for each `K < L`, the `r[1:K]` sites maximize
the variance `V[K]` in sequence evolution rate.
This is done in a greedy way: the next site is chosen to maximize `S[K+1]=V[K+1]-V[K]` with
the `K` first sites fixed.

Return the ranking `r` and the associated contribution score vector `S` of length `L`.
A null score vector `Snull` obtained by averaging random rankings is also returned.
`Snull` and `S` should have the same sum which is the total variance in sequences.
"""
function variance_contribution_scores(sample, potts; kwargs...)
    covar_mat = compute_rate_covariance_matrix(sample, potts; kwargs...)
    return variance_contribution_scores(covar_mat)
end
function variance_contribution_scores(
    covariance_matrix; null=:random, kwargs...
)
    ranking, score = greedy_contribution(covariance_matrix)
    score_null = null_score(covariance_matrix; method=null, kwargs...)
    return ranking, score, score_null
end

function greedy_contribution(covar_mat)
    L = size(covar_mat, 1)

    sites = []
    remaining = collect(1:L)
    contributed_variance = []
    for i in 1:L
        var_contrib, top_j = findmax(remaining) do j
            2*sum(covar_mat[sites, j]) + covar_mat[j,j]
        end
        top_j = remaining[top_j]
        push!(sites, top_j)
        push!(contributed_variance, var_contrib)
        if i < L
            idx = findfirst(==(top_j), remaining)
            deleteat!(remaining, idx)
        end
    end
    return sites, contributed_variance
end
function null_score(covar_mat; method=:random, repeats=10)
    L = size(covar_mat, 1)
    return if method == :random
        mean(1:repeats) do _
            ranking = shuffle(1:L)
            _explained_variance_score(covar_mat, ranking)
        end
    elseif method == :sequence_order
        _explained_variance_score(covar_mat, 1:L)
    elseif method == :rev_sequence_order
        _explained_variance_score(covar_mat, L:-1:1)
    else
        error("Unknown method $method")
    end
end
function _explained_variance_score(covar_mat, ranking)
    S = []
    for (i, r) in enumerate(ranking)
        s = 0
        s += covar_mat[r,r]
        s += 2*sum(covar_mat[ranking[1:(i-1)], r])
        push!(S, s)
    end
    return S
end


