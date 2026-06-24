### A Pluto.jl notebook ###
# v0.20.16

using Markdown
using InteractiveUtils

# ╔═╡ b83e25b3-e82c-4a5d-9330-0d31cef65213
begin
    using Revise
    using DrWatson
    quickactivate(@__DIR__, "ContinuousPotts")
end

# ╔═╡ 97ab6b4b-fece-40aa-894d-07c41fe0afe3
begin
    using BioSequenceMappings
    using Chain
    using DataFrames
    using DataFramesMeta
    using Distributions
    using LaTeXStrings
    using Logging, LoggingExtras
    using MultivariateStats
    using PottsEvolver
    using ContinuousPotts
    using PlutoUI
    using StatsBase
    using StatsPlots
end

# ╔═╡ 0f3e08b4-5cb6-11f0-2ee0-03e307beec43
md"""
the input should be a family and a step type.
Must generate data with
- three initial sequences / contexts: high, intermediate, low rate
- a matrix R_i^c of context rates, of dimension LxM (M fixed, natural sequences)
- a ranking of sites (permutation of length L)
- a division in chunks
- Hamming distance vs time for each chunk and context (need the chain data for this..)
"""

# ╔═╡ bc7beb6d-20cd-442e-94cb-3757e891e9e2
"""
	load_sequence_and_models(family; M_max=1000)
"""
function load_sequence_and_models(family; M_max=1000)
    potts = CP.load_model(family=(family, "potts"))

    fastafile = projectdir(CP.ref_families[family]["alignment"])
    aln = BioSequenceMappings.read_fasta(fastafile)
    if size(aln, 2) > M_max
        aln = BioSequenceMappings.subsample_random(aln, M_max)
    end
    # natural as vector of AASequence
    natural = map(AASequence, aln)

    return potts, natural
end

# ╔═╡ a0b9876a-a0eb-4f55-9947-de7aa7bafba4
"""
	get_chain_data_all(family, step_type)
"""
function get_chain_data_all(family, step_type)
    # data with all sequences - necessary for hamming distances between chunks
    datafile = datadir("simulated/chains", family, "data_concatenated.jld2")
    data = wload(datafile)["data"]

    # data_R_init
    datafile = datadir("simulated/chains", family, "data_summarized.jld2")
    data_R_init = wload(datafile)["data_R_init"]

    @subset! data @byrow :model == "potts"
    @subset! data @byrow :step_type == step_type
    @subset! data_R_init @byrow :step_type == step_type
    @select!(data_R_init, :init, :R_potts)

    data = innerjoin(data_R_init, data, on=:init)

    return data
end

# ╔═╡ 20d55429-9af1-4091-a5ce-099e61f5924e
# ╠═╡ disabled = true
#=╠═╡
function get_chain_data_Rinit(family)
	datafile = datadir("simulated/chains", family, "data_summarized.jld2")
	return wload(datafile)["data_R_init"]
end
  ╠═╡ =#

# ╔═╡ 9c38bef9-1eb2-46b5-b5ac-faa8d65ecc6d
"""
	get_contexts(family, step_type; qs=[.1, .5, .9])

Return an array of tuple (init, R).
"""
function get_contexts(family, step_type)
    dat_init = wload(datadir("initial_sequences", family, "initial_sequences.jld2"))
    initial_sequences = collect(values(dat_init[string(step_type)]))
    return sort(initial_sequences, by=x->x[2])
end

# ╔═╡ c3fcf329-b279-473a-b624-87a8b50feed2
# ╠═╡ disabled = true
#=╠═╡
function quantile_index(X, q)
	quantiles_X = quantile(X, q)
	return map(quantiles_X) do val
		argmin(i -> abs(X[i] - val), 1:length(X))
	end
end
  ╠═╡ =#

# ╔═╡ eccfa3cf-8a6c-4876-83ad-d5ad5218e8b1
"""
	get_R_context_matrix(sequences, potts, step_type)
"""
function get_R_context_matrix(sequences, potts, step_type)
    R_mat = mapreduce(hcat, sequences) do sequence
        CP.Ri_context(sequence, potts, step_type)
    end
    # normalize and return - average rate should be one
    Ω = mean(R_mat)
    return R_mat / Ω, Ω
end

# ╔═╡ 617778ad-229b-41d6-b6c4-a707557e7aeb
"""
	get_site_ranking(Rmat)
"""
function get_site_ranking(Rmat)
    # Rmat is of dimensions LxM
    Rmat = Rmat .- mean(Rmat, dims=2) # remove mean over seqs
    C = Rmat * Rmat' / size(Rmat, 2) # LxL matrix
    site_ranking, score, _ = CP.variance_contribution_scores(C)
    return site_ranking, score
end

# ╔═╡ 6e8307cd-8f6f-4b8e-83fa-c6c7ad2c839d
"""
	get_chunks(site_ranking, R_mat; nchunks=3, chunk_strategy=:equal)
"""
function get_chunks(
    site_ranking, R_mat; nchunks=3, chunk_strategy=:equal
)
    chunks = if chunk_strategy == :equal
        get_equal_size_chunks(site_ranking, nchunks)
    else
        error("Unknown `chunk_strategy` $(chunk_strategy)")
    end
    if nchunks == 3
        labels = ["context-dependent", "intermediate", "context-independent"]
        return collect(zip(labels, chunks))
    else
        error()
    end
end

# ╔═╡ 39d3bf11-9a08-4d32-8458-0a23025bee67
"""
	get_equal_size_chunks(site_ranking, nchunks)
"""
function get_equal_size_chunks(site_ranking, nchunks)
    L = length(site_ranking)
    breakpoints = vcat(0, [i*div(L, nchunks) for i in 1:(nchunks-1)], L)
    return map(1:nchunks) do i
        site_ranking[(breakpoints[i]+1):breakpoints[i+1]]
    end
end

# ╔═╡ bbe90300-d644-4af5-b76a-93ee08a3828d
function get_hamming_v_time_chunk(data, chunk)
    label, chunk = chunk
    # for each chain, compute hamming to init for this chunk
    df = @select data @byrow begin
        :init
        :context
        :R_potts
        :tvals
        :hamming_init = map(s -> hamming(:init, s; positions=chunk), :sequences)
    end
    # average over each initial sequence
    gdf = groupby(df, [:context])
    df = @combine gdf begin
        :mean_hamming_init = mean(:hamming_init; dims=1)
        :tvals = mean(:tvals; dims=1)
        :Rinit_av = mean(:R_potts)
    end
    @transform df @byrow begin
        :chunk_label = label
        :chunk = chunk
    end
end

# ╔═╡ 5c961a3b-9652-4dd0-a086-a6e5d84868ec
function get_hamming_v_time(
    family, step_type, chunks;
    quantiles=[0.33, 0.66, 1.],
    quantile_names=["slow contexts", "intermediate", "fast contexts"],
)

    # load data : this is long and takes memory
    data = get_chain_data_all(family, step_type)

    # for each init, assign it to slow/intermediate/fast context based on R_potts
    Rquantiles = quantile(data.R_potts, quantiles)
    get_quantile_name(R) =
        for (name, Rq) in zip(quantile_names, Rquantiles)
            if R <= Rq
                return name
            end
        end
    @transform! data @byrow :context = get_quantile_name(:R_potts)

    # for each chunk, compute hamming vs time and average over repetitions of the same init
    # cat the `nchunk` resulting dataframes
    # note: a chunk is a tuple (label, positions)
    data = mapreduce(vcat, chunks) do chunk
        get_hamming_v_time_chunk(data, chunk)
    end

    # should contain everything needed for plotting!
    return data
end

# ╔═╡ 60194c9e-818b-48b1-a858-54f81034574d
function make_data_fig3(family, step_type; M_max=1000)
    potts, naturals = load_sequence_and_models(family; M_max)
    initial_sequences = get_contexts(family, step_type)
    R_mat, Ω = get_R_context_matrix(naturals, potts, step_type)
    Ri_inits = Dict(
        init[1] => CP.Ri_context(init[1], potts, step_type) / Ω
        for init in initial_sequences
    )
    site_ranking, _ = get_site_ranking(R_mat)
    chunks = get_chunks(site_ranking, R_mat; nchunks=3)
    data_hvt = get_hamming_v_time(family, step_type, chunks)

    data = @strdict(
        potts, initial_sequences, R_mat, Ri_inits, site_ranking, chunks, data_hvt
    )
    @tag! data

    filename = projectdir("data/figures/fig3", "$(family)_$(step_type).jld2")
    wsave(filename, data)
end

# ╔═╡ 0b9b63da-dc5b-4577-b930-58e25fd92a0e
# ╠═╡ disabled = true
#=╠═╡
for family in ["PF00595", "PF13354"]
	make_data_fig3(family, :glauber)
end
  ╠═╡ =#

# ╔═╡ ebb3b1bd-e349-4d8e-a428-b1c7cdc39e3d
# for step_type in [:glauber, :gibbs, :metropolis, :mutsel, :sqrt]
for step_type in [:mutsel]
    @info step_type
    make_data_fig3("PF00072", step_type)
end

# ╔═╡ d97f9930-2e0e-4a51-a48f-ec1a32351660


# ╔═╡ Cell order:
# ╟─0f3e08b4-5cb6-11f0-2ee0-03e307beec43
# ╠═b83e25b3-e82c-4a5d-9330-0d31cef65213
# ╠═97ab6b4b-fece-40aa-894d-07c41fe0afe3
# ╟─bc7beb6d-20cd-442e-94cb-3757e891e9e2
# ╠═a0b9876a-a0eb-4f55-9947-de7aa7bafba4
# ╠═20d55429-9af1-4091-a5ce-099e61f5924e
# ╠═9c38bef9-1eb2-46b5-b5ac-faa8d65ecc6d
# ╠═c3fcf329-b279-473a-b624-87a8b50feed2
# ╠═eccfa3cf-8a6c-4876-83ad-d5ad5218e8b1
# ╟─617778ad-229b-41d6-b6c4-a707557e7aeb
# ╟─6e8307cd-8f6f-4b8e-83fa-c6c7ad2c839d
# ╟─39d3bf11-9a08-4d32-8458-0a23025bee67
# ╠═5c961a3b-9652-4dd0-a086-a6e5d84868ec
# ╠═bbe90300-d644-4af5-b76a-93ee08a3828d
# ╠═60194c9e-818b-48b1-a858-54f81034574d
# ╠═0b9b63da-dc5b-4577-b930-58e25fd92a0e
# ╠═ebb3b1bd-e349-4d8e-a428-b1c7cdc39e3d
# ╠═d97f9930-2e0e-4a51-a48f-ec1a32351660
