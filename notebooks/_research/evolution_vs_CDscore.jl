### A Pluto.jl notebook ###
# v0.20.9

using Markdown
using InteractiveUtils

# ╔═╡ ab7cfdcf-20f1-4a80-a049-e68589221943
begin
	using Revise
	using DrWatson
	quickactivate(@__DIR__, "ContinuousPotts")
end

# ╔═╡ 66705ed8-242e-443b-aa93-ed98a6fe9330
begin
	
	using BioSequenceMappings
	using ContinuousPotts
	using Combinatorics
	using DataFrames
	using DataFramesMeta
	using Distributions
	using JLD2
	using OneHotArrays
	using PottsEvolver
	using PlutoUI
	using Random
	using StatsBase
	using StatsPlots
	using TimerOutputs
end

# ╔═╡ a4085047-b25d-4917-a444-8657f7387dc1
include(joinpath(homedir(), ".julia/config/plot_defaults.jl"))

# ╔═╡ cade1379-0787-48a6-9eef-5905bfe92b6c
PlutoUI.TableOfContents()

# ╔═╡ 29ab4d8b-d305-48cd-8613-486cbcbaaea4
Plots.default(; pubfig(18)...)

# ╔═╡ e0863ad3-b675-4e70-98e2-e283501e8e19
mm = Plots.PlotMeasures.mm

# ╔═╡ 12680a6a-13f8-4814-8341-fdcfdfbfd1d3
md"# Setup"

# ╔═╡ 46554d11-0825-4832-8f50-913c17f29eb2
family = "PF00072"

# ╔═╡ b7eff274-721d-4860-9e9a-a0125d5de1f4
step_type = :glauber

# ╔═╡ c76674c7-4f4f-41d1-b681-d73c563baf75
potts = let
	potts = CP.load_model(family=(family, "potts"))
	PottsEvolver.set_gauge!(potts)
end

# ╔═╡ e4de2e8c-5262-4c4b-8b9e-b2fbabffcc86
(;L, q) = size(potts)

# ╔═╡ f38b8d59-fdbd-4efb-a48a-5a00c015cc91
natural = let
	fastafile = projectdir(CP.ref_families[family]["alignment"])
	aln = BioSequenceMappings.read_fasta(fastafile)
	aln = BioSequenceMappings.subsample(aln, 1:50:size(aln, 2))
	# as vector of AASequence
	 map(AASequence, aln)
end

# ╔═╡ 189bd178-0307-4dd1-865b-d41b5870e128
eq_sample = let
	params = SamplingParameters(; 
		sampling_type=:discrete, 
		Teq=25*L						
   )
	mcmc_sample(
		potts, 2000, params; init=:random_aa, progress_meter=false,
	).sequences
end

# ╔═╡ 67ec8d96-bcba-4afd-956d-a1175d8693fa
cd_score = let
	pc = 1
	score = CP.compute_context_dependence_pca_seq(
		natural, potts; step_type, eigcomponents=1:5
	)
	score[pc, :]
end

# ╔═╡ 33bfddaf-6bf5-4907-acd8-75527589c163
π_nat = site_specific_frequencies(Alignment(natural));

# ╔═╡ 031f08b9-8d2b-4cd2-8524-0dd048c809af
π_eq = site_specific_frequencies(eq_sample);

# ╔═╡ 4bbef450-701b-4a22-a666-b0683a03cc8b
scatter(
	vec(π_nat), vec(π_eq),
	lim=(1e-3, 1e-3),
	scale=:log10,
)

# ╔═╡ 85cae029-3b74-42c2-81fd-7526aee6662a
md"""
## Chains
"""

# ╔═╡ 68afefe0-064e-4589-a94c-5064fccbb4b0
Rdict_potts = CP.ref_families[family]["potts"]["av_sub_rate_model"]["aa"];

# ╔═╡ 464e55e0-dae5-4511-a061-6b6c9fb31795
datafile = datadir("simulated/chains/PF00072/data_concatenated.jld2")

# ╔═╡ db6b9a32-20cd-4d19-8db5-031650b12a80
md"""
# Results
"""

# ╔═╡ 2ccedaaf-8c0d-42f0-bbc9-a56885228151
md"""
## KL distances 
"""

# ╔═╡ 2d11cdae-5686-4960-b336-e93eb23a8d4a
md"""
## context entropy
"""

# ╔═╡ d3b5ec8d-ba0d-4ba7-817b-9a6f103cb630
md"""
## Sector score
"""

# ╔═╡ c979db52-f46d-4790-8661-1e80f5e78cd7
site_scoreseq = CP.compute_context_dependence_pca_seq(
	natural, potts; step_type, eigcomponents=1:1
) |> vec

# ╔═╡ 34ccd1c6-3199-4995-bc04-a9299abc79db
site_scoresites = CP.compute_context_dependence_pca_sites(
	natural, potts; step_type, eigcomponents=2:2
) |> vec

# ╔═╡ f41abc3b-7de4-4325-8642-aa8e18639b84
site_permutation = sortperm(site_scoresites; rev=false)

# ╔═╡ 432944d2-aec5-4e0a-9e5d-102525c92dce
site_scoresites[36]

# ╔═╡ ee29077c-c01c-49a0-933d-3c378412db1a
md"""
## Misc
"""

# ╔═╡ aa59421d-0f33-4fef-8f19-5eb5df7a7ed6
md"""
## Heatmap at each time
"""

# ╔═╡ a7b51118-60f4-4a1c-aebc-cabb6fc79e96


# ╔═╡ a31d8936-acbd-49c1-aac2-1990b99fd0d4
site_permutation[77]

# ╔═╡ 7dcf2bdd-8aa0-4936-bf87-96d7c96a123d
site_permutation[33]

# ╔═╡ eac13d24-8d4e-4252-81e8-57a2dfda8cb0
md"""
# Utils
"""

# ╔═╡ c6496447-32b8-49fa-aeda-7db72710a0e2
function observed_entropy_trajectories(s0, trajectories, potts)
	T = length(first(trajectories))
	q, L = size(π_eq)

	traj_with_init = ([[s0]], trajectories)
	
	entropy_mat = zeros(Float64, T+1, L)
	for t in 1:(T+1)
		# sequences at time t for all trajectories
		sequences_at_t = if t == 1
			[s0]
		else
			[traj[t-1] for traj in trajectories]
		end
		# context dependent probability in these sequences
		π_observed = site_specific_frequencies(Alignment(sequences_at_t))
		entropy_mat[t, :] .= map(i -> entropy(π_observed[:, i]), 1:L)
	end
	return entropy_mat
end

# ╔═╡ f1c5a376-2d9a-4741-8127-8e16dc1bf3e4
"""
	average_context_probability(sequences, potts)

For each sequence in `sequences`, compute the matrix of context dependent site distributions. Return the average of the matrices. 
"""
function average_context_probability(sequences, potts)
	(;q, L) = size(potts)
	P = zeros(Float64, q, L)
	holder = similar(P)
	for seq in sequences
		P .+= CP.context_dependent_probability(seq, potts; local_field=holder)
	end
	return P / length(sequences)
end

# ╔═╡ cdfbf177-7688-453f-850c-c0c43297f527
function context_entropy_trajectories(s0, trajectories, potts)
	T = length(first(trajectories))
	q, L = size(π_eq)

	traj_with_init = ([[s0]], trajectories)
	
	entropy_mat = zeros(Float64, T+1, L)
	for t in 1:(T+1)
		# sequences at time t for all trajectories
		sequences_at_t = if t == 1
			[s0]
		else
			[traj[t-1] for traj in trajectories]
		end
		# context dependent probability in these sequences
		π_context = average_context_probability(sequences_at_t, potts) # qxL matrix
		entropy_mat[t, :] .= map(i -> entropy(π_context[:, i]), 1:L)
	end
	return entropy_mat
end

# ╔═╡ ebd23e1c-aa1e-4cbc-ae4a-fbcb7526847b
function sequence_sub_rate(seq, model, step_type, R)
	L = size(model).L
	Q = PottsEvolver.transition_rates(seq, model, step_type)
	return sum(Q)/R*L
end

# ╔═╡ 663d2264-902a-486b-83c8-a584bf1d615c
data = let
	@load datafile data 
	@subset! data begin
		:step_type .== step_type
		:sampling_type .== Symbol("continuous")
		:model .== "potts"
	end
	@transform! data begin
		@byrow :Rinit = let # R of initial sequence (scaled) 
			R = Rdict_potts[string(:step_type)]
			round(sequence_sub_rate(:init, potts, :step_type, R); sigdigits=3)
		end
	end
end;

# ╔═╡ 0eb3571b-40e3-4b55-a3ef-17195c80e319
size(data)

# ╔═╡ 787b17d2-5eb9-4d04-9aed-b902bf83b487
tvals = vcat([0], first(data.tvals))

# ╔═╡ 028cfa9f-69b7-4562-bfdd-b5d55c791a95
T = length(tvals)

# ╔═╡ c974263d-dea7-47ea-b1eb-2c3286ba9259
M = length(unique(data.init))

# ╔═╡ 7d92ff22-76f4-4709-b780-2a6df8594fed
"""
`T x L x M` matrix where `T` is the length of trajectories (time 0 included) and `M` the number of initial sequences
"""
OS_trajectories = let
	D = map(unique(data.init)) do s0
		df = @subset data @byrow :init == s0
		df = df[:, :]
		trajectories = df.sequences
		observed_entropy_trajectories(s0, trajectories, potts)
	end
	cat(D..., dims=3)
end

# ╔═╡ e2893242-c7f4-41bb-a64d-56e53a361aae
av_OS_trajectories = @chain mean(OS_trajectories, dims=3) reshape(T, L);

# ╔═╡ 80a5a44f-c525-4e69-a970-bfe3589601bd
corr_OS_trajectories = let
	C = zeros(L, L, T)
	for i in 1:L, j in i:L
		C[i, j, :] .= map(1:T) do t
			v = mean(OS_trajectories[t, i, :] .* OS_trajectories[t, j, :])
			μ = av_OS_trajectories[t, i] * av_OS_trajectories[t, j]
			v - μ
		end
		C[j, i, :] .= C[i, j, :]
	end
	C
end;

# ╔═╡ 6305a412-c7e7-4d50-bde2-8e3fd8e0698f
let p = plot()
	pairs = ([80, 34], [85, 95])
	for p in pairs
		plot!(
			tvals, corr_OS_trajectories[p[1], p[2], :], label=p
		)
	end
	plot!(
		xlim=(1e-3, :auto),
		xscale=:log10,
	)
end

# ╔═╡ a05d1f1e-2324-4463-bd76-6ebb58d2c19d
findall(isnothing, corr_OS_trajectories)

# ╔═╡ 507aa557-9557-4243-8529-8395eaf55285
let p = plot()
	t = 50
	
	R = Matrix{Union{Float64, Missing}}(
		corr_OS_trajectories[site_permutation, site_permutation, t]
	)
	foreach(i -> R[i,i] = missing, 1:L)
	@info findmax(skipmissing(R))[2]
	max_R = maximum(abs, skipmissing(R))
	heatmap(R; color=:bluesreds, clim=(-max_R, max_R), title=tvals[t])
	# plot!(size=(1000, 800))
	# hline!([findfirst(==(112), site_permutation)])
end

# ╔═╡ 442d1df5-56c7-4e03-9106-30d47dee64c1
let p = plot()
	s0 = 5
	pairs = ([36, 37], [90, 95])
	for (k, p) in enumerate(pairs)
		for i in p
			plot!(
				tvals, OS_trajectories[:, i, s0];# - av_OS_trajectories[:, i]; 
				linewidth=5, label=p, color=k,
			)
		end
	end
	plot!(
		xlim=(1e-3, :auto),
		ylim=(-log(q), log(q))
	)
end

# ╔═╡ 66aba7c1-d7b0-424c-9314-3d8f553e715b
function kldiv(P, Q)
	return sum(zip(P, Q)) do (p, q)
		if p/q > 1e10
			@warn p, q
		end
		p < 1e-10 ? 0 : p * log(p) - p * log(q)
	end
end

# ╔═╡ 367009b0-08a0-49dc-b397-36e12435a142
"""
	kldiv_trajectories(s0, trajectories, π_eq, potts)

`s0` is the starting sequence. 
`trajectories` is the set of trajectories starting from `s0`. Each element is an array of sequences representing the trajectory. 
"""
function kldiv_trajectories(s0, trajectories, π_eq, potts)
	T = length(first(trajectories))
	q, L = size(π_eq)

	traj_with_init = ([[s0]], trajectories)
	
	kldiv_mat = zeros(Float64, T+1, L)
	for t in 1:(T+1)
		# sequences at time t for all trajectories
		sequences_at_t = if t == 1
			[s0]
		else
			[traj[t-1] for traj in trajectories]
		end
		# context dependent probability in these sequences
		π_context = average_context_probability(sequences_at_t, potts) # qxL matrix
		kldiv_mat[t, :] .= map(i -> kldiv(π_eq[:, i], π_context[:, i]), 1:L)
	end
	return kldiv_mat
end

# ╔═╡ 99f3f634-0b72-475e-80ff-ded0790cdcc3
# ╠═╡ disabled = true
#=╠═╡
"""
`T x L x M` matrix where `T` is the length of trajectories (time 0 included) and `M` the number of initial sequences
"""
KL_trajectories = let
	D = map(unique(data.init)) do s0
		df = @subset data @byrow :init == s0
		df = df[:, :]
		trajectories = df.sequences
		kldiv_trajectories(s0, trajectories, π_eq, potts)
	end
	cat(D..., dims=3)
end
  ╠═╡ =#

# ╔═╡ 9aa99904-893a-4e73-b725-94d496d811a7
#=╠═╡
av_KL_trajectories = @chain mean(KL_trajectories, dims=3) reshape(T, L);
  ╠═╡ =#

# ╔═╡ da77beb1-92ee-4bf1-bc8d-cc8d1f1e7311
#=╠═╡
corr_KL_trajectories = let
	C = zeros(L, L, T)
	for i in 1:L, j in i:L
		C[i, j, :] .= map(1:T) do t
			v = mean(KL_trajectories[t, i, :] .* KL_trajectories[t, j, :])
			μ = av_KL_trajectories[t, i] * av_KL_trajectories[t, j]
			v - μ
		end
		C[j, i, :] .= C[i, j, :]
	end
	C
end;
  ╠═╡ =#

# ╔═╡ 5fe0538a-97ed-47d5-be9a-e62bbbea9704
#=╠═╡
corr_KL_trajectories[95, 52, 100]
  ╠═╡ =#

# ╔═╡ Cell order:
# ╠═ab7cfdcf-20f1-4a80-a049-e68589221943
# ╠═66705ed8-242e-443b-aa93-ed98a6fe9330
# ╠═cade1379-0787-48a6-9eef-5905bfe92b6c
# ╠═a4085047-b25d-4917-a444-8657f7387dc1
# ╠═29ab4d8b-d305-48cd-8613-486cbcbaaea4
# ╠═e0863ad3-b675-4e70-98e2-e283501e8e19
# ╟─12680a6a-13f8-4814-8341-fdcfdfbfd1d3
# ╠═46554d11-0825-4832-8f50-913c17f29eb2
# ╠═b7eff274-721d-4860-9e9a-a0125d5de1f4
# ╠═c76674c7-4f4f-41d1-b681-d73c563baf75
# ╠═e4de2e8c-5262-4c4b-8b9e-b2fbabffcc86
# ╠═f38b8d59-fdbd-4efb-a48a-5a00c015cc91
# ╠═189bd178-0307-4dd1-865b-d41b5870e128
# ╠═67ec8d96-bcba-4afd-956d-a1175d8693fa
# ╠═33bfddaf-6bf5-4907-acd8-75527589c163
# ╠═031f08b9-8d2b-4cd2-8524-0dd048c809af
# ╠═4bbef450-701b-4a22-a666-b0683a03cc8b
# ╟─85cae029-3b74-42c2-81fd-7526aee6662a
# ╠═68afefe0-064e-4589-a94c-5064fccbb4b0
# ╠═464e55e0-dae5-4511-a061-6b6c9fb31795
# ╠═663d2264-902a-486b-83c8-a584bf1d615c
# ╠═0eb3571b-40e3-4b55-a3ef-17195c80e319
# ╠═787b17d2-5eb9-4d04-9aed-b902bf83b487
# ╠═028cfa9f-69b7-4562-bfdd-b5d55c791a95
# ╠═c974263d-dea7-47ea-b1eb-2c3286ba9259
# ╟─db6b9a32-20cd-4d19-8db5-031650b12a80
# ╟─2ccedaaf-8c0d-42f0-bbc9-a56885228151
# ╠═99f3f634-0b72-475e-80ff-ded0790cdcc3
# ╠═9aa99904-893a-4e73-b725-94d496d811a7
# ╠═da77beb1-92ee-4bf1-bc8d-cc8d1f1e7311
# ╟─2d11cdae-5686-4960-b336-e93eb23a8d4a
# ╠═7d92ff22-76f4-4709-b780-2a6df8594fed
# ╠═e2893242-c7f4-41bb-a64d-56e53a361aae
# ╠═80a5a44f-c525-4e69-a970-bfe3589601bd
# ╟─d3b5ec8d-ba0d-4ba7-817b-9a6f103cb630
# ╠═c979db52-f46d-4790-8661-1e80f5e78cd7
# ╠═34ccd1c6-3199-4995-bc04-a9299abc79db
# ╠═f41abc3b-7de4-4325-8642-aa8e18639b84
# ╠═432944d2-aec5-4e0a-9e5d-102525c92dce
# ╠═5fe0538a-97ed-47d5-be9a-e62bbbea9704
# ╟─ee29077c-c01c-49a0-933d-3c378412db1a
# ╠═442d1df5-56c7-4e03-9106-30d47dee64c1
# ╠═6305a412-c7e7-4d50-bde2-8e3fd8e0698f
# ╠═a05d1f1e-2324-4463-bd76-6ebb58d2c19d
# ╟─aa59421d-0f33-4fef-8f19-5eb5df7a7ed6
# ╠═507aa557-9557-4243-8529-8395eaf55285
# ╠═a7b51118-60f4-4a1c-aebc-cabb6fc79e96
# ╠═a31d8936-acbd-49c1-aac2-1990b99fd0d4
# ╠═7dcf2bdd-8aa0-4936-bf87-96d7c96a123d
# ╟─eac13d24-8d4e-4252-81e8-57a2dfda8cb0
# ╠═367009b0-08a0-49dc-b397-36e12435a142
# ╠═cdfbf177-7688-453f-850c-c0c43297f527
# ╠═c6496447-32b8-49fa-aeda-7db72710a0e2
# ╟─f1c5a376-2d9a-4741-8127-8e16dc1bf3e4
# ╟─ebd23e1c-aa1e-4cbc-ae4a-fbcb7526847b
# ╠═66aba7c1-d7b0-424c-9314-3d8f553e715b
