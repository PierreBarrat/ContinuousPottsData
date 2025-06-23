### A Pluto.jl notebook ###
# v0.20.9

using Markdown
using InteractiveUtils

# ╔═╡ 1e7a44c9-f3aa-41fe-a353-97e84bc8f309
begin
	using Revise
	using DrWatson
	quickactivate(@__DIR__, "ContinuousPotts")
end

# ╔═╡ d012b87d-ae1c-4564-b86e-e6d1babf973f
begin
	using BioSequenceMappings
	using ContinuousPotts
	using DelimitedFiles
	using Distributions
	using LinearAlgebra
	using Logging, LoggingExtras
	using MultivariateStats
	using PottsEvolver
	using PlutoUI
	using Random
	using StatsBase
	using StatsPlots
end

# ╔═╡ c89bbe7e-1979-464a-b1d8-bb4c350930a1
include(joinpath(homedir(), ".julia/config/plot_defaults.jl"))

# ╔═╡ 3de98b39-ac36-4476-8615-35259c8799a2
PlutoUI.TableOfContents()

# ╔═╡ 59317950-4f20-40b4-8d83-93e18419cfa9
Plots.default(; pubfig(18)...)

# ╔═╡ 5923ee8e-449e-44e7-832d-c9b652bc9d11
# mm = Plots.PlotMeasures.mm

# ╔═╡ 1dfcd429-9729-4da8-9013-26586e03a7e2
md"""
# Setup
"""

# ╔═╡ ba0e48ec-78f3-4326-8311-d397ecd2582a
fam = "PF00072"

# ╔═╡ 7c27c8ae-1fd7-4844-9aa1-54933131ef47
step_type = :glauber

# ╔═╡ 4695098e-9351-4af8-9ebb-53792c9cdb89
potts = CP.load_model(; family=(fam, "potts"))

# ╔═╡ 1c7ba2e3-bfd4-40ce-8ca1-53eb88a3798e
(; L, q) = size(potts)

# ╔═╡ cd29d359-ca00-449d-9ad4-12a1b664ab89
profile = CP.load_model(; family=(fam, "profile"))

# ╔═╡ e8eea5f0-54eb-4820-926e-e9812c3d84d8
natural = let
	fastafile = projectdir(CP.ref_families[fam]["alignment"])
	aln = BioSequenceMappings.read_fasta(fastafile)
	aln = BioSequenceMappings.subsample(aln, 1:10:size(aln, 2))
	# natural as vector of AASequence
	map(AASequence, aln)
end

# ╔═╡ 7d940f76-8447-43f0-aa71-38ba5807cd23
Ri_mat_natural = mapreduce(hcat, natural) do sequence
	CP.Ri_context(sequence, potts, step_type)
end;

# ╔═╡ 66fcea2a-2fff-4fba-afcb-0644e3c9d0ed
# does not depend on the sequence
Ri_natural_profile = CP.Ri_context(natural[1], profile, step_type)

# ╔═╡ 51bf708a-4c1b-4489-83c3-5cf98e9f5554
md"""
# Results
"""

# ╔═╡ 49b49f58-a429-4c27-9137-fb574595bddf
covariance_mat = let
	M = size(Ri_mat_natural, 2)
	R = Ri_mat_natural .- mean(Ri_mat_natural, dims=2)
	R * R'/(M-1) 
end;

# ╔═╡ 93717960-578b-47d9-b829-7502edca85e7
let
	p = randperm(L)
	Cbuffer = similar(covariance_mat)
	@time S1 = sum(k -> CP.permutation_score(p, k, covariance_mat; Cbuffer), 1:L)
	@time S2 = CP.permutation_score(p, covariance_mat; Cbuffer)
	@info S1 S2
end

# ╔═╡ 342e9496-b021-46dc-be81-eb4285787d4b
p = randperm(L)

# ╔═╡ 03ea8568-4a5b-4910-a85f-0e49279ddbb5
let
	p = randperm(L)
	C = copy(covariance_mat)
	
	C_perm = copy(C[p,p])

	# i = rand(1:(L-1))
	i = 4
	j = rand((i+1):L)
	p_new = copy(p)
	p_new[i] = p[j]
	p_new[j] = p[i]

	# p_new = copy(p)
	p_new[i], p_new[j] = p[j], p[i]
	@info ΔE_1 = CP.permutation_score(p_new, C) - CP.permutation_score(p, C)
	ΔE_2 = CP.Δ_permutation_score(i, j, p, C_perm)
end

# ╔═╡ a935cf26-45b4-4b56-ac8e-e08bdf8044f1
greedy_conf, greedy_contributions = CP.greedy_contribution(covariance_mat)

# ╔═╡ 5041ea55-2f52-47a9-81df-2387a143df32
greedy_score = sum(cumsum(greedy_contributions)) / sum(covariance_mat)

# ╔═╡ eb42d61b-9dfe-4fc3-9944-7632227b2f0c
configurations, state = let
	state = CP.SAState(
		Tmax=500, Tmin=1e-3, schedule_length=10000, steps_per_T=1000,
	)
	CP.anneal(covariance_mat, state)
end

# ╔═╡ a555f4b5-3723-42e7-a3f6-a76e9c63710a
configurations[end]

# ╔═╡ 410ee96b-d859-4283-a6a8-d6acc0cd92e1
scatter(configurations[8000], greedy_conf)

# ╔═╡ 787182f6-b9a2-48e9-b18f-0a142f0f5cd3
state.score[end] / sum(covariance_mat)

# ╔═╡ 90098b88-51d4-4255-b3a1-efcfa84c6838
let p = plot()
	scatter!(state.score/sum(covariance_mat))
	hline!([greedy_score], line=(:black, :dash), label="")
end

# ╔═╡ d5a3e3a7-f3a5-4fb9-80c5-ab334d470e96
let p = plot()
	scatter!(state.acceptance_rate)
	plot!(
		ylim=(1e-10, :auto),
		yscale=:log10,
	)
end

# ╔═╡ ccd4a798-6047-4455-aa4a-963964aeff94
let
	conf = randperm(L)
	C = copy(covariance_mat[1:L, 1:L])
	C_perm = copy(C[conf, conf])
	# @info C_perm
	β = 0.1
	s1 = CP.permutation_score(conf, C)

	conf2 = copy(conf)
	accepted, ds, i, j = CP.metro_step!(conf2, C_perm, β)
	@info accepted ds i j
	# @info C_perm

	s2 = CP.permutation_score(conf2, C)
	@info "" s1 s2
	@info "s2-s1=$(s2-s1) -- Δs=$(ds)"
end

# ╔═╡ 538daf47-8f28-47f7-ad84-bb256aa2857d


# ╔═╡ Cell order:
# ╠═1e7a44c9-f3aa-41fe-a353-97e84bc8f309
# ╠═d012b87d-ae1c-4564-b86e-e6d1babf973f
# ╠═3de98b39-ac36-4476-8615-35259c8799a2
# ╠═c89bbe7e-1979-464a-b1d8-bb4c350930a1
# ╠═59317950-4f20-40b4-8d83-93e18419cfa9
# ╠═5923ee8e-449e-44e7-832d-c9b652bc9d11
# ╠═1dfcd429-9729-4da8-9013-26586e03a7e2
# ╠═ba0e48ec-78f3-4326-8311-d397ecd2582a
# ╠═7c27c8ae-1fd7-4844-9aa1-54933131ef47
# ╠═1c7ba2e3-bfd4-40ce-8ca1-53eb88a3798e
# ╠═4695098e-9351-4af8-9ebb-53792c9cdb89
# ╠═cd29d359-ca00-449d-9ad4-12a1b664ab89
# ╠═e8eea5f0-54eb-4820-926e-e9812c3d84d8
# ╠═7d940f76-8447-43f0-aa71-38ba5807cd23
# ╠═66fcea2a-2fff-4fba-afcb-0644e3c9d0ed
# ╟─51bf708a-4c1b-4489-83c3-5cf98e9f5554
# ╠═49b49f58-a429-4c27-9137-fb574595bddf
# ╠═93717960-578b-47d9-b829-7502edca85e7
# ╠═342e9496-b021-46dc-be81-eb4285787d4b
# ╠═03ea8568-4a5b-4910-a85f-0e49279ddbb5
# ╠═a935cf26-45b4-4b56-ac8e-e08bdf8044f1
# ╠═5041ea55-2f52-47a9-81df-2387a143df32
# ╠═a555f4b5-3723-42e7-a3f6-a76e9c63710a
# ╠═410ee96b-d859-4283-a6a8-d6acc0cd92e1
# ╠═eb42d61b-9dfe-4fc3-9944-7632227b2f0c
# ╠═787182f6-b9a2-48e9-b18f-0a142f0f5cd3
# ╠═90098b88-51d4-4255-b3a1-efcfa84c6838
# ╠═d5a3e3a7-f3a5-4fb9-80c5-ab334d470e96
# ╠═ccd4a798-6047-4455-aa4a-963964aeff94
# ╠═538daf47-8f28-47f7-ad84-bb256aa2857d
