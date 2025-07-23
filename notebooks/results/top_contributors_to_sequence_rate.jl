### A Pluto.jl notebook ###
# v0.20.13

using Markdown
using InteractiveUtils

# ╔═╡ f09b2a58-725d-4d2a-917a-1dcfe52d769c
begin
	using Revise
	using DrWatson
	quickactivate(@__DIR__, "ContinuousPotts")
end

# ╔═╡ ddaabbf1-7155-4e72-8f0d-f77332823595
begin
	using BioSequenceMappings
	using ContinuousPotts
	using Combinatorics
	using Clustering
	using DelimitedFiles
	using Distributions
	using LaTeXStrings
	using LinearAlgebra
	using Logging, LoggingExtras
	using MultivariateStats
	using PottsEvolver
	using PlutoUI
	using Random
	using StatsBase
	using StatsPlots
end

# ╔═╡ 09503d64-f65a-4b2c-a160-45313ef89906
include(joinpath(homedir(), ".julia/config/plot_defaults.jl"))

# ╔═╡ 2a0a3fa1-a3b9-452f-80aa-d0900e681ec6
PlutoUI.TableOfContents()

# ╔═╡ 9e6bb8e5-0d0d-45cd-9504-d718031626b4
Plots.default(; pubfig(18)...)

# ╔═╡ 25fb4fe5-9ad0-4cdb-b42d-103358be4be2
mm = Plots.PlotMeasures.mm

# ╔═╡ 8133f52b-6980-47c5-8d23-921c58315de9
md"""
# Setup
"""

# ╔═╡ 8b170ae5-7111-4024-af5e-6c700525378f
fam = "PF00072"

# ╔═╡ 54d00eb7-06f9-49ce-859e-275109e9d2e1
step_type = :glauber

# ╔═╡ 4af702e1-7439-4876-9ce2-ab64362d8352
potts = CP.load_model(; family=(fam, "potts"))

# ╔═╡ a266826b-3887-40d7-bcf2-12e1602f4e76
(; L, q) = size(potts)

# ╔═╡ 600619b9-3bd2-44ae-925b-368b68dbced2
profile = CP.load_model(; family=(fam, "profile"))

# ╔═╡ aa4f0c7f-a013-446e-b58e-a0c11e9ed6fb
natural = let
	fastafile = projectdir(CP.ref_families[fam]["alignment"])
	aln = BioSequenceMappings.read_fasta(fastafile)
	aln = BioSequenceMappings.subsample(aln, 1:10:size(aln, 2))
	# natural as vector of AASequence
	map(AASequence, aln)
end

# ╔═╡ cd2166c2-eb84-43f0-bf59-3abb6bfc41bb
Ri_mat_natural = let
	R = mapreduce(hcat, natural) do sequence
		CP.Ri_context(sequence, potts, step_type)
	end
	# Each col of R is a vector of length L, corresponding to one sequence
	# the average of the sum of those columns should be L
	# since the average rate of evolution accross natural sequences should be L 
	Z = mean(sum(R, dims=1))
	R .= R / Z * L
end;

# ╔═╡ 2860cfc7-ad40-4bf1-85e1-40d733d824ce
# does not depend on the sequence
Ri_natural_profile = let
	R = CP.Ri_context(natural[3], profile, step_type)
	R *= L/sum(R)
end

# ╔═╡ dd51b6f1-edd2-4cbe-8290-ccdd4d9ecfa7
md"""
# Results
"""

# ╔═╡ c4191d82-8b98-4aee-8946-f331730f3e92
covariance_mat = CP.compute_rate_covariance_matrix(natural, potts);

# ╔═╡ 70a2af10-57ff-47ba-9f6b-b0b449a84fd4
md"""
## Greedy variance contribution
"""

# ╔═╡ 62bcfc1a-9d20-4c6f-bb62-5b15f56302ad
site_ranking, var_score, var_score_null = CP.variance_contribution_scores(
	covariance_mat; repeats=50, method=:random
)

# ╔═╡ e98da4be-c424-44ec-8bc3-bbf60d223938
fraction_variance_explained = cumsum(var_score) / sum(var_score)

# ╔═╡ 891a5341-0c14-4bbb-8410-5d4b89409343
fraction_variance_explained_null = cumsum(var_score_null) / sum(var_score_null)

# ╔═╡ bb82ea69-4fd4-4ae3-9c98-92c467f1c617
let p = plot()
	scatter!(var_score, label="greedy")
	scatter!(var_score_null, label="null")
	# vline!([length(top_var_contributors)], label="")
	plot!(
		xlabel="rank",
		ylabel="contribution",
		title="Site contribution to sequence-level variance"
	)
end

# ╔═╡ 566d98fb-1587-40b1-8dd2-d52a07e0fe6d
let p = plot()
	scatter(fraction_variance_explained, label="greedy")
	scatter!(fraction_variance_explained_null, label="null")
	# hline!([0.5], label="", line=(:black))
	plot!(
		xlabel="rank",
		title="Cumulative fraction of sequence-level variance explained",
	)
end

# ╔═╡ ef7f3578-688a-4ae7-a4eb-22b45e43d854
md"""
## Heatmap by variance contribution
"""

# ╔═╡ f99ec537-c443-401d-b7f6-55e824158ac4
hm = let
	C = covariance_mat
	C = convert(Matrix{Union{Missing, Float64}}, C)
	# foreach(i -> C[i,i]=missing, 1:L)
	Cmax = maximum(skipmissing(C))
	heatmap(C, clim=(-Cmax, Cmax), color=:bluesreds)
	# vline!([44])
	plot!(
		title="Covariance matrix - Sequence order"
	)
end

# ╔═╡ 49fa57f8-7f0e-4728-b342-e82cf5b1cdfe
hm_perm = let
	C = covariance_mat[site_ranking, site_ranking]
	C = convert(Matrix{Union{Missing, Float64}}, C)
	# foreach(i -> C[i,i]=missing, 1:L)
	Cmax = maximum(skipmissing(C))
	heatmap(C, clim=(-Cmax, Cmax), color=:bluesreds)
	# vline!([44])
	plot!(
		title="Covariance matrix - Greedy ranking permutation"
	)
end

# ╔═╡ b6434fdd-bfc9-484d-a4b7-51bc831463bf
md"""
## Covariance between indiv. sites and sequence
"""

# ╔═╡ 009497fc-5286-40e3-82cb-4296ed7bc817
md"""
I look at the covariance between site-specific substitution rate $R_i(m)$ in sequence $m$ and the total substitution rate of this sequence 

$$R(m) = \sum_i R_i(m).$$ 

There is a strong covariance for positions $i$ that are ranked high. This means that the top positions tend to vary a lot in variable sequences and little in non-variable sequences. In other terms, if top positions have a bimodal $R_i(m)$, the right peak consists of highly variable sequences and the left peak of not very variable sequences. 
"""

# ╔═╡ 2f62d8f5-983c-497b-b4bb-02d253c955e8
Rsum_sequence = sum(Ri_mat_natural, dims=1) |> vec

# ╔═╡ 29daceab-a6eb-407b-b1ed-725a2133a33a
M = length(natural)

# ╔═╡ 6a1f5a08-de8b-4ef0-8d2b-6f422c49e6d0
covar_site_seq = map(1:L) do i
	Ri = Ri_mat_natural[i, :]
	dot(Ri .- mean(Ri), Rsum_sequence .- mean(Rsum_sequence)) / (M-1)
end

# ╔═╡ b06a0c44-ecfb-4bec-8493-fc03f3b2c82b
let p = plot()
	scatter!(covar_site_seq[site_ranking], label="")
	plot!(
		xlabel="rank",
		ylabel="covariance",
		title="Covariance between site/sequence substitution rates"
	)
end

# ╔═╡ d93cd785-3a6b-49dd-8368-8bf8108eb10e
md"""
## Separation into "chunks"
"""

# ╔═╡ c0869846-2c84-472c-91ea-52aee740203d
md"""
First question: do sites that contribute a lot to variance have a quicker substitution rate overall? Are there sites that evolve very fast but not very variably?  
"""

# ╔═╡ ba0b6f58-89db-4e7a-b0f4-f4e47f452f81
Ri_av = mean(Ri_mat_natural, dims=2) |> vec

# ╔═╡ d57bc21e-3d9a-4ab5-b501-ce3228dea5f6
Ri_var = var(Ri_mat_natural, dims=2) |> vec

# ╔═╡ 65df83a8-c716-4318-b6b6-f5200bd7efed
md"""
Let's define three chunks: the variable sites (top L/3), the intermediate (med L/3) and the least variable (last L/3). How is $\langle R_i \rangle$ in each chunk? 
"""

# ╔═╡ 0abb644b-ced2-4662-8b76-48491388e7d0
n_chunks = 3

# ╔═╡ f400146b-61c9-45cd-a2ea-fab3d8b53c2e
chunks = let
	chunk_size = Int(ceil(L/n_chunks))
	map(1:n_chunks) do n
		idx = filter(<=(L), (n-1)*chunk_size .+ (1:chunk_size))
		site_ranking[idx]
	end
	# alternative_chunks
end

# ╔═╡ 7388d844-1379-4219-b678-09140f6751b9
let
	p_av = plot() # scatter(Ri_av[site_ranking], label="")
	start = 0
	for (c, chunk) in enumerate(chunks)
		Lc = length(chunk)
		scatter!(start .+ (1:Lc), Ri_av[chunk], label=c)
		start += Lc
	end
	plot!(
		xlabel="",
		ylabel="<Ri>",
		title="Average substitution rate vs rank",
	)

	p_var = plot() # scatter(Ri_var[site_ranking], label="")
	start = 0
	for (c, chunk) in enumerate(chunks)
		Lc = length(chunk)
		scatter!(start .+ (1:Lc), Ri_var[chunk], label=c)
		start += Lc
	end
	plot!(
		xlabel="rank",
		ylabel="Var(Ri)",
		title="Variance of substitution rate vs rank",
	)

	plot(p_av, p_var, layout=grid(2, 1), size=(1200, 1200))
end

# ╔═╡ a67428b1-8c97-482b-8633-8681da575a6f
function _R_av_chunks(Rvals, boundaries)
	L = length(Rvals)
	b = vcat(1, boundaries, length(Rvals))
	mR = mean(Rvals)
	min_size = L/n_chunks - 10
	max_size = L/n_chunks + 10
	
	return mean(2:length(b)) do i
		low = b[i-1]
		high = b[i] - 1
		mR_chunk = if (min_size <= high - low <= max_size) 
			mean(Rvals[low:high])
		else
			Inf
		end
		(mR_chunk - mR)^2
	end
end

# ╔═╡ 4f892563-bdfb-42bd-a6e4-c84be7c9f93b
alternative_chunks = let
	Rvals = Ri_av[site_ranking]
	boundaries = collect(combinations(2:(L-1), n_chunks-1))
	val, idx = findmin(boundaries) do b
		_R_av_chunks(Rvals, b)
	end
	boundaries = vcat(1, boundaries[idx], L)
	@info val boundaries
	map(1:n_chunks) do i
		site_ranking[boundaries[i]:boundaries[i+1]]
	end
end

# ╔═╡ d067ef8d-0047-43ec-b02d-860035c65283
p_var_v_mean_chunks = let p = plot()
	for (c, chunk) in enumerate(chunks)
		scatter!(
			Ri_av[chunk], Ri_var[chunk];
			color=c, label="Chunk $c"
		)
		x = mean(Ri_av[chunk])
		y = mean(Ri_var[chunk])
		scatter!([x], [y], label="", color=c, marker=(:star, 24))
	end
	plot!(
		xlabel="<Ri>", 
		ylabel="Var(Ri)",
		yticks=0:.25:1,
		legend=:topright,
		legendfontsize=18,
	)
end;

# ╔═╡ b2211014-b7dc-4646-959b-be1b790f4319
histograms_Rav_chunk = let plts = []
	bins = range(extrema(Ri_av)..., length=10)
	for (c, chunk) in enumerate(chunks)
		p = histogram(Ri_av[chunk]; color=c, label="Chunk $c", bins, )
		vline!([mean(Ri_av[chunk])], label="", line=(:black, :dash))
		
		plot!(yticks=0:5:50, legend=:topright)
		c == length(chunks) && plot!(xlabel="<Ri>")
		push!(plts, p)
	end
	plot(
		plts...; 
		layout=grid(n_chunks, 1),
		legend=false,
	)
end;

# ╔═╡ d4f87682-5eeb-4c31-96b6-0e5e92ff60a0
histograms_Rvar_chunk = let plts = []
	bins = range(extrema(Ri_var)..., length=10)
	for (c, chunk) in enumerate(chunks)
		p = histogram(Ri_var[chunk]; color=c, label="Chunk $c", bins)
		vline!([mean(Ri_var[chunk])]; line=(:black, :dash), label="")
		
		plot!(yticks=0:5:50, legend=:topright)
		c == length(chunks) && plot!(xlabel="Var(Ri)")
		push!(plts, p)
	end
	plot(
		plts...; 
		layout=grid(n_chunks, 1),
		legend=false,
	)
end;

# ╔═╡ d872401f-0932-4704-9ddb-ea254be81581
densities_Rseq_chunks = let p = plot()
	bw = .05
	for (c, chunk) in enumerate(chunks)
		R_seq_chunk = vec(sum(Ri_mat_natural[chunk, :], dims=1)) / length(chunk)
		density!(R_seq_chunk; color=c, label="Chunk $c", bandwidth=bw)
		vline!([mean(R_seq_chunk)], line=(:dash), color=c, label="")
	end
	p
end

# ╔═╡ 5c836e15-ff79-4a84-8e55-b3905a83bd78
histograms_Rseq_chunks = let plts = []
	bins = range(extrema(Ri_mat_natural)..., length=25)
	for (c, chunk) in enumerate(chunks)
		# for each sequence, average value of Ri for i in chunk
		R_seq_chunk = vec(mean(Ri_mat_natural[chunk, :], dims=1))
		# 
		z = round(std(R_seq_chunk)/mean(R_seq_chunk); sigdigits=2)
		p = histogram(
			R_seq_chunk; 
			color=c, label="Chunk $c - σ/μ=$z", bins, normalize=:probability,
		)
		vline!([mean(R_seq_chunk)], line=(:black, :dash), label="")
		push!(plts, p)
	end
	plts
end

# ╔═╡ 34b10945-f44e-49dc-a2f7-8ae0ff113aed
plot(
	histograms_Rseq_chunks...; 
	layout=grid(3,1), top_margin=0mm, 
)

# ╔═╡ 23c395b4-a6ce-4bce-abc1-71770a04181c
let p = plot()
	layout = @layout [a{.33h}; b{.5w} c{.5w}]
	
	plot!(
		p_var_v_mean_chunks, histograms_Rav_chunk, histograms_Rvar_chunk;
		layout, size=(1200, 1200), margin=2mm, left_margin=10mm
	)
end

# ╔═╡ 8cfcabfd-1fcb-4875-b472-e51e79ac4c73
md"""
The contribution to variance is very weakly correlated to overall substitution rate. In other words, there are sites that evolve very fast in all backgrounds, others that are slow in all backgrounds, and finally others that are fast in some and slow in others. 
"""

# ╔═╡ 74bbe5b2-3e7f-4ecf-b320-2c7612fc34a7


# ╔═╡ 309ac592-503d-4165-aa91-bbca4dab2cf6
md"""
## Dependence on the step-type
"""

# ╔═╡ 4f6a5e42-dab9-4eb6-96c3-1f44310d2dc1
other_step_type = :metropolis

# ╔═╡ 1de18ff3-d2ed-4cea-af79-f106e7556cec
site_ranking_alt, var_score_alt, _ = CP.variance_contribution_scores(
	natural, potts; step_type=other_step_type, 
)

# ╔═╡ de3ea5c6-e25f-4dae-8828-0fb3dbfea6e5
let p = plot()
	X, Y = sortperm(site_ranking), sortperm(site_ranking_alt)
	sp = round(corspearman(X, Y); sigdigits=3)
	
	scatter(X, Y, label="Corr. Spearman: $sp")
	plot!([0, L], [0, L], line=(:black, :dash), label="")
	plot!(
		xlabel="Rank - $(step_type)",
		ylabel="Rank = $(other_step_type)",
	)
end

# ╔═╡ 1517d7eb-d450-4dde-9fb3-92f32e9b105e
md"""
## Misc
"""

# ╔═╡ 04a70a6a-fb50-4755-bc74-55178325b75d
Ri_mat_natural

# ╔═╡ 6ba13ee7-aff8-4504-af85-40f767974f35
scatter(
	Ri_mat_natural[36, :], Ri_mat_natural[95, :]; marker=(stroke(0)), alpha=.1
)

# ╔═╡ 541e9d78-0cae-49e1-83a2-d540968163cb
covariance_mat[36, 95]

# ╔═╡ a32b4830-3a44-4194-8635-2434c4d303c7
Ri_var[95]

# ╔═╡ dce44cb2-b995-4ae6-bbbb-f12d1d4de9a9
CP.anneal(covariance_mat)

# ╔═╡ 3a338bef-7048-4242-a9c0-599890e5421c
top_var_contributors = let
	method = :max_delta_contributed
	if method == :half
		imax = findfirst(>(0.5), fraction_variance_explained)
		site_ranking[1:imax]
	elseif method == :custom
		site_ranking[1:16]
	elseif method == :max_delta_contributed
		imax = argmax(var_score - var_score_null)
		site_ranking[1:imax]
	end
end

# ╔═╡ f2056cc0-06ab-4458-a101-11990961a6ad
n_top = length(top_var_contributors)

# ╔═╡ 653d1664-c9e9-4087-9ac5-859f74f41e6b
md"""
$(n_top) sites selected as top contributors. 
This means that a fraction $(round(n_top/L, sigdigits=3)) of sites explain a fraction $(fraction_variance_explained[n_top]) of the variance in rates accross sequences
"""

# ╔═╡ 7ebf876d-4f81-4ace-a1f6-d7aa9fea4437
pdb_mapping = let
	if fam == "PF00595"
		mapping = readdlm(
			joinpath(homedir(), "Bureau/pdb_quick/PF00595/PF00595.1iu0.mapping")
		)
		Dict(i => j for (i, j) in zip(mapping[:, 1], mapping[:, 2]))
	end
end

# ╔═╡ 19316c5d-7f2a-4fb4-96d5-6b0706ec05ee
kmeans_clusters = let 
	features = mapreduce(i -> [Ri_av[i], Ri_var[i]], hcat, 1:L)
	kmeans(features, 3)
end

# ╔═╡ 5383b4ed-03d4-4ff8-aada-4f7c9c9334c0
let p = plot()
	for c in 1:3
		idx = findall(==(c), kmeans_clusters.assignments)
		scatter!(
			Ri_av[idx], Ri_var[idx], label="" 
		)
	end
	plot!(
		xlabel="<Ri>", 
		ylabel="Var(Ri)",
		yticks=0:.25:1,
		legend=:topright,
		legendfontsize=18,
	)
end

# ╔═╡ Cell order:
# ╠═f09b2a58-725d-4d2a-917a-1dcfe52d769c
# ╠═ddaabbf1-7155-4e72-8f0d-f77332823595
# ╠═2a0a3fa1-a3b9-452f-80aa-d0900e681ec6
# ╠═09503d64-f65a-4b2c-a160-45313ef89906
# ╠═9e6bb8e5-0d0d-45cd-9504-d718031626b4
# ╠═25fb4fe5-9ad0-4cdb-b42d-103358be4be2
# ╟─8133f52b-6980-47c5-8d23-921c58315de9
# ╠═8b170ae5-7111-4024-af5e-6c700525378f
# ╠═54d00eb7-06f9-49ce-859e-275109e9d2e1
# ╠═a266826b-3887-40d7-bcf2-12e1602f4e76
# ╠═4af702e1-7439-4876-9ce2-ab64362d8352
# ╠═600619b9-3bd2-44ae-925b-368b68dbced2
# ╠═aa4f0c7f-a013-446e-b58e-a0c11e9ed6fb
# ╠═cd2166c2-eb84-43f0-bf59-3abb6bfc41bb
# ╠═2860cfc7-ad40-4bf1-85e1-40d733d824ce
# ╟─dd51b6f1-edd2-4cbe-8290-ccdd4d9ecfa7
# ╠═c4191d82-8b98-4aee-8946-f331730f3e92
# ╟─70a2af10-57ff-47ba-9f6b-b0b449a84fd4
# ╠═62bcfc1a-9d20-4c6f-bb62-5b15f56302ad
# ╠═e98da4be-c424-44ec-8bc3-bbf60d223938
# ╠═891a5341-0c14-4bbb-8410-5d4b89409343
# ╟─bb82ea69-4fd4-4ae3-9c98-92c467f1c617
# ╟─566d98fb-1587-40b1-8dd2-d52a07e0fe6d
# ╟─ef7f3578-688a-4ae7-a4eb-22b45e43d854
# ╠═f99ec537-c443-401d-b7f6-55e824158ac4
# ╠═49fa57f8-7f0e-4728-b342-e82cf5b1cdfe
# ╟─b6434fdd-bfc9-484d-a4b7-51bc831463bf
# ╟─009497fc-5286-40e3-82cb-4296ed7bc817
# ╠═2f62d8f5-983c-497b-b4bb-02d253c955e8
# ╠═29daceab-a6eb-407b-b1ed-725a2133a33a
# ╠═6a1f5a08-de8b-4ef0-8d2b-6f422c49e6d0
# ╟─b06a0c44-ecfb-4bec-8493-fc03f3b2c82b
# ╟─d93cd785-3a6b-49dd-8368-8bf8108eb10e
# ╟─c0869846-2c84-472c-91ea-52aee740203d
# ╠═ba0b6f58-89db-4e7a-b0f4-f4e47f452f81
# ╠═d57bc21e-3d9a-4ab5-b501-ce3228dea5f6
# ╟─7388d844-1379-4219-b678-09140f6751b9
# ╟─65df83a8-c716-4318-b6b6-f5200bd7efed
# ╠═0abb644b-ced2-4662-8b76-48491388e7d0
# ╠═f400146b-61c9-45cd-a2ea-fab3d8b53c2e
# ╠═4f892563-bdfb-42bd-a6e4-c84be7c9f93b
# ╠═a67428b1-8c97-482b-8633-8681da575a6f
# ╠═d067ef8d-0047-43ec-b02d-860035c65283
# ╠═b2211014-b7dc-4646-959b-be1b790f4319
# ╠═d4f87682-5eeb-4c31-96b6-0e5e92ff60a0
# ╠═d872401f-0932-4704-9ddb-ea254be81581
# ╠═5c836e15-ff79-4a84-8e55-b3905a83bd78
# ╠═34b10945-f44e-49dc-a2f7-8ae0ff113aed
# ╠═23c395b4-a6ce-4bce-abc1-71770a04181c
# ╟─8cfcabfd-1fcb-4875-b472-e51e79ac4c73
# ╠═74bbe5b2-3e7f-4ecf-b320-2c7612fc34a7
# ╟─309ac592-503d-4165-aa91-bbca4dab2cf6
# ╠═4f6a5e42-dab9-4eb6-96c3-1f44310d2dc1
# ╠═1de18ff3-d2ed-4cea-af79-f106e7556cec
# ╠═de3ea5c6-e25f-4dae-8828-0fb3dbfea6e5
# ╟─1517d7eb-d450-4dde-9fb3-92f32e9b105e
# ╠═04a70a6a-fb50-4755-bc74-55178325b75d
# ╠═6ba13ee7-aff8-4504-af85-40f767974f35
# ╠═541e9d78-0cae-49e1-83a2-d540968163cb
# ╠═a32b4830-3a44-4194-8635-2434c4d303c7
# ╠═dce44cb2-b995-4ae6-bbbb-f12d1d4de9a9
# ╠═3a338bef-7048-4242-a9c0-599890e5421c
# ╠═f2056cc0-06ab-4458-a101-11990961a6ad
# ╟─653d1664-c9e9-4087-9ac5-859f74f41e6b
# ╠═7ebf876d-4f81-4ace-a1f6-d7aa9fea4437
# ╠═19316c5d-7f2a-4fb4-96d5-6b0706ec05ee
# ╠═5383b4ed-03d4-4ff8-aada-4f7c9c9334c0
