### A Pluto.jl notebook ###
# v0.20.9

using Markdown
using InteractiveUtils

# ╔═╡ 64c04c8c-8954-4b91-949b-fe8248b2a91f
begin
	using Revise
	using DrWatson
	quickactivate(@__DIR__, "ContinuousPotts")
end

# ╔═╡ ead9c5fa-0a0e-4718-8bba-b126540aaefb
begin
	using BioSequenceMappings
	using Clustering
	using ContinuousPotts
	using DataFrames
	using DataFramesMeta
	using Distributions
	using GaussianMixtures
	using LinearAlgebra
	using Logging, LoggingExtras
	using MultivariateStats
	using Optimization
	using OptimizationOptimJL
	using PottsEvolver
	using PlutoUI
	using Random
	using SpecialFunctions
	using StatsBase
	using StatsPlots
	using Zygote
end

# ╔═╡ a089ce1c-b7d0-4609-a0c4-28b13122740d
include(joinpath(homedir(), ".julia/config/plot_defaults.jl"))

# ╔═╡ 90a46e9a-e6c7-4b0f-8d00-4a5ae1767d88
PlutoUI.TableOfContents()

# ╔═╡ 1a66c015-c748-4453-9992-d17398d1a4ec
Plots.default(; pubfig(18)...)

# ╔═╡ 03e4d971-8999-4efa-a142-fcd143e636df
mm = Plots.PlotMeasures.mm

# ╔═╡ 0e70b8f4-5cf5-4d06-bf27-5f9003ae825f
md"""
# Setup
"""

# ╔═╡ 0324d839-002e-46f9-ad98-fe6056b91fc9
fam = "PF00072"

# ╔═╡ b6c012f5-770b-4720-b556-c91f71a9e61a
step_type = :glauber

# ╔═╡ cc81dd20-3749-4ff9-87ab-2b5e5dd4c0a9
n_sectors = 5

# ╔═╡ f8395644-0848-4330-86e7-47b22412d436
potts = CP.load_model(; family=(fam, "potts"))

# ╔═╡ 69948201-9730-4e4b-8f6d-fa8a40390133
(; L, q) = size(potts)

# ╔═╡ 207ee12f-8799-40c2-9e15-73a0447b74dd
profile = CP.load_model(; family=(fam, "profile"))

# ╔═╡ 18fc4036-fd61-47d0-86d4-968e68234fe1
natural, natural_shuffled = let
	fastafile = projectdir(CP.ref_families[fam]["alignment"])
	aln = BioSequenceMappings.read_fasta(fastafile)
	aln = BioSequenceMappings.subsample(aln, 1:100:size(aln, 2))
	# natural as vector of AASequence
	natural = map(AASequence, aln)
	# shuffle cols 
	foreach(shuffle!, eachcol(aln.data))
	natural_shuffled = map(AASequence, aln)

	natural, natural_shuffled
end

# ╔═╡ 5d770d09-1c1c-49ca-885c-a779497a240d
Ri_mat_natural = mapreduce(hcat, natural) do sequence
	CP.Ri_context(sequence, potts, step_type)
end;

# ╔═╡ 625b6061-3b7c-4a34-8ccc-d918d04a2412
size(Ri_mat_natural)

# ╔═╡ ff8348e9-7ff5-40de-91d5-5c4dc15fa712
# does not depend on the sequence
Ri_natural_profile = CP.Ri_context(natural[1], profile, step_type)

# ╔═╡ 40f224f0-8624-45dc-8fe0-90313a76b3cc
size(Ri_mat_natural)

# ╔═╡ a238fa15-b730-4975-8f94-95be8f500864
md"""
# Results
"""

# ╔═╡ cb66e0f9-a20b-4876-a9c8-ba39c5ea3cef
site_rate_variance = vec(var(Ri_mat_natural, dims=2))

# ╔═╡ 756b2667-d4b3-4931-8580-0d1a36a36ad6
variable_sites = filter(1:L) do i 
	site_rate_variance[i] > mean(site_rate_variance)
end

# ╔═╡ 65bbb761-2673-4945-8ad8-52334be303c9
function connected_correlations(Rmat)
	# computing the connected correlations between rate profiles
	M = size(Rmat, 1)
	μ = mean(Rmat, dims=1)
	C = Matrix{Float64}(Rmat'*Rmat/M - μ'*μ)
end

# ╔═╡ d752fcff-4e60-45c5-a1c9-93a3af47f5f2
function l2_distance(Rmat)
	L = zeros(Float64, size(Rmat, 2), size(Rmat, 2))
	M = size(Rmat, 2)
	for m in 1:M, n in (m):M
		L[m, n] = L2dist(Rmat[:, m], Rmat[:, n])
		L[n, m] = L[m, n]
	end
	return L
end

# ╔═╡ 37c7af28-42cb-45f8-b9c3-1ce9e2bf3163
function cluster_sequences_affinity(
	Rmat, sites=1:size(Rmat,1); kwargs...
)
	# D = -connected_correlations(Rmat[sites, :])
	D = l2_distance(Rmat[sites, :])
	C = hclust(D; kwargs...)
	# return map(k -> findall(==(k), aff.assignments), 1:length(aff.counts))
end

# ╔═╡ 30636de0-d0a9-483d-87f1-f2956eeb95ca
function cluster_sequences(
	Rmat, sites=1:size(Rmat, 1); n_clusters=2, method=:kmeans, kwargs...
)
	C = if method == :medoid
		D = l2_distance(Rmat[sites, :])
		C = kmedoids(D, n_clusters)
	elseif method == :kmeans
		kmeans(Rmat[sites, :], n_clusters)
	end
	return map(k -> findall(==(k), C.assignments), 1:n_clusters)
end

# ╔═╡ 0a12cbdd-0f64-489a-9b1a-df0297d8da14
function get_null_clusters(Rmat, cluster_sizes)
	mR = vec(mean(Ri_mat_natural, dims=1))
	seq_perm = sortperm(mR) # sort sequences by intrinsic evolvability
	clusters = []
	idx = 1
	for K in cluster_sizes
		push!(clusters, seq_perm[idx:(idx+K-1)])
		idx += K
	end
	return clusters
end

# ╔═╡ 59c7d0f5-7b6a-4362-adb1-3b63a62623e2
aff_clusters = let
	H = cluster_sequences_affinity(
		Ri_mat_natural, variable_sites; linkage=:complete
	)
	k = 2
	assignments = cutree(H; k)
	map(n -> findall(==(n), assignments), 1:k)
end

# ╔═╡ 2e9014a3-2fd4-4374-8e4c-8b92cf12bbba
clusters = cluster_sequences(
	Ri_mat_natural, [85, 95, 90, 96]; 
	method=:kmeans, n_clusters=2
)

# ╔═╡ 20c05c16-d21c-48dd-bd6c-2421ca5da59f
null_clusters = get_null_clusters(Ri_mat_natural, map(length, clusters))

# ╔═╡ 3989501f-8ec8-4802-83b3-46068291004f
let p = plot()
	i = 70
	bins=0:.5:8
	# p = histogram(Ri_mat_natural[i, :], bins=0:.5:8, normalize=:pdf, label="")
	for cluster in clusters
		histogram!(
			Ri_mat_natural[i, cluster];
			bins, normalize=:pdf, label="", alpha=.5,
		)
	end
	p
end

# ╔═╡ 6a4bba63-9f71-42cc-940f-f31bdfa638d8
sortperm(site_rate_variance; rev=true)

# ╔═╡ b849cb8d-5cb4-441b-807a-415625e6f027


# ╔═╡ b541e9a7-1f4b-43cb-b7a5-65c10eeb6062
function av_variance_in_clusters(Rmat, clusters)
	mean(c -> vec(var(Rmat[:, c], dims=2)), clusters)
end

# ╔═╡ 44ee110d-1214-4cff-b2f4-743c524c9c74
let p = plot()
	var_in_cluster = av_variance_in_clusters(Ri_mat_natural, clusters)
	scatter(site_rate_variance, var_in_cluster)
	i = [85, 90, 95]
	scatter!(site_rate_variance[i], var_in_cluster[i])
	plot!([0, 5], [0,5], label="", line=(:black, :dash))
	plot!([0, 5], [0, 2.5], label="", line=(:black, :dash))
end

# ╔═╡ 0e6330a4-8192-4afd-85af-43f273bcc0e5
let p = plot()
	var_in_cluster_null = av_variance_in_clusters(Ri_mat_natural, null_clusters)
	var_in_cluster = av_variance_in_clusters(Ri_mat_natural, clusters)
	X = site_rate_variance
	Y = var_in_cluster ./ site_rate_variance
	scatter(
		X, Y; label="",
	)
	i = [70]
	scatter!(X[i], Y[i])
end

# ╔═╡ f82f90c6-ebc9-43a6-a996-4a9d3df24ff6
site_rate_variance

# ╔═╡ 9046ad9f-bbdd-4c5a-90de-ce1facbc4e08
md"""
## R histogram 
"""

# ╔═╡ 279684f7-84ab-4c0d-a50c-98b3590134e6
var(Ri_mat_natural[24, :])

# ╔═╡ d862c6f5-31f5-47b8-92cf-df30a83417b4
var(Ri_mat_natural[24, clusters[2]])

# ╔═╡ ffa875dd-d9fd-43a8-885a-35fd7d7b1555
md"""
## PCA clustering
"""

# ╔═╡ d244b39a-1638-4590-a94f-7a0e19aada35
pca = fit(PCA, Ri_mat_natural, maxoutdim=1);

# ╔═╡ a894a1b6-ab1c-444e-95f7-a8d308536d22
predict(pca, Ri_mat_natural) # projection of each sequence onto PC1

# ╔═╡ e233ac2d-b261-4cbb-ad84-ca695a035c3c
let 
	projmat = vec(projection(pca))
	top_contributors = sortperm(projmat, by=abs, rev=true)
end

# ╔═╡ 16f639aa-8d41-48e9-a7d6-f34ae37622f0
md"""
## Misc
"""

# ╔═╡ 3583baa1-9a62-4e08-a197-394edf3cb661
M = size(Ri_mat_natural, 2)

# ╔═╡ 63e9e0dd-7204-4ddc-913f-dbf0b1a025cc
let
	PC1 = [predict(pca, Ri_mat_natural[:, m])[1] for m in 1:M]
	histogram(PC1)
end

# ╔═╡ 6248d1a2-5d08-461a-9257-15a68c67668d
let
	# top_sites = sortperm(site_rate_variance, rev=true)[1:5]
	# top_sites = [85, 90, 95, 52]
	top_sites = [95, 85, 87, 90, 96]
	@info top_sites
	Rseq = [mean(Ri_mat_natural[top_sites, m]) for m in 1:M]
	bins=0:.5:8
	histogram(Rseq; bins)
end

# ╔═╡ Cell order:
# ╠═64c04c8c-8954-4b91-949b-fe8248b2a91f
# ╠═ead9c5fa-0a0e-4718-8bba-b126540aaefb
# ╠═90a46e9a-e6c7-4b0f-8d00-4a5ae1767d88
# ╠═a089ce1c-b7d0-4609-a0c4-28b13122740d
# ╠═1a66c015-c748-4453-9992-d17398d1a4ec
# ╠═03e4d971-8999-4efa-a142-fcd143e636df
# ╠═0e70b8f4-5cf5-4d06-bf27-5f9003ae825f
# ╠═0324d839-002e-46f9-ad98-fe6056b91fc9
# ╠═b6c012f5-770b-4720-b556-c91f71a9e61a
# ╠═cc81dd20-3749-4ff9-87ab-2b5e5dd4c0a9
# ╠═69948201-9730-4e4b-8f6d-fa8a40390133
# ╠═f8395644-0848-4330-86e7-47b22412d436
# ╠═207ee12f-8799-40c2-9e15-73a0447b74dd
# ╠═18fc4036-fd61-47d0-86d4-968e68234fe1
# ╠═625b6061-3b7c-4a34-8ccc-d918d04a2412
# ╠═5d770d09-1c1c-49ca-885c-a779497a240d
# ╠═ff8348e9-7ff5-40de-91d5-5c4dc15fa712
# ╠═40f224f0-8624-45dc-8fe0-90313a76b3cc
# ╟─a238fa15-b730-4975-8f94-95be8f500864
# ╠═cb66e0f9-a20b-4876-a9c8-ba39c5ea3cef
# ╠═756b2667-d4b3-4931-8580-0d1a36a36ad6
# ╠═65bbb761-2673-4945-8ad8-52334be303c9
# ╠═d752fcff-4e60-45c5-a1c9-93a3af47f5f2
# ╠═37c7af28-42cb-45f8-b9c3-1ce9e2bf3163
# ╠═30636de0-d0a9-483d-87f1-f2956eeb95ca
# ╠═0a12cbdd-0f64-489a-9b1a-df0297d8da14
# ╠═20c05c16-d21c-48dd-bd6c-2421ca5da59f
# ╠═59c7d0f5-7b6a-4362-adb1-3b63a62623e2
# ╠═2e9014a3-2fd4-4374-8e4c-8b92cf12bbba
# ╠═3989501f-8ec8-4802-83b3-46068291004f
# ╠═6a4bba63-9f71-42cc-940f-f31bdfa638d8
# ╠═b849cb8d-5cb4-441b-807a-415625e6f027
# ╠═b541e9a7-1f4b-43cb-b7a5-65c10eeb6062
# ╠═44ee110d-1214-4cff-b2f4-743c524c9c74
# ╠═0e6330a4-8192-4afd-85af-43f273bcc0e5
# ╠═f82f90c6-ebc9-43a6-a996-4a9d3df24ff6
# ╟─9046ad9f-bbdd-4c5a-90de-ce1facbc4e08
# ╠═279684f7-84ab-4c0d-a50c-98b3590134e6
# ╠═d862c6f5-31f5-47b8-92cf-df30a83417b4
# ╟─ffa875dd-d9fd-43a8-885a-35fd7d7b1555
# ╠═d244b39a-1638-4590-a94f-7a0e19aada35
# ╠═a894a1b6-ab1c-444e-95f7-a8d308536d22
# ╠═e233ac2d-b261-4cbb-ad84-ca695a035c3c
# ╟─16f639aa-8d41-48e9-a7d6-f34ae37622f0
# ╠═63e9e0dd-7204-4ddc-913f-dbf0b1a025cc
# ╠═6248d1a2-5d08-461a-9257-15a68c67668d
# ╠═3583baa1-9a62-4e08-a197-394edf3cb661
