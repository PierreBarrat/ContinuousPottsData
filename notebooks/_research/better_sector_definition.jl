### A Pluto.jl notebook ###
# v0.20.9

using Markdown
using InteractiveUtils

# ╔═╡ 2ea20eff-2bd4-4634-b9aa-ab3e9e33bd89
begin
	using Revise
	using DrWatson
	quickactivate(@__DIR__, "ContinuousPotts")
end

# ╔═╡ 92f556da-2f48-11f0-1877-c3dbafd6d067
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

# ╔═╡ 1d029551-92a3-478e-888a-2308b528b02f
include(joinpath(homedir(), ".julia/config/plot_defaults.jl"))

# ╔═╡ 17ce2dfc-96b5-42b0-95a2-5c70f6dfcd51
PlutoUI.TableOfContents()

# ╔═╡ cffd5bc7-e91c-425a-8151-c5c4ea1a2867
Plots.default(; pubfig(18)...)

# ╔═╡ 804a0bb1-5485-4f3a-bcf0-c0c8abab0751
mm = Plots.PlotMeasures.mm

# ╔═╡ a7369563-083a-4178-a186-10034a256c52
md"""
# Setup
"""

# ╔═╡ ce1c180b-8361-461c-a29b-12bf59624255
fam = "PF00072"

# ╔═╡ 1a175657-b568-40b8-bd18-88bdeb139a7b
step_type = :glauber

# ╔═╡ 478c4300-a5ac-4d94-ab66-266ba9fc1170
n_sectors = 5

# ╔═╡ 184f09db-ce3b-4d2f-8bd2-9435a6f94c9a
potts = CP.load_model(; family=(fam, "potts"))

# ╔═╡ 3aaa7003-6c56-4c47-afe5-079933c60c72
(; L, q) = size(potts)

# ╔═╡ bc256f00-9cb7-4e2f-893e-836dbc9218f2
profile = CP.load_model(; family=(fam, "profile"))

# ╔═╡ 7874022f-a635-4c58-8b3d-87e839c5460c
natural, natural_shuffled = let
	fastafile = projectdir(CP.ref_families[fam]["alignment"])
	aln = BioSequenceMappings.read_fasta(fastafile)
	aln = BioSequenceMappings.subsample(aln, 1:15:size(aln, 2))
	# natural as vector of AASequence
	natural = map(AASequence, aln)
	# shuffle cols 
	foreach(shuffle!, eachcol(aln.data))
	natural_shuffled = map(AASequence, aln)

	natural, natural_shuffled
end

# ╔═╡ e04abc7a-f63a-45ad-8840-e8fc4ecb2f55
Ri_mat_natural = mapreduce(hcat, natural) do sequence
	CP.Ri_context(sequence, potts, step_type)
end;

# ╔═╡ 5253edc1-11d6-464d-9ad5-033932866ee3
size(Ri_mat_natural)

# ╔═╡ d298baef-9b6e-4661-9f9a-2bde3f7b0000
# does not depend on the sequence
Ri_natural_profile = CP.Ri_context(natural[1], profile, step_type)

# ╔═╡ fa6ac883-64cb-48e2-b902-64b5dff1fa21
size(Ri_mat_natural)

# ╔═╡ a525f1d6-fc76-4e92-9ca8-52011b56337e
md"""
## PCA: natural vs shuffled
"""

# ╔═╡ 887d48ed-b3e4-4b39-86ad-ae32ffec3689
md"""
Does not seem to give a clear threshold. 
This is not very surprising, as the values $R_i(\mathbf{a})$ depend on the sequence but also on the model. There is no reason to not find the sector if computing the rate of evolution of site $i$ in a bad sequence (shuffled) but using the right couplings! 
"""

# ╔═╡ 0c22a225-23ec-4ce2-bd7e-6ce146e740b5
Ri_mat_shuffled = mapreduce(hcat, natural_shuffled) do sequence
	CP.Ri_context(sequence, potts, step_type)
end;

# ╔═╡ cb270fc8-7b70-4b3a-95b8-de2ac1f6cc64
PC_natural = let
	pca = fit(PCA, Ri_mat_natural; maxoutdim=n_sectors)
	PC = map(x -> vec(collect(x)), eachcol(projection(pca)))
	for pc in PC
		if sum(pc) < 0
			pc .= -pc
		end
	end
	PC
end

# ╔═╡ 924912db-ba7d-4486-8229-7f4b63f2f441
PC_shuffled = let
	pca = fit(PCA, Ri_mat_shuffled; maxoutdim=n_sectors)
	PC = map(x -> vec(collect(x)), eachcol(projection(pca)))
	for pc in PC
		if sum(pc) < 0
			pc .= -pc
		end
	end
	PC
end

# ╔═╡ c04c7bea-0bc3-456e-adbd-44f07e575a73
let p = plot()
	pc = 1
	
	histogram!(
		PC_natural[pc]; 
		bins=range(-0.25, 0.25, length=50), label="Natural",
	)
	histogram!(
		PC_shuffled[pc]; 
		bins=range(-0.25, 0.25, length=50), label="Naturals - shuffled"
	)
end

# ╔═╡ c41bfd28-43b4-40cf-88ea-b194bc96aa3d


# ╔═╡ fdbc60b6-da16-45fa-ac3c-59e8b90b3583
md"""
## PCA on sites? 
"""

# ╔═╡ df17ea3a-f7de-43f6-8750-af15a99a35c2
sector_threshold = .15

# ╔═╡ b94ea865-e0b8-4dbe-9e4c-25c92c0c9fd9
sectors_ref = CP.compute_sectors_pca_seq(
	natural, potts, n_sectors; step_type, threshold=sector_threshold
)

# ╔═╡ 658bb2b3-8dd3-42c4-94f2-12b246c6a6a4
let
	println("Reference sector (threshold=$(sector_threshold)) mapped to PDB")
	println(sectors_ref[1][1] .+ 4)
end

# ╔═╡ 7fb3de7e-1379-4239-a9dc-6cf3b4ca8760
pca_sites_natural = let
	fit(PCA, Ri_mat_natural', maxoutdim=n_sectors)
end;

# ╔═╡ 4bae9198-fd1c-43b6-bfd1-82f7321d6c7a
projection_sites_natural = predict(pca_sites_natural, Ri_mat_natural')

# ╔═╡ 6da1f3df-53f0-4e85-94fd-96c1dd7fea41
map(mean, eachrow(projection_sites_natural))

# ╔═╡ 17411ee2-a7ec-4c6c-a785-a4ee28f746d1
projection_sites_natural_profile = let
	# This is equivalent to calculating Ri_profile on the M natural sequences, which would give a matrix with all lines equal
	P = projection(pca_sites_natural)
	mapreduce(vcat, 1:n_sectors) do k
		(Ri_natural_profile' .- mean(Ri_natural_profile))*sum(P[:, k])
	end
end;

# ╔═╡ 9176bbf3-3979-4821-a58d-1b02bb003af1
clusters_kmeans = kmeans(projection_sites_natural[1:5, :], 2)

# ╔═╡ 6bdf382e-faa4-4df9-b219-11938cb7be7f
findall(==(1), clusters_kmeans.assignments)

# ╔═╡ 8c34eff8-6a3e-46af-a5df-2d53ababb7e9
let p = plot()
	PC = projection_sites_natural
	pcx, pcy = 2, 3
	sref = sectors_ref[1][1]

	for a in unique(clusters_kmeans.assignments)
		cluster_idx = findall(==(a), clusters_kmeans.assignments)
		scatter!(PC[pcx, cluster_idx], PC[pcy, cluster_idx], label="")
	end
	scatter!(PC[pcx, sref], PC[pcy, sref], label="PCA sector 1", marker=:star)
	plot!(
		xlabel="PC $pcx", 
		ylabel="PC $pcy",
		title="K-means (forced 3 clusters)"
	)
end

# ╔═╡ 59afe512-7872-41de-b9b0-43c84a7641af
Ri_mean = mean(Ri_mat_natural, dims=2) |> vec

# ╔═╡ 5d0eaa21-3742-4619-bbd3-6d204f5452ef
Ri_var = var(Ri_mat_natural, dims=2) |> vec

# ╔═╡ 5e3b7849-9f4a-4188-ae30-66b27e00aa98
let p = plot()
	PC = projection_sites_natural
	pcx, pcy = 1, 2
	sref = sectors_ref[1][1]
	
	scatter!(PC[pcx, :], PC[pcy, :], label="")
	scatter!(PC[pcx, sref], PC[pcy, sref], label="PCA sector 1")
	# scatter!(
	# 	projection_sites_natural_profile[pcx, :], 
	# 	projection_sites_natural_profile[pcy, :];
	# 	label="profile"
	# )
	plot!(
		xlabel="PC $pcx", 
		ylabel="PC $pcy",
	)
end

# ╔═╡ b78518aa-d6d5-4e57-ba82-3e5601bf0a54
let p = plot()
	
	scatter!(Ri_mean, Ri_var, label="")

	sref = sectors_ref[1][1]
	scatter!(Ri_mean[sref], Ri_var[sref], label="")
	
	sref = sectors_ref[2][1]
	scatter!(Ri_mean[sref], Ri_var[sref], label="")
	plot!(
		xlabel="<R>",
		ylabel="Var(R)",
	)
	# i = 70
	# scatter!(Ri_mean[i:i], Ri_var[i:i])
end

# ╔═╡ 5da2ffcb-4f14-4532-aff0-27bd978804ec
print(setdiff(sortperm(Ri_var, rev=true)[1:15], sectors_ref[1][1]))

# ╔═╡ 756d87f2-fca7-43ff-9eab-097d293e4456
print(sectors_ref[1][1] .+ 4)

# ╔═╡ f929e722-8ee7-4730-a276-4d3b23e4608c
print(
	setdiff(
		sortperm(projection_sites_natural[2, :])[1:20], sectors_ref[1][1]
	)
)	

# ╔═╡ 0d2b277e-9275-4b68-a789-aa9231afd36e


# ╔═╡ 2306aabe-acb6-463f-8ce9-db70987131d2
let 
	p = plot()
	pc = 3
	sref = sectors_ref[1][1]
	scatter!(Ri_var, projection_sites_natural[pc, :], label="")
	scatter!(Ri_var[sref], projection_sites_natural[pc, sref], label="Sector 1")
	plot!(
		xlabel="Variance (Ri)",
		ylabel="PC - $pc"
	)
end

# ╔═╡ c6448a44-c136-4a9a-9d9f-b5b18d4057e2
let
	pc_proj = projection_sites_natural[1,:]
	print(findall(x -> x>(mean(pc_proj) + std(pc_proj)), pc_proj) .+ 4 )
	histogram(pc_proj)
	vline!([-std(pc_proj), std(pc_proj)], label="")
	
end

# ╔═╡ 108d3ab2-9252-4725-b4c2-61fb517ee924
size(pca_sites_natural)

# ╔═╡ ee91755c-7a14-4897-9ddb-9deae7895bf0
# sectors_pca = let
# 	sectors = map(1:2) do s
# 		pc = s + 1 # skip first pc which is just overall variability
# 		pc_proj = projection_sites_natural[pc,:]
# 		μ, σ = mean_and_std(pc_proj)
		
# 		sec1 = findall(x -> x - μ > 1.25*σ, pc_proj)
# 		sort(sec1, by=i -> pc_proj[i])

# 		sec2 = findall(x -> x - μ < -1.25*σ, pc_proj)
# 		sort(sec2, by=i -> pc_proj[i])
# 		sec1, sec2
# 	end  |> Iterators.flatten |> collect
# 	for (i, s) in enumerate(sectors)
# 		for j in 1:(i-1)
# 			filter!(i -> !in(i, sectors[j]), s)
# 		end
# 	end
# 	sectors
# end

# ╔═╡ 2f2c0084-7a92-4b57-abcd-111678e8f82a
function plot_site_pca(data, n_sectors, sref)
	# do pca
	pca = fit(PCA, data', maxoutdim=n_sectors)
	projection = predict(pca, data')
	# plot
	plts = []
	for i in 1:n_sectors, j in 1:n_sectors
		p = plot()
		if i < j
			scatter!(projection[i, :], projection[j, :], label="")
			scatter!(projection[i, sref], projection[j, sref], label="")
			plot!(
				xlabel="PC $i",
				ylabel="PC $j",
			)
		end
		push!(plts, p)
	end

	plot(
		plts..., layout=grid(n_sectors, n_sectors)
	)
end

# ╔═╡ 663011ba-e141-4e40-872a-8974a7b3dea2
plot_site_pca(Ri_mat_natural, 4, sectors_ref[1][1])

# ╔═╡ c7a536ab-70b4-4156-ae13-beed81b4a7f8
md"## PCA on sites summary"

# ╔═╡ 7dad40c6-c487-424e-928c-d7438a4d6a22
site_score = CP.compute_context_dependence_pca_sites(
	natural, potts; step_type, eigcomponents=2:3
)

# ╔═╡ 0fb62dc0-d1e8-4ed6-aec3-4cd35aea7ea5


# ╔═╡ b3321a65-16c9-4f51-b748-a19c543c63f3
site_score_var = var(Ri_mat_natural, dims=2) |> vec

# ╔═╡ a3b99bcd-6e0b-4e49-bcde-dd9311f17146
sectors_pca = CP.compute_sectors_pca_sites(
	natural, potts, 2; step_type, σ_factor=1.5
)[1]

# ╔═╡ ada185be-c214-4e87-b1b0-609cee089973
sortperm(site_score[1,:]; rev=false)

# ╔═╡ af00aabb-79c1-4d82-bb2d-6dc78171d635
sortperm(site_score[1,:]; rev=true)

# ╔═╡ 6140c0d2-4ff3-45e1-add9-7642cd6dcce5
site_score[1,36]

# ╔═╡ 483ec987-723a-4f48-a222-f2a13d72751a
let p = plot()
	v = var(Ri_mat_natural, dims=2) |> vec
	for pc in 1:1
		scatter!(v, site_score[pc, :], label="PC $(pc+1)")
	end
	p
end

# ╔═╡ 28901371-7a39-4a3e-8f22-994d9bb9eeb9
md"""
## PCA on sequences
"""

# ╔═╡ aa0c5589-93bc-4e30-8751-cb6601f11708
site_scoreseq = CP.compute_context_dependence_pca_seq(
	natural, potts; step_type, eigcomponents=1:3
)

# ╔═╡ b2128d15-d9c7-40cb-b4c6-1076726f1049
pca_seqs = fit(PCA, Ri_mat_natural);

# ╔═╡ 28d0f259-7cc2-485f-9aa4-ba1b0d579ca1


# ╔═╡ f4f220d1-024e-4c76-8243-824b8774757b
var(Ri_mat_natural, dims=2)[85]

# ╔═╡ 84983c7d-498d-437b-bcdb-f9dbea030128
md"""
## $R_i$ curves
"""

# ╔═╡ fd16d54a-36b4-4656-9b34-48cfc6d6b48b
variable_sites = filter(1:L) do i 
	var(Ri_mat_natural[i, :]) > mean(var(Ri_mat_natural, dims=2))
end

# ╔═╡ f249a88c-62c5-4cb6-9649-d866c59d0ac4
n_sequence_clusters = 2

# ╔═╡ e6162353-5471-4dc9-82ba-aa8b061ef4c1
clusters_kmeans_Ri = kmeans(Ri_mat_natural[variable_sites, :], n_sequence_clusters)

# ╔═╡ adf55c10-daa3-4712-b452-0b0baa189b32
sequence_clusters = map(1:n_sequence_clusters) do k
	findall(==(k), clusters_kmeans_Ri.assignments)
end

# ╔═╡ ba783c08-0eb1-4964-8f35-1c5aa00dd33f
site_score_Ricurves = let
	mR = mean(Ri_mat_natural, dims=2) # mean value of Ri over sequences
	mR_clusters = map(1:2) do k
		# for each cluster k, mean value over cluster - overall mean
		idx = findall(==(k), clusters_kmeans_Ri.assignments)
		vec(mean(Ri_mat_natural[:, idx], dims=2) - mR)
	end
	abs.(mR_clusters[1] - mR_clusters[2])
end

# ╔═╡ 8daa9638-642c-4e91-891f-1b062be7dad7
site_score_variancereduction = let 
	var_site = var(Ri_mat_natural, dims=2)
	var_site_seqcluster = map(sequence_clusters) do cluster
		var(Ri_mat_natural[:, cluster], dims=2)
	end
	variance_reduction = vec(mean(var_site_seqcluster) ./ var_site)
	variance_reduction
end

# ╔═╡ 3d5960d1-49ff-413b-be17-6ed31b43bed1
variancereduction_null = let
	var_site = var(Ri_mat_natural, dims=2)
	K = length(sequence_clusters[1])
	sequence_indices = collect(1:length(natural))
	nrepeats = 10
	mapreduce(hcat, 1:nrepeats) do _
		seq_perm = shuffle!(sequence_indices)
		map(1:L) do i
			v1 = var(Ri_mat_natural[i, seq_perm[1:K]])
			v2 = var(Ri_mat_natural[i, seq_perm[K+1:end]])
			(v1+v2) / var_site[i] / 2
		end
	end
end;

# ╔═╡ ef52fe18-4a91-4220-80db-e256504ba9b2
variancereduction_null_2 = let
	var_site = var(Ri_mat_natural, dims=2)
	K = length(sequence_clusters[1])
	# ranking of sequences by variability
	seq_perm = sortperm(vec(var(Ri_mat_natural, dims=1))) 
	map(1:L) do i
		v1 = var(Ri_mat_natural[i, seq_perm[1:K]])
		v2 = var(Ri_mat_natural[i, seq_perm[K+1:end]])
		(v1+v2) / var_site[i] / 2
	end
end

# ╔═╡ 2f37ee94-a755-48bc-bbaa-f51372fffac1
sort(variancereduction_null_2)

# ╔═╡ 22a59fdf-87de-41a7-8931-ded2410a3614
σ_variancereduction_null = std(variancereduction_null, dims=2) |> vec

# ╔═╡ 51f583a7-6308-433c-8650-d11c177cb2e0
variancereduction_null

# ╔═╡ 17d74efc-7598-49bf-b27b-4fa24695b745
threshold_variancereduction = 10

# ╔═╡ 4fc244f2-ae9a-4389-9e41-7c3eaaf02dcf
first_sector = filter(variable_sites) do i
	(1 - site_score_variancereduction[i]) ./ σ_variancereduction_null[i] >threshold_variancereduction
end

# ╔═╡ 729dffc8-7b21-45db-afa1-1e2021fc2bc1
sites_without_firstsector = filter(i -> !in(i, first_sector), variable_sites)

# ╔═╡ f2554b74-11d6-4f4e-9fd5-115205cc9790
clusters_kmeans_Ri_2 = kmeans(
	Ri_mat_natural[sites_without_firstsector, :], n_sequence_clusters
)

# ╔═╡ e9c7c324-dfba-4942-a316-4ec8b49d0f06
sequence_clusters_2 = map(1:n_sequence_clusters) do k
	findall(==(k), clusters_kmeans_Ri_2.assignments)
end

# ╔═╡ e8eace10-b2cc-4fc5-9ed3-566880c3d3b6
site_score_variancereduction_2 = let 
	var_site = var(Ri_mat_natural, dims=2)
	var_site_seqcluster = map(sequence_clusters_2) do cluster
		var(Ri_mat_natural[:, cluster], dims=2)
	end
	variance_reduction = vec(mean(var_site_seqcluster) ./ var_site)
	variance_reduction
end

# ╔═╡ 6b14a33b-c144-4392-8b97-cc82687db943
site_score_Ricurves_2 = let
	mR = mean(Ri_mat_natural, dims=2) # mean value of Ri over sequences
	mR_clusters = map(1:2) do k
		# for each cluster k, mean value over cluster - overall mean
		idx = findall(==(k), clusters_kmeans_Ri_2.assignments)
		vec(mean(Ri_mat_natural[:, idx], dims=2) - mR)
	end
	abs.(mR_clusters[1] - mR_clusters[2])
end

# ╔═╡ 41f68f4e-b9cf-4886-9070-f99dd607d99d
let
	scatter(site_score_Ricurves, site_score_Ricurves_2)
end

# ╔═╡ fd44e52c-4350-4c72-8cae-6e4df59668d7
let
	R = Ri_mat_natural
	mR = vec(mean(R, dims=2))
			 
	p = plot()
	colors = [:red, :blue, :green]
	# for s in 1:50
	# 	color = colors[clusters_kmeans_Ri.assignments[s]]
	# 	plot!(
	# 		R[:, s];
	# 		label="", color, alpha = .1,
	# 	)
	# end

	for k in 1:length(clusters_kmeans_Ri_2.counts)
		idx = findall(==(k), clusters_kmeans_Ri_2.assignments)
		mR_k = vec(mean(R[:, idx], dims=2))
		plot!(mR_k - mR, color=colors[k], label=k)
	end
	vline!([85])
	p
end

# ╔═╡ d13f9039-be0a-4f9e-872d-e13e6e352fa8
let
	X = var(Ri_mat_natural, dims=2)
	Y = (1 .- site_score_variancereduction) ./ σ_variancereduction_null
	scatter(X, Y)

	i = first_sector
	j = [70]
	scatter!(X[i], Y[i])
	scatter!(X[j], Y[j])
	hline!([threshold_variancereduction], line=(:black, :dash), label="")
	vline!([mean(var(Ri_mat_natural, dims=2))], line=(:black, :dash), label="")
end

# ╔═╡ 3cc6f5d8-b773-424c-b124-a4ac8f816122
let
	X = var(Ri_mat_natural, dims=2)
	Y = site_score_variancereduction_2 ./ variancereduction_null_2
	scatter(X, Y)

	i = first_sector
	j = [22, 25]
	scatter!(X[i], Y[i])
	scatter!(X[j], Y[j])
	# hline!([threshold_variancereduction], line=(:black, :dash), label="")
	vline!([mean(var(Ri_mat_natural, dims=2))], line=(:black, :dash), label="")
end

# ╔═╡ 409aa080-4be8-463c-9ef4-f23be6b8d6b5
second_sector = filter(variable_sites) do i
	a = (1 - site_score_variancereduction_2[i]) / σ_variancereduction_null[i] > threshold_variancereduction
	b = !in(i, first_sector)
	a && b
end

# ╔═╡ d98c192a-dd60-4642-b7c3-fd02651e64e7
let p = plot()
	i = 95
	bins=0:.5:8
	# p = histogram(Ri_mat_natural[i, :], bins=0:.5:8, normalize=:pdf, label="")
	for cluster in sequence_clusters_2
		histogram!(
			Ri_mat_natural[i, cluster];
			bins, normalize=:pdf, label="", alpha=.5
		)
	end
	p
end

# ╔═╡ e7ccad47-0185-4d0d-b193-90bac712aaeb
site_score_variancereduction[25]

# ╔═╡ 86479af2-7a3e-4c17-9a1a-bc0f357a2df9
sortperm(site_scoreseq[2, :]; rev=true)

# ╔═╡ f99516c4-e31b-4897-8601-387a264a2704
md"""
## Mixture model
"""

# ╔═╡ 0a204e6d-a6ef-4164-b50d-972e9fcc10f2
sortperm(site_score_var; rev=true)

# ╔═╡ 59c7e59a-f8e6-42ee-a1e4-f3b4c21e26bb
scatter(site_score_Ricurves, site_score_var)

# ╔═╡ 7cae05bd-0cc5-41dd-b6a3-84c0b677c37e
function gaussian_mixture_score(R)
	# R is a vector of M values (one for each sequence) for a given site
	single_gaussian = fit(Normal, R)

	# mixture model
	gmm = with_logger(NullLogger()) do
    	GMM(2, R)
	end
	
	mixture = MixtureModel(gmm)

	# Likelihood
	loglk_single = sum(r -> loglikelihood(single_gaussian, r), R)
	loglk_mixture = sum(r -> loglikelihood(mixture, r), R)

	# BIC
	bic_single = 2*log(length(R)) - 2*loglk_single
	bic_mixture = 5*log(length(R)) - 2*loglk_mixture

	return (;
		single_gaussian, 
		mixture, 
		loglk_single, 
		loglk_mixture,
		bic_single,
		bic_mixture,
   )
end

# ╔═╡ 2968d6d8-3572-47bc-8cf1-6aedab226369
let
	i = 24
	p = histogram(Ri_mat_natural[i, :], bins=0:.5:8, normalize=:pdf, label="")

	mixture = gaussian_mixture_score(Ri_mat_natural[i, :])

	Rvals = range(0, 8, length=100)
	plot!(
		Rvals, pdf.(mixture.single_gaussian, Rvals); 
		label="Gaussian - loglk=$(mixture.loglk_single)", line=(:black, 3)
	)
	plot!(
		Rvals, pdf.(mixture.mixture, Rvals); 
		label="Mixture - loglk=$(mixture.loglk_mixture)", line=(:black, :dash, 3)
	)
end

# ╔═╡ 1b89fec9-d1b9-417f-a842-bff2b059e0f6
# ╠═╡ show_logs = false
loglk_score = map(1:L) do i
	if i in variable_sites
		R = Ri_mat_natural[i ,:]
		mixture_scores = gaussian_mixture_score(R)
		mixture_scores.loglk_mixture - mixture_scores.loglk_single
	else
		0
	end
end

# ╔═╡ d1aef48e-4437-4acd-87e0-c08137a1e5ae
sortperm(loglk_score, rev=true)

# ╔═╡ 08844771-8d83-47e3-a50f-7a1f879c2f8c
let
	plot(loglk_score)
	vline!([sectors_pca[1]], line=(:black))
	vline!([sectors_pca[2]], line=(:green))
end

# ╔═╡ c51713fc-e2e9-4555-a9a0-ed795f12217e
scatter(site_score_var, loglk_score)

# ╔═╡ e1c7f0dd-ba8d-4e1b-a492-a6b2528cb821
md"""
## Heatmap
"""

# ╔═╡ 20ac0064-7cab-44df-8151-e66d2acb8dd1
site_scoreseq[2, 101]

# ╔═╡ 7467a497-b660-433c-a61f-9d1c73ede6cf
sortperm(site_scoreseq[2, :], rev=false)

# ╔═╡ ea648032-d1aa-49c3-a481-3737551cab98
sortperm(site_scoreseq[1, :], rev=false)

# ╔═╡ b74aa0d1-302d-4cff-b0ed-04032daea1d4
sortperm(site_score[2, :]; rev=true)

# ╔═╡ bba0adf3-8a0d-4fb3-9706-a606641abaec
site_scoreseq[1,24]

# ╔═╡ 59ae6440-9791-4519-8303-01e1c52a5a14
histogram(site_scoreseq[2, :])

# ╔═╡ f5660567-1e14-4427-8d21-e0c8a817d15d
site_score_permutation = sortperm(site_score_Ricurves, rev=true)

# ╔═╡ f3aaa996-3686-4ae7-88b9-324f9ef5798c
site_var_permutation = sortperm(site_score_var, rev=true)

# ╔═╡ 6145c047-3f2f-4ba6-9c7f-528d58f57529
site_scoreseq

# ╔═╡ 587c2a27-7dbe-4ae9-93d8-5747c08aa31f


# ╔═╡ 22e94f23-62da-47c8-a788-d12c8fd2fe4d
R_cc_mat = let
	R_mat_permuted = Ri_mat_natural[:, :]
	M = size(R_mat_permuted, 2)
	μ = mean(R_mat_permuted, dims=2)
	C = Matrix{Float64}(R_mat_permuted*R_mat_permuted'/M - μ*μ')
	
	# foreach(i -> C[i,i]=missing, 1:L)
	C
end;

# ╔═╡ 314bcc36-0e64-4c16-8c69-35dbc30a555f
let p = plot()
	i, j = 25, 24
	pearson = round(cor(Ri_mat_natural[i, :], Ri_mat_natural[j, :]); sigdigits=2)
	connected = round(R_cc_mat[i,j], sigdigits=3)
	scatter!(
		Ri_mat_natural[i, :], Ri_mat_natural[j, :];
		label="Pearson: $pearson - cc: $connected", 
		alpha=.25, marker=(stroke(0))
	)
	
end

# ╔═╡ c7cafc83-e3e1-4f8d-82e8-48ff77465b47
let p = plot()
	R = Matrix{Union{Float64, Missing}}(R_cc_mat)
	foreach(i -> R[i,i] = missing, 1:size(R, 1))
	R .-= mean(skipmissing(R))
	max_R = maximum(abs, skipmissing(R))
	heatmap(R; color=:bluesreds, clim=(-max_R, max_R))
	plot!(size=(1000, 800))
end

# ╔═╡ 31474848-efe6-4c1e-ba4a-8f73b5db59b9
histogram(R_cc_mat[85, :])

# ╔═╡ 777c0339-9665-4451-b28d-122bdf1db144
sortperm(R_cc_mat[70, :]; rev=true)

# ╔═╡ 50e6d5bc-fe85-4b69-88bf-9f838b2a6978
# Pearson matrix is worse, I tested

# ╔═╡ ced79b4e-46c9-4df6-aaaf-ede645ab7cce
sector_permutation = let
	top = []
	for s in 1:2:length(sectors_pca)
		append!(top, setdiff(sectors_pca[s], top))
	end

	bottom = []
	for s in 2:2:length(sectors_pca)
		append!(bottom, setdiff(sectors_pca[s], bottom))
	end

	rest = setdiff(1:L, union(top, bottom))
	vcat(top, rest, bottom)
end

# ╔═╡ 89a7c337-937f-4823-b7f8-a87b45bebf55
md"""
## Gamma fitting tools
"""

# ╔═╡ 9d2fcaf0-189e-4843-9032-e1bb23fa960a
md"""
does not seem better than gaussian
"""

# ╔═╡ 1f4cdb2d-6c99-4512-9d6a-df863d446417
lk_gamma(α, θ, x) = x^(α-1)*exp(-x/θ) / gamma(α) / θ^α

# ╔═╡ 4d9b79fb-fa8f-481a-9e1a-581715c0106c
function llk_gamma_mixture(u, p)
	llk = 0.
	for x in p[1] # p[1] is the data
		lkx = u[1]*lk_gamma(u[2], u[3], x) + (1-u[1])*lk_gamma(u[4], u[5], x)
		llk += log(lkx)
	end
	return -llk
end

# ╔═╡ 2972b6ea-c8c4-4907-b832-63a54f88a848
function estimate_gamma_mixture(X; kwargs...)
	p = [X]
	u0 = [1/2, 0.5, 2., 2., 0.5]
	lb = [1e-3, 1e-2, 1e-2, 1e-2, 1e-2]
	ub = [.999, 20, 20, 20, 20]

    optf = OptimizationFunction(llk_gamma_mixture, AutoForwardDiff())
    prob = OptimizationProblem(optf, u0, p; lb, ub)
    sol = solve(prob, Optimization.LBFGS(); kwargs...)
	G1 = Gamma(sol.u[2], sol.u[3])
	G2 = Gamma(sol.u[4], sol.u[5])
	mixture = MixtureModel(Gamma[G1, G2], [sol.u[1], 1-sol.u[1]])
	return sol, mixture, G1, G2
end

# ╔═╡ 8f32d6bb-f12b-4cc3-8abb-b69b5bfd09f0
function llk_single_gamma(u, p)
	llk = 0.
	for x in p[1] # p[1] is the data
		lkx = x^(u[1]-1)*exp(-x/u[2]) / gamma(u[1]) / u[2]^u[1]
		llk += log(lkx)
	end
	return -llk
end

# ╔═╡ 8bac9098-fb31-4cef-a471-0b0e58ff5486
function estimate_single_gamma(X)
	p = [X]
	u0 = [1e-2, 3.]
	lb = [1e-2, 1e-2]
	ub = [20, 20]

    optf = OptimizationFunction(llk_single_gamma, AutoForwardDiff())
    prob = OptimizationProblem(optf, u0, p; lb, ub)
    sol = solve(prob, Optimization.LBFGS())
	G = Gamma(sol.u...)
	return sol, G
end

# ╔═╡ 41d6d209-e43a-43b2-ac5c-68ac52045168
function gamma_mixture_score(data)
	sol_mixture, mixture, G1, G2 = estimate_gamma_mixture(data)
	sol_single, G0 = estimate_single_gamma(data)

	return (;
		loglk_single = -sol_single.objective,
		loglk_mixture = -sol_mixture.objective,
		mixture, 
		G0, 
		G1,
		G2
	)
end

# ╔═╡ Cell order:
# ╠═2ea20eff-2bd4-4634-b9aa-ab3e9e33bd89
# ╠═92f556da-2f48-11f0-1877-c3dbafd6d067
# ╠═17ce2dfc-96b5-42b0-95a2-5c70f6dfcd51
# ╠═1d029551-92a3-478e-888a-2308b528b02f
# ╠═cffd5bc7-e91c-425a-8151-c5c4ea1a2867
# ╠═804a0bb1-5485-4f3a-bcf0-c0c8abab0751
# ╟─a7369563-083a-4178-a186-10034a256c52
# ╠═ce1c180b-8361-461c-a29b-12bf59624255
# ╠═1a175657-b568-40b8-bd18-88bdeb139a7b
# ╠═478c4300-a5ac-4d94-ab66-266ba9fc1170
# ╠═3aaa7003-6c56-4c47-afe5-079933c60c72
# ╠═184f09db-ce3b-4d2f-8bd2-9435a6f94c9a
# ╠═bc256f00-9cb7-4e2f-893e-836dbc9218f2
# ╠═7874022f-a635-4c58-8b3d-87e839c5460c
# ╠═5253edc1-11d6-464d-9ad5-033932866ee3
# ╠═e04abc7a-f63a-45ad-8840-e8fc4ecb2f55
# ╠═d298baef-9b6e-4661-9f9a-2bde3f7b0000
# ╠═fa6ac883-64cb-48e2-b902-64b5dff1fa21
# ╟─a525f1d6-fc76-4e92-9ca8-52011b56337e
# ╟─887d48ed-b3e4-4b39-86ad-ae32ffec3689
# ╠═0c22a225-23ec-4ce2-bd7e-6ce146e740b5
# ╠═cb270fc8-7b70-4b3a-95b8-de2ac1f6cc64
# ╠═924912db-ba7d-4486-8229-7f4b63f2f441
# ╠═c04c7bea-0bc3-456e-adbd-44f07e575a73
# ╠═c41bfd28-43b4-40cf-88ea-b194bc96aa3d
# ╟─fdbc60b6-da16-45fa-ac3c-59e8b90b3583
# ╠═df17ea3a-f7de-43f6-8750-af15a99a35c2
# ╠═b94ea865-e0b8-4dbe-9e4c-25c92c0c9fd9
# ╠═658bb2b3-8dd3-42c4-94f2-12b246c6a6a4
# ╠═7fb3de7e-1379-4239-a9dc-6cf3b4ca8760
# ╠═4bae9198-fd1c-43b6-bfd1-82f7321d6c7a
# ╠═6da1f3df-53f0-4e85-94fd-96c1dd7fea41
# ╠═17411ee2-a7ec-4c6c-a785-a4ee28f746d1
# ╠═6bdf382e-faa4-4df9-b219-11938cb7be7f
# ╠═9176bbf3-3979-4821-a58d-1b02bb003af1
# ╠═8c34eff8-6a3e-46af-a5df-2d53ababb7e9
# ╠═59afe512-7872-41de-b9b0-43c84a7641af
# ╠═5d0eaa21-3742-4619-bbd3-6d204f5452ef
# ╟─5e3b7849-9f4a-4188-ae30-66b27e00aa98
# ╠═b78518aa-d6d5-4e57-ba82-3e5601bf0a54
# ╠═5da2ffcb-4f14-4532-aff0-27bd978804ec
# ╠═756d87f2-fca7-43ff-9eab-097d293e4456
# ╠═f929e722-8ee7-4730-a276-4d3b23e4608c
# ╠═0d2b277e-9275-4b68-a789-aa9231afd36e
# ╠═2306aabe-acb6-463f-8ce9-db70987131d2
# ╠═c6448a44-c136-4a9a-9d9f-b5b18d4057e2
# ╠═108d3ab2-9252-4725-b4c2-61fb517ee924
# ╠═ee91755c-7a14-4897-9ddb-9deae7895bf0
# ╠═663011ba-e141-4e40-872a-8974a7b3dea2
# ╠═2f2c0084-7a92-4b57-abcd-111678e8f82a
# ╟─c7a536ab-70b4-4156-ae13-beed81b4a7f8
# ╠═7dad40c6-c487-424e-928c-d7438a4d6a22
# ╠═0fb62dc0-d1e8-4ed6-aec3-4cd35aea7ea5
# ╠═b3321a65-16c9-4f51-b748-a19c543c63f3
# ╠═a3b99bcd-6e0b-4e49-bcde-dd9311f17146
# ╠═ada185be-c214-4e87-b1b0-609cee089973
# ╠═af00aabb-79c1-4d82-bb2d-6dc78171d635
# ╠═6140c0d2-4ff3-45e1-add9-7642cd6dcce5
# ╠═483ec987-723a-4f48-a222-f2a13d72751a
# ╟─28901371-7a39-4a3e-8f22-994d9bb9eeb9
# ╠═aa0c5589-93bc-4e30-8751-cb6601f11708
# ╠═b2128d15-d9c7-40cb-b4c6-1076726f1049
# ╠═28d0f259-7cc2-485f-9aa4-ba1b0d579ca1
# ╠═f4f220d1-024e-4c76-8243-824b8774757b
# ╟─84983c7d-498d-437b-bcdb-f9dbea030128
# ╠═fd16d54a-36b4-4656-9b34-48cfc6d6b48b
# ╠═f249a88c-62c5-4cb6-9649-d866c59d0ac4
# ╠═e6162353-5471-4dc9-82ba-aa8b061ef4c1
# ╠═f2554b74-11d6-4f4e-9fd5-115205cc9790
# ╠═729dffc8-7b21-45db-afa1-1e2021fc2bc1
# ╠═adf55c10-daa3-4712-b452-0b0baa189b32
# ╠═e9c7c324-dfba-4942-a316-4ec8b49d0f06
# ╠═ba783c08-0eb1-4964-8f35-1c5aa00dd33f
# ╠═6b14a33b-c144-4392-8b97-cc82687db943
# ╠═41f68f4e-b9cf-4886-9070-f99dd607d99d
# ╠═fd44e52c-4350-4c72-8cae-6e4df59668d7
# ╠═8daa9638-642c-4e91-891f-1b062be7dad7
# ╠═e8eace10-b2cc-4fc5-9ed3-566880c3d3b6
# ╠═3d5960d1-49ff-413b-be17-6ed31b43bed1
# ╠═ef52fe18-4a91-4220-80db-e256504ba9b2
# ╠═2f37ee94-a755-48bc-bbaa-f51372fffac1
# ╠═22a59fdf-87de-41a7-8931-ded2410a3614
# ╠═51f583a7-6308-433c-8650-d11c177cb2e0
# ╠═d13f9039-be0a-4f9e-872d-e13e6e352fa8
# ╠═3cc6f5d8-b773-424c-b124-a4ac8f816122
# ╠═17d74efc-7598-49bf-b27b-4fa24695b745
# ╠═4fc244f2-ae9a-4389-9e41-7c3eaaf02dcf
# ╠═409aa080-4be8-463c-9ef4-f23be6b8d6b5
# ╠═d98c192a-dd60-4642-b7c3-fd02651e64e7
# ╠═e7ccad47-0185-4d0d-b193-90bac712aaeb
# ╠═86479af2-7a3e-4c17-9a1a-bc0f357a2df9
# ╟─f99516c4-e31b-4897-8601-387a264a2704
# ╠═2968d6d8-3572-47bc-8cf1-6aedab226369
# ╠═1b89fec9-d1b9-417f-a842-bff2b059e0f6
# ╠═d1aef48e-4437-4acd-87e0-c08137a1e5ae
# ╠═08844771-8d83-47e3-a50f-7a1f879c2f8c
# ╠═c51713fc-e2e9-4555-a9a0-ed795f12217e
# ╠═0a204e6d-a6ef-4164-b50d-972e9fcc10f2
# ╠═59c7e59a-f8e6-42ee-a1e4-f3b4c21e26bb
# ╠═7cae05bd-0cc5-41dd-b6a3-84c0b677c37e
# ╟─e1c7f0dd-ba8d-4e1b-a492-a6b2528cb821
# ╠═314bcc36-0e64-4c16-8c69-35dbc30a555f
# ╠═20ac0064-7cab-44df-8151-e66d2acb8dd1
# ╠═7467a497-b660-433c-a61f-9d1c73ede6cf
# ╠═ea648032-d1aa-49c3-a481-3737551cab98
# ╠═b74aa0d1-302d-4cff-b0ed-04032daea1d4
# ╠═bba0adf3-8a0d-4fb3-9706-a606641abaec
# ╟─59ae6440-9791-4519-8303-01e1c52a5a14
# ╠═f5660567-1e14-4427-8d21-e0c8a817d15d
# ╠═f3aaa996-3686-4ae7-88b9-324f9ef5798c
# ╠═6145c047-3f2f-4ba6-9c7f-528d58f57529
# ╠═587c2a27-7dbe-4ae9-93d8-5747c08aa31f
# ╠═c7cafc83-e3e1-4f8d-82e8-48ff77465b47
# ╠═31474848-efe6-4c1e-ba4a-8f73b5db59b9
# ╠═777c0339-9665-4451-b28d-122bdf1db144
# ╠═22e94f23-62da-47c8-a788-d12c8fd2fe4d
# ╠═50e6d5bc-fe85-4b69-88bf-9f838b2a6978
# ╠═ced79b4e-46c9-4df6-aaaf-ede645ab7cce
# ╟─89a7c337-937f-4823-b7f8-a87b45bebf55
# ╟─9d2fcaf0-189e-4843-9032-e1bb23fa960a
# ╠═41d6d209-e43a-43b2-ac5c-68ac52045168
# ╠═2972b6ea-c8c4-4907-b832-63a54f88a848
# ╠═4d9b79fb-fa8f-481a-9e1a-581715c0106c
# ╠═1f4cdb2d-6c99-4512-9d6a-df863d446417
# ╠═8bac9098-fb31-4cef-a471-0b0e58ff5486
# ╠═8f32d6bb-f12b-4cc3-8abb-b69b5bfd09f0
