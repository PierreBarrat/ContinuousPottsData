### A Pluto.jl notebook ###
# v0.20.8

using Markdown
using InteractiveUtils

# ╔═╡ d0cbd02c-f3f0-4555-bff9-a6a032bd38e7
begin
	using Revise
	using DrWatson
	quickactivate(@__DIR__, "ContinuousPotts")
end

# ╔═╡ 9133d755-a0eb-435a-992c-ebdf7cac3575
begin
	using BioSequenceMappings
	using ContinuousPotts
	using Distributions
	using PottsEvolver
	using PlutoUI
	using Random
	using StatsBase
	using StatsPlots
end

# ╔═╡ 7154d71d-1ac5-4f73-a329-dbb5b056cb50
md"""
28/05/2025
I use the following definition of context dependence score. Let $\{R_{i,m}\}$ be the matrix of average evolutionary rate of site $i$ in context $m$. 

### PCA on sites
I build the matrix

$$C = \mathbf{R}^T \mathbf{R}$$
of dimension $M \times M$. 
The spectral decomposition of $C$ is $\{(\lambda_1, \vec{r}_1), \ldots\}$. The score of site $i$ on principal component $k$ is 

$$CD_{k}(i) = \sum_m R_{i,m} \vec{r}_k(m).$$

The first eigenvector $\vec{r}_1$ gives the site-specific average rate: 

$$\vec{r}_1(i) = \frac{1}{M}\sum_m R_{i,m}$$
which is very close to that of the profile and thus not very interesting. 

I therefore concentrate on eigenvectors 2 and 3: $CD_2$ and $CD_3$. 
Both negative and positive scores are meaningful, and scores close to 0 mean a site that has little context dependence. 

### PCA on sequences

Now we use the matrix

$$C = \mathbf{R} \mathbf{R}^T$$
of dimension $L \times L$. 
The score of site $i$ on principal component $k$ is directly given by the component $\vec{r}_k(i)$ of eigenvector $k$. 
Typically, the first eigenvector is the most informative. 
"""

# ╔═╡ 76c0fc02-866e-4f36-970d-034b11b20db0
fam = "PF00583"

# ╔═╡ 66869c12-f14a-4c44-876a-310bcf5f5b5a
n_sectors = 5

# ╔═╡ f897bc31-a28c-40b2-b93d-2cbc6a04ed12
potts = CP.load_model(; family=(fam, "potts"))

# ╔═╡ 0d2d8229-000f-4766-b0d9-2fda2d159ae6
(; L, q) = size(potts)

# ╔═╡ 83f9379a-0db6-4ba5-a22a-eec35290c080
natural = let
	fastafile = projectdir(CP.ref_families[fam]["alignment"])
	aln = BioSequenceMappings.read_fasta(fastafile)
	aln = BioSequenceMappings.subsample(aln, 1:50:size(aln, 2))
	# as vector of AASequence
	 map(AASequence, aln)
end

# ╔═╡ 8a4d8028-496e-4b70-97c6-bd2887f94325
step_types = [:glauber, :gibbs]

# ╔═╡ 91868947-304f-409d-a027-bf8255d6bf0c
pca_site_scores = map(step_types) do step_type
	CP.compute_context_dependence_pca_sites(
		natural, potts; step_type, eigcomponents=2
	)
end

# ╔═╡ 560cc557-a505-437e-8473-0c172e97abcd
pca_seq_scores = map(step_types) do step_type
	CP.compute_context_dependence_pca_seq(
		natural, potts; step_type, eigcomponents=1
	) |> vec
end

# ╔═╡ 5f6ab411-1435-4c78-99a7-afaa0cdc76c4
let
	scatter(pca_site_scores[1], pca_site_scores[2], label="")
	plot!(
		xlabel=step_types[1],
		ylabel=step_types[2],
		title="site PCA score"
	)
end

# ╔═╡ 79a016d8-f4dd-454f-b00a-7223ebe25735
let
	scatter(pca_seq_scores[1], pca_seq_scores[2], label="")
	plot!(
		xlabel=step_types[1],
		ylabel=step_types[2],
		title="seq PCA score"
	)
end

# ╔═╡ 1335ca56-786a-4803-a720-2197ef005e85
let
	scatter(pca_seq_scores[1], pca_site_scores[1], label="")
	plot!(
		xlabel="pca seq",
		ylabel="pca sites",
		title=step_types[1],
	)
end

# ╔═╡ Cell order:
# ╟─7154d71d-1ac5-4f73-a329-dbb5b056cb50
# ╠═d0cbd02c-f3f0-4555-bff9-a6a032bd38e7
# ╠═9133d755-a0eb-435a-992c-ebdf7cac3575
# ╠═76c0fc02-866e-4f36-970d-034b11b20db0
# ╠═66869c12-f14a-4c44-876a-310bcf5f5b5a
# ╠═0d2d8229-000f-4766-b0d9-2fda2d159ae6
# ╠═f897bc31-a28c-40b2-b93d-2cbc6a04ed12
# ╠═83f9379a-0db6-4ba5-a22a-eec35290c080
# ╠═8a4d8028-496e-4b70-97c6-bd2887f94325
# ╠═91868947-304f-409d-a027-bf8255d6bf0c
# ╠═560cc557-a505-437e-8473-0c172e97abcd
# ╠═5f6ab411-1435-4c78-99a7-afaa0cdc76c4
# ╠═79a016d8-f4dd-454f-b00a-7223ebe25735
# ╠═1335ca56-786a-4803-a720-2197ef005e85
