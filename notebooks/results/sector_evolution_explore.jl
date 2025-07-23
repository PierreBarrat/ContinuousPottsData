### A Pluto.jl notebook ###
# v0.20.11

using Markdown
using InteractiveUtils

# ╔═╡ a81223cb-df8f-4a9d-aba3-c08f956f6afd
begin
	using Revise
	using DrWatson
	quickactivate(@__DIR__, "ContinuousPotts")
end

# ╔═╡ 2b7795ae-156c-43e5-a723-3d1c21608b4e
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
end

# ╔═╡ 7345bf00-0f55-4e55-8b99-ec27f55b7af3
include(joinpath(homedir(), ".julia/config/plot_defaults.jl"))

# ╔═╡ 3007dda6-dfe0-4c12-bef7-f9f058df834b
PlutoUI.TableOfContents()

# ╔═╡ fb9d4d34-ca9b-43b7-a5f2-77ffe90d3041
	Plots.default(; pubfig(18)...)


# ╔═╡ 2c21a25f-4a00-4837-96b9-0d8fbc04d6ba
mm = Plots.PlotMeasures.mm

# ╔═╡ 017ad50b-de34-4854-8dea-c82747481a87
md"# Setup"

# ╔═╡ a2d28327-a685-49c6-beb0-13a0538627d2
md"""
## Eq. sample from family, Potts...
"""

# ╔═╡ 1f72cca7-fd7f-4a0b-a6d4-08fce26d1820
family = "PF00072"

# ╔═╡ 952ff02d-32fb-4bb9-9c7d-46383b8f36b6
step_type = :glauber

# ╔═╡ 6e26ffaf-bc78-4224-a9b8-3ec54c86a34c
potts = let
	potts = CP.load_model(family=(family, "potts"))
	PottsEvolver.set_gauge!(potts)
end

# ╔═╡ e414fac1-ffea-49dc-9b4d-f057793668fd
(;L, q) = size(potts)

# ╔═╡ a319cedb-ab8a-4cf2-bd5d-fc10221f8dab
eq_sample = let
	params = SamplingParameters(;
		sampling_type=:discrete,
		step_type=:gibbs,
		Teq=50*L,
		burnin=5000*L,
	)
	mcmc_sample(
		potts, 1000, params; 
		init=:random_aa, progress_meter=false, alignment_output=false
	).sequences
end

# ╔═╡ 9bdce87b-1c0e-4d1b-bb9e-5ada91bd04d8
md"""
## Chains
"""

# ╔═╡ ed79c91a-8c31-4c3b-896d-9395862d8301
Rdict_potts = CP.ref_families[family]["potts"]["av_sub_rate_model"]["aa"];

# ╔═╡ d697908f-cbe5-4b87-b170-c6a13c2defb5
datafile = datadir("simulated/chains/PF00072/data_concatenated.jld2")

# ╔═╡ ee295112-28f2-475e-9353-80cfd2d67e9a
md"""
# Results
"""

# ╔═╡ 0933ee42-d06d-49d7-882a-050a09a1fc91
sectors, sectors_pc = let
	X = CP.compute_sectors_pca_seq(eq_sample, potts, 3; step_type)
	[x[1] for x in X], [x[2] for x in X]
end

# ╔═╡ 2ffeae8e-81da-4acd-a56f-239a0ecb2b95
sec_id = 1

# ╔═╡ 10a79674-f245-46b8-bea3-8ca4e85d6c5e
sector = sectors[sec_id] # the one I analyze

# ╔═╡ a1560070-9ef2-413e-92aa-cfe4a6fa94ed
mock_sectors = let
	M = []
	while length(M) < 25
		s = shuffle!(collect(1:L))[1:length(sector)]
		if all(sector -> length(intersect(s, sector)) <= length(sector)*0, sectors)
			push!(M, s)
		end
	end
	M
end

# ╔═╡ 6aa925ed-b7bd-4c07-a1ae-d857d8cda2dd
sectors[1] |> length

# ╔═╡ f932b227-a39f-4e46-8d6b-9494184caf54
md"""
# Utils
"""

# ╔═╡ b244c9c3-e8bf-410b-9ad8-bdcaba092324
function onehot(s::AASequence)
	L = length(s)
	return reshape(onehotbatch(s.seq, 1:21), 21*L)
end

# ╔═╡ 31a730d9-58cb-4b20-b96e-2b10ce005616
function mean_hamming_sector(sector, eq_sample, npairs=1000; kwargs...)
	eq_sample_duplets = combinations(eq_sample, 2)
	return mean(Iterators.take(eq_sample_duplets, npairs)) do (x, y)
		hamming(x, y; positions=sector, kwargs...)
	end
end

# ╔═╡ 4a35e19c-2942-437d-9754-cbbae9efdda3
function hamming_sector(
	chain::AbstractVector{<:AASequence}, sector::AbstractVector{Int}, eq_sample,
)
	Hmean = mean_hamming_sector(sector, eq_sample)
	s0 = chain[1]
	return map(chain) do s
		hamming(s, s0; positions=sector)
	end
end

# ╔═╡ a6aea751-1298-4cce-8b73-b885cd72ba8c
function sequence_sub_rate(seq, model, step_type, R)
	L = size(model).L
	Q = PottsEvolver.transition_rates(seq, model, step_type)
	return sum(Q)/R*L
end

# ╔═╡ 232b9f22-0ee8-4bb0-b91c-c1b4997fbe82
data = let
	@load datafile data 
	@subset! data begin
		:step_type .== step_type
		:sampling_type .== Symbol("continuous")
	end
	@transform! data begin
		@byrow :Rinit = let 
			R = Rdict_potts[string(:step_type)]
			round(sequence_sub_rate(:init, potts, :step_type, R); sigdigits=3)
		end
	end
end;

# ╔═╡ 081eaafe-b579-4b2e-b753-398c3a058bee
data_hamming_sector = let # averaged by init
	df = @select data begin
		:model
		:init
		:tvals
		:Rinit 
		@byrow :hamming_init = hamming_sector(:sequences, 1:112, eq_sample)
		@byrow :hamming_sector = hamming_sector(:sequences, sector, eq_sample)
		@byrow :hamming_mock = mapreduce(hcat, mock_sectors) do mock_sector
			hamming_sector(:sequences, mock_sector, eq_sample)
		end
		@byrow :proj_init = CP.project_sequence(
			:init, sectors_pc[sec_id], potts, step_type
		) 
	end

	gdf = groupby(df, [:init, :model, :proj_init, :tvals, :Rinit])
	df = @combine gdf begin
		:hamming_init = [mean(:hamming_init)]
		:hamming_sector = [mean(:hamming_sector)]
		:hamming_mock = [mean(:hamming_mock)]
	end
	df = @orderby df :proj_init
end;

# ╔═╡ c8a5f36a-639d-4660-b35c-69b60ccf22e0
color_init = let
	# This maps each initial sequence to a color based on its projection
	# on the principal component of the sector we're looking at
	proj_init_scaled = let
		x = data_hamming_sector.proj_init
		(x .- minimum(x))/(maximum(x) - minimum(x))
	end
	
	pal = cgrad(:bluesreds, range(0, 1))
	color_init = Dict(
		r.init => pal[x] 
		for (r, x) in zip(eachrow(data_hamming_sector), proj_init_scaled)
	)
end;

# ╔═╡ 967f44bf-5a61-432c-86c6-7d1e069499e1
function sector_hamming_plot(model, sector)
	plts = []
	for df in groupby(data_hamming_sector, :init)
		df = @subset df @byrow :model == model # should be one row only! 
		init = df.init[1]
		p = plot()
		
		# Hamming distance for sector sites
		@df df plot!(
			:tvals, :hamming_sector, 
			label="sector", color=color_init[init],
		)
		# Hamming distance for the full sequence
		@df df plot!(
			:tvals, :hamming_init,
			label="All sequence", line=(:dash, :black), color=1, alpha=1,
		)	
		# Hamming distance for mock sectors
		for h in eachcol(df.hamming_mock[1])
			plot!(
				df.tvals[1], h; 
				label="", line=(2), alpha=.25, color=color_init[init],
			)
		end

		# extracting projection value for title
		proj_init = CP.project_sequence(
			init, sectors_pc[sec_id], potts, step_type
		)
		proj_init = round(proj_init, sigdigits=3)
		plot!(
			title="Sector value: $(proj_init)"
		)
		push!(plts, p)
	end
	plts
end

# ╔═╡ b131523a-a775-46dc-af09-a949bb009391
plts_potts = sector_hamming_plot("potts", sectors[1])

# ╔═╡ 23895e46-7e25-4a5f-8855-5aafc6f41f9a
plts_potts[14]

# ╔═╡ e057a4f5-c87a-4d5d-95ed-37f906d60db7
plts_profile = sector_hamming_plot("profile", sectors[1])

# ╔═╡ ca8d4ac9-b681-434b-aefa-c7fc60d6db61
plts_profile[14]

# ╔═╡ 7e726f36-ad12-4178-aa40-ace882bf6f7a
function sector_hamming_plot_allinits(model, sector)
	p = plot()
	for df in groupby(data_hamming_sector, :init)
		df = @subset df @byrow :model == model # should be one row only! 
		init = df.init[1]
		# Hamming distance for sector sites
		@df df plot!(
			:tvals, :hamming_sector, 
			label="", color=color_init[init],
		)
	end
	p
end

# ╔═╡ f17b341b-7b6d-4cce-9184-b32bb497f066
sector_hamming_plot_allinits("potts", sector)

# ╔═╡ 83e9d2ce-baf2-429f-b0bc-611b6bd592a9
let
	s0 = data_hamming_sector.init[end]
	@info data_hamming_sector.proj_init[end]

	mean(s -> hamming(s, s0), eq_sample)
end

# ╔═╡ b0d64894-1e35-4cdd-8f75-79f860cb7f74
let 
	H = map(unique(data_hamming_sector.init)) do s0
		mean(s -> hamming(s, s0), eq_sample)
	end
	R = unique(data_hamming_sector.Rinit)
	E = map(unique(data_hamming_sector.init)) do s0
		energy(s0, potts)
	end
	scatter(E, H)
end

# ╔═╡ f9d27907-a17c-41f4-9367-1fd82a172fa8
unique(data_hamming_sector.Rinit)

# ╔═╡ a8879654-1a1f-4a3b-b9e8-b337c56a1f8a
let
	s0 = data_hamming_sector.init[end]
	@info data_hamming_sector.proj_init[end]
	mean(s -> hamming(s, s0), eq_sample)
end

# ╔═╡ a4511d86-585a-46fb-87e3-c5b6103d4f95
names(data_hamming_sector)

# ╔═╡ 72887c67-2342-4c61-8119-04bfe54db5c8
@df data_hamming_sector scatter(:Rinit, :proj_init)

# ╔═╡ Cell order:
# ╠═a81223cb-df8f-4a9d-aba3-c08f956f6afd
# ╠═2b7795ae-156c-43e5-a723-3d1c21608b4e
# ╠═3007dda6-dfe0-4c12-bef7-f9f058df834b
# ╠═7345bf00-0f55-4e55-8b99-ec27f55b7af3
# ╠═fb9d4d34-ca9b-43b7-a5f2-77ffe90d3041
# ╠═2c21a25f-4a00-4837-96b9-0d8fbc04d6ba
# ╟─017ad50b-de34-4854-8dea-c82747481a87
# ╟─a2d28327-a685-49c6-beb0-13a0538627d2
# ╠═1f72cca7-fd7f-4a0b-a6d4-08fce26d1820
# ╠═952ff02d-32fb-4bb9-9c7d-46383b8f36b6
# ╠═6e26ffaf-bc78-4224-a9b8-3ec54c86a34c
# ╠═e414fac1-ffea-49dc-9b4d-f057793668fd
# ╠═a319cedb-ab8a-4cf2-bd5d-fc10221f8dab
# ╟─9bdce87b-1c0e-4d1b-bb9e-5ada91bd04d8
# ╠═ed79c91a-8c31-4c3b-896d-9395862d8301
# ╠═d697908f-cbe5-4b87-b170-c6a13c2defb5
# ╠═232b9f22-0ee8-4bb0-b91c-c1b4997fbe82
# ╟─ee295112-28f2-475e-9353-80cfd2d67e9a
# ╠═0933ee42-d06d-49d7-882a-050a09a1fc91
# ╠═2ffeae8e-81da-4acd-a56f-239a0ecb2b95
# ╠═10a79674-f245-46b8-bea3-8ca4e85d6c5e
# ╠═a1560070-9ef2-413e-92aa-cfe4a6fa94ed
# ╠═081eaafe-b579-4b2e-b753-398c3a058bee
# ╠═c8a5f36a-639d-4660-b35c-69b60ccf22e0
# ╠═967f44bf-5a61-432c-86c6-7d1e069499e1
# ╠═7e726f36-ad12-4178-aa40-ace882bf6f7a
# ╠═f17b341b-7b6d-4cce-9184-b32bb497f066
# ╠═b131523a-a775-46dc-af09-a949bb009391
# ╠═e057a4f5-c87a-4d5d-95ed-37f906d60db7
# ╠═23895e46-7e25-4a5f-8855-5aafc6f41f9a
# ╠═83e9d2ce-baf2-429f-b0bc-611b6bd592a9
# ╠═b0d64894-1e35-4cdd-8f75-79f860cb7f74
# ╠═f9d27907-a17c-41f4-9367-1fd82a172fa8
# ╠═a8879654-1a1f-4a3b-b9e8-b337c56a1f8a
# ╠═6aa925ed-b7bd-4c07-a1ae-d857d8cda2dd
# ╠═a4511d86-585a-46fb-87e3-c5b6103d4f95
# ╠═72887c67-2342-4c61-8119-04bfe54db5c8
# ╠═ca8d4ac9-b681-434b-aefa-c7fc60d6db61
# ╟─f932b227-a39f-4e46-8d6b-9494184caf54
# ╠═b244c9c3-e8bf-410b-9ad8-bdcaba092324
# ╠═4a35e19c-2942-437d-9754-cbbae9efdda3
# ╠═31a730d9-58cb-4b20-b96e-2b10ce005616
# ╠═a6aea751-1298-4cce-8b73-b885cd72ba8c
