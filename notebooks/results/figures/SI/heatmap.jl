### A Pluto.jl notebook ###
# v0.20.13

using Markdown
using InteractiveUtils

# ╔═╡ b6733dc8-1453-48ac-bef8-7d8aded42262
begin
	using Revise
	using DrWatson
	quickactivate(@__DIR__, "ContinuousPotts")
end

# ╔═╡ 18c8fd7a-6b9e-4f26-a811-5b9004677feb
begin
	using BioSequenceMappings
	using DataFrames
	using DataFramesMeta
	using Distributions
	using LaTeXStrings
	using PottsEvolver
	using StatsBase
	using StatsPlots
end

# ╔═╡ 95f3d6aa-002f-4297-9050-6c05202c1920
include(joinpath(homedir(), ".julia/config/plot_defaults.jl"))

# ╔═╡ 9f371bf1-f8c3-480c-b4d6-d2ecfa2572f8
mm = Plots.PlotMeasures.mm

# ╔═╡ 84638aac-8f49-4dab-ace2-66077bbcadf0
Plots.default(; pubfig(18)...)

# ╔═╡ 2990338e-51b0-49c1-83cc-89c758dabf7e


# ╔═╡ 0a3bb42c-0d7f-44ed-942c-62ba8aa34705


# ╔═╡ 3869a706-a142-42e5-817b-388c79ca976c


# ╔═╡ 2d2ebcb2-64a2-11f0-1edb-ff3eea79f2ce
"""
	covariance_heatmap(Rmat, site_ranking=nothing; kwargs...)
"""
function covariance_heatmap(Rmat, site_ranking=nothing; kwargs...)
	site_ranking = isnothing(site_ranking) ? (1:size(Rmat, 1)) : site_ranking
	# covariance matrix
	C = let 
		X = Rmat .- mean(Rmat, dims=2) # remove mean over seqs
		X = X[site_ranking, :]
		X*X' / size(X, 2) # LxL matrix
	end

	## remove diag in heatmap
	# C = convert(Matrix{Union{Missing, Float64}}, C)
	# foreach(i -> C[i,i]=missing, 1:L)
	
	Cmax = maximum(skipmissing(C))
	p = heatmap(C, clim=(-Cmax, Cmax), color=:bluesreds)
	plot!(;
		  kwargs...
	 )
end

# ╔═╡ 378c19ce-4f79-46fd-8f2b-6d0bcbc25bba
function load_data(family, step_type)
	return wload(datadir("figures/fig3", "$(family)_$(step_type).jld2"))
end

# ╔═╡ f10e93ee-3a2d-452f-9fb7-6cc98649f393
function make_heatmap(family, step_type; kwargs...)
	data_figure = load_data(family, step_type)
	@unpack R_mat, site_ranking = data_figure
	
	h1 = covariance_heatmap(
		R_mat; 
		colorbartitle="",
		xlabel="Positions",
		ylabel="Positions"
	)
	h2 = covariance_heatmap(
		R_mat, site_ranking; 
		colorbartitle="",
		xlabel="Positions (permuted)",
		ylabel="Positions (permuted)",
	)
	p = plot(
		h1, h2;
		layout=grid(1,2),
		size=(1500, 600),
		margin=10mm,
		dpi=250,
		gridalpha=.05,
	)

	savefig(
		p, plotsdir("article/SI/heatmap_$(family)_$(step_type).pdf")
	)
	return p
end

# ╔═╡ a6c0b468-00ac-472c-a5e8-c03f3b911759
make_heatmap("PF00072", :glauber)

# ╔═╡ Cell order:
# ╠═b6733dc8-1453-48ac-bef8-7d8aded42262
# ╠═18c8fd7a-6b9e-4f26-a811-5b9004677feb
# ╠═95f3d6aa-002f-4297-9050-6c05202c1920
# ╠═9f371bf1-f8c3-480c-b4d6-d2ecfa2572f8
# ╠═84638aac-8f49-4dab-ace2-66077bbcadf0
# ╠═2990338e-51b0-49c1-83cc-89c758dabf7e
# ╠═0a3bb42c-0d7f-44ed-942c-62ba8aa34705
# ╠═3869a706-a142-42e5-817b-388c79ca976c
# ╠═2d2ebcb2-64a2-11f0-1edb-ff3eea79f2ce
# ╠═378c19ce-4f79-46fd-8f2b-6d0bcbc25bba
# ╠═f10e93ee-3a2d-452f-9fb7-6cc98649f393
# ╠═a6c0b468-00ac-472c-a5e8-c03f3b911759
