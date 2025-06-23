### A Pluto.jl notebook ###
# v0.20.8

using Markdown
using InteractiveUtils

# ╔═╡ ea125b4b-ded0-46ba-9152-fc7e56caa4c4
begin
	using Revise
	using DrWatson
	quickactivate(@__DIR__, "ContinuousPotts")
end

# ╔═╡ 26d5c495-6bff-40fa-96b5-423c4393d18a
begin
	using BioSequenceMappings
	using Chain
	using DataFrames, DataFramesMeta
	using JLD2
	using PottsEvolver
	using ContinuousPotts
	using StatsPlots
	using StatsBase
	using YAML
end

# ╔═╡ 6bbc94f7-8200-4b8a-8c98-a7dc8e7715f1
begin
	include(joinpath(homedir(), ".julia/config/plot_defaults.jl"))
	Plots.default(; pubfig(18)...)
end

# ╔═╡ 1067f59d-954c-4d7a-93c5-b748dc13fce1
md"""
# Setup
"""

# ╔═╡ 1ff225fe-b807-4f5d-beae-fdce78ca5117
mm = Plots.PlotMeasures.mm

# ╔═╡ df3b3119-be9e-4bb4-8be1-397cccd54ceb
folder_figures = plotsdir("misc")

# ╔═╡ b8c2a1a4-5f12-4dc7-897c-27c84a5bdfa6
family = "PF00072"

# ╔═╡ c6a13c76-b8df-4f9a-93e7-bfeecc92d42b
potts = CP.load_model(family=(family, "potts"));

# ╔═╡ d478b1c2-7eb8-454d-9108-26f9baa89825
profile = CP.load_model(family=(family, "profile"));

# ╔═╡ b210aecf-66ce-41fb-b290-59633f782bfa
Rdict_potts = CP.ref_families[family]["potts"]["av_sub_rate_model"]["aa"];

# ╔═╡ b07b0db8-21db-4153-b759-fb9d7f32fa2c
Rdict_profile = CP.ref_families[family]["profile"]["av_sub_rate_model"]["aa"];

# ╔═╡ 92379a49-8d5e-43b2-abcb-56ac988d673f
folder = datadir("simulated/chains", family)

# ╔═╡ 3bd22e94-88de-4a9c-998f-47954605bdd4
md"""
## By init
"""

# ╔═╡ fb5b025a-e6d1-4534-b055-f44c588efee2
function _plot_hamming_byinit(df; models=("profile", "potts"), kwargs...)
	p = plot()
	for model in models, sampling_type in (:continuous, :discrete)
		subdf = @subset df begin
			:model .== model
			:sampling_type .== sampling_type
		end
		tvals = first(subdf.tvals)
		av_hamming = mean(subdf.hamming_init)
		pal = palette(:default)
		line = (
			model == "profile" ? :dashdot : :solid,
			sampling_type == :continuous ? pal[1] : pal[2],
		)
		plot!(
			tvals, av_hamming; label="$model - $sampling_type", line, kwargs...
		)
	end
	p
end

# ╔═╡ 074760d9-b55f-4c96-a64a-ae050d5d2190
function plot_hamming_byinit(data; kwargs...)
	step_type = :gibbs
	init_df = @chain data begin # df with two cols init and R, sorted by R
		@subset :step_type .== step_type
		@subset :model .== "potts"
		@select :init :R
		@orderby :R
		unique
	end
	
	idx = [1,2,4,6,8,size(init_df,1)] # 6 inits out of ...
	plts = map(enumerate(eachrow(init_df[idx,:]))) do (i, row)
		df = @subset data begin
			:step_type .== step_type
			@byrow :init == row.init
		end
		title = "R=$(round(row.R, sigdigits=3))"
		ylabel = mod(i, 3) == 1 ? "Hamming" : ""
		xlabel = i > 3 ? "time" : ""
		legend = i == 6 ? :topleft : false
		_plot_hamming_byinit(df; title, xlabel, ylabel, legend, models=("potts",))
	end

	plot(
		plts...;
		layout=grid(2,3),
		size=(600*3, 600*2),
		bottom_margin=10mm,
		left_margin=10mm,
		xscale=:log10,
		plot_title=string(step_type),
	)
	
end

# ╔═╡ ec6704de-ff36-437b-879f-65e70eec5742
md"""
# Utils
"""

# ╔═╡ e21bff6a-0f58-41fb-9d42-f3e715cee9e7
color_gradient = cgrad(:bluesreds)

# ╔═╡ 8df3a40b-1fdb-41b2-a5d9-46acf172171b
function sequence_sub_rate(seq, model, step_type, R)
	L = size(model).L
	Q = PottsEvolver.transition_rates(seq, model, step_type)
	return sum(Q)/R*L
end

# ╔═╡ c439ea4e-1436-4137-bedb-4321e1577a18
data = let
	@load joinpath(folder, "data_concatenated.jld2") data
	@transform! data begin
		# Hamming to init sequence
		@byrow :hamming_init = map(s -> hamming(:init, s), :sequences)
		# Compute R for each init sequence
		@byrow :R = if :model=="profile"
			R = Rdict_profile[string(:step_type)]
			round(sequence_sub_rate(:init, profile, :step_type, R); sigdigits=3)
		elseif :model=="potts"
			R = Rdict_potts[string(:step_type)]
			round(sequence_sub_rate(:init, potts, :step_type, R); sigdigits=3)
		end
			
	end
end;

# ╔═╡ 1fdc8a91-44de-4266-84e6-268f81e1535e
step_types = unique(data.step_type)

# ╔═╡ 6a244b97-c719-4fc3-ba36-281c420644cc
models = unique(data.model)

# ╔═╡ ebf24bd2-0c50-4272-834c-63cbf1be3d27
plot_hamming_byinit(data)

# ╔═╡ c60df755-3359-4034-8895-62fad1fae424
data.model

# ╔═╡ 8aa22f5d-4634-4098-a92a-41415bc3ac24
function plot_hamming(data::DataFrame, model::AbstractString; kwargs...)
	# plot a global average for each step type
	df = @subset data begin
		:model .== model
		:step_type .== Symbol("gibbs")
	end
	gdf = groupby(df, :sampling_type)
	p = plot()
	for (sampling_type, subdf) in pairs(gdf)
		s = sampling_type["sampling_type"]
		tvals = first(subdf.tvals)
		mean_hamming_init = mean(subdf.hamming_init)
		plot!(
			p, tvals, mean_hamming_init; 
			label="$s",
		)
	end
	return plot!(; kwargs...)
end

# ╔═╡ 2880d99b-5eef-451c-b790-ce35f49fb865
let p = plot()
	plot_hamming(data, "potts")
	plot!(
		xlabel="time",
		xscale=:log10,
	)
end

# ╔═╡ Cell order:
# ╠═ea125b4b-ded0-46ba-9152-fc7e56caa4c4
# ╠═26d5c495-6bff-40fa-96b5-423c4393d18a
# ╠═1067f59d-954c-4d7a-93c5-b748dc13fce1
# ╠═6bbc94f7-8200-4b8a-8c98-a7dc8e7715f1
# ╠═1ff225fe-b807-4f5d-beae-fdce78ca5117
# ╠═df3b3119-be9e-4bb4-8be1-397cccd54ceb
# ╠═b8c2a1a4-5f12-4dc7-897c-27c84a5bdfa6
# ╠═c6a13c76-b8df-4f9a-93e7-bfeecc92d42b
# ╠═d478b1c2-7eb8-454d-9108-26f9baa89825
# ╠═b210aecf-66ce-41fb-b290-59633f782bfa
# ╠═b07b0db8-21db-4153-b759-fb9d7f32fa2c
# ╠═92379a49-8d5e-43b2-abcb-56ac988d673f
# ╠═c439ea4e-1436-4137-bedb-4321e1577a18
# ╠═1fdc8a91-44de-4266-84e6-268f81e1535e
# ╠═6a244b97-c719-4fc3-ba36-281c420644cc
# ╠═2880d99b-5eef-451c-b790-ce35f49fb865
# ╟─3bd22e94-88de-4a9c-998f-47954605bdd4
# ╠═ebf24bd2-0c50-4272-834c-63cbf1be3d27
# ╠═c60df755-3359-4034-8895-62fad1fae424
# ╠═074760d9-b55f-4c96-a64a-ae050d5d2190
# ╠═fb5b025a-e6d1-4534-b055-f44c588efee2
# ╠═ec6704de-ff36-437b-879f-65e70eec5742
# ╠═e21bff6a-0f58-41fb-9d42-f3e715cee9e7
# ╠═8df3a40b-1fdb-41b2-a5d9-46acf172171b
# ╠═8aa22f5d-4634-4098-a92a-41415bc3ac24
