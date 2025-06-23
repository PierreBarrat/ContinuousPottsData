### A Pluto.jl notebook ###
# v0.20.8

using Markdown
using InteractiveUtils

# ╔═╡ aaeb9902-8d4a-4a36-b9ef-cb8af86e340a
begin
	using Revise
	using DrWatson
	quickactivate(@__DIR__, "ContinuousPotts")
end

# ╔═╡ d214d1d5-db83-424c-92a0-e820f27f55f0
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

# ╔═╡ 51512781-32f8-4278-918a-c6fb1b04e8e8
begin
	include(joinpath(homedir(), ".julia/config/plot_defaults.jl"))
	Plots.default(; pubfig(18)...)
end

# ╔═╡ 341d79ab-e378-4a23-a218-35e05a24cf97
md"""
# Setup
"""

# ╔═╡ 1c3727ec-cea9-463e-b8ec-0b4e291050f2
mm = Plots.PlotMeasures.mm

# ╔═╡ f82f078c-5b3a-4e3b-8d30-da0510881fc2
folder_figures = plotsdir("misc")

# ╔═╡ 2fc53afb-5c98-430d-a2db-f685526dac55
family = "PF00072"

# ╔═╡ 39010046-6b2f-4334-b4ec-105fc0b05ee6
potts = CP.load_model(family=(family, "potts"));

# ╔═╡ 4817dcaa-070a-4d57-958a-cec2a147cd51
profile = CP.load_model(family=(family, "profile"));

# ╔═╡ c03d05b9-3fd7-4a52-805f-8f3035abf47d
Rdict_potts = CP.ref_families[family]["potts"]["av_sub_rate_model"]["aa"];

# ╔═╡ 9eb49479-c2e9-4f5c-b252-4368739a8941
Rdict_profile = CP.ref_families[family]["profile"]["av_sub_rate_model"]["aa"];

# ╔═╡ ac694b6a-1f4e-4eba-a0ee-53ee46c6c08e
folder = datadir("simulated/chains", family)

# ╔═╡ 092c6d1f-ade9-4521-b03f-766e67e2ccc6
sampling_type = :continuous

# ╔═╡ 485fdb12-3872-4b05-bc51-838158b3b22c
md"""
## Trajectories: each model/step-stype
"""

# ╔═╡ 79de9cff-a4a0-49cc-ad6b-1c9842e23710
md"""
## Average trajectory for each step-type
"""

# ╔═╡ 5fc23099-4d8c-4975-842e-88e1ee715582
md"""
## Average trajectory: Potts vs profile
"""

# ╔═╡ f38014e8-576e-4111-a040-84caa0c9ef34
md"""
## Trajectory from particular inits: Potts vs profile
"""

# ╔═╡ 9e7fcdac-c970-4011-aea1-734288e314b4
function _plot_hamming_byinit(df; kwargs...)
	p = plot()
	for model in ("profile", "potts")
		subdf = @subset df :model .== model
		tvals = first(subdf.tvals)
		av_hamming = mean(subdf.hamming_init)
		plot!(
			tvals, av_hamming; label=model, kwargs...
		)
	end
	p
end

# ╔═╡ d02c2227-750a-4b11-b708-c47de65ddcbb
function plot_hamming_byinit(data, step_type::Symbol; kwargs...)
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
		_plot_hamming_byinit(df; title, xlabel, ylabel)
	end

	plot(
		plts...;
		layout=grid(2,3),
		size=(500*3, 500*2),
		bottom_margin=10mm,
		left_margin=10mm,
		xscale=:log10,
		plot_title=string(step_type),
	)
	
end

# ╔═╡ e03d688d-9981-43a7-8317-dc3dc13fbb14
md"""
# Utils
"""

# ╔═╡ d2c7aed1-9d74-49dc-a82c-e43c127dc6b5
function get_color_dict(C::ColorGradient, values)
	scaled_values = (values .- minimum(values))/(maximum(values)-minimum(values))
	return Dict(v => C[sv] for (sv, v) in zip(scaled_values, values))
end

# ╔═╡ dded4396-370a-48a5-8a52-3a08e315e2a1
function plot_hamming(data::DataFrame, step_type::Symbol; kwargs...)
	# plot a global average for each step type
	df = @subset data begin
		:step_type .== step_type
	end
	gdf = groupby(df, :model)
	p = plot()
	for (model, subdf) in pairs(gdf)
		m = model["model"]
		tvals = first(subdf.tvals)
		mean_hamming_init = mean(subdf.hamming_init)
		plot!(
			p, tvals, mean_hamming_init; 
			label="$m",
		)
	end
	return plot!(; kwargs...)
end

# ╔═╡ fe46d791-ba5e-4a18-8808-461d603fdab3
function plot_hamming(data::DataFrame, model::AbstractString; kwargs...)
	# plot a global average for each step type
	df = @subset data begin
		:model .== model
	end
	gdf = groupby(df, :step_type)
	p = plot()
	for (step_type, subdf) in pairs(gdf)
		s = step_type["step_type"]
		tvals = first(subdf.tvals)
		mean_hamming_init = mean(subdf.hamming_init)
		plot!(
			p, tvals, mean_hamming_init; 
			label="$s",
		)
	end
	return plot!(; kwargs...)
end

# ╔═╡ 42b911cd-8a27-4a72-baee-d3ba3c8b3e66
color_gradient = cgrad(:bluesreds)

# ╔═╡ 2c5a3091-4e8c-4777-a193-a21d375e4afc
function add_colorbar(p, scale)
	l = @layout [a{0.98w} b]
	cbar = heatmap(
		rand(2,2); 
		clims=extrema(scale), 
		framestyle=:none, 
		c=color_gradient, 
		cbar=true, 
		lims=(-1, 0) # for the actual data not to appear (rand(2,2) is in [0,1])
	)
	return plot(p, cbar, layout=l)
end

# ╔═╡ 41626fc8-8962-4372-84ca-56df4647be48
function plot_hamming(data::DataFrame, step_type, model; cbar=false, kwargs...)
	df = @subset data begin
		:step_type .== step_type
		:model .== model
	end
	gdf = groupby(df, :init)
	
	Rcolors = get_color_dict(color_gradient, df.R)
	
	p = plot()
	# Line for each init
	for subdf in gdf
		mean_hamming_init = mean(subdf.hamming_init)
		R = round(first(subdf.R), sigdigits=3)
		tvals = first(subdf.tvals)
		plot!(
			p, tvals, mean_hamming_init; 
			label="", color=Rcolors[R], alpha=.5, linewidth=3,
		)
	end
	
	# Global average
	tvals = first(df.tvals)
	mean_hamming_init = mean(df.hamming_init)
	plot!(
		p, tvals, mean_hamming_init; 
		label="", line=(6, :black),
	)

	# kwargs...
	plot!(;kwargs...)
	# add colorbar
	if cbar
		p = add_colorbar(p, df.R)
	end

	return p
end

# ╔═╡ 50798245-37a3-44a6-b489-55c23b222f24
function sequence_sub_rate(seq, model, step_type, R)
	L = size(model).L
	Q = PottsEvolver.transition_rates(seq, model, step_type)
	return sum(Q)/R*L
end

# ╔═╡ daaaa435-bf7c-46c7-ac13-44aaf5287cfa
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
	@subset! data :sampling_type.==sampling_type
end;

# ╔═╡ d70f04c5-c4f8-495e-b699-f9d6fcc29d71
data.sampling_type

# ╔═╡ a6e5b5ab-cc3d-484d-b3c9-779c471e4a1a
step_types = filter!(in([:glauber, :gibbs]), unique(data.step_type))

# ╔═╡ 953d92fe-0e10-4875-9d19-b19ded5a4b38
step_types

# ╔═╡ bca22d9f-6e89-4765-be97-07ab57d55fdd
models = unique(data.model)

# ╔═╡ 35b3c029-9064-4e07-bc26-f91a3b4d70fb
let
	layout = grid(length(models), length(step_types))

	plts = map(Iterators.product(1:length(step_types), 1:length(models))) do (s, m)
		xlabel = m == length(models) ? "time" : ""
		ylabel = s == 1 ? "Hamming" : ""
		S = uppercasefirst(string(step_types[s]))
		M = uppercasefirst(models[m])
		plot_hamming(
			data, step_types[s], models[m];
			xlabel,
			ylabel,
			ylim=(-0.025, 1.025),
			title="$S - $M",
			xscale=:log10,
		)
	end
	p = plot(
		plts...;
		layout,
		size=(600*length(step_types), 600*length(models)),
		bottom_margin=10mm,
		left_margin=10mm,
	)

	savefig(p, joinpath(folder_figures, "hamming_vs_time_all_models_steptypes.png"))
	p
end

# ╔═╡ ae586c99-232e-4f2e-8df3-3a9ed8611a9f
first(eachrow(data)).tvals

# ╔═╡ 840f6af7-6f5f-45b2-be51-c6674be51193
let
	layout = grid(1, length(models))

	plts = map(1:length(models)) do m
		xlabel = "time"
		ylabel = m == 1 ? "Hamming" : ""
		M = uppercasefirst(models[m])
		plot_hamming(
			data, models[m];
			xlabel,
			ylabel,
			ylim=(-0.025, 1.025),
			title="$M",
			xscale=:log10,
			legend=:topleft,
		)
	end
	p = plot(
		plts...;
		layout,
		size=(1000, 500),
		bottom_margin=10mm,
		left_margin=10mm,
	)

	# savefig(p, joinpath(folder_figures, "hamming_vs_time_all_models_steptypes.png"))
	p
end

# ╔═╡ c2caa11d-e7ab-4ee3-8a1e-3aeb5d9db11e
let
	layout = grid(1, length(step_types))

	plts = map(1:length(step_types)) do s
		xlabel = "time"
		ylabel = s == 1 ? "Hamming" : ""
		S = uppercasefirst(string(step_types[s]))
		plot_hamming(
			data, step_types[s];
			xlabel,
			ylabel,
			ylim=(-0.025, 1.025),
			title="$S",
			xscale=:log10,
			legend=:topleft,
			gridalpha=1,
		)
	end
	p = plot(
		plts...;
		layout,
		size=(500*length(step_types), 500),
		bottom_margin=16mm,
		left_margin=10mm,
	)

	# savefig(p, joinpath(folder_figures, "hamming_vs_time_all_models_steptypes.png"))
	p
end

# ╔═╡ 8ba02c8f-310a-4a2f-ac1d-b90679824f19
plot_hamming_byinit(data, :glauber)

# ╔═╡ 76074e57-36a2-475b-8f92-4bb892351400
plot_hamming(data, :gibbs, "potts")

# ╔═╡ adedf90a-b683-4903-aa95-bf67ec09f356
let
	step_type = :gibbs
	model = "potts"

	df = @subset data begin
		:step_type .== step_type
		:model .== model
	end
	df
	# gdf = groupby(df, :init)
	# for subdf in gdf
	# 	@info map(length, subdf.hamming_init)
	# 	mean(subdf.hamming_init)
	# end
end

# ╔═╡ 9eb5332f-82f3-4f5f-8de4-a4dfa8425b31
collect(get_color_dict(color_gradient, data.R))

# ╔═╡ Cell order:
# ╠═aaeb9902-8d4a-4a36-b9ef-cb8af86e340a
# ╠═d214d1d5-db83-424c-92a0-e820f27f55f0
# ╟─341d79ab-e378-4a23-a218-35e05a24cf97
# ╠═51512781-32f8-4278-918a-c6fb1b04e8e8
# ╠═1c3727ec-cea9-463e-b8ec-0b4e291050f2
# ╠═f82f078c-5b3a-4e3b-8d30-da0510881fc2
# ╠═2fc53afb-5c98-430d-a2db-f685526dac55
# ╠═39010046-6b2f-4334-b4ec-105fc0b05ee6
# ╠═4817dcaa-070a-4d57-958a-cec2a147cd51
# ╠═c03d05b9-3fd7-4a52-805f-8f3035abf47d
# ╠═9eb49479-c2e9-4f5c-b252-4368739a8941
# ╠═ac694b6a-1f4e-4eba-a0ee-53ee46c6c08e
# ╠═daaaa435-bf7c-46c7-ac13-44aaf5287cfa
# ╠═d70f04c5-c4f8-495e-b699-f9d6fcc29d71
# ╠═a6e5b5ab-cc3d-484d-b3c9-779c471e4a1a
# ╠═bca22d9f-6e89-4765-be97-07ab57d55fdd
# ╠═092c6d1f-ade9-4521-b03f-766e67e2ccc6
# ╟─485fdb12-3872-4b05-bc51-838158b3b22c
# ╟─35b3c029-9064-4e07-bc26-f91a3b4d70fb
# ╠═ae586c99-232e-4f2e-8df3-3a9ed8611a9f
# ╠═953d92fe-0e10-4875-9d19-b19ded5a4b38
# ╟─79de9cff-a4a0-49cc-ad6b-1c9842e23710
# ╟─840f6af7-6f5f-45b2-be51-c6674be51193
# ╟─5fc23099-4d8c-4975-842e-88e1ee715582
# ╟─c2caa11d-e7ab-4ee3-8a1e-3aeb5d9db11e
# ╟─f38014e8-576e-4111-a040-84caa0c9ef34
# ╠═d02c2227-750a-4b11-b708-c47de65ddcbb
# ╠═9e7fcdac-c970-4011-aea1-734288e314b4
# ╠═8ba02c8f-310a-4a2f-ac1d-b90679824f19
# ╟─e03d688d-9981-43a7-8317-dc3dc13fbb14
# ╠═d2c7aed1-9d74-49dc-a82c-e43c127dc6b5
# ╠═dded4396-370a-48a5-8a52-3a08e315e2a1
# ╠═fe46d791-ba5e-4a18-8808-461d603fdab3
# ╠═76074e57-36a2-475b-8f92-4bb892351400
# ╠═adedf90a-b683-4903-aa95-bf67ec09f356
# ╠═41626fc8-8962-4372-84ca-56df4647be48
# ╠═9eb5332f-82f3-4f5f-8de4-a4dfa8425b31
# ╠═2c5a3091-4e8c-4777-a193-a21d375e4afc
# ╠═42b911cd-8a27-4a72-baee-d3ba3c8b3e66
# ╠═50798245-37a3-44a6-b489-55c23b222f24
