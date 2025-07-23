### A Pluto.jl notebook ###
# v0.20.11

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

# ╔═╡ 62d83adc-6878-48c3-9b64-a8ae6a334d4f
(;L) = size(profile)

# ╔═╡ b210aecf-66ce-41fb-b290-59633f782bfa
Rdict_potts = CP.ref_families[family]["potts"]["av_sub_rate_model"]["aa"];

# ╔═╡ b07b0db8-21db-4153-b759-fb9d7f32fa2c
Rdict_profile = CP.ref_families[family]["profile"]["av_sub_rate_model"]["aa"];

# ╔═╡ 92379a49-8d5e-43b2-abcb-56ac988d673f
folder = datadir("simulated/chains", family)

# ╔═╡ a568f06e-81ce-4d22-80d0-371db21ab396
data_raw = wload(joinpath(folder, "data_concatenated.jld2"))["data"];

# ╔═╡ c439ea4e-1436-4137-bedb-4321e1577a18
data = let
	@transform data_raw @byrow begin
		# Hamming to init sequence
		:hamming_init = map(s -> hamming(:init, s), :sequences)
		# # Compute R for each init sequence
		# :R = if :model=="profile"
		# 	R = Rdict_profile[string(:step_type)]
		# 	round(sequence_sub_rate(:init, profile, :step_type, R); sigdigits=3)
		# elseif :model=="potts"
		# 	R = Rdict_potts[string(:step_type)]
		# 	round(sequence_sub_rate(:init, potts, :step_type, R); sigdigits=3)
		# end
		# Cumulated number of substitutions vs time
		:cum_subs = cumsum([x.number_substitutions for x in :info])
	end
end;

# ╔═╡ 98ea8f32-d546-4fe2-b07c-4dd62065ece4
data_R_init = let
	df = @select data :init :step_type
	unique!(df)
	@transform! df @byrow begin
		:R_profile = begin
			Ω = Rdict_profile[string(:step_type)]
			round(sequence_sub_rate(:init, profile, :step_type, Ω); sigdigits=3)
		end
		:R_potts = begin
			Ω = Rdict_potts[string(:step_type)]
			round(sequence_sub_rate(:init, potts, :step_type, Ω); sigdigits=3)
		end
	end
end;

# ╔═╡ 9e757ad5-6cf8-479e-952e-cda82bfdee96
sampling_types = unique(data.sampling_type)

# ╔═╡ 1fdc8a91-44de-4266-84e6-268f81e1535e
step_types = unique(data.step_type)

# ╔═╡ 6a244b97-c719-4fc3-ba36-281c420644cc
models = intersect(["potts", "profile"], unique(data.model)) # potts first

# ╔═╡ 3bd22e94-88de-4a9c-998f-47954605bdd4
md"""
## By init
"""

# ╔═╡ b01e9140-d6b1-4999-bc65-331a4705740f
"""
	get_init_for_plot(data, qs, model, step_type)

Utility to find interesting initial sequences. 
- `data` has three cols: `init`, `R_potts` and `R_profile`. 
- `qs` is a vector of quantiles, *i.e.* `[.1, .5, .9]` for three initial sequences including the median and two extremes. 
- `model` determines the column to use (potts or profile)

Return an array of pairs (init, R), corresponding to `qs`. 
"""
function get_init_for_plot(data, qs, model, step_type)
	df = @subset data @byrow :step_type == step_type
	col = model == "potts" ? :R_potts : :R_profile
	Rvals = quantile(df[:, col], qs)
	return map(Rvals) do R
		# find the row with init closest to R
		r = argmin(eachrow(df)) do r
			abs(r[col] - R)
		end
		(r.init, r[col])
	end
end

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
function plot_hamming_byinit__(data; kwargs...)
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

# ╔═╡ 8df3a40b-1fdb-41b2-a5d9-46acf172171b
function sequence_sub_rate(seq, model, step_type, R)
	L = size(model).L
	Q = PottsEvolver.transition_rates(seq, model, step_type)
	return sum(Q)/R*L
end

# ╔═╡ c67a9cff-d0b7-4a0f-a4a7-ecce8d48fa9f
function plot_hamming!(
	p, data::DataFrame; 
	model="potts", step_type=:glauber, sampling_type=:continuous, init=:all, 
	kwargs...
)
	df = @subset data @byrow begin
		:model == model
		:step_type == ^(step_type)
		:sampling_type == ^(sampling_type)
		init == ^(:all) || :init == init 
	end
	
	tvals = first(df.tvals)
	mean_hamming_init = mean(df.hamming_init)
	plot!(p, tvals, mean_hamming_init; kwargs...)
	return p
end

# ╔═╡ 9296dfae-65e1-450d-98e9-a993b020c6c9
function plot_hamming_byinit(
	data, data_R_init; 
	model="potts", step_type=:glauber, sampling_type=:continuous, qs=[.1, .5, .9],
	kwargs...
)
	initial_sequences = get_init_for_plot(data_R_init, qs, model, step_type)

	p = plot()
	for (init, R) in initial_sequences
		plot_hamming!(
			p, data;
			model, step_type, sampling_type, init, 
			label=R, line_z=R, seriescolor=:bluesreds, 
		)
	end
	p
end

# ╔═╡ 2f7ec33c-6e4c-454c-939c-5b86cc666b78
plot_hamming_byinit(data, data_R_init)

# ╔═╡ 7c1f6360-1a78-40ba-acc4-378d180ace3d
function plot_nsubs!(
	p, data::DataFrame; 
	model="potts", step_type=:glauber, sampling_type=:continuous, kwargs...
)
	df = @subset data @byrow begin
		:model == model
		:step_type == ^(step_type)
		:sampling_type == ^(sampling_type)
	end
	
	tvals = collect(first(df.tvals))[2:end]
	mean_nsubs = mean(df.cum_subs)
	plot!(p, tvals, mean_nsubs/L; kwargs...)
	return p
end

# ╔═╡ 6d5928e8-1751-4ec2-b751-effec3034712


# ╔═╡ 2880d99b-5eef-451c-b790-ce35f49fb865
let p = plot()
	sampling_type = :continuous
	step_type = :glauber
	for model in models
		plot_hamming!(
			p, data; 
			model, step_type, label="$model"
		)
	end

	plot!(
		xlabel="time",
		ylabel="Hamming distance", 
		# xscale=:log10, # 
		xlim=(-0.25, 20),
		ylim=(-0.05, 1.05)
	)
end

# ╔═╡ ed6a569e-ab75-4ec5-896c-59b5a20f311a
let p = plot()
	sampling_type = :continuous
	step_type = :glauber
	for model in models
		plot_nsubs!(
			p, data; 
			model, step_type, label="$model - $(step_type)"
		)
	end

	plot!(
		xlabel="time",
		ylabel="number of substitutions",
	)
end

# ╔═╡ 65e9f946-1ecd-4013-a0b2-abc14aea71fe
md"""
## Functions
"""

# ╔═╡ cac85684-5bda-4ed2-9a35-a82e6d56cf63
function softmax_over_columns(matrix)
    # Subtract the maximum for numerical stability
    max_vals = maximum(matrix, dims=1)
    exp_matrix = exp.(matrix .- max_vals)

    # Compute the sum along each column
    sum_exp = sum(exp_matrix, dims=1)

    # Compute the softmax
    softmax_matrix = exp_matrix ./ sum_exp

    return softmax_matrix
end

# ╔═╡ efdd90b0-5d22-4bc3-a1fb-713c6e737bef
π_eq = softmax_over_columns(profile.h);

# ╔═╡ c599ac04-9c0f-4a26-81ce-f43337857eff
hamming_max = sum(eachcol(π_eq)) do p
	1 - sum(x -> x^2, p)
end / L

# ╔═╡ c423314f-4220-460a-b499-d517e400cf9e


# ╔═╡ Cell order:
# ╠═ea125b4b-ded0-46ba-9152-fc7e56caa4c4
# ╠═26d5c495-6bff-40fa-96b5-423c4393d18a
# ╟─1067f59d-954c-4d7a-93c5-b748dc13fce1
# ╠═6bbc94f7-8200-4b8a-8c98-a7dc8e7715f1
# ╠═1ff225fe-b807-4f5d-beae-fdce78ca5117
# ╠═df3b3119-be9e-4bb4-8be1-397cccd54ceb
# ╠═b8c2a1a4-5f12-4dc7-897c-27c84a5bdfa6
# ╠═c6a13c76-b8df-4f9a-93e7-bfeecc92d42b
# ╠═d478b1c2-7eb8-454d-9108-26f9baa89825
# ╠═62d83adc-6878-48c3-9b64-a8ae6a334d4f
# ╠═efdd90b0-5d22-4bc3-a1fb-713c6e737bef
# ╠═c599ac04-9c0f-4a26-81ce-f43337857eff
# ╠═b210aecf-66ce-41fb-b290-59633f782bfa
# ╠═b07b0db8-21db-4153-b759-fb9d7f32fa2c
# ╠═92379a49-8d5e-43b2-abcb-56ac988d673f
# ╠═a568f06e-81ce-4d22-80d0-371db21ab396
# ╠═c439ea4e-1436-4137-bedb-4321e1577a18
# ╠═98ea8f32-d546-4fe2-b07c-4dd62065ece4
# ╠═9e757ad5-6cf8-479e-952e-cda82bfdee96
# ╠═1fdc8a91-44de-4266-84e6-268f81e1535e
# ╠═6a244b97-c719-4fc3-ba36-281c420644cc
# ╟─3bd22e94-88de-4a9c-998f-47954605bdd4
# ╠═9296dfae-65e1-450d-98e9-a993b020c6c9
# ╠═2f7ec33c-6e4c-454c-939c-5b86cc666b78
# ╟─b01e9140-d6b1-4999-bc65-331a4705740f
# ╠═074760d9-b55f-4c96-a64a-ae050d5d2190
# ╠═fb5b025a-e6d1-4534-b055-f44c588efee2
# ╟─ec6704de-ff36-437b-879f-65e70eec5742
# ╠═8df3a40b-1fdb-41b2-a5d9-46acf172171b
# ╠═c67a9cff-d0b7-4a0f-a4a7-ecce8d48fa9f
# ╠═7c1f6360-1a78-40ba-acc4-378d180ace3d
# ╠═6d5928e8-1751-4ec2-b751-effec3034712
# ╟─2880d99b-5eef-451c-b790-ce35f49fb865
# ╠═ed6a569e-ab75-4ec5-896c-59b5a20f311a
# ╟─65e9f946-1ecd-4013-a0b2-abc14aea71fe
# ╠═cac85684-5bda-4ed2-9a35-a82e6d56cf63
# ╠═c423314f-4220-460a-b499-d517e400cf9e
