### A Pluto.jl notebook ###
# v0.20.16

using Markdown
using InteractiveUtils

# ╔═╡ c44ae1e9-4441-47d4-a899-de0aea381ed9
begin
	using Revise
	using DrWatson
	quickactivate(@__DIR__, "ContinuousPotts")
end

# ╔═╡ ede54df8-c4d6-4bde-9c6b-8f3f3a14e667
begin
	using BioSequenceMappings
	using Chain
	using ContinuousPotts
	using DataFrames, DataFramesMeta
	using LaTeXStrings
	using PottsEvolver
	using StatsPlots
	using StatsBase
end

# ╔═╡ 4d3dc6af-b54c-496f-b9cf-b70b2ef5fef7
"""
	sequence_sub_rate(seq, model, step_type, Ω)
"""
function sequence_sub_rate(seq, model, step_type, Ω)
	L = size(model).L
	Q = PottsEvolver.transition_rates(seq, model, step_type)
	return round(sum(Q)/Ω*L; sigdigits=3)
end

# ╔═╡ 0d62fb18-304c-420f-9e18-0ccfc69174dd
"""
	load_models_and_data(family, label="")

Return `(data, data_R_init)`. 
"""
function load_models_and_data(datafile)
	@unpack data, data_R_init = wload(datafile)
	return data, data_R_init
end

# ╔═╡ 249e3e80-7f44-4917-8eac-31a855eab686
"""
	plot_nsubs!(
		p, data::DataFrame; 
		model="potts", step_type=:glauber, sampling_type=:continuous, 
		kwargs... # passed to plot
	)	
"""
function plot_nsubs!(
	p, data::DataFrame; 
	model="potts", step_type=:glauber, sampling_type=:continuous, kwargs...
)
	L = length(first(data.init))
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

# ╔═╡ 2e76de8e-0584-4d9b-8078-46241cd1482d
"""
	plot_hamming!(
		p, data::DataFrame; 
		model="potts", step_type=:glauber, sampling_type=:continuous, init=:all, 
		kwargs... # passed to plot
	)
"""
function plot_hamming!(
	p, data::AbstractDataFrame; 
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

# ╔═╡ 3ea58c1f-4214-4a56-be7e-0c78ac6f94d8
"""
	get_init_for_plot(family, step_type)
"""
function get_init_for_plot(family, step_type)
	# In the simulation I use glauber in all cases to pick the slow/fast regimes
	# step_type here should likely be glauber

	# read the interesting inits for this family
	dat_init = wload(datadir("initial_sequences", family, "initial_sequences.jld2"))
	return initial_sequences = dat_init[string(step_type)]
end

# ╔═╡ e4eb9d60-8e3f-4b35-b097-7eeee168ca3d
# ╠═╡ disabled = true
#=╠═╡
data_tmp = let
	family = "PF00072"
	step_type = :glauber
	sampling_type = :continuous 
	models=["potts", "profile"]
	
	datafile = datadir("simulated/chains", family, "data_summarized.jld2")
	data, data_R_init = load_models_and_data(datafile)
	@subset! data @byrow :step_type == step_type
	@subset! data_R_init @byrow :step_type == step_type
	@select!(data_R_init, :init, :R_potts) 
	data = innerjoin(data_R_init, data, on=:init)
	
end;
  ╠═╡ =#

# ╔═╡ 55015f06-a773-40f1-8086-6bb4a85e1b14
# ╠═╡ disabled = true
#=╠═╡
let 
	step_type = :glauber
	sampling_type = :continuous 
	models=["potts", "profile"]
	
	quantiles = [.33, .66, 1.]
	quantile_names=["slow contexts", "intermediate", "fast contexts"]
	Rquantiles = quantile(data_tmp.R_potts, quantiles)
	get_quantile_name(R) = for (name, Rq) in zip(quantile_names, Rquantiles)
		if R <= Rq
			return name
		end
	end
	data = @transform data_tmp @byrow :context = get_quantile_name(:R_potts)
	
	p = plot()
	gdf = groupby(data, [:context])
	for df in gdf
		R = round(mean(df.R_potts); sigdigits=3)
		if "potts" in models
			plot_hamming!(
				p, df;
				model="potts", step_type, sampling_type, 
				label="R=$R", line_z=R, seriescolor=:bluesreds, 
			)
		end
		if "profile" in models
			plot_hamming!(
				p, df;
				model="profile", step_type, sampling_type, 
				label="", 
				line_z=R, 
				seriescolor=:bluesreds, 
				line=(:dash),
				colorbar=false, 
			)
		end
	end
	p
end
  ╠═╡ =#

# ╔═╡ c58c06c4-f80f-402f-b4c0-5f22bf546c58
"""
	plot_hamming_byinit(
		data, data_R_init; 
		model="potts", step_type=:glauber, sampling_type=:continuous, 
		qs=[.1, .5, .9], kwargs...
	)
"""
function plot_hamming_byinit(
	data; 
	step_type=:glauber, 
	sampling_type=:continuous, 
	models=["potts", "profile"],
	Hmax=missing, 
	kwargs...
)
	quantiles = [.33, .66, 1.]
	quantile_names=["slow contexts", "intermediate", "fast contexts"]
	Rquantiles = quantile(data.R_potts, quantiles)
	get_quantile_name(R) = for (name, Rq) in zip(quantile_names, Rquantiles)
		if R <= Rq
			return name
		end
	end
	@transform! data @byrow :context = get_quantile_name(:R_potts)

	L = length(first(data.init))
	
	p = plot()
	gdf = groupby(data, [:context])
	for df in gdf
		R = round(mean(df.R_potts)/L; sigdigits=2)
		context = first(df.context)
		if "potts" in models
			plot_hamming!(
				p, df;
				model="potts", step_type, sampling_type, 
				label="$context - " * L"\langle R \rangle=%$R", line_z=R, seriescolor=:bluesreds, 
			)
		end
		if "profile" in models
			plot_hamming!(
				p, df;
				model="profile", step_type, sampling_type, 
				label="", 
				line_z=R, 
				seriescolor=:bluesreds, 
				line=(:dash),
				colorbar=false, 
			)
		end
	end
	hline!([Hmax], line=(:black, :dash), label="")
	plot!(; kwargs...)
	p
end

# ╔═╡ 975c74da-a0e5-48f7-9e22-a8a4669c942d
"""
	av_sequence_distance(family, data)
"""
function av_sequence_distance(family::AbstractString, data)
	fastafile = projectdir(CP.ref_families[family]["alignment"])
	aln = BioSequenceMappings.read_fasta(fastafile)

	# down sampling
	M = 10_000
	if size(aln, 2) > M
		aln = BioSequenceMappings.subsample_random(aln, M)
	end
	M = size(aln, 2)

	inits = unique(data.init)
	return mean(inits) do init
		mean(s -> hamming(s, init.seq), aln)
	end
end

# ╔═╡ 3d3957ee-d992-477e-b273-8849571250d9
begin
	function make_hamming_v_time_plots(
		data::DataFrame; 
		step_type=:glauber, 
		models=["potts", "profile"], 
		Hmax=missing, 
	)
		plt_by_init = plot_hamming_byinit(
			data;
			step_type, models,
			xlabel="time", 
			ylabel="Hamming distance",
			ylim=(-0.025, 1.025),
			legend=:bottomright,
		)
	
		plt_hamming = let p = plot()
			sampling_type = :continuous
			for model in models
				plot_hamming!(
					p, data; 
					model, step_type, label="$model"
				)
			end
			hline!([Hmax], line=(:black, :dash), label="")
			plot!(
				xlabel="time",
				ylabel="Hamming distance", 
				# xscale=:log10, # 
				xlim=(-0.25, 20),
				ylim=(-0.05, 1.05),
				legend=:bottomright,
			)
		end
		plt_nsub = let p = plot()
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
		
		return plt_hamming, plt_nsub, plt_by_init
	end

	function make_hamming_v_time_plots(
		datafile::AbstractString; step_type, kwargs... 
	)
		family = match(r"PF\d\d\d\d\d", datafile)
		family = if isnothing(family)
			error("Could not parse family name from path $datafile")
		else
			string(family.match)
		end
		
		data, data_R_init = load_models_and_data(datafile)
		@subset! data @byrow :step_type == step_type
		@subset! data_R_init @byrow :step_type == step_type
		@select!(data_R_init, :init, :R_potts) 
		data = innerjoin(data_R_init, data, on=:init)

		Hmax = av_sequence_distance(family, data) # family should be parsed from the name of datafile...
		return make_hamming_v_time_plots(
			data; 
			Hmax, step_type, kwargs...
		)
	end
end

# ╔═╡ 28fb4308-0e3d-4aa6-875d-1793bb456ef8
# ╠═╡ skip_as_script = true
#=╠═╡
let 
	# family = "PF00072"
	# step_type = :glauber

	# datafile = datadir("simulated/chains", family, "data_summarized.jld2")
	# make_hamming_v_time_plots(datafile; step_type)

	# data, data_R_init = load_models_and_data(datafile)
	# @subset! data @byrow :step_type == step_type
	# @subset! data_R_init @byrow :step_type == step_type
	# @select!(data_R_init, :init, :R_potts) 
	# data = innerjoin(data_R_init, data, on=:init)
end
  ╠═╡ =#

# ╔═╡ 558ebef6-b01a-4b3d-b344-02196e962a38
function main(family)
	datafile = datadir("simulated/chains", family, "data_summarized.jld2")
	@info "Testing the script with settings" family datafile

	data, data_R_init = load_models_and_data(datafile)
	Hmax = av_sequence_distance("PF00072", data)

	return make_hamming_v_time_plots(
		data; models=["potts", "profile"], Hmax,
	)
end

# ╔═╡ Cell order:
# ╠═c44ae1e9-4441-47d4-a899-de0aea381ed9
# ╠═ede54df8-c4d6-4bde-9c6b-8f3f3a14e667
# ╠═4d3dc6af-b54c-496f-b9cf-b70b2ef5fef7
# ╟─0d62fb18-304c-420f-9e18-0ccfc69174dd
# ╟─249e3e80-7f44-4917-8eac-31a855eab686
# ╠═2e76de8e-0584-4d9b-8078-46241cd1482d
# ╠═3ea58c1f-4214-4a56-be7e-0c78ac6f94d8
# ╠═e4eb9d60-8e3f-4b35-b097-7eeee168ca3d
# ╠═55015f06-a773-40f1-8086-6bb4a85e1b14
# ╠═c58c06c4-f80f-402f-b4c0-5f22bf546c58
# ╟─975c74da-a0e5-48f7-9e22-a8a4669c942d
# ╠═3d3957ee-d992-477e-b273-8849571250d9
# ╠═28fb4308-0e3d-4aa6-875d-1793bb456ef8
# ╠═558ebef6-b01a-4b3d-b344-02196e962a38
