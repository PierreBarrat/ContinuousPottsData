### A Pluto.jl notebook ###
# v0.20.13

using Markdown
using InteractiveUtils

# ╔═╡ 96bdde75-8de2-4283-829a-1b8c2027a35b
begin
	using Revise
	using DrWatson
	quickactivate(@__DIR__, "ContinuousPotts")
end

# ╔═╡ 3737cd64-18e0-4fe1-bbd0-ab3b96e2343b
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

# ╔═╡ c9ea67e4-74ec-4b32-8ac8-68490bba434e
include(joinpath(homedir(), ".julia/config/plot_defaults.jl"))

# ╔═╡ a751267f-4f76-433a-9f93-48ceedb36913
mm = Plots.PlotMeasures.mm

# ╔═╡ ebd77216-844a-48b3-9eed-90a6edfc4797
Plots.default(; pubfig(18)...)

# ╔═╡ 5da949b4-e4e0-47fc-865f-e10aef0a51b1
"""
	sequence_sub_rate(seq, model, step_type, Ω)
"""
function sequence_sub_rate(seq, model, step_type, Ω)
	L = size(model).L
	Q = PottsEvolver.transition_rates(seq, model, step_type)
	return round(sum(Q)/Ω*L; sigdigits=3)
end

# ╔═╡ 5c2c5fd9-6b21-43ef-ae77-dcbabc479f59
"""
	load_models_and_data(datafile)

Return `(data, data_R_init)`. 
"""
function load_models_and_data(datafile)
	@unpack data, data_R_init = wload(datafile)
	return data, data_R_init
end

# ╔═╡ f0f8f1d9-8f4f-463d-a823-e922b9234ffa
"""
	plot_hamming!(
		p, data::DataFrame; 
		model="potts", step_type=:glauber, sampling_type=:continuous, init=:all, 
		kwargs... # passed to plot
	)
"""
function plot_hamming!(
	p, data::AbstractDataFrame; 
	model="potts", step_type=:glauber, init=:all, 
	kwargs...
)
	df = @subset data @byrow begin
		:model == model
		:step_type == ^(step_type)
		init == ^(:all) || :init == init 
	end
	
	tvals = first(df.tvals)
	mean_hamming_init = mean(df.hamming_init)
	plot!(p, tvals, mean_hamming_init; kwargs...)
	return p
end

# ╔═╡ cb8904b6-9cb7-45d3-90b1-4661bb6ad614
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
	data = @transform data @byrow :context = get_quantile_name(:R_potts)
	data = sort(data, :R_potts)

	L = length(first(data.init))
	
	p = plot()
	gdf = groupby(data, [:context])
	for df in gdf
		R = round(mean(df.R_potts)/L; sigdigits=2)
		context = first(df.context)
		plot_hamming!(
			p, df;
			model="potts", step_type, 
			label="$context - <R>=$(round(R; sigdigits=2))", 
			line_z=R, 
			seriescolor=:bluesreds, 
		)
	end
	hline!([Hmax], line=(:black, :dash), label="")
	plot!(; kwargs...)
	p
end

# ╔═╡ 1066f3a9-a2a7-4318-8a6b-a81af6c546e3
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

# ╔═╡ cc557185-dd63-4eaf-be22-5b04d83e7080
function do_figure(family, step_type)
	# reading data
	datafile = datadir(
		"simulated/chains", 
		"$(family)_potts_longterm", 
		"data_summarized.jld2"
	)
	data, data_R_init = load_models_and_data(datafile)
	
	@subset! data @byrow :step_type == step_type
	@subset! data_R_init @byrow :step_type == step_type
	@select!(data_R_init, :init, :R_potts) 
	data = innerjoin(data_R_init, data, on=:init)
	
	# av distance from nat. sequences to init. 
	Hmax = av_sequence_distance(family, data)

	# plot
	p = plot_hamming_byinit(
		data; Hmax
	)
	plot!(
		xlabel="time", 
		ylabel="sequence divergence",
		xscale=:log10, 
		xticks=[.01, .1, 1, 10, 100, 1000],
		gridalpha=0.1,
		dpi=200, 
		ylim=(-0.025, 1.025),
		colorbar=false,
		
	)
end

# ╔═╡ e05eb873-bcca-44e6-875b-6b35ea273bb0
for family in ["PF00072", "PF13354"]
	step_type = :glauber
	p = do_figure(family, step_type)
	savefig(
		p, plotsdir("article/SI", "hamming_vs_time_longterm_$(family).pdf")
	)
end

# ╔═╡ 4725da6f-0684-4892-a709-a1bfb688b227
plotsdir()

# ╔═╡ 08f4d711-15aa-465b-b2a2-432ba8ce109d
do_figure("PF00072", :glauber)

# ╔═╡ 1813a6b7-f0a4-48a8-878a-19cafa37a193


# ╔═╡ 751904d3-7ba2-4c08-9acc-dcba8667d6df


# ╔═╡ Cell order:
# ╠═96bdde75-8de2-4283-829a-1b8c2027a35b
# ╠═3737cd64-18e0-4fe1-bbd0-ab3b96e2343b
# ╠═c9ea67e4-74ec-4b32-8ac8-68490bba434e
# ╠═a751267f-4f76-433a-9f93-48ceedb36913
# ╠═ebd77216-844a-48b3-9eed-90a6edfc4797
# ╟─5da949b4-e4e0-47fc-865f-e10aef0a51b1
# ╟─5c2c5fd9-6b21-43ef-ae77-dcbabc479f59
# ╠═f0f8f1d9-8f4f-463d-a823-e922b9234ffa
# ╠═cb8904b6-9cb7-45d3-90b1-4661bb6ad614
# ╠═1066f3a9-a2a7-4318-8a6b-a81af6c546e3
# ╠═cc557185-dd63-4eaf-be22-5b04d83e7080
# ╠═e05eb873-bcca-44e6-875b-6b35ea273bb0
# ╠═4725da6f-0684-4892-a709-a1bfb688b227
# ╠═08f4d711-15aa-465b-b2a2-432ba8ce109d
# ╠═1813a6b7-f0a4-48a8-878a-19cafa37a193
# ╠═751904d3-7ba2-4c08-9acc-dcba8667d6df
