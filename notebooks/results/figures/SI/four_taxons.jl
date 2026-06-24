### A Pluto.jl notebook ###
# v0.20.21

using Markdown
using InteractiveUtils

# ╔═╡ bbdbe136-3bc5-44e4-8488-a5812585707e
begin
	using DrWatson
	quickactivate(@__DIR__, "ContinuousPotts")
end

# ╔═╡ a9104969-fa52-49c2-bf44-b105dc0e0f1d
begin
	using Chain
	using CSV
	using DataFrames, DataFramesMeta
	using FASTX
	using Glob
	using Logging
	using StatsBase
	using StatsPlots
	using TreeTools
end

# ╔═╡ ef609fe6-74fa-43b2-a7a7-d5a20b3d2d99
include(joinpath(homedir(), ".julia/config/plot_defaults.jl"))

# ╔═╡ afcf9832-ac93-4620-9e92-99f7937845e5
Plots.default(; pubfig(20)...)

# ╔═╡ 705cf19b-bbd5-41f1-90f7-dbcf4951af25
# sim_folder = datadir("simulated/four-taxon/default/simulations")
# sim_folder = datadir("simulated/four-taxon/model-finder/simulations")
sim_folder = datadir("simulated/four-taxon/model-finder-lintime-oner/simulations")

# ╔═╡ ee6a1c1b-8148-47c3-92b0-064d7f3db502
gt_tree = let
	files = glob([r".*", r"true_tree.nwk"], sim_folder)
	read_tree(first(files))
end

# ╔═╡ 09482d35-e747-49b5-b9d9-2bf6b0cfc4d2
gt_tree_SL = SplitList(gt_tree)

# ╔═╡ a183c5e0-d439-46e8-837d-e8f7644f42f1
Tmin = 0.1 # useless to look at very small times

# ╔═╡ 17aa1288-c9c7-4cca-ba18-51d6680ec4bd
function retrieve_trees()
	# files = glob([Regex("q$(q).*$(sim)"), r"fasta"], sim_folder)
	files = glob([r".*", r"treefile"], sim_folder) # only iqtree-inferred
	@info length(files)
	dat = []
	for file in files
		# parse parameters
		_, params, _ = parse_savename(splitpath(file)[end-1])
		@unpack T, init, r, simulator = params
		quantile = parse(Int, init[2:end])
		T < Tmin && continue
		
		# read tree
		tree = read_tree(file)
        with_logger(ConsoleLogger(Error)) do
			root!(tree; method=:model, model=gt_tree)
		end
		topo = (SplitList(tree) == gt_tree_SL)
		
		tup = (; T, quantile, simulator, r, topo, tree)
		push!(dat, tup)
	end
	return DataFrame(dat)
end

# ╔═╡ 035add10-3b6e-48fe-99c0-79042ac65806
data = retrieve_trees()

# ╔═╡ 1bd26901-4856-4993-8e03-b54b963ade32
q_vals = data.quantile |> unique |> sort

# ╔═╡ 128a2cf7-a95e-4b77-8476-94fca538fa19
simulators = ["alisim", "profile", "potts"]

# ╔═╡ dfcb8603-bdea-40b4-8f0a-3a41b7595228
q_colors = let
	pal = palette(:bluesreds, length(q_vals))
	Dict((q => pal[i]) for (i, q) in enumerate(q_vals))
end

# ╔═╡ d27a62ba-ddcf-4037-ac82-6d2ee946c630
q_names = let
	n = ["slow", "intermediate", "fast"]
	Dict((q => n[i]) for (i, q) in enumerate(q_vals))
end

# ╔═╡ 80959cc4-6f9e-46ad-92cf-7fba85c15c21
md"""
# Utility to filter outliers

Sometimes iqtree does odd stuff and infers infinite branch lengths for short trees ... 
"""

# ╔═╡ c360d75c-30bc-4edc-8e79-b19636c6d4fd
function filter_diam_outliers(data, z=3, K=5)
	# Two filters
	# 1. z-score < z
	# 2. diameter < K*real_diameter
	
	z = 3
	_df = @chain data begin 
		@groupby(:T) 
		@combine(:mσ_av_diameter = mean_and_std(:av_diameter))
	end
	data = innerjoin(data, _df, on=:T)
	@subset! data begin
		@byrow :av_diameter < :mσ_av_diameter[1] + z*:mσ_av_diameter[2]  
	end
	
	K = 5
	@subset! data :av_diameter .< K*:T

	return data
end

# ╔═╡ 10aa2399-aedd-4cbd-9e42-de8b6eb68af1
md"""
# Topology
"""

# ╔═╡ d4d05f0f-b0f7-41d3-9da4-4cba3ec1e234
md"""
Results quite unclear
"""

# ╔═╡ b1f8beea-b6df-45d6-8896-2a503e7368b8
begin
	function prepare_data_topo(data, simulator, r, quantile)
		data = @chain data begin 
			@subset :simulator .== simulator 
			@subset :r .== r
			@subset :quantile .== quantile
			@groupby :T :quantile 
			@combine :topo_frac = mean(:topo)
			sort!(:T)
		end
	end
	function prepare_data_topo(data, simulator, r)
		data = @chain data begin 
			@subset :simulator .== simulator 
			@subset :r .== r
			@groupby :T :quantile 
			@combine :topo_frac = mean(:topo)
			sort!(:T)
		end
	end
end

# ╔═╡ 959b1ba8-0dd1-42b4-95e5-f371b385d663
function simple_topo_plot(data, r, quantile)
	p = plot()
	for sim in simulators
		df = prepare_data_topo(data, sim, r, quantile)
		@df df plot!(:T, :topo_frac, label=sim, marker=:o)
	end
	plot!(
		xlabel="Tree height",
		ylabel="Correct topologies (frac.)",
		title=""
	)
	p
end

# ╔═╡ 5fde36e5-9551-4034-9719-4491203f7d01
let p = simple_topo_plot(data, 0.5, 10)
	plot!(p, size=(900, 600), dpi=200)
	savefig(plotsdir("article/SI/four_taxon_topology_PF00072.pdf"))
	p
end

# ╔═╡ 4fde2def-5d74-444c-9048-d4b763b15686
md"""
# Tree diameter: average of t_AD, t_AC, t_BC, t_BD
"""

# ╔═╡ 010c92cc-64b3-41a7-88a5-e4acfe5021f4
function compute_average_diameter(tree)
	return mean([
		distance(tree["A"], tree["C"]),
		distance(tree["A"], tree["D"]),
		distance(tree["B"], tree["C"]), 
		distance(tree["B"], tree["D"]), 
	])
end

# ╔═╡ 59de4b54-b719-4119-bbf7-506db1c71d1b
function prepare_data_for_filtering_topo(data, r, quantile)
	data = @chain data begin 
		@subset :r .== r 
		@subset :quantile .== quantile
		@subset :topo .== true
		@transform @byrow :av_diameter = compute_average_diameter(:tree) 
		sort!(:T)
	end
	return data
end

# ╔═╡ 17d7099e-7b1a-4c15-a324-420622106c3d
function topo_plot(
	data, r, quantile; 
	logscale=false, bar_width=0.1, color=nothing, kwargs...
)
	f = logscale ? log10 : identity

	# Filtering clear outliers using diameter
	dat = prepare_data_for_filtering_topo(data, r, quantile)
	@info "Before filtering for outliers: $(size(dat,1)) simulations"
	dat = filter_diam_outliers(dat)
	@info "After filtering: $(size(dat,1)) remaining"

	# plot
	p = plot()
	for sim in simulators
		df = prepare_data_topo(data, sim, r, quantile)
		@df df plot!(:T, :topo_frac, label=sim, marker=:o)
	end
	p
end

# ╔═╡ 67a14d21-cba5-4197-bc3c-21ba67793b8b
function prepare_data_diam(data, simulator, quantile)
	data = @chain data begin 
		@subset :simulator .== simulator 
		@subset :quantile .== quantile
		@subset :topo .== true
		@transform @byrow :av_diameter = compute_average_diameter(:tree) 
		sort!(:T)
	end
	return data
end

# ╔═╡ 897a9a69-afdb-4f72-b36d-cc12857f7fa4
function boxplot_diameter(
	data, simulator, quantile; 
	logscale=false, bar_width=0.1, color=nothing, kwargs...
)
	f = logscale ? log10 : identity
	
	dat = prepare_data_diam(data, simulator, quantile)
	# Filtering clear outliers
	@info "Before filtering for outliers: $(size(dat,1)) simulations"
	dat = filter_diam_outliers(dat)
	@info "After filtering: $(size(dat,1)) remaining"

	# log-log boxplot
	@df dat boxplot(
		f.(2*:T), f.(:av_diameter); 
		bar_width, label=q_names[quantile], color, lw=2, marker=(stroke(1)),
	)

	# Expected: 2*T
	tvals = range(extrema(f.(2*dat.T))..., length=1000)
	plot!(tvals, tvals, label="", line=(:black, :dash))
	
	plot!(;
		xlabel="Real diameter",
		ylabel="Inferred diameter",
		kwargs...
	)
end

# ╔═╡ 17e230fe-2094-469f-acef-17bc8aede80b
diameter_boxplots = map(Iterators.product(simulators, q_vals)) do (sim, q)
	# df = @subset data :r .== 0.9
	df = data
	title = (q == q_vals[1]) ? sim : ""
	p = boxplot_diameter(
		df, sim, q; color=q_colors[q], logscale=false, bar_width=0.5
	)
	title!(p, title)
	if q < q_vals[end] xlabel!(p, "") end
	if sim != "alisim" 
		ylabel!(p, "") 
		plot!(p, legend=false)
	end
	plot!(p, xlim=(0, 8))
	p
end

# ╔═╡ 7682c312-fe0c-4b4c-8f31-8a6f7f2dbea2
let p = plot(
		diameter_boxplots...;
		layout=grid(3, 3),
		size=(1600, 1600),
		dpi=250,
	)
	savefig(plotsdir("article/SI/four_taxon_diameter_boxplots_PF00072.pdf"))
	p
end

# ╔═╡ ccf6d2b4-f1b4-4f42-b10d-867cb53d0c98
function scatter_diameter(
	data, simulator; 
	logscale=false, bar_width=0.1, color=nothing, kwargs...
)
	f = logscale ? log10 : identity
	

	quantiles = sort(unique(data.quantile))
	# shared plot
	p = plot()
	for q in quantiles
		# preparing data 
		dat = @chain data begin 
			prepare_data_diam(simulator, q)
			filter_diam_outliers
			@groupby :T
			@combine :av_av_diameter = mean(:av_diameter)
		end

		# plot 
		@df dat scatter!(
			2*:T, :av_av_diameter;
			color=q_colors[q], label=q_names[q], 
		)
	end
	tvals = range(extrema(f.(2*data.T))..., length=1000)
	plot!(tvals, tvals, label="", line=(:black, :dash))
	return p
end

# ╔═╡ c8403f68-3f26-4803-9d58-b94fdf2358ad
diameter_scatters = map(simulators) do sim
	# df = @subset data :r .== 0.9
	df = data
	p = scatter_diameter(
		df, sim; logscale=false,
	)
	xlabel!("True diameter")
	title!(sim)
	if sim == simulators[1] ylabel!("Inferred diameter") end
	p
end

# ╔═╡ c57c4817-af2d-4bbe-afab-dd5cfd7964aa
plot(
	diameter_scatters...;
	layout=grid(1, 3),
	size=(1200, 400),
	margin=10Plots.PlotMeasures.mm
	
)

# ╔═╡ c2724ff4-4783-44e7-b4d7-d79950a45eed
Plots.PlotMeasures.mm

# ╔═╡ da7b79be-91c8-40bd-aaf7-745fed9a0e72


# ╔═╡ Cell order:
# ╠═bbdbe136-3bc5-44e4-8488-a5812585707e
# ╠═a9104969-fa52-49c2-bf44-b105dc0e0f1d
# ╠═ef609fe6-74fa-43b2-a7a7-d5a20b3d2d99
# ╠═afcf9832-ac93-4620-9e92-99f7937845e5
# ╠═705cf19b-bbd5-41f1-90f7-dbcf4951af25
# ╠═ee6a1c1b-8148-47c3-92b0-064d7f3db502
# ╠═09482d35-e747-49b5-b9d9-2bf6b0cfc4d2
# ╠═a183c5e0-d439-46e8-837d-e8f7644f42f1
# ╠═17aa1288-c9c7-4cca-ba18-51d6680ec4bd
# ╠═035add10-3b6e-48fe-99c0-79042ac65806
# ╠═1bd26901-4856-4993-8e03-b54b963ade32
# ╠═128a2cf7-a95e-4b77-8476-94fca538fa19
# ╠═dfcb8603-bdea-40b4-8f0a-3a41b7595228
# ╠═d27a62ba-ddcf-4037-ac82-6d2ee946c630
# ╟─80959cc4-6f9e-46ad-92cf-7fba85c15c21
# ╠═c360d75c-30bc-4edc-8e79-b19636c6d4fd
# ╟─10aa2399-aedd-4cbd-9e42-de8b6eb68af1
# ╟─d4d05f0f-b0f7-41d3-9da4-4cba3ec1e234
# ╠═b1f8beea-b6df-45d6-8896-2a503e7368b8
# ╠═59de4b54-b719-4119-bbf7-506db1c71d1b
# ╠═17d7099e-7b1a-4c15-a324-420622106c3d
# ╠═959b1ba8-0dd1-42b4-95e5-f371b385d663
# ╠═5fde36e5-9551-4034-9719-4491203f7d01
# ╟─4fde2def-5d74-444c-9048-d4b763b15686
# ╠═010c92cc-64b3-41a7-88a5-e4acfe5021f4
# ╠═67a14d21-cba5-4197-bc3c-21ba67793b8b
# ╠═897a9a69-afdb-4f72-b36d-cc12857f7fa4
# ╠═17e230fe-2094-469f-acef-17bc8aede80b
# ╠═7682c312-fe0c-4b4c-8f31-8a6f7f2dbea2
# ╠═ccf6d2b4-f1b4-4f42-b10d-867cb53d0c98
# ╠═c8403f68-3f26-4803-9d58-b94fdf2358ad
# ╠═c57c4817-af2d-4bbe-afab-dd5cfd7964aa
# ╠═c2724ff4-4783-44e7-b4d7-d79950a45eed
# ╠═da7b79be-91c8-40bd-aaf7-745fed9a0e72
