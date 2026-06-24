### A Pluto.jl notebook ###
# v0.20.21

using Markdown
using InteractiveUtils

# ╔═╡ eff7f574-0b60-4ab7-903a-892a7b4205b8
begin
	using Revise
	using DrWatson
	quickactivate(@__DIR__, "ContinuousPotts")
end

# ╔═╡ a15dba7a-301f-4ca3-b612-4a455df89b22
begin
	using BioSequenceMappings
	using ContinuousPotts
	using DataFrames
	using DataFramesMeta
	using EasyFit
	using Glob
	using JLD2
	using LaTeXStrings
	using Logging
	using PlutoUI
	using PottsEvolver
	using RollingFunctions
	using StatsBase
	using StatsPlots
	using TreeTools
end

# ╔═╡ 2145d9dd-9f6a-431a-9ccd-030617662635
include(joinpath(homedir(), ".julia/config/plot_defaults.jl"))

# ╔═╡ 3ccccbbc-7e4f-4121-ba1a-3fd0f4a94e9e
PlutoUI.TableOfContents()

# ╔═╡ 54a39efa-3d2b-4f39-8261-fb2ec5a4d5e2
Plots.default(; pubfig(18)...)

# ╔═╡ f361546f-2f31-40ae-9f16-240da9924466
mm = Plots.PlotMeasures.mm

# ╔═╡ 2497da1a-93ce-4ead-8507-fa72fa4a3a08
md"""
# Setup
"""

# ╔═╡ 58bb04fe-6908-4928-aaf2-342cdeefd3d4
family = "PF00072"

# ╔═╡ 6b34d6b7-8b29-4a54-bdde-b1609df32e0a
step_type = :glauber

# ╔═╡ e5828fb9-2282-4083-ba93-d5b7653fb6ac
simulated_pairs_file = datadir("simulated/pairs", family, "sequence_pairs.jld2")

# ╔═╡ f405bd68-f514-4d1c-b28b-f6f04884896e
data_ref, info = let
	# data_ref has all the simulations
	@unpack data, info = wload(simulated_pairs_file)
	data, info
end;

# ╔═╡ 8ed39a45-765a-4075-a350-05b29f4f9015
data = @subset data_ref :step_type .== step_type;

# ╔═╡ 0b99e667-d866-4ddd-87a1-a734d5415f48
size(data)

# ╔═╡ 74685372-9d3b-453d-9d2f-fab4f4ab1b47
models = unique(data.model)

# ╔═╡ 63c21b3b-9f94-4c42-9825-8e4c6be9167d
chunk_dict = info["estimate_times"]["chunk_dict"];

# ╔═╡ 1d60cec1-f071-4971-ae73-681aec0310ad
tmin, tmax = extrema(data.Δt)

# ╔═╡ a79805a0-2cc6-4a35-8909-0b65f3156a56
smooth_wdw = 200

# ╔═╡ 6dd5af83-7f69-4860-b75a-1e134e08dbdd
md"""
# Results
"""

# ╔═╡ d36d3101-476d-42bc-8405-189f6a73fb14
md"""
## Inferred time vs real time - basic
"""

# ╔═╡ 1b9cffa6-e36a-4afe-b7f4-75b9719e5fe4
md"""
## Grouping by initial sequence rate
"""

# ╔═╡ 5724ebb9-10c5-4016-bbaf-18ca70c67553
n_groups_Rseq = 3

# ╔═╡ ce67e456-44df-4a66-bd67-1d9b00c5954d
Rseq_quantiles = let
	p = [i/n_groups_Rseq for i in 0:n_groups_Rseq]
	d = Dict()
	for model in models
		df = @subset(data, :model.==model)
		d[model] = quantile(df.Rseq, p)
	end
	d
end

# ╔═╡ 4823dd3f-aac7-4365-b611-a17e2dd136f9
data.Rseq |> sort

# ╔═╡ bf6f696e-5878-46a8-b393-2ba956b37642
Rseq_group_color = let
	cmap = reverse(palette(:vikO, n_groups_Rseq+2))
	[cmap[i+1] for i in 1:n_groups_Rseq]
end;

# ╔═╡ b395a4f4-7585-48f6-9bde-293eee0c456d
md"""
## Subsequence chunks
"""

# ╔═╡ 0aa96eb2-bbb8-43be-8ad2-c8341717ebbc
chunk_names = [
	"Context-dependent sites", "Intermediate sites", "Context-independent sites"
]

# ╔═╡ 49494537-2d8a-4de4-bb8a-03940a112b62
md"""
## Four taxon trees
"""

# ╔═╡ 1bfb9f0c-e37a-41a7-9eb1-9637165b391c
ft_sim_folder = datadir(
	"simulated/four-taxon/model-finder-lintime-oner/simulations"
)

# ╔═╡ d88e5f13-dd15-42c4-9ed4-6cc99e2af842
gt_tree = let
	files = glob([r".*", r"true_tree.nwk"], ft_sim_folder)
	read_tree(first(files))
end;

# ╔═╡ 13ac8463-6116-458d-ab10-f5d343b6592a
gt_tree_SL = SplitList(gt_tree)

# ╔═╡ f3588cd0-bbbd-414f-8cf9-1963ae0387c8
function retrieve_trees(folder)
	files = glob([r".*", r"treefile"], folder) # only iqtree-inferred
	@info length(files)
	dat = []
	for file in files
		# parse parameters
		_, params, _ = parse_savename(splitpath(file)[end-1])
		@unpack T, init, r, simulator = params
		quantile = parse(Int, init[2:end])
		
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

# ╔═╡ 4684bf74-6717-470b-bc2a-a63c5bfa15c3
data_ft = retrieve_trees(ft_sim_folder);

# ╔═╡ 6428cc1b-d745-4251-94d4-af1065f02091
q_vals = data_ft.quantile |> unique |> sort

# ╔═╡ 9667f4d6-db0a-4b7e-975e-693c2af69032
simulators = ["alisim", "profile", "potts"]

# ╔═╡ 57266341-3a30-4d97-b9b2-8b6710178709
q_colors = let
	# pal = palette(:bluesreds, length(q_vals))
	# Dict((q => pal[i]) for (i, q) in enumerate(q_vals))
	quantiles = [10, 50, 90]
	Dict(q => Rseq_group_color[i] for (i, q) in enumerate(quantiles))
end

# ╔═╡ cc8b8b19-6b41-4a09-a779-7e76a2cf440d
q_names = let
	n = ["slow", "intermediate", "fast"]
	Dict((q => n[i]) for (i, q) in enumerate(q_vals))
end

# ╔═╡ 6300f15b-d4be-491e-8bbb-783e918d03d7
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

# ╔═╡ 3b57a1d0-0804-4d35-ad20-d7381571e625
function compute_average_diameter(tree)
	return mean([
		distance(tree["A"], tree["C"]),
		distance(tree["A"], tree["D"]),
		distance(tree["B"], tree["C"]), 
		distance(tree["B"], tree["D"]), 
	])
end

# ╔═╡ ea2c4efd-ef9c-4bb4-b9b9-3bb29171dd0b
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

# ╔═╡ 84079d62-9614-4534-b0a6-d7953a015cb8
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
			color=q_colors[q], label=q_names[q], markerstrokewidth=0.05,
		)
	end
	tvals = range(extrema(f.(2*data.T))..., length=1000)
	plot!(tvals, tvals, label="", line=(:black, :dash))
	plot!(p, legend=false)
	return p
end

# ╔═╡ a2532b12-f88c-4a26-99ed-242a372dc247
ann_font = font(40, "Helvetica Bold"; color=:black, halign=:left)

# ╔═╡ 1a3700cc-146d-431f-82fd-fb84b2cc6e1b
plt_dt_inf_v_real_allseqs = let p = plot()
	gdf = @groupby data :model
	for (i, (gr, df)) in enumerate(pairs(gdf))
		model = gr.model
		# scatter of all points
		@df df scatter!(
			:Δt, :Δt_inf;
			marker=(2, stroke(0)), alpha=.4, color=i, label=""
		)
		# smooth
		x, y, σy = CP.movavg_smooth(df.Δt, df.Δt_inf; window=smooth_wdw)
		plot!(
			x, y; 
			label=model, color=i, lw=10.,
		)
	end
	plot!([0, 2], [0, 2], line=(:black, :dash), alpha=1, label="")
	plot!(
		xlim=(-0.05, :auto),
		ylim=(-0.05, 2.5),
		xlabel="Δt - real",
		ylabel="Δt - inferred", 
		# title="Averaged over all starting sequences"
	)
	annotate!(p, -0.25, 2.4, text("A", ann_font))
	yt = yticks(p)[1]
	yt = (yt[1][1:end-1], yt[2][1:end-1])
	yticks!(p, yt)
end

# ╔═╡ 607bcc8a-3408-4257-912c-ada946f538da
diameter_scatters = map(simulators) do sim
	df = data_ft
	p = scatter_diameter(
		df, sim; logscale=false,
	)
	xlabel!("True diameter")
	title!(titlecase(sim))
	plot!(top_margin=-0mm)
	limits = (-0.0, 6.9)
	xlims!(limits)
	ylims!(limits)
	if sim == simulators[1] 
		ylabel!("Inferred diameter")
		plot!(p, legend=true)
		annotate!(-0.9, 6.5, text("D", ann_font))
		# remove last y-tick for annotation space
		yt = yticks(p)[1]
		yt = (yt[1][1:end-1], yt[2][1:end-1])
		yticks!(p, yt)
	end
	p
end

# ╔═╡ 5d32709e-9d30-4396-8f92-33ec09bff3d4
md"""
# Panel
"""

# ╔═╡ 61fcbc17-baed-45bf-b757-0f8dbb141357
md"""
# Utils
"""

# ╔═╡ 462a3dc1-c5ae-43da-93d1-36b466f71439
begin
	line_dict = Dict("potts"=>(:solid), "profile"=>(:dash))
end

# ╔═╡ da4c8e97-b347-4b84-aeeb-fa8735addd7a
"""
	makeplt_Δt_inf_v_real(
		data;
		get_dt_inf = df -> df.Δt_inf,
		models=["potts", "profile"],
		diagline=false,
		kwargs...
	)	

Plot the inferred time vs the real time, for sequences grouped by `Rseq`. 

The function `get_dt_inf` takes a dataframe as input and returns the inferred times that should be plotted. Useful when plotting for chunked sequences. 
"""
function makeplt_Δt_inf_v_real(
	data;
	get_dt_inf=df -> df.Δt_inf,
	# for chunks: df -> map(x -> x[c], df.Δt_inf_chunks)
	models=["potts", "profile"],
	diagline=false,
	context_label=:long, 
	kwargs...
)	
	p = plot()
	L = length(first(data.s1))
	for model in models
		line = line_dict[model]
		for i in 1:n_groups_Rseq
			Rmin, Rmax = Rseq_quantiles[model][i], Rseq_quantiles[model][i+1]
			df = @subset data @byrow begin
				:model == model
				Rmin < :Rseq < Rmax
			end
			Δt_inf = get_dt_inf(df)
			x, y, σy = CP.movavg_smooth(df.Δt, Δt_inf; window=smooth_wdw)
			plot!(
				x, y; line, label="", color=Rseq_group_color[i], 
			)
		end
	end
	diagline && plot!([0, 2], [0, 2], line=(:grey, 10), alpha=.3, label="")

	## plot out of view for legend
	# old limits
	xlim=xlims(p)
	ylim=ylims(p) 
	## Legends
	# av value of R for each color
	context_labels = ["slow contexts", "intermediate", "fast contexts"]
	for (i, label) in zip(1:n_groups_Rseq, context_labels)
		model = "potts"
		Rmin, Rmax = Rseq_quantiles[model][i], Rseq_quantiles[model][i+1]
		df = @subset data @byrow begin
			:model == model
			Rmin < :Rseq < Rmax
		end
		R = round(mean(df.Rseq) / L; sigdigits=2)
		label = if context_label == :long
			"$label: " * L"\langle R \rangle=%$(R)"
		else
			label
		end
		plot!(
			-5*rand(2), -5*rand(2); 
			line=(2.5), 
			color=Rseq_group_color[i], 
			label,
		)
	end
	# profile/potts
	if length(models) == 2
		plot!(-5*rand(2), -5*rand(2); line=(1.5, :solid, :black), label="potts")
		plot!(-5*rand(2), -5*rand(2); line=(1.5, :dash, :black), label="profile")
	end
	
	plot!(;
		xlim,
		ylim,
		xlabel="Δt - real",
		ylabel="Δt - inferred", 
		legend_columns=3, 
	)
	plot!(; kwargs...)
	return p
end

# ╔═╡ 1d1506f7-0f96-4bf0-82a2-228e6e76134c
plt_dt_inf_v_real_byinit = let 
	p = makeplt_Δt_inf_v_real(
		data;
		get_dt_inf=(df -> df.Δt_inf),
		diagline=true, 
		title="",
		legendcolumns=1,
		# legendfontsize=16,
		xlim=(-.2, :auto),
		context_label=:short, 
	)
	annotate!(p, -0.4, 2, text("B", ann_font))
	yt = yticks(p)[1]
	yt = (yt[1][1:end-1], yt[2][1:end-1])
	yticks!(p, yt)
end

# ╔═╡ ad698879-8f55-436f-b431-79071b0d8f3b
plts_dt_inf_v_real_bychunk = map(length(chunk_dict[step_type]):-1:1) do c
	p = makeplt_Δt_inf_v_real(
		data; 
		get_dt_inf=(df -> map(x -> x[c], df.Δt_inf_chunks)),
		diagline=true, 
		models=["potts"],
		title=chunk_names[c],
		ylabel=(c == 3 ? "Δt - inferred" : ""),
		context_label=:short, 
		legend_column=1,
		legend=(c == 3 ? true : false),
		top_margin=0mm,
	)
	if c == 3
		annotate!(p, -0.4, 2, text("C", ann_font))
		yt = yticks(p)[1]
		yt = (yt[1][1:end-1], yt[2][1:end-1])
		yticks!(p, yt)
	end
	p
end

# ╔═╡ 26c8a6c6-7720-4600-9fa3-60a093ffb3ab
let 
	layout = @layout([a b; c d e; f g h])
	p = plot(
		plt_dt_inf_v_real_allseqs, 
		plt_dt_inf_v_real_byinit, 
		plts_dt_inf_v_real_bychunk...,
		diameter_scatters...;
		layout,
		size=(1800, 1500),
		left_margin=10mm,
		bottom_margin=10mm,
		dpi=300,
		gridalpha=.075, 
	)
	savefig(p, plotsdir("article/main_text/figure4.pdf"))
	p
end

# ╔═╡ Cell order:
# ╠═eff7f574-0b60-4ab7-903a-892a7b4205b8
# ╠═a15dba7a-301f-4ca3-b612-4a455df89b22
# ╠═3ccccbbc-7e4f-4121-ba1a-3fd0f4a94e9e
# ╠═2145d9dd-9f6a-431a-9ccd-030617662635
# ╠═54a39efa-3d2b-4f39-8261-fb2ec5a4d5e2
# ╠═f361546f-2f31-40ae-9f16-240da9924466
# ╟─2497da1a-93ce-4ead-8507-fa72fa4a3a08
# ╠═58bb04fe-6908-4928-aaf2-342cdeefd3d4
# ╠═6b34d6b7-8b29-4a54-bdde-b1609df32e0a
# ╠═e5828fb9-2282-4083-ba93-d5b7653fb6ac
# ╠═f405bd68-f514-4d1c-b28b-f6f04884896e
# ╠═0b99e667-d866-4ddd-87a1-a734d5415f48
# ╠═8ed39a45-765a-4075-a350-05b29f4f9015
# ╠═74685372-9d3b-453d-9d2f-fab4f4ab1b47
# ╠═63c21b3b-9f94-4c42-9825-8e4c6be9167d
# ╠═1d60cec1-f071-4971-ae73-681aec0310ad
# ╠═a79805a0-2cc6-4a35-8909-0b65f3156a56
# ╟─6dd5af83-7f69-4860-b75a-1e134e08dbdd
# ╟─d36d3101-476d-42bc-8405-189f6a73fb14
# ╠═1a3700cc-146d-431f-82fd-fb84b2cc6e1b
# ╟─1b9cffa6-e36a-4afe-b7f4-75b9719e5fe4
# ╠═5724ebb9-10c5-4016-bbaf-18ca70c67553
# ╠═1d1506f7-0f96-4bf0-82a2-228e6e76134c
# ╠═ce67e456-44df-4a66-bd67-1d9b00c5954d
# ╠═4823dd3f-aac7-4365-b611-a17e2dd136f9
# ╠═bf6f696e-5878-46a8-b393-2ba956b37642
# ╟─b395a4f4-7585-48f6-9bde-293eee0c456d
# ╠═0aa96eb2-bbb8-43be-8ad2-c8341717ebbc
# ╠═ad698879-8f55-436f-b431-79071b0d8f3b
# ╟─49494537-2d8a-4de4-bb8a-03940a112b62
# ╠═1bfb9f0c-e37a-41a7-9eb1-9637165b391c
# ╠═d88e5f13-dd15-42c4-9ed4-6cc99e2af842
# ╠═13ac8463-6116-458d-ab10-f5d343b6592a
# ╠═f3588cd0-bbbd-414f-8cf9-1963ae0387c8
# ╠═4684bf74-6717-470b-bc2a-a63c5bfa15c3
# ╠═6428cc1b-d745-4251-94d4-af1065f02091
# ╠═9667f4d6-db0a-4b7e-975e-693c2af69032
# ╠═57266341-3a30-4d97-b9b2-8b6710178709
# ╠═cc8b8b19-6b41-4a09-a779-7e76a2cf440d
# ╠═6300f15b-d4be-491e-8bbb-783e918d03d7
# ╠═3b57a1d0-0804-4d35-ad20-d7381571e625
# ╠═ea2c4efd-ef9c-4bb4-b9b9-3bb29171dd0b
# ╠═84079d62-9614-4534-b0a6-d7953a015cb8
# ╠═607bcc8a-3408-4257-912c-ada946f538da
# ╠═a2532b12-f88c-4a26-99ed-242a372dc247
# ╟─5d32709e-9d30-4396-8f92-33ec09bff3d4
# ╠═26c8a6c6-7720-4600-9fa3-60a093ffb3ab
# ╟─61fcbc17-baed-45bf-b757-0f8dbb141357
# ╠═da4c8e97-b347-4b84-aeeb-fa8735addd7a
# ╠═462a3dc1-c5ae-43da-93d1-36b466f71439
