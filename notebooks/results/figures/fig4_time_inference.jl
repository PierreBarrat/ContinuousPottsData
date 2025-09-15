### A Pluto.jl notebook ###
# v0.20.13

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
	using JLD2
	using LaTeXStrings
	using PlutoUI
	using PottsEvolver
	using RollingFunctions
	using StatsBase
	using StatsPlots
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
end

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

# ╔═╡ 5d32709e-9d30-4396-8f92-33ec09bff3d4
md"""
## Panel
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
plt_dt_inf_v_real_byinit = makeplt_Δt_inf_v_real(
	data;
	get_dt_inf=(df -> df.Δt_inf),
	diagline=true, 
	title="",
	legendcolumns=1,
	# legendfontsize=16,
	xlim=(-.2, :auto),
	context_label=:short, 
)

# ╔═╡ ad698879-8f55-436f-b431-79071b0d8f3b
plts_dt_inf_v_real_bychunk = map(length(chunk_dict[step_type]):-1:1) do c
	makeplt_Δt_inf_v_real(
		data; 
		get_dt_inf=(df -> map(x -> x[c], df.Δt_inf_chunks)),
		diagline=true, 
		models=["potts"],
		title=chunk_names[c],
		ylabel=(c == 3 ? "Δt - inferred" : ""),
		context_label=:short, 
		legend_column=1,
		legend=(c == 3 ? true : false),
	)
end

# ╔═╡ cf18ef80-c795-4b02-be0a-2a2e63ea156c
let 
	layout = @layout([a b; c d e])
	p = plot(
		plt_dt_inf_v_real_allseqs, 
		plt_dt_inf_v_real_byinit, 
		plts_dt_inf_v_real_bychunk...;
		layout,
		size=(1800, 1000),
		left_margin=10mm,
		bottom_margin=15mm,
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
# ╟─5d32709e-9d30-4396-8f92-33ec09bff3d4
# ╠═cf18ef80-c795-4b02-be0a-2a2e63ea156c
# ╟─61fcbc17-baed-45bf-b757-0f8dbb141357
# ╠═da4c8e97-b347-4b84-aeeb-fa8735addd7a
# ╠═462a3dc1-c5ae-43da-93d1-36b466f71439
