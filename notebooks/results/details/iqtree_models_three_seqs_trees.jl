### A Pluto.jl notebook ###
# v0.20.11

using Markdown
using InteractiveUtils

# ╔═╡ 7b2106b0-565a-11f0-1f84-7751bce347a1
begin
	using DrWatson
	quickactivate(@__DIR__)
end

# ╔═╡ 220124f8-a11f-4186-b0fb-eab1b5a5f4c5
begin
	using DataFrames
	using DataFramesMeta
	using StatsBase
	using StatsPlots
end

# ╔═╡ a6ccd50e-6008-4953-9924-badc67174019
include(scriptsdir("three_seqs_trees/read_results.jl"))

# ╔═╡ 4bf6728b-ad45-4ca7-9148-1cf4dec73fdd
data_raw = read_results("PF00072_iqtree_models");

# ╔═╡ df4547aa-f0a1-4111-8945-7a3156938ef2
data = let
	@combine groupby(data_raw, [:init, :time, :model]) begin
		:iqtree_model = countmap(:iqtree_model)
	end
end

# ╔═╡ bb15a54a-26b8-478e-8454-066ef2d4332f
all_iqtree_models = unique(data_raw.iqtree_model) |> sort

# ╔═╡ 5ee40398-3af9-465f-ac87-30016f5f3a69
plts = let
	df = @subset data :model .== "potts"
	map(eachrow(df)) do r
		bar(r.iqtree_model, label="")
		plot!(title="$(r.init) - $(r.time)")
	end
end

# ╔═╡ 91224419-3656-48e7-bbe0-f15d49e4f5eb
plot(
	plts...;
	layout=grid(3, 7), 
	size=(2500, 1000), 
	tickfontsize=12, 
	margin=5Plots.PlotMeasures.mm,
)

# ╔═╡ Cell order:
# ╠═7b2106b0-565a-11f0-1f84-7751bce347a1
# ╠═220124f8-a11f-4186-b0fb-eab1b5a5f4c5
# ╠═a6ccd50e-6008-4953-9924-badc67174019
# ╠═4bf6728b-ad45-4ca7-9148-1cf4dec73fdd
# ╠═df4547aa-f0a1-4111-8945-7a3156938ef2
# ╠═bb15a54a-26b8-478e-8454-066ef2d4332f
# ╠═5ee40398-3af9-465f-ac87-30016f5f3a69
# ╠═91224419-3656-48e7-bbe0-f15d49e4f5eb
