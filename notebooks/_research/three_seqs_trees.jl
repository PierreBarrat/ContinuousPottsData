### A Pluto.jl notebook ###
# v0.20.11

using Markdown
using InteractiveUtils

# ╔═╡ b545b92e-5666-11f0-2670-ed0ba43c5006
begin
	using DrWatson
	quickactivate(@__DIR__)
end

# ╔═╡ 8e8542a9-6c32-4a53-a4dd-bf2980a17178
begin
	using DataFrames
	using DataFramesMeta
	using JLD2
	using StatsBase
	using StatsPlots
end

# ╔═╡ b88eb209-f62d-4b28-aba9-827b2641da1f
family = "PF00072"

# ╔═╡ 13a56ede-417f-4cf9-9341-a318c3518808
data, info = let
	r = wload(datadir("simulated/three_seqs_trees", family, "results.jld2"))
	r["data"], r["parameters"]
end;

# ╔═╡ d8fa24bb-8276-4cfb-991f-d0df74bb84c6
names(data)

# ╔═╡ 6cab11e6-c475-4b70-85b8-2ba9e04f4867
data.inferred_time[1]

# ╔═╡ 5240724f-cd8f-4dec-b509-7a5307810cf9
function time_time_plotvals(data, model, init)
	df = @subset data @byrow begin
		:model == model
		:init == init
	end
	tvals = unique(df.time)
	mean_vals = []
	std_vals = []
	for gdf in groupby(df, :time)
		_df = flatten(gdf, :inferred_time)
		m, σ = mean_and_std(_df.inferred_time)
		push!(mean_vals, m)
		push!(std_vals, σ)
	end
	return tvals, mean_vals, std_vals
end

# ╔═╡ d8378965-c52b-4644-b246-cd5a02fc9d96
let
	model = "profile"
	init = "high-rate"
	time_time_plotvals(data, model, init)
end

# ╔═╡ a84477b7-9e81-4df9-83f0-2e023ac7d932
let p = plot()
	init = "high-rate"
	for model in unique(data.model)
		tvals, tvals_inferred, σ = time_time_plotvals(data, model, init)
		plot!(
			tvals, tvals_inferred;
			label=model, marker=:o
		)
	end
	plot!([0,1], [0,1], line=(:black, :dash), label="")
	plot!(
		xlim=(-0.025, 0.25),
		ylim=(0, 1),
	)
end

# ╔═╡ Cell order:
# ╠═b545b92e-5666-11f0-2670-ed0ba43c5006
# ╠═8e8542a9-6c32-4a53-a4dd-bf2980a17178
# ╠═b88eb209-f62d-4b28-aba9-827b2641da1f
# ╠═13a56ede-417f-4cf9-9341-a318c3518808
# ╠═d8fa24bb-8276-4cfb-991f-d0df74bb84c6
# ╠═6cab11e6-c475-4b70-85b8-2ba9e04f4867
# ╠═5240724f-cd8f-4dec-b509-7a5307810cf9
# ╠═d8378965-c52b-4644-b246-cd5a02fc9d96
# ╠═a84477b7-9e81-4df9-83f0-2e023ac7d932
